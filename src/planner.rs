//! The shared range-planning engine.
//!
//! All curves here have the prefix property: the set of indices sharing a
//! prefix of `k` bits is the image of one axis-aligned box of cells. Planning
//! is a breadth-first descent through those boxes. Each curve supplies only how
//! a node splits into children, in index order; that is where the
//! curve-specific knowledge lives (bit schedules for Z-order and row-major,
//! orientation frames for Hilbert).

use crate::bits::low_mask;
use crate::curve::{OrdinalBox, Relation};
use crate::error::Result;
use crate::range::{normalize, IndexRange, RangeComputeHints};

/// One corner of a box: an ordinal per dimension.
///
/// Up to four dimensions fit in an array, which needs no allocation. Planning
/// copies two corners for every box it looks at.
pub(crate) trait Corner: Clone + AsRef<[u64]> + AsMut<[u64]> {
    fn new(ordinals: impl Iterator<Item = u64>) -> Self;
}

impl Corner for Vec<u64> {
    fn new(ordinals: impl Iterator<Item = u64>) -> Self {
        ordinals.collect()
    }
}

impl<const D: usize> Corner for [u64; D] {
    fn new(mut ordinals: impl Iterator<Item = u64>) -> Self {
        std::array::from_fn(|_| ordinals.next().expect("an ordinal for each dimension"))
    }
}

/// A node of the decomposition: a box of cells and the index block it maps to.
#[derive(Debug, Clone)]
pub(crate) struct Node<S, C> {
    pub lo: C,
    pub hi: C,
    /// First index of the block; aligned to `2^free_bits`.
    pub lower: u64,
    /// Number of unresolved low index bits.
    pub free_bits: u32,
    pub state: S,
}

impl<S, C> Node<S, C> {
    pub fn upper(&self) -> u64 {
        self.lower | low_mask(self.free_bits)
    }
}

/// Curve-specific decomposition.
pub(crate) trait Decompose {
    type State;

    fn index_bits(&self) -> u32;

    fn root<C: Corner>(&self) -> Node<Self::State, C>;

    /// Appends the children of a node with `free_bits > 0` to `out`, in index
    /// order. Their index blocks partition the parent's.
    fn split<C: Corner>(&self, node: &Node<Self::State, C>, out: &mut Vec<Node<Self::State, C>>);
}

/// Plans index ranges covering `query`.
pub(crate) fn plan<D: Decompose>(
    curve: &D,
    precisions: &[u32],
    query: &OrdinalBox,
    hints: &RangeComputeHints,
) -> Result<Vec<IndexRange>> {
    let Some(query) = query.clamp_to(precisions)? else {
        return Ok(Vec::new());
    };
    Ok(match precisions.len() {
        1 => descend::<D, [u64; 1]>(curve, &query, hints),
        2 => descend::<D, [u64; 2]>(curve, &query, hints),
        3 => descend::<D, [u64; 3]>(curve, &query, hints),
        4 => descend::<D, [u64; 4]>(curve, &query, hints),
        _ => descend::<D, Vec<u64>>(curve, &query, hints),
    })
}

/// Plans a query that lies within the curve's bounds.
fn descend<D: Decompose, C: Corner>(curve: &D, query: &OrdinalBox, hints: &RangeComputeHints) -> Vec<IndexRange> {
    let total = curve.index_bits();
    let resolve = hints.precision.unwrap_or(total).min(total);
    let budget = hints.max_ranges.map(|m| m.max(1));

    let mut out = Vec::new();
    let mut frontier = Vec::new();
    classify::<_, C>(query, curve.root(), &mut out, &mut frontier);

    let mut children = Vec::new();
    while !frontier.is_empty() {
        if budget.is_some_and(|b| out.len() + frontier.len() >= b) {
            break;
        }
        let mut next = Vec::new();
        for node in frontier.drain(..) {
            if total - node.free_bits >= resolve {
                out.push(IndexRange::overlapping(node.lower, node.upper()));
                continue;
            }
            curve.split(&node, &mut children);
            for child in children.drain(..) {
                classify(query, child, &mut out, &mut next);
            }
        }
        frontier = next;
    }
    out.extend(frontier.iter().map(|n| IndexRange::overlapping(n.lower, n.upper())));
    normalize(out, budget)
}

fn classify<S, C: Corner>(
    query: &OrdinalBox,
    node: Node<S, C>,
    out: &mut Vec<IndexRange>,
    frontier: &mut Vec<Node<S, C>>,
) {
    match query.relation(node.lo.as_ref(), node.hi.as_ref()) {
        Relation::Disjoint => {}
        Relation::Contained => out.push(IndexRange::covered(node.lower, node.upper())),
        // A single cell is never partially inside, so leaves never land here.
        Relation::Overlapping => frontier.push(node),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scheduled::BitSchedule;
    use crate::testkit::{assert_ranges, random_box, SplitMix64, SHAPES};
    use crate::{Algorithm, CompactHilbertCurve, Curve, ZCurve};

    /// Z-order's schedule: the highest bit of each dimension in turn.
    fn interleaved(shape: &[u32]) -> BitSchedule {
        let level = |b: u32| (0..shape.len()).filter(move |&j| b < shape[j]).map(move |j| (j, b));
        BitSchedule::new(shape.to_vec(), (0..64).rev().flat_map(level).collect())
    }

    #[test]
    fn corners_in_arrays_and_lists_give_the_same_ranges() {
        fn check<D: Decompose>(curve: &D, shape: &[u32], rng: &mut SplitMix64) {
            for max in [None, Some(1), Some(6), Some(40)] {
                for precision in [None, Some(rng.below(12) as u32)] {
                    let mut hints = RangeComputeHints::unbounded();
                    (hints.max_ranges, hints.precision) = (max, precision);
                    let query = random_box(rng, shape);
                    let expected = descend::<D, Vec<u64>>(curve, &query, &hints);
                    assert_eq!(plan(curve, shape, &query, &hints).unwrap(), expected, "{shape:?} {query:?} {hints:?}");
                }
            }
        }
        let mut rng = SplitMix64::new(59);
        let long: &[&[u32]] = &[&[11], &[7, 5], &[9, 2, 1], &[2, 3, 1, 4], &[1, 2, 1, 2, 1]];
        for shape in SHAPES.iter().chain(long) {
            for _ in 0..20 {
                check(&interleaved(shape), shape, &mut rng);
                check(&CompactHilbertCurve::new(shape).unwrap(), shape, &mut rng);
            }
        }
    }

    #[test]
    fn exact_plans_hold_the_matches_and_nothing_else() {
        let mut rng = SplitMix64::new(61);
        let hints = RangeComputeHints::unbounded().with_algorithm(Algorithm::Phase1);
        for shape in SHAPES {
            let curves: [Box<dyn Curve>; 2] =
                [Box::new(ZCurve::new(shape).unwrap()), Box::new(CompactHilbertCurve::new(shape).unwrap())];
            for curve in &curves {
                for _ in 0..20 {
                    let query = random_box(&mut rng, shape);
                    assert_ranges(curve.as_ref(), &query, &curve.ranges(&query, &hints).unwrap(), true);
                }
            }
        }
    }
}
