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

/// A node of the decomposition: a box of cells and the index block it maps to.
#[derive(Debug, Clone)]
pub(crate) struct Node<S> {
    pub lo: Vec<u64>,
    pub hi: Vec<u64>,
    /// First index of the block; aligned to `2^free_bits`.
    pub lower: u64,
    /// Number of unresolved low index bits.
    pub free_bits: u32,
    pub state: S,
}

impl<S> Node<S> {
    pub fn upper(&self) -> u64 {
        self.lower | low_mask(self.free_bits)
    }
}

/// Curve-specific decomposition.
pub(crate) trait Decompose {
    type State;

    fn index_bits(&self) -> u32;

    fn root(&self) -> Node<Self::State>;

    /// Appends the children of a node with `free_bits > 0` to `out`, in index
    /// order. Their index blocks partition the parent's.
    fn split(&self, node: &Node<Self::State>, out: &mut Vec<Node<Self::State>>);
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
    let total = curve.index_bits();
    let resolve = hints.precision.unwrap_or(total).min(total);
    let budget = hints.max_ranges.map(|m| m.max(1));

    let mut out = Vec::new();
    let mut frontier = Vec::new();
    classify(&query, curve.root(), &mut out, &mut frontier);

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
                classify(&query, child, &mut out, &mut next);
            }
        }
        frontier = next;
    }
    out.extend(frontier.iter().map(|n| IndexRange::overlapping(n.lower, n.upper())));
    Ok(normalize(out, budget))
}

fn classify<S>(query: &OrdinalBox, node: Node<S>, out: &mut Vec<IndexRange>, frontier: &mut Vec<Node<S>>) {
    match query.relation(&node.lo, &node.hi) {
        Relation::Disjoint => {}
        Relation::Contained => out.push(IndexRange::covered(node.lower, node.upper())),
        // A single cell is never partially inside, so leaves never land here.
        Relation::Overlapping => frontier.push(node),
    }
}
