//! Range planning for composed curves.

use std::fmt;

use super::{Component, ComposedCurve};
use crate::curve::OrdinalBox;
use crate::dimension::Dimension;
use crate::error::{Result, SfcError};
use crate::{Containment, Predicate};
use crate::range::{normalize, IndexRange, RangeComputeHints};

/// Plans index ranges for a composed curve.
///
/// Implementations must be sound: every cell whose leaf values fall inside the
/// query must be covered, and a range marked `contained` must hold only such
/// cells. Results must be sorted and disjoint.
pub trait ComposedPlanner: fmt::Debug + Send + Sync {
    /// Plans ranges for `query`, one `(min, max)` per leaf of `curve`.
    fn plan(&self, curve: &ComposedCurve, query: &[(f64, f64)], hints: &RangeComputeHints) -> Result<Vec<IndexRange>>;
}

/// The default composed planner: plans the composition's own index tree.
///
/// Aligned nested curves are refined together with their parents, misaligned
/// ones are counted through their interval oracles, and opaque ones against
/// their own plans. Plans are sound, and exact when unbounded unless the
/// composition holds an opaque curve.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct TreePlanner;

impl ComposedPlanner for TreePlanner {
    fn plan(&self, curve: &ComposedCurve, query: &[(f64, f64)], hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        Ok(super::part::plan(curve, query, crate::Predicate::Intersects, hints, false)?.ranges)
    }
}

/// A simple, always-sound composed planner, kept as a baseline.
///
/// Each nested curve's query is reduced to the hull of its own ranges, from
/// its lowest to its highest index. The parent curve's planner then runs on
/// the resulting ordinal box. Work grows linearly with the composition rather
/// than with the product of the child range counts. The cost is precision:
/// whenever a nested query is not a single contiguous run, every range returned
/// is marked overlapping, and gaps inside the hull are included.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct HullPlanner;

impl ComposedPlanner for HullPlanner {
    fn plan(&self, curve: &ComposedCurve, query: &[(f64, f64)], hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        let mut lo = Vec::with_capacity(curve.components().len());
        let mut hi = Vec::with_capacity(curve.components().len());
        let mut exact = true;
        let mut cursor = 0;
        let own = hints.without_density();
        let partly = |d: &Dimension, (lo, hi): (f64, f64)| -> Result<bool> {
            Ok(hints.containment == Containment::UserSpace && d.certain_interval(lo, hi)? != d.ordinal_interval(lo, hi)?)
        };
        for component in curve.components() {
            let sub = &query[cursor..cursor + component.leaf_count()];
            cursor += sub.len();
            let mut bounds = Vec::with_capacity(sub.len());
            for (d, &q) in component.own_dimensions().iter().zip(sub) {
                let Some(iv) = d.ordinal_interval(q.0, q.1)? else { return Ok(Vec::new()) };
                bounds.push(iv);
                exact &= !partly(d, q)?;
            }
            let ranges = match component {
                Component::Dimension(_) => vec![IndexRange::covered(bounds[0].0, bounds[0].1)],
                Component::Curve(child) => child.ranges(sub, Some(&own))?,
                Component::Extent(e) => e.curve().ranges(&OrdinalBox::from_bounds(&bounds)?, Predicate::Intersects, &own)?,
                Component::Tiling(t) => t.curve().ranges(&OrdinalBox::from_bounds(&bounds)?, &own)?,
                Component::Extremes(e) => e.curve().ranges(&OrdinalBox::from_bounds(&bounds)?, &own)?,
            };
            let (Some(first), Some(last)) = (ranges.first(), ranges.last()) else { return Ok(Vec::new()) };
            exact &= ranges.len() == 1 && first.contained;
            lo.push(first.lower);
            hi.push(last.upper);
        }

        let raw = curve.curve().ok_or_else(|| {
            SfcError::Unsupported("hull planning needs a raw curve; this composition's cardinalities are not powers of two".into())
        })?;
        let ranges = raw.ranges(&OrdinalBox::new(lo, hi)?, hints)?;
        Ok(if exact {
            ranges
        } else {
            let loosened = ranges.into_iter().map(|r| IndexRange::overlapping(r.lower, r.upper)).collect();
            normalize(loosened, hints.max_ranges)
        })
    }
}
