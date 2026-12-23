//! Index ranges and the hints that bound range computation.

use std::sync::Arc;

use crate::density::{Density, Uniform};
use crate::select::{coalesce_by, merge_adjacent};

/// An inclusive range of curve indices.
///
/// `contained` mirrors SFCurve's `CoveredRange` (true) versus
/// `OverlappingRange` (false). A contained range holds only cells inside the
/// query. An overlapping range may also hold cells outside it, so callers must
/// filter its results.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct IndexRange {
    /// First index, inclusive.
    pub lower: u64,
    /// Last index, inclusive.
    pub upper: u64,
    /// Whether every cell in the range lies inside the query.
    pub contained: bool,
}

impl IndexRange {
    /// A range that lies entirely inside the query.
    pub const fn covered(lower: u64, upper: u64) -> Self {
        Self { lower, upper, contained: true }
    }

    /// A range that may extend beyond the query.
    pub const fn overlapping(lower: u64, upper: u64) -> Self {
        Self { lower, upper, contained: false }
    }

    /// Number of indices in the range.
    pub const fn cells(&self) -> u128 {
        (self.upper - self.lower) as u128 + 1
    }

    /// Whether `index` falls in the range.
    pub const fn contains(&self, index: u64) -> bool {
        self.lower <= index && index <= self.upper
    }

    /// `(lower, upper, contained)`, as in SFCurve's `IndexRange.tuple`.
    pub const fn tuple(&self) -> (u64, u64, bool) {
        (self.lower, self.upper, self.contained)
    }
}

/// Prices for the planner's cost model: what one more range costs, what
/// scanning one more record costs, and what filtering one costs. Records are
/// index values unless a density hint says otherwise.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct CostModel {
    /// Cost of one range, such as a seek (alpha).
    pub per_range: f64,
    /// Cost of scanning one record (beta).
    pub per_value: f64,
    /// Cost of filtering one record in a range not marked contained (gamma).
    /// Above zero, Select weighs bridging against filtering with a dynamic
    /// program instead of the greedy rule.
    pub per_filtered: f64,
}

impl CostModel {
    /// A cost model with `per_range` for each range and `per_value` for each
    /// scanned record, and no filter price.
    pub const fn new(per_range: f64, per_value: f64) -> Self {
        Self { per_range, per_value, per_filtered: 0.0 }
    }

    /// Sets the price of filtering one record.
    pub const fn with_filter_price(mut self, per_filtered: f64) -> Self {
        self.per_filtered = per_filtered;
        self
    }

    /// Gaps narrower than this are cheaper to scan than to skip.
    pub fn break_even_gap(&self) -> f64 {
        if self.per_value > 0.0 {
            self.per_range / self.per_value
        } else {
            f64::INFINITY
        }
    }
}

/// What a range flagged contained promises.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Containment {
    /// Every record in the range lies inside the user-space query: boundary
    /// cells only partly inside are never contained, and neither are a
    /// dimension's first and last cells, where lenient indexing puts
    /// out-of-bounds and NaN values. Safe to skip filtering.
    #[default]
    UserSpace,
    /// Every cell in the range has an ordinal inside the query's ordinal box,
    /// as in Phase 1 and SFCurve: boundary cells partly inside count as
    /// contained, so a caller must still filter them.
    Ordinal,
}

/// Which planner raw curves use.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum Algorithm {
    /// The tree planner: best-first refinement by waste, then Select.
    #[default]
    Tree,
    /// The Phase 1 planner: breadth-first decomposition. Faster, with more
    /// waste at the same range budget; for latency-critical callers.
    Phase1,
}

/// The order in which the tree planner refines cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Priority {
    /// Largest provable waste first.
    #[default]
    Waste,
    /// Largest cell first, in index order: level by level, as in Phase 1.
    BreadthFirst,
    /// Waste removed per range added, by one-step lookahead: a cell is split
    /// tentatively, scored by the waste its split removes over the ranges it
    /// adds, and committed when it is still the best. Favours waste that a
    /// few ranges can cut out over waste spread through fragments, which
    /// matters most at small budgets.
    WastePerRange,
}

/// Hints for range planning. Every field is optional in effect: the defaults
/// suit geo-temporal indexing, and no hint changes soundness. Hints only
/// decide which cells are refined, when refinement stops and which gaps are
/// bridged.
///
/// The Phase 1 per-curve planners read `max_ranges` and `precision`; the
/// tree planner in [`engine`](crate::engine) reads them all.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct RangeComputeHints {
    /// Maximum number of ranges to return, a hard cap. `Some(0)` is treated
    /// as `Some(1)`.
    pub max_ranges: Option<usize>,
    /// Maximum depth to refine in the index tree; for binary trees, the
    /// number of leading index bits. Deeper straddling cells are returned as
    /// overlapping.
    pub precision: Option<u32>,
    /// How far refinement runs past `max_ranges` before ranges are selected:
    /// up to `refine_factor * max_ranges` kept cells.
    pub refine_factor: u32,
    /// Maximum number of cell splits: a deterministic cap on planning work.
    pub max_splits: Option<u64>,
    /// Optional cost model. Refinement stops where a cell's waste no longer
    /// pays for a range, and Select bridges every gap cheaper to scan than to
    /// skip.
    pub cost: Option<CostModel>,
    /// Refinement order.
    pub priority: Priority,
    /// What contained means for user-space queries. Ordinal-box planning on
    /// raw curves is always ordinal.
    pub containment: Containment,
    /// Expected records per index interval of the planned curve. Weighs
    /// waste and gaps by records; uniform when `None`.
    pub density: Option<Arc<dyn Density>>,
    /// Which planner raw curves use; compositions always use the tree
    /// planner unless given another [`ComposedPlanner`](crate::compose::ComposedPlanner).
    pub algorithm: Algorithm,
}

impl PartialEq for RangeComputeHints {
    /// Densities compare by identity.
    fn eq(&self, o: &Self) -> bool {
        let density = match (&self.density, &o.density) {
            (None, None) => true,
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            _ => false,
        };
        density
            && (self.max_ranges, self.precision, self.refine_factor, self.max_splits, self.cost, self.priority, self.containment, self.algorithm)
                == (o.max_ranges, o.precision, o.refine_factor, o.max_splits, o.cost, o.priority, o.containment, o.algorithm)
    }
}

impl RangeComputeHints {
    /// Range budget used when no hints are given.
    pub const DEFAULT_MAX_RANGES: usize = 1024;

    /// Over-refinement factor used when no hints are given.
    pub const DEFAULT_REFINE_FACTOR: u32 = 4;

    /// No budget: ranges are refined down to single cells where necessary.
    /// Planning cost then grows with the query's boundary, so use this only for
    /// small curves or small queries.
    pub const fn unbounded() -> Self {
        Self {
            max_ranges: None,
            precision: None,
            refine_factor: Self::DEFAULT_REFINE_FACTOR,
            max_splits: None,
            cost: None,
            priority: Priority::Waste,
            containment: Containment::UserSpace,
            density: None,
            algorithm: Algorithm::Tree,
        }
    }

    /// Chooses the planner raw curves use.
    pub const fn with_algorithm(mut self, algorithm: Algorithm) -> Self {
        self.algorithm = algorithm;
        self
    }

    /// Sets the range budget.
    pub const fn with_max_ranges(mut self, max_ranges: usize) -> Self {
        self.max_ranges = Some(max_ranges);
        self
    }

    /// Sets the depth cap.
    pub const fn with_precision(mut self, depth: u32) -> Self {
        self.precision = Some(depth);
        self
    }

    /// Sets the over-refinement factor.
    pub const fn with_refine_factor(mut self, factor: u32) -> Self {
        self.refine_factor = factor;
        self
    }

    /// Caps the number of cell splits.
    pub const fn with_max_splits(mut self, splits: u64) -> Self {
        self.max_splits = Some(splits);
        self
    }

    /// Sets a cost model: `per_range` for each range, `per_value` for each
    /// scanned record. Keeps any filter price already set.
    ///
    /// Pair it with [`with_density`](Self::with_density). Without a density
    /// every index value counts as a record, so in a sparse index no gap looks
    /// cheap enough to bridge. With no better estimate, a
    /// [`Histogram`](crate::Histogram) of one bucket holding the number of
    /// records puts prices in records.
    pub const fn with_cost(mut self, per_range: f64, per_value: f64) -> Self {
        let per_filtered = match self.cost {
            Some(c) => c.per_filtered,
            None => 0.0,
        };
        self.cost = Some(CostModel { per_range, per_value, per_filtered });
        self
    }

    /// Sets the price of filtering one record (gamma), adding a cost model
    /// with zero seek and scan prices if there is none.
    pub const fn with_filter_price(mut self, per_filtered: f64) -> Self {
        let (per_range, per_value) = match self.cost {
            Some(c) => (c.per_range, c.per_value),
            None => (0.0, 0.0),
        };
        self.cost = Some(CostModel { per_range, per_value, per_filtered });
        self
    }

    /// Sets what contained means for user-space queries.
    pub const fn with_containment(mut self, containment: Containment) -> Self {
        self.containment = containment;
        self
    }

    /// Sets the density hint.
    pub fn with_density(mut self, density: Arc<dyn Density>) -> Self {
        self.density = Some(density);
        self
    }

    /// The same hints without a density, for planning a nested curve whose
    /// index space the density does not describe.
    pub(crate) fn without_density(&self) -> Self {
        Self { density: None, ..self.clone() }
    }

    /// Sets the refinement order.
    pub const fn with_priority(mut self, priority: Priority) -> Self {
        self.priority = priority;
        self
    }
}

impl Default for RangeComputeHints {
    fn default() -> Self {
        Self::unbounded().with_max_ranges(Self::DEFAULT_MAX_RANGES)
    }
}

/// Sorts disjoint ranges, merges touching ranges of the same kind, and
/// enforces the range budget.
pub(crate) fn normalize(mut ranges: Vec<IndexRange>, max_ranges: Option<usize>) -> Vec<IndexRange> {
    ranges.sort_unstable_by_key(|r| r.lower);
    let merged = merge_adjacent(ranges);
    match max_ranges {
        Some(max) => coalesce_by(merged, max.max(1), &Uniform),
        None => merged,
    }
}

/// The union of possibly overlapping ranges, as sorted disjoint ranges. A
/// value is contained if any range containing it is.
pub(crate) fn union(ranges: Vec<IndexRange>) -> Vec<IndexRange> {
    fn merged(mut v: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
        v.sort_unstable();
        let mut out: Vec<(u64, u64)> = Vec::with_capacity(v.len());
        for (a, b) in v {
            match out.last_mut() {
                Some(last) if a <= last.1.saturating_add(1) => last.1 = last.1.max(b),
                _ => out.push((a, b)),
            }
        }
        out
    }
    let (inside, partial): (Vec<_>, Vec<_>) = ranges.into_iter().partition(|r| r.contained);
    let inside = merged(inside.iter().map(|r| (r.lower, r.upper)).collect());
    let partial = merged(partial.iter().map(|r| (r.lower, r.upper)).collect());
    let mut out: Vec<IndexRange> = inside.iter().map(|&(a, b)| IndexRange::covered(a, b)).collect();
    let mut k = 0;
    for (mut a, b) in partial {
        while k < inside.len() && inside[k].1 < a {
            k += 1;
        }
        let mut j = k;
        while a <= b {
            match inside.get(j) {
                Some(&(ia, ib)) if ia <= b => {
                    if a < ia {
                        out.push(IndexRange::overlapping(a, ia - 1));
                    }
                    match ib.checked_add(1) {
                        Some(next) => a = a.max(next),
                        None => break,
                    }
                    j += 1;
                }
                _ => {
                    out.push(IndexRange::overlapping(a, b));
                    break;
                }
            }
        }
    }
    out.sort_unstable_by_key(|r| r.lower);
    merge_adjacent(out)
}



#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn range_helpers() {
        let r = IndexRange::covered(3, 7);
        assert_eq!(r.cells(), 5);
        assert!(r.contains(3) && r.contains(7) && !r.contains(8));
        assert_eq!(r.tuple(), (3, 7, true));
        assert!(!IndexRange::overlapping(0, 0).contained);
        assert_eq!(IndexRange::covered(0, u64::MAX).cells(), 1u128 << 64);
    }

    #[test]
    fn hints_builders_and_defaults() {
        let d = RangeComputeHints::default();
        assert_eq!(d.max_ranges, Some(RangeComputeHints::DEFAULT_MAX_RANGES));
        assert_eq!((d.refine_factor, d.max_splits, d.cost, d.priority), (4, None, None, Priority::Waste));
        let h = RangeComputeHints::unbounded()
            .with_max_ranges(5)
            .with_precision(9)
            .with_refine_factor(8)
            .with_max_splits(100)
            .with_cost(10.0, 0.5)
            .with_priority(Priority::BreadthFirst);
        assert_eq!((h.max_ranges, h.precision, h.refine_factor, h.max_splits), (Some(5), Some(9), 8, Some(100)));
        assert_eq!(h.cost.unwrap().break_even_gap(), 20.0);
        assert_eq!(CostModel { per_range: 1.0, per_value: 0.0, per_filtered: 0.0 }.break_even_gap(), f64::INFINITY);
        assert_eq!(h.priority, Priority::BreadthFirst);
        let g = h.clone().with_filter_price(0.25).with_cost(3.0, 1.0);
        assert_eq!(g.cost, Some(CostModel { per_range: 3.0, per_value: 1.0, per_filtered: 0.25 }));
        assert_eq!(RangeComputeHints::unbounded().with_filter_price(2.0).cost.unwrap().per_range, 0.0);
        assert_eq!(d.containment, Containment::UserSpace);
        let dense: Arc<dyn Density> = Arc::new(Uniform);
        let a = d.clone().with_density(dense.clone());
        assert_eq!(a, d.clone().with_density(dense));
        assert_ne!(a, d.clone().with_density(Arc::new(Uniform)));
        assert_ne!(a.without_density(), a);
        assert_eq!(a.without_density(), d);
    }

    #[test]
    fn select_bridges_cheap_gaps_then_caps() {
        let input = vec![
            IndexRange::covered(0, 1),
            IndexRange::covered(3, 4),   // gap 1
            IndexRange::covered(20, 21), // gap 15
            IndexRange::covered(23, 24), // gap 1
            IndexRange::covered(60, 61), // gap 35
        ];
        use crate::select::select;
        let cost = Some(CostModel { per_range: 2.0, per_value: 1.0, per_filtered: 0.0 });
        let out = select(input.clone(), None, cost, None);
        assert_eq!(out, vec![IndexRange::overlapping(0, 4), IndexRange::overlapping(20, 24), IndexRange::covered(60, 61)]);
        let out = select(input.clone(), Some(2), cost, None);
        assert_eq!(out, vec![IndexRange::overlapping(0, 24), IndexRange::covered(60, 61)]);
        assert_eq!(select(input.clone(), None, None, None), input);
    }

    #[test]
    fn normalize_sorts_and_merges_same_kind_only() {
        let input = vec![
            IndexRange::covered(10, 12),
            IndexRange::covered(0, 3),
            IndexRange::covered(4, 5),
            IndexRange::overlapping(6, 9),
            IndexRange::covered(13, 13),
        ];
        let out = normalize(input, None);
        assert_eq!(
            out,
            vec![
                IndexRange::covered(0, 5),
                IndexRange::overlapping(6, 9),
                IndexRange::covered(10, 13),
            ]
        );
    }

    #[test]
    fn merge_handles_u64_max() {
        let out = normalize(vec![IndexRange::covered(u64::MAX, u64::MAX), IndexRange::covered(0, 1)], None);
        assert_eq!(out.len(), 2);
    }

    #[test]
    fn coalesce_bridges_smallest_gaps_first() {
        let input = vec![
            IndexRange::covered(0, 1),
            IndexRange::covered(3, 4),   // gap 1
            IndexRange::covered(20, 21), // gap 15
            IndexRange::covered(23, 24), // gap 1
        ];
        let out = normalize(input, Some(2));
        assert_eq!(out, vec![IndexRange::overlapping(0, 4), IndexRange::overlapping(20, 24)]);
    }

    #[test]
    fn coalesce_keeps_contained_when_no_gap_is_bridged() {
        let input = vec![IndexRange::covered(0, 1), IndexRange::overlapping(2, 3), IndexRange::covered(10, 11)];
        let out = normalize(input, Some(2));
        assert_eq!(out, vec![IndexRange::overlapping(0, 3), IndexRange::covered(10, 11)]);
        let out = normalize(vec![IndexRange::covered(0, 1), IndexRange::covered(5, 6)], Some(0));
        assert_eq!(out, vec![IndexRange::overlapping(0, 6)]);
    }

    #[test]
    fn union_of_overlapping_ranges() {
        let c = IndexRange::covered;
        let o = IndexRange::overlapping;
        assert_eq!(union(vec![o(0, 10), c(3, 4), c(4, 6), o(20, 25), c(24, 30)]), vec![
            o(0, 2),
            c(3, 6),
            o(7, 10),
            o(20, 23),
            c(24, 30)
        ]);
        assert_eq!(union(vec![o(5, 9), o(0, 5), o(10, 12)]), vec![o(0, 12)]);
        assert_eq!(union(vec![c(0, u64::MAX), o(7, 9)]), vec![c(0, u64::MAX)]);
        assert_eq!(union(vec![o(0, 9), c(0, 9)]), vec![c(0, 9)]);
    }
}
