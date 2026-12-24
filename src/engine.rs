//! The tree planner: plans index ranges on any [`IndexTree`].
//!
//! Planning has three steps:
//!
//! 1. **Refine.** Cells wait in a heap ordered by [`Priority`]. The default
//!    key is provable waste: the values in a cell that cannot match. Each
//!    split classifies the cell's children as dropped, contained or undecided.
//!    Refinement stops at `refine_factor * max_ranges` kept cells, at
//!    `max_splits`, where the cost model says refining no longer pays, or when
//!    nothing is left to refine.
//! 2. **Select.** The kept cells become ranges, sorted and merged. With a cost
//!    model, every gap cheaper to scan than to skip is bridged; then the
//!    smallest gaps are bridged until at most `max_ranges` remain.
//! 3. **Emit.** The ranges come back with [`PlanStats`].
//!
//! Plans are sound for every input: every matching cell is covered, and a
//! range flagged contained holds only matches. With no budget they are exact.
//! Section curves keep each cell's box up to date step by step, so
//! classifying a child costs O(dimensions).

use std::cell::RefCell;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::curve::{Curve, OrdinalBox};
use crate::density::Density;
use crate::error::{Result, SfcError};
use crate::range::{IndexRange, Priority, RangeComputeHints};
use crate::select::select;
use crate::tree::{section_part, IndexTree, Node, Region};

/// Ranges and what it took to plan them.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Plan {
    /// Sorted, disjoint ranges covering the query.
    pub ranges: Vec<IndexRange>,
    /// Planning statistics.
    pub stats: PlanStats,
}

/// Statistics of one plan.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct PlanStats {
    /// Cells split.
    pub splits: u64,
    /// Cells classified against the query.
    pub classifications: u64,
    /// Largest number of undecided cells waiting at once.
    pub peak_heap: usize,
    /// Ranges after refinement, before Select merged or bridged them.
    pub refined_ranges: usize,
    /// Index values covered by the ranges.
    pub scanned: u128,
    /// Index values that match the query.
    pub matched: u128,
    /// Scanned values that do not match: `scanned - matched`.
    pub waste: u128,
    /// Scanned values in ranges not marked contained, which need filtering.
    pub filtered: u128,
    /// Expected records scanned, when the hints carry a density.
    pub expected_records: Option<f64>,
}

/// Plans `query` on `curve` with the tree planner. Fails if the curve has no
/// index tree.
pub fn plan(curve: &dyn Curve, query: &OrdinalBox, hints: &RangeComputeHints) -> Result<Plan> {
    let tree = curve
        .tree()
        .ok_or_else(|| SfcError::Unsupported(format!("the {} curve has no index tree", curve.family().name())))?;
    let cards = curve.cardinalities();
    let Some(query) = query.clamp_to_cards(&cards)? else {
        return Ok(Plan { ranges: Vec::new(), stats: PlanStats::default() });
    };
    let full: Vec<(u64, u64)> = cards.iter().map(|&c| (0, (c - 1) as u64)).collect();
    plan_tree(tree, full, &query, hints)
}

/// Plans several ordinal boxes on `curve` as one query: each box is planned
/// with `hints`, the ranges are merged (a value is contained if any box's
/// plan contains it), and Select applies the budget to the union. The
/// counterpart of SFCurve's `ZN.zranges` over several `ZRange`s.
pub fn plan_many(curve: &dyn Curve, queries: &[OrdinalBox], hints: &RangeComputeHints) -> Result<Plan> {
    let plans = queries.iter().map(|q| plan(curve, q, hints)).collect::<Result<Vec<_>>>()?;
    Ok(merge_plans(plans, hints, None))
}

/// The union of several plans of one curve, under `hints`'s budget. Work
/// statistics add up, `peak_heap` is the largest, and `matched` sums the
/// boxes' matches, so values in overlapping boxes count once per box and
/// `waste` is then a lower bound. `density` weighs gaps if the hints do not.
pub(crate) fn merge_plans(plans: Vec<Plan>, hints: &RangeComputeHints, density: Option<&dyn Density>) -> Plan {
    let mut stats = PlanStats::default();
    let mut all = Vec::new();
    for p in plans {
        stats.splits += p.stats.splits;
        stats.classifications += p.stats.classifications;
        stats.refined_ranges += p.stats.refined_ranges;
        stats.peak_heap = stats.peak_heap.max(p.stats.peak_heap);
        stats.matched += p.stats.matched;
        all.extend(p.ranges);
    }
    let ranges = select(crate::range::union(all), hints.max_ranges, hints.cost, hints.density.as_deref().or(density));
    stats.scanned = ranges.iter().map(IndexRange::cells).sum();
    stats.waste = stats.scanned.saturating_sub(stats.matched);
    stats.filtered = ranges.iter().filter(|r| !r.contained).map(IndexRange::cells).sum();
    stats.expected_records = hints.density.as_ref().map(|d| ranges.iter().map(|r| d.mass(r.lower, r.upper)).sum());
    Plan { ranges, stats }
}

/// A cell of the refinement: an index run with counts of the values in it.
///
/// `valid` counts the run's values that a record can take (dead cells
/// excluded); `lower` and `upper` bound how many of those match.
pub(crate) struct Cell<S> {
    pub lo: u64,
    pub hi: u64,
    pub valid: u128,
    pub lower: u128,
    pub upper: u128,
    pub depth: u32,
    pub state: S,
}

impl<S> Cell<S> {
    fn len(&self) -> u128 {
        u128::from(self.hi - self.lo) + 1
    }

    fn waste(&self) -> u128 {
        self.valid - self.upper
    }

    fn range(&self, contained: bool) -> IndexRange {
        IndexRange { lower: self.lo, upper: self.hi, contained }
    }
}

/// Anything the engine can refine: a root cell, and how a cell splits into
/// consecutive child cells in index order.
pub(crate) trait Refine {
    type State;

    fn root(&self) -> Result<Cell<Self::State>>;

    fn split(&self, cell: &Cell<Self::State>, out: &mut Vec<Cell<Self::State>>) -> Result<()>;

    /// What gaps between ranges weigh, for a refiner whose counts are not one
    /// per index value. A density in the hints comes first.
    fn density(&self) -> Option<&dyn Density> {
        None
    }

    /// What one of those counts weighs.
    fn unit(&self) -> f64 {
        1.0
    }

    /// A point to roll scratch storage back to; refiners whose states own
    /// their data need none.
    fn mark(&self) -> Mark {
        Mark::default()
    }

    /// Frees what was allocated since `mark`. Only states made after the mark
    /// may be dropped; the caller guarantees none of them is used again.
    fn reset(&self, _mark: Mark) {}
}

/// A refiner's scratch-storage position, for [`Refine::mark`].
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Mark(pub [usize; 4]);

/// Values of `region` inside `query`: the product of per-dimension overlaps.
pub(crate) fn matches(region: &[(u64, u64)], query: &OrdinalBox) -> u128 {
    region
        .iter()
        .zip(query.lo().iter().zip(query.hi()))
        .try_fold(1u128, |acc, (&(a, b), (&lo, &hi))| {
            let (lo, hi) = (a.max(lo), b.min(hi));
            (lo <= hi).then(|| acc * (u128::from(hi - lo) + 1))
        })
        .unwrap_or(0)
}

/// Heap key: larger first, ties to larger cells, then lower index.
type Key = (u128, u128, Reverse<u64>);

/// Waste in records: the provable waste, or with a density hint the cell's
/// expected records times its share of waste.
fn wasted<S>(cell: &Cell<S>, hints: &RangeComputeHints) -> f64 {
    match &hints.density {
        None => cell.waste() as f64,
        Some(d) => d.mass(cell.lo, cell.hi) * (cell.waste() as f64 / cell.valid as f64),
    }
}

/// Records the cell surely holds, which refinement can spare the filter.
fn certified<S>(cell: &Cell<S>, hints: &RangeComputeHints) -> f64 {
    match &hints.density {
        None => cell.lower as f64,
        Some(d) => d.mass(cell.lo, cell.hi) * (cell.lower as f64 / cell.valid as f64),
    }
}

fn key<S>(cell: &Cell<S>, hints: &RangeComputeHints) -> Key {
    let primary = match (hints.priority, &hints.density) {
        (Priority::Waste, None) => cell.waste(),
        // Fixed point keeps fractional record counts ordered.
        (Priority::Waste, Some(_)) => (wasted(cell, hints) * 4_294_967_296.0) as u128,
        (Priority::BreadthFirst, _) => cell.len(),
        // Optimistic until the cell is evaluated: no split removes more.
        (Priority::WastePerRange, _) => cell.waste() << LOOKAHEAD_SHIFT,
    };
    (primary, cell.len(), Reverse(cell.lo))
}

/// Fixed-point shift of lookahead scores.
const LOOKAHEAD_SHIFT: u32 = 8;

/// The lookahead score of splitting `cell` into `children`: the waste the
/// split removes, plus a quarter of what its kept children could still
/// remove, over the ranges the split adds.
fn lookahead<S>(cell: &Cell<S>, children: &[Cell<S>]) -> u128 {
    let remaining: u128 = children.iter().filter(|c| c.upper > 0).map(|c| c.waste()).sum();
    let removed = cell.waste() - remaining.min(cell.waste());
    let mut runs = 0u128;
    let mut prev_kept = false;
    for c in children {
        let kept = c.upper > 0;
        if kept && !prev_kept {
            runs += 1;
        }
        prev_kept = kept;
    }
    ((removed << LOOKAHEAD_SHIFT) + (remaining << LOOKAHEAD_SHIFT) / 4) / runs.max(1)
}

/// Times refinement may extend past its target when cells merge.
const MAX_EXTENSIONS: u32 = 8;

/// Ranges the kept cells make once touching cells merge. Kinds are ignored:
/// Select merges touching ranges of different kinds before any gap, at no
/// cost in scanning.
fn distinct_ranges<'a, S: 'a>(out: &[IndexRange], held: &[IndexRange], open: impl Iterator<Item = &'a Cell<S>>) -> u128 {
    let mut all: Vec<IndexRange> = out.iter().chain(held).copied().chain(open.map(|c| c.range(false))).collect();
    all.sort_unstable_by_key(|r| r.lower);
    all.windows(2).filter(|w| w[0].upper.checked_add(1) != Some(w[1].lower)).count()
        as u128
        + u128::from(!all.is_empty())
}

/// Refines, selects and emits a plan. `matched` is the number of values
/// matching the query, known in advance for box queries.
pub(crate) fn refine_and_select<R: Refine>(r: &R, hints: &RangeComputeHints, matched: u128) -> Result<Plan> {
    let mut stats = PlanStats { matched, ..PlanStats::default() };
    let budget = hints.max_ranges.map(|m| m.max(1));
    let unit = if hints.density.is_some() { 1.0 } else { r.unit() };
    let rho = u128::from(hints.refine_factor.max(1));
    let mut target = budget.map(|m| m as u128 * rho);
    // Extensions at most double the refinement.
    let cap = target.map_or(u128::MAX, |t| 2 * t);
    let mut extensions = 0;
    let mut last_ranges = 0u128;

    let mut out: Vec<IndexRange> = Vec::new();
    let mut held: Vec<IndexRange> = Vec::new();
    let mut cells: Vec<Option<Cell<R::State>>> = Vec::new();
    let mut heap: BinaryHeap<(Key, usize)> = BinaryHeap::new();

    let admit = |cell: Cell<R::State>,
                 out: &mut Vec<IndexRange>,
                 cells: &mut Vec<Option<Cell<R::State>>>,
                 heap: &mut BinaryHeap<(Key, usize)>| {
        if cell.upper == 0 {
            return;
        }
        if cell.lower == cell.valid {
            out.push(cell.range(true));
            return;
        }
        heap.push((key(&cell, hints), cells.len()));
        cells.push(Some(cell));
    };

    stats.classifications += 1;
    admit(r.root()?, &mut out, &mut cells, &mut heap);

    let mut children = Vec::new();
    // Lookahead: the children of cells already evaluated, by cell index.
    let mut evaluated: Vec<Option<Vec<Cell<R::State>>>> = Vec::new();
    let lookahead_on = hints.priority == Priority::WastePerRange;
    while let Some(&(_, index)) = heap.peek() {
        if let Some(t) = target {
            if (out.len() + heap.len() + held.len()) as u128 >= t {
                // Neighboring cells merge, so the kept cells may make far
                // fewer ranges than the target: on Hilbert and Peano curves
                // many do. Refine on until they make `refine_factor * M`
                // distinct ranges, a few times at most.
                let ranges = distinct_ranges(&out, &held, heap.iter().filter_map(|&(_, i)| cells[i].as_ref()));
                let goal = budget.unwrap_or(usize::MAX) as u128 * rho;
                // Stop when the goal is met, or when the last extension
                // added under a tenth more ranges: splitting is then only
                // dividing kept regions, as in a row-major interior.
                let stalled = extensions > 0 && ranges * 10 < last_ranges * 11;
                if ranges >= goal || extensions >= MAX_EXTENSIONS || stalled || t >= cap {
                    break;
                }
                extensions += 1;
                last_ranges = ranges;
                target = Some((t + (goal - ranges)).min(cap));
            }
        }
        if hints.max_splits.is_some_and(|m| stats.splits >= m) {
            break;
        }
        heap.pop();
        if lookahead_on && cells[index].as_ref().is_some_and(|c| c.waste() > 0 && c.lo < c.hi) {
            evaluated.resize_with(cells.len(), || None);
            if evaluated[index].is_none() {
                let cell = cells[index].as_ref().expect("cell is pending");
                let mut kids = Vec::new();
                r.split(cell, &mut kids)?;
                stats.classifications += kids.len() as u64;
                let score = lookahead(cell, &kids);
                let (len, lo) = (cell.len(), cell.lo);
                evaluated[index] = Some(kids);
                heap.push(((score, len, Reverse(lo)), index));
                continue;
            }
        }
        let cell = cells[index].take().expect("each cell is popped once");
        let waste = cell.waste();
        // Refining pays when the records it can drop from the scan, plus those
        // it can certify past the filter, are worth more than one more range.
        let unprofitable = hints.cost.is_some_and(|c| {
            unit * (c.per_value * wasted(&cell, hints) + c.per_filtered * certified(&cell, hints)) < c.per_range
        });
        // A cell with no waste is not refined: splitting it scans nothing
        // less. With a filter price it is, while splitting can still certify
        // some of its records and spare them the filter.
        let certifiable = cell.lower > 0 && hints.cost.is_some_and(|c| c.per_filtered > 0.0);
        let finished = waste == 0 && !certifiable;
        if finished || cell.lo == cell.hi || unprofitable || hints.precision.is_some_and(|p| cell.depth >= p) {
            held.push(cell.range(false));
            continue;
        }

        stats.splits += 1;
        children.clear();
        match evaluated.get_mut(index).and_then(Option::take) {
            Some(kids) => children.extend(kids),
            None => {
                r.split(&cell, &mut children)?;
                stats.classifications += children.len() as u64;
            }
        }
        for child in children.drain(..) {
            admit(child, &mut out, &mut cells, &mut heap);
        }
        stats.peak_heap = stats.peak_heap.max(heap.len());
    }

    out.extend(held);
    out.extend(heap.into_iter().filter_map(|(_, i)| cells[i].as_ref().map(|c| c.range(false))));
    stats.refined_ranges = out.len();
    let ranges = select(out, budget, hints.cost, hints.density.as_deref().or(r.density()));
    stats.scanned = ranges.iter().map(IndexRange::cells).sum();
    stats.waste = stats.scanned.saturating_sub(stats.matched);
    stats.filtered = ranges.iter().filter(|r| !r.contained).map(IndexRange::cells).sum();
    stats.expected_records = hints.density.as_ref().map(|d| ranges.iter().map(|r| d.mass(r.lower, r.upper)).sum());
    Ok(Plan { ranges, stats })
}

/// A raw curve's index tree against an ordinal box.
struct TreeRefine<'a> {
    tree: &'a dyn IndexTree,
    full: Vec<(u64, u64)>,
    query: OrdinalBox,
}

impl TreeRefine<'_> {
    fn cell(&self, node: Node, region: Vec<(u64, u64)>, depth: u32) -> Cell<(Node, Vec<(u64, u64)>)> {
        let m = matches(&region, &self.query);
        Cell { lo: node.lo, hi: node.hi, valid: node.len(), lower: m, upper: m, depth, state: (node, region) }
    }
}

impl Refine for TreeRefine<'_> {
    type State = (Node, Vec<(u64, u64)>);

    fn root(&self) -> Result<Cell<Self::State>> {
        Ok(self.cell(self.tree.root(), self.full.clone(), 0))
    }

    fn split(&self, cell: &Cell<Self::State>, out: &mut Vec<Cell<Self::State>>) -> Result<()> {
        let (node, region) = &cell.state;
        let mut nodes = Vec::new();
        self.tree.children(node, &mut nodes);
        let section = self.tree.section(node);
        for (k, child) in nodes.into_iter().enumerate() {
            let child_region = match section {
                Some(s) => {
                    let mut r = region.clone();
                    r[s.dim] = section_part(r[s.dim], s, k);
                    r
                }
                None => match self.tree.region(&child) {
                    Region::Exact(r) => r,
                    Region::Bound { .. } => {
                        return Err(SfcError::Unsupported("the tree planner does not plan bounding regions yet".into()))
                    }
                },
            };
            out.push(self.cell(child, child_region, cell.depth + 1));
        }
        Ok(())
    }
}

/// Plans an exact-region tree whose root region is `full` against a query
/// already clamped to it.
pub(crate) fn plan_tree(
    tree: &dyn IndexTree,
    full: Vec<(u64, u64)>,
    query: &OrdinalBox,
    hints: &RangeComputeHints,
) -> Result<Plan> {
    let matched = matches(&full, query);
    refine_and_select(&TreeRefine { tree, full, query: query.clone() }, hints, matched)
}

/// Skip-scan: the next index value at or after a given one that a matching
/// record may occupy. Built by [`matcher`], by
/// [`ComposedCurve::matcher`](crate::compose::ComposedCurve::matcher) and by
/// [`XzCurve::matcher`](crate::XzCurve::matcher).
///
/// A store reading an overlapping range can jump from a non-matching row to
/// `next(row + 1)` instead of filtering every row in between. No matching
/// value is ever skipped. Where cell counts are exact (raw curves and
/// compositions without opaque curves or extents), the value returned is the
/// next matching cell; elsewhere it is the next cell that may match.
pub struct Matcher<'a> {
    seek: Option<Box<dyn Seek + 'a>>,
}

impl<'a> Matcher<'a> {
    pub(crate) fn new(r: impl Refine + 'a) -> Self {
        Self { seek: Some(Box::new(Seeker::new(r))) }
    }

    /// A matcher that matches nothing.
    pub(crate) fn none() -> Self {
        Self { seek: None }
    }

    /// A matcher over precomputed ranges, for curves without a tree.
    pub(crate) fn over(ranges: Vec<IndexRange>) -> Self {
        Self { seek: Some(Box::new(Ranges(ranges))) }
    }

    /// A matcher for any of several queries: the smallest next value of any.
    pub(crate) fn any(matchers: Vec<Matcher<'a>>) -> Self {
        let seeks: Vec<Box<dyn Seek + 'a>> = matchers.into_iter().filter_map(|m| m.seek).collect();
        match seeks.len() {
            0 => Self::none(),
            _ => Self { seek: Some(Box::new(AnyOf(seeks))) },
        }
    }

    /// The smallest index value at or after `from` that may hold a match,
    /// or `None` if there is none.
    pub fn next(&self, from: u64) -> Result<Option<u64>> {
        match &self.seek {
            Some(s) => s.next(from),
            None => Ok(None),
        }
    }

    /// Scratch entries held by the matcher (for tests).
    #[cfg(test)]
    pub(crate) fn scratch(&self) -> usize {
        self.seek.as_ref().map_or(0, |s| s.scratch())
    }

    /// Whether a record at `index` may match.
    pub fn may_match(&self, index: u64) -> Result<bool> {
        Ok(self.next(index)? == Some(index))
    }
}

impl std::fmt::Debug for Matcher<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Matcher").field("empty", &self.seek.is_none()).finish()
    }
}

pub(crate) trait Seek {
    fn next(&self, from: u64) -> Result<Option<u64>>;

    /// Scratch entries held, for tests of bounded memory.
    #[cfg(test)]
    fn scratch(&self) -> usize {
        0
    }
}

struct AnyOf<'a>(Vec<Box<dyn Seek + 'a>>);

impl Seek for AnyOf<'_> {
    fn next(&self, from: u64) -> Result<Option<u64>> {
        let mut best: Option<u64> = None;
        for s in &self.0 {
            if let Some(v) = s.next(from)? {
                best = Some(best.map_or(v, |b| b.min(v)));
                if v == from {
                    break;
                }
            }
        }
        Ok(best)
    }
}

struct Ranges(Vec<IndexRange>);

impl Seek for Ranges {
    fn next(&self, from: u64) -> Result<Option<u64>> {
        let i = self.0.partition_point(|r| r.upper < from);
        Ok(self.0.get(i).map(|r| r.lower.max(from)))
    }
}

/// One level of a seeker's path: siblings, the one on the path, and the
/// scratch mark taken before they were made.
struct Level<S> {
    cells: Vec<Cell<S>>,
    k: usize,
    mark: Mark,
}

/// Skip-scan over a refiner. The path to the last answer is kept, so a scan
/// that moves forward resumes there instead of at the root, and leaving a
/// level frees the states made for it: memory stays bounded by the depth.
struct Seeker<R: Refine> {
    r: R,
    path: RefCell<Vec<Level<R::State>>>,
}

impl<R: Refine> Seeker<R> {
    fn new(r: R) -> Self {
        Self { r, path: RefCell::new(Vec::new()) }
    }

    fn out<S>(c: &Cell<S>) -> bool {
        c.upper == 0
    }

    fn settled<S>(c: &Cell<S>) -> bool {
        c.lower == c.valid || c.lo == c.hi
    }

    fn pop(&self, path: &mut Vec<Level<R::State>>) {
        if let Some(level) = path.pop() {
            self.r.reset(level.mark);
        }
    }

    /// Descends from the path's current cell into first children that are
    /// not out, returning the first value that may match. `None` leaves the
    /// path at the current cell, for the caller to climb on.
    fn first(&self, path: &mut Vec<Level<R::State>>) -> Result<Option<u64>> {
        loop {
            let top = path.last().expect("the path holds the root");
            let current = &top.cells[top.k];
            if Self::settled(current) {
                return Ok(Some(current.lo));
            }
            let mark = self.r.mark();
            let mut kids = Vec::new();
            self.r.split(current, &mut kids)?;
            match kids.iter().position(|c| !Self::out(c)) {
                Some(k) => path.push(Level { cells: kids, k, mark }),
                None => {
                    self.r.reset(mark);
                    return Ok(None);
                }
            }
        }
    }
}

impl<R: Refine> Seek for Seeker<R> {
    #[cfg(test)]
    fn scratch(&self) -> usize {
        self.r.mark().0.iter().sum()
    }

    /// Moves the path to the cell holding `from`; descends while cells may
    /// match; at a cell that is out, climbs to the deepest later sibling that
    /// is not, and returns its first value.
    fn next(&self, from: u64) -> Result<Option<u64>> {
        let mut path = self.path.borrow_mut();
        if path.is_empty() {
            let mark = self.r.mark();
            let root = self.r.root()?;
            path.push(Level { cells: vec![root], k: 0, mark });
        }
        let root = &path[0].cells[0];
        if from > root.hi {
            return Ok(None);
        }
        let from = from.max(root.lo);
        // Climb to the deepest level with a cell holding `from`.
        loop {
            let top = path.last_mut().expect("the path holds the root");
            if let Some(j) = top.cells.iter().position(|c| c.lo <= from && from <= c.hi) {
                top.k = j;
                break;
            }
            self.pop(&mut path);
        }
        // Descend toward `from`.
        loop {
            let top = path.last().expect("the path holds the root");
            let current = &top.cells[top.k];
            if Self::out(current) {
                break;
            }
            if Self::settled(current) {
                return Ok(Some(from));
            }
            let mark = self.r.mark();
            let mut kids = Vec::new();
            self.r.split(current, &mut kids)?;
            let k = kids.iter().position(|c| c.lo <= from && from <= c.hi).expect("children partition the run");
            path.push(Level { cells: kids, k, mark });
        }
        // Climb to the next sibling that may match.
        loop {
            let top = path.last().expect("the path holds the root");
            let later = (top.k + 1..top.cells.len()).find(|&j| !Self::out(&top.cells[j]));
            match later {
                Some(j) => {
                    path.last_mut().expect("non-empty").k = j;
                    if let Some(v) = self.first(&mut path)? {
                        return Ok(Some(v));
                    }
                }
                None if path.len() == 1 => return Ok(None),
                None => self.pop(&mut path),
            }
        }
    }
}

/// A skip-scan matcher for any of several ordinal boxes on a raw curve.
pub fn matcher_many<'a>(curve: &'a dyn Curve, queries: &[OrdinalBox]) -> Result<Matcher<'a>> {
    Ok(Matcher::any(queries.iter().map(|q| matcher(curve, q)).collect::<Result<Vec<_>>>()?))
}

/// A skip-scan matcher for an ordinal box on a raw curve with an index tree.
pub fn matcher<'a>(curve: &'a dyn Curve, query: &OrdinalBox) -> Result<Matcher<'a>> {
    let tree = curve
        .tree()
        .ok_or_else(|| SfcError::Unsupported(format!("the {} curve has no index tree", curve.family().name())))?;
    let cards = curve.cardinalities();
    let Some(query) = query.clamp_to_cards(&cards)? else {
        return Ok(Matcher::none());
    };
    let full: Vec<(u64, u64)> = cards.iter().map(|&c| (0, (c - 1) as u64)).collect();
    Ok(Matcher::new(TreeRefine { tree, full, query }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::{self, SplitMix64};
    use crate::{CompactHilbertCurve, RowMajorCurve, ZCurve};

    fn curves(shape: &[u32]) -> Vec<Box<dyn Curve>> {
        vec![
            Box::new(ZCurve::new(shape).unwrap()),
            Box::new(RowMajorCurve::new(shape).unwrap()),
            Box::new(CompactHilbertCurve::new(shape).unwrap()),
        ]
    }

    /// Sorted indices of every cell in the query, by brute force.
    fn target(curve: &dyn Curve, q: &OrdinalBox) -> Vec<u64> {
        let mut s: Vec<u64> = testkit::all_points(curve.precisions())
            .iter()
            .filter(|p| q.contains(p))
            .map(|p| curve.index(p).unwrap())
            .collect();
        s.sort_unstable();
        s
    }

    /// Least waste of any sound plan with at most `m` ranges.
    fn optimal_waste(s: &[u64], m: usize) -> u128 {
        let mut gaps: Vec<u128> = s.windows(2).filter(|w| w[1] > w[0] + 1).map(|w| u128::from(w[1] - w[0] - 1)).collect();
        gaps.sort_unstable();
        let keep = gaps.len().saturating_sub(m.saturating_sub(1));
        gaps[..keep].iter().sum()
    }

    fn assert_stats(plan: &Plan, s: &[u64]) {
        let scanned: u128 = plan.ranges.iter().map(IndexRange::cells).sum();
        assert_eq!(plan.stats.scanned, scanned);
        assert_eq!(plan.stats.matched, s.len() as u128);
        assert_eq!(plan.stats.waste, scanned - s.len() as u128);
    }

    #[test]
    fn unbounded_plans_equal_brute_force() {
        let mut rng = SplitMix64::new(101);
        for shape in testkit::SHAPES {
            for curve in curves(shape) {
                for priority in [Priority::Waste, Priority::BreadthFirst, Priority::WastePerRange] {
                    for _ in 0..25 {
                        let q = testkit::random_box(&mut rng, shape);
                        let hints = RangeComputeHints::unbounded().with_priority(priority);
                        let p = plan(curve.as_ref(), &q, &hints).unwrap();
                        testkit::assert_ranges(curve.as_ref(), &q, &p.ranges, true);
                        let s = target(curve.as_ref(), &q);
                        assert_stats(&p, &s);
                        assert_eq!(p.stats.waste, 0);
                    }
                }
            }
        }
    }

    #[test]
    fn budgets_hold_and_plans_stay_sound() {
        let mut rng = SplitMix64::new(103);
        for shape in testkit::SHAPES {
            for curve in curves(shape) {
                let d = curve.total_bits() as u128;
                for (m, rho) in [(1, 1), (2, 4), (3, 2), (5, 8)] {
                    let q = testkit::random_box(&mut rng, shape);
                    let hints = RangeComputeHints::unbounded().with_max_ranges(m).with_refine_factor(rho);
                    let p = plan(curve.as_ref(), &q, &hints).unwrap();
                    assert!(p.ranges.len() <= m);
                    testkit::assert_ranges(curve.as_ref(), &q, &p.ranges, false);
                    assert_stats(&p, &target(curve.as_ref(), &q));
                    // Theorem 6, fan-out 2: at most (2D + 1)(rho * M + 2) splits.
                    assert!(u128::from(p.stats.splits) <= (2 * d + 1) * (m as u128 * u128::from(rho) + 2));
                }
            }
        }
    }

    #[test]
    fn exhaustive_refinement_reaches_the_optimal_cover() {
        let mut rng = SplitMix64::new(107);
        for shape in [&[3u32, 3][..], &[2, 4], &[3, 2, 2], &[4, 4]] {
            for curve in curves(shape) {
                for m in [1, 2, 3, 5] {
                    let q = testkit::random_box(&mut rng, shape);
                    let s = target(curve.as_ref(), &q);
                    let hints = RangeComputeHints::unbounded().with_max_ranges(m).with_refine_factor(u32::MAX);
                    let p = plan(curve.as_ref(), &q, &hints).unwrap();
                    assert_eq!(p.stats.waste, optimal_waste(&s, m), "{curve:?} m={m} q={q:?}");
                }
            }
        }
    }

    #[test]
    fn waste_never_grows_with_more_refinement() {
        let mut rng = SplitMix64::new(109);
        let shape = [6, 6];
        for curve in curves(&shape) {
            for _ in 0..40 {
                let q = testkit::random_box(&mut rng, &shape);
                let mut last = u128::MAX;
                for rho in [1, 2, 4, 8, 16, 64] {
                    let hints = RangeComputeHints::unbounded().with_max_ranges(4).with_refine_factor(rho);
                    let w = plan(curve.as_ref(), &q, &hints).unwrap().stats.waste;
                    assert!(w <= last, "{curve:?}: waste rose from {last} to {w} at rho {rho}");
                    last = w;
                }
                let mut last = u128::MAX;
                for splits in [0, 1, 2, 4, 8, 16, 64, 256] {
                    let hints = RangeComputeHints::unbounded().with_max_ranges(4).with_max_splits(splits);
                    let p = plan(curve.as_ref(), &q, &hints).unwrap();
                    assert!(p.stats.splits <= splits);
                    assert!(p.stats.waste <= last);
                    last = p.stats.waste;
                }
            }
        }
    }

    #[test]
    fn cost_model_bridges_every_cheap_gap() {
        let mut rng = SplitMix64::new(113);
        let shape = [5, 5];
        for curve in curves(&shape) {
            for _ in 0..30 {
                let q = testkit::random_box(&mut rng, &shape);
                let hints = RangeComputeHints::unbounded().with_cost(6.0, 1.0);
                let p = plan(curve.as_ref(), &q, &hints).unwrap();
                testkit::assert_ranges(curve.as_ref(), &q, &p.ranges, false);
                for w in p.ranges.windows(2) {
                    assert!(w[1].lower - w[0].upper > 6, "{curve:?}: a gap under the break-even width survived");
                }
            }
        }
    }

    #[test]
    fn depth_cap_and_determinism() {
        let mut rng = SplitMix64::new(127);
        let shape = [4, 4];
        for curve in curves(&shape) {
            for depth in 0..=8 {
                let q = testkit::random_box(&mut rng, &shape);
                let hints = RangeComputeHints::default().with_precision(depth);
                let p = plan(curve.as_ref(), &q, &hints).unwrap();
                testkit::assert_ranges(curve.as_ref(), &q, &p.ranges, false);
                for r in p.ranges.iter().filter(|r| !r.contained) {
                    // An overlapping range is a union of cells no deeper than the cap,
                    // so its length is at least the size of a cell at that depth.
                    assert!(r.cells() >= 1u128 << (8 - depth));
                }
                assert_eq!(p, plan(curve.as_ref(), &q, &hints).unwrap());
            }
        }
    }

    #[test]
    fn edge_queries() {
        let z = ZCurve::new(&[3, 3]).unwrap();
        let outside = OrdinalBox::from_bounds(&[(9, 12), (0, 1)]).unwrap();
        let p = plan(&z, &outside, &RangeComputeHints::default()).unwrap();
        assert!(p.ranges.is_empty() && p.stats == PlanStats::default());
        let all = OrdinalBox::from_bounds(&[(0, 7), (0, 7)]).unwrap();
        let p = plan(&z, &all, &RangeComputeHints::default()).unwrap();
        assert_eq!(p.ranges, vec![IndexRange::covered(0, 63)]);
        assert_eq!((p.stats.splits, p.stats.classifications), (0, 1));
        assert!(plan(&z, &OrdinalBox::from_bounds(&[(0, 1)]).unwrap(), &RangeComputeHints::default()).is_err());
        let wide = ZCurve::new(&[32, 32]).unwrap();
        let q = OrdinalBox::from_bounds(&[(1_000_000, 9_000_000), (77, 1 << 30)]).unwrap();
        let p = plan(&wide, &q, &RangeComputeHints::default()).unwrap();
        assert!(!p.ranges.is_empty() && p.ranges.len() <= RangeComputeHints::DEFAULT_MAX_RANGES);
        assert_eq!(p.stats.matched, 8_000_001u128 * ((1u128 << 30) - 76));
    }

    #[test]
    fn beats_the_phase_1_planners_at_equal_budget() {
        let mut rng = SplitMix64::new(131);
        let shape = [8, 8];
        for curve in curves(&shape) {
            let (mut ours, mut theirs) = (0u128, 0u128);
            for _ in 0..200 {
                let q = testkit::random_box(&mut rng, &shape);
                let hints = RangeComputeHints::unbounded().with_max_ranges(8);
                ours += plan(curve.as_ref(), &q, &hints).unwrap().stats.waste;
                let phase1: u128 = curve.ranges(&q, &hints.clone().with_algorithm(crate::Algorithm::Phase1)).unwrap().iter().map(IndexRange::cells).sum();
                theirs += phase1 - target(curve.as_ref(), &q).len() as u128;
            }
            assert!(ours < theirs, "{curve:?}: tree planner waste {ours} vs Phase 1 {theirs}");
        }
    }
}
