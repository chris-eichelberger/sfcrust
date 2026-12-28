//! The tree planner: plans index ranges on any [`IndexTree`].
//!
//! Planning has three steps:
//!
//! 1. **Refine.** Split the undecided cell that comes first by [`Priority`],
//!    and classify its children as dropped, contained or undecided. The default
//!    is to go by provable waste: the values in a cell that cannot match.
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
//!
//! A heap of undecided cells gives the order of splits. Many plans do without:
//! with no budget the order makes no difference, and on plain dimensions a
//! cell always comes before the cells inside it, so the splits to make can be
//! found in any order. These plans have the ranges and statistics that a heap
//! would give, except for [`PlanStats::peak_heap`].

use std::cell::RefCell;
use std::cmp::{Ordering, Reverse};
use std::collections::{BinaryHeap, HashMap};

use crate::boxes;
use crate::curve::{Curve, OrdinalBox};
use crate::density::Density;
use crate::error::{Result, SfcError};
use crate::range::{IndexRange, Priority, RangeComputeHints};
use crate::select::{merge_adjacent, select, select_sorted};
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
    /// Largest number of undecided cells waiting at once. It depends on the
    /// order of the splits, which planning is free to choose where it makes no
    /// difference to the ranges.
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
#[derive(Clone, Copy)]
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
    /// What the refiner needs to know of a cell. Larger things go in scratch
    /// storage of the refiner's own.
    type State: Copy;

    /// A position in scratch storage, or nothing for refiners without any.
    type Mark: Copy;

    /// Whether the counts of a cell's children always add up to its own.
    const ADDS_UP: bool = false;

    fn root(&self) -> Result<Cell<Self::State>>;

    /// Hands the children of a cell to `child`, in index order. `child` must
    /// not use the refiner.
    fn split(
        &self,
        lo: u64,
        depth: u32,
        state: &Self::State,
        child: &mut impl FnMut(Cell<Self::State>),
    ) -> Result<()>;

    /// What gaps between ranges weigh, for a refiner whose counts are not one
    /// per index value. A density in the hints comes first.
    fn density(&self) -> Option<&dyn Density> {
        None
    }

    /// What one of those counts weighs.
    fn unit(&self) -> f64 {
        1.0
    }

    /// A point to roll scratch storage back to.
    fn mark(&self) -> Self::Mark;

    /// Frees what was allocated since `mark`. Only states made after the mark
    /// may be dropped; the caller guarantees none of them is used again.
    fn reset(&self, _mark: Self::Mark) {}

    /// Scratch entries in use (for tests).
    #[cfg(test)]
    fn scratch(&self) -> usize {
        0
    }
}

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

fn priority<S>(cell: &Cell<S>, hints: &RangeComputeHints) -> u128 {
    match (hints.priority, &hints.density) {
        (Priority::Waste, None) => cell.waste(),
        // Fixed point keeps fractional record counts ordered.
        (Priority::Waste, Some(_)) => (wasted(cell, hints) * 4_294_967_296.0) as u128,
        (Priority::BreadthFirst, _) => u128::from(cell.hi - cell.lo),
        // Optimistic until the cell is evaluated: no split removes more.
        (Priority::WastePerRange, _) => cell.waste() << LOOKAHEAD_SHIFT,
    }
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

/// Whether splitting `cell` is pointless.
#[inline]
fn finished<S>(cell: &Cell<S>, hints: &RangeComputeHints, unit: f64) -> bool {
    // Refining pays when the records it can drop from the scan, plus those
    // it can certify past the filter, are worth more than one more range.
    let unprofitable = hints.cost.is_some_and(|c| {
        unit * (c.per_value * wasted(cell, hints) + c.per_filtered * certified(cell, hints)) < c.per_range
    });
    // A cell with no waste is not refined: splitting it scans nothing
    // less. With a filter price it is, while splitting can still certify
    // some of its records and spare them the filter.
    let certifiable = cell.lower > 0 && hints.cost.is_some_and(|c| c.per_filtered > 0.0);
    let settled = cell.waste() == 0 && !certifiable;
    settled || cell.lo == cell.hi || unprofitable || hints.precision.is_some_and(|p| cell.depth >= p)
}

/// What becomes of a cell that may match.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Fate {
    /// Every value in it matches.
    Contained,
    /// Some values may not match, and splitting it is pointless.
    Settled,
    /// It waits to be split.
    Waiting,
}

impl Fate {
    #[inline(always)]
    fn of<S>(cell: &Cell<S>, hints: &RangeComputeHints, unit: f64) -> Self {
        if cell.lower == cell.valid {
            Self::Contained
        } else if finished(cell, hints, unit) {
            Self::Settled
        } else {
            Self::Waiting
        }
    }
}

/// Times refinement may extend past its target when cells merge.
const MAX_EXTENSIONS: u32 = 8;

/// When there are enough cells for a budget of ranges.
struct Goal {
    /// Distinct ranges wanted: `refine_factor * max_ranges`.
    ranges: u128,
    /// Kept cells at which to count the ranges.
    target: u128,
    /// The most that the target may grow to.
    cap: u128,
    extensions: u32,
    last_ranges: u128,
}

impl Goal {
    fn new(hints: &RangeComputeHints) -> Self {
        let rho = u128::from(hints.refine_factor.max(1));
        let ranges = hints.max_ranges.map_or(u128::MAX, |m| m.max(1) as u128 * rho);
        // Extensions at most double the refinement.
        Self { ranges, target: ranges, cap: ranges.saturating_mul(2), extensions: 0, last_ranges: 0 }
    }

    /// Whether to stop, now that the kept cells have reached the target and
    /// make this many distinct ranges. If not, the target grows.
    ///
    /// Neighboring cells merge, so the kept cells may make far fewer ranges
    /// than the target: on Hilbert and Peano curves many do. Refinement goes
    /// on until they make `refine_factor * max_ranges` distinct ranges, a few
    /// times at most.
    fn met(&mut self, ranges: usize) -> bool {
        let ranges = ranges as u128;
        // Stop when the goal is met, or when the last extension added under a
        // tenth more ranges: splitting is then only dividing kept regions, as
        // in a row-major interior.
        let stalled = self.extensions > 0 && ranges * 10 < self.last_ranges * 11;
        if ranges >= self.ranges || self.extensions >= MAX_EXTENSIONS || stalled || self.target >= self.cap {
            return true;
        }
        self.extensions += 1;
        self.last_ranges = ranges;
        self.target = (self.target + (self.ranges - ranges)).min(self.cap);
        false
    }
}

/// The fewest cells wanted for which [`refine_down`] beats a heap.
const MANY: u128 = 100;

/// Refines, selects and emits a plan. `matched` is the number of values
/// matching the query, known in advance for box queries.
pub(crate) fn refine_and_select<R: Refine>(r: &R, hints: &RangeComputeHints, matched: u128) -> Result<Plan> {
    let mut stats = PlanStats { matched, classifications: 1, ..PlanStats::default() };
    let unit = if hints.density.is_some() { 1.0 } else { r.unit() };
    let root = r.root()?;
    // A heap always works. The other ways can be faster, and give the same
    // ranges and statistics, except for the most cells waiting at once.
    let quick = if hints.max_splits.is_some() || hints.priority == Priority::WastePerRange {
        None
    } else if hints.max_ranges.is_none() {
        Some(refine_all(r, &root, hints, unit, &mut stats)?)
    } else if R::ADDS_UP && hints.density.is_none() && Goal::new(hints).target >= MANY {
        refine_down(r, &root, hints, unit, &mut stats)?
    } else {
        None
    };
    let refined = match quick {
        Some(ranges) => ranges,
        // Counts of index values take one word, unless scaled up.
        None if r.density().is_none() && hints.density.is_none() && hints.priority != Priority::WastePerRange => {
            refine_best::<R, 3>(r, root, hints, unit, &mut stats)?
        }
        None => refine_best::<R, 4>(r, root, hints, unit, &mut stats)?,
    };
    let ranges = select_sorted(refined, hints.max_ranges, hints.cost, hints.density.as_deref().or(r.density()));
    stats.scanned = ranges.iter().map(IndexRange::cells).sum();
    stats.waste = stats.scanned.saturating_sub(stats.matched);
    stats.filtered = ranges.iter().filter(|r| !r.contained).map(IndexRange::cells).sum();
    stats.expected_records = hints.density.as_ref().map(|d| ranges.iter().map(|r| d.mass(r.lower, r.upper)).sum());
    Ok(Plan { ranges, stats })
}

/// Distinct ranges the kept cells make once touching cells merge. Kinds are
/// ignored: Select merges touching ranges of different kinds before any gap,
/// at no cost in scanning.
fn distinct_ranges(kept: impl Iterator<Item = IndexRange>) -> usize {
    let mut end = None;
    kept.filter(|r| end.replace(r.upper).map_or(true, |end| end + 1 != r.lower)).count()
}

/// A cell on the heap. The largest key goes first: that of the highest
/// priority, then of the longest cell, then of the first one in the index.
///
/// The key is one number of `N` words, three if the priority fits in one word
/// and four if not.
#[derive(Clone, Copy)]
struct Entry<const N: usize> {
    key: [u64; N],
    /// Where the cell is in the list of cells.
    at: usize,
}

impl<const N: usize> Entry<N> {
    fn new(priority: u128, lo: u64, hi: u64, at: usize) -> Self {
        let mut key = [0; N];
        key[N - 1] = !lo;
        key[N - 2] = hi - lo;
        key[N - 3] = priority as u64;
        if N > 3 {
            key[0] = (priority >> 64) as u64;
        }
        debug_assert!(N > 3 || priority >> 64 == 0, "the priority needs two words");
        Self { key, at }
    }

    /// Whether this key is smaller. Sifting asks nothing as often, and the
    /// answer is hard to foresee, so this takes no branches.
    #[inline(always)]
    fn below(&self, other: &Self) -> bool {
        self.key.iter().zip(&other.key).rev().fold(false, |below, (a, b)| (a < b) | ((a == b) & below))
    }
}

impl<const N: usize> Ord for Entry<N> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key.cmp(&other.key)
    }
}

impl<const N: usize> PartialOrd for Entry<N> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
    #[inline(always)]
    fn lt(&self, other: &Self) -> bool {
        self.below(other)
    }
    #[inline(always)]
    fn le(&self, other: &Self) -> bool {
        !other.below(self)
    }
    #[inline(always)]
    fn gt(&self, other: &Self) -> bool {
        other.below(self)
    }
    #[inline(always)]
    fn ge(&self, other: &Self) -> bool {
        !self.below(other)
    }
}

impl<const N: usize> PartialEq for Entry<N> {
    fn eq(&self, other: &Self) -> bool {
        self.key == other.key
    }
}

impl<const N: usize> Eq for Entry<N> {}

/// Refines the cell of the largest key, again and again, until enough cells
/// are kept. See [`Entry`] for `N`.
fn refine_best<R: Refine, const N: usize>(
    r: &R,
    root: Cell<R::State>,
    hints: &RangeComputeHints,
    unit: f64,
    stats: &mut PlanStats,
) -> Result<Vec<IndexRange>> {
    /// A cell, and where the one after it in the index is. Those that cannot
    /// match are left out.
    #[derive(Clone, Copy)]
    struct Link<S> {
        cell: Cell<S>,
        next: usize,
    }
    /// The kept cells in index order. The first takes the place of the root.
    fn in_order<S>(cells: &[Link<S>]) -> impl Iterator<Item = IndexRange> + '_ {
        let links = std::iter::successors(cells.first(), |c| cells.get(c.next));
        links.map(|c| &c.cell).filter(|c| c.upper > 0).map(|c| c.range(c.lower == c.valid))
    }
    const NONE: usize = usize::MAX;

    let mut goal = Goal::new(hints);
    let entry = |c: &Cell<R::State>, at: usize| Entry::<N>::new(priority(c, hints), c.lo, c.hi, at);
    let mut heap = BinaryHeap::new();
    if root.upper > 0 && root.lower < root.valid {
        heap.push(entry(&root, 0));
    }
    let mut kept = usize::from(root.upper > 0);
    let mut cells = vec![Link { cell: root, next: NONE }];
    // The children to go on the heap.
    let mut fresh = Vec::new();

    // Lookahead: the children of cells already evaluated, by cell index.
    let mut evaluated: HashMap<usize, Vec<Cell<R::State>>> = HashMap::new();
    let lookahead_on = hints.priority == Priority::WastePerRange;
    while let Some(&Entry { at: index, .. }) = heap.peek() {
        if kept as u128 >= goal.target && goal.met(distinct_ranges(in_order(&cells))) {
            break;
        }
        if hints.max_splits.is_some_and(|m| stats.splits >= m) {
            break;
        }
        let Link { cell, next } = cells[index];
        if lookahead_on && cell.waste() > 0 && cell.lo < cell.hi && !evaluated.contains_key(&index) {
            let mut children = Vec::new();
            r.split(cell.lo, cell.depth, &cell.state, &mut |c| children.push(c))?;
            stats.classifications += children.len() as u64;
            let score = lookahead(&cell, &children);
            *heap.peek_mut().expect("the heap holds the cell") = Entry::new(score, cell.lo, cell.hi, index);
            evaluated.insert(index, children);
            continue;
        }
        if finished(&cell, hints, unit) {
            heap.pop();
            continue;
        }

        stats.splits += 1;
        // The first child that is kept takes the place of its parent.
        let mut last: Option<usize> = None;
        let mut place = |c: Cell<R::State>| {
            if c.upper == 0 {
                return;
            }
            let at = match last {
                None => index,
                Some(before) => {
                    let at = cells.len();
                    cells[before].next = at;
                    cells.push(Link { cell: c, next });
                    kept += 1;
                    at
                }
            };
            cells[at].cell = c;
            last = Some(at);
            if c.lower < c.valid {
                fresh.push(entry(&c, at));
            }
        };
        match evaluated.remove(&index) {
            Some(children) => children.into_iter().for_each(place),
            None => r.split(cell.lo, cell.depth, &cell.state, &mut |c| {
                stats.classifications += 1;
                place(c);
            })?,
        }
        if last.is_none() {
            cells[index].cell.upper = 0;
            kept -= 1;
        }
        // A child takes its parent's place on the heap as well. It is often
        // the next to be split, and then moves little.
        match fresh.pop() {
            Some(child) => *heap.peek_mut().expect("the heap holds the cell") = child,
            None => drop(heap.pop()),
        }
        heap.extend(fresh.drain(..));
        stats.peak_heap = stats.peak_heap.max(heap.len());
    }
    stats.refined_ranges = kept;
    Ok(merge_adjacent(in_order(&cells).collect()))
}

/// Adds a range that comes before those in `out`, which run from the end of
/// the index to its start. Merges it with the last one if they touch and are
/// of the same kind.
#[inline(always)]
fn push_before(out: &mut Vec<IndexRange>, r: IndexRange) {
    match out.last_mut() {
        Some(next) if next.contained == r.contained && next.lower - 1 == r.upper => next.lower = r.lower,
        _ => out.push(r),
    }
}

/// Refines every cell that refining can improve. With no budget, the order
/// makes no difference. So this goes from the end of the index to its start,
/// and holds only the cells on the way to the current one.
fn refine_all<R: Refine>(
    r: &R,
    root: &Cell<R::State>,
    hints: &RangeComputeHints,
    unit: f64,
    stats: &mut PlanStats,
) -> Result<Vec<IndexRange>> {
    struct Held<S, M> {
        lo: u64,
        hi: u64,
        depth: u32,
        fate: Fate,
        state: S,
        /// The scratch in use once the cell and its siblings were made. What
        /// lies past that belongs to siblings already done.
        mark: M,
    }
    let hold = |stack: &mut Vec<Held<R::State, R::Mark>>, c: &Cell<R::State>, mark: R::Mark| {
        if c.upper > 0 {
            let fate = Fate::of(c, hints, unit);
            stack.push(Held { lo: c.lo, hi: c.hi, depth: c.depth, fate, state: c.state, mark });
        }
    };
    let mut out: Vec<IndexRange> = Vec::new();
    let mut stack = Vec::new();
    hold(&mut stack, root, r.mark());
    while let Some(cell) = stack.pop() {
        if cell.fate != Fate::Waiting {
            stats.refined_ranges += 1;
            let contained = cell.fate == Fate::Contained;
            push_before(&mut out, IndexRange { lower: cell.lo, upper: cell.hi, contained });
            continue;
        }
        r.reset(cell.mark);
        stats.splits += 1;
        let first = stack.len();
        r.split(cell.lo, cell.depth, &cell.state, &mut |c| {
            stats.classifications += 1;
            hold(&mut stack, &c, cell.mark);
        })?;
        let mark = r.mark();
        stack[first..].iter_mut().for_each(|c| c.mark = mark);
        stats.peak_heap = stats.peak_heap.max(stack.len());
    }
    out.reverse();
    Ok(out)
}

/// Refines like [`refine_best`], without a heap, where counts add up.
///
/// There a cell's key is always larger than its children's. So the cells to
/// split are the ones with the largest keys of all, and it makes no
/// difference when each is split. This splits every cell down to a threshold,
/// going through the index, and lowers the threshold until there are enough
/// cells. Then it finds the split after which refinement stops, and takes
/// back all splits with smaller keys.
///
/// The thresholds are guesses, on which only the time depends. `None` if one
/// was so far off that a heap is the better way.
fn refine_down<R: Refine>(
    r: &R,
    root: &Cell<R::State>,
    hints: &RangeComputeHints,
    unit: f64,
    stats: &mut PlanStats,
) -> Result<Option<Vec<IndexRange>>> {
    /// The order of [`Entry`]'s keys.
    type Key = (u64, u64, Reverse<u64>);

    /// A cell that may match.
    #[derive(Clone, Copy)]
    struct Held<S> {
        /// Its priority, one less than its length, and its first value.
        key: Key,
        hi: u64,
        depth: u32,
        fate: Fate,
        /// How many parts the last round split it into, if it did.
        parts: u8,
        state: S,
    }
    impl<S> Held<S> {
        fn lo(&self) -> u64 {
            self.key.2 .0
        }
    }
    let hold = |c: &Cell<R::State>| Held {
        // Below 2^64: a cell with waste has fewer matches than values, and
        // one that is kept has some.
        key: (priority(c, hints) as u64, c.hi - c.lo, Reverse(c.lo)),
        hi: c.hi,
        depth: c.depth,
        fate: Fate::of(c, hints, unit),
        parts: 0,
        state: c.state,
    };
    /// Visits the cells that are kept if the last round only made the splits
    /// with keys from `cut` on. Returns how many distinct ranges they make.
    fn visit_kept<S: Copy>(cells: &[Held<S>], cut: Option<Key>, mut visit: impl FnMut(&Held<S>)) -> usize {
        let mut ranges = 0;
        // Where the kept cell after the current one starts.
        let mut next = None;
        for c in cells {
            let lo = c.lo();
            // A kept cell comes before those it was split into.
            if next.is_some_and(|next| lo >= next) || (c.parts > 0 && cut.map_or(true, |cut| c.key >= cut)) {
                continue;
            }
            ranges += usize::from(next.map_or(true, |next| c.hi != next - 1));
            next = Some(lo);
            visit(c);
        }
        ranges
    }

    let mut goal = Goal::new(hints);
    if root.upper == 0 {
        return Ok(Some(Vec::new()));
    }
    // The kept cells from the end of the index to its start, and before them
    // those that the last round split to make them.
    let mut cells = vec![hold(root)];
    let mut kept = 1;
    // The priorities of the cells that wait.
    let mut waiting: Vec<u64> = cells.iter().filter(|c| c.fate == Fate::Waiting).map(|c| c.key.0).collect();
    // The keys of the splits that added a cell; twice if they added two.
    let mut added: Vec<Key> = Vec::new();
    // The last split to make, if not all of the last round's.
    let mut cut = None;
    let mut stack = Vec::new();
    let (mut splits, mut parts, mut most_waiting) = (0, 0, waiting.len());
    'rounds: while goal.target > kept as u128 && !waiting.is_empty() {
        // As many splits as there are cells missing add about as many cells.
        // With fewer cells waiting, all are split, and some of their children:
        // where only edges are left, a quarter of the priority makes twice the
        // cells. Fall short rather than go too far.
        let missing = goal.target - kept as u128;
        let threshold = if missing <= waiting.len() as u128 {
            *waiting.select_nth_unstable_by(missing as usize - 1, |a, b| b.cmp(a)).1
        } else {
            let doublings = (goal.target / (kept as u128 * 3)).checked_ilog2().unwrap_or(0).min(3);
            waiting.iter().min().expect("cells wait") >> (2 * doublings)
        };
        let limit = usize::try_from(goal.target.saturating_mul(4)).unwrap_or(usize::MAX);

        let mut next = Vec::with_capacity(cells.len() + 2 * missing.min(1 << 16) as usize);
        waiting.clear();
        for &c in cells.iter().filter(|c| c.parts == 0) {
            if c.fate != Fate::Waiting || c.key.0 < threshold {
                if c.fate == Fate::Waiting {
                    waiting.push(c.key.0);
                }
                next.push(c);
                continue;
            }
            // The last child is next, and stays out of the stack.
            let mut turn = Some(c);
            while let Some(mut c) = turn.take().or_else(|| stack.pop()) {
                if c.fate == Fate::Waiting && c.key.0 >= threshold {
                    let mut of = 0;
                    r.split(c.lo(), c.depth, &c.state, &mut |child| {
                        of += 1;
                        if child.upper > 0 {
                            if let Some(sibling) = turn.replace(hold(&child)) {
                                stack.push(sibling);
                                added.push(c.key);
                            }
                        }
                    })?;
                    c.parts = of;
                    if kept + added.len() > limit {
                        return Ok(None);
                    }
                } else if c.fate == Fate::Waiting {
                    waiting.push(c.key.0);
                }
                next.push(c);
            }
        }
        cells = next;
        most_waiting = most_waiting.max(waiting.len());
        // Refinement may stop with the split that brings the cells to the
        // target.
        while (kept + added.len()) as u128 >= goal.target {
            let nth = goal.target as usize - kept - 1;
            cut = Some(*added.select_nth_unstable_by(nth, |a, b| b.cmp(a)).1);
            let mut reached = 0;
            let ranges = visit_kept(&cells, cut, |_| reached += 1);
            if goal.met(ranges) {
                break 'rounds;
            }
            // A split into three may have gone past the new target already.
            // Then the ranges count again after the next cell, split or not.
            if reached as u128 >= goal.target {
                return Ok(None);
            }
        }
        cut = None;
        for c in cells.iter().filter(|c| c.parts > 0) {
            splits += 1;
            parts += u64::from(c.parts);
        }
        kept += added.len();
        added.clear();
        if waiting.is_empty() {
            cells.retain(|c| c.parts == 0);
        }
    }
    let mut out = Vec::with_capacity(kept);
    let mut refined = 0;
    visit_kept(&cells, cut, |c| {
        refined += 1;
        push_before(&mut out, IndexRange { lower: c.lo(), upper: c.hi, contained: c.fate == Fate::Contained });
    });
    if let Some(cut) = cut {
        for c in cells.iter().filter(|c| c.parts > 0 && c.key >= cut) {
            splits += 1;
            parts += u64::from(c.parts);
        }
    }
    stats.splits += splits;
    stats.classifications += parts;
    stats.refined_ranges = refined;
    stats.peak_heap = most_waiting;
    out.reverse();
    Ok(Some(out))
}

/// A raw curve's index tree against an ordinal box.
struct TreeRefine<'a> {
    tree: &'a dyn IndexTree,
    full: Vec<(u64, u64)>,
    query: OrdinalBox,
    /// The boxes of the cells made so far, one after the other.
    boxes: RefCell<Vec<(u64, u64)>>,
    /// Room for a node's children.
    nodes: RefCell<Vec<Node>>,
}

impl<'a> TreeRefine<'a> {
    fn new(tree: &'a dyn IndexTree, full: Vec<(u64, u64)>, query: OrdinalBox) -> Self {
        Self { tree, full, query, boxes: RefCell::default(), nodes: RefCell::default() }
    }

    /// The cell of a node whose box is the last one made.
    fn cell(&self, node: Node, boxes: &[(u64, u64)], depth: u32) -> Cell<(Node, usize)> {
        let at = boxes.len() - self.full.len();
        let m = matches(&boxes[at..], &self.query);
        Cell { lo: node.lo, hi: node.hi, valid: node.len(), lower: m, upper: m, depth, state: (node, at) }
    }
}

impl Refine for TreeRefine<'_> {
    /// A node, and where its box is.
    type State = (Node, usize);
    type Mark = usize;

    fn root(&self) -> Result<Cell<Self::State>> {
        let mut boxes = self.boxes.borrow_mut();
        boxes.extend(&self.full);
        Ok(self.cell(self.tree.root(), &boxes, 0))
    }

    fn split(
        &self,
        _: u64,
        depth: u32,
        &(node, at): &Self::State,
        child: &mut impl FnMut(Cell<Self::State>),
    ) -> Result<()> {
        let (mut nodes, mut boxes) = (self.nodes.borrow_mut(), self.boxes.borrow_mut());
        nodes.clear();
        self.tree.children(&node, &mut nodes);
        let section = self.tree.section(&node);
        for (k, &part) in nodes.iter().enumerate() {
            match section {
                Some(s) => {
                    let side = boxes.len() + s.dim;
                    boxes.extend_from_within(at..at + self.full.len());
                    boxes[side] = section_part(boxes[side], s, k);
                }
                None => match self.tree.region(&part) {
                    Region::Exact(r) => boxes.extend(r),
                    Region::Bound { .. } => {
                        return Err(SfcError::Unsupported("the tree planner does not plan bounding regions yet".into()))
                    }
                },
            }
            child(self.cell(part, &boxes, depth + 1));
        }
        Ok(())
    }

    fn mark(&self) -> usize {
        self.boxes.borrow().len()
    }

    fn reset(&self, mark: usize) {
        self.boxes.borrow_mut().truncate(mark);
    }

    #[cfg(test)]
    fn scratch(&self) -> usize {
        self.mark()
    }
}

/// What every way of planning must agree on: all but the most cells waiting.
#[cfg(test)]
pub(crate) fn agreed(plan: Plan) -> Plan {
    Plan { stats: PlanStats { peak_heap: 0, ..plan.stats }, ranges: plan.ranges }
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
    let quick = tree
        .shortcut()
        .and_then(|s| boxes::plan(s.0, &full, &boxes::ordinal_kinds(&full, query), hints, matched));
    quick.unwrap_or_else(|| refine_and_select(&TreeRefine::new(tree, full, query.clone()), hints, matched))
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
struct Level<S, M> {
    cells: Vec<Cell<S>>,
    k: usize,
    mark: M,
}

/// Skip-scan over a refiner. The path to the last answer is kept, so a scan
/// that moves forward resumes there instead of at the root, and leaving a
/// level frees the states made for it: memory stays bounded by the depth.
struct Seeker<R: Refine> {
    r: R,
    path: RefCell<Vec<Level<R::State, R::Mark>>>,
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

    fn pop(&self, path: &mut Vec<Level<R::State, R::Mark>>) {
        if let Some(level) = path.pop() {
            self.r.reset(level.mark);
        }
    }

    /// Descends from the path's current cell into first children that are
    /// not out, returning the first value that may match. `None` leaves the
    /// path at the current cell, for the caller to climb on.
    fn first(&self, path: &mut Vec<Level<R::State, R::Mark>>) -> Result<Option<u64>> {
        loop {
            let top = path.last().expect("the path holds the root");
            let current = &top.cells[top.k];
            if Self::settled(current) {
                return Ok(Some(current.lo));
            }
            let mark = self.r.mark();
            let mut kids = Vec::new();
            self.r.split(current.lo, current.depth, &current.state, &mut |c| kids.push(c))?;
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
        self.r.scratch()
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
            self.r.split(current.lo, current.depth, &current.state, &mut |c| kids.push(c))?;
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
    Ok(Matcher::new(TreeRefine::new(tree, full, query)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::{self, SplitMix64};
    use crate::{CompactHilbertCurve, CurveFamily, PeanoCurve, RowMajorCurve, ZCurve};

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

    /// An index where every value is out, may match, surely matches, or is
    /// dead. Its cells split into two to four parts at random places.
    struct Shuffled {
        seed: u64,
        /// How many values before each one are valid, surely match, and may.
        before: Vec<[u128; 3]>,
        /// Whether bounds get tighter from a cell to its children, down to
        /// cells that may match with children that cannot.
        loose: bool,
    }

    impl Shuffled {
        fn new(rng: &mut SplitMix64, loose: bool) -> Self {
            let (len, longest) = (1 + rng.below(600), 1 + rng.below(20));
            let kinds = [[1, 0, 0], [1, 0, 0], [1, 0, 1], [1, 1, 1], [1, 1, 1], [0, 0, 0]];
            let mut before = vec![[0; 3]];
            while before.len() as u64 <= len {
                let kind: [u128; 3] = kinds[rng.below(6) as usize];
                for _ in 0..=rng.below(longest) {
                    let last = before[before.len() - 1];
                    before.push([0, 1, 2].map(|k| last[k] + kind[k]));
                }
            }
            Self { seed: rng.next_u64(), before, loose }
        }

        /// The random numbers that belong to a cell.
        fn rng(&self, lo: u64, hi: u64) -> SplitMix64 {
            SplitMix64::new(self.seed ^ lo << 32 ^ hi)
        }

        fn cell(&self, lo: u64, hi: u64, depth: u32) -> Cell<u64> {
            let (a, b) = (self.before[lo as usize], self.before[hi as usize + 1]);
            let [valid, lower, upper] = [0, 1, 2].map(|k| b[k] - a[k]);
            let off = if self.loose { u128::from(self.rng(!lo, hi).below(1 + (hi - lo) / 2)) } else { 0 };
            Cell { lo, hi, valid, lower: lower.saturating_sub(off), upper: valid.min(upper + off), depth, state: hi }
        }
    }

    impl Refine for Shuffled {
        /// The last value of the cell.
        type State = u64;
        type Mark = ();

        fn mark(&self) {}

        fn root(&self) -> Result<Cell<u64>> {
            Ok(self.cell(0, self.before.len() as u64 - 2, 0))
        }

        fn split(&self, lo: u64, depth: u32, &hi: &u64, child: &mut impl FnMut(Cell<u64>)) -> Result<()> {
            let mut rng = self.rng(lo, hi);
            let mut first = lo;
            for _ in 0..1 + rng.below(3) {
                if first < hi {
                    let last = first + rng.below(hi - first);
                    child(self.cell(first, last, depth + 1));
                    first = last + 1;
                }
            }
            child(self.cell(first, hi, depth + 1));
            Ok(())
        }
    }

    /// Refinement at its plainest: the kept cells in index order, and at each
    /// step the one with the largest key.
    fn refine_plainly<R: Refine>(r: &R, hints: &RangeComputeHints) -> Plan {
        struct Kept<S> {
            cell: Cell<S>,
            score: u128,
            waits: bool,
            children: Option<Vec<Cell<S>>>,
        }
        let keep = |cell: Cell<R::State>| {
            (cell.upper > 0).then(|| Kept {
                cell,
                score: priority(&cell, hints),
                waits: cell.lower < cell.valid,
                children: None,
            })
        };
        let (mut stats, mut goal) = (PlanStats::default(), Goal::new(hints));
        let mut kept: Vec<Kept<R::State>> = keep(r.root().unwrap()).into_iter().collect();
        while let Some(at) = (0..kept.len())
            .filter(|&k| kept[k].waits)
            .max_by_key(|&k| (kept[k].score, kept[k].cell.hi - kept[k].cell.lo, Reverse(k)))
        {
            let ranges = distinct_ranges(kept.iter().map(|k| k.cell.range(false)));
            let enough = kept.len() as u128 >= goal.target && goal.met(ranges);
            if enough || hints.max_splits.is_some_and(|most| stats.splits >= most) {
                break;
            }
            let cell = kept[at].cell;
            let mut evaluate = || {
                let mut children = Vec::new();
                r.split(cell.lo, cell.depth, &cell.state, &mut |c| children.push(c)).unwrap();
                stats.classifications += children.len() as u64;
                children
            };
            let ahead = hints.priority == Priority::WastePerRange && cell.waste() > 0 && cell.lo < cell.hi;
            if ahead && kept[at].children.is_none() {
                let children = evaluate();
                kept[at].score = lookahead(&cell, &children);
                kept[at].children = Some(children);
            } else if finished(&cell, hints, 1.0) {
                kept[at].waits = false;
            } else {
                let children = kept[at].children.take().unwrap_or_else(evaluate);
                stats.splits += 1;
                kept.splice(at..=at, children.into_iter().filter_map(keep));
                stats.peak_heap = stats.peak_heap.max(kept.iter().filter(|k| k.waits).count());
            }
        }
        stats.refined_ranges = kept.len();
        let ranges = kept.iter().map(|k| k.cell.range(k.cell.lower == k.cell.valid)).collect();
        Plan { ranges: merge_adjacent(ranges), stats }
    }

    #[test]
    fn every_way_of_refining_gives_the_same_cells() {
        type Way<'a> = dyn Fn(&mut PlanStats) -> Result<Option<Vec<IndexRange>>> + 'a;
        fn refine(way: &Way) -> Option<Plan> {
            let mut stats = PlanStats::default();
            way(&mut stats).unwrap().map(|ranges| Plan { ranges, stats })
        }
        let mut rng = SplitMix64::new(133);
        let (mut quick, mut gave_up) = (0, 0);
        for trial in 0..200 {
            let r = Shuffled::new(&mut rng, trial % 3 == 0);
            let root = r.root().unwrap();
            for budget in testkit::BUDGETS {
                for hints in testkit::every_hint(u128::from(root.hi) + 1, budget) {
                    let plain = Some(refine_plainly(&r, &hints));
                    let heap = refine(&|s| refine_best::<_, 4>(&r, root, &hints, 1.0, s).map(Some));
                    assert_eq!(plain, heap, "{hints:?}");
                    if hints.density.is_none() && hints.priority != Priority::WastePerRange {
                        let heap = refine(&|s| refine_best::<_, 3>(&r, root, &hints, 1.0, s).map(Some));
                        assert_eq!(plain, heap, "{hints:?}");
                    }
                    // The other ways have no use for limits and for scores
                    // that change.
                    if hints.max_splits.is_some() || hints.priority == Priority::WastePerRange {
                        continue;
                    }
                    let plain = plain.map(agreed);
                    if budget.0.is_none() {
                        let all = refine(&|s| refine_all(&r, &root, &hints, 1.0, s).map(Some));
                        assert_eq!(plain, all.map(agreed), "{hints:?}");
                    } else if hints.density.is_none() && !r.loose {
                        match refine(&|s| refine_down(&r, &root, &hints, 1.0, s)) {
                            None => gave_up += 1,
                            down => {
                                quick += 1;
                                assert_eq!(plain, down.map(agreed), "{hints:?}");
                            }
                        }
                    }
                }
            }
        }
        // Both happen. Cells that split into many parts make giving up likely.
        assert!(gave_up > 100 && gave_up * 5 < quick, "gave up {gave_up} times, and not {quick} times");
    }

    #[test]
    fn goals_move_on_while_kept_cells_merge() {
        let hints = RangeComputeHints::unbounded().with_max_ranges(3).with_refine_factor(4);
        let mut goal = Goal::new(&hints);
        assert_eq!(goal.target, 12);
        // Five of the twelve cells merged with others, so five more are due.
        assert!(!goal.met(7));
        assert_eq!(goal.target, 17);
        // Two more ranges were worth it, but one more after that is not.
        assert!(!goal.met(9));
        assert_eq!(goal.target, 20);
        assert!(goal.met(9));
        // Goals at most double.
        let mut goal = Goal::new(&hints);
        assert!(!goal.met(1) && !goal.met(2));
        assert_eq!(goal.target, 24);
        assert!(goal.met(11));
        assert!(Goal::new(&hints).met(12));
    }

    /// Plans through the tree of a curve, with a heap if `heap` is set.
    fn plan_by_tree(curve: &dyn Curve, q: &OrdinalBox, hints: &RangeComputeHints, heap: bool) -> Plan {
        let full: Vec<(u64, u64)> = curve.cardinalities().iter().map(|&c| (0, (c - 1) as u64)).collect();
        let matched = matches(&full, q);
        let mut hints = hints.clone();
        if heap {
            hints.max_splits = hints.max_splits.or(Some(u64::MAX));
        }
        refine_and_select(&TreeRefine::new(curve.tree().unwrap(), full, q.clone()), &hints, matched).unwrap()
    }

    #[test]
    fn shortcuts_plan_as_trees_do() {
        let mut rng = SplitMix64::new(137);
        let wide: [&[u32]; 8] =
            [&[64], &[32, 32], &[1, 63], &[40, 3], &[21, 21, 21], &[1, 1, 62], &[1, 20, 2, 30], &[7; 5]];
        for shape in testkit::SHAPES.iter().chain(&wide) {
            let small = shape.iter().sum::<u32>() <= 12;
            let mut all = curves(shape);
            if shape.len() < 4 {
                all.push(Box::new(PeanoCurve::new(shape.len(), 2).unwrap()));
            }
            for curve in all {
                let quick = match curve.family() {
                    CurveFamily::Peano => false,
                    CurveFamily::CompactHilbert => shape.len() < 5,
                    _ => true,
                };
                assert_eq!(curve.tree().unwrap().shortcut().is_some(), quick);
                let cards = curve.cardinalities();
                let small = small || !quick && shape.len() < 4;
                for budget in testkit::BUDGETS.into_iter().filter(|b| small || b.0.is_some()) {
                    for hints in testkit::every_hint(curve.size(), budget) {
                        let bounds: Vec<(u64, u64)> = cards
                            .iter()
                            .map(|&c| {
                                let mut end = || (u128::from(rng.next_u64()) % c) as u64 >> rng.below(3);
                                let (a, b) = (end(), end());
                                (a.min(b), a.max(b))
                            })
                            .collect();
                        let q = OrdinalBox::from_bounds(&bounds).unwrap();
                        let ours = plan(curve.as_ref(), &q, &hints).unwrap();
                        let heap = plan_by_tree(curve.as_ref(), &q, &hints, true);
                        assert_eq!(agreed(plan_by_tree(curve.as_ref(), &q, &hints, false)), agreed(heap.clone()));
                        // On a heap, the shortcut makes no difference at all.
                        if hints.max_splits.is_some() || hints.priority == Priority::WastePerRange {
                            assert_eq!(ours, heap, "{curve:?} {q:?} {hints:?}");
                        } else {
                            assert_eq!(agreed(ours), agreed(heap), "{curve:?} {q:?} {hints:?}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn long_plans_and_scans_keep_scratch_space_flat() {
        let curve = ZCurve::new(&[12, 12]).unwrap();
        let q = OrdinalBox::from_bounds(&[(77, 3001), (1234, 4001)]).unwrap();
        let full = vec![(0, 4095); 2];
        // One path, with two boxes of two sides at each of 24 levels.
        let path = 2 * (1 + 2 * 24);
        let r = TreeRefine::new(curve.tree().unwrap(), full, q.clone());
        let p = refine_and_select(&r, &RangeComputeHints::unbounded(), matches(&r.full, &q)).unwrap();
        assert!(p.stats.splits > 5000 && r.scratch() <= path, "{} splits, scratch {}", p.stats.splits, r.scratch());
        let m = matcher(&curve, &q).unwrap();
        let (mut h, mut calls) = (0, 0);
        while let Some(v) = m.next(h).unwrap() {
            assert!(m.scratch() <= path, "scratch grew to {}", m.scratch());
            (h, calls) = (v + 1 + v % 501, calls + 1);
        }
        assert!(calls > 5000, "{calls} calls");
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
