//! The runner-up curve: an order for tables whose extremes are asked for.
//!
//! Every row has a *level* in each column: 0 if the value is ordinary, higher
//! the rarer it is. The column with the highest level is the row's *winner*;
//! the next highest is the *runner-up*. Ties go to the later column. Rows are
//! ordered by
//!
//! 1. the runner-up's level, highest first;
//! 2. the winner;
//! 3. the winner's level, highest first.
//!
//! A row that stands out in one column has an obvious place: that column's
//! leaderboard, with the most extreme rows on top. A row that stands out in two
//! belongs on two leaderboards but can be on only one, so a query for the
//! other column has to look for it elsewhere. Few rows are like that, so the
//! curve puts them all in front, where every query can read them at once.
//! That is what ordering by the runner-up's level does. Rows with no level
//! above 0 come last, as one index value.
//!
//! # What it guarantees
//!
//! The rows at level `q >= 1` or above in one column lie in at most `q + 1`
//! ranges, however many columns there are: the front of the index, where the
//! runner-up is at level `q` or above, and for each lower runner-up level the
//! head of the column's own run. Every other row in those ranges has two
//! other columns at level `q` or above.
//!
//! If the columns are independent and a share `e` of rows reaches level `q` in
//! each of `d` columns, that makes about `1 + (d - 1)(d - 2) e / 2` rows read
//! per match. So the levels should start where values are rarer than about one
//! in `d * d / 2`.
//!
//! An index value holds every row with the same winner, winner's level and
//! runner-up's level. With two columns that is a single pair of levels, and
//! the curve visits every cell of the grid once.

use crate::curve::OrdinalBox;
use crate::density::Density;
use crate::engine::{Matcher, Plan, PlanStats};
use crate::error::{Result, SfcError};
use crate::range::{IndexRange, RangeComputeHints};
use crate::select::select;

/// What the rows at one index value have in common.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Standing {
    /// The column with the highest level, the last such column on a tie.
    pub winner: usize,
    /// The winner's level.
    pub level: u64,
    /// The highest level among the other columns.
    pub runner_up_level: u64,
}

/// The runner-up curve over the levels of 2 to 64 columns. See the
/// [module documentation](self) for the order and what it guarantees.
///
/// [`compose::Extremes`](crate::compose::Extremes) puts one over user-space
/// columns and inside compositions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunnerUpCurve {
    levels: Vec<u64>,
    /// The first index of each run: one per runner-up level, highest first,
    /// and winner. A last entry holds the size.
    starts: Vec<u64>,
    /// Rows to expect below each index, out of [`Self::ROWS`] or so.
    expected: Vec<u64>,
}

impl RunnerUpCurve {
    /// Most columns supported.
    pub const MAX_COLUMNS: usize = 64;

    /// Most levels per column.
    pub const MAX_LEVELS: u64 = 64;

    /// The scale of expected row counts.
    const ROWS: f64 = (1u64 << 24) as f64;

    /// A curve over `levels.len()` columns, column `j` having levels
    /// `0..levels[j]`.
    pub fn new(levels: &[u64]) -> Result<Self> {
        let columns = 2..=Self::MAX_COLUMNS;
        if !columns.contains(&levels.len()) || levels.iter().any(|n| !(2..=Self::MAX_LEVELS).contains(n)) {
            return Err(SfcError::InvalidPrecision(format!(
                "a runner-up curve needs 2 to {} columns with 2 to {} levels each; got {levels:?}",
                Self::MAX_COLUMNS,
                Self::MAX_LEVELS
            )));
        }
        let mut curve = Self { levels: levels.to_vec(), starts: Vec::new(), expected: vec![0] };
        // The runner-up's level is one that two columns can reach.
        let mut counts = levels.to_vec();
        counts.sort_unstable();
        let tiers = counts[counts.len() - 2];
        let (mut size, mut rows) = (0, 0);
        for tier in (0..tiers).rev() {
            for (winner, &n) in levels.iter().enumerate() {
                curve.starts.push(size);
                let floor = tier + u64::from(!curve.can_tie(tier, winner));
                for level in (floor..n).rev() {
                    let share = curve.share(Standing { winner, level, runner_up_level: tier });
                    rows += (share * Self::ROWS).round().max(1.0) as u64;
                    curve.expected.push(rows);
                    size += 1;
                }
            }
        }
        curve.starts.push(size);
        Ok(curve)
    }

    /// Levels per column.
    pub fn levels(&self) -> &[u64] {
        &self.levels
    }

    /// Number of index values.
    pub fn size(&self) -> u128 {
        self.expected.len() as u128 - 1
    }

    /// The index of a row, given its level in each column.
    pub fn index(&self, row: &[u64]) -> Result<u64> {
        if row.len() != self.levels.len() {
            return Err(SfcError::DimensionMismatch { expected: self.levels.len(), actual: row.len() });
        }
        if let Some(dim) = (0..row.len()).find(|&j| row[j] >= self.levels[j]) {
            return Err(SfcError::OrdinalOutOfRange { dim, value: row[dim], max: self.levels[dim] - 1 });
        }
        let (mut winner, mut runner_up_level) = (0, 0);
        for (j, &level) in row.iter().enumerate().skip(1) {
            if level >= row[winner] {
                runner_up_level = row[winner];
                winner = j;
            } else {
                runner_up_level = runner_up_level.max(level);
            }
        }
        Ok(self.starts[self.run(runner_up_level, winner)] + self.levels[winner] - 1 - row[winner])
    }

    /// What the rows at `index` have in common.
    pub fn standing(&self, index: u64) -> Result<Standing> {
        if u128::from(index) >= self.size() {
            return Err(SfcError::IndexOutOfRange { index, max: (self.size() - 1) as u64 });
        }
        // Empty runs start where the next one does, so the last start counts.
        let run = self.starts.partition_point(|&s| s <= index) - 1;
        let d = self.levels.len();
        let winner = run % d;
        Ok(Standing {
            winner,
            level: self.levels[winner] - 1 - (index - self.starts[run]),
            runner_up_level: self.tiers() - 1 - (run / d) as u64,
        })
    }

    /// The levels that rows at `index` can have, as one inclusive interval per
    /// column.
    pub fn bounds(&self, index: u64) -> Result<Vec<(u64, u64)>> {
        Ok(self.region(self.standing(index)?).collect())
    }

    /// A row at `index`: the winner and one runner-up at their levels, and
    /// every other column at level 0.
    pub fn row(&self, index: u64) -> Result<Vec<u64>> {
        Ok(self.row_of(self.standing(index)?).collect())
    }

    /// The levels of [`row`](Self::row) for rows that stand as `s`.
    pub(crate) fn row_of(&self, s: Standing) -> impl Iterator<Item = u64> {
        let columns = 0..self.levels.len();
        let second = columns.clone().find(|&j| self.can_be_second(s, j)).expect("every cell has a runner-up");
        columns.map(move |j| match j {
            _ if j == s.winner => s.level,
            _ if j == second => s.runner_up_level,
            _ => 0,
        })
    }

    /// Plans a box of levels. Ranges cover every row whose levels can lie in
    /// `query`, and one marked contained holds no others.
    ///
    /// With a range limit, gaps are bridged where few rows are expected:
    /// standouts are taken to be rare, and rarer the more columns there are.
    /// A density hint replaces that assumption.
    pub fn plan(&self, query: &OrdinalBox, hints: &RangeComputeHints) -> Result<Plan> {
        let Some(bounds) = self.clamp(query)? else { return Ok(Plan::default()) };
        let inner: Vec<_> = bounds.iter().copied().map(Some).collect();
        let found = self.matches(&bounds, &inner);
        let mut stats = PlanStats { refined_ranges: found.len(), ..PlanStats::default() };
        stats.matched = found.iter().map(IndexRange::cells).sum();
        let density = hints.density.as_deref();
        let ranges = select(found, hints.max_ranges, hints.cost, Some(density.unwrap_or(self)));
        stats.scanned = ranges.iter().map(IndexRange::cells).sum();
        stats.waste = stats.scanned - stats.matched;
        stats.filtered = ranges.iter().filter(|r| !r.contained).map(IndexRange::cells).sum();
        stats.expected_records = density.map(|d| ranges.iter().map(|r| d.mass(r.lower, r.upper)).sum());
        Ok(Plan { ranges, stats })
    }

    /// The ranges of [`plan`](Self::plan).
    pub fn ranges(&self, query: &OrdinalBox, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        Ok(self.plan(query, hints)?.ranges)
    }

    /// A skip-scan [`Matcher`] for a box of levels.
    pub fn matcher(&self, query: &OrdinalBox) -> Result<Matcher<'_>> {
        Ok(match self.clamp(query)? {
            Some(bounds) => {
                let inner: Vec<_> = bounds.iter().copied().map(Some).collect();
                Matcher::over(self.matches(&bounds, &inner))
            }
            None => Matcher::none(),
        })
    }

    fn clamp(&self, query: &OrdinalBox) -> Result<Option<Vec<(u64, u64)>>> {
        let cards: Vec<u128> = self.levels.iter().map(|&n| u128::from(n)).collect();
        let clamped = query.clamp_to_cards(&cards)?;
        Ok(clamped.map(|q| q.lo().iter().copied().zip(q.hi().iter().copied()).collect()))
    }

    /// Runner-up levels: those that two columns can reach.
    fn tiers(&self) -> u64 {
        (self.starts.len() / self.levels.len()) as u64
    }

    /// The run of the rows that `winner` wins with a runner-up at `tier`.
    fn run(&self, tier: u64, winner: usize) -> usize {
        (self.tiers() - 1 - tier) as usize * self.levels.len() + winner
    }

    /// Whether `winner` can win at `tier` with the runner-up level with it: a
    /// column before it must reach that level, and those after it stay below.
    fn can_tie(&self, tier: u64, winner: usize) -> bool {
        self.levels[winner] > tier
            && self.levels[..winner].iter().any(|&n| n > tier)
            && (tier > 0 || winner + 1 == self.levels.len())
    }

    /// Whether column `j` can be the runner-up in rows that stand as `s`.
    fn can_be_second(&self, s: Standing, j: usize) -> bool {
        j != s.winner && self.levels[j] > s.runner_up_level && (s.level > s.runner_up_level || j < s.winner)
    }

    /// The levels each column can have in rows that stand as `s`.
    pub(crate) fn region(&self, s: Standing) -> impl Iterator<Item = (u64, u64)> + '_ {
        let second = move |j: &usize| self.can_be_second(s, *j);
        let alone = (0..self.levels.len()).filter(second).nth(1).is_none();
        let top = s.runner_up_level;
        (0..self.levels.len()).map(move |j| match j {
            _ if j == s.winner => (s.level, s.level),
            _ if second(&j) => (if alone { top } else { 0 }, top),
            // Short of the runner-up's level, for want of levels or by
            // losing a tie to the winner.
            _ => (0, (self.levels[j] - 1).min(top.saturating_sub(1))),
        })
    }

    /// Index ranges, exact and in order, of the rows whose levels can lie in
    /// `outer`; contained where they must lie in `inner`, which has `None`
    /// for a column no level of which is sure to match.
    pub(crate) fn matches(&self, outer: &[(u64, u64)], inner: &[Option<(u64, u64)>]) -> Vec<IndexRange> {
        let d = self.levels.len();
        let mut out: Vec<IndexRange> = Vec::new();
        let mut push = |r: IndexRange| match out.last_mut() {
            Some(last) if last.upper + 1 == r.lower && last.contained == r.contained => last.upper = r.upper,
            _ => out.push(r),
        };
        for (run, pair) in self.starts.windows(2).enumerate().filter(|(_, w)| w[0] < w[1]) {
            let (tier, winner) = (self.tiers() - 1 - (run / d) as u64, run % d);
            let top = self.levels[winner] - 1;
            let at = |level: u64| pair[0] + top - level;
            // Whether the other columns can match, and whether they must. It
            // depends on the winner's level only through a tie.
            let others = |level: u64| {
                let s = Standing { winner, level, runner_up_level: tier };
                let region: Vec<_> = self.region(s).collect();
                let mut rest = (0..d).filter(|&j| j != winner);
                let meet = rest.clone().all(|j| region[j].0 <= outer[j].1 && outer[j].0 <= region[j].1)
                    && rest.clone().any(|j| self.can_be_second(s, j) && outer[j].0 <= tier && tier <= outer[j].1);
                let sure = rest.all(|j| inner[j].is_some_and(|(lo, hi)| lo <= region[j].0 && region[j].1 <= hi));
                (meet, sure)
            };
            let mut scan = |from: u64, to: u64| {
                let (lo, hi) = (from.max(outer[winner].0), to.min(outer[winner].1));
                if lo > hi {
                    return;
                }
                let (meet, sure) = others(lo);
                if !meet {
                    return;
                }
                let certain = inner[winner].filter(|_| sure).map(|(a, b)| (a.max(lo), b.min(hi))).filter(|(a, b)| a <= b);
                match certain {
                    None => push(IndexRange::overlapping(at(hi), at(lo))),
                    Some((a, b)) => {
                        if b < hi {
                            push(IndexRange::overlapping(at(hi), at(b + 1)));
                        }
                        push(IndexRange::covered(at(b), at(a)));
                        if lo < a {
                            push(IndexRange::overlapping(at(a - 1), at(lo)));
                        }
                    }
                }
            };
            if top > tier {
                scan(tier + 1, top);
            }
            if self.can_tie(tier, winner) {
                scan(tier, tier);
            }
        }
        out
    }

    /// The share of rows to expect standing as `s`, for planning only. It
    /// takes the columns as independent, with one row in `d * d` at level 1 or
    /// above and half as many at each level more: the sort of data the curve
    /// is for.
    fn share(&self, s: Standing) -> f64 {
        let d = self.levels.len();
        let reaches = |j: usize, level: u64| match level {
            0 => 1.0,
            _ if level >= self.levels[j] => 0.0,
            _ => 0.5f64.powi(level as i32 - 1) / (d * d) as f64,
        };
        // The chance that columns all stay at `level` or below, or for `None`
        // below 0, which none can.
        let within = |columns: std::ops::Range<usize>, level: Option<u64>| -> f64 {
            columns.filter(|&j| j != s.winner).map(|j| level.map_or(0.0, |l| 1.0 - reaches(j, l + 1))).product()
        };
        let (tier, below) = (Some(s.runner_up_level), s.runner_up_level.checked_sub(1));
        let others = if s.level > s.runner_up_level {
            within(0..d, tier) - within(0..d, below)
        } else {
            within(s.winner + 1..d, below) * (within(0..s.winner, tier) - within(0..s.winner, below))
        };
        (reaches(s.winner, s.level) - reaches(s.winner, s.level + 1)) * others
    }

    /// Rows to expect at the index values `lo..=hi`, on a fixed scale and at
    /// least one per value.
    pub(crate) fn expected(&self, lo: u64, hi: u64) -> u64 {
        self.expected[hi as usize + 1] - self.expected[lo as usize]
    }
}

/// Rows to expect if standouts are as rare as the curve assumes.
impl Density for RunnerUpCurve {
    fn mass(&self, lo: u64, hi: u64) -> f64 {
        self.expected(lo, hi) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::SplitMix64;
    use crate::Histogram;
    use std::cmp::Reverse;

    /// Level counts small enough to enumerate every row.
    const SHAPES: &[&[u64]] = &[
        &[2, 2],
        &[4, 4],
        &[2, 5],
        &[5, 2],
        &[7, 3],
        &[3, 3, 3],
        &[2, 4, 3],
        &[5, 2, 2],
        &[2, 2, 5],
        &[4, 4, 4, 4],
        &[2, 3, 4, 5],
        &[5, 4, 3, 2],
        &[2, 6, 2, 3],
        &[2, 2, 2, 2, 2],
        &[3, 2, 4, 2, 3],
        &[2, 2, 2, 2, 2, 2, 2],
    ];

    fn rows(levels: &[u64]) -> Vec<Vec<u64>> {
        let mut out = vec![Vec::new()];
        for &n in levels {
            out = out.into_iter().flat_map(|r| (0..n).map(move |v| [r.clone(), vec![v]].concat())).collect();
        }
        out
    }

    /// The row's place by the definition: columns ranked by level, later
    /// columns first on a tie.
    fn standing(row: &[u64]) -> Standing {
        let mut ranked: Vec<usize> = (0..row.len()).collect();
        ranked.sort_by_key(|&j| Reverse((row[j], j)));
        Standing { winner: ranked[0], level: row[ranked[0]], runner_up_level: row[ranked[1]] }
    }

    fn random_box(rng: &mut SplitMix64, levels: &[u64]) -> OrdinalBox {
        let bounds: Vec<(u64, u64)> = levels
            .iter()
            .map(|&n| match rng.below(4) {
                0 => (0, n - 1),
                1 => (rng.below(n), n - 1),
                _ => {
                    let (a, b) = (rng.below(n), rng.below(n));
                    (a.min(b), a.max(b))
                }
            })
            .collect();
        OrdinalBox::from_bounds(&bounds).unwrap()
    }

    /// The box of rows at level `q` or above in column `k`.
    fn extremes(levels: &[u64], k: usize, q: u64) -> OrdinalBox {
        let bounds: Vec<(u64, u64)> =
            levels.iter().enumerate().map(|(j, &n)| (if j == k { q } else { 0 }, n - 1)).collect();
        OrdinalBox::from_bounds(&bounds).unwrap()
    }

    #[test]
    fn rows_are_ordered_by_runner_up_then_winner() {
        for levels in SHAPES {
            let c = RunnerUpCurve::new(levels).unwrap();
            // Every distinct standing is one index value, in the documented order.
            let mut all: Vec<Standing> = rows(levels).iter().map(|r| standing(r)).collect();
            all.sort_by_key(|s| (Reverse(s.runner_up_level), s.winner, Reverse(s.level)));
            all.dedup();
            assert_eq!(c.size(), all.len() as u128, "{levels:?}");
            for (i, s) in all.iter().enumerate() {
                assert_eq!(c.standing(i as u64).unwrap(), *s, "{levels:?} at {i}");
            }
            for r in rows(levels) {
                assert_eq!(c.standing(c.index(&r).unwrap()).unwrap(), standing(&r), "{levels:?} {r:?}");
            }
        }
    }

    #[test]
    fn two_columns_visit_every_cell_once() {
        for levels in SHAPES.iter().filter(|s| s.len() == 2) {
            let c = RunnerUpCurve::new(levels).unwrap();
            assert_eq!(c.size(), u128::from(levels[0] * levels[1]));
            for r in rows(levels) {
                assert_eq!(c.row(c.index(&r).unwrap()).unwrap(), r);
            }
        }
        // Both extremes first, then each column's own, and ordinary rows last.
        let c = RunnerUpCurve::new(&[3, 3]).unwrap();
        let walk: Vec<Vec<u64>> = (0..9).map(|i| c.row(i).unwrap()).collect();
        assert_eq!(walk, [[2, 2], [2, 1], [1, 2], [1, 1], [2, 0], [1, 0], [0, 2], [0, 1], [0, 0]]);
    }

    #[test]
    fn bounds_and_rows_agree_with_brute_force() {
        for levels in SHAPES {
            let c = RunnerUpCurve::new(levels).unwrap();
            let mut seen: Vec<Option<Vec<(u64, u64)>>> = vec![None; c.size() as usize];
            for r in rows(levels) {
                let b = seen[c.index(&r).unwrap() as usize].get_or_insert_with(|| r.iter().map(|&v| (v, v)).collect());
                b.iter_mut().zip(&r).for_each(|(b, &v)| *b = (b.0.min(v), b.1.max(v)));
            }
            for (i, b) in seen.into_iter().enumerate() {
                assert_eq!(c.bounds(i as u64).unwrap(), b.expect("no index value is empty"), "{levels:?} at {i}");
                assert_eq!(c.index(&c.row(i as u64).unwrap()).unwrap(), i as u64);
            }
        }
    }

    #[test]
    fn unbounded_plans_equal_brute_force() {
        let mut rng = SplitMix64::new(211);
        for levels in SHAPES {
            let c = RunnerUpCurve::new(levels).unwrap();
            for _ in 0..60 {
                let q = random_box(&mut rng, levels);
                // For each index value, whether any row in it matches and whether all do.
                let mut cells = vec![(false, true); c.size() as usize];
                for r in rows(levels) {
                    let (any, all) = &mut cells[c.index(&r).unwrap() as usize];
                    *any |= q.contains(&r);
                    *all &= q.contains(&r);
                }
                let plan = c.plan(&q, &RangeComputeHints::unbounded()).unwrap();
                let mut got = vec![(false, false); cells.len()];
                for r in &plan.ranges {
                    (r.lower..=r.upper).for_each(|i| got[i as usize] = (true, r.contained));
                }
                let want: Vec<(bool, bool)> = cells.iter().map(|&(any, all)| (any, any && all)).collect();
                assert_eq!(got, want, "{levels:?} {q:?}");
                assert_eq!((plan.stats.waste, plan.stats.matched), (0, plan.stats.scanned));
                let m = c.matcher(&q).unwrap();
                for i in 0..c.size() as u64 {
                    let next = (i..c.size() as u64).find(|&j| cells[j as usize].0);
                    assert_eq!(m.next(i).unwrap(), next, "{levels:?} {q:?} from {i}");
                }
            }
        }
    }

    #[test]
    fn budgets_hold_and_plans_stay_sound() {
        let mut rng = SplitMix64::new(223);
        for levels in SHAPES {
            let c = RunnerUpCurve::new(levels).unwrap();
            for m in [1, 2, 3, 5] {
                let q = random_box(&mut rng, levels);
                let ranges = c.ranges(&q, &RangeComputeHints::default().with_max_ranges(m)).unwrap();
                assert!(ranges.len() <= m && ranges.windows(2).all(|w| w[0].upper < w[1].lower));
                for r in rows(levels) {
                    let i = c.index(&r).unwrap();
                    let held = ranges.iter().find(|x| x.contains(i));
                    assert!(held.is_some() || !q.contains(&r), "{levels:?} m={m} {q:?} misses {r:?}");
                    assert!(!held.is_some_and(|x| x.contained) || q.contains(&r));
                }
            }
        }
    }

    /// The guarantee: `q + 1` ranges find a column's rows at level `q` or
    /// above, and whatever else they hold has two other columns there.
    #[test]
    fn any_columns_extremes_take_few_ranges() {
        for levels in SHAPES {
            let c = RunnerUpCurve::new(levels).unwrap();
            for k in 0..levels.len() {
                for q in 1..levels[k] {
                    let hints = RangeComputeHints::default().with_max_ranges(q as usize + 1);
                    let ranges = c.ranges(&extremes(levels, k, q), &hints).unwrap();
                    for r in rows(levels) {
                        let i = c.index(&r).unwrap();
                        let read = ranges.iter().any(|x| x.contains(i));
                        let others = (0..r.len()).filter(|&j| j != k && r[j] >= q).count();
                        assert!(if r[k] >= q { read } else { !read || others >= 2 }, "{levels:?} {k} {q} {r:?}");
                    }
                }
            }
        }
    }

    /// The same bound for more columns than can be enumerated, and the
    /// predicted number of rows read per match.
    #[test]
    fn the_bound_does_not_depend_on_the_number_of_columns() {
        let mut rng = SplitMix64::new(227);
        for (d, first) in [(4usize, 4u32), (8, 6), (16, 7), (32, 9), (64, 11)] {
            // Level 1 starts at one row in 2^first, and each level more is half as common.
            let levels = vec![6u64; d];
            let c = RunnerUpCurve::new(&levels).unwrap();
            let table: Vec<Vec<u64>> = (0..200_000)
                .map(|_| (0..d).map(|_| u64::from((rng.next_u64().leading_zeros() + 1).saturating_sub(first)).min(5)).collect())
                .collect();
            let index: Vec<u64> = table.iter().map(|r| c.index(r).unwrap()).collect();
            for q in [1u64, 3] {
                let (mut read, mut matched) = (0, 0);
                for k in 0..d {
                    let hints = RangeComputeHints::default().with_max_ranges(q as usize + 1);
                    let ranges = c.ranges(&extremes(&levels, k, q), &hints).unwrap();
                    assert!(ranges.len() <= q as usize + 1);
                    for (r, &i) in table.iter().zip(&index) {
                        let hit = ranges.iter().any(|x| x.contains(i));
                        assert!(hit || r[k] < q, "{d} columns: {r:?} lost");
                        read += usize::from(hit);
                        matched += usize::from(r[k] >= q);
                    }
                }
                let share = 0.5f64.powi((first + q as u32 - 1) as i32);
                let predicted = 1.0 + ((d - 1) * (d - 2)) as f64 * share / 2.0;
                let actual = read as f64 / matched as f64;
                assert!((actual / predicted - 1.0).abs() < 0.12, "{d} columns, level {q}: {actual} against {predicted}");
            }
        }
    }

    /// The shares planning assumes are those of the model it states, summed
    /// over the rows at each index value.
    #[test]
    fn expected_shares_follow_the_model() {
        for levels in SHAPES {
            let c = RunnerUpCurve::new(levels).unwrap();
            let common = 1.0 / (levels.len() * levels.len()) as f64;
            let mut shares = vec![0.0; c.size() as usize];
            for r in rows(levels) {
                let chance = r.iter().zip(*levels).map(|(&v, &n)| match v {
                    0 => 1.0 - common,
                    _ if v == n - 1 => common * 0.5f64.powi(v as i32 - 1),
                    _ => common * 0.5f64.powi(v as i32),
                });
                shares[c.index(&r).unwrap() as usize] += chance.product::<f64>();
            }
            for (i, share) in shares.iter().enumerate() {
                let got = c.share(c.standing(i as u64).unwrap());
                assert!((got - share).abs() < 1e-12, "{levels:?} at {i}: {got} for {share}");
                assert_eq!(c.expected(i as u64, i as u64), (share * RunnerUpCurve::ROWS).round().max(1.0) as u64);
            }
        }
    }

    #[test]
    fn a_tight_budget_never_buys_a_range_with_the_ordinary_rows() {
        for levels in [&[4u64; 6][..], &[10; 16], &[2; 40], &[3, 9, 2, 5]] {
            let c = RunnerUpCurve::new(levels).unwrap();
            let ordinary = c.index(&vec![0; levels.len()]).unwrap();
            assert_eq!(u128::from(ordinary), c.size() - 1, "ordinary rows come last");
            assert!(c.expected(ordinary, ordinary) > c.expected(0, ordinary - 1), "and outnumber the rest");
            for k in 0..levels.len() {
                let one = c.ranges(&extremes(levels, k, 1), &RangeComputeHints::default().with_max_ranges(1)).unwrap();
                assert!(one.len() == 1 && one[0].upper < ordinary);
            }
        }
        // A density hint overrides the built-in expectation.
        let c = RunnerUpCurve::new(&[3, 3]).unwrap();
        let (q, one) = (extremes(&[3, 3], 1, 1), RangeComputeHints::default().with_max_ranges(2));
        let ends = |h: &RangeComputeHints| c.ranges(&q, h).unwrap().iter().map(|r| (r.lower, r.upper)).collect::<Vec<_>>();
        assert_eq!(ends(&one), [(0, 3), (6, 7)]);
        let heavy = Histogram::new(9, &[1.0, 1.0, 1.0, 1.0, 9.0, 9.0, 1.0, 1.0, 1.0]).unwrap();
        assert_eq!(ends(&one.with_density(std::sync::Arc::new(heavy))), [(0, 3), (6, 7)]);
    }

    #[test]
    fn arguments_are_checked() {
        for bad in [&[][..], &[4], &[1, 4], &[4, 65], &[2; 65]] {
            assert!(RunnerUpCurve::new(bad).is_err(), "{bad:?}");
        }
        let c = RunnerUpCurve::new(&[3, 4]).unwrap();
        assert_eq!((c.levels(), c.size()), (&[3, 4][..], 12));
        assert_eq!(c.index(&[0, 4]), Err(SfcError::OrdinalOutOfRange { dim: 1, value: 4, max: 3 }));
        assert!(matches!(c.index(&[0]), Err(SfcError::DimensionMismatch { .. })));
        assert!(matches!(c.standing(12), Err(SfcError::IndexOutOfRange { .. })));
        assert!(c.bounds(12).is_err() && c.row(12).is_err());
        let outside = OrdinalBox::from_bounds(&[(3, 9), (0, 1)]).unwrap();
        assert!(c.ranges(&outside, &RangeComputeHints::default()).unwrap().is_empty());
        assert_eq!(c.matcher(&outside).unwrap().next(0).unwrap(), None);
        let flat = OrdinalBox::from_bounds(&[(0, 1)]).unwrap();
        assert!(c.plan(&flat, &RangeComputeHints::default()).is_err());
        let widest = RunnerUpCurve::new(&[64; 64]).unwrap();
        assert!(widest.size() < 1 << 18);
    }
}
