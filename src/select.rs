//! Select: turns refined ranges into at most `max_ranges` output ranges.
//!
//! Every range is weighed by its expected records, from the density hint or
//! one per index value. Without a filter price the greedy rule is optimal:
//! bridge every gap cheaper to scan than to seek past, then the lightest gaps
//! until the cap holds. With a filter price γ, bridging also costs the
//! filtering of every record in the merged range, contained parts included,
//! so the rule becomes a dynamic program over runs of at most
//! [`WINDOW`] neighboring ranges, with the cap enforced by a Lagrangian
//! price per range.

use crate::density::{Density, Uniform};
use crate::range::{CostModel, IndexRange};

/// Most consecutive refined ranges the dynamic program merges into one.
pub(crate) const WINDOW: usize = 32;

/// Bisection steps for the per-range price under a cap.
const BISECTIONS: usize = 20;

/// Sorts, merges touching ranges of the same kind, bridges and caps.
pub(crate) fn select(
    mut ranges: Vec<IndexRange>,
    max_ranges: Option<usize>,
    cost: Option<CostModel>,
    density: Option<&dyn Density>,
) -> Vec<IndexRange> {
    ranges.sort_unstable_by_key(|r| r.lower);
    select_sorted(merge_adjacent(ranges), max_ranges, cost, density)
}

/// [`select`] for ranges in index order, with touching ones of the same kind
/// already merged.
pub(crate) fn select_sorted(
    merged: Vec<IndexRange>,
    max_ranges: Option<usize>,
    cost: Option<CostModel>,
    density: Option<&dyn Density>,
) -> Vec<IndexRange> {
    debug_assert!(merged.windows(2).all(|w| w[0].upper < w[1].lower), "ranges out of order");
    let density = density.unwrap_or(&Uniform);
    let max = max_ranges.map(|m| m.max(1));
    let greedy = |ranges: Vec<IndexRange>| {
        let bridged = match cost {
            Some(c) => bridge_cheap(ranges, c, density),
            None => ranges,
        };
        match max {
            Some(m) => coalesce_by(bridged, m, density),
            None => bridged,
        }
    };
    match cost {
        Some(c) if c.per_filtered > 0.0 => match max {
            None => optimal(&merged, c, density),
            // The Lagrangian price can skip past the cap, so the partitions on
            // both sides of it are cut down greedily and compared with the
            // greedy rule itself; the cheapest wins.
            Some(m) => capped(&merged, c, m, density)
                .into_iter()
                .map(|g| coalesce_by(g, m, density))
                .chain([greedy(merged)])
                .min_by(|a, b| total_cost(a, c, density).total_cmp(&total_cost(b, c, density)))
                .unwrap_or_default(),
        },
        _ => greedy(merged),
    }
}

/// What reading `ranges` costs under the model.
pub(crate) fn total_cost(ranges: &[IndexRange], cost: CostModel, density: &dyn Density) -> f64 {
    ranges
        .iter()
        .map(|r| {
            let m = density.mass(r.lower, r.upper);
            cost.per_range + cost.per_value * m + if r.contained { 0.0 } else { cost.per_filtered * m }
        })
        .sum()
}

pub(crate) fn merge_adjacent(sorted: Vec<IndexRange>) -> Vec<IndexRange> {
    let mut out: Vec<IndexRange> = Vec::with_capacity(sorted.len());
    for r in sorted {
        if let Some(last) = out.last_mut() {
            if last.contained == r.contained && last.upper.checked_add(1) == Some(r.lower) {
                last.upper = r.upper;
                continue;
            }
        }
        out.push(r);
    }
    out
}

fn join(a: IndexRange, b: IndexRange) -> IndexRange {
    let gapless = a.upper + 1 == b.lower;
    IndexRange { lower: a.lower, upper: b.upper, contained: a.contained && b.contained && gapless }
}

/// Records in the gap between consecutive ranges.
fn gap(a: &IndexRange, b: &IndexRange, density: &dyn Density) -> f64 {
    if a.upper + 1 >= b.lower {
        0.0
    } else {
        density.mass(a.upper + 1, b.lower - 1)
    }
}

/// Bridges every gap whose records cost less to scan than one seek.
fn bridge_cheap(ranges: Vec<IndexRange>, cost: CostModel, density: &dyn Density) -> Vec<IndexRange> {
    let mut out: Vec<IndexRange> = Vec::with_capacity(ranges.len());
    for r in ranges {
        if let Some(last) = out.last_mut() {
            if cost.per_value * gap(last, &r, density) < cost.per_range {
                *last = join(*last, r);
                continue;
            }
        }
        out.push(r);
    }
    out
}

/// Bridges the lightest gaps until at most `max` ranges remain; ties go to
/// the narrower gap, then the lower one. A bridged range is contained only if
/// all its parts were and no gap was bridged.
pub(crate) fn coalesce_by(ranges: Vec<IndexRange>, max: usize, density: &dyn Density) -> Vec<IndexRange> {
    if ranges.len() <= max {
        return ranges;
    }
    let mut gaps: Vec<(f64, u64, usize)> = ranges
        .windows(2)
        .enumerate()
        .map(|(i, w)| (gap(&w[0], &w[1], density), w[1].lower - w[0].upper - 1, i))
        .collect();
    // Which gaps are the lightest matters, but not their order.
    let lightest = ranges.len() - max;
    if lightest < gaps.len() {
        gaps.select_nth_unstable_by(lightest, |a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    }
    let mut bridge = vec![false; ranges.len() - 1];
    for &(_, _, i) in &gaps[..lightest] {
        bridge[i] = true;
    }
    let mut out = Vec::with_capacity(max);
    let mut current = ranges[0];
    for (i, r) in ranges.into_iter().enumerate().skip(1) {
        if bridge[i - 1] {
            current = join(current, r);
        } else {
            out.push(current);
            current = r;
        }
    }
    out.push(current);
    out
}

/// Costs of reading consecutive refined ranges as one range: `at(i, k)` is
/// the group of the `k + 1` ranges ending at `i`, for `k < WINDOW`.
struct GroupCosts {
    costs: Vec<f64>,
}

impl GroupCosts {
    fn new(ranges: &[IndexRange], cost: CostModel, density: &dyn Density) -> Self {
        let mut costs = vec![f64::INFINITY; ranges.len() * WINDOW];
        for i in 0..ranges.len() {
            for k in 0..WINDOW.min(i + 1) {
                let j = i - k;
                let records = density.mass(ranges[j].lower, ranges[i].upper);
                let filtered = if k == 0 && ranges[j].contained { 0.0 } else { records };
                costs[i * WINDOW + k] = cost.per_range + cost.per_value * records + cost.per_filtered * filtered;
            }
        }
        Self { costs }
    }

    fn at(&self, i: usize, k: usize) -> f64 {
        self.costs[i * WINDOW + k]
    }
}

/// The cheapest partition into runs of at most [`WINDOW`] ranges, each run
/// priced at `penalty` more per range. Returns its groups as `(first, last)`.
fn partition(n: usize, costs: &GroupCosts, penalty: f64) -> Vec<(usize, usize)> {
    let mut best = vec![f64::INFINITY; n + 1];
    let mut from = vec![0usize; n + 1];
    best[0] = 0.0;
    for i in 1..=n {
        for k in (0..WINDOW.min(i)).rev() {
            let j = i - 1 - k;
            let c = best[j] + costs.at(i - 1, k) + penalty;
            if c < best[i] {
                best[i] = c;
                from[i] = j;
            }
        }
    }
    let mut groups = Vec::new();
    let mut i = n;
    while i > 0 {
        groups.push((from[i], i - 1));
        i = from[i];
    }
    groups.reverse();
    groups
}

/// Minimum-cost selection under α, β and γ, uncapped.
fn optimal(ranges: &[IndexRange], cost: CostModel, density: &dyn Density) -> Vec<IndexRange> {
    build(ranges, &partition(ranges.len(), &GroupCosts::new(ranges, cost, density), 0.0))
}

/// Selections under a cap of `max` ranges. A per-range price λ is bisected
/// to the smallest that meets the cap; the partitions on both sides of it
/// are returned, the one above the cap to be cut down greedily.
fn capped(ranges: &[IndexRange], cost: CostModel, max: usize, density: &dyn Density) -> Vec<Vec<IndexRange>> {
    if ranges.is_empty() {
        return vec![Vec::new()];
    }
    let total = density.mass(ranges[0].lower, ranges[ranges.len() - 1].upper);
    let (mut lo, mut hi) = (0.0, (cost.per_value + cost.per_filtered) * total + cost.per_range + 1.0);
    let costs = GroupCosts::new(ranges, cost, density);
    let n = ranges.len();
    let mut over = partition(n, &costs, lo);
    let mut fit = partition(n, &costs, hi);
    if over.len() <= max || fit.len() > max {
        return vec![build(ranges, &over), build(ranges, &fit)];
    }
    for _ in 0..BISECTIONS {
        let mid = (lo + hi) / 2.0;
        let g = partition(n, &costs, mid);
        if g.len() == max {
            return vec![build(ranges, &g)];
        }
        if g.len() < max {
            hi = mid;
            fit = g;
        } else {
            lo = mid;
            over = g;
        }
    }
    vec![build(ranges, &fit), build(ranges, &over)]
}

fn build(ranges: &[IndexRange], groups: &[(usize, usize)]) -> Vec<IndexRange> {
    groups.iter().map(|&(j, i)| ranges[j + 1..=i].iter().fold(ranges[j], |acc, &r| join(acc, r))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::density::Histogram;
    use crate::testkit::SplitMix64;

    fn total(out: &[IndexRange], cost: CostModel, density: &dyn Density) -> f64 {
        total_cost(out, cost, density)
    }

    /// Every partition into consecutive groups, by brute force.
    fn brute(ranges: &[IndexRange], cost: CostModel, max: usize, density: &dyn Density) -> f64 {
        let n = ranges.len();
        (0u32..1 << (n - 1))
            .filter(|cuts| (cuts.count_ones() as usize) < max)
            .map(|cuts| {
                let mut out = vec![ranges[0]];
                for (k, &r) in ranges.iter().enumerate().skip(1) {
                    if cuts & (1 << (k - 1)) != 0 {
                        out.push(r);
                    } else {
                        let last = out.pop().unwrap();
                        out.push(join(last, r));
                    }
                }
                total(&out, cost, density)
            })
            .fold(f64::INFINITY, f64::min)
    }

    fn random_ranges(rng: &mut SplitMix64, n: usize) -> Vec<IndexRange> {
        let mut at = rng.below(5);
        (0..n)
            .map(|_| {
                let lo = at + rng.below(20);
                let hi = lo + rng.below(10);
                at = hi + 2;
                IndexRange { lower: lo, upper: hi, contained: rng.below(3) > 0 }
            })
            .collect()
    }

    #[test]
    fn caps_bridge_the_lightest_gaps_and_the_first_of_equal_ones() {
        let mut rng = SplitMix64::new(505);
        let h = Histogram::new(1300, &[5.0, 0.0, 0.0, 0.5, 40.0, 1.0, 0.0, 9.0, 2.0]).unwrap();
        for trial in 0..120 {
            let ranges = random_ranges(&mut rng, 1 + trial % 40);
            for density in [&Uniform as &dyn Density, &h] {
                let weigh = |&k: &usize| {
                    let (a, b) = (ranges[k - 1], ranges[k]);
                    (gap(&a, &b, density), b.lower - a.upper, k)
                };
                let mut gaps: Vec<usize> = (1..ranges.len()).collect();
                gaps.sort_by(|a, b| weigh(a).partial_cmp(&weigh(b)).unwrap());
                for max in 1..=ranges.len() + 1 {
                    let bridged = &gaps[..ranges.len().saturating_sub(max)];
                    let mut expected = vec![ranges[0]];
                    for (k, &r) in ranges.iter().enumerate().skip(1) {
                        let r = if bridged.contains(&k) { join(expected.pop().unwrap(), r) } else { r };
                        expected.push(r);
                    }
                    assert_eq!(coalesce_by(ranges.clone(), max, density), expected, "{ranges:?} in {max}");
                }
            }
        }
    }

    #[test]
    fn dynamic_program_is_optimal_without_a_cap() {
        let mut rng = SplitMix64::new(501);
        let h = Histogram::new(400, &[5.0, 0.0, 0.5, 40.0, 1.0, 0.0, 9.0, 2.0]).unwrap();
        for trial in 0..200 {
            let ranges = random_ranges(&mut rng, 2 + trial % 9);
            let cost = CostModel { per_range: 1.0 + rng.below(30) as f64, per_value: 0.1 * rng.below(10) as f64, per_filtered: 0.5 + rng.below(4) as f64 };
            for density in [&Uniform as &dyn Density, &h] {
                let got = optimal(&ranges, cost, density);
                assert!((total(&got, cost, density) - brute(&ranges, cost, usize::MAX, density)).abs() < 1e-6);
                assert_eq!(got.first().unwrap().lower, ranges[0].lower);
                assert_eq!(got.last().unwrap().upper, ranges.last().unwrap().upper);
            }
        }
    }

    #[test]
    fn capped_selection_meets_the_cap_and_is_near_optimal() {
        let mut rng = SplitMix64::new(503);
        let mut worst = 1.0f64;
        for trial in 0..200 {
            let ranges = random_ranges(&mut rng, 3 + trial % 8);
            let cost = CostModel { per_range: 1.0 + rng.below(20) as f64, per_value: 0.2, per_filtered: 1.0 + rng.below(3) as f64 };
            let m = 1 + rng.below(ranges.len() as u64 - 1) as usize;
            let got = select(ranges.clone(), Some(m), Some(cost), None);
            assert!(got.len() <= m);
            let best = brute(&ranges, cost, m, &Uniform);
            let mine = total(&got, cost, &Uniform);
            assert!(mine + 1e-9 >= best);
            worst = worst.max(mine / best);
            // Never worse than the greedy rule, which ignores the filter price.
            let greedy = select(ranges.clone(), Some(m), Some(CostModel { per_filtered: 0.0, ..cost }), None);
            assert!(mine <= total(&greedy, cost, &Uniform) + 1e-9, "trial {trial}");
        }
        assert!(worst < 1.25, "worst ratio to the optimum {worst}");
    }

    #[test]
    fn greedy_bridging_weighs_gaps_by_density() {
        let ranges = vec![IndexRange::covered(0, 9), IndexRange::covered(30, 39), IndexRange::covered(60, 69)];
        // The gap 10..29 is empty and 40..59 is dense.
        let h = Histogram::new(80, &[10.0, 0.0, 0.0, 10.0, 50.0, 0.0, 10.0, 0.0]).unwrap();
        let cost = CostModel { per_range: 5.0, per_value: 1.0, per_filtered: 0.0 };
        let uniform = select(ranges.clone(), None, Some(cost), None);
        assert_eq!(uniform.len(), 3);
        let weighted = select(ranges.clone(), None, Some(cost), Some(&h));
        assert_eq!(weighted, [IndexRange::overlapping(0, 39), IndexRange::covered(60, 69)]);
        let capped = select(ranges, Some(2), None, Some(&h));
        assert_eq!(capped, [IndexRange::overlapping(0, 39), IndexRange::covered(60, 69)]);
    }

    #[test]
    fn filter_price_keeps_contained_runs_apart() {
        // Bridging the one-value gap would force 200 contained values through
        // the filter.
        let ranges = vec![IndexRange::covered(0, 99), IndexRange::covered(101, 200)];
        let cost = CostModel { per_range: 10.0, per_value: 1.0, per_filtered: 0.5 };
        assert_eq!(select(ranges.clone(), None, Some(CostModel { per_filtered: 0.0, ..cost }), None).len(), 1);
        assert_eq!(select(ranges.clone(), None, Some(cost), None), ranges);
        assert_eq!(select(ranges, Some(1), Some(cost), None), [IndexRange::overlapping(0, 200)]);
    }

    #[test]
    fn window_limit_falls_back_to_the_greedy_cap() {
        let ranges: Vec<IndexRange> = (0..200).map(|k| IndexRange::covered(k * 3, k * 3 + 1)).collect();
        let cost = CostModel { per_range: 1.0, per_value: 1.0, per_filtered: 1.0 };
        let out = select(ranges, Some(2), Some(cost), None);
        assert_eq!(out.len(), 2);
        assert_eq!((out[0].lower, out[1].upper), (0, 598));
    }
}
