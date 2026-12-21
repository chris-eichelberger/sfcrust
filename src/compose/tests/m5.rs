//! M5 gate: user-space containment never flags a record outside the query,
//! and no hint (density, filter price, containment) loses a match. With a
//! density hint, plans scan fewer expected records at the same budget.

use std::sync::Arc;

use super::m3::corpus;
use super::m4::{extent_corpus, extent_leaves, peano_corpus};
use crate::compose::ComposedCurve;
use crate::select::total_cost;
use crate::testkit::SplitMix64;
use crate::{Containment, Density, Dimension, Histogram, IndexRange, Predicate, RangeComputeHints, Uniform, XZ2};

fn all() -> Vec<(&'static str, ComposedCurve)> {
    let mut v: Vec<_> = corpus().into_iter().map(|(n, c, _)| (n, c)).collect();
    v.extend(peano_corpus());
    v.extend(extent_corpus());
    v
}

/// A value in `[min, max]`, on a quarter-cell grid half of the time so that
/// records and query bounds meet cell edges and each other.
fn value(rng: &mut SplitMix64, d: &Dimension) -> f64 {
    if rng.below(2) == 0 {
        let steps = d.cells() * 4;
        d.min() + rng.below(steps + 1) as f64 * d.cell_width() / 4.0
    } else {
        d.min() + rng.unit() * (d.max() - d.min())
    }
}

fn interval(rng: &mut SplitMix64, d: &Dimension) -> (f64, f64) {
    let (a, b) = (value(rng, d), value(rng, d));
    (a.min(b), a.max(b))
}

/// A random record: an interval on extent leaves, a point elsewhere.
fn record(rng: &mut SplitMix64, c: &ComposedCurve) -> Vec<(f64, f64)> {
    let mut kinds = Vec::new();
    extent_leaves(c, &mut kinds);
    c.leaves()
        .iter()
        .zip(kinds)
        .map(|(d, is_extent)| match is_extent {
            true => interval(rng, d),
            false => {
                let v = value(rng, d);
                (v, v)
            }
        })
        .collect()
}

fn matches(r: &[(f64, f64)], q: &[(f64, f64)], predicate: Predicate) -> bool {
    r.iter().zip(q).all(|(&(lo, hi), &(ql, qh))| match predicate {
        Predicate::Intersects => lo <= qh && hi >= ql,
        Predicate::Within => ql <= lo && hi <= qh,
    })
}

fn hint_mix(k: usize, density: &Arc<dyn Density>) -> RangeComputeHints {
    match k % 6 {
        0 => RangeComputeHints::unbounded(),
        1 => RangeComputeHints::unbounded().with_max_ranges(2),
        2 => RangeComputeHints::default().with_max_ranges(5).with_cost(3.0, 1.0),
        3 => RangeComputeHints::default().with_max_ranges(4).with_cost(2.0, 1.0).with_filter_price(0.5),
        4 => RangeComputeHints::default().with_max_ranges(3).with_density(density.clone()),
        _ => RangeComputeHints::unbounded().with_cost(1.0, 0.5).with_filter_price(2.0).with_density(density.clone()),
    }
}

#[test]
fn user_space_containment_holds_for_every_record_and_hint() {
    let mut rng = SplitMix64::new(601);
    for (name, c) in all() {
        let skewed: Arc<dyn Density> =
            Arc::new(Histogram::new(c.size(), &[9.0, 0.0, 0.0, 1.0, 30.0, 0.0, 2.0, 0.5]).unwrap());
        let records: Vec<Vec<(f64, f64)>> = (0..400).map(|_| record(&mut rng, &c)).collect();
        let codes: Vec<u64> = records.iter().map(|r| c.index_extent(r).unwrap()).collect();
        for k in 0..18 {
            let q: Vec<(f64, f64)> = c.leaves().iter().map(|d| interval(&mut rng, d)).collect();
            let predicate = if k % 2 == 0 { Predicate::Intersects } else { Predicate::Within };
            let hints = hint_mix(k, &skewed);
            let plan = c.plan_with(&q, predicate, Some(&hints)).unwrap();
            if let Some(m) = hints.max_ranges {
                assert!(plan.ranges.len() <= m, "{name}");
            }
            for (r, &h) in records.iter().zip(&codes) {
                let hit = matches(r, &q, predicate);
                match plan.ranges.iter().find(|x| x.contains(h)) {
                    None => assert!(!hit, "{name} {predicate:?} {hints:?}: lost {r:?} for {q:?}"),
                    Some(x) if x.contained => {
                        assert!(hit, "{name} {predicate:?}: {r:?} in contained {x:?} is outside {q:?}")
                    }
                    Some(_) => {}
                }
            }
        }
    }
}

#[test]
fn unbounded_user_space_plans_split_exactly_at_cell_boundaries() {
    let mut rng = SplitMix64::new(603);
    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("t", 0.0, 7.0, 7).unwrap().into(),
        Dimension::with_cells("x", 0.0, 8.0, 8).unwrap().into(),
    ])
    .unwrap();
    for _ in 0..200 {
        let q: Vec<(f64, f64)> = c.leaves().iter().map(|d| interval(&mut rng, d)).collect();
        // A filter price makes refinement certify every whole cell.
        let plan = c.plan(&q, Some(&RangeComputeHints::unbounded().with_filter_price(1.0))).unwrap();
        let cheap = c.plan(&q, Some(&RangeComputeHints::unbounded())).unwrap();
        assert_eq!(cheap.stats.scanned, plan.stats.scanned);
        assert!(cheap.stats.filtered >= plan.stats.filtered);
        for r in &plan.ranges {
            for h in r.lower..=r.upper {
                let cells = c.invert_cells(h).unwrap();
                let meets = cells.iter().zip(&q).all(|(&(a, b), &(lo, hi))| a <= hi && b >= lo);
                let inside = cells.iter().zip(&q).all(|(&(a, b), &(lo, hi))| a >= lo && b <= hi);
                // Edge cells may hold clamped out-of-bounds records.
                let edge = c.invert_ordinals(h).unwrap().iter().zip(c.leaves()).any(|(&o, d)| o == 0 || o == d.cells() - 1);
                assert!(meets, "{h} does not meet {q:?}");
                assert_eq!(r.contained, inside && !edge, "{h}: cell {cells:?}, query {q:?}");
            }
        }
        let ordinal = c.plan(&q, Some(&RangeComputeHints::unbounded().with_containment(Containment::Ordinal))).unwrap();
        let cover = |p: &[IndexRange]| p.iter().map(IndexRange::cells).sum::<u128>();
        assert_eq!(cover(&plan.ranges), cover(&ordinal.ranges), "containment changes flags, not coverage");
        assert!(ordinal.ranges.iter().all(|r| r.contained));
        assert_eq!(plan.stats.filtered, plan.ranges.iter().filter(|r| !r.contained).map(IndexRange::cells).sum::<u128>());
    }
}

/// Records clustered in a few hot spots of a geo-temporal composition, as a
/// histogram over its index.
fn clustered(c: &ComposedCurve, rng: &mut SplitMix64, buckets: usize) -> (Vec<u64>, Histogram) {
    let hot: Vec<Vec<f64>> = (0..6).map(|_| c.leaves().iter().map(|d| value(rng, d)).collect()).collect();
    let mut counts = vec![0.0; buckets];
    let mut codes = Vec::new();
    for k in 0..20_000 {
        let centre = &hot[k % hot.len()];
        let p: Vec<f64> = c
            .leaves()
            .iter()
            .zip(centre)
            .map(|(d, &v)| (v + (rng.unit() - 0.5) * 0.08 * (d.max() - d.min())).clamp(d.min(), d.max()))
            .collect();
        let h = c.index(&p).unwrap();
        counts[(u128::from(h) * buckets as u128 / c.size()) as usize] += 1.0;
        codes.push(h);
    }
    (codes, Histogram::new(c.size(), &counts).unwrap())
}

#[test]
fn density_hint_lowers_scanned_records_at_the_same_budget() {
    let mut rng = SplitMix64::new(607);
    let c = ComposedCurve::z_order(vec![
        Dimension::new("t", 0.0, 168.0, 6).unwrap().into(),
        ComposedCurve::hilbert(vec![Dimension::longitude(7).unwrap().into(), Dimension::latitude(7).unwrap().into()])
            .unwrap()
            .into(),
    ])
    .unwrap();
    let (codes, histogram) = clustered(&c, &mut rng, 4096);
    let density: Arc<dyn Density> = Arc::new(histogram);
    let (mut plain_total, mut dense_total) = (0.0, 0.0);
    for _ in 0..60 {
        let q: Vec<(f64, f64)> = c
            .leaves()
            .iter()
            .map(|d| {
                let w = (d.max() - d.min()) * (0.1 + 0.4 * rng.unit());
                let lo = d.min() + rng.unit() * (d.max() - d.min() - w);
                (lo, lo + w)
            })
            .collect();
        for m in [16, 64] {
            let plain = c.plan(&q, Some(&RangeComputeHints::default().with_max_ranges(m))).unwrap();
            let dense = c.plan(&q, Some(&RangeComputeHints::default().with_max_ranges(m).with_density(density.clone()))).unwrap();
            assert!(dense.ranges.len() <= m);
            let records = |p: &[IndexRange]| codes.iter().filter(|&&h| p.iter().any(|r| r.contains(h))).count();
            plain_total += records(&plain.ranges) as f64;
            dense_total += records(&dense.ranges) as f64;
            let expected: f64 = plain.ranges.iter().map(|r| density.mass(r.lower, r.upper)).sum();
            assert!(dense.stats.expected_records.unwrap() <= expected * 1.05 + 1.0, "{q:?} M={m}");
            assert!(plain.stats.expected_records.is_none());
        }
    }
    assert!(dense_total < plain_total * 0.9, "with density {dense_total}, without {plain_total}");
}

#[test]
fn filter_price_never_raises_the_modelled_cost() {
    let mut rng = SplitMix64::new(609);
    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(),
        ComposedCurve::hilbert(vec![Dimension::longitude(8).unwrap().into(), Dimension::latitude(8).unwrap().into()])
            .unwrap()
            .into(),
    ])
    .unwrap();
    for _ in 0..40 {
        let q: Vec<(f64, f64)> = c.leaves().iter().map(|d| interval(&mut rng, d)).collect();
        let base = RangeComputeHints::default().with_max_ranges(32).with_cost(50.0, 1.0);
        let priced = base.clone().with_filter_price(4.0);
        let greedy = c.plan(&q, Some(&base)).unwrap();
        let dp = c.plan(&q, Some(&priced)).unwrap();
        assert!(dp.ranges.len() <= 32);
        let model = priced.cost.unwrap();
        assert!(
            total_cost(&dp.ranges, model, &Uniform) <= total_cost(&greedy.ranges, model, &Uniform) * (1.0 + 1e-9),
            "{q:?}"
        );
        assert!(dp.stats.filtered <= greedy.stats.filtered || dp.ranges.len() >= greedy.ranges.len());
    }
}

#[test]
fn xz2_user_space_containment() {
    let mut rng = SplitMix64::new(611);
    let xz = XZ2::new(6, (-180.0, 180.0), (-90.0, 90.0)).unwrap();
    let (lon, lat) = (&xz.dimensions()[0], &xz.dimensions()[1]);
    let boxes: Vec<[(f64, f64); 2]> = (0..600).map(|_| [interval(&mut rng, lon), interval(&mut rng, lat)]).collect();
    let codes: Vec<u64> = boxes.iter().map(|b| xz.index(b[0].0, b[1].0, b[0].1, b[1].1).unwrap()).collect();
    for k in 0..40 {
        let (x, y) = (interval(&mut rng, lon), interval(&mut rng, lat));
        let predicate = if k % 2 == 0 { Predicate::Intersects } else { Predicate::Within };
        for containment in [Containment::UserSpace, Containment::Ordinal] {
            let hints = RangeComputeHints::default().with_max_ranges(8 + k).with_containment(containment);
            let ranges = xz.ranges_with(&[[x.0, y.0, x.1, y.1]], predicate, &hints).unwrap();
            for (b, &h) in boxes.iter().zip(&codes) {
                let hit = matches(b, &[x, y], predicate);
                match ranges.iter().find(|r| r.contains(h)) {
                    None => assert!(!hit, "{predicate:?}: lost {b:?}"),
                    Some(r) if r.contained && containment == Containment::UserSpace => {
                        assert!(hit, "{predicate:?}: {b:?} marked contained in {x:?} x {y:?}")
                    }
                    Some(_) => {}
                }
            }
        }
    }
}
