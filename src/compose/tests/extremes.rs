//! Extremes components against brute force.

use std::collections::BTreeMap;

use super::m3::{cells, custom};
use super::m4::{extent, extent_leaves, records, satisfies, user};
use super::m6::merged_runs;
use crate::compose::{part, Component, ComposedCurve, DiagnosticKind, Extremes, HullPlanner, QueryProfile, Tiling};
use crate::testkit::SplitMix64;
use crate::{Containment, Density, Dimension, Histogram, IndexRange, Predicate, RangeComputeHints, SfcError, TileSystem};

/// Columns whose level `o` holds the values `[o, o + 1)`, and level 0 all
/// below 1.
fn extremes(prefix: &str, levels: &[u64]) -> Component {
    let column = |(j, &n): (usize, &u64)| {
        let thresholds: Vec<f64> = (1..n).map(|t| t as f64).collect();
        Dimension::with_levels(format!("{prefix}{j}"), &thresholds).unwrap()
    };
    Extremes::new(levels.iter().enumerate().map(column).collect()).unwrap().into()
}

/// Extremes alone and under each kind of parent, and whether counts are exact.
fn corpus() -> Vec<(&'static str, ComposedCurve, bool)> {
    let x = || extremes("x", &[3, 4, 2]);
    let t = |n| cells("t", n);
    let nested = ComposedCurve::z_order(vec![cells("u", 3), x()]).unwrap();
    vec![
        ("RM(X)", ComposedCurve::row_major(vec![x()]).unwrap(), true),
        ("RM(t5, X)", ComposedCurve::row_major(vec![t(5), x()]).unwrap(), true),
        ("RM(X, t5)", ComposedCurve::row_major(vec![x(), t(5)]).unwrap(), true),
        ("Z(X, t8)", ComposedCurve::z_order(vec![x(), t(8)]).unwrap(), true),
        ("Z(X of 8 values, t8)", ComposedCurve::z_order(vec![extremes("x", &[2, 4]), t(8)]).unwrap(), true),
        ("H(t8, X): dead cells", ComposedCurve::hilbert(vec![t(8), x()]).unwrap(), true),
        ("H(X of 16 values, t16)", ComposedCurve::hilbert(vec![extremes("x", &[4, 4]), t(16)]).unwrap(), true),
        ("P(X, t9): dead cells", ComposedCurve::peano(vec![x(), t(9)]).unwrap(), true),
        ("H(t4, Z(u3, X)): misaligned", ComposedCurve::hilbert(vec![t(4), nested.into()]).unwrap(), true),
        ("RM(X, Y)", ComposedCurve::row_major(vec![x(), extremes("y", &[2, 2, 2])]).unwrap(), true),
        ("Z(X, E(a4))", ComposedCurve::z_order(vec![x(), extent(&[("a", 4)])]).unwrap(), false),
        ("Z(opaque(a4, b2), Y)", ComposedCurve::z_order(vec![
            custom(&[2, 1], false, vec![cells("a", 4), cells("b", 2)]).into(),
            extremes("y", &[3, 2, 2]),
        ]).unwrap(), false),
        ("opaque(X of 16 values, t4)", custom(&[4, 2], false, vec![extremes("x", &[4, 4]), t(4)]), false),
    ]
}

/// Bounds on cell edges and inside cells, some infinite.
fn query(rng: &mut SplitMix64, c: &ComposedCurve) -> Vec<(f64, f64)> {
    c.leaves()
        .iter()
        .map(|d| {
            let (a, b) = (rng.below(d.cells()), rng.below(d.cells()));
            let (lo, hi) = (a.min(b) as f64, a.max(b) as f64 + 1.0);
            match rng.below(5) {
                0 => (f64::NEG_INFINITY, f64::INFINITY),
                1 | 2 => (lo, f64::INFINITY),
                3 => (lo + 0.25, hi - 0.25),
                _ => (lo, hi - 1e-9),
            }
        })
        .collect()
}

/// For every index value a record takes, whether any record there can match
/// and whether all must, as far as leaves holding points tell.
fn truth(c: &ComposedCurve, recs: &[(u64, Vec<(u64, u64)>)], q: &[(f64, f64)], containment: Containment) -> BTreeMap<u64, (bool, bool)> {
    let outer: Vec<_> = c.leaves().iter().zip(q).map(|(d, q)| d.ordinal_interval(q.0, q.1).unwrap().unwrap()).collect();
    let inner: Vec<_> = match containment {
        Containment::Ordinal => outer.iter().copied().map(Some).collect(),
        Containment::UserSpace => c.leaves().iter().zip(q).map(|(d, q)| d.certain_interval(q.0, q.1).unwrap()).collect(),
    };
    let mut boxes = Vec::new();
    extent_leaves(c, &mut boxes);
    let mut out = BTreeMap::new();
    for (h, r) in recs {
        let (any, all) = out.entry(*h).or_insert((false, true));
        *any |= satisfies(r, &outer, Predicate::Intersects);
        *all &= (0..r.len()).all(|j| boxes[j] || inner[j].is_some_and(|(a, b)| a <= r[j].0 && r[j].1 <= b));
    }
    out
}

fn hit(ranges: &[IndexRange], h: u64) -> Option<bool> {
    ranges.iter().find(|r| r.contains(h)).map(|r| r.contained)
}

#[test]
fn plans_and_matchers_agree_with_brute_force() {
    let mut rng = SplitMix64::new(501);
    for (name, c, exact) in corpus() {
        let recs: Vec<(u64, Vec<(u64, u64)>)> =
            records(&c).into_iter().map(|r| (c.index_extent(&user(&r)).unwrap(), r)).collect();
        for k in 0..40 {
            let q = query(&mut rng, &c);
            let containment = if k % 2 == 0 { Containment::UserSpace } else { Containment::Ordinal };
            let truth = truth(&c, &recs, &q, containment);
            let base = RangeComputeHints::unbounded().with_containment(containment);
            let plan = c.plan(&q, Some(&base)).unwrap();
            for (h, (any, all)) in &truth {
                let got = hit(&plan.ranges, *h);
                assert!(got.is_some() || !any, "{name}: {h} lost for {q:?}");
                assert!(got != Some(true) || *all, "{name}: {h} wrongly certified for {q:?}");
                assert!(!exact || got.is_some() == *any, "{name}: {h} read for nothing, for {q:?}");
            }
            if exact {
                assert_eq!(plan.stats.matched, truth.values().filter(|t| t.0).count() as u128, "{name}");
                // With a price on filtering, whatever can be certified is.
                let priced = c.ranges(&q, Some(&base.clone().with_cost(0.0, 1.0).with_filter_price(1.0))).unwrap();
                for (h, (any, all)) in &truth {
                    assert_eq!(hit(&priced, *h), any.then_some(*any && *all), "{name}: {h} for {q:?}");
                }
            }
            for hints in [
                base.clone().with_max_ranges(1),
                base.clone().with_max_ranges(3).with_refine_factor(1),
                base.clone().with_max_ranges(6).with_priority(crate::Priority::WastePerRange),
                base.clone().with_max_ranges(5).with_cost(2.0, 1.0).with_filter_price(0.5),
            ] {
                let ranges = c.ranges(&q, Some(&hints)).unwrap();
                assert!(ranges.len() <= hints.max_ranges.unwrap() && ranges.windows(2).all(|w| w[0].upper < w[1].lower));
                assert_eq!(ranges, part::plan_eager(&c, &q, Predicate::Intersects, &hints).unwrap().ranges, "{name}");
                for plan in [&ranges, &part::plan_forcing_oracle(&c, &q, &hints).unwrap().ranges] {
                    for (h, (any, all)) in &truth {
                        let got = hit(plan, *h);
                        assert!((got.is_some() || !any) && (got != Some(true) || *all), "{name}: {h} for {q:?}, {hints:?}");
                    }
                }
            }
            let m = c.matcher(&q, Predicate::Intersects).unwrap();
            for from in 0..c.size() as u64 {
                let next = truth.range(from..).find(|(_, t)| t.0).map(|(h, _)| *h);
                let got = m.next(from).unwrap();
                // Short of the next match there can only be values no record takes.
                let empty = !exact || got.map_or(true, |g| truth.get(&g).map_or(true, |t| t.0));
                assert!(got.unwrap_or(u64::MAX) <= next.unwrap_or(u64::MAX) && empty, "{name}: {got:?} from {from}");
            }
        }
    }
}

#[test]
fn indices_round_trip() {
    for (name, c, exact) in corpus() {
        for (h, r) in records(&c).into_iter().map(|r| (c.index_extent(&user(&r)).unwrap(), r)) {
            if exact {
                assert_eq!(c.index(&c.invert(h).unwrap()).unwrap(), h, "{name}");
                assert_eq!(c.index_ordinals(&c.invert_ordinals(h).unwrap()).unwrap(), h, "{name}");
            }
            for ((lo, hi), (a, b)) in user(&r).into_iter().zip(c.invert_cells(h).unwrap()) {
                assert!(a <= lo && hi <= b, "{name}: {r:?} outside its cell");
            }
        }
    }
    // Low values, high values and values that are not numbers have a place.
    let c = ComposedCurve::row_major(vec![extremes("x", &[3, 3])]).unwrap();
    assert_eq!(c.index(&[-1e300, 0.5]), c.index(&[0.0, 0.0]));
    assert_eq!(c.index(&[1e300, 0.0]), c.index(&[2.0, 0.0]));
    assert_eq!(c.index_lenient(&[f64::NAN, f64::INFINITY]), c.index(&[0.0, 2.0]));
}

/// Six columns of four levels a day, and the rows at level `q` or above in
/// column `k` over some days.
fn daily(days: u64) -> ComposedCurve {
    ComposedCurve::row_major(vec![cells("day", days), extremes("x", &[4; 6])]).unwrap()
}

fn column(days: (u64, u64), k: usize, q: u64) -> Vec<(f64, f64)> {
    let mut out = vec![(f64::NEG_INFINITY, f64::INFINITY); 7];
    out[0] = (days.0 as f64, days.1 as f64 + 0.5);
    out[k + 1] = (q as f64, f64::INFINITY);
    out
}

#[test]
fn budgets_go_around_the_ordinary_rows() {
    let c = daily(30);
    let ordinary: Vec<u64> = (0..30).map(|d| c.index(&[d as f64, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]).unwrap()).collect();
    let read = |ranges: &[IndexRange]| ordinary.iter().filter(|&&h| hit(ranges, h).is_some()).count();
    for k in 0..6 {
        for q in 1..4 {
            let hints = |m| RangeComputeHints::default().with_max_ranges(m);
            // With q + 1 ranges a day, whatever else is read has two other
            // columns at level q or above.
            let full = c.ranges(&column((0, 29), k, q), Some(&hints(30 * (q as usize + 1)))).unwrap();
            for h in full.iter().flat_map(|r| r.lower..=r.upper) {
                let levels = &c.invert_ordinals(h).unwrap()[1..];
                assert!(levels[k] >= q || levels.iter().filter(|&&l| l >= q).count() >= 2, "{levels:?} for {k}, {q}");
            }
            let tight = c.ranges(&column((0, 29), k, q), Some(&hints(30))).unwrap();
            assert!(tight.len() == 30 && read(&tight) == 0, "one range a day is enough to miss them");
            assert_eq!(read(&c.ranges(&column((0, 29), k, q), Some(&hints(10))).unwrap()), 20);
            // The union of several queries is cut down the same way.
            let halves = [column((0, 14), k, q), column((15, 29), k, q)];
            assert_eq!(read(&c.ranges_many(&halves, Some(&hints(30))).unwrap()), 0);
        }
    }
}

/// What an index value counts for: the product over its components.
fn weight(c: &ComposedCurve, h: u64) -> f64 {
    let slots = c.invert_slots(h).unwrap();
    let one = |(k, v): (&Component, u64)| match k {
        _ if u128::from(v) >= k.cardinality() => 0.0,
        Component::Extremes(e) => e.curve().expected(v, v) as f64,
        Component::Curve(child) => weight(child, v),
        _ => 1.0,
    };
    c.components().iter().zip(slots).map(one).product()
}

#[test]
fn weights_multiply_across_components() {
    for (name, c, _) in corpus().into_iter().filter(|c| c.2) {
        let w = part::Weigher::of(&c).unwrap().unwrap();
        let all: Vec<f64> = (0..c.size() as u64).map(|h| weight(&c, h)).collect();
        let unit = w.mass(0, all.len() as u64 - 1) / all.iter().sum::<f64>();
        for a in 0..all.len() {
            for b in [a, (a + 7).min(all.len() - 1), all.len() - 1] {
                let sum = all[a..=b].iter().sum::<f64>() * unit;
                let got = w.mass(a as u64, b as u64);
                assert!((got - sum).abs() <= 1e-9 * sum, "{name}: {got} for {sum} in {a}..={b}");
            }
        }
    }
}

#[test]
fn costs_count_an_average_index_value_as_one() {
    let c = daily(30);
    let whole = part::Weigher::of(&c).unwrap().expect("extremes are weighed");
    assert!((whole.mass(0, (c.size() - 1) as u64) / c.size() as f64 - 1.0).abs() < 1e-9);
    // Reading on is cheaper than a seek inside a day, and dearer between days.
    let q = column((3, 9), 2, 3);
    let hints = RangeComputeHints::default().with_cost(20.0, 1.0);
    assert_eq!(c.ranges(&q, Some(&hints)).unwrap().len(), 7);
    assert_eq!(merged_runs(&c.ranges(&q, Some(&RangeComputeHints::default().with_cost(0.0, 1.0))).unwrap()), 28);
    // A range dearer than reading everything is not worth looking for.
    let plan = c.plan(&q, Some(&RangeComputeHints::default().with_cost(c.size() as f64, 1.0))).unwrap();
    assert_eq!((plan.ranges.len(), plan.stats.splits), (1, 0));
    // A histogram overrides that: here, one that counts no ordinary rows.
    let counts: Vec<f64> = (0..c.size() as u64)
        .map(|h| if c.invert_ordinals(h).unwrap()[1..].iter().any(|&l| l > 0) { 0.1 } else { 0.0 })
        .collect();
    let rows = std::sync::Arc::new(Histogram::new(c.size(), &counts).unwrap());
    let plan = c.plan(&q, Some(&hints.with_density(rows.clone()))).unwrap();
    assert_eq!(plan.ranges.len(), 1);
    assert!(plan.stats.expected_records.unwrap() < rows.total());
    // No composition with ordinary counts is weighed.
    assert!(part::Weigher::of(&ComposedCurve::row_major(vec![cells("a", 3)]).unwrap()).unwrap().is_none());
    assert!(part::Weigher::of(&custom(&[4], false, vec![extremes("x", &[4, 4])])).unwrap().is_none());
}

#[test]
fn hull_planner_is_sound() {
    let mut rng = SplitMix64::new(503);
    let c = ComposedCurve::hilbert(vec![extremes("x", &[4, 4]), cells("t", 16)]).unwrap().with_planner(HullPlanner);
    let recs: Vec<(u64, Vec<(u64, u64)>)> = records(&c).into_iter().map(|r| (c.index_extent(&user(&r)).unwrap(), r)).collect();
    for _ in 0..60 {
        let q = query(&mut rng, &c);
        let ranges = c.ranges(&q, Some(&RangeComputeHints::default().with_max_ranges(6))).unwrap();
        for (h, (any, all)) in truth(&c, &recs, &q, Containment::UserSpace) {
            let got = hit(&ranges, h);
            assert!((got.is_some() || !any) && (got != Some(true) || all));
        }
    }
}

#[test]
fn diagnostics_and_errors() {
    assert!(ComposedCurve::row_major(vec![extremes("x", &[3; 5])]).unwrap().diagnostics().is_empty());
    assert!(daily(30).diagnostics().is_empty());
    let twice = ComposedCurve::z_order(vec![extremes("x", &[3, 3]), cells("x1", 8)]).unwrap();
    assert!(twice.warnings().any(|d| d.kind == DiagnosticKind::DuplicateDimension("x1".into())));
    let padded = ComposedCurve::hilbert(vec![extremes("x", &[3, 3]), cells("t", 16)]).unwrap();
    assert!(padded.warnings().any(|d| matches!(d.kind, DiagnosticKind::DeadCells { .. })));

    // No digit order describes the curve, so there is nothing to estimate from.
    let c = daily(30);
    let profile = QueryProfile::of(&c, &column((0, 6), 2, 3)).unwrap();
    assert_eq!(profile.spans()[1..], [None, None, Some(0.25), None, None, None]);
    assert!(matches!(c.estimate(&profile), Err(SfcError::Unsupported(_))));
    assert!(c.suggest_precision(&profile, 8).is_err() && c.diagnose(&profile).is_err());

    assert!(Extremes::new(vec![Dimension::with_levels("x", &[1.0]).unwrap()]).is_err());
    let wide = Dimension::with_cells("y", 0.0, 1.0, 65).unwrap();
    assert!(Extremes::new(vec![Dimension::with_levels("x", &[1.0]).unwrap(), wide]).is_err());
    let pairs = |n: usize| (0..n).map(|i| extremes(&format!("{i}-"), &[2, 2])).collect::<Vec<_>>();
    assert!(ComposedCurve::row_major(pairs(4)).is_ok());
    let err = ComposedCurve::row_major(pairs(5)).unwrap_err();
    assert!(matches!(&err, SfcError::Composition(m) if m.contains("put the columns in one")), "{err}");
    assert!(c.index_extent(&[(0.5, 0.5), (0.5, 1.5), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0)]).is_err());
    assert!(matches!(c.index_ordinals(&[0, 0, 4, 0, 0, 0, 0]), Err(SfcError::OrdinalOutOfRange { dim: 2, .. })));
    let levels = Dimension::with_levels("x", &[1.0, 2.0]).unwrap();
    let even = Dimension::with_cells("y", 0.0, 1.0, 16).unwrap();
    assert!(matches!(Tiling::new(TileSystem::Hexagon, 2, levels, even), Err(SfcError::Composition(_))));
}
