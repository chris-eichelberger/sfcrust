//! M4 gate: Peano compositions and extent components. Extent plans must lose
//! no matching record, under either predicate, at any budget.

use std::collections::HashSet;

use super::m3::{assert_plan, cells, is_dead, random_query, run, target, tuples};
use super::super::part::{self, Ctx};
use crate::compose::{Component, ComposedCurve, DiagnosticKind, Extent, Severity};
use crate::testkit::SplitMix64;
use crate::{CurveFamily, Dimension, Predicate, RangeComputeHints, SfcError};

pub(super) fn peano_corpus() -> Vec<(&'static str, ComposedCurve)> {
    let p = ComposedCurve::peano;
    vec![
        ("P(9, 9)", p(vec![cells("a", 9), cells("b", 9)]).unwrap()),
        ("P(8, 9): dead cells", p(vec![cells("a", 8), cells("b", 9)]).unwrap()),
        ("P(P(3, 3), 9): aligned", p(vec![p(vec![cells("a", 3), cells("b", 3)]).unwrap().into(), cells("c", 9)]).unwrap()),
        ("P(RM(3, 3), 9): aligned", p(vec![
            ComposedCurve::row_major(vec![cells("a", 3), cells("b", 3)]).unwrap().into(),
            cells("c", 9),
        ]).unwrap()),
        ("P(Z(4, 4), 9): misaligned", p(vec![
            ComposedCurve::z_order(vec![cells("a", 4), cells("b", 4)]).unwrap().into(),
            cells("c", 9),
        ]).unwrap()),
        ("Z(P(3, 3), 5)", ComposedCurve::z_order(vec![p(vec![cells("a", 3), cells("b", 3)]).unwrap().into(), cells("c", 5)]).unwrap()),
        ("H(P(3, 3), 4): misaligned", ComposedCurve::hilbert(vec![
            p(vec![cells("a", 3), cells("b", 3)]).unwrap().into(),
            cells("c", 4),
        ]).unwrap()),
    ]
}

#[test]
fn peano_compositions_are_bijections_and_plan_exactly() {
    let mut rng = SplitMix64::new(401);
    for (name, c) in peano_corpus() {
        let mut seen = HashSet::new();
        for t in tuples(&c) {
            let h = c.index_ordinals(&t).unwrap();
            assert!(seen.insert(h), "{name}: duplicate index {h}");
            assert_eq!(c.invert_ordinals(h).unwrap(), t, "{name}");
        }
        let dead = (0..c.size() as u64).filter(|&h| is_dead(&c, h)).count() as u128;
        assert_eq!(seen.len() as u128 + dead, c.size(), "{name}");

        let ctx = Ctx::structural();
        let mut stack = vec![c.root_state(&ctx)];
        while let Some(st) = stack.pop() {
            let mut kids = Vec::new();
            c.children(&st, &ctx, &mut kids);
            let (lo, len) = run(&st);
            let total: u128 = kids.iter().map(|k| run(k).1).sum();
            assert!(kids.is_empty() && len == 1 || total == len && run(&kids[0]).0 == lo, "{name}");
            stack.extend(kids);
        }

        for m in [None, Some(1), Some(3)] {
            for _ in 0..15 {
                let q = random_query(&mut rng, &c);
                let s = target(&c, &q);
                let hints = match m {
                    None => RangeComputeHints::unbounded().with_containment(crate::Containment::Ordinal),
                    Some(m) => RangeComputeHints::unbounded().with_max_ranges(m),
                };
                let plan = c.plan(&q, Some(&hints)).unwrap();
                assert_plan(name, &c, &s, &plan.ranges, m.is_none());
                if m.is_none() {
                    assert_eq!(plan.stats.matched, s.len() as u128, "{name}");
                }
                if name.contains("aligned") && !name.contains("misaligned") {
                    assert_eq!(plan, part::plan_forcing_oracle(&c, &q, &hints).unwrap(), "{name}");
                }
            }
        }
    }
}

#[test]
fn peano_diagnostics() {
    let kinds = |c: &ComposedCurve| c.diagnostics().iter().map(|d| (d.path.clone(), d.kind.clone())).collect::<Vec<_>>();
    let corpus = peano_corpus();
    let get = |n: &str| &corpus.iter().find(|(name, _)| name.starts_with(n)).unwrap().1;
    assert!(kinds(get("P(9, 9)")).is_empty());
    assert_eq!(get("P(9, 9)").family(), CurveFamily::Peano);
    assert_eq!(get("P(9, 9)").curve().unwrap().family(), CurveFamily::Peano);
    assert_eq!(kinds(get("P(8, 9)")), [("$".into(), DiagnosticKind::DeadCells { per_mille: 111 })]);
    assert!(kinds(get("P(P(3, 3), 9)")).is_empty());
    assert_eq!(kinds(get("P(RM(3, 3), 9)")), [("$.0".into(), DiagnosticKind::RowMajorInterior)]);
    let mis = kinds(get("P(Z(4, 4), 9)"));
    assert!(mis.contains(&("$".into(), DiagnosticKind::MisalignedSlot)), "{mis:?}");
    assert!(mis.iter().any(|(_, k)| matches!(k, DiagnosticKind::DeadCells { .. })));
    assert!(kinds(get("H(P(3, 3), 4)")).contains(&("$".into(), DiagnosticKind::MisalignedSlot)));
}

pub(super) fn extent(dims: &[(&str, u64)]) -> Component {
    Extent::new(dims.iter().map(|&(n, k)| Dimension::with_cells(n, 0.0, k as f64, k).unwrap()).collect())
        .unwrap()
        .into()
}

pub(super) fn extent_corpus() -> Vec<(&'static str, ComposedCurve)> {
    vec![
        ("Z(t8, E(x4, y4))", ComposedCurve::z_order(vec![cells("t", 8), extent(&[("x", 4), ("y", 4)])]).unwrap()),
        ("RM(E(x8), t3)", ComposedCurve::row_major(vec![extent(&[("x", 8)]), cells("t", 3)]).unwrap()),
        ("H(t4, E(x4, y4)): oracle", ComposedCurve::hilbert(vec![cells("t", 4), extent(&[("x", 4), ("y", 4)])]).unwrap()),
        ("Z(H(E(x4), y4), t3): nested oracle", ComposedCurve::z_order(vec![
            ComposedCurve::hilbert(vec![extent(&[("x", 4)]), cells("y", 4)]).unwrap().into(),
            cells("t", 3),
        ]).unwrap()),
        ("P(E(x4, y4), t9): ternary oracle", ComposedCurve::peano(vec![extent(&[("x", 4), ("y", 4)]), cells("t", 9)]).unwrap()),
        ("Z(E(x4, y4, z4), c2)", ComposedCurve::z_order(vec![extent(&[("x", 4), ("y", 4), ("z", 4)]), cells("c", 2)]).unwrap()),
        ("Z(E(w4, x4, y4, z4), c2)", ComposedCurve::z_order(vec![
            extent(&[("w", 4), ("x", 4), ("y", 4), ("z", 4)]),
            cells("c", 2),
        ]).unwrap()),
        ("RM(t3, E(v2, w2, x2, y2, z2))", ComposedCurve::row_major(vec![
            cells("t", 3),
            extent(&[("v", 2), ("w", 2), ("x", 2), ("y", 2), ("z", 2)]),
        ]).unwrap()),
    ]
}

/// Whether each leaf belongs to an extent.
pub(super) fn extent_leaves(c: &ComposedCurve, out: &mut Vec<bool>) {
    for k in c.components() {
        match k {
            Component::Dimension(_) => out.push(false),
            Component::Extent(e) => out.extend(e.dimensions().iter().map(|_| true)),
            Component::Curve(child) => extent_leaves(child, out),
            Component::Tiling(t) => out.extend(t.dimensions().iter().map(|_| false)),
            Component::Extremes(e) => out.extend(e.dimensions().iter().map(|_| false)),
        }
    }
}

/// Every record of a composition: a box per leaf, single cells for point
/// leaves.
pub(super) fn records(c: &ComposedCurve) -> Vec<Vec<(u64, u64)>> {
    let mut kinds = Vec::new();
    extent_leaves(c, &mut kinds);
    c.leaves().iter().zip(kinds).fold(vec![Vec::new()], |acc, (d, is_extent)| {
        let n = d.cells();
        let choices: Vec<(u64, u64)> = match is_extent {
            true => (0..n).flat_map(|a| (a..n).map(move |b| (a, b))).collect(),
            false => (0..n).map(|o| (o, o)).collect(),
        };
        acc.into_iter().flat_map(|r| choices.iter().map(move |&ch| [r.clone(), vec![ch]].concat())).collect()
    })
}

pub(super) fn user(r: &[(u64, u64)]) -> Vec<(f64, f64)> {
    r.iter().map(|&(a, b)| (a as f64 + 0.5, b as f64 + 0.5)).collect()
}

pub(super) fn satisfies(r: &[(u64, u64)], window: &[(u64, u64)], predicate: Predicate) -> bool {
    r.iter().zip(window).all(|(&(lo, hi), &(wl, wh))| match predicate {
        Predicate::Intersects => lo <= wh && hi >= wl,
        Predicate::Within => wl <= lo && hi <= wh,
    })
}

#[test]
fn extent_records_lie_in_their_cells() {
    for (name, c) in extent_corpus() {
        let mut seen = HashSet::new();
        for r in records(&c) {
            let h = c.index_extent(&user(&r)).unwrap();
            assert!(u128::from(h) < c.size(), "{name}");
            seen.insert(h);
            let bounds = c.invert_cells(h).unwrap();
            for (&(a, b), &(lo, hi)) in r.iter().zip(&bounds) {
                assert!(lo <= a as f64 && (b + 1) as f64 <= hi, "{name}: {r:?} outside {bounds:?}");
            }
            let lower: Vec<u64> = c.invert_ordinals(h).unwrap();
            assert!(lower.iter().zip(&r).all(|(&o, &(a, _))| o <= a), "{name}");
        }
        assert!(seen.len() > 1, "{name}");
    }
}

#[test]
fn extent_plans_lose_no_match() {
    let mut rng = SplitMix64::new(409);
    for (name, c) in extent_corpus() {
        let recs = records(&c);
        let codes: Vec<u64> = recs.iter().map(|r| c.index_extent(&user(r)).unwrap()).collect();
        for trial in 0..24 {
            let q = random_query(&mut rng, &c);
            let window: Vec<(u64, u64)> =
                c.leaves().iter().zip(&q).map(|(d, &(a, b))| d.ordinal_interval(a, b).unwrap().unwrap()).collect();
            for predicate in [Predicate::Intersects, Predicate::Within] {
                let hints = match trial % 4 {
                    0 => RangeComputeHints::unbounded(),
                    1 => RangeComputeHints::unbounded().with_max_ranges(1),
                    2 => RangeComputeHints::unbounded().with_max_ranges(4).with_refine_factor(2),
                    _ => RangeComputeHints::default().with_max_splits(5),
                };
                let plan = c.plan_with(&q, predicate, Some(&hints)).unwrap();
                let ranges = &plan.ranges;
                assert!(ranges.windows(2).all(|w| w[0].upper < w[1].lower), "{name}: {ranges:?}");
                if let Some(m) = hints.max_ranges {
                    assert!(ranges.len() <= m, "{name}");
                }
                let find = |h: u64| ranges.iter().find(|r| r.contains(h));
                for (r, &h) in recs.iter().zip(&codes) {
                    let hit = satisfies(r, &window, predicate);
                    match find(h) {
                        None => assert!(!hit, "{name} {predicate:?}: lost {r:?} (index {h}) for {window:?}"),
                        Some(range) if range.contained => {
                            assert!(hit, "{name} {predicate:?}: {r:?} in contained {range:?} for {window:?}")
                        }
                        Some(_) => {}
                    }
                }
                if hints.max_ranges.is_none() && hints.max_splits.is_none() {
                    let live = ranges.iter().flat_map(|r| r.lower..=r.upper).filter(|&h| !is_dead(&c, h)).count();
                    assert_eq!(live as u128, plan.stats.matched, "{name}: an unbounded plan scans only possible matches");
                }
            }
        }
    }
}

#[test]
fn extent_plans_beat_scanning_everything() {
    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(),
        Extent::new(vec![Dimension::longitude(10).unwrap(), Dimension::latitude(10).unwrap()]).unwrap().into(),
    ])
    .unwrap();
    let q = [(24.0, 47.9), (10.0, 12.0), (40.0, 41.0)];
    let plan = c.plan(&q, Some(&RangeComputeHints::default())).unwrap();
    assert!(plan.ranges.len() <= RangeComputeHints::DEFAULT_MAX_RANGES);
    assert!(plan.stats.scanned * 1000 < c.size(), "scanned {} of {}", plan.stats.scanned, c.size());
    let inside = c.index_extent(&[(30.0, 30.0), (10.5, 11.0), (40.2, 40.4)]).unwrap();
    assert!(plan.ranges.iter().any(|r| r.contains(inside)));
}

#[test]
fn extent_errors_and_diagnostics() {
    assert!(Extent::new(vec![]).is_err());
    assert!(Extent::new(vec![Dimension::with_cells("x", 0.0, 1.0, 6).unwrap()]).is_err());
    assert!(Extent::new(vec![
        Dimension::with_cells("x", 0.0, 1.0, 4).unwrap(),
        Dimension::with_cells("y", 0.0, 1.0, 8).unwrap()
    ])
    .is_err());

    let corpus = extent_corpus();
    let get = |n: &str| &corpus.iter().find(|(name, _)| name.starts_with(n)).unwrap().1;
    let z = get("Z(t8");
    assert!(matches!(z.index_extent(&[(1.5, 2.5), (0.5, 0.5), (0.5, 0.5)]), Err(SfcError::InvalidQuery(_))));
    assert!(z.index_extent(&[(1.5, 1.5), (0.5, 3.5), (0.5, 0.5)]).is_ok());
    assert!(z.index_extent(&[(1.5, 1.5), (3.5, 0.5), (0.5, 0.5)]).is_err());
    assert_eq!(z.index(&[1.5, 2.5, 3.5]).unwrap(), z.index_extent(&[(1.5, 1.5), (2.5, 2.5), (3.5, 3.5)]).unwrap());

    let info: Vec<_> = z.diagnostics().iter().filter(|d| d.severity == Severity::Info).collect();
    assert_eq!(info.len(), 1);
    assert_eq!((info[0].path.as_str(), &info[0].kind), ("$.1", &DiagnosticKind::BoundingRegions));
    assert!(ComposedCurve::z_order(vec![cells("t", 8), extent(&[("x", 4), ("y", 4)])]).unwrap().strict().is_ok());

    let h = get("H(t4").diagnostics().iter().map(|d| d.kind.clone()).collect::<Vec<_>>();
    assert!(h.contains(&DiagnosticKind::MisalignedSlot), "{h:?}");
    assert!(h.contains(&DiagnosticKind::BoundingRegions));

    let dup = ComposedCurve::z_order(vec![cells("x", 4), extent(&[("x", 4)])]).unwrap();
    assert!(dup.diagnostics().iter().any(|d| d.kind == DiagnosticKind::DuplicateDimension("x".into())));
}
