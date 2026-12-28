//! Phase 3: skip-scan against brute force.

use std::collections::BTreeSet;

use super::super::part::plan_eager;
use super::m3::{cells, corpus, random_query, target};
use super::m4::{extent_corpus, peano_corpus, records, satisfies, user};
use crate::boxes::Nest;
use crate::compose::ComposedCurve;
use crate::testkit::{self, SplitMix64};
use crate::{engine, Curve, OrdinalBox, PeanoCurve, Predicate, RangeComputeHints};

fn next_in(set: &BTreeSet<u64>, h: u64) -> Option<u64> {
    set.range(h..).next().copied()
}

#[test]
fn raw_matchers_return_the_next_matching_index() {
    let mut rng = SplitMix64::new(901);
    let mut curves: Vec<Box<dyn Curve>> = Vec::new();
    for shape in testkit::SHAPES.iter().filter(|s| s.iter().sum::<u32>() <= 10) {
        curves.push(Box::new(crate::ZCurve::new(shape).unwrap()));
        curves.push(Box::new(crate::CompactHilbertCurve::new(shape).unwrap()));
        curves.push(Box::new(crate::RowMajorCurve::new(shape).unwrap()));
    }
    curves.push(Box::new(PeanoCurve::new(2, 3).unwrap()));
    curves.push(Box::new(PeanoCurve::new(3, 2).unwrap()));
    for curve in &curves {
        let cards = curve.cardinalities();
        for _ in 0..8 {
            let bounds: Vec<(u64, u64)> = cards
                .iter()
                .map(|&c| {
                    let (a, b) = (rng.below(c as u64), rng.below(c as u64));
                    (a.min(b), a.max(b))
                })
                .collect();
            let q = OrdinalBox::from_bounds(&bounds).unwrap();
            let set: BTreeSet<u64> = (0..curve.size() as u64)
                .filter(|&h| q.contains(&curve.invert(h).unwrap()))
                .collect();
            let m = engine::matcher(curve.as_ref(), &q).unwrap();
            for h in 0..curve.size() as u64 {
                assert_eq!(m.next(h).unwrap(), next_in(&set, h), "{curve:?} {bounds:?} from {h}");
            }
            assert_eq!(m.next(u64::MAX).unwrap(), None);
        }
    }
}

#[test]
fn composed_matchers_skip_no_match() {
    let mut rng = SplitMix64::new(903);
    let mut all: Vec<_> = corpus();
    all.extend(peano_corpus().into_iter().map(|(n, c)| (n, c, true)));
    for (name, c, exact) in all {
        for _ in 0..6 {
            let q = random_query(&mut rng, &c);
            let set: BTreeSet<u64> = target(&c, &q).into_iter().collect();
            let m = c.matcher(&q, Predicate::Intersects).unwrap();
            for h in 0..c.size() as u64 {
                let got = m.next(h).unwrap();
                let truth = next_in(&set, h);
                if exact {
                    assert_eq!(got, truth, "{name} {q:?} from {h}");
                } else {
                    assert!(truth.is_none() || got.is_some_and(|g| g <= truth.unwrap()), "{name}: skipped a match");
                }
            }
        }
    }
}

#[test]
fn extent_matchers_skip_no_match() {
    let mut rng = SplitMix64::new(905);
    for (name, c) in extent_corpus() {
        let recs = records(&c);
        let codes: Vec<u64> = recs.iter().map(|r| c.index_extent(&user(r)).unwrap()).collect();
        for k in 0..6 {
            let q = random_query(&mut rng, &c);
            let window: Vec<(u64, u64)> =
                c.leaves().iter().zip(&q).map(|(d, &(a, b))| d.ordinal_interval(a, b).unwrap().unwrap()).collect();
            let predicate = if k % 2 == 0 { Predicate::Intersects } else { Predicate::Within };
            let hits: BTreeSet<u64> =
                recs.iter().zip(&codes).filter(|(r, _)| satisfies(r, &window, predicate)).map(|(_, &h)| h).collect();
            let m = c.matcher(&q, predicate).unwrap();
            for h in (0..c.size() as u64).step_by(3) {
                if let Some(t) = next_in(&hits, h) {
                    let got = m.next(h).unwrap();
                    assert!(got.is_some_and(|g| g <= t), "{name} {predicate:?}: from {h} got {got:?}, next match {t}");
                }
            }
            for &h in &hits {
                assert!(m.may_match(h).unwrap(), "{name}: match {h} reported out");
            }
        }
    }
}

#[test]
fn xz_matcher_and_empty_queries() {
    let xz = crate::XzCurve::new(2, 4).unwrap();
    let w = OrdinalBox::from_bounds(&[(3, 6), (9, 12)]).unwrap();
    let ranges = xz.ranges(&w, Predicate::Intersects, &RangeComputeHints::unbounded()).unwrap();
    let m = xz.matcher(&w, Predicate::Intersects).unwrap();
    for h in 0..xz.size() as u64 {
        let expect = ranges.iter().find(|r| r.upper >= h).map(|r| r.lower.max(h));
        assert_eq!(m.next(h).unwrap(), expect);
    }
    let z = crate::ZCurve::new(&[4, 4]).unwrap();
    let outside = OrdinalBox::from_bounds(&[(20, 30), (0, 3)]).unwrap();
    assert_eq!(engine::matcher(&z, &outside).unwrap().next(0).unwrap(), None);
}

#[test]
fn lazy_splits_give_the_same_plans_as_eager_ones() {
    let mut rng = SplitMix64::new(907);
    let mut all: Vec<(&str, ComposedCurve)> = corpus().into_iter().map(|(n, c, _)| (n, c)).collect();
    all.extend(peano_corpus());
    all.extend(extent_corpus());
    for (name, c) in &all {
        for k in 0..12 {
            let q = random_query(&mut rng, c);
            let predicate = if k % 2 == 0 { Predicate::Intersects } else { Predicate::Within };
            for hints in [
                RangeComputeHints::unbounded(),
                RangeComputeHints::default().with_max_ranges(4),
                RangeComputeHints::default().with_max_ranges(16).with_cost(3.0, 1.0).with_filter_price(1.0),
            ] {
                let lazy = c.plan_with(&q, predicate, Some(&hints)).unwrap();
                let eager = plan_eager(c, &q, predicate, &hints).unwrap();
                assert_eq!(engine::agreed(lazy), engine::agreed(eager), "{name} {q:?}");
            }
        }
    }
}

/// A random curve of curves over at most `left` dimensions. Their sizes are
/// powers of two if `binary`.
fn random_nest(rng: &mut SplitMix64, left: &mut u64, depth: u32, binary: bool) -> ComposedCurve {
    let n = 1 + rng.below((*left).min(3));
    *left -= n;
    let components = (0..n)
        .map(|k| {
            if depth > 0 && rng.below(2) == 0 {
                *left += 1;
                return random_nest(rng, left, depth - 1, binary).into();
            }
            let sizes: &[u64] = if binary { &[2, 4, 8, 16] } else { &[2, 3, 4, 5, 7, 8, 9, 12, 27] };
            cells(&format!("d{depth}{k}"), sizes[rng.below(sizes.len() as u64) as usize])
        })
        .collect();
    match rng.below(3) {
        0 => ComposedCurve::z_order(components),
        1 => ComposedCurve::row_major(components),
        _ => ComposedCurve::hilbert(components),
    }
    .unwrap()
}

#[test]
fn nests_of_boxes_plan_as_states_do() {
    let mut rng = SplitMix64::new(917);
    let (mut nests, mut others) = (0, 0);
    for trial in 0..120 {
        let c = random_nest(&mut rng, &mut (4 + trial % 5 / 4), 3, trial % 2 == 0);
        match Nest::of(&c) {
            Some(nest) if nest.full.len() <= 4 => nests += 1,
            _ => others += 1,
        }
        for budget in testkit::BUDGETS.into_iter().filter(|b| b.0.is_some() || c.size() <= 1 << 12) {
            for hints in testkit::every_hint(c.size(), budget) {
                let q = random_query(&mut rng, &c);
                let ours = c.plan_with(&q, Predicate::Intersects, Some(&hints)).unwrap();
                let heap = RangeComputeHints { max_splits: hints.max_splits.or(Some(u64::MAX)), ..hints.clone() };
                let states = plan_eager(&c, &q, Predicate::Intersects, &heap).unwrap();
                // On a heap, they make no difference at all.
                let same = if hints.max_splits.is_some() || hints.priority == crate::Priority::WastePerRange {
                    ours == states
                } else {
                    engine::agreed(ours) == engine::agreed(states)
                };
                assert!(same, "{c:?} {q:?} {hints:?}");
            }
        }
    }
    assert!(nests > 60 && others > 5, "{nests} nests of boxes and {others} other curves");
}

#[test]
fn a_nest_holds_up_to_four_curves_that_turn() {
    let around = |c: ComposedCurve| ComposedCurve::hilbert(vec![c.into()]).unwrap();
    let mut c = ComposedCurve::hilbert(vec![cells("x", 16), cells("y", 8)]).unwrap();
    let q = [(2.25, 9.75), (1.25, 6.75)];
    let plan = c.plan(&q, None).unwrap();
    for turning in 1..=6 {
        assert_eq!(Nest::of(&c).is_some(), turning <= 4);
        assert_eq!(engine::agreed(c.plan(&q, None).unwrap()), engine::agreed(plan.clone()));
        c = around(c);
    }
}

#[test]
fn clamped_records_are_never_certified() {
    use crate::Dimension;
    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("t", 0.0, 8.0, 8).unwrap().into(),
        Dimension::with_cells("x", 0.0, 8.0, 8).unwrap().into(),
    ])
    .unwrap();
    // Each record's true values, and where lenient indexing puts it.
    let outside = [[-5.0, 3.5], [3.5, 100.0], [f64::NAN, 3.5], [-1e9, 1e9], [8.5, 0.0]];
    let queries = [[(0.0, 8.0), (0.0, 8.0)], [(0.0, 4.0), (2.0, 8.0)], [(-1.0, 9.0), (-1.0, 9.0)]];
    for q in queries {
        let plan = c.plan(&q, Some(&RangeComputeHints::unbounded())).unwrap();
        for r in outside {
            let inside = r.iter().zip(&q).all(|(&v, &(lo, hi))| lo <= v && v <= hi);
            let h = c.index_lenient(&r).unwrap();
            if let Some(range) = plan.ranges.iter().find(|x| x.contains(h)) {
                assert!(!range.contained || inside, "record {r:?} at {h} certified inside {q:?}");
            }
        }
    }
}

#[test]
fn clamped_xz_boxes_are_never_certified() {
    use crate::XZ2;
    let xz = XZ2::new(4, (0.0, 16.0), (0.0, 16.0)).unwrap();
    let boxes = [[-3.0, 2.0, 1.0, 3.0], [14.5, 14.5, 40.0, 15.0], [-9.0, -9.0, 99.0, 99.0], [15.5, 0.5, 30.0, 0.7]];
    let windows = [[0.0, 0.0, 16.0, 16.0], [0.0, 0.0, 8.0, 8.0], [8.0, 0.0, 16.0, 16.0]];
    for w in windows {
        for predicate in [Predicate::Intersects, Predicate::Within] {
            let ranges = xz.ranges_with(&[w], predicate, &RangeComputeHints::unbounded()).unwrap();
            for bx in boxes {
                let hit = match predicate {
                    Predicate::Intersects => bx[0] <= w[2] && bx[2] >= w[0] && bx[1] <= w[3] && bx[3] >= w[1],
                    Predicate::Within => w[0] <= bx[0] && bx[2] <= w[2] && w[1] <= bx[1] && bx[3] <= w[3],
                };
                let h = xz.index_lenient(bx[0], bx[1], bx[2], bx[3]).unwrap();
                if let Some(r) = ranges.iter().find(|r| r.contains(h)) {
                    assert!(!r.contained || hit, "{predicate:?}: box {bx:?} certified for window {w:?}");
                }
            }
        }
    }
}

#[test]
fn several_boxes_plan_as_their_union() {
    use crate::Containment;
    let mut rng = SplitMix64::new(911);
    for (name, c, exact) in corpus() {
        for _ in 0..8 {
            let queries: Vec<Vec<(f64, f64)>> = (0..1 + rng.below(3)).map(|_| random_query(&mut rng, &c)).collect();
            let union: BTreeSet<u64> = queries.iter().flat_map(|q| target(&c, q)).collect();
            let ordinal = RangeComputeHints::unbounded().with_containment(Containment::Ordinal);
            let plan = c.plan_many(&queries, Predicate::Intersects, Some(&ordinal)).unwrap();
            let covered: BTreeSet<u64> = plan.ranges.iter().flat_map(|r| r.lower..=r.upper).collect();
            assert!(union.is_subset(&covered), "{name}: a box's match is missing");
            if exact {
                assert!(covered.iter().all(|h| union.contains(h) || super::m3::is_dead(&c, *h)), "{name}: extra values");
            }
            assert!(plan.ranges.windows(2).all(|w| w[0].upper < w[1].lower));
            let capped = c.plan_many(&queries, Predicate::Intersects, Some(&RangeComputeHints::default().with_max_ranges(3))).unwrap();
            assert!(capped.ranges.len() <= 3);
            assert!(union.iter().all(|h| capped.ranges.iter().any(|r| r.contains(*h))), "{name}: capped plan lost a match");
            let m = c.matcher_many(&queries, Predicate::Intersects).unwrap();
            for h in (0..c.size() as u64).step_by(5) {
                let got = m.next(h).unwrap();
                let truth = next_in(&union, h);
                if exact {
                    assert_eq!(got, truth, "{name} from {h}");
                } else {
                    assert!(truth.is_none() || got.is_some_and(|g| g <= truth.unwrap()));
                }
            }
        }
    }
}

#[test]
fn raw_curves_plan_several_boxes() {
    let z = crate::ZCurve::new(&[5, 5]).unwrap();
    let boxes = [
        OrdinalBox::from_bounds(&[(1, 4), (2, 9)]).unwrap(),
        OrdinalBox::from_bounds(&[(3, 20), (8, 8)]).unwrap(),
        OrdinalBox::from_bounds(&[(30, 31), (30, 31)]).unwrap(),
    ];
    let union: BTreeSet<u64> = (0..1024).filter(|&h| boxes.iter().any(|b| b.contains(&z.invert(h).unwrap()))).collect();
    let plan = engine::plan_many(&z, &boxes, &RangeComputeHints::unbounded()).unwrap();
    let covered: BTreeSet<u64> = plan.ranges.iter().flat_map(|r| r.lower..=r.upper).collect();
    assert_eq!(covered, union);
    assert!(plan.ranges.iter().all(|r| r.contained));
    let m = engine::matcher_many(&z, &boxes).unwrap();
    for h in 0..1024 {
        assert_eq!(m.next(h).unwrap(), next_in(&union, h));
    }
    assert_eq!(engine::matcher_many(&z, &[]).unwrap().next(0).unwrap(), None);
}

#[test]
fn lookahead_priority_is_sound_and_exact() {
    use crate::{Containment, Priority};
    let mut rng = SplitMix64::new(913);
    for (name, c, exact) in corpus() {
        for _ in 0..10 {
            let q = random_query(&mut rng, &c);
            let s = target(&c, &q);
            let unbounded = RangeComputeHints::unbounded().with_priority(Priority::WastePerRange).with_containment(Containment::Ordinal);
            super::m3::assert_plan(name, &c, &s, &c.plan(&q, Some(&unbounded)).unwrap().ranges, exact);
            for m in [1, 4, 16] {
                let hints = RangeComputeHints::default().with_max_ranges(m).with_priority(Priority::WastePerRange);
                let plan = c.plan(&q, Some(&hints)).unwrap();
                assert!(plan.ranges.len() <= m);
                super::m3::assert_plan(name, &c, &s, &plan.ranges, false);
            }
        }
    }
}

#[test]
fn matchers_answer_in_any_order_with_bounded_memory() {
    let mut rng = SplitMix64::new(915);
    for (name, c, exact) in corpus() {
        let q = random_query(&mut rng, &c);
        let set: BTreeSet<u64> = target(&c, &q).into_iter().collect();
        let m = c.matcher(&q, Predicate::Intersects).unwrap();
        let mut peak = 0;
        for _ in 0..400 {
            let h = rng.below(c.size() as u64 + 3);
            let got = m.next(h).unwrap();
            let truth = next_in(&set, h);
            if exact {
                assert_eq!(got, truth, "{name} from {h}");
            }
            peak = peak.max(m.scratch());
        }
        // A forward scan from every value holds no more than one path.
        let mut h = 0;
        while let Some(v) = m.next(h).unwrap() {
            peak = peak.max(m.scratch());
            h = v + 1;
        }
        assert!(peak < 4096, "{name}: matcher scratch grew to {peak}");
    }
}

#[test]
fn long_scans_keep_matcher_memory_flat() {
    use crate::Dimension;
    let c = ComposedCurve::z_order(vec![
        Dimension::new("t", 0.0, 1.0, 12).unwrap().into(),
        ComposedCurve::hilbert(vec![Dimension::new("x", 0.0, 1.0, 12).unwrap().into(), Dimension::new("y", 0.0, 1.0, 12).unwrap().into()])
            .unwrap()
            .into(),
    ])
    .unwrap();
    let m = c.matcher(&[(0.2, 0.6), (0.3, 0.31), (0.5, 0.52)], Predicate::Intersects).unwrap();
    let (mut h, mut calls, mut peak) = (0u64, 0, 0);
    while let Some(v) = m.next(h).unwrap() {
        calls += 1;
        peak = peak.max(m.scratch());
        h = v + 1;
        if calls >= 100_000 {
            break;
        }
    }
    assert!(calls >= 100_000);
    assert!(peak < 2048, "scratch grew to {peak}");
}
