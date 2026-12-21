//! M7 exhaustive suite: the evaluation corpus C1-C14 scaled down to at most
//! 2^16 index values, against brute force.

use super::m3::{assert_plan, cells, custom, random_query, target};
use super::m4::{extent, records, satisfies, user};
use crate::compose::{Component, ComposedCurve};
use crate::testkit::SplitMix64;
use crate::{Containment, Predicate, RangeComputeHints};

fn b(name: &str, bits: u32) -> Component {
    cells(name, 1 << bits)
}

fn scaled() -> Vec<(&'static str, ComposedCurve, bool)> {
    let (z, h, rm, p) = (ComposedCurve::z_order, ComposedCurve::hilbert, ComposedCurve::row_major, ComposedCurve::peano);
    vec![
        ("C1 Z", z(vec![b("x", 8), b("y", 8)]).unwrap(), true),
        ("C1 H", h(vec![b("x", 8), b("y", 8)]).unwrap(), true),
        ("C1 RM", rm(vec![b("x", 8), b("y", 8)]).unwrap(), true),
        ("C2 Z", z(vec![b("x", 5), b("y", 5), b("t", 5)]).unwrap(), true),
        ("C2 H", h(vec![b("x", 5), b("y", 5), b("t", 5)]).unwrap(), true),
        ("C3", z(vec![b("t", 6), h(vec![b("x", 5), b("y", 5)]).unwrap().into()]).unwrap(), true),
        ("C4", h(vec![b("t", 6), z(vec![b("x", 5), b("y", 5)]).unwrap().into()]).unwrap(), true),
        ("C5", rm(vec![b("w", 3), z(vec![b("x", 5), b("y", 4), b("t", 4)]).unwrap().into()]).unwrap(), true),
        ("C6", h(vec![rm(vec![b("a", 3), b("b", 3)]).unwrap().into(), b("c", 8)]).unwrap(), true),
        ("C7", z(vec![b("x", 2), b("y", 12)]).unwrap(), true),
        ("C8", z(vec![b("t", 4), h(vec![z(vec![b("a", 2), b("b", 2)]).unwrap().into(), b("c", 6)]).unwrap().into()]).unwrap(), true),
        ("C9", z(vec![b("t", 4), custom(&[5, 5], false, vec![b("x", 5), b("y", 5)]).into()]).unwrap(), false),
        ("C10", p(vec![cells("x", 81), cells("y", 81)]).unwrap(), true),
        ("C11", z(vec![b("t", 4), p(vec![cells("x", 9), cells("y", 9)]).unwrap().into()]).unwrap(), true),
        ("C12", h(vec![b("t", 4), p(vec![cells("x", 9), cells("y", 9)]).unwrap().into()]).unwrap(), true),
    ]
}

#[test]
fn scaled_corpus_is_exact_unbounded_and_sound_at_every_budget() {
    let mut rng = SplitMix64::new(801);
    for (name, c, exact) in scaled() {
        assert!(c.size() <= 1 << 16, "{name}: {} values", c.size());
        for k in 0..30 {
            let q = random_query(&mut rng, &c);
            let s = target(&c, &q);
            let ordinal = RangeComputeHints::unbounded().with_containment(Containment::Ordinal);
            let hints = match k % 5 {
                0 => ordinal.clone(),
                1 => RangeComputeHints::default().with_max_ranges(16),
                2 => RangeComputeHints::default().with_max_ranges(64).with_containment(Containment::Ordinal),
                3 => RangeComputeHints::default().with_max_ranges(8).with_cost(4.0, 1.0).with_filter_price(1.0),
                _ => RangeComputeHints::default().with_max_ranges(4).with_precision(6),
            };
            let plan = c.plan(&q, Some(&hints)).unwrap();
            if let Some(m) = hints.max_ranges {
                assert!(plan.ranges.len() <= m, "{name}");
            }
            let ordinal_flags = hints.containment == Containment::Ordinal;
            // Under user-space containment a contained range promises more
            // than the ordinal target set, so check coverage only.
            assert_plan(name, &c, &s, &plan.ranges, exact && hints == ordinal && ordinal_flags);
        }
    }
}

#[test]
fn scaled_extent_layouts_lose_no_match() {
    let mut rng = SplitMix64::new(803);
    let layouts = vec![
        ("C13", ComposedCurve::row_major(vec![b("w", 2), extent(&[("x", 4), ("y", 4), ("t", 4)])]).unwrap()),
        ("C14", ComposedCurve::z_order(vec![extent(&[("x", 16), ("y", 16)])]).unwrap()),
    ];
    for (name, c) in layouts {
        assert!(c.size() <= 1 << 16, "{name}");
        let recs = records(&c);
        let codes: Vec<u64> = recs.iter().map(|r| c.index_extent(&user(r)).unwrap()).collect();
        for k in 0..20 {
            let q = random_query(&mut rng, &c);
            let window: Vec<(u64, u64)> =
                c.leaves().iter().zip(&q).map(|(d, &(a, bb))| d.ordinal_interval(a, bb).unwrap().unwrap()).collect();
            let predicate = if k % 2 == 0 { Predicate::Intersects } else { Predicate::Within };
            let hints = match k % 3 {
                0 => RangeComputeHints::unbounded(),
                1 => RangeComputeHints::default().with_max_ranges(8),
                _ => RangeComputeHints::default().with_max_ranges(32).with_filter_price(1.0),
            };
            let plan = c.plan_with(&q, predicate, Some(&hints)).unwrap();
            for (r, &h) in recs.iter().zip(&codes) {
                let hit = satisfies(r, &window, predicate);
                let found = plan.ranges.iter().find(|x| x.contains(h));
                assert!(found.is_some() || !hit, "{name} {predicate:?}: lost {r:?}");
            }
        }
    }
}
