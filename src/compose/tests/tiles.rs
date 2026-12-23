//! Tiling components against brute force.

use std::collections::{BTreeMap, BTreeSet};

use crate::compose::{part, Component, ComposedCurve, DiagnosticKind, HullPlanner, QueryProfile, Severity, Tiling};
use crate::testkit::SplitMix64;
use crate::{Containment, Dimension, Predicate, RangeComputeHints, SfcError, TileSystem};

fn tiling(system: TileSystem, levels: u32) -> Component {
    let d = |n: &str, lo, hi| Dimension::with_cells(n, lo, hi, 80).unwrap();
    Tiling::new(system, levels, d("x", -10.0, 10.0), d("y", 0.0, 5.0)).unwrap().into()
}

fn dim(name: &str, cells: u64) -> Component {
    Dimension::with_cells(name, 0.0, 8.0, cells).unwrap().into()
}

/// Every system alone and under each kind of parent, aligned and not.
pub(super) fn corpus() -> Vec<(String, ComposedCurve)> {
    let mut out = Vec::new();
    for system in TileSystem::ALL {
        let l = match system {
            TileSystem::Hexagon | TileSystem::Gosper => 3,
            TileSystem::Triangle => 4,
            _ => 8,
        };
        let t = || tiling(system, l);
        let mut add = |name: &str, c: crate::Result<ComposedCurve>| out.push((format!("{name} {system}"), c.unwrap()));
        add("alone", ComposedCurve::row_major(vec![t()]));
        add("rm", ComposedCurve::row_major(vec![dim("t", 5), t()]));
        add("z", ComposedCurve::z_order(vec![t(), dim("t", 8)]));
        add("h", ComposedCurve::hilbert(vec![dim("t", 8), t()]));
        add("p", ComposedCurve::peano(vec![t(), dim("t", 9)]));
        add("nested", ComposedCurve::hilbert(vec![dim("t", 4), ComposedCurve::z_order(vec![dim("u", 4), t()]).unwrap().into()]));
    }
    out
}

/// Random records, some outside the bounds, with the index each gets.
fn records(rng: &mut SplitMix64, c: &ComposedCurve, n: usize) -> Vec<(Vec<f64>, u64)> {
    let leaves = c.leaves();
    (0..n)
        .map(|_| {
            let v: Vec<f64> = leaves
                .iter()
                .map(|d| d.min() + (d.max() - d.min()) * (rng.below(12_001) as f64 / 10_000.0 - 0.1))
                .collect();
            let h = c.index_lenient(&v).unwrap();
            (v, h)
        })
        .collect()
}

fn query(rng: &mut SplitMix64, c: &ComposedCurve) -> Vec<(f64, f64)> {
    c.leaves()
        .iter()
        .map(|d| {
            let mut at = || d.min() + (d.max() - d.min()) * (rng.below(1_201) as f64 / 1_000.0 - 0.1);
            let (a, b) = (at(), at());
            (a.min(b), a.max(b))
        })
        .collect()
}

fn holds(q: &[(f64, f64)], v: &[f64]) -> bool {
    q.iter().zip(v).all(|(&(lo, hi), &x)| lo <= x && x <= hi)
}

#[test]
fn plans_hold_every_record_and_certify_only_matches() {
    let mut rng = SplitMix64::new(71);
    for (name, c) in corpus() {
        let recs = records(&mut rng, &c, 3000);
        let clamped = |v: &[f64]| c.leaves().iter().zip(v).any(|(d, &x)| x < d.min() || x > d.max());
        for k in 0..25 {
            let q = query(&mut rng, &c);
            let hints = match k % 5 {
                0 => RangeComputeHints::unbounded(),
                1 => RangeComputeHints::default().with_max_ranges(1),
                2 => RangeComputeHints::default().with_max_ranges(9),
                3 => RangeComputeHints::default().with_max_ranges(20).with_priority(crate::Priority::WastePerRange),
                _ => RangeComputeHints::default().with_max_ranges(20).with_cost(4.0, 1.0).with_filter_price(2.0),
            };
            let plans = [
                c.plan(&q, Some(&hints)).unwrap().ranges,
                part::plan_forcing_oracle(&c, &q, &hints).unwrap().ranges,
                part::plan_eager(&c, &q, Predicate::Intersects, &hints).unwrap().ranges,
            ];
            assert_eq!(plans[0], plans[2], "{name}: lazy and eager splits differ");
            for ranges in &plans {
                assert!(hints.max_ranges.map_or(true, |m| ranges.len() <= m), "{name}");
                assert!(ranges.windows(2).all(|w| w[0].upper < w[1].lower), "{name}");
                for (v, h) in &recs {
                    let hit = ranges.iter().find(|r| r.contains(*h));
                    if holds(&q, v) {
                        // Queries reach records past a leaf's bounds only
                        // through the clamped cell, which may not meet them.
                        assert!(hit.is_some() || clamped(v), "{name}: {v:?} missed by {q:?}");
                    } else {
                        assert!(!hit.is_some_and(|r| r.contained), "{name}: {v:?} wrongly certified for {q:?}");
                    }
                }
            }
        }
        // A query a tenth in from every edge certifies a fair share of its records.
        let q: Vec<(f64, f64)> = c
            .leaves()
            .iter()
            .map(|d| (d.min() + 0.1 * (d.max() - d.min()), d.max() - 0.1 * (d.max() - d.min())))
            .collect();
        // A filter price makes certifying worth a split on its own.
        let hints = RangeComputeHints::unbounded().with_cost(0.0, 1.0).with_filter_price(1.0);
        let ranges = c.ranges(&q, Some(&hints)).unwrap();
        let hits: Vec<u64> = recs.iter().filter(|(v, _)| holds(&q, v)).map(|(_, h)| *h).collect();
        let certified = hits.iter().filter(|&&h| ranges.iter().any(|r| r.contained && r.contains(h))).count();
        assert!(certified * 8 > hits.len(), "{name}: certified {certified} of {}", hits.len());
    }
}

#[test]
fn unbounded_plans_are_tight() {
    // Every value a plan lists is a tile near the query: one whose box, grown
    // by one grid cell, meets it.
    let mut rng = SplitMix64::new(72);
    for (name, c) in corpus() {
        for _ in 0..12 {
            let q = query(&mut rng, &c);
            for r in c.ranges(&q, Some(&RangeComputeHints::unbounded())).unwrap() {
                for h in r.lower..=r.upper {
                    let Ok(cells) = c.invert_cells(h) else { continue };
                    let near = cells.iter().zip(&q).zip(c.leaves()).all(|((&(a, b), &(lo, hi)), d)| {
                        a - d.cell_width() <= hi && lo <= b + d.cell_width()
                    });
                    assert!(near, "{name}: {h} at {cells:?} for {q:?}");
                }
            }
        }
    }
}

#[test]
fn indices_round_trip_and_outlines_hold_their_points() {
    let mut rng = SplitMix64::new(73);
    for (name, c) in corpus() {
        let mut live = 0;
        let stored: Vec<u64> = records(&mut rng, &c, 1000).into_iter().map(|(_, h)| h).collect();
        for h in (0..(c.size() as u64).min(3000)).chain(stored) {
            match c.invert(h) {
                Ok(v) => {
                    live += 1;
                    assert_eq!(c.index(&v).unwrap(), h, "{name}");
                    let cells = c.invert_cells(h).unwrap();
                    assert!(cells.iter().zip(&v).all(|(&(a, b), &x)| a <= x && x <= b), "{name}");
                    let polygon = &c.outlines(h).unwrap()[0];
                    let at = c.leaves().iter().position(|d| d.name() == "x").unwrap();
                    assert!(inside(polygon, (v[at], v[at + 1])), "{name}: {h}");
                }
                Err(e) => assert!(matches!(e, SfcError::DeadCell(d) if d == h), "{name}: {e}"),
            }
        }
        assert!(live > 0, "{name}");
        for (v, h) in records(&mut rng, &c, 300) {
            assert!(c.invert(h).is_ok(), "{name}: a stored index is dead");
            assert!(c.index(&v).map_or(true, |i| i == h));
        }
        assert!(c.outlines(u64::MAX).is_err());
    }
}

/// Whether a point is in a convex polygon, give or take rounding.
fn inside(p: &[(f64, f64)], (x, y): (f64, f64)) -> bool {
    let turns: Vec<f64> = (0..p.len())
        .map(|i| {
            let ((ax, ay), (bx, by)) = (p[i], p[(i + 1) % p.len()]);
            (bx - ax) * (y - ay) - (by - ay) * (x - ax)
        })
        .collect();
    turns.iter().all(|&t| t >= -1e-9) || turns.iter().all(|&t| t <= 1e-9)
}

#[test]
fn matchers_follow_the_unbounded_plan() {
    let mut rng = SplitMix64::new(74);
    for (name, c) in corpus() {
        for _ in 0..4 {
            let q = query(&mut rng, &c);
            let ranges = c.ranges(&q, Some(&RangeComputeHints::unbounded())).unwrap();
            let m = c.matcher(&q, Predicate::Intersects).unwrap();
            for _ in 0..200 {
                let from = rng.below(c.size() as u64);
                let got = m.next(from).unwrap();
                assert!(got.map_or(true, |g| g >= from && ranges.iter().any(|r| r.contains(g))), "{name}");
                // Whatever the plan lists and the matcher skips is dead: a
                // contained range can run through values no record takes.
                let end = got.unwrap_or(c.size() as u64);
                for h in ranges.iter().flat_map(|r| r.lower.max(from)..=r.upper).take_while(|&h| h < end) {
                    assert!(c.invert(h).is_err(), "{name}: skipped {h} from {from} for {q:?}");
                }
            }
        }
    }
}

#[test]
fn aligned_trees_agree_with_bit_level_curves() {
    // Power-of-two tilings under Z-order use the bit-level curve for their
    // indices and their own tree for plans: both must order cells alike.
    for system in [TileSystem::Twindragon, TileSystem::Dragon, TileSystem::Triangle, TileSystem::Sierpinski] {
        let c = ComposedCurve::z_order(vec![tiling(system, if system == TileSystem::Triangle { 2 } else { 4 }), dim("t", 16)]).unwrap();
        assert!(c.curve().is_some());
        for h in 0..c.size() as u64 {
            let slots = c.invert_slots(h).unwrap();
            assert_eq!(part::product_index(&c, &slots), h, "{system}");
        }
        let h = ComposedCurve::hilbert(vec![tiling(system, 4), dim("t", if system == TileSystem::Triangle { 256 } else { 16 })]).unwrap();
        assert_eq!(h.warnings().count(), 0, "{system}: {:?}", h.diagnostics());
    }
}

#[test]
fn hull_planner_is_sound() {
    let mut rng = SplitMix64::new(75);
    for system in [TileSystem::Dragon, TileSystem::Triangle] {
        let c = ComposedCurve::hilbert(vec![dim("t", 8), tiling(system, 3)]).unwrap().with_planner(HullPlanner);
        let recs = records(&mut rng, &c, 2000);
        for _ in 0..30 {
            let q = query(&mut rng, &c);
            let ranges = c.ranges(&q, Some(&RangeComputeHints::default().with_max_ranges(12))).unwrap();
            for (v, h) in &recs {
                let hit = ranges.iter().find(|r| r.contains(*h));
                if c.index(v).is_ok() && holds(&q, v) {
                    assert!(hit.is_some());
                } else if !holds(&q, v) {
                    assert!(!hit.is_some_and(|r| r.contained));
                }
            }
        }
    }
}

#[test]
fn ordinal_containment_certifies_the_whole_space() {
    for (name, c) in corpus().into_iter().filter(|(n, _)| n.starts_with("alone") || n.starts_with("rm")) {
        let all: Vec<(f64, f64)> = c.leaves().iter().map(|d| (d.min(), d.max())).collect();
        let hints = RangeComputeHints::default().with_containment(Containment::Ordinal);
        let r = c.ranges(&all, Some(&hints)).unwrap();
        assert_eq!((r.len(), r[0].contained), (1, true), "{name}");
        // Clamped records land in edge tiles, so user space certifies less.
        assert!(!c.ranges(&all, Some(&RangeComputeHints::default().with_max_ranges(1))).unwrap()[0].contained, "{name}");
    }
}

#[test]
fn neighbours_on_a_tiling_stay_close_on_the_index() {
    // Continuous orders keep the mean index gap between adjacent grid points
    // within that of a row-major grid of the same size.
    for system in TileSystem::ALL {
        let c = ComposedCurve::row_major(vec![Tiling::new(
            system,
            match system.radix() {
                7 => 4,
                4 => 6,
                _ => 12,
            },
            Dimension::with_cells("x", 0.0, 1.0, 400).unwrap(),
            Dimension::with_cells("y", 0.0, 1.0, 400).unwrap(),
        )
        .unwrap()
        .into()])
        .unwrap();
        let mut seen: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
        for x in 0..400 {
            for y in 0..399 {
                let (a, b) = (c.index_ordinals(&[x, y]).unwrap(), c.index_ordinals(&[x, y + 1]).unwrap());
                if a != b {
                    seen.entry(a.min(b)).or_default().insert(a.max(b));
                }
            }
        }
        let mut gaps: Vec<u64> = seen.iter().flat_map(|(a, bs)| bs.iter().map(move |b| b - a)).collect();
        gaps.sort_unstable();
        let median = gaps[gaps.len() / 2];
        assert!((median as f64) < (c.size() as f64).sqrt(), "{system}: median gap {median}");
    }
}

#[test]
fn diagnostics_and_estimates_cover_tilings() {
    let c = ComposedCurve::row_major(vec![tiling(TileSystem::Gosper, 2)]).unwrap();
    assert_eq!(c.warnings().count(), 0);
    let [d] = c.diagnostics() else { panic!("{:?}", c.diagnostics()) };
    assert!(d.severity == Severity::Info && matches!(d.kind, DiagnosticKind::DeadTiles { per_mille: 300..=700 }), "{d}");
    // A Sierpinski square has no dead tiles.
    assert!(ComposedCurve::row_major(vec![tiling(TileSystem::Sierpinski, 5)]).unwrap().diagnostics().is_empty());
    let h = ComposedCurve::hilbert(vec![dim("x", 8), tiling(TileSystem::Gosper, 2)]).unwrap();
    assert!(h.warnings().any(|d| d.kind == DiagnosticKind::MisalignedSlot));
    assert!(h.warnings().any(|d| d.kind == DiagnosticKind::DuplicateDimension("x".into())));
    let e = h.estimate(&QueryProfile::new(vec![Some(0.1), Some(0.2), Some(0.2)]).unwrap()).unwrap();
    assert!(e.last().unwrap().ranges >= 1.0 && e.last().unwrap().waste <= e[0].waste);
    // Extents and out-of-range ordinals are refused.
    assert!(c.index_extent(&[(0.0, 5.0), (1.0, 1.0)]).unwrap_err().to_string().contains("single values"));
    assert!(matches!(c.index_ordinals(&[0, 80]), Err(SfcError::OrdinalOutOfRange { dim: 1, .. })));
}
