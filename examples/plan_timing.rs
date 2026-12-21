//! Prints tree-planner statistics and timings next to the Phase 1 planner's.
use std::time::Instant;

use sfcurve::compose::{ComposedCurve, Extent};
use sfcurve::{engine, CompactHilbertCurve, Curve, Dimension, IndexRange, OrdinalBox, Predicate, RangeComputeHints, ZCurve, XZ2};

fn main() {
    composed();
    extents();
    filter_price();
    let curves: Vec<Box<dyn Curve>> =
        vec![Box::new(ZCurve::new(&[21, 21, 21]).unwrap()), Box::new(CompactHilbertCurve::new(&[21, 21, 21]).unwrap())];
    let q = OrdinalBox::from_bounds(&[(1_000_000, 1_004_000), (700_000, 703_000), (50_000, 56_000)]).unwrap();
    for curve in &curves {
        for m in [64, 256, 1024] {
            let hints = RangeComputeHints::default().with_max_ranges(m);
            let start = Instant::now();
            let plan = engine::plan(curve.as_ref(), &q, &hints).unwrap();
            let tree_time = start.elapsed();
            let start = Instant::now();
            let phase1 = curve.ranges(&q, &hints.clone().with_algorithm(sfcurve::Algorithm::Phase1)).unwrap();
            let phase1_time = start.elapsed();
            let phase1_scanned: u128 = phase1.iter().map(IndexRange::cells).sum();
            println!(
                "{:?} M={m}: tree waste ratio {:.4} in {:?} ({} splits); phase 1 waste ratio {:.4} in {:?}",
                curve.family(),
                plan.stats.waste as f64 / plan.stats.matched as f64,
                tree_time,
                plan.stats.splits,
                (phase1_scanned - plan.stats.matched) as f64 / plan.stats.matched as f64,
                phase1_time
            );
        }
    }
}

/// Composed layouts: an aligned power-of-two one, a mixed-radix one, and a
/// misaligned one planned through the interval oracle.
fn composed() {
    let space = || {
        ComposedCurve::hilbert(vec![Dimension::longitude(16).unwrap().into(), Dimension::latitude(16).unwrap().into()])
            .unwrap()
    };
    let layouts = [
        ("Z(time 2^10, H(lon, lat))", ComposedCurve::z_order(vec![Dimension::new("t", 0.0, 168.0, 10).unwrap().into(), space().into()]).unwrap()),
        ("Z(hour 168, H(lon, lat))", ComposedCurve::z_order(vec![Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(), space().into()]).unwrap()),
        ("H(hour 168, Z(lon 1000, lat 500)), misaligned", ComposedCurve::hilbert(vec![
            Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(),
            ComposedCurve::z_order(vec![
                Dimension::with_cells("lon", -180.0, 180.0, 1000).unwrap().into(),
                Dimension::with_cells("lat", -90.0, 90.0, 500).unwrap().into(),
            ]).unwrap().into(),
        ]).unwrap()),
    ];
    let q = [(24.0, 30.0), (-77.5, -76.5), (38.5, 39.5)];
    for (name, c) in &layouts {
        for m in [64, 1024] {
            let hints = RangeComputeHints::default().with_max_ranges(m);
            let start = Instant::now();
            let plan = c.plan(&q, Some(&hints)).unwrap();
            println!(
                "{name} M={m}: waste ratio {:.4}, {} ranges, {} splits, {:?}",
                plan.stats.waste as f64 / plan.stats.matched as f64,
                plan.ranges.len(),
                plan.stats.splits,
                start.elapsed()
            );
        }
    }
}

/// Extents: a standalone XZ2 curve and hourly bins composed with an XZ2
/// extent, under both predicates.
fn extents() {
    let xz = XZ2::new(12, (-180.0, 180.0), (-90.0, 90.0)).unwrap();
    let window = [[-77.5, 38.5, -76.5, 39.5]];
    for m in [64, 1024] {
        let hints = RangeComputeHints::default().with_max_ranges(m);
        let start = Instant::now();
        let ranges = xz.ranges_with(&window, Predicate::Intersects, &hints).unwrap();
        println!("XZ2(g=12) M={m}: {} ranges, {:?}", ranges.len(), start.elapsed());
    }
    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(),
        Extent::new(vec![Dimension::longitude(12).unwrap(), Dimension::latitude(12).unwrap()]).unwrap().into(),
    ])
    .unwrap();
    let q = [(24.0, 30.0), (-77.5, -76.5), (38.5, 39.5)];
    for predicate in [Predicate::Intersects, Predicate::Within] {
        for m in [64, 1024] {
            let hints = RangeComputeHints::default().with_max_ranges(m);
            let start = Instant::now();
            let plan = c.plan_with(&q, predicate, Some(&hints)).unwrap();
            println!(
                "Z(hour 168, XZ2(g=12)) {predicate:?} M={m}: waste ratio {:.4}, {} ranges, {} splits, {:?}",
                plan.stats.waste as f64 / plan.stats.matched as f64,
                plan.ranges.len(),
                plan.stats.splits,
                start.elapsed()
            );
        }
    }
}

/// The filter price's dynamic program against the greedy rule.
fn filter_price() {
    let space = ComposedCurve::hilbert(vec![Dimension::longitude(16).unwrap().into(), Dimension::latitude(16).unwrap().into()]).unwrap();
    let c = ComposedCurve::z_order(vec![Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(), space.into()]).unwrap();
    let q = [(24.0, 30.0), (-77.5, -76.5), (38.5, 39.5)];
    for m in [64, 1024] {
        for gamma in [0.0, 4.0] {
            let hints = RangeComputeHints::default().with_max_ranges(m).with_cost(100.0, 1.0).with_filter_price(gamma);
            let start = Instant::now();
            let plan = c.plan(&q, Some(&hints)).unwrap();
            println!(
                "filter price {gamma} M={m}: {} ranges, {} splits, scanned {}, filtered {}, {:?}",
                plan.ranges.len(),
                plan.stats.splits,
                plan.stats.scanned,
                plan.stats.filtered,
                start.elapsed()
            );
        }
    }
}
