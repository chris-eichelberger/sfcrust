//! Exercises the crate through its public API only, in the shape SFCurve users expect.

use sfcurve::compose::{ComposedCurve, DiagnosticKind};
use sfcurve::geo::{HilbertCurve2D, SpaceFillingCurve2D, ZCurve2D};
use sfcurve::{
    CompactHilbertCurve, Curve, CurveFamily, Dimension, IndexRange, OrdinalBox, RangeComputeHints, RowMajorCurve,
    SfcError, ZCurve, Z2, Z3,
};

#[test]
fn sfcurve_style_2d_usage() {
    let curves: [Box<dyn SpaceFillingCurve2D>; 2] =
        [Box::new(ZCurve2D::new(16).unwrap()), Box::new(HilbertCurve2D::new(16).unwrap())];
    for sfc in &curves {
        let idx = sfc.to_index(-77.0365, 38.8977);
        let (x, y) = sfc.to_point(idx).unwrap();
        assert!((x + 77.0365).abs() < 0.01 && (y - 38.8977).abs() < 0.01);

        let ranges = sfc.to_ranges(-77.1, 38.8, -76.9, 39.0, None).unwrap();
        assert!(ranges.iter().any(|r| r.contains(idx)));
        let (lower, upper, _) = ranges[0].tuple();
        assert!(lower <= upper);
    }
}

#[test]
fn raw_curves_share_one_trait() {
    let curves: Vec<Box<dyn Curve>> = vec![
        Box::new(ZCurve::new(&[10, 12]).unwrap()),
        Box::new(CompactHilbertCurve::new(&[10, 12]).unwrap()),
        Box::new(RowMajorCurve::new(&[10, 12]).unwrap()),
        CurveFamily::CompactHilbert.build(&[8, 8, 6]).unwrap(),
    ];
    for c in &curves {
        let p: Vec<u64> = c.precisions().iter().map(|&m| (1 << (m - 1)) + 3).collect();
        assert_eq!(c.invert(c.index(&p).unwrap()).unwrap(), p);
        let q = OrdinalBox::from_bounds(&p.iter().map(|&v| (v - 3, v + 3)).collect::<Vec<_>>()).unwrap();
        let r = c.ranges(&q, &RangeComputeHints::unbounded()).unwrap();
        let cells: u128 = r.iter().map(IndexRange::cells).sum();
        assert_eq!(cells, 7u128.pow(c.dims() as u32), "{:?}", c.family());
    }
}

#[test]
fn fixed_width_z_codecs() {
    assert_eq!(Z2::new(0b11, 0b01).0, 0b0111);
    assert_eq!(Z3::new(1, 1, 1).0, 0b111);
    assert_eq!(Z2(0b0111).decode(), (0b11, 0b01));
}

#[test]
fn spatio_temporal_composition() {
    let week = 7.0 * 24.0 * 3600.0;
    let space = ComposedCurve::hilbert(vec![
        Dimension::longitude(18).unwrap().into(),
        Dimension::latitude(18).unwrap().into(),
    ])
    .unwrap();
    let st = ComposedCurve::z_order(vec![Dimension::new("time", 0.0, week, 16).unwrap().into(), space.into()])
        .unwrap();
    assert_eq!(st.total_bits(), 52);
    assert_eq!(
        st.diagnostics().iter().map(|d| &d.kind).collect::<Vec<_>>(),
        [&DiagnosticKind::PrecisionImbalance { min: 16, max: 36 }]
    );
    assert!(matches!(st.strict(), Err(SfcError::Rejected(_))));
}

#[test]
fn spatio_temporal_queries() {
    let week = 7.0 * 24.0 * 3600.0;
    let space = ComposedCurve::hilbert(vec![
        Dimension::longitude(12).unwrap().into(),
        Dimension::latitude(12).unwrap().into(),
    ])
    .unwrap();
    let st = ComposedCurve::z_order(vec![Dimension::new("time", 0.0, week, 16).unwrap().into(), space.into()])
        .unwrap();
    let point = [86_400.0, -77.0365, 38.8977];
    let idx = st.index(&point).unwrap();
    let query = [(80_000.0, 90_000.0), (-77.1, -76.9), (38.8, 39.0)];
    let ranges = st.ranges(&query, Some(&RangeComputeHints::default().with_max_ranges(64))).unwrap();
    assert!(ranges.len() <= 64);
    assert!(ranges.iter().any(|r| r.contains(idx)));
}

#[test]
fn tree_planner_through_the_public_api() {
    use sfcurve::engine;
    use sfcurve::Priority;
    let curve = CompactHilbertCurve::new(&[21, 20, 20]).unwrap();
    let q = OrdinalBox::from_bounds(&[(500_000, 520_000), (300_000, 300_400), (1_000, 90_000)]).unwrap();
    for priority in [Priority::Waste, Priority::BreadthFirst] {
        let hints = RangeComputeHints::default().with_max_ranges(256).with_priority(priority);
        let plan = engine::plan(&curve, &q, &hints).unwrap();
        assert!(!plan.ranges.is_empty() && plan.ranges.len() <= 256);
        assert_eq!(plan.stats.matched, 20_001 * 401 * 89_001);
        assert!(plan.stats.scanned >= plan.stats.matched);
    }
}

#[test]
fn peano_xz_and_extents_through_the_public_api() {
    use sfcurve::compose::Extent;
    use sfcurve::{PeanoCurve, Predicate, XZ2};

    let peano = PeanoCurve::new(2, 5).unwrap();
    let h = peano.index(&[100, 200]).unwrap();
    assert_eq!(peano.invert(h).unwrap(), [100, 200]);
    let q = OrdinalBox::from_bounds(&[(90, 110), (190, 210)]).unwrap();
    assert!(peano.ranges(&q, &RangeComputeHints::default()).unwrap().iter().any(|r| r.contains(h)));

    let xz = XZ2::new(12, (-180.0, 180.0), (-90.0, 90.0)).unwrap();
    let parcel = xz.index(-77.04, 38.89, -77.03, 38.90).unwrap();
    let ranges = xz.ranges(&[[-77.1, 38.8, -77.0, 39.0]], Some(64)).unwrap();
    assert!(ranges.len() <= 64 && ranges.iter().any(|r| r.contains(parcel)));

    let tracks = ComposedCurve::z_order(vec![
        Dimension::with_cells("hour", 0.0, 168.0, 168).unwrap().into(),
        Extent::new(vec![Dimension::longitude(12).unwrap(), Dimension::latitude(12).unwrap()]).unwrap().into(),
    ])
    .unwrap();
    let track = tracks.index_extent(&[(30.5, 30.5), (-77.2, -76.8), (38.7, 39.1)]).unwrap();
    let plan = tracks.plan_with(&[(30.0, 31.0), (-77.0, -76.9), (38.9, 39.0)], Predicate::Intersects, None).unwrap();
    assert!(plan.ranges.iter().any(|r| r.contains(track)));
    let within = tracks.plan_with(&[(30.0, 31.0), (-77.0, -76.9), (38.9, 39.0)], Predicate::Within, None).unwrap();
    assert!(!within.ranges.iter().any(|r| r.contains(track) && r.contained));

    // Flights: a box in longitude, latitude, altitude and time.
    let dims = [("lon", -180.0, 180.0), ("lat", -90.0, 90.0), ("alt", 0.0, 20_000.0), ("t", 0.0, 604_800.0)];
    let flights = ComposedCurve::row_major(vec![
        Extent::new(dims.iter().map(|&(n, lo, hi)| Dimension::new(n, lo, hi, 15).unwrap()).collect()).unwrap().into(),
    ])
    .unwrap();
    let flight = flights.index_extent(&[(-77.5, -73.8), (38.9, 40.7), (0.0, 9_000.0), (3_600.0, 8_000.0)]).unwrap();
    let hints = RangeComputeHints::default().with_max_ranges(64);
    let over = [(-75.0, -74.9), (39.9, 40.0), (5_000.0, 6_000.0), (5_000.0, 5_600.0)];
    let plan = flights.plan_with(&over, Predicate::Intersects, Some(&hints)).unwrap();
    assert!(plan.ranges.len() <= 64 && plan.ranges.iter().any(|r| r.contains(flight)));
    assert!(plan.stats.scanned < flights.size() / 1000);
}

#[test]
fn containment_density_and_filter_price_through_the_public_api() {
    use std::sync::Arc;
    use sfcurve::{Containment, Histogram};

    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("hour", 0.0, 168.0, 168).unwrap().into(),
        Dimension::longitude(10).unwrap().into(),
    ])
    .unwrap();
    // 10.5 to 12.5 hours: cells 10 and 12 are only partly inside.
    let q = [(10.5, 12.5), (-180.0, 180.0)];
    let user = c.plan(&q, Some(&RangeComputeHints::unbounded())).unwrap();
    let ordinal = c.plan(&q, Some(&RangeComputeHints::unbounded().with_containment(Containment::Ordinal))).unwrap();
    assert!(ordinal.ranges.iter().all(|r| r.contained));
    assert!(user.ranges.iter().any(|r| !r.contained));
    assert_eq!(user.stats.scanned, ordinal.stats.scanned);

    let histogram = Histogram::new(c.size(), &[1.0, 0.0, 0.0, 5.0]).unwrap();
    let hints = RangeComputeHints::default()
        .with_max_ranges(8)
        .with_cost(10.0, 1.0)
        .with_filter_price(0.5)
        .with_density(Arc::new(histogram));
    let plan = c.plan(&q, Some(&hints)).unwrap();
    assert!(plan.ranges.len() <= 8);
    assert!(plan.stats.expected_records.is_some());
}

#[test]
fn static_analysis_through_the_public_api() {
    use sfcurve::compose::{DiagnosticKind, QueryProfile};
    let space = ComposedCurve::z_order(vec![Dimension::longitude(10).unwrap().into(), Dimension::latitude(10).unwrap().into()])
        .unwrap();
    let c = ComposedCurve::row_major(vec![space.into(), Dimension::with_cells("hour", 0.0, 168.0, 168).unwrap().into()])
        .unwrap();
    let hour_only = QueryProfile::of(&c, &[(-180.0, 180.0), (-90.0, 90.0), (24.0, 30.0)]).unwrap();
    let estimates = c.estimate(&hour_only).unwrap();
    assert_eq!(estimates[0].depth, 0);
    assert!(estimates.last().unwrap().ranges > 1000.0);
    let warnings = c.diagnose(&hour_only).unwrap();
    assert!(matches!(warnings[0].kind, DiagnosticKind::RangeAmplification { .. }));
    let depth = c.suggest_precision(&hour_only, 256).unwrap();
    let plan = c.plan(&[(-180.0, 180.0), (-90.0, 90.0), (24.0, 30.0)], Some(&RangeComputeHints::default().with_precision(depth))).unwrap();
    assert!(plan.ranges.len() <= 1024);
}

#[test]
fn tree_checks_and_cost_model_constructor() {
    use sfcurve::{tree, CostModel, PeanoCurve, SfcError, ZCurve};
    tree::verify(&ZCurve::new(&[10, 12]).unwrap(), 100, 7).unwrap();
    tree::verify(&PeanoCurve::new(2, 5).unwrap(), 100, 7).unwrap();
    let cost = CostModel::new(100.0, 1.0).with_filter_price(0.5);
    assert_eq!((cost.per_range, cost.per_value, cost.per_filtered), (100.0, 1.0, 0.5));
    let err = SfcError::InvalidTree("x".into());
    assert_eq!(err.to_string(), "invalid index tree: x");
}

#[test]
fn skip_scan_and_planner_choice_through_the_public_api() {
    use sfcurve::{engine, Algorithm, Predicate, ZCurve};
    // BIGMIN: from an index outside the box, the next index inside it.
    let z = ZCurve::new(&[3, 3]).unwrap();
    let q = OrdinalBox::from_bounds(&[(2, 3), (2, 6)]).unwrap();
    let m = engine::matcher(&z, &q).unwrap();
    let inside: Vec<u64> = (0..64).filter(|&h| q.contains(&z.invert(h).unwrap())).collect();
    for h in 0..64 {
        assert_eq!(m.next(h).unwrap(), inside.iter().copied().find(|&x| x >= h));
    }
    let tree = z.ranges(&q, &RangeComputeHints::default()).unwrap();
    let phase1 = z.ranges(&q, &RangeComputeHints::default().with_algorithm(Algorithm::Phase1)).unwrap();
    let cells = |r: &[sfcurve::IndexRange]| r.iter().map(|x| x.cells()).sum::<u128>();
    assert_eq!(cells(&tree), inside.len() as u128);
    assert_eq!(cells(&phase1), inside.len() as u128);

    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("hour", 0.0, 168.0, 168).unwrap().into(),
        Dimension::longitude(8).unwrap().into(),
    ])
    .unwrap();
    let query = [(10.0, 12.0), (-10.0, 10.0)];
    let m = c.matcher(&query, Predicate::Intersects).unwrap();
    let h = c.index(&[11.0, 0.0]).unwrap();
    assert!(m.may_match(h).unwrap());
    let first = m.next(0).unwrap().unwrap();
    assert!(first <= h);
    let plan = c.plan(&query, Some(&RangeComputeHints::unbounded())).unwrap();
    assert_eq!(first, plan.ranges[0].lower);
}

#[test]
fn extremes_through_the_public_api() {
    use sfcurve::compose::Extremes;
    use sfcurve::{Predicate, RunnerUpCurve};

    // Twelve metrics with levels at 97, 99 and 99.9, and then the day.
    let metrics = (0..12).map(|k| Dimension::with_levels(format!("m{k}"), &[97.0, 99.0, 99.9]).unwrap()).collect();
    let days = Dimension::with_cells("day", 0.0, 365.0, 365).unwrap();
    let curve = ComposedCurve::row_major(vec![Extremes::new(metrics).unwrap().into(), days.into()]).unwrap().strict().unwrap();
    let mut state = 11u64;
    let mut below = |n: u64| {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % n
    };
    let rows: Vec<Vec<f64>> = (0..60_000)
        .map(|_| {
            let mut row: Vec<f64> = (0..12).map(|_| below(100_000) as f64 / 1000.0).collect();
            row.push(below(365) as f64);
            row
        })
        .collect();
    let index: Vec<u64> = rows.iter().map(|r| curve.index(r).unwrap()).collect();

    // Metric 5 above 99, over a month.
    let mut query = vec![(f64::NEG_INFINITY, f64::INFINITY); 13];
    query[5] = (99.0, f64::INFINITY);
    query[12] = (100.0, 129.5);
    let matches = |r: &[f64]| r[5] >= 99.0 && (100.0..=129.5).contains(&r[12]);
    let plan = curve.plan(&query, Some(&RangeComputeHints::default().with_max_ranges(64))).unwrap();
    let matcher = curve.matcher(&query, Predicate::Intersects).unwrap();
    let (mut read, mut hits) = (0, 0);
    for (row, &i) in rows.iter().zip(&index) {
        let range = plan.ranges.iter().find(|r| r.contains(i));
        assert!(range.is_some() || !matches(row), "{row:?} lost");
        assert!(!range.is_some_and(|r| r.contained) || matches(row), "{row:?} certified");
        assert!(!matches(row) || matcher.may_match(i).unwrap());
        read += usize::from(range.is_some());
        hits += usize::from(matches(row));
    }
    assert!(hits > 20 && read < 4 * hits, "read {read} rows for {hits}");

    // The curve on its own: what a row's place says about it.
    let raw = RunnerUpCurve::new(&[4; 12]).unwrap();
    let place = raw.standing(raw.index(&[0, 0, 3, 0, 1, 0, 0, 1, 0, 0, 0, 0]).unwrap()).unwrap();
    assert_eq!((place.winner, place.level, place.runner_up_level), (2, 3, 1));
}

fn cells(name: &str, n: u64) -> sfcurve::compose::Component {
    Dimension::with_cells(name, 0.0, n as f64, n).unwrap().into()
}

/// Boxes of leaf cells of `curve`, as inclusive corners.
fn boxes(curve: &ComposedCurve) -> Vec<(Vec<u64>, Vec<u64>)> {
    let mut state = 9u64;
    let mut below = |n: u64| {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % n
    };
    (0..300)
        .map(|_| {
            let ends = curve.leaves().iter().map(|d| (below(d.cells()), below(d.cells()))).collect::<Vec<_>>();
            (ends.iter().map(|e| e.0.min(e.1)).collect(), ends.iter().map(|e| e.0.max(e.1)).collect())
        })
        .collect()
}

/// Whether every cell of a box lies between the indices of its corners.
fn corners_bracket(curve: &ComposedCurve) -> bool {
    boxes(curve).iter().all(|(lo, hi)| {
        let (first, last) = (curve.index_ordinals(lo).unwrap(), curve.index_ordinals(hi).unwrap());
        (0..curve.size() as u64).all(|i| {
            let inside = curve.invert_ordinals(i).is_ok_and(|o| o.iter().zip(lo.iter().zip(hi)).all(|(v, (a, b))| a <= v && v <= b));
            !inside || (first <= i && i <= last)
        })
    })
}

#[test]
fn z_order_brackets_a_box_by_its_corners() {
    // So one BETWEEN on the two corners' indices finds every match.
    let z = |c| ComposedCurve::z_order(c).unwrap();
    assert!(corners_bracket(&z(vec![cells("x", 16), cells("y", 16)])));
    assert!(corners_bracket(&z(vec![cells("x", 7), cells("y", 24), cells("t", 3)])));
    let nested = z(vec![cells("x", 5), cells("y", 8)]);
    assert!(corners_bracket(&ComposedCurve::row_major(vec![cells("t", 6), nested.into()]).unwrap()));
    // Curves that turn give no such promise.
    assert!(!corners_bracket(&ComposedCurve::hilbert(vec![cells("x", 16), cells("y", 16)]).unwrap()));
    assert!(!corners_bracket(&ComposedCurve::peano(vec![cells("x", 9), cells("y", 9)]).unwrap()));
}

#[test]
fn dividing_a_hexagon_index_gives_its_parent_tile() {
    use sfcurve::{TileCurve, TileSystem};
    let curve = TileCurve::new(TileSystem::Gosper, 4, 2000, 2000).unwrap();
    // Centers of the 49 cells that share index / 49 stay within one tile's
    // width; those of any other parent's lie apart on average.
    let center = |i: u64| {
        let p = curve.outline(i).unwrap();
        let n = p.len() as f64;
        (p.iter().map(|c| c.0).sum::<f64>() / n, p.iter().map(|c| c.1).sum::<f64>() / n)
    };
    let apart = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).hypot(a.1 - b.1);
    let cell = apart(center(0), center(1));
    for parent in 0..curve.size() as u64 / 49 {
        let mine: Vec<_> = (parent * 49..(parent + 1) * 49).map(center).collect();
        let widest = mine.iter().flat_map(|&a| mine.iter().map(move |&b| apart(a, b))).fold(0.0, f64::max);
        assert!(widest < 8.0 * cell, "parent {parent} spans {} cells", widest / cell);
    }
}

#[test]
fn hexagons_have_six_equally_distant_neighbors() {
    use sfcurve::{TileCurve, TileSystem};
    let curve = TileCurve::new(TileSystem::Gosper, 3, 1000, 1000).unwrap();
    let corners: Vec<Vec<(f64, f64)>> = (0..curve.size() as u64).map(|i| curve.outline(i).unwrap()).collect();
    let center = |p: &Vec<(f64, f64)>| (p.iter().map(|c| c.0).sum::<f64>() / 6.0, p.iter().map(|c| c.1).sum::<f64>() / 6.0);
    let near = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).hypot(a.1 - b.1) < 1e-9;
    let mut inner = 0;
    for a in &corners {
        let touching: Vec<f64> = corners
            .iter()
            .filter(|b| *b != a && a.iter().filter(|&&p| b.iter().any(|&q| near(p, q))).count() == 2)
            .map(|b| (center(a).0 - center(b).0).hypot(center(a).1 - center(b).1))
            .collect();
        if touching.len() == 6 {
            inner += 1;
            assert!(touching.iter().all(|d| (d - touching[0]).abs() < 1e-6), "{touching:?}");
        }
    }
    assert!(inner > 200, "only {inner} cells have all their neighbors");
}
