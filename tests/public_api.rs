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
