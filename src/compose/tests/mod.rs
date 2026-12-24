use super::*;
use crate::testkit::SplitMix64;
use crate::{IndexRange, OrdinalBox, ZCurve};

mod extremes;
mod m3;
mod m4;
mod m5;
mod m6;
mod m7;
mod p3;
mod tiles;

fn dim(name: &str, bits: u32) -> Component {
    Dimension::new(name, 0.0, 100.0, bits).unwrap().into()
}

/// Z( Hilbert(x:2, y:2), t:3 ): 7 bits, small enough to enumerate.
fn nested() -> ComposedCurve {
    let inner = ComposedCurve::hilbert(vec![dim("x", 2), dim("y", 2)]).unwrap();
    ComposedCurve::z_order(vec![inner.into(), dim("t", 3)]).unwrap()
}

/// The ordinal of each component at `h`, in a list that held other values.
fn slots_at(c: &ComposedCurve, h: u64) -> Vec<u64> {
    let mut slots = vec![u64::MAX; c.components().len()];
    c.invert_slots(h, &mut slots).unwrap();
    slots
}

fn random_query(rng: &mut SplitMix64, leaves: usize) -> Vec<(f64, f64)> {
    (0..leaves)
        .map(|_| {
            let (a, b) = (rng.unit() * 120.0 - 10.0, rng.unit() * 120.0 - 10.0);
            (a.min(b), a.max(b))
        })
        .collect()
}

/// Checks soundness of composed ranges by enumerating every index.
fn assert_sound(curve: &ComposedCurve, query: &[(f64, f64)], ranges: &[IndexRange]) {
    let intervals: Vec<Option<(u64, u64)>> =
        curve.leaves().iter().zip(query).map(|(d, &(lo, hi))| d.ordinal_interval(lo, hi).unwrap()).collect();
    let inside = |h: u64| {
        let ords = curve.invert_ordinals(h).unwrap();
        ords.iter().zip(&intervals).all(|(o, iv)| iv.is_some_and(|(a, b)| a <= *o && *o <= b))
    };
    for w in ranges.windows(2) {
        assert!(w[0].upper < w[1].lower);
    }
    for h in 0..(1u64 << curve.total_bits()) {
        let covering = ranges.iter().find(|r| r.contains(h));
        if inside(h) {
            assert!(covering.is_some(), "index {h} inside the query is not covered");
        }
        if let Some(r) = covering {
            assert!(!r.contained || inside(h), "covered range {r:?} holds {h} outside the query");
        }
    }
}

#[test]
fn bits_and_leaves() {
    let c = nested();
    assert_eq!(c.total_bits(), 7);
    assert_eq!(c.leaf_count(), 3);
    assert_eq!(c.curve().unwrap().precisions(), &[4, 3]);
    assert_eq!(c.leaves().iter().map(|d| d.name()).collect::<Vec<_>>(), ["x", "y", "t"]);
    assert_eq!(c.components()[0].bits(), Some(4));
    assert_eq!(c.components()[0].cardinality(), 16);
    assert_eq!(c.components()[0].leaf_count(), 2);
    assert!(c.diagnostics().is_empty(), "{:?}", c.diagnostics());
}

#[test]
fn construction_errors() {
    assert!(matches!(ComposedCurve::z_order(vec![]), Err(SfcError::Composition(_))));
    let wide = vec![dim("a", 40), dim("b", 30)];
    assert!(matches!(ComposedCurve::z_order(wide), Err(SfcError::InvalidPrecision(_))));
    let z = Box::new(ZCurve::new(&[3, 3]).unwrap());
    assert!(matches!(
        ComposedCurve::with_curve(z, vec![dim("a", 3)]),
        Err(SfcError::DimensionMismatch { expected: 2, actual: 1 })
    ));
    let z = Box::new(ZCurve::new(&[3, 3]).unwrap());
    let err = ComposedCurve::with_curve(z, vec![dim("a", 3), dim("b", 4)]).unwrap_err();
    assert!(matches!(&err, SfcError::Composition(m) if m.contains("component 1 supplies 4 bits")), "{err}");
    assert!(ComposedCurve::new(CurveFamily::Custom, vec![dim("a", 3)]).is_err());
}

#[test]
fn non_power_of_two_components() {
    let week = Dimension::with_cells("day", 0.0, 7.0, 7).unwrap();
    let c = ComposedCurve::z_order(vec![week.clone().into(), dim("x", 3)]).unwrap();
    assert_eq!((c.size(), c.total_bits()), (56, 6));
    assert!(c.curve().is_none());
    let z = Box::new(ZCurve::new(&[3, 3]).unwrap());
    let err = ComposedCurve::with_curve(z, vec![week.into(), dim("x", 3)]).unwrap_err();
    assert!(matches!(&err, SfcError::Composition(m) if m.contains("supplies 7 cells")), "{err}");
    let c = Component::from(Dimension::with_cells("t", 0.0, 1.0, 9).unwrap());
    assert_eq!((c.bits(), c.resolution_bits()), (None, 4));
}

#[test]
fn index_and_invert_round_trip() {
    let c = nested();
    for h in 0..128 {
        let center = c.invert(h).unwrap();
        assert_eq!(c.index(&center).unwrap(), h);
        let cells = c.invert_cells(h).unwrap();
        for (v, (lo, hi)) in center.iter().zip(&cells) {
            assert!(lo <= v && v <= hi);
        }
        assert_eq!(c.ordinals(&center).unwrap(), c.invert_ordinals(h).unwrap());
    }
}

#[test]
fn nested_index_matches_manual_composition() {
    let c = nested();
    let inner = ComposedCurve::hilbert(vec![dim("x", 2), dim("y", 2)]).unwrap();
    let (x, y, t) = (30.0, 80.0, 55.0);
    let manual = c.curve().unwrap().index(&[inner.index(&[x, y]).unwrap(), 4]).unwrap();
    assert_eq!(c.index(&[x, y, t]).unwrap(), manual);
}

#[test]
fn strict_and_lenient_indexing() {
    let c = nested();
    assert!(matches!(c.index(&[1.0, 2.0]), Err(SfcError::DimensionMismatch { .. })));
    assert!(matches!(c.index(&[1.0, 2.0, 101.0]), Err(SfcError::ValueOutOfBounds { .. })));
    assert_eq!(c.index_lenient(&[1.0, 2.0, 101.0]).unwrap(), c.index(&[1.0, 2.0, 100.0]).unwrap());
    assert!(c.invert(128).is_err());
    assert!(c.ranges(&[(0.0, 1.0)], None).is_err());
}

#[test]
fn composed_ranges_are_sound() {
    let mut rng = SplitMix64::new(53);
    let c = nested();
    for hints in [RangeComputeHints::unbounded(), RangeComputeHints::default().with_max_ranges(3)] {
        for _ in 0..200 {
            let q = random_query(&mut rng, 3);
            let r = c.ranges(&q, Some(&hints)).unwrap();
            if let Some(max) = hints.max_ranges {
                assert!(r.len() <= max);
            }
            assert_sound(&c, &q, &r);
        }
    }
}

#[test]
fn deeper_composition_is_sound() {
    // Hilbert( Z( RowMajor(a:1, b:1), c:2 ), Z(d:2, e:2) )
    let rm = ComposedCurve::row_major(vec![dim("a", 1), dim("b", 1)]).unwrap();
    let z1 = ComposedCurve::z_order(vec![rm.into(), dim("c", 2)]).unwrap();
    let z2 = ComposedCurve::z_order(vec![dim("d", 2), dim("e", 2)]).unwrap();
    let c = ComposedCurve::hilbert(vec![z1.into(), z2.into()]).unwrap();
    assert_eq!(c.total_bits(), 8);
    let mut rng = SplitMix64::new(59);
    for _ in 0..150 {
        let q = random_query(&mut rng, 5);
        assert_sound(&c, &q, &c.ranges(&q, Some(&RangeComputeHints::unbounded())).unwrap());
    }
}

#[test]
fn flat_composition_is_exact() {
    let c = ComposedCurve::z_order(vec![dim("x", 3), dim("y", 3)]).unwrap();
    let mut rng = SplitMix64::new(61);
    for _ in 0..100 {
        let q = random_query(&mut rng, 2);
        let r = c.ranges(&q, Some(&RangeComputeHints::unbounded().with_containment(crate::Containment::Ordinal))).unwrap();
        assert!(r.iter().all(|r| r.contained));
        assert_sound(&c, &q, &r);
    }
}

#[test]
fn hull_planner_loosens_fragmented_children_and_tree_planner_does_not() {
    let c = nested().with_planner(HullPlanner);
    // x spans two Hilbert quadrants, y one cell, which the inner curve cannot
    // express as a single contiguous run.
    let q = [(10.0, 60.0), (10.0, 20.0), (0.0, 100.0)];
    let r = c.ranges(&q, Some(&RangeComputeHints::unbounded())).unwrap();
    assert!(!r.is_empty() && r.iter().all(|r| !r.contained));
    let r = nested().ranges(&q, Some(&RangeComputeHints::unbounded().with_containment(crate::Containment::Ordinal))).unwrap();
    assert!(!r.is_empty() && r.iter().all(|r| r.contained));
    // A query the inner curve answers with one covered run stays exact.
    let q = [(0.0, 100.0), (0.0, 100.0), (0.0, 40.0)];
    let r = c.ranges(&q, Some(&RangeComputeHints::unbounded().with_containment(crate::Containment::Ordinal))).unwrap();
    assert!(r.iter().all(|r| r.contained));
}

#[test]
fn query_outside_any_dimension_is_empty() {
    let c = nested();
    assert!(c.ranges(&[(0.0, 50.0), (200.0, 300.0), (0.0, 1.0)], None).unwrap().is_empty());
    assert!(c.ranges(&[(0.0, 50.0), (0.0, 1.0), (-9.0, -1.0)], None).unwrap().is_empty());
    assert!(c.ranges(&[(5.0, 1.0), (0.0, 1.0), (0.0, 1.0)], None).is_err());
}

#[test]
fn diagnostics_fire_for_each_kind() {
    let kinds = |c: &ComposedCurve| c.diagnostics().iter().map(|d| d.kind.clone()).collect::<Vec<_>>();

    let single = ComposedCurve::z_order(vec![dim("x", 3)]).unwrap();
    assert_eq!(kinds(&single), [DiagnosticKind::RedundantNesting]);

    let rm = ComposedCurve::row_major(vec![dim("a", 2), dim("b", 2)]).unwrap();
    assert!(rm.diagnostics().is_empty(), "row-major at the root is fine");
    let outer = ComposedCurve::hilbert(vec![rm.into(), dim("t", 4)]).unwrap();
    assert_eq!(kinds(&outer), [DiagnosticKind::RowMajorInterior]);
    assert_eq!(outer.diagnostics()[0].path, "$.0");

    let lopsided = ComposedCurve::hilbert(vec![dim("x", 2), dim("y", 5)]).unwrap();
    assert_eq!(kinds(&lopsided), [DiagnosticKind::PrecisionImbalance { min: 2, max: 5 }]);
    let balanced = ComposedCurve::hilbert(vec![dim("x", 2), dim("y", 4)]).unwrap();
    assert!(balanced.diagnostics().is_empty());
    let row = ComposedCurve::row_major(vec![dim("x", 1), dim("y", 9)]).unwrap();
    assert!(row.diagnostics().is_empty(), "row-major ignores precision balance");

    let inner = ComposedCurve::z_order(vec![dim("x", 2), dim("y", 2)]).unwrap();
    let dup = ComposedCurve::z_order(vec![inner.into(), dim("x", 3)]).unwrap();
    assert_eq!(kinds(&dup), [DiagnosticKind::DuplicateDimension("x".into())]);
    assert_eq!(dup.diagnostics()[0].path, "$.1");
    assert!(dup.diagnostics()[0].to_string().starts_with("warning at $.1:"));
}

#[test]
fn strict_mode_rejects_warnings() {
    assert!(nested().strict().is_ok());
    let dup = ComposedCurve::z_order(vec![dim("x", 2), dim("x", 2)]).unwrap();
    match dup.strict() {
        Err(SfcError::Rejected(ds)) => {
            assert_eq!(ds.len(), 1);
            assert_eq!(ds[0].severity, Severity::Warning);
        }
        other => panic!("expected rejection, got {other:?}"),
    }
}

#[test]
fn custom_planner_is_used() {
    #[derive(Debug)]
    struct Everything;
    impl ComposedPlanner for Everything {
        fn plan(&self, c: &ComposedCurve, _: &[(f64, f64)], _: &RangeComputeHints) -> Result<Vec<IndexRange>> {
            Ok(vec![IndexRange::overlapping(0, (1 << c.total_bits()) - 1)])
        }
    }
    let c = nested().with_planner(Everything);
    let r = c.ranges(&[(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)], None).unwrap();
    assert_eq!(r, vec![IndexRange::overlapping(0, 127)]);
    assert!(format!("{c:?}").contains("Everything"));
}

#[test]
fn custom_curve_composes() {
    let c = ComposedCurve::with_curve(Box::new(ZCurve::new(&[2, 3]).unwrap()), vec![dim("a", 2), dim("b", 3)]).unwrap();
    assert_eq!(c.total_bits(), 5);
    assert_eq!(c.index(&[0.0, 0.0]).unwrap(), 0);
}

/// A curve that cannot index, and loses an ordinal when it decodes.
#[derive(Debug)]
struct Broken(ZCurve);

impl Curve for Broken {
    fn family(&self) -> CurveFamily {
        CurveFamily::Custom
    }
    fn precisions(&self) -> &[u32] {
        self.0.precisions()
    }
    fn index(&self, _: &[u64]) -> Result<u64> {
        Err(SfcError::InvalidQuery("broken".into()))
    }
    fn invert(&self, index: u64) -> Result<Vec<u64>> {
        Ok(self.0.invert(index)?[1..].to_vec())
    }
    fn ranges(&self, query: &OrdinalBox, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        self.0.ranges(query, hints)
    }
}

#[test]
fn a_custom_curves_errors_come_after_the_callers() {
    let broken = Box::new(Broken(ZCurve::new(&[3, 3]).unwrap()));
    let inner = ComposedCurve::with_curve(broken, vec![dim("a", 3), dim("b", 3)]).unwrap();
    let c = ComposedCurve::row_major(vec![inner.into(), dim("t", 4)]).unwrap();
    assert_eq!(c.index(&[1.0, 1.0, 1.0]), Err(SfcError::InvalidQuery("broken".into())));
    // Every value is checked before any curve is asked, the first one first.
    let refused = |point: &[f64]| c.index(point).unwrap_err().to_string();
    assert_eq!(refused(&[1.0, 1.0, 101.0]), refused(&[1.0, 2.0, 101.0]));
    assert_eq!(refused(&[1.0, 101.0, 102.0]), refused(&[1.0, 101.0, 1.0]));
    assert_eq!(c.index(&[1.0, 101.0]), Err(SfcError::DimensionMismatch { expected: 3, actual: 2 }));
    // A cell without all its ordinals is an error, not a shorter point.
    assert_eq!(c.invert(7), Err(SfcError::DimensionMismatch { expected: 2, actual: 1 }));
    assert!(matches!(c.invert(1 << 10), Err(SfcError::IndexOutOfRange { .. })));
}

#[test]
fn long_compositions_round_trip() {
    let mut rng = SplitMix64::new(0x64);
    let column = |j: usize| Dimension::with_levels(format!("c{j}"), &[90.0, 99.0]).unwrap();
    // One leaf short of the lists in `scratch`, as many, and more.
    for columns in [6, 7, 8, 62, 63, 64] {
        let extremes = Extremes::new((0..columns).map(column).collect()).unwrap();
        let c = ComposedCurve::row_major(vec![extremes.into(), dim("t", 2)]).unwrap();
        assert_eq!(c.leaf_count(), columns + 1);
        for h in 0..c.size() as u64 {
            let ordinals = c.invert_ordinals(h).unwrap();
            assert_eq!(c.index_ordinals(&ordinals).unwrap(), h, "{columns} columns at {h}");
            assert_eq!(c.index(&c.invert(h).unwrap()).unwrap(), h, "{columns} columns at {h}");
        }
    }
    // Z-order over other sizes also lists the slots of nested curves. A curve
    // of one component adds a slot and changes nothing.
    let third = |j: usize, depth: usize| {
        let d: Component = Dimension::with_cells(format!("d{j}"), 0.0, 3.0, 3).unwrap().into();
        (0..depth).fold(d, |c, _| ComposedCurve::z_order(vec![c]).unwrap().into())
    };
    let flat = ComposedCurve::z_order((0..20).map(|j| third(j, 0)).collect()).unwrap();
    for depth in 1..=4 {
        let nested = ComposedCurve::z_order((0..20).map(|j| third(j, depth)).collect()).unwrap();
        for _ in 0..200 {
            let h = rng.below(flat.size() as u64);
            let ordinals = flat.invert_ordinals(h).unwrap();
            assert_eq!(nested.invert_ordinals(h).unwrap(), ordinals, "depth {depth} at {h}");
            assert_eq!(nested.index_ordinals(&ordinals).unwrap(), h, "depth {depth} at {h}");
        }
    }
}

#[test]
fn composed_curves_are_thread_safe() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<ComposedCurve>();
}
