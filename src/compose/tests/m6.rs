//! M6 gate: the static model counts runs exactly where its schedule is
//! exact, tracks the planner elsewhere, and flags the layouts the design
//! predicts are costly for a workload.

use super::super::analysis::runs_at;
use crate::compose::{ComposedCurve, DiagnosticKind, Extent, QueryProfile};
use crate::testkit::SplitMix64;
use crate::{Containment, Dimension, IndexRange, RangeComputeHints};

fn d(name: &str, cells: u64) -> crate::compose::Component {
    Dimension::with_cells(name, 0.0, cells as f64, cells).unwrap().into()
}

/// Maximal runs of covered index values, whatever their flags.
pub(super) fn merged_runs(ranges: &[IndexRange]) -> usize {
    ranges.windows(2).filter(|w| w[0].upper + 1 != w[1].lower).count() + usize::from(!ranges.is_empty())
}

/// A window of fractions with spans `spans` at random offsets, and the same
/// window in user space.
/// Per-leaf fractions (`None` for unconstrained), and the same box in user space.
type Window = (Vec<Option<(f64, f64)>>, Vec<(f64, f64)>);

fn window(rng: &mut SplitMix64, c: &ComposedCurve, spans: &[Option<f64>]) -> Window {
    let fr: Vec<Option<(f64, f64)>> = spans
        .iter()
        .map(|s| {
            s.map(|s| {
                let lo = (1.0 - s) * rng.unit();
                (lo, lo + s)
            })
        })
        .collect();
    let user = c
        .leaves()
        .iter()
        .zip(&fr)
        .map(|(l, w)| {
            let (a, b) = w.unwrap_or((0.0, 1.0));
            let span = l.max() - l.min();
            (l.min() + a * span, (l.min() + b * span).min(l.max()))
        })
        .collect();
    (fr, user)
}

fn actual_runs(c: &ComposedCurve, user: &[(f64, f64)], depth: u32) -> usize {
    let hints = RangeComputeHints::unbounded().with_precision(depth).with_containment(Containment::Ordinal);
    merged_runs(&c.plan(user, Some(&hints)).unwrap().ranges)
}

#[test]
fn predicted_runs_are_exact_on_power_of_two_combinators() {
    let mut rng = SplitMix64::new(701);
    let layouts = vec![
        ComposedCurve::z_order(vec![d("t", 16), d("x", 32), d("y", 32)]).unwrap(),
        ComposedCurve::row_major(vec![d("t", 8), ComposedCurve::z_order(vec![d("x", 16), d("y", 16)]).unwrap().into()])
            .unwrap(),
        ComposedCurve::z_order(vec![ComposedCurve::row_major(vec![d("a", 4), d("b", 8)]).unwrap().into(), d("c", 64)])
            .unwrap(),
    ];
    for c in &layouts {
        let total = 64 - (c.size() as u64 - 1).leading_zeros();
        for _ in 0..40 {
            let spans: Vec<Option<f64>> = (0..c.leaf_count())
                .map(|_| (rng.below(4) > 0).then(|| 0.05 + 0.6 * rng.unit()))
                .collect();
            let (fr, user) = window(&mut rng, c, &spans);
            for depth in [0, 3, total / 2, total - 2, total] {
                let predicted = runs_at(c, depth, &fr);
                assert_eq!(predicted, actual_runs(c, &user, depth) as f64, "{c:?} depth {depth} {fr:?}");
            }
        }
    }
}

#[test]
fn estimates_track_the_planner_on_transforms_and_mixed_radix() {
    let mut rng = SplitMix64::new(703);
    let layouts = vec![
        ("H(x 64, y 64)", ComposedCurve::hilbert(vec![d("x", 64), d("y", 64)]).unwrap()),
        ("Z(hour 168, H(32, 32))", ComposedCurve::z_order(vec![
            d("t", 168),
            ComposedCurve::hilbert(vec![d("x", 32), d("y", 32)]).unwrap().into(),
        ]).unwrap()),
        ("P(27, 27)", ComposedCurve::peano(vec![d("x", 27), d("y", 27)]).unwrap()),
    ];
    for (name, c) in &layouts {
        let spans: Vec<Option<f64>> = (0..c.leaf_count()).map(|_| Some(0.2)).collect();
        let profile = QueryProfile::new(spans.clone()).unwrap();
        let est = c.estimate(&profile).unwrap();
        for e in est.iter().filter(|e| e.depth >= 4).step_by(3) {
            let actual: f64 =
                (0..30).map(|_| actual_runs(c, &window(&mut rng, c, &spans).1, e.depth) as f64).sum::<f64>() / 30.0;
            let ratio = e.ranges.max(1.0) / actual.max(1.0);
            assert!((0.4..2.5).contains(&ratio), "{name} depth {}: predicted {}, actual {actual}", e.depth, e.ranges);
        }
        let last = est.last().unwrap();
        assert_eq!(last.frontier, 0.0, "{name}: full resolution has no frontier");
        assert!(est.windows(2).all(|w| w[0].resolution.iter().zip(&w[1].resolution).all(|(a, b)| a <= b)));
    }
}

#[test]
fn order_matters_by_a_computable_factor() {
    let space = || ComposedCurve::z_order(vec![d("x", 256), d("y", 256)]).unwrap();
    let time_first = ComposedCurve::row_major(vec![d("t", 256), space().into()]).unwrap();
    let space_first = ComposedCurve::row_major(vec![space().into(), d("t", 256)]).unwrap();
    let interleaved = ComposedCurve::z_order(vec![d("t", 256), space().into()]).unwrap();
    let time_only = QueryProfile::new(vec![Some(0.01), None, None]).unwrap();
    let space_only = QueryProfile::new(vec![None, Some(0.01), Some(0.01)]).unwrap();
    let time_only_sf = QueryProfile::new(vec![None, None, Some(0.01)]).unwrap();

    // Row-major (time, space), time-only query: no amplification.
    assert!(time_first.range_amplification(&time_only).unwrap() <= 1.0);
    assert!(time_first.diagnose(&time_only).unwrap().is_empty());
    // The same layout, space-only query: every time split comes first, so
    // ranges grow with the time cardinality. Z-order pays for time's splits
    // above the query scale too, so the layout costs more than the
    // reference, but not by the warning's factor.
    let last = |c: &ComposedCurve, p: &QueryProfile| c.estimate(p).unwrap().last().unwrap().ranges;
    assert!(last(&time_first, &space_only) >= 100.0 * last(&space_first, &QueryProfile::new(vec![Some(0.01), Some(0.01), None]).unwrap()));
    let amp = time_first.range_amplification(&space_only).unwrap();
    assert!((1.0..8.0).contains(&amp), "amplification {amp}");
    // Space first, time-only query: every space cell breaks the time run.
    let warning = space_first.diagnose(&time_only_sf).unwrap();
    assert!(matches!(warning[..], [ref w] if matches!(w.kind, DiagnosticKind::RangeAmplification { factor } if factor >= 8)), "{warning:?}");
    // Date-time on the left makes date-only queries cheaper (the sfcs observation).
    let a = time_first.range_amplification(&time_only).unwrap();
    let b = space_first.range_amplification(&time_only_sf).unwrap();
    assert!(a * 8.0 <= b, "time first {a}, space first {b}");
    // Interleaving pays only for the omitted leaf's splits: no warning either way.
    assert!(interleaved.diagnose(&time_only).unwrap().is_empty());
    assert!(interleaved.diagnose(&space_only).unwrap().is_empty());
    // A stricter limit flags it.
    assert!(!time_first.diagnose_with(&space_only, 2.0).unwrap().is_empty());
}

#[test]
fn predicted_amplification_matches_the_planner() {
    let mut rng = SplitMix64::new(707);
    let time_first = ComposedCurve::row_major(vec![d("t", 64), ComposedCurve::z_order(vec![d("x", 64), d("y", 64)]).unwrap().into()]).unwrap();
    let reference = ComposedCurve::z_order(vec![d("t", 64), d("x", 64), d("y", 64)]).unwrap();
    let spans = vec![None, Some(0.1), Some(0.1)];
    let profile = QueryProfile::new(spans.clone()).unwrap();
    let full = |c: &ComposedCurve| c.estimate(&profile).unwrap().last().unwrap().ranges;
    let predicted = full(&time_first) / full(&reference);
    let measure = |c: &ComposedCurve, rng: &mut SplitMix64| -> f64 {
        (0..20).map(|_| merged_runs(&c.plan(&window(rng, c, &spans).1, Some(&RangeComputeHints::unbounded().with_containment(Containment::Ordinal))).unwrap().ranges) as f64).sum::<f64>()
    };
    let actual = measure(&time_first, &mut rng) / measure(&reference, &mut rng);
    assert!((predicted / actual - 1.0).abs() < 0.25, "predicted {predicted}, measured {actual}");
}

#[test]
fn suggested_precision_keeps_plans_near_the_budget() {
    let mut rng = SplitMix64::new(709);
    let c = ComposedCurve::z_order(vec![d("t", 168), ComposedCurve::hilbert(vec![d("x", 256), d("y", 256)]).unwrap().into()]).unwrap();
    let spans = vec![Some(0.05), Some(0.02), Some(0.02)];
    let profile = QueryProfile::new(spans.clone()).unwrap();
    for m in [16, 128, 1024] {
        let depth = c.suggest_precision(&profile, m).unwrap();
        assert!(depth > 0);
        let mean: f64 = (0..20).map(|_| actual_runs(&c, &window(&mut rng, &c, &spans).1, depth) as f64).sum::<f64>() / 20.0;
        assert!(mean <= 2.5 * m as f64, "M={m}: depth {depth} gave {mean} ranges");
    }
}

#[test]
fn profiles_extents_and_peano() {
    let c = ComposedCurve::z_order(vec![
        Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(),
        Extent::new(vec![Dimension::longitude(8).unwrap(), Dimension::latitude(8).unwrap()]).unwrap().into(),
    ])
    .unwrap();
    let p = QueryProfile::of(&c, &[(0.0, 168.0), (-18.0, 18.0), (-200.0, 0.0)]).unwrap();
    assert_eq!(p.spans()[0], None);
    assert!((p.spans()[1].unwrap() - 0.1).abs() < 1e-12);
    assert_eq!(p.spans()[2].unwrap(), 0.5);
    assert!(QueryProfile::new(vec![Some(0.0)]).is_err());
    assert!(QueryProfile::new(vec![Some(1.5)]).is_err());
    assert!(c.estimate(&QueryProfile::new(vec![None]).unwrap()).is_err());

    let e = c.estimate(&p).unwrap();
    assert_eq!(e[0].ranges, 1.0);
    assert_eq!(e.last().unwrap().resolution[1], 256);
    // Extents keep one more cell below the window, so they cost more than points.
    let points = ComposedCurve::z_order(vec![
        Dimension::with_cells("t", 0.0, 168.0, 168).unwrap().into(),
        Dimension::longitude(8).unwrap().into(),
        Dimension::latitude(8).unwrap().into(),
    ])
    .unwrap();
    let narrow = QueryProfile::new(vec![Some(0.05), Some(0.05), Some(0.05)]).unwrap();
    let depth = 12;
    let ext = c.estimate(&narrow).unwrap()[depth].frontier;
    let pts = points.estimate(&narrow).unwrap()[depth].frontier;
    assert!(ext > pts, "extent frontier {ext}, point frontier {pts}");

    let peano = ComposedCurve::peano(vec![d("x", 81), d("y", 81)]).unwrap();
    let e = peano.estimate(&QueryProfile::new(vec![Some(0.3), Some(0.3)]).unwrap()).unwrap();
    assert_eq!(e.len(), 9);
    assert_eq!(e.last().unwrap().resolution, [81, 81]);
}
