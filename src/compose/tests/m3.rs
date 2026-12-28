//! M3 gate: combinators by cardinality, alignment, the interval oracle,
//! opaque curves and their diagnostics, all checked against brute force.

use std::collections::HashSet;

use super::super::part::{self, Ctx, State};
use crate::compose::{Component, ComposedCurve, DiagnosticKind};
use crate::engine::agreed;
use crate::testkit::SplitMix64;
use crate::{Curve, CurveFamily, Dimension, IndexRange, OrdinalBox, RangeComputeHints, Result, SfcError, ZCurve};

/// A dimension whose ordinal `o` covers user values `[o, o + 1)`.
pub(super) fn cells(name: &str, n: u64) -> Component {
    Dimension::with_cells(name, 0.0, n as f64, n).unwrap().into()
}

/// A Z-order curve presented as a custom curve, with or without its tree.
#[derive(Debug)]
struct Custom {
    inner: ZCurve,
    with_tree: bool,
}

impl Curve for Custom {
    fn family(&self) -> CurveFamily {
        CurveFamily::Custom
    }
    fn precisions(&self) -> &[u32] {
        self.inner.precisions()
    }
    fn index(&self, p: &[u64]) -> Result<u64> {
        self.inner.index(p)
    }
    fn invert(&self, i: u64) -> Result<Vec<u64>> {
        self.inner.invert(i)
    }
    fn tree(&self) -> Option<&dyn crate::tree::IndexTree> {
        if self.with_tree {
            self.inner.tree()
        } else {
            None
        }
    }
    fn ranges(&self, q: &OrdinalBox, h: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        self.inner.ranges(q, h)
    }
}

pub(super) fn custom(precisions: &[u32], with_tree: bool, components: Vec<Component>) -> ComposedCurve {
    let c = Custom { inner: ZCurve::new(precisions).unwrap(), with_tree };
    ComposedCurve::with_curve(Box::new(c), components).unwrap()
}

/// Small compositions covering every slot mode, and whether unbounded plans
/// must be exact.
pub(super) fn corpus() -> Vec<(&'static str, ComposedCurve, bool)> {
    vec![
        ("Z(7, 5)", ComposedCurve::z_order(vec![cells("a", 7), cells("b", 5)]).unwrap(), true),
        ("RM(7, Z(3, 4))", ComposedCurve::row_major(vec![
            cells("a", 7),
            ComposedCurve::z_order(vec![cells("b", 3), cells("c", 4)]).unwrap().into(),
        ]).unwrap(), true),
        ("Z(3, 5, 6)", ComposedCurve::z_order(vec![cells("a", 3), cells("b", 5), cells("c", 6)]).unwrap(), true),
        ("H(7, 8): dead cells", ComposedCurve::hilbert(vec![cells("a", 7), cells("b", 8)]).unwrap(), true),
        ("H(Z(5, 3), 4): misaligned", ComposedCurve::hilbert(vec![
            ComposedCurve::z_order(vec![cells("a", 5), cells("b", 3)]).unwrap().into(),
            cells("c", 4),
        ]).unwrap(), true),
        ("H(Z(4, 4), 8): aligned", ComposedCurve::hilbert(vec![
            ComposedCurve::z_order(vec![cells("a", 4), cells("b", 4)]).unwrap().into(),
            cells("c", 8),
        ]).unwrap(), true),
        ("H(RM(2, 4), H(4, 2)): aligned", ComposedCurve::hilbert(vec![
            ComposedCurve::row_major(vec![cells("a", 2), cells("b", 4)]).unwrap().into(),
            ComposedCurve::hilbert(vec![cells("c", 4), cells("d", 2)]).unwrap().into(),
        ]).unwrap(), true),
        ("Z(H(6, 4), 3): Hilbert child with dead cells", ComposedCurve::z_order(vec![
            ComposedCurve::hilbert(vec![cells("a", 6), cells("b", 4)]).unwrap().into(),
            cells("c", 3),
        ]).unwrap(), true),
        ("custom-with-tree(Z(4,4), 8)", custom(&[4, 3], true, vec![
            ComposedCurve::z_order(vec![cells("a", 4), cells("b", 4)]).unwrap().into(),
            cells("c", 8),
        ]), true),
        ("H(custom-with-tree(4, 4), 4): misaligned", ComposedCurve::hilbert(vec![
            custom(&[2, 2], true, vec![cells("a", 4), cells("b", 4)]).into(),
            cells("c", 4),
        ]).unwrap(), true),
        ("Z(opaque(4, 4), 3)", ComposedCurve::z_order(vec![
            custom(&[2, 2], false, vec![cells("a", 4), cells("b", 4)]).into(),
            cells("c", 3),
        ]).unwrap(), false),
    ]
}

/// Every leaf ordinal tuple of a composition.
pub(super) fn tuples(c: &ComposedCurve) -> Vec<Vec<u64>> {
    c.leaves().iter().fold(vec![Vec::new()], |acc, d| {
        acc.into_iter().flat_map(|t| (0..d.cells()).map(move |o| [t.clone(), vec![o]].concat())).collect()
    })
}

pub(super) fn random_query(rng: &mut SplitMix64, c: &ComposedCurve) -> Vec<(f64, f64)> {
    c.leaves()
        .iter()
        .map(|d| {
            let n = d.cells();
            let (a, b) = (rng.below(n), rng.below(n));
            (a.min(b) as f64 + 0.25, a.max(b) as f64 + 0.75)
        })
        .collect()
}

/// Index values of the cells inside `query`, by brute force.
pub(super) fn target(c: &ComposedCurve, query: &[(f64, f64)]) -> HashSet<u64> {
    let iv: Vec<(u64, u64)> = c.leaves().iter().zip(query).map(|(d, &(a, b))| d.ordinal_interval(a, b).unwrap().unwrap()).collect();
    tuples(c)
        .into_iter()
        .filter(|t| t.iter().zip(&iv).all(|(&o, &(a, b))| a <= o && o <= b))
        .map(|t| c.index_ordinals(&t).unwrap())
        .collect()
}

pub(super) fn is_dead(c: &ComposedCurve, h: u64) -> bool {
    matches!(c.invert_ordinals(h), Err(SfcError::DeadCell(_)))
}

pub(super) fn assert_plan(name: &str, c: &ComposedCurve, s: &HashSet<u64>, ranges: &[IndexRange], exact: bool) {
    for w in ranges.windows(2) {
        assert!(w[0].upper < w[1].lower, "{name}: unsorted or overlapping {ranges:?}");
    }
    for &h in s {
        assert!(ranges.iter().any(|r| r.contains(h)), "{name}: {h} not covered by {ranges:?}");
    }
    for r in ranges {
        for h in r.lower..=r.upper {
            let ok = s.contains(&h) || is_dead(c, h);
            if r.contained || exact {
                assert!(ok, "{name}: {h} in {r:?} is neither a match nor dead");
            }
        }
        if exact {
            assert!(r.contained, "{name}: exact plans flag every range contained, got {r:?}");
        }
    }
}

#[test]
fn power_of_two_combinators_match_the_bit_level_curves() {
    let mut rng = SplitMix64::new(201);
    let compositions = vec![
        ComposedCurve::z_order(vec![cells("x", 8), cells("y", 8)]).unwrap(),
        ComposedCurve::row_major(vec![cells("x", 4), cells("y", 16)]).unwrap(),
        ComposedCurve::z_order(vec![cells("x", 2), cells("y", 32), cells("z", 8)]).unwrap(),
        ComposedCurve::z_order(vec![
            ComposedCurve::z_order(vec![cells("x", 4), cells("y", 4)]).unwrap().into(),
            cells("t", 8),
        ]).unwrap(),
        ComposedCurve::z_order(vec![
            cells("t", 16),
            ComposedCurve::hilbert(vec![cells("x", 4), cells("y", 4)]).unwrap().into(),
        ]).unwrap(),
    ];
    for c in &compositions {
        let raw = c.curve().expect("power-of-two combinators keep their raw curve");
        for _ in 0..300 {
            let slots: Vec<u64> = c.components().iter().map(|k| rng.below(k.cardinality() as u64)).collect();
            let fast = raw.index(&slots).unwrap();
            assert_eq!(part::product_index(c, &slots), fast, "{c:?} at {slots:?}");
            assert_eq!(part::product_invert(c, fast), slots);
        }
    }
}

#[test]
fn mixed_cardinalities_are_bijections() {
    for (name, c, _) in corpus() {
        let mut seen = HashSet::new();
        for t in tuples(&c) {
            let h = c.index_ordinals(&t).unwrap();
            assert!(u128::from(h) < c.size(), "{name}: index {h} beyond size {}", c.size());
            assert!(seen.insert(h), "{name}: duplicate index {h}");
            assert_eq!(c.invert_ordinals(h).unwrap(), t, "{name}: round trip of {t:?}");
        }
        let dead = (0..c.size() as u64).filter(|&h| is_dead(&c, h)).count() as u128;
        assert_eq!(seen.len() as u128 + dead, c.size(), "{name}: every index is a cell or dead");
    }
}

#[test]
fn composed_trees_partition_their_runs() {
    for (name, c, _) in corpus().into_iter().filter(|(_, c, _)| c.family() != CurveFamily::Custom || c.curve().unwrap().tree().is_some()) {
        let ctx = Ctx::structural();
        let mut stack = vec![c.root_state(&ctx)];
        let mut leaves = 0u128;
        while let Some(st) = stack.pop() {
            let mut kids = Vec::new();
            c.children(&st, &ctx, &mut kids);
            let (lo, len) = run(&st);
            if kids.is_empty() {
                assert_eq!(len, 1, "{name}: a leaf covers one value");
                leaves += 1;
                continue;
            }
            assert_eq!(run(&kids[0]).0, lo);
            let mut next = u128::from(lo);
            for k in &kids {
                assert_eq!(u128::from(run(k).0), next, "{name}: children are not consecutive");
                next += run(k).1;
            }
            assert_eq!(next, u128::from(lo) + len, "{name}: children do not cover the run");
            stack.extend(kids);
        }
        assert_eq!(leaves, c.size(), "{name}");
    }
}

pub(super) fn run(s: &State) -> (u64, u128) {
    match s {
        State::Span(a, b) => (*a, u128::from(b - a) + 1),
        State::Product { lo, len, .. } => (*lo, *len),
        State::Transform { node, .. } | State::Extent(node) | State::Tile(node) => (node.lo, node.len()),
    }
}

#[test]
fn unbounded_plans_equal_brute_force() {
    let mut rng = SplitMix64::new(203);
    for (name, c, exact) in corpus() {
        for _ in 0..40 {
            let q = random_query(&mut rng, &c);
            let s = target(&c, &q);
            let plan = c.plan(&q, Some(&RangeComputeHints::unbounded().with_containment(crate::Containment::Ordinal))).unwrap();
            assert_plan(name, &c, &s, &plan.ranges, exact);
            assert_eq!(plan.stats.matched, s.len() as u128, "{name}");
        }
    }
}

#[test]
fn budgeted_plans_are_sound() {
    let mut rng = SplitMix64::new(205);
    for (name, c, _) in corpus() {
        for (m, rho) in [(1, 1), (2, 2), (4, 4)] {
            let q = random_query(&mut rng, &c);
            let s = target(&c, &q);
            let hints = RangeComputeHints::unbounded().with_max_ranges(m).with_refine_factor(rho);
            let plan = c.plan(&q, Some(&hints)).unwrap();
            assert!(plan.ranges.len() <= m, "{name}");
            assert_plan(name, &c, &s, &plan.ranges, false);
            assert_eq!(c.ranges(&q, Some(&hints)).unwrap(), plan.ranges, "{name}: ranges() uses the tree planner");
        }
    }
}

#[test]
fn oracle_and_aligned_plans_agree() {
    let mut rng = SplitMix64::new(207);
    for (name, c, _) in corpus().into_iter().filter(|(n, _, _)| n.contains("aligned") && !n.contains("misaligned")) {
        for hints in [
            RangeComputeHints::unbounded(),
            RangeComputeHints::unbounded().with_max_ranges(3).with_refine_factor(2),
            RangeComputeHints::unbounded().with_max_splits(7),
        ] {
            for _ in 0..20 {
                let q = random_query(&mut rng, &c);
                let aligned = c.plan(&q, Some(&hints)).unwrap();
                let oracle = part::plan_forcing_oracle(&c, &q, &hints).unwrap();
                assert_eq!(agreed(aligned), agreed(oracle), "{name}: forcing the oracle changed the plan");
            }
        }
    }
}

#[test]
fn slot_diagnostics() {
    let kinds = |c: &ComposedCurve| c.diagnostics().iter().map(|d| (d.path.clone(), d.kind.clone())).collect::<Vec<_>>();
    let by_name: Vec<(&str, ComposedCurve)> = corpus().into_iter().map(|(n, c, _)| (n, c)).collect();
    let get = |n: &str| &by_name.iter().find(|(name, _)| name.starts_with(n)).unwrap().1;

    assert!(kinds(get("Z(7, 5)")).is_empty());
    assert!(kinds(get("RM(7, Z(3, 4))")).is_empty());
    assert_eq!(kinds(get("H(7, 8)")), [("$".to_string(), DiagnosticKind::DeadCells { per_mille: 125 })]);
    assert_eq!(
        kinds(get("H(Z(5, 3), 4)")),
        [("$".to_string(), DiagnosticKind::DeadCells { per_mille: 62 }), ("$".to_string(), DiagnosticKind::MisalignedSlot)]
    );
    assert!(kinds(get("H(Z(4, 4), 8)")).is_empty());
    assert_eq!(
        kinds(get("Z(H(6, 4), 3)")),
        [
            ("$".to_string(), DiagnosticKind::PrecisionImbalance { min: 2, max: 5 }),
            ("$.0".to_string(), DiagnosticKind::DeadCells { per_mille: 250 })
        ]
    );
    assert_eq!(kinds(get("H(custom-with-tree")), [("$".to_string(), DiagnosticKind::MisalignedSlot)]);
    assert_eq!(kinds(get("Z(opaque")), [("$.0".to_string(), DiagnosticKind::OpaqueSubtree)]);
}

#[test]
fn geo_temporal_mixed_radix_layout() {
    // A week of hourly bins (168, not a power of two) interleaved with a 2-D
    // Hilbert curve, as decision 1 allows.
    let hours = Dimension::with_cells("hour", 0.0, 168.0, 168).unwrap();
    let space = ComposedCurve::hilbert(vec![
        Dimension::longitude(10).unwrap().into(),
        Dimension::latitude(10).unwrap().into(),
    ])
    .unwrap();
    let c = ComposedCurve::z_order(vec![hours.into(), space.into()]).unwrap();
    assert_eq!(c.size(), 168 << 20);
    let kinds: Vec<_> = c.diagnostics().iter().map(|d| d.kind.clone()).collect();
    assert_eq!(kinds, [DiagnosticKind::PrecisionImbalance { min: 8, max: 20 }]);
    let p = [30.5, -77.0365, 38.8977];
    let h = c.index(&p).unwrap();
    let cell = c.invert_cells(h).unwrap();
    assert!(cell.iter().zip(p).all(|(&(a, b), v)| a <= v && v <= b));
    let q = [(24.0, 48.0), (-77.1, -76.9), (38.8, 39.0)];
    let plan = c.plan(&q, None).unwrap();
    assert!(plan.ranges.iter().any(|r| r.contains(h)));
    assert!(plan.ranges.len() <= RangeComputeHints::DEFAULT_MAX_RANGES);
    assert!(plan.stats.scanned >= plan.stats.matched);
}

#[test]
fn index_arithmetic_follows_the_tree() {
    use super::{m4, tiles};
    let mut all: Vec<ComposedCurve> = corpus().into_iter().map(|(_, c, _)| c).collect();
    all.extend(m4::peano_corpus().into_iter().map(|(_, c)| c));
    all.extend(m4::extent_corpus().into_iter().map(|(_, c)| c));
    all.extend(tiles::corpus().into_iter().map(|(_, c)| c));
    let quad = |a: &str, b: &str| {
        ComposedCurve::with_curve(Box::new(Quaternary(ZCurve::new(&[2, 2]).unwrap())), vec![cells(a, 4), cells(b, 4)]).unwrap()
    };
    all.push(ComposedCurve::z_order(vec![quad("a", "b").into(), cells("t", 16)]).unwrap());
    all.push(ComposedCurve::z_order(vec![ComposedCurve::row_major(vec![quad("a", "b").into(), cells("u", 2)]).unwrap().into(), cells("t", 21)]).unwrap());
    // Sizes a real index would have.
    let place = || ComposedCurve::hilbert(vec![cells("x", 1 << 18), cells("y", 1 << 18)]).unwrap();
    all.push(ComposedCurve::z_order(vec![cells("hour", 168), place().into()]).unwrap());
    all.push(ComposedCurve::row_major(vec![cells("week", 104), ComposedCurve::z_order(vec![cells("t", 10_080), place().into()]).unwrap().into()]).unwrap());
    let mut rng = SplitMix64::new(606);
    let mut checked = 0;
    for c in all.iter().filter(|c| matches!(c.kind(), super::super::Kind::Combinator { .. })) {
        let every = c.size() <= 3000;
        for k in 0..if every { c.size() as u64 } else { 1500 } {
            let h = if every { k } else { (u128::from(rng.next_u64()) % c.size()) as u64 };
            let slots = super::slots_at(c, h);
            assert_eq!(slots, part::product_invert(c, h), "{c:?} at {h}");
            assert_eq!(c.index_slots(&slots).unwrap(), h, "{c:?} at {h}");
            checked += 1;
        }
    }
    assert!(checked > 20_000, "only {checked} cells checked");
}

/// A Z-order curve whose tree takes two binary splits at a time.
#[derive(Debug)]
struct Quaternary(ZCurve);

impl crate::tree::IndexTree for Quaternary {
    fn size(&self) -> u128 {
        1 << self.0.total_bits()
    }
    fn root(&self) -> crate::tree::Node {
        self.0.tree().unwrap().root()
    }
    fn children(&self, node: &crate::tree::Node, out: &mut Vec<crate::tree::Node>) {
        let tree = self.0.tree().unwrap();
        let mut halves = Vec::new();
        tree.children(node, &mut halves);
        halves.iter().for_each(|h| tree.children(h, out));
    }
    fn region(&self, node: &crate::tree::Node) -> crate::tree::Region {
        self.0.tree().unwrap().region(node)
    }
}

impl Curve for Quaternary {
    fn family(&self) -> CurveFamily {
        CurveFamily::Custom
    }
    fn precisions(&self) -> &[u32] {
        self.0.precisions()
    }
    fn index(&self, p: &[u64]) -> Result<u64> {
        self.0.index(p)
    }
    fn invert(&self, i: u64) -> Result<Vec<u64>> {
        self.0.invert(i)
    }
    fn tree(&self) -> Option<&dyn crate::tree::IndexTree> {
        Some(self)
    }
    fn ranges(&self, q: &OrdinalBox, h: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        self.0.ranges(q, h)
    }
}

#[test]
fn custom_trees_of_any_fanout_plan_what_they_index() {
    let quad = ComposedCurve::with_curve(Box::new(Quaternary(ZCurve::new(&[2, 2]).unwrap())), vec![cells("a", 4), cells("b", 4)]).unwrap();
    let c = ComposedCurve::z_order(vec![quad.into(), cells("t", 16)]).unwrap();
    let mut rng = SplitMix64::new(404);
    for _ in 0..200 {
        let q = random_query(&mut rng, &c);
        let ranges = c.ranges(&q, Some(&RangeComputeHints::unbounded())).unwrap();
        for h in target(&c, &q) {
            assert!(ranges.iter().any(|r| r.contains(h)), "{h} missed for {q:?}");
        }
    }
}
