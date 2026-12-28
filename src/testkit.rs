//! Shared test support: a deterministic PRNG and brute-force oracles.

use std::sync::Arc;

use crate::{Curve, Histogram, IndexRange, OrdinalBox, Priority, RangeComputeHints};

/// Curve shapes small enough to enumerate exhaustively.
pub(crate) const SHAPES: &[&[u32]] = &[
    &[1],
    &[4],
    &[3, 3],
    &[2, 4],
    &[4, 2],
    &[1, 5],
    &[3, 2, 2],
    &[2, 2, 2],
    &[2, 1, 3],
    &[2, 2, 2, 2],
    &[3, 3, 3],
];

/// Budgets and refine factors, tight ones included.
pub(crate) const BUDGETS: [(Option<usize>, u32); 9] = [
    (None, 4),
    (Some(0), 0),
    (Some(1), 1),
    (Some(1), 4),
    (Some(3), 1),
    (Some(3), 2),
    (Some(8), 4),
    (Some(100), 1),
    (Some(64), 4),
];

/// Hints of every kind with one budget, for an index of `size` values.
pub(crate) fn every_hint(size: u128, (max_ranges, refine_factor): (Option<usize>, u32)) -> Vec<RangeComputeHints> {
    let h = RangeComputeHints { max_ranges, refine_factor, ..RangeComputeHints::unbounded() };
    // More than 2^32 records, so that keys with fractions take over 64 bits.
    let density = Histogram::new(size, &[3.0, 0.0, 7e10, 0.5, 2e9]).unwrap();
    vec![
        h.clone(),
        h.clone().with_priority(Priority::BreadthFirst),
        h.clone().with_priority(Priority::WastePerRange),
        h.clone().with_precision(6),
        h.clone().with_max_splits(25),
        h.clone().with_cost(6.0, 1.0),
        h.clone().with_cost(3.0, 1.0).with_filter_price(1.0),
        h.with_density(Arc::new(density)),
    ]
}

/// SplitMix64: tiny, fast, deterministic.
pub(crate) struct SplitMix64(u64);

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }

    /// Uniform in `[0, 1)`.
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Every ordinal vector of a shape, in row-major order.
pub(crate) fn all_points(shape: &[u32]) -> Vec<Vec<u64>> {
    let mut out = vec![Vec::new()];
    for &m in shape {
        out = out.into_iter().flat_map(|p| (0..1u64 << m).map(move |v| [p.clone(), vec![v]].concat())).collect();
    }
    out
}

pub(crate) fn random_box(rng: &mut SplitMix64, shape: &[u32]) -> OrdinalBox {
    let bounds: Vec<(u64, u64)> = shape
        .iter()
        .map(|&m| {
            let (a, b) = (rng.below(1 << m), rng.below(1 << m));
            (a.min(b), a.max(b))
        })
        .collect();
    OrdinalBox::from_bounds(&bounds).unwrap()
}

pub(crate) fn assert_bijection(curve: &dyn Curve) {
    let total = curve.total_bits();
    let mut seen = vec![false; 1 << total];
    for p in all_points(curve.precisions()) {
        let h = curve.index(&p).unwrap();
        assert!(!seen[h as usize], "{curve:?}: duplicate index {h}");
        seen[h as usize] = true;
        assert_eq!(curve.invert(h).unwrap(), p, "{curve:?}: round trip of {p:?}");
    }
    assert!(seen.iter().all(|&s| s));
}

/// Consecutive indices map to cells one unit step apart.
pub(crate) fn assert_adjacent_walk(curve: &dyn Curve) {
    let mut prev = curve.invert(0).unwrap();
    for h in 1..(1u64 << curve.total_bits()) {
        let p = curve.invert(h).unwrap();
        let dist: u64 = p.iter().zip(&prev).map(|(a, b)| a.abs_diff(*b)).sum();
        assert_eq!(dist, 1, "{curve:?}: jump between {prev:?} and {p:?} at index {h}");
        prev = p;
    }
}

/// Checks well-formedness, soundness (every query cell is covered), and that
/// contained ranges hold only query cells. With `exact`, every range must be
/// contained, so the ranges are exactly the query.
pub(crate) fn assert_ranges(curve: &dyn Curve, query: &OrdinalBox, ranges: &[IndexRange], exact: bool) {
    for w in ranges.windows(2) {
        assert!(w[0].upper < w[1].lower, "unsorted or overlapping: {ranges:?}");
    }
    for r in ranges {
        assert!(r.lower <= r.upper);
        if exact {
            assert!(r.contained, "{curve:?}: expected only covered ranges, got {r:?}");
        }
        if r.contained {
            for h in r.lower..=r.upper {
                let p = curve.invert(h).unwrap();
                assert!(query.contains(&p), "{curve:?}: covered range {r:?} holds {p:?} outside {query:?}");
            }
        }
    }
    for p in all_points(curve.precisions()) {
        if query.contains(&p) {
            let h = curve.index(&p).unwrap();
            let i = ranges.partition_point(|r| r.upper < h);
            assert!(i < ranges.len() && ranges[i].contains(h), "{curve:?}: {p:?} (index {h}) not covered by {ranges:?}");
        }
    }
}
