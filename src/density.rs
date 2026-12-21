//! Data density: how many records an index interval is expected to hold.
//!
//! A density hint lets the planner weigh index values by records. Waste in
//! an empty part of the index then costs nothing to scan, so refinement and
//! bridging spend the range budget where the data is. Density never affects
//! soundness: it changes only which cells are refined and which gaps are
//! bridged.

use std::fmt;

/// Expected records per index interval.
pub trait Density: fmt::Debug + Send + Sync {
    /// Expected number of records with index in `[lo, hi]`. Must be
    /// non-negative and additive over disjoint intervals.
    fn mass(&self, lo: u64, hi: u64) -> f64;
}

/// A prefix histogram: equal-width buckets over the index space, with
/// records spread uniformly inside each bucket. A GeoMesa Z3 histogram, for
/// example, has this shape.
#[derive(Clone, Debug, PartialEq)]
pub struct Histogram {
    size: u128,
    width: u128,
    /// `prefix[i]`: records in buckets `0..i`.
    prefix: Vec<f64>,
}

impl Histogram {
    /// A histogram of `counts.len()` equal buckets over `0..size` index
    /// values. The last bucket may be narrower. Counts must be finite and
    /// non-negative.
    pub fn new(size: u128, counts: &[f64]) -> Option<Self> {
        if counts.is_empty() || size == 0 || counts.iter().any(|c| !c.is_finite() || *c < 0.0) {
            return None;
        }
        let width = size.div_ceil(counts.len() as u128);
        let mut prefix = Vec::with_capacity(counts.len() + 1);
        prefix.push(0.0);
        for c in counts {
            prefix.push(prefix.last().copied().unwrap_or(0.0) + c);
        }
        Some(Self { size, width, prefix })
    }

    /// Records in the whole index.
    pub fn total(&self) -> f64 {
        self.prefix.last().copied().unwrap_or(0.0)
    }

    /// Records below index `x` (`x` may be `size`).
    fn below(&self, x: u128) -> f64 {
        let x = x.min(self.size);
        let bucket = ((x / self.width) as usize).min(self.prefix.len() - 1);
        let start = bucket as u128 * self.width;
        let mut m = self.prefix[bucket];
        if bucket + 1 < self.prefix.len() && x > start {
            let end = (start + self.width).min(self.size);
            let count = self.prefix[bucket + 1] - self.prefix[bucket];
            m += count * (x - start) as f64 / (end - start) as f64;
        }
        m
    }
}

impl Density for Histogram {
    fn mass(&self, lo: u64, hi: u64) -> f64 {
        (self.below(u128::from(hi) + 1) - self.below(u128::from(lo))).max(0.0)
    }
}

/// Uniform density: one record per index value. The planner's default.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Uniform;

impl Density for Uniform {
    fn mass(&self, lo: u64, hi: u64) -> f64 {
        (u128::from(hi - lo) + 1) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn histogram_mass_is_additive_and_interpolated() {
        let h = Histogram::new(100, &[10.0, 0.0, 30.0, 0.0]).unwrap();
        assert_eq!(h.total(), 40.0);
        assert_eq!(h.mass(0, 99), 40.0);
        assert_eq!(h.mass(0, 24), 10.0);
        assert_eq!(h.mass(25, 49), 0.0);
        assert!((h.mass(50, 62) - 30.0 * 13.0 / 25.0).abs() < 1e-9);
        for (a, b, c) in [(0, 10, 60), (5, 49, 77), (3, 3, 99)] {
            assert!((h.mass(a, b) + h.mass(b + 1, c) - h.mass(a, c)).abs() < 1e-9);
        }
        let ragged = Histogram::new(10, &[3.0, 3.0, 3.0]).unwrap();
        assert!((ragged.mass(8, 9) - 3.0 * 2.0 / 2.0).abs() < 1e-9, "the last bucket is narrower");
        assert!(Histogram::new(10, &[]).is_none());
        assert!(Histogram::new(10, &[-1.0]).is_none());
        let full = Histogram::new(1u128 << 64, &[1.0; 16]).unwrap();
        assert_eq!(full.mass(0, u64::MAX), 16.0);
        assert_eq!(Uniform.mass(0, u64::MAX), 2f64.powi(64));
    }
}
