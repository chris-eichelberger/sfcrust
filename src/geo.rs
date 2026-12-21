//! The SFCurve-style 2-D longitude/latitude API.

use crate::compose::ComposedCurve;
use crate::dimension::Dimension;
use crate::error::Result;
use crate::range::{IndexRange, RangeComputeHints};

/// A curve over longitude (`x`, `[-180, 180]`) and latitude (`y`, `[-90, 90]`).
pub trait SpaceFillingCurve2D {
    /// Index of the cell holding `(x, y)`. Out-of-bounds values are clamped.
    fn to_index(&self, x: f64, y: f64) -> u64;

    /// Centre of the cell at `index`.
    fn to_point(&self, index: u64) -> Result<(f64, f64)>;

    /// Ranges covering the box `[xmin, xmax] x [ymin, ymax]`. With `None`,
    /// [`RangeComputeHints::default`] applies.
    fn to_ranges(
        &self,
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        hints: Option<&RangeComputeHints>,
    ) -> Result<Vec<IndexRange>>;
}

macro_rules! lon_lat_curve {
    ($(#[$doc:meta])* $name:ident, $compose:ident) => {
        $(#[$doc])*
        #[derive(Debug)]
        pub struct $name {
            resolution: u32,
            inner: ComposedCurve,
        }

        impl $name {
            /// Creates the curve with `resolution` bits per dimension, `1..=32`.
            pub fn new(resolution: u32) -> Result<Self> {
                let inner = ComposedCurve::$compose(vec![
                    Dimension::longitude(resolution)?.into(),
                    Dimension::latitude(resolution)?.into(),
                ])?;
                Ok(Self { resolution, inner })
            }

            /// Bits per dimension.
            pub fn resolution(&self) -> u32 {
                self.resolution
            }

            /// The underlying composed curve.
            pub fn composed(&self) -> &ComposedCurve {
                &self.inner
            }
        }

        impl SpaceFillingCurve2D for $name {
            fn to_index(&self, x: f64, y: f64) -> u64 {
                self.inner.index_lenient(&[x, y]).expect("lenient indexing of two leaves cannot fail")
            }

            fn to_point(&self, index: u64) -> Result<(f64, f64)> {
                let v = self.inner.invert(index)?;
                Ok((v[0], v[1]))
            }

            fn to_ranges(
                &self,
                xmin: f64,
                ymin: f64,
                xmax: f64,
                ymax: f64,
                hints: Option<&RangeComputeHints>,
            ) -> Result<Vec<IndexRange>> {
                self.inner.ranges(&[(xmin, xmax), (ymin, ymax)], hints)
            }
        }
    };
}

lon_lat_curve!(
    /// Z-order over longitude and latitude, as SFCurve's `ZCurve2D`.
    ZCurve2D,
    z_order
);

lon_lat_curve!(
    /// Hilbert order over longitude and latitude, as SFCurve's `HilbertCurve2D`.
    HilbertCurve2D,
    hilbert
);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::SplitMix64;

    fn curves(resolution: u32) -> Vec<Box<dyn SpaceFillingCurve2D>> {
        vec![Box::new(ZCurve2D::new(resolution).unwrap()), Box::new(HilbertCurve2D::new(resolution).unwrap())]
    }

    #[test]
    fn resolution_limits() {
        assert!(ZCurve2D::new(0).is_err());
        assert!(HilbertCurve2D::new(33).is_err());
        let z = ZCurve2D::new(32).unwrap();
        assert_eq!(z.resolution(), 32);
        assert_eq!(z.composed().total_bits(), 64);
    }

    #[test]
    fn corners_and_clamping() {
        let z = ZCurve2D::new(8).unwrap();
        assert_eq!(z.to_index(-180.0, -90.0), 0);
        assert_eq!(z.to_index(180.0, 90.0), (1 << 16) - 1);
        assert_eq!(z.to_index(-500.0, -500.0), 0);
        assert_eq!(z.to_index(500.0, 500.0), (1 << 16) - 1);
        let h = HilbertCurve2D::new(8).unwrap();
        assert_eq!(h.to_index(-180.0, -90.0), 0);
    }

    #[test]
    fn points_round_trip_within_a_cell() {
        let mut rng = SplitMix64::new(41);
        for resolution in [4, 16, 31] {
            let (dx, dy) = (360.0 / (1u64 << resolution) as f64, 180.0 / (1u64 << resolution) as f64);
            for c in curves(resolution) {
                for _ in 0..500 {
                    let (x, y) = (rng.unit() * 360.0 - 180.0, rng.unit() * 180.0 - 90.0);
                    let (px, py) = c.to_point(c.to_index(x, y)).unwrap();
                    assert!((px - x).abs() <= dx / 2.0 + 1e-9 && (py - y).abs() <= dy / 2.0 + 1e-9);
                }
            }
        }
        assert!(ZCurve2D::new(4).unwrap().to_point(1 << 8).is_err());
    }

    #[test]
    fn ranges_cover_points_inside_the_query() {
        let mut rng = SplitMix64::new(43);
        for c in curves(12) {
            for _ in 0..50 {
                let (x1, x2) = (rng.unit() * 360.0 - 180.0, rng.unit() * 360.0 - 180.0);
                let (y1, y2) = (rng.unit() * 180.0 - 90.0, rng.unit() * 180.0 - 90.0);
                let (xmin, xmax, ymin, ymax) = (x1.min(x2), x1.max(x2), y1.min(y2), y1.max(y2));
                let ranges = c.to_ranges(xmin, ymin, xmax, ymax, None).unwrap();
                assert!(ranges.len() <= RangeComputeHints::DEFAULT_MAX_RANGES);
                for _ in 0..200 {
                    let x = xmin + rng.unit() * (xmax - xmin);
                    let y = ymin + rng.unit() * (ymax - ymin);
                    let h = c.to_index(x, y);
                    assert!(ranges.iter().any(|r| r.contains(h)), "({x}, {y}) -> {h} missing");
                }
            }
        }
    }

    #[test]
    fn whole_world_is_one_range_and_bad_queries_fail() {
        for c in curves(10) {
            // Overlapping, not covered: edge cells may hold clamped records.
            assert_eq!(c.to_ranges(-180.0, -90.0, 180.0, 90.0, None).unwrap(), vec![IndexRange::overlapping(0, (1 << 20) - 1)]);
            assert!(c.to_ranges(10.0, 0.0, -10.0, 1.0, None).is_err());
            assert!(c.to_ranges(200.0, 0.0, 300.0, 1.0, None).unwrap().is_empty());
        }
    }

    #[test]
    fn hints_bound_the_result() {
        let h = HilbertCurve2D::new(20).unwrap();
        let hints = RangeComputeHints::default().with_max_ranges(16);
        let r = h.to_ranges(-77.3, 38.7, -76.8, 39.1, Some(&hints)).unwrap();
        assert!(!r.is_empty() && r.len() <= 16);
    }
}
