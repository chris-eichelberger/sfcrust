//! The SFCurve-style 2-D longitude/latitude API.
//!
//! These curves have SFCurve's API, not its index values. For those, see
//! [`compat`](crate::compat).

use crate::compose::ComposedCurve;
use crate::curve::check_index;
use crate::dimension::Dimension;
use crate::error::Result;
use crate::range::{IndexRange, RangeComputeHints};
use crate::{CompactHilbertCurve, Z2};

/// A curve over longitude (`x`, `[-180, 180]`) and latitude (`y`, `[-90, 90]`).
pub trait SpaceFillingCurve2D {
    /// Index of the cell holding `(x, y)`. Out-of-bounds values are clamped.
    fn to_index(&self, x: f64, y: f64) -> u64;

    /// Center of the cell at `index`.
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

/// The order of the cells in a square grid.
///
/// Points go through this instead of the composed curve, which gives the same
/// answers but builds lists of its parts for each one. Planning still uses the
/// composed curve.
pub(crate) trait Grid: Sized {
    /// A grid of `2^bits` by `2^bits` cells.
    fn with_bits(bits: u32) -> Result<Self>;

    /// Index of a cell in the grid.
    fn index_of(&self, cell: [u64; 2]) -> u64;

    /// The cell at an index in range.
    fn cell_at(&self, index: u64) -> [u64; 2];
}

/// Z-order is the same at every resolution.
#[derive(Debug)]
pub(crate) struct ZGrid;

impl Grid for ZGrid {
    fn with_bits(_: u32) -> Result<Self> {
        Ok(Self)
    }

    #[inline]
    fn index_of(&self, [x, y]: [u64; 2]) -> u64 {
        // At most 32 bits each, the most that a resolution can be.
        Z2::new(x as u32, y as u32).0
    }

    #[inline]
    fn cell_at(&self, index: u64) -> [u64; 2] {
        let (x, y) = Z2(index).decode();
        [x.into(), y.into()]
    }
}

impl Grid for CompactHilbertCurve {
    fn with_bits(bits: u32) -> Result<Self> {
        Self::new(&[bits, bits])
    }

    fn index_of(&self, cell: [u64; 2]) -> u64 {
        self.encode(&cell)
    }

    fn cell_at(&self, index: u64) -> [u64; 2] {
        let mut cell = [0; 2];
        self.decode(index, &mut cell);
        cell
    }
}

macro_rules! lon_lat_curve {
    ($(#[$doc:meta])* $name:ident, $compose:ident, $grid:ty) => {
        $(#[$doc])*
        #[derive(Debug)]
        pub struct $name {
            resolution: u32,
            lon: Dimension,
            lat: Dimension,
            grid: $grid,
            inner: ComposedCurve,
        }

        impl $name {
            /// Creates the curve with `resolution` bits per dimension, `1..=32`.
            pub fn new(resolution: u32) -> Result<Self> {
                let (lon, lat) = (Dimension::longitude(resolution)?, Dimension::latitude(resolution)?);
                let inner = ComposedCurve::$compose(vec![lon.clone().into(), lat.clone().into()])?;
                Ok(Self { resolution, lon, lat, grid: <$grid>::with_bits(resolution)?, inner })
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
            #[inline]
            fn to_index(&self, x: f64, y: f64) -> u64 {
                self.grid.index_of([self.lon.ordinal_lenient(x), self.lat.ordinal_lenient(y)])
            }

            #[inline]
            fn to_point(&self, index: u64) -> Result<(f64, f64)> {
                check_index(2 * self.resolution, index)?;
                let [x, y] = self.grid.cell_at(index);
                Ok((self.lon.value(x), self.lat.value(y)))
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
    z_order,
    ZGrid
);

lon_lat_curve!(
    /// Hilbert order over longitude and latitude, as SFCurve's `HilbertCurve2D`.
    HilbertCurve2D,
    hilbert,
    CompactHilbertCurve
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
    fn index_values_never_change() {
        // Stores hold these. A curve may get faster, but not different.
        for (bits, lon, lat, z, hilbert) in [
            (16, -77.0365, 38.8977, 2590713629, 1976972475),
            (16, 0.0, 51.4779, 3766618664, 2420180284),
            (16, -78.4678, 0.0, 2420114693, 2059404549),
            (16, 178.4419, -18.1416, 2105302552, 3284333366),
            (16, 180.0, 90.0, 4294967295, 2863311530),
            (32, -77.0365, 38.8977, 11127030311447461005, 8491032129303790177),
            (32, 0.0, 51.4779, 16177503980539084936, 10394595171293113028),
            (32, -78.4678, 0.0, 10394313459294868801, 8845075188195202369),
            (32, 178.4419, -18.1416, 9042205612041384476, 14106104397342017976),
            (32, 180.0, 90.0, 18446744073709551615, 12297829382473034410),
        ] {
            assert_eq!(ZCurve2D::new(bits).unwrap().to_index(lon, lat), z, "z({lon}, {lat}) at {bits} bits");
            let h = HilbertCurve2D::new(bits).unwrap();
            assert_eq!(h.to_index(lon, lat), hilbert, "h({lon}, {lat}) at {bits} bits");
        }
    }

    #[test]
    fn points_agree_with_the_composed_curve() {
        let mut rng = SplitMix64::new(53);
        for resolution in 1..=32 {
            let (z, h) = (ZCurve2D::new(resolution).unwrap(), HilbertCurve2D::new(resolution).unwrap());
            for (c, composed) in [(&z as &dyn SpaceFillingCurve2D, z.composed()), (&h, h.composed())] {
                // Inside, outside, and on either side of a cell's edge.
                let mut values = |d: &Dimension| -> Vec<f64> {
                    let edge = d.cell(rng.below(d.cells())).0;
                    let inside = d.min() + rng.unit() * (d.max() - d.min());
                    let outside = [2.0 * inside, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];
                    [&[edge, edge.next_down(), inside, -0.0, d.max()][..], &outside].concat()
                };
                for _ in 0..8 {
                    let ys = values(&h.lat);
                    for x in values(&h.lon) {
                        for &y in &ys {
                            let expected = composed.index_lenient(&[x, y]).unwrap();
                            assert_eq!(c.to_index(x, y), expected, "({x:e}, {y:e})");
                        }
                    }
                }
                for _ in 0..200 {
                    let index = rng.next_u64() >> (64 - 2 * resolution);
                    let ((x, y), v) = (c.to_point(index).unwrap(), composed.invert(index).unwrap());
                    assert_eq!([x, y].map(f64::to_bits)[..], v.iter().map(|v| v.to_bits()).collect::<Vec<_>>());
                }
                if resolution < 32 {
                    let past = 1 << (2 * resolution);
                    assert_eq!(c.to_point(past).unwrap_err(), composed.invert(past).unwrap_err());
                }
            }
        }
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
