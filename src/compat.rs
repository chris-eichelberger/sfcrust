//! Longitude/latitude curves with the same index values as LocationTech
//! SFCurve's `ZCurve2D` and `HilbertCurve2D`, to read and write data that it
//! indexed.
//!
//! The curves of [`geo`](crate::geo) order their cells the same way, but cut
//! them differently, so their index values differ. Use those for new data that
//! SFCurve never touches: every cell there has the same size, and none is set
//! aside for a single line of the map.
//!
//! ```
//! use sfcurve::compat::{HilbertCurve2D, ZCurve2D};
//! use sfcurve::geo::SpaceFillingCurve2D;
//!
//! // `new ZCurve2D(65536)` and `new HilbertCurve2D(16)` in Scala.
//! let (z, h) = (ZCurve2D::new(65_536)?, HilbertCurve2D::new(16)?);
//! assert_eq!(z.to_index(-77.0365, 38.8977), 817_991_095);
//! assert_eq!(h.to_index(-77.0365, 38.8977), 1_976_972_476);
//! # Ok::<(), sfcurve::SfcError>(())
//! ```
//!
//! What is the same as in SFCurve (commit `8d993bb`): `to_index` for every
//! longitude in `[-180, 180]` and latitude in `[-90, 90]`, and `to_point` for
//! the indexes it gives, to the last bit. SFCurve's Hilbert curve decodes to
//! the corner of a cell with the lowest values, not to its middle, and so does
//! this one. Rounding can put that corner in the cell before.
//!
//! What is not:
//!
//! - Values out of bounds are clamped, as everywhere in this crate. SFCurve's
//!   Hilbert curve throws, and its Z-order curve gives an index that no query
//!   finds.
//! - `to_point` refuses indexes that no point has. SFCurve decodes them.
//! - `to_ranges` plans with this crate's planner, so the ranges differ. They
//!   cover every point in the box, which SFCurve's Hilbert ranges do not.
//! - Indexes are unsigned. SFCurve's are signed, which matters only for a
//!   Hilbert curve with a resolution of 32.

use crate::compose::ComposedCurve;
use crate::curve::check_index;
use crate::dimension::{Dimension, SfCurveCells};
use crate::error::{Result, SfcError};
use crate::geo::{Grid, SpaceFillingCurve2D, ZGrid};
use crate::range::{IndexRange, RangeComputeHints};
use crate::CompactHilbertCurve;

/// What both curves share.
#[derive(Debug)]
struct LonLat<G> {
    lon: Dimension,
    lat: Dimension,
    /// Bits per dimension of the grid, which may have more cells than are used.
    bits: u32,
    grid: G,
    inner: ComposedCurve,
}

impl<G: Grid> LonLat<G> {
    fn new(
        steps: u32,
        [lon, lat]: [SfCurveCells; 2],
        compose: impl Fn(Vec<crate::compose::Component>) -> Result<ComposedCurve>,
    ) -> Result<Self> {
        let lon = Dimension::sfcurve("lon", -180.0, 180.0, steps, lon)?;
        let lat = Dimension::sfcurve("lat", -90.0, 90.0, steps, lat)?;
        let inner = compose(vec![lon.clone().into(), lat.clone().into()])?;
        let bits = inner.total_bits() / 2;
        Ok(Self { lon, lat, bits, grid: G::with_bits(bits)?, inner })
    }

    #[inline]
    fn to_index(&self, x: f64, y: f64) -> u64 {
        self.grid.index_of([self.lon.ordinal_lenient(x), self.lat.ordinal_lenient(y)])
    }

    #[inline]
    fn to_point(&self, index: u64) -> Result<(f64, f64)> {
        check_index(2 * self.bits, index)?;
        let [x, y] = self.grid.cell_at(index);
        if x >= self.lon.cells() || y >= self.lat.cells() {
            return Err(SfcError::DeadCell(index));
        }
        Ok((self.lon.value(x), self.lat.value(y)))
    }
}

macro_rules! compat_curve {
    ($name:ident) => {
        impl $name {
            /// The underlying composed curve.
            pub fn composed(&self) -> &ComposedCurve {
                &self.0.inner
            }

            /// The underlying composed curve, to use as a component of another.
            pub fn into_composed(self) -> ComposedCurve {
                self.0.inner
            }
        }

        impl SpaceFillingCurve2D for $name {
            #[inline]
            fn to_index(&self, x: f64, y: f64) -> u64 {
                self.0.to_index(x, y)
            }

            /// The point SFCurve decodes `index` to; [`SfcError::DeadCell`] if
            /// no point has it.
            #[inline]
            fn to_point(&self, index: u64) -> Result<(f64, f64)> {
                self.0.to_point(index)
            }

            fn to_ranges(
                &self,
                xmin: f64,
                ymin: f64,
                xmax: f64,
                ymax: f64,
                hints: Option<&RangeComputeHints>,
            ) -> Result<Vec<IndexRange>> {
                self.0.inner.ranges(&[(xmin, xmax), (ymin, ymax)], hints)
            }
        }
    };
}

/// SFCurve's `ZCurve2D`, index for index.
///
/// Columns run from west to east and rows from north to south. The points at
/// exactly 180° E have a column of their own past the last, and those at 90° S
/// a row, so with `2^k` cells the index takes `2k + 2` bits.
#[derive(Debug)]
pub struct ZCurve2D(LonLat<ZGrid>);

impl ZCurve2D {
    /// Creates the curve with `resolution` cells per dimension, `1..=2^31 - 1`:
    /// the same argument as in SFCurve, and not a number of bits.
    pub fn new(resolution: u32) -> Result<Self> {
        if resolution == 0 || resolution > i32::MAX as u32 {
            return Err(SfcError::InvalidPrecision(format!(
                "SFCurve's ZCurve2D takes 1 to {} cells per dimension, got {resolution}",
                i32::MAX
            )));
        }
        let cells = [SfCurveCells::Columns, SfCurveCells::Rows];
        LonLat::new(resolution, cells, ComposedCurve::padded_z_order).map(Self)
    }
}

/// SFCurve's `HilbertCurve2D`, index for index.
///
/// Of the `2^resolution` cells per dimension, the last holds only the points at
/// exactly 180° E or 90° N. The others share out the rest.
#[derive(Debug)]
pub struct HilbertCurve2D(LonLat<CompactHilbertCurve>);

impl HilbertCurve2D {
    /// Creates the curve with `resolution` bits per dimension, `1..=32`.
    pub fn new(resolution: u32) -> Result<Self> {
        if !(1..=32).contains(&resolution) {
            return Err(SfcError::InvalidPrecision(format!(
                "SFCurve's HilbertCurve2D takes 1 to 32 bits per dimension, got {resolution}"
            )));
        }
        LonLat::new(u32::MAX >> (32 - resolution), [SfCurveCells::Hilbert; 2], ComposedCurve::hilbert).map(Self)
    }
}

compat_curve!(ZCurve2D);
compat_curve!(HilbertCurve2D);

#[cfg(test)]
mod tests;
