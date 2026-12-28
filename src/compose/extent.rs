//! Extent components: an XZ curve over user-space dimensions, so that a
//! composition can index boxes (bounding boxes, time intervals) as well as
//! points.

use super::refuse_sfcurve;
use crate::dimension::Dimension;
use crate::error::{Result, SfcError};
use crate::xz::XzCurve;

/// A composition input that stores boxes over its dimensions in XZ order.
/// Its index is one ordinal of the parent, like a nested curve's.
#[derive(Clone, Debug)]
pub struct Extent {
    curve: XzCurve,
    dims: Vec<Dimension>,
}

impl Extent {
    /// An extent over `dims`, which must share one power-of-two cell count;
    /// its log2 is the XZ resolution.
    pub fn new(dims: Vec<Dimension>) -> Result<Self> {
        let Some(first) = dims.first() else {
            return Err(SfcError::Composition("an extent needs at least one dimension".into()));
        };
        refuse_sfcurve(&dims, "an extent")?;
        let cells = first.cells();
        if !cells.is_power_of_two() || dims.iter().any(|d| d.cells() != cells) {
            return Err(SfcError::Composition(format!(
                "extent dimensions must share one power-of-two cell count; got {:?}",
                dims.iter().map(Dimension::cells).collect::<Vec<_>>()
            )));
        }
        let curve = XzCurve::new(dims.len(), cells.trailing_zeros())?;
        Ok(Self { curve, dims })
    }

    /// The XZ curve over the dimensions' cell ordinals.
    pub fn curve(&self) -> &XzCurve {
        &self.curve
    }

    /// The dimensions, in order.
    pub fn dimensions(&self) -> &[Dimension] {
        &self.dims
    }
}
