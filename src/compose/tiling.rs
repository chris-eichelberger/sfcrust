//! Tile components: a non-rectangular tile curve over two user-space
//! dimensions, as one input of a composition.

use super::refuse_sfcurve;
use crate::dimension::Dimension;
use crate::error::{Result, SfcError};
use crate::tile::{TileCurve, TileSystem};

/// A composition input that indexes points of a plane by hexagons, dragon
/// tiles or triangles. Its index is one ordinal of the parent, like a nested
/// curve's.
///
/// The dimensions' cells are not the index's cells: they are a fine grid that
/// values are rounded to before the tile curve finds the tile holding them.
/// Each dimension's range spans the curve's whole rectangle, so tiles are
/// regular in the plane, not necessarily in the units of the dimensions.
#[derive(Clone, Debug)]
pub struct Tiling {
    curve: TileCurve,
    dims: [Dimension; 2],
}

impl Tiling {
    /// `radix^levels` tiles of `system` over the plane of `x` and `y`. Each
    /// needs enough cells to tell tiles apart; more cost nothing.
    pub fn new(system: TileSystem, levels: u32, x: Dimension, y: Dimension) -> Result<Self> {
        if let Some(d) = [&x, &y].into_iter().find(|d| d.thresholds().is_some()) {
            return Err(SfcError::Composition(format!("a tiling needs evenly spaced dimensions; '{}' has levels", d.name())));
        }
        let dims = [x, y];
        refuse_sfcurve(&dims, "a tiling")?;
        let [x, y] = dims;
        let curve = TileCurve::new(system, levels, x.cells(), y.cells())?;
        Ok(Self { curve, dims: [x, y] })
    }

    /// The tile curve over the dimensions' cell ordinals.
    pub fn curve(&self) -> &TileCurve {
        &self.curve
    }

    /// The two dimensions, x then y.
    pub fn dimensions(&self) -> &[Dimension] {
        &self.dims
    }

    /// The corners of the tile at `index`, in user space.
    pub fn outline(&self, index: u64) -> Result<Vec<(f64, f64)>> {
        let along = |d: &Dimension, t: f64| d.min() + t * (d.max() - d.min());
        let [x, y] = &self.dims;
        Ok(self.curve.outline(index)?.into_iter().map(|(s, t)| (along(x, s), along(y, t))).collect())
    }
}
