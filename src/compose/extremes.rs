//! Extremes components: a runner-up curve over user-space columns, so that
//! one input of a composition keeps the rare values of many columns easy to
//! find.

use super::refuse_sfcurve;
use crate::dimension::Dimension;
use crate::error::Result;
use crate::runnerup::RunnerUpCurve;

/// A composition input that orders rows by their most extreme columns, on a
/// [`RunnerUpCurve`]. Its index is one ordinal of the parent, like a nested
/// curve's.
///
/// Each dimension's cells are the column's levels, and higher means more
/// extreme: usually [`Dimension::with_levels`], with thresholds that few rows
/// pass. For a column whose low values are the extreme ones, index the
/// negative.
///
/// One index value holds all the ordinary rows, so plans weigh index values by
/// the rows expected there: in any order, they read around the ordinary rows
/// before anything else. A density hint replaces that estimate. Give one that
/// tells index values apart, not the number of records alone.
///
/// Components after this one in row-major order sort the rows that share a
/// value.
#[derive(Clone, Debug)]
pub struct Extremes {
    curve: RunnerUpCurve,
    dims: Vec<Dimension>,
}

impl Extremes {
    /// The extremes of `dims`: 2 to 64 columns with 2 to 64 levels each.
    pub fn new(dims: Vec<Dimension>) -> Result<Self> {
        refuse_sfcurve(&dims, "extremes")?;
        let levels: Vec<u64> = dims.iter().map(Dimension::cells).collect();
        Ok(Self { curve: RunnerUpCurve::new(&levels)?, dims })
    }

    /// The runner-up curve over the dimensions' levels.
    pub fn curve(&self) -> &RunnerUpCurve {
        &self.curve
    }

    /// The dimensions, in order.
    pub fn dimensions(&self) -> &[Dimension] {
        &self.dims
    }
}
