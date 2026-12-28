//! Space-filling curves for multi-dimensional indexing.
//!
//! The crate mirrors the shape of LocationTech SFCurve in idiomatic Rust:
//!
//! | SFCurve (Scala)                    | this crate                                   |
//! |------------------------------------|----------------------------------------------|
//! | `SpaceFillingCurve2D`              | [`geo::SpaceFillingCurve2D`]                 |
//! | `toIndex` / `toPoint` / `toRanges` | `to_index` / `to_point` / `to_ranges`        |
//! | `ZCurve2D`, `HilbertCurve2D`       | [`geo::ZCurve2D`], [`geo::HilbertCurve2D`]   |
//! | the same, with the same index values | [`compat::ZCurve2D`], [`compat::HilbertCurve2D`] |
//! | `IndexRange`, `CoveredRange`, `OverlappingRange` | [`IndexRange`] (`contained` flag) |
//! | `RangeComputeHints`                | [`RangeComputeHints`]                        |
//! | `Z2`, `Z3`                         | [`Z2`], [`Z3`]                               |
//!
//! Beneath that API sit three layers:
//!
//! 1. **Raw curves** ([`Curve`]) map ordinal vectors to a `u64` index and plan
//!    index ranges for ordinal boxes: [`ZCurve`], [`CompactHilbertCurve`],
//!    [`RowMajorCurve`]. Each supports unequal precision per dimension.
//! 2. **Dimensions** ([`Dimension`]) map user-space values to ordinals.
//! 3. **Composition** ([`compose::ComposedCurve`]) nests curves and dimensions,
//!    reports [`compose::Diagnostic`]s for questionable compositions, and plans
//!    ranges through a pluggable [`compose::ComposedPlanner`].
//!
//! Every built-in curve also exposes an [`tree::IndexTree`]: a hierarchy of
//! contiguous index runs with exact regions, which planners walk instead of
//! assuming bit boundaries.
//!
//! Hexagons, dragon tiles and triangles are not products of intervals, so
//! they stand beside the raw curves: a [`TileCurve`] indexes points of a grid
//! by tile, and a [`compose::Tiling`] makes one a component of a composition.
//!
//! [`RunnerUpCurve`] is for tables with many columns whose extreme values are
//! asked for. It orders rows by their levels, not by cells of a box, and a
//! [`compose::Extremes`] makes it a component.
//!
//! The crate has no dependencies and no `unsafe` code.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod bits;
mod boxes;
pub mod compat;
pub mod compose;
mod curve;
mod density;
mod dimension;
pub mod engine;
mod error;
pub mod geo;
mod hilbert;
mod peano;
mod planner;
mod range;
mod rowmajor;
pub mod runnerup;
mod scheduled;
mod scratch;
mod select;
pub mod tile;
pub mod tree;
mod xz;
mod zorder;

#[cfg(test)]
mod testkit;

pub use curve::{Curve, CurveFamily, OrdinalBox};
pub use dimension::Dimension;
pub use engine::Matcher;
pub use error::{Result, SfcError};
pub use hilbert::CompactHilbertCurve;
pub use peano::PeanoCurve;
pub use xz::{Predicate, XzCurve, XZ2, XZ3};
pub use density::{Density, Histogram, Uniform};
pub use range::{Algorithm, Containment, CostModel, IndexRange, Priority, RangeComputeHints};
pub use rowmajor::RowMajorCurve;
pub use runnerup::RunnerUpCurve;
pub use tile::{TileCurve, TileSystem};
pub use zorder::{ZCurve, Z2, Z3};
