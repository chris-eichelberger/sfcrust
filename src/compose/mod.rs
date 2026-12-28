//! Composed curves: curves whose inputs are dimensions or other curves.
//!
//! A [`ComposedCurve`] pairs a raw [`Curve`] with one [`Component`] per curve
//! dimension. A component is a user-space [`Dimension`], an [`Extent`] that
//! stores boxes over several dimensions in XZ order, a [`Tiling`] of a plane
//! by hexagons, dragon tiles or triangles, the [`Extremes`] of many columns,
//! or a nested composed curve; the index of any of the last four becomes one
//! ordinal input of its parent.
//! This is "vertical" growth, as opposed to adding dimensions to a single
//! curve.
//!
//! Construction checks hard constraints (bit widths must match, 64-bit index
//! limit) and records soft [`Diagnostic`]s for compositions that are valid but
//! likely to behave badly. Use [`ComposedCurve::strict`] to treat warnings as
//! errors.

mod analysis;
mod diagnostics;
mod extent;
mod extremes;
mod part;
mod planner;
mod runs;
mod tiling;

pub use analysis::{Estimate, QueryProfile};
pub use diagnostics::{Diagnostic, DiagnosticKind, Severity};
pub use extent::Extent;
pub use extremes::Extremes;
pub use planner::{ComposedPlanner, HullPlanner, TreePlanner};
pub use tiling::Tiling;

use std::fmt;
use std::sync::Arc;

use crate::curve::{check_len, Curve, CurveFamily};
use crate::density::Density;
use crate::dimension::Dimension;
use crate::engine::Plan;
use crate::error::{Result, SfcError};
use crate::range::{IndexRange, RangeComputeHints};
use crate::scratch::with_list;
use crate::{PeanoCurve, Predicate};
pub(crate) use runs::span_split;

/// One input of a composed curve.
#[derive(Debug)]
pub enum Component {
    /// A user-space dimension.
    Dimension(Dimension),
    /// A nested curve whose index is used as an ordinal.
    Curve(ComposedCurve),
    /// Boxes over several dimensions, stored in XZ order; the element index
    /// is used as an ordinal.
    Extent(Extent),
    /// Points of a plane, indexed by non-rectangular tiles; the tile index is
    /// used as an ordinal.
    Tiling(Tiling),
    /// The levels of several columns, on a runner-up curve; its index is used
    /// as an ordinal.
    Extremes(Extremes),
}

impl Component {
    /// Number of distinct ordinals this component contributes.
    pub fn cardinality(&self) -> u128 {
        match self {
            Self::Dimension(d) => u128::from(d.cells()),
            Self::Curve(c) => c.size(),
            Self::Extent(e) => e.curve().size(),
            Self::Tiling(t) => t.curve().size(),
            Self::Extremes(e) => e.curve().size(),
        }
    }

    /// What all of this component counts for in a plan: one per value, or for
    /// extremes, the rows expected.
    fn weight(&self) -> u128 {
        match self {
            Self::Extremes(e) => u128::from(e.curve().expected(0, (e.curve().size() - 1) as u64)),
            Self::Curve(c) => c.weight,
            _ => self.cardinality(),
        }
    }

    /// Whether this component counts rows expected instead of values.
    fn is_weighted(&self) -> bool {
        match self {
            Self::Extremes(_) => true,
            Self::Curve(c) => c.is_weighted(),
            _ => false,
        }
    }

    /// The dimensions this component holds itself: none for a nested curve.
    fn own_dimensions(&self) -> &[Dimension] {
        match self {
            Self::Dimension(d) => std::slice::from_ref(d),
            Self::Curve(_) => &[],
            Self::Extent(e) => e.dimensions(),
            Self::Tiling(t) => t.dimensions(),
            Self::Extremes(e) => e.dimensions(),
        }
    }

    /// Bits this component contributes, when its cardinality is a power of two.
    pub fn bits(&self) -> Option<u32> {
        let c = self.cardinality();
        c.is_power_of_two().then(|| c.trailing_zeros())
    }

    /// Bits needed to hold this component's ordinals: log2 of its
    /// cardinality, rounded up.
    pub fn resolution_bits(&self) -> u32 {
        let c = self.cardinality();
        128 - (c - 1).leading_zeros()
    }

    /// The user-space dimensions beneath this component, depth-first.
    fn leaves(&self) -> &[Dimension] {
        match self {
            Self::Curve(c) => &c.leaves,
            _ => self.own_dimensions(),
        }
    }

    /// Number of user-space dimensions beneath this component.
    pub fn leaf_count(&self) -> usize {
        self.leaves().len()
    }

    /// Whether this component's index tree splits its run into `radix` equal
    /// parts at every step, which a parent of that radix needs for alignment.
    fn splits_in(&self, radix: u128) -> bool {
        match self {
            Self::Dimension(d) => is_power_of(u128::from(d.cells()), radix),
            Self::Curve(c) => c.splits_in(radix),
            Self::Extent(_) => false,
            Self::Tiling(t) => t.curve().system().split_radix() == radix,
            Self::Extremes(e) => is_power_of(e.curve().size(), radix),
        }
    }
}

impl From<Dimension> for Component {
    fn from(d: Dimension) -> Self {
        Self::Dimension(d)
    }
}

impl From<Extent> for Component {
    fn from(e: Extent) -> Self {
        Self::Extent(e)
    }
}

impl From<Tiling> for Component {
    fn from(t: Tiling) -> Self {
        Self::Tiling(t)
    }
}

impl From<Extremes> for Component {
    fn from(e: Extremes) -> Self {
        Self::Extremes(e)
    }
}

impl From<ComposedCurve> for Component {
    fn from(c: ComposedCurve) -> Self {
        Self::Curve(c)
    }
}

/// How a combinator orders its children's splits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Schedule {
    /// Z-order: always split the child with the most remaining cells, ties to
    /// the last child.
    Interleave,
    /// Row-major: every split of the first child, then the next child's.
    Concat,
}

impl Schedule {
    /// The slot to split next, from the slots that still can: the longest run
    /// for Z-order (ties to the last), the first for row-major.
    pub(crate) fn pick<L: PartialOrd>(self, mut open: impl Iterator<Item = (usize, L)>) -> Option<(usize, L)> {
        match self {
            Self::Interleave => open.fold(None, |best: Option<(usize, L)>, (j, len)| match best {
                Some((i, longest)) if longest > len => Some((i, longest)),
                _ => Some((j, len)),
            }),
            Self::Concat => open.next(),
        }
    }
}

/// What orders a composed curve's slots.
pub(crate) enum Kind {
    /// Z-order or row-major over the children's index trees, by cardinality.
    /// `raw` is the equivalent bit-level curve, when there is one; it gives
    /// the same indices, faster.
    Combinator { schedule: Schedule, raw: Option<Box<dyn Curve>> },
    /// A curve with an index tree, over slot ordinals padded to its
    /// precisions. `aligned[j]` says whether nested slot `j` can be refined
    /// alongside the parent instead of through its interval oracle.
    Transform { curve: Box<dyn Curve>, aligned: Vec<bool> },
    /// A curve without an index tree.
    Opaque { curve: Box<dyn Curve> },
}

/// A curve over user-space values, built from an ordering and its components.
///
/// User-space values are passed as a flat slice of leaf values, in depth-first
/// order of the composition tree (see [`leaves`](Self::leaves)). Z-order and
/// row-major compositions accept components of any cardinality; on
/// power-of-two components they match the bit-level curves exactly.
pub struct ComposedCurve {
    kind: Kind,
    components: Vec<Component>,
    /// The dimensions of all components, nested ones included, so that points
    /// need no walk through the tree.
    leaves: Vec<Dimension>,
    size: u128,
    /// What the whole index counts for in a plan: the product of its
    /// components' weights.
    weight: u128,
    diagnostics: Vec<Diagnostic>,
    planner: Arc<dyn ComposedPlanner>,
}

impl ComposedCurve {
    /// Composes `components` under a curve of `family`. Z-order and row-major
    /// take any cardinalities. Compact Hilbert pads each slot to a power of
    /// two, which leaves dead cells when a cardinality is not one.
    pub fn new(family: CurveFamily, components: Vec<Component>) -> Result<Self> {
        if components.is_empty() {
            return Err(SfcError::Composition("a composed curve needs at least one component".into()));
        }
        match family {
            CurveFamily::ZOrder => Self::combinator(Schedule::Interleave, family, components),
            CurveFamily::RowMajor => Self::combinator(Schedule::Concat, family, components),
            CurveFamily::CompactHilbert => {
                let bits: Vec<u32> = components.iter().map(Component::resolution_bits).collect();
                Self::finish(Self::transform(family.build(&bits)?, &components), components)
            }
            CurveFamily::Peano => {
                let levels = components.iter().map(|c| log_ceil(c.cardinality(), 3)).max().unwrap_or(1).max(1);
                let curve = PeanoCurve::new(components.len(), levels)?;
                Self::finish(Self::transform(Box::new(curve), &components), components)
            }
            CurveFamily::Custom => Err(SfcError::Composition(
                "custom curves cannot be built by family; supply an instance".into(),
            )),
        }
    }

    /// Composes components with a Z-order combinator.
    pub fn z_order(components: Vec<Component>) -> Result<Self> {
        Self::new(CurveFamily::ZOrder, components)
    }

    /// Composes components with a bit-level Z-order curve, each slot padded to
    /// a power of two as for Hilbert. [`z_order`](Self::z_order) numbers the
    /// cells without gaps instead.
    pub(crate) fn padded_z_order(components: Vec<Component>) -> Result<Self> {
        let bits: Vec<u32> = components.iter().map(Component::resolution_bits).collect();
        Self::finish(Self::transform(CurveFamily::ZOrder.build(&bits)?, &components), components)
    }

    /// Composes components with a compact Hilbert curve.
    pub fn hilbert(components: Vec<Component>) -> Result<Self> {
        Self::new(CurveFamily::CompactHilbert, components)
    }

    /// Composes components with a Peano curve. Each slot is padded to the
    /// same power of three, which leaves dead cells when a cardinality is not
    /// that power.
    pub fn peano(components: Vec<Component>) -> Result<Self> {
        Self::new(CurveFamily::Peano, components)
    }

    /// Composes components with a row-major combinator.
    pub fn row_major(components: Vec<Component>) -> Result<Self> {
        Self::new(CurveFamily::RowMajor, components)
    }

    /// Composes components with an existing curve, which may be a custom
    /// [`Curve`] implementation. Each component's cardinality must equal the
    /// cardinality the curve expects in its position. A curve without an index
    /// tree is planned as opaque.
    pub fn with_curve(curve: Box<dyn Curve>, components: Vec<Component>) -> Result<Self> {
        if components.len() != curve.dims() {
            return Err(SfcError::DimensionMismatch { expected: curve.dims(), actual: components.len() });
        }
        let describe = |card: u128| match card.is_power_of_two() {
            true => format!("{} bits", card.trailing_zeros()),
            false => format!("{card} cells"),
        };
        for (j, (component, expected)) in components.iter().zip(curve.cardinalities()).enumerate() {
            if component.cardinality() != expected {
                return Err(SfcError::Composition(format!(
                    "component {j} supplies {} but the {} curve expects {}",
                    describe(component.cardinality()),
                    curve.family().name(),
                    describe(expected)
                )));
            }
        }
        // Debug builds check a custom tree along a few sampled paths.
        if cfg!(debug_assertions) && curve.family() == CurveFamily::Custom && curve.tree().is_some() {
            crate::tree::verify(curve.as_ref(), 4, 0x5fc)?;
        }
        let kind = if curve.tree().is_some() { Self::transform(curve, &components) } else { Kind::Opaque { curve } };
        Self::finish(kind, components)
    }

    /// The heaviest composition plans can count, with a few bits to spare.
    const MAX_WEIGHT: u128 = 1 << 112;

    fn combinator(schedule: Schedule, family: CurveFamily, components: Vec<Component>) -> Result<Self> {
        // Row-major order does not depend on how its slots split; Z-order does.
        let bitwise = |c: &Component| c.bits().filter(|_| schedule == Schedule::Concat || c.halves());
        let bits: Option<Vec<u32>> = components.iter().map(bitwise).collect();
        let raw = match bits {
            Some(bits) => Some(family.build(&bits)?),
            None => None,
        };
        Self::finish(Kind::Combinator { schedule, raw }, components)
    }

    fn transform(curve: Box<dyn Curve>, components: &[Component]) -> Kind {
        let radix = family_radix(curve.family());
        let aligned = components
            .iter()
            .zip(curve.cardinalities())
            .map(|(c, card)| match c {
                Component::Dimension(_) | Component::Extremes(_) => true,
                Component::Extent(_) => false,
                Component::Tiling(_) => radix.is_some_and(|r| c.splits_in(r) && c.cardinality() == card),
                Component::Curve(child) => radix
                    .is_some_and(|r| !child.is_opaque() && c.splits_in(r) && c.cardinality() == card),
            })
            .collect();
        Kind::Transform { curve, aligned }
    }

    fn finish(kind: Kind, components: Vec<Component>) -> Result<Self> {
        let size = match &kind {
            Kind::Combinator { .. } => components.iter().try_fold(1u128, |acc, c| {
                acc.checked_mul(c.cardinality()).filter(|&s| s <= 1u128 << 64).ok_or_else(|| {
                    SfcError::InvalidPrecision("the composition's cardinality exceeds the 64-bit index".into())
                })
            })?,
            Kind::Transform { curve, .. } | Kind::Opaque { curve } => curve.size(),
        };
        // An opaque curve is planned by its values, whatever its components count.
        let weight = match &kind {
            Kind::Opaque { curve } => curve.size(),
            _ => components.iter().try_fold(1u128, |acc, c| {
                acc.checked_mul(c.weight()).filter(|&w| w <= Self::MAX_WEIGHT).ok_or_else(|| {
                    SfcError::Composition("too many extremes components in one composition; put the columns in one".into())
                })
            })?,
        };
        let leaves = components.iter().flat_map(Component::leaves).cloned().collect();
        let mut composed = Self {
            kind,
            components,
            leaves,
            size,
            weight,
            diagnostics: Vec::new(),
            planner: Arc::new(TreePlanner),
        };
        composed.diagnostics = diagnostics::analyze(&composed);
        Ok(composed)
    }

    /// Fails with [`SfcError::Rejected`] if the composition produced warnings.
    pub fn strict(self) -> Result<Self> {
        let warnings: Vec<Diagnostic> = self.warnings().cloned().collect();
        if warnings.is_empty() {
            Ok(self)
        } else {
            Err(SfcError::Rejected(warnings))
        }
    }

    /// Replaces the planner used by [`ranges`](Self::ranges) on this curve.
    /// Nested curves keep their own planners.
    pub fn with_planner(mut self, planner: impl ComposedPlanner + 'static) -> Self {
        self.planner = Arc::new(planner);
        self
    }

    /// The family that orders the components.
    pub fn family(&self) -> CurveFamily {
        match &self.kind {
            Kind::Combinator { schedule: Schedule::Interleave, .. } => CurveFamily::ZOrder,
            Kind::Combinator { schedule: Schedule::Concat, .. } => CurveFamily::RowMajor,
            Kind::Transform { curve, .. } | Kind::Opaque { curve } => curve.family(),
        }
    }

    /// The raw curve over the slot ordinals, if there is one. Z-order and
    /// row-major compositions have one only when every cardinality is a power
    /// of two (and, for Z-order, no nested custom curve splits otherwise).
    pub fn curve(&self) -> Option<&dyn Curve> {
        match &self.kind {
            Kind::Combinator { raw, .. } => raw.as_deref(),
            Kind::Transform { curve, .. } | Kind::Opaque { curve } => Some(curve.as_ref()),
        }
    }

    /// The components, in slot order.
    pub fn components(&self) -> &[Component] {
        &self.components
    }

    /// Everything the composition check found, for this curve and all nested curves.
    pub fn diagnostics(&self) -> &[Diagnostic] {
        &self.diagnostics
    }

    /// Diagnostics of [`Severity::Warning`].
    pub fn warnings(&self) -> impl Iterator<Item = &Diagnostic> {
        self.diagnostics.iter().filter(|d| d.severity == Severity::Warning)
    }

    /// Number of user-space dimensions.
    pub fn leaf_count(&self) -> usize {
        self.leaves.len()
    }

    /// Number of index values, dead cells included. At most `2^64`.
    pub fn size(&self) -> u128 {
        self.size
    }

    /// Bits needed to hold every index value.
    pub fn total_bits(&self) -> u32 {
        128 - (self.size - 1).leading_zeros()
    }

    /// The user-space dimensions, depth-first: the order of value slices.
    pub fn leaves(&self) -> Vec<&Dimension> {
        self.leaves.iter().collect()
    }

    /// Index of a point; an error if a value is out of bounds.
    pub fn index(&self, values: &[f64]) -> Result<u64> {
        self.index_with(values, |d, v| d.ordinal(v).map(|o| (o, o)))
    }

    /// Index of a point, clamping out-of-bounds values.
    pub fn index_lenient(&self, values: &[f64]) -> Result<u64> {
        self.index_with(values, |d, v| {
            let o = d.ordinal_lenient(v);
            Ok((o, o))
        })
    }

    /// Leaf ordinals of a point.
    pub fn ordinals(&self, values: &[f64]) -> Result<Vec<u64>> {
        self.check_arity(values.len())?;
        self.leaves.iter().zip(values).map(|(d, &v)| d.ordinal(v)).collect()
    }

    /// Index of the cell with these leaf ordinals. Extent leaves take them as
    /// single-cell boxes.
    pub fn index_ordinals(&self, ordinals: &[u64]) -> Result<u64> {
        self.index_with(ordinals, |_, o| Ok((o, o)))
    }

    /// Index of a record with an extent: one `(min, max)` per leaf. Extent
    /// leaves take boxes; every other leaf needs both ends in one cell.
    pub fn index_extent(&self, extent: &[(f64, f64)]) -> Result<u64> {
        self.index_with(extent, |d, (lo, hi)| {
            if lo.is_nan() || hi.is_nan() || lo > hi {
                return Err(SfcError::InvalidQuery(format!("{}: invalid extent [{lo}, {hi}]", d.name())));
            }
            Ok((d.ordinal(lo)?, d.ordinal(hi)?))
        })
    }

    /// Index of one value per leaf, given the first and last cell that a value
    /// spans.
    fn index_with<T: Copy>(&self, values: &[T], cells: impl Fn(&Dimension, T) -> Result<(u64, u64)>) -> Result<u64> {
        self.check_arity(values.len())?;
        with_list(values.len(), |boxes| {
            for ((span, d), &v) in boxes.iter_mut().zip(&self.leaves).zip(values) {
                *span = cells(d, v)?;
            }
            self.encode(boxes)
        })
    }

    /// Leaf ordinals of the cell at `index`; [`SfcError::DeadCell`] if no
    /// record can take it. For extent leaves, the lower corner of the XZ
    /// element; for tiling leaves, a point near the tile's center; for
    /// extremes, a row with the fewest columns above level 0.
    pub fn invert_ordinals(&self, index: u64) -> Result<Vec<u64>> {
        self.invert_with(index, true, |_, (lo, _)| lo)
    }

    /// Center of the cell at `index`, one value per leaf; for extent leaves,
    /// the center of the XZ element's enlarged box; for tiling leaves, a point
    /// near the center of the tile, or of what the dimensions' ranges leave
    /// of it; for extremes, a row with the fewest columns above level 0.
    pub fn invert(&self, index: u64) -> Result<Vec<f64>> {
        let center = |d: &Dimension, (a, b)| if a == b { d.value(a) } else { (d.cell(a).0 + d.cell(b).1) / 2.0 };
        self.invert_with(index, true, center)
    }

    /// Bounds of the cell at `index`, one `(min, max)` per leaf; for extent
    /// leaves, the XZ element's enlarged box, which holds every record
    /// stored there; for tiling leaves, the box around the tile; for extremes,
    /// all the levels each column can have.
    pub fn invert_cells(&self, index: u64) -> Result<Vec<(f64, f64)>> {
        self.invert_with(index, false, |d, (a, b)| (d.cell(a).0, d.cell(b).1))
    }

    /// For each [`Tiling`] in the composition, depth-first, the corners of
    /// the tile that `index` falls in, in user space. Tiles at the edge, and
    /// dead ones, reach outside their dimensions' ranges.
    pub fn outlines(&self, index: u64) -> Result<Vec<Vec<(f64, f64)>>> {
        if u128::from(index) >= self.size {
            return Err(SfcError::IndexOutOfRange { index, max: (self.size - 1) as u64 });
        }
        let mut out = Vec::new();
        self.collect_outlines(index, index, &mut out)?;
        Ok(out)
    }

    fn collect_outlines(&self, root_index: u64, index: u64, out: &mut Vec<Vec<(f64, f64)>>) -> Result<()> {
        let mut slots = vec![0; self.components.len()];
        self.invert_slots(index, &mut slots)?;
        for (c, ordinal) in self.components.iter().zip(slots) {
            if u128::from(ordinal) >= c.cardinality() {
                return Err(SfcError::DeadCell(root_index));
            }
            match c {
                Component::Tiling(t) => out.push(t.outline(ordinal)?),
                Component::Curve(child) => child.collect_outlines(root_index, ordinal, out)?,
                Component::Dimension(_) | Component::Extent(_) | Component::Extremes(_) => {}
            }
        }
        Ok(())
    }

    /// What `value` makes of each leaf's ordinal bounds; with `points`, tiling
    /// and extremes leaves give a single point in the cell instead of the box
    /// around it.
    fn invert_with<T>(&self, index: u64, points: bool, value: impl Fn(&Dimension, (u64, u64)) -> T) -> Result<Vec<T>> {
        if u128::from(index) >= self.size {
            return Err(SfcError::IndexOutOfRange { index, max: (self.size - 1) as u64 });
        }
        with_list(self.leaves.len(), |bounds| {
            self.decode(index, index, points, bounds)?;
            Ok(self.leaves.iter().zip(&*bounds).map(|(d, &b)| value(d, b)).collect())
        })
    }

    /// Index ranges covering the user-space box `query`, one `(min, max)` per
    /// leaf, from this curve's planner. With `None`,
    /// [`RangeComputeHints::default`] applies.
    pub fn ranges(&self, query: &[(f64, f64)], hints: Option<&RangeComputeHints>) -> Result<Vec<IndexRange>> {
        self.check_arity(query.len())?;
        let default = RangeComputeHints::default();
        self.planner.plan(self, query, hints.unwrap_or(&default))
    }

    /// A plan from the tree planner, with statistics, whatever planner this
    /// curve is set to use. Extent leaves are matched by
    /// [`Predicate::Intersects`].
    pub fn plan(&self, query: &[(f64, f64)], hints: Option<&RangeComputeHints>) -> Result<Plan> {
        self.plan_with(query, Predicate::Intersects, hints)
    }

    /// A plan from the tree planner, matching extent leaves by `predicate`.
    /// Ranges cover every record that can match; records in ranges not
    /// marked contained need a residual filter.
    pub fn plan_with(
        &self,
        query: &[(f64, f64)],
        predicate: Predicate,
        hints: Option<&RangeComputeHints>,
    ) -> Result<Plan> {
        self.check_arity(query.len())?;
        let default = RangeComputeHints::default();
        part::plan(self, query, predicate, hints.unwrap_or(&default), false)
    }

    /// A plan for several user-space boxes as one query: each is planned with
    /// `hints`, the ranges merged, and the budget applied to the union. See
    /// [`engine::plan_many`](crate::engine::plan_many) for the statistics.
    pub fn plan_many(
        &self,
        queries: &[Vec<(f64, f64)>],
        predicate: Predicate,
        hints: Option<&RangeComputeHints>,
    ) -> Result<Plan> {
        let default = RangeComputeHints::default();
        let hints = hints.unwrap_or(&default);
        let plans = queries.iter().map(|q| self.plan_with(q, predicate, Some(hints))).collect::<Result<Vec<_>>>()?;
        Ok(crate::engine::merge_plans(plans, hints, part::Weigher::of(self)?.as_ref().map(|w| w as &dyn Density)))
    }

    /// Ranges for several user-space boxes: [`plan_many`](Self::plan_many)'s
    /// ranges, extent leaves matched by [`Predicate::Intersects`].
    pub fn ranges_many(&self, queries: &[Vec<(f64, f64)>], hints: Option<&RangeComputeHints>) -> Result<Vec<IndexRange>> {
        Ok(self.plan_many(queries, Predicate::Intersects, hints)?.ranges)
    }

    /// A skip-scan [`Matcher`](crate::Matcher) for any of several boxes.
    pub fn matcher_many(&self, queries: &[Vec<(f64, f64)>], predicate: Predicate) -> Result<crate::Matcher<'_>> {
        let ms = queries.iter().map(|q| self.matcher(q, predicate)).collect::<Result<Vec<_>>>()?;
        Ok(crate::Matcher::any(ms))
    }

    /// A skip-scan [`Matcher`](crate::Matcher) for the user-space box
    /// `query`: the next index value at or after a given one that a record
    /// matching `query` (extent leaves by `predicate`) may occupy.
    pub fn matcher(&self, query: &[(f64, f64)], predicate: Predicate) -> Result<crate::Matcher<'_>> {
        self.check_arity(query.len())?;
        part::matcher(self, query, predicate)
    }

    pub(crate) fn kind(&self) -> &Kind {
        &self.kind
    }

    /// Whether plans count the rows expected instead of index values.
    fn is_weighted(&self) -> bool {
        !self.is_opaque() && self.components.iter().any(Component::is_weighted)
    }

    fn is_opaque(&self) -> bool {
        matches!(self.kind, Kind::Opaque { .. })
    }

    fn splits_in(&self, radix: u128) -> bool {
        match &self.kind {
            Kind::Combinator { .. } => self.components.iter().all(|c| c.splits_in(radix)),
            Kind::Transform { curve, .. } => family_radix(curve.family()) == Some(radix),
            Kind::Opaque { .. } => false,
        }
    }

    fn check_arity(&self, actual: usize) -> Result<()> {
        check_len(self.leaves.len(), actual)
    }

    /// Index from per-leaf boxes of ordinals, which must be in range. Only
    /// extent leaves may span more than one cell.
    fn encode(&self, boxes: &[(u64, u64)]) -> Result<u64> {
        with_list(self.components.len(), |slots| {
            let mut cursor = 0;
            for (slot, c) in slots.iter_mut().zip(&self.components) {
                let first = cursor;
                cursor += c.leaf_count();
                let sub = &boxes[first..cursor];
                let single = |j: usize, d: &Dimension| {
                    let (lo, hi) = sub[j];
                    if hi >= d.cells() {
                        return Err(SfcError::OrdinalOutOfRange { dim: first + j, value: hi, max: d.cells() - 1 });
                    }
                    if lo != hi {
                        return Err(SfcError::InvalidQuery(format!(
                            "dimension '{}' indexes single values; the extent spans cells {lo} to {hi}",
                            d.name()
                        )));
                    }
                    Ok(lo)
                };
                *slot = match c {
                    Component::Dimension(d) => single(0, d)?,
                    Component::Tiling(t) => {
                        let [x, y] = t.dimensions() else { unreachable!("tilings have two dimensions") };
                        t.curve().index(&[single(0, x)?, single(1, y)?])?
                    }
                    Component::Extremes(e) => with_list(sub.len(), |levels| {
                        for (j, (level, d)) in levels.iter_mut().zip(e.dimensions()).enumerate() {
                            *level = single(j, d)?;
                        }
                        e.curve().index(levels)
                    })?,
                    Component::Curve(child) => child.encode(sub)?,
                    Component::Extent(e) => e.curve().index(sub)?,
                };
            }
            self.index_slots(slots)
        })
    }

    pub(crate) fn index_slots(&self, slots: &[u64]) -> Result<u64> {
        match &self.kind {
            Kind::Combinator { raw: Some(raw), .. } => raw.index(slots),
            Kind::Combinator { raw: None, schedule } => Ok(runs::index(self, *schedule, slots)),
            Kind::Transform { curve, .. } | Kind::Opaque { curve } => curve.index(slots),
        }
    }

    /// The ordinal of each component at `index`, into `slots`.
    pub(crate) fn invert_slots(&self, index: u64, slots: &mut [u64]) -> Result<()> {
        match &self.kind {
            Kind::Combinator { raw: Some(raw), .. } => raw.invert_into(index, slots),
            Kind::Combinator { raw: None, schedule } => {
                runs::invert(self, *schedule, index, slots);
                Ok(())
            }
            Kind::Transform { curve, .. } | Kind::Opaque { curve } => curve.invert_into(index, slots),
        }
    }

    /// The ordinal bounds of each leaf at `index`, into `out`.
    fn decode(&self, root_index: u64, index: u64, points: bool, out: &mut [(u64, u64)]) -> Result<()> {
        with_list(self.components.len(), |slots| {
            self.invert_slots(index, slots)?;
            let mut cursor = 0;
            for (c, &ordinal) in self.components.iter().zip(&*slots) {
                if u128::from(ordinal) >= c.cardinality() {
                    return Err(SfcError::DeadCell(root_index));
                }
                let first = cursor;
                cursor += c.leaf_count();
                let sub = &mut out[first..cursor];
                match c {
                    Component::Dimension(_) => sub[0] = (ordinal, ordinal),
                    Component::Curve(child) => child.decode(root_index, ordinal, points, sub)?,
                    Component::Tiling(t) => {
                        let held = if points {
                            t.curve().point(ordinal)?.map(|p| p.map(|v| (v, v)))
                        } else {
                            t.curve().bounds(ordinal)?
                        };
                        sub.copy_from_slice(&held.ok_or(SfcError::DeadCell(root_index))?);
                    }
                    Component::Extremes(e) => {
                        let rows = e.curve().standing(ordinal)?;
                        if points {
                            sub.iter_mut().zip(e.curve().row_of(rows)).for_each(|(b, v)| *b = (v, v));
                        } else {
                            sub.iter_mut().zip(e.curve().region(rows)).for_each(|(b, levels)| *b = levels);
                        }
                    }
                    Component::Extent(e) => e.curve().enlarged_into(ordinal, sub)?,
                }
            }
            Ok(())
        })
    }
}

impl fmt::Debug for ComposedCurve {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ComposedCurve")
            .field("family", &self.family())
            .field("size", &self.size)
            .field("components", &self.components)
            .field("planner", &self.planner)
            .finish()
    }
}

/// Full padded region of a transform's slots.
pub(crate) fn padded_region(curve: &dyn Curve) -> Vec<(u64, u64)> {
    curve.cardinalities().iter().map(|&c| (0, (c - 1) as u64)).collect()
}

/// An error if one of a component's dimensions is from a [`compat`](crate::compat)
/// curve: its ordinals may fall as values rise.
fn refuse_sfcurve(dims: &[Dimension], what: &str) -> Result<()> {
    match dims.iter().find(|d| d.is_sfcurve()) {
        Some(d) => Err(SfcError::Composition(format!("{what} cannot take '{}' from an SFCurve-compatible curve", d.name()))),
        None => Ok(()),
    }
}

/// The radix in which a built-in family's tree splits each slot.
fn family_radix(family: CurveFamily) -> Option<u128> {
    match family {
        CurveFamily::ZOrder | CurveFamily::RowMajor | CurveFamily::CompactHilbert => Some(2),
        CurveFamily::Peano => Some(3),
        CurveFamily::Custom => None,
    }
}

/// Whether `n` is a power of `radix` (1 counts).
pub(crate) fn is_power_of(mut n: u128, radix: u128) -> bool {
    while n > 1 && n % radix == 0 {
        n /= radix;
    }
    n == 1
}

/// Smallest `k` with `radix^k >= n`.
fn log_ceil(n: u128, radix: u128) -> u32 {
    let (mut k, mut p) = (0, 1u128);
    while p < n {
        p *= radix;
        k += 1;
    }
    k
}

#[cfg(test)]
mod tests;
