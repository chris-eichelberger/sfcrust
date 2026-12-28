//! XZ-ordering (Böhm, Klump and Kriegel, 1999): a curve over boxes rather
//! than points.
//!
//! The space is divided by a tree of `resolution` levels that halves every
//! dimension at once: a quadtree in 2-D, an octree in 3-D, and `2^d` children
//! per cell in `d` dimensions. Each element is a cell enlarged to twice its
//! side toward the upper corner, so enlarged elements of one level overlap. A
//! box is stored in the deepest element whose cell holds its lower corner and
//! whose enlargement holds the whole box. Elements are numbered in preorder: an element, then
//! the subtrees of its children in Z order, the first dimension most
//! significant.
//!
//! [`XzCurve`] works on ordinal boxes over `2^resolution` cells per
//! dimension. [`XZ2`] and [`XZ3`] map user-space boxes onto it, with
//! SFCurve-style signatures. An [`Extent`](crate::compose::Extent) in a
//! composition does so for up to [`XzCurve::MAX_DIMS`] dimensions.

use crate::curve::OrdinalBox;
use crate::dimension::Dimension;
use crate::engine::{refine_and_select, Cell, Plan, Refine};
use crate::error::{Result, SfcError};
use crate::range::{Containment, IndexRange, RangeComputeHints};
use crate::tree::{IndexTree, Node, Region};

/// How stored boxes must relate to a query window.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Predicate {
    /// The box shares at least one cell with the window.
    #[default]
    Intersects,
    /// The box lies inside the window.
    Within,
}

/// An XZ curve over `dims` dimensions of `2^resolution` cells each.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct XzCurve {
    dims: usize,
    resolution: u32,
    /// `subtree[m]`: elements in a complete subtree of `m` levels.
    subtree: Vec<u128>,
}

/// Flag in a node's state marking an element without its subtree.
const SELF: u64 = 1 << 32;

impl XzCurve {
    /// Most dimensions supported. The index would have room for more, but a
    /// planner's step into an element looks at `2^dims` children.
    pub const MAX_DIMS: usize = 8;

    /// Creates a curve. The element count, `(2^(d(g+1)) - 1) / (2^d - 1)`,
    /// must fit in 64 bits.
    pub fn new(dims: usize, resolution: u32) -> Result<Self> {
        let fanout = 1u128 << dims.min(Self::MAX_DIMS);
        let mut subtree = vec![0u128];
        for _ in 0..=resolution.min(64) {
            let last = *subtree.last().expect("non-empty");
            subtree.push(last.saturating_mul(fanout).saturating_add(1));
        }
        let size = subtree.last().copied().unwrap_or(0);
        if !(1..=Self::MAX_DIMS).contains(&dims) || resolution == 0 || resolution > 63 || size > 1u128 << 64 {
            return Err(SfcError::InvalidPrecision(format!(
                "an XZ curve needs 1 to {} dimensions and a resolution whose element count fits in 64 bits; got {dims} x {resolution}",
                Self::MAX_DIMS
            )));
        }
        Ok(Self { dims, resolution, subtree })
    }

    /// Number of dimensions.
    pub fn dims(&self) -> usize {
        self.dims
    }

    /// Tree levels below the root.
    pub fn resolution(&self) -> u32 {
        self.resolution
    }

    /// Cells per dimension at the finest level.
    pub fn cells(&self) -> u64 {
        1 << self.resolution
    }

    /// Number of index values (elements).
    pub fn size(&self) -> u128 {
        self.subtree[self.resolution as usize + 1]
    }

    /// Elements in the subtree of an element at `level`, itself included.
    pub(crate) fn elements_from(&self, level: u32) -> u128 {
        self.subtree[(self.resolution - level) as usize + 1]
    }

    fn fanout(&self) -> u64 {
        1 << self.dims
    }

    fn check_box(&self, extent: &[(u64, u64)]) -> Result<()> {
        if extent.len() != self.dims {
            return Err(SfcError::DimensionMismatch { expected: self.dims, actual: extent.len() });
        }
        for (dim, &(lo, hi)) in extent.iter().enumerate() {
            if lo > hi {
                return Err(SfcError::InvalidQuery(format!("dimension {dim}: lower {lo} exceeds upper {hi}")));
            }
            if hi >= self.cells() {
                return Err(SfcError::OrdinalOutOfRange { dim, value: hi, max: self.cells() - 1 });
            }
        }
        Ok(())
    }

    /// The level that stores a box: the deepest whose enlarged element holds it.
    pub fn level(&self, extent: &[(u64, u64)]) -> Result<u32> {
        self.check_box(extent)?;
        let g = self.resolution;
        let fits = |k: u32| {
            let shift = g - k;
            extent.iter().all(|&(lo, hi)| u128::from(hi) < (u128::from(lo >> shift) + 2) << shift)
        };
        Ok((0..=g).rev().find(|&k| fits(k)).expect("level 0 holds every box"))
    }

    /// The index of the element storing a box of cell ordinals, inclusive.
    pub fn index(&self, extent: &[(u64, u64)]) -> Result<u64> {
        let level = self.level(extent)?;
        let g = self.resolution;
        let mut code = 0u128;
        for i in 0..level {
            let quadrant = extent
                .iter()
                .fold(0u128, |q, &(lo, _)| (q << 1) | u128::from((lo >> (g - i - 1)) & 1));
            code += 1 + quadrant * self.subtree[(g - i) as usize];
        }
        Ok(code as u64)
    }

    /// The bits of a node's second state word that hold dimension `j`'s cell
    /// start here. Each dimension takes `resolution` bits, and all of them fit:
    /// there are `2^(dims * resolution)` elements on the last level alone, and
    /// the count of all elements fits in 64 bits.
    fn field(&self, j: usize) -> u32 {
        j as u32 * self.resolution
    }

    /// The element at `index`: its level and its cell at that level.
    pub fn element(&self, index: u64) -> Result<(u32, Vec<u64>)> {
        let (level, cell) = self.locate(index)?;
        Ok((level, cell[..self.dims].to_vec()))
    }

    /// [`element`](Self::element), with a cell of more dimensions than needed.
    fn locate(&self, index: u64) -> Result<(u32, [u64; Self::MAX_DIMS])> {
        if u128::from(index) >= self.size() {
            return Err(SfcError::IndexOutOfRange { index, max: (self.size() - 1) as u64 });
        }
        let mut rest = u128::from(index);
        let mut cell = [0; Self::MAX_DIMS];
        let mut level = 0;
        while rest > 0 {
            rest -= 1;
            let below = self.subtree[(self.resolution - level) as usize];
            let quadrant = (rest / below) as u64;
            rest %= below;
            for (j, c) in cell[..self.dims].iter_mut().enumerate() {
                *c = (*c << 1) | ((quadrant >> (self.dims - 1 - j)) & 1);
            }
            level += 1;
        }
        Ok((level, cell))
    }

    /// The cells that an element of `level` spans in one dimension, enlarged.
    fn enlarged(&self, level: u32, cell: u64) -> (u64, u64) {
        let shift = self.resolution - level;
        (cell << shift, ((u128::from(cell) + 2) << shift).min(u128::from(self.cells())) as u64 - 1)
    }

    /// The enlarged element at `index`, into `extent`.
    pub(crate) fn enlarged_into(&self, index: u64, extent: &mut [(u64, u64)]) -> Result<()> {
        let (level, cell) = self.locate(index)?;
        extent.iter_mut().zip(cell).for_each(|(span, c)| *span = self.enlarged(level, c));
        Ok(())
    }

    /// Where boxes stored at `index` can lie: their lower corners' cell and
    /// the enlarged element.
    pub fn bounds(&self, index: u64) -> Result<Region> {
        let (level, cell) = self.element(index)?;
        Ok(self.region_of(level, &cell))
    }

    fn region_of(&self, level: u32, cell: &[u64]) -> Region {
        let shift = self.resolution - level;
        let anchor = cell.iter().map(|&c| (c << shift, ((c + 1) << shift) - 1)).collect();
        let extent = cell.iter().map(|&c| self.enlarged(level, c)).collect();
        Region::Bound { anchor, extent }
    }

    /// A node's level, whether it is an element without its subtree, and its
    /// cell, with more dimensions than needed.
    fn node_cell(&self, node: &Node) -> (u32, bool, [u64; Self::MAX_DIMS]) {
        let mut cell = [0; Self::MAX_DIMS];
        for (j, c) in cell[..self.dims].iter_mut().enumerate() {
            *c = (node.state[1] >> self.field(j)) & (self.cells() - 1);
        }
        ((node.state[0] & 0xff) as u32, node.state[0] & SELF != 0, cell)
    }

    /// Lower and upper bounds on the elements of `node` that can hold a
    /// matching box. An element counts as possibly matching unless no box it
    /// can store satisfies `predicate` against `outer`, the cells meeting the
    /// query, and as surely matching when every such box satisfies it against
    /// `inner`, the cells wholly inside the query (`None` if there are none).
    pub(crate) fn node_counts(
        &self,
        node: &Node,
        outer: &[(u64, u64)],
        inner: Option<&[(u64, u64)]>,
        predicate: Predicate,
    ) -> (u128, u128) {
        let (level, alone, cell) = self.node_cell(node);
        let cell = &cell[..self.dims];
        let deepest = if alone { level } else { self.resolution };
        let (mut lower, mut upper) = (0u128, 0u128);
        for k in level..=deepest {
            let spans = cell.iter().map(|&c| (u128::from(c) << (k - level), ((u128::from(c) + 1) << (k - level)) - 1));
            let mut up_k = 1u128;
            for (span, &w) in spans.clone().zip(outer) {
                up_k *= self.count(k, span, w, predicate, false);
                if up_k == 0 {
                    break;
                }
            }
            if up_k == 0 {
                continue;
            }
            upper += up_k;
            if let Some(inner) = inner {
                lower += spans.zip(inner).fold(1u128, |acc, (span, &w)| match acc {
                    0 => 0,
                    _ => acc * self.count(k, span, w, predicate, true),
                });
            }
        }
        (lower, upper)
    }

    /// For one dimension at level `k`: of the cells `span`, how many may hold
    /// a matching box (`surely` false) or hold only matching boxes (true).
    fn count(&self, k: u32, span: (u128, u128), window: (u64, u64), predicate: Predicate, surely: bool) -> u128 {
        let s = 1i128 << (self.resolution - k);
        let (wl, wh) = (i128::from(window.0), i128::from(window.1));
        let ceil = |x: i128| (x + s - 1).div_euclid(s);
        let floor = |x: i128| x.div_euclid(s);
        let (lb, ub) = match (predicate, surely) {
            // A box may intersect when its cell starts at or below the
            // window's top and its enlargement reaches the window's bottom;
            // it surely does when its cell lies inside the window.
            (Predicate::Intersects, false) => (ceil(wl + 1) - 2, floor(wh)),
            (Predicate::Intersects, true) => (ceil(wl), floor(wh + 1) - 1),
            // A box may be within when its cell meets the window; it surely
            // is when its enlargement lies inside the window.
            (Predicate::Within, false) => (ceil(wl + 1) - 1, floor(wh)),
            (Predicate::Within, true) => {
                let at_top = window.1 == self.cells() - 1;
                (ceil(wl), if at_top { i128::MAX } else { floor(wh + 1) - 2 })
            }
        };
        let (a, b) = (lb.max(span.0 as i128), ub.min(span.1 as i128));
        if a <= b {
            (b - a + 1) as u128
        } else {
            0
        }
    }

    /// Plans a window of cell ordinals.
    pub fn plan(&self, window: &OrdinalBox, predicate: Predicate, hints: &RangeComputeHints) -> Result<Plan> {
        let cards = vec![u128::from(self.cells()); self.dims];
        let Some(window) = window.clamp_to_cards(&cards)? else {
            return Ok(Plan::default());
        };
        let window: Vec<(u64, u64)> = window.lo().iter().copied().zip(window.hi().iter().copied()).collect();
        self.plan_cells(&window, Some(&window), predicate, hints)
    }

    /// Plans with separate windows for possible and sure matches.
    fn plan_cells(
        &self,
        outer: &[(u64, u64)],
        inner: Option<&[(u64, u64)]>,
        predicate: Predicate,
        hints: &RangeComputeHints,
    ) -> Result<Plan> {
        let refine = XzRefine { curve: self, outer: outer.to_vec(), inner: inner.map(<[_]>::to_vec), predicate };
        let root = refine.root()?;
        refine_and_select(&refine, hints, root.upper)
    }

    /// A skip-scan [`Matcher`](crate::Matcher) for a window of cell ordinals:
    /// the next element at or after a given index that may store a box
    /// satisfying `predicate`.
    pub fn matcher(&self, window: &OrdinalBox, predicate: Predicate) -> Result<crate::Matcher<'_>> {
        let cards = vec![u128::from(self.cells()); self.dims];
        let Some(window) = window.clamp_to_cards(&cards)? else {
            return Ok(crate::Matcher::none());
        };
        let outer: Vec<(u64, u64)> = window.lo().iter().copied().zip(window.hi().iter().copied()).collect();
        Ok(crate::Matcher::new(XzRefine { curve: self, inner: Some(outer.clone()), outer, predicate }))
    }

    /// Index ranges holding every stored box that can satisfy `predicate`
    /// against `window`.
    pub fn ranges(&self, window: &OrdinalBox, predicate: Predicate, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        Ok(self.plan(window, predicate, hints)?.ranges)
    }
}

impl IndexTree for XzCurve {
    fn size(&self) -> u128 {
        XzCurve::size(self)
    }

    /// State: `[level | SELF flag, cell, 0, 0]`, where the cell's ordinals
    /// share a word, `resolution` bits each. A node is an element's subtree, or
    /// the element alone.
    fn root(&self) -> Node {
        Node { lo: 0, hi: (XzCurve::size(self) - 1) as u64, state: [0; 4] }
    }

    fn children(&self, node: &Node, out: &mut Vec<Node>) {
        let (level, alone, _) = self.node_cell(node);
        if alone || level == self.resolution {
            return;
        }
        let mut state = node.state;
        state[0] |= SELF;
        out.push(Node { lo: node.lo, hi: node.lo, state });
        let below = self.subtree[(self.resolution - level) as usize];
        for q in 0..self.fanout() {
            // Doubles every ordinal at once. None leaves its bits, since this
            // level is above the last.
            let cell = (0..self.dims).fold(node.state[1] << 1, |cell, j| {
                cell | ((q >> (self.dims - 1 - j)) & 1) << self.field(j)
            });
            let state = [u64::from(level + 1), cell, 0, 0];
            let lo = u128::from(node.lo) + 1 + u128::from(q) * below;
            out.push(Node { lo: lo as u64, hi: (lo + below - 1) as u64, state });
        }
    }

    fn region(&self, node: &Node) -> Region {
        let (level, _, cell) = self.node_cell(node);
        self.region_of(level, &cell[..self.dims])
    }
}

struct XzRefine<'a> {
    curve: &'a XzCurve,
    outer: Vec<(u64, u64)>,
    inner: Option<Vec<(u64, u64)>>,
    predicate: Predicate,
}

impl XzRefine<'_> {
    fn cell(&self, node: Node, depth: u32) -> Cell<Node> {
        let (lower, upper) = self.curve.node_counts(&node, &self.outer, self.inner.as_deref(), self.predicate);
        Cell { lo: node.lo, hi: node.hi, valid: node.len(), lower, upper, depth, state: node }
    }
}

impl Refine for XzRefine<'_> {
    type State = Node;
    type Mark = ();

    fn root(&self) -> Result<Cell<Node>> {
        Ok(self.cell(IndexTree::root(self.curve), 0))
    }

    fn split(&self, _: u64, depth: u32, node: &Node, child: &mut impl FnMut(Cell<Node>)) -> Result<()> {
        let mut nodes = Vec::new();
        self.curve.children(node, &mut nodes);
        nodes.into_iter().for_each(|n| child(self.cell(n, depth + 1)));
        Ok(())
    }

    fn mark(&self) {}
}

/// An XZ curve over named user-space dimensions.
#[derive(Clone, Debug)]
struct UserXz {
    curve: XzCurve,
    dims: Vec<Dimension>,
}

impl UserXz {
    fn new(resolution: u32, bounds: &[(&str, (f64, f64))]) -> Result<Self> {
        let curve = XzCurve::new(bounds.len(), resolution)?;
        if resolution > 52 {
            return Err(SfcError::InvalidPrecision(format!("user-space XZ resolution is at most 52; got {resolution}")));
        }
        let dims = bounds
            .iter()
            .map(|&(name, (min, max))| Dimension::new(name, min, max, resolution))
            .collect::<Result<_>>()?;
        Ok(Self { curve, dims })
    }

    fn cells(&self, extent: &[(f64, f64)], lenient: bool) -> Result<Vec<(u64, u64)>> {
        self.dims
            .iter()
            .zip(extent)
            .map(|(d, &(lo, hi))| {
                if lo.is_nan() || hi.is_nan() || lo > hi {
                    return Err(SfcError::InvalidQuery(format!("{}: invalid extent [{lo}, {hi}]", d.name())));
                }
                Ok(match lenient {
                    true => (d.ordinal_lenient(lo), d.ordinal_lenient(hi)),
                    false => (d.ordinal(lo)?, d.ordinal(hi)?),
                })
            })
            .collect()
    }

    fn index(&self, extent: &[(f64, f64)], lenient: bool) -> Result<u64> {
        self.curve.index(&self.cells(extent, lenient)?)
    }

    fn ranges(&self, windows: &[Vec<(f64, f64)>], predicate: Predicate, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        let mut all = Vec::new();
        'windows: for window in windows {
            let (mut outer, mut inner) = (Vec::with_capacity(window.len()), Some(Vec::with_capacity(window.len())));
            for (d, &(lo, hi)) in self.dims.iter().zip(window) {
                let Some(iv) = d.ordinal_interval(lo, hi)? else { continue 'windows };
                outer.push(iv);
                let whole = match hints.containment {
                    Containment::UserSpace => d.certain_interval(lo, hi)?,
                    Containment::Ordinal => Some(iv),
                };
                inner = inner.zip(whole).map(|(mut v, w)| {
                    v.push(w);
                    v
                });
            }
            all.push(self.curve.plan_cells(&outer, inner.as_deref(), predicate, hints)?);
        }
        Ok(crate::engine::merge_plans(all, hints, None).ranges)
    }
}

macro_rules! user_xz {
    ($(#[$doc:meta])* $name:ident, [$($dim:ident),+], [$($lo:ident),+], [$($hi:ident),+]) => {
        $(#[$doc])*
        #[derive(Clone, Debug)]
        pub struct $name(UserXz);

        impl $name {
            /// Creates the curve with `g` levels over the given bounds.
            pub fn new(g: u32, $($dim: (f64, f64)),+) -> Result<Self> {
                UserXz::new(g, &[$((stringify!($dim), $dim)),+]).map(Self)
            }

            /// The ordinal curve beneath.
            pub fn curve(&self) -> &XzCurve {
                &self.0.curve
            }

            /// The user-space dimensions.
            pub fn dimensions(&self) -> &[Dimension] {
                &self.0.dims
            }

            /// Index of a box; errors if it leaves the bounds.
            #[allow(clippy::too_many_arguments)]
            pub fn index(&self, $($lo: f64,)+ $($hi: f64),+) -> Result<u64> {
                self.0.index(&[$(($lo, $hi)),+], false)
            }

            /// Index of a box, clamping it to the bounds.
            #[allow(clippy::too_many_arguments)]
            pub fn index_lenient(&self, $($lo: f64,)+ $($hi: f64),+) -> Result<u64> {
                self.0.index(&[$(($lo, $hi)),+], true)
            }

            /// Ranges covering every box that intersects any of the windows,
            /// each given as lower corner then upper corner.
            pub fn ranges(&self, windows: &[[f64; 2 * user_xz!(@count $($dim)+)]], max_ranges: Option<usize>) -> Result<Vec<IndexRange>> {
                let hints = RangeComputeHints { max_ranges, ..RangeComputeHints::default() };
                self.ranges_with(windows, Predicate::Intersects, &hints)
            }

            /// Ranges for windows under a predicate and hints.
            pub fn ranges_with(
                &self,
                windows: &[[f64; 2 * user_xz!(@count $($dim)+)]],
                predicate: Predicate,
                hints: &RangeComputeHints,
            ) -> Result<Vec<IndexRange>> {
                const D: usize = user_xz!(@count $($dim)+);
                let windows: Vec<Vec<(f64, f64)>> =
                    windows.iter().map(|w| (0..D).map(|j| (w[j], w[D + j])).collect()).collect();
                self.0.ranges(&windows, predicate, hints)
            }
        }
    };
    (@count $($x:ident)+) => { 0 $(+ { let _ = stringify!($x); 1 })+ };
}

user_xz!(
    /// XZ-ordering over two dimensions, after GeoMesa's `XZ2SFC`.
    XZ2, [x, y], [xmin, ymin], [xmax, ymax]
);
user_xz!(
    /// XZ-ordering over three dimensions, after GeoMesa's `XZ3SFC`.
    XZ3, [x, y, z], [xmin, ymin, zmin], [xmax, ymax, zmax]
);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::SplitMix64;

    /// Every box of cell ordinals in a `dims`-D grid of `n` cells per side.
    fn all_boxes(dims: usize, n: u64) -> Vec<Vec<(u64, u64)>> {
        let intervals: Vec<(u64, u64)> = (0..n).flat_map(|a| (a..n).map(move |b| (a, b))).collect();
        (0..dims).fold(vec![Vec::new()], |acc, _| {
            acc.into_iter()
                .flat_map(|b| intervals.iter().map(move |&iv| [b.clone(), vec![iv]].concat()))
                .collect()
        })
    }

    fn satisfies(b: &[(u64, u64)], w: &[(u64, u64)], predicate: Predicate) -> bool {
        b.iter().zip(w).all(|(&(lo, hi), &(wl, wh))| match predicate {
            Predicate::Intersects => lo <= wh && hi >= wl,
            Predicate::Within => wl <= lo && hi <= wh,
        })
    }

    fn random_window(rng: &mut SplitMix64, dims: usize, n: u64) -> Vec<(u64, u64)> {
        (0..dims)
            .map(|_| {
                let (a, b) = (rng.below(n), rng.below(n));
                (a.min(b), a.max(b))
            })
            .collect()
    }

    #[test]
    fn construction_limits() {
        assert!(XzCurve::new(0, 4).is_err());
        assert!(XzCurve::new(XzCurve::MAX_DIMS + 1, 1).is_err());
        assert!(XzCurve::new(2, 0).is_err());
        assert!(XzCurve::new(2, 31).is_ok());
        assert!(XzCurve::new(2, 32).is_err());
        assert!(XzCurve::new(3, 21).is_ok());
        assert!(XzCurve::new(3, 22).is_err());
        assert!(XzCurve::new(1, 63).is_ok());
        for (dims, most) in [(4, 15), (5, 12), (6, 10), (7, 9), (8, 7)] {
            assert!(XzCurve::new(dims, most).is_ok());
            assert!(XzCurve::new(dims, most + 1).is_err());
        }
        assert_eq!(XzCurve::new(2, 3).unwrap().size(), 1 + 4 + 16 + 64);
    }

    #[test]
    fn preorder_codes_match_geomesa_layout() {
        // Level-1 subtrees of a 2-level 2-D curve hold 1 + 4 elements each.
        // The root element is never used: the first level-1 element's
        // enlargement already covers the whole space.
        let c = XzCurve::new(2, 2).unwrap();
        assert_eq!(c.index(&[(0, 3), (0, 3)]).unwrap(), 1);
        assert_eq!(c.index(&[(0, 0), (0, 0)]).unwrap(), 2);
        assert_eq!(c.index(&[(2, 2), (0, 0)]).unwrap(), 1 + 2 * 5 + 1);
        assert_eq!(c.index(&[(3, 3), (3, 3)]).unwrap(), 1 + 3 * 5 + 1 + 3);
        // Too wide for a level-1 element anchored at cell 1: stays at the root.
        assert_eq!(c.level(&[(1, 3), (0, 0)]).unwrap(), 1);
        assert_eq!(c.level(&[(1, 2), (0, 0)]).unwrap(), 2);
        assert_eq!(c.level(&[(0, 2), (0, 0)]).unwrap(), 1);
    }

    #[test]
    fn stored_boxes_lie_in_their_elements_bounds() {
        for (dims, g) in [(1, 4), (2, 3), (3, 2), (4, 2), (5, 1), (8, 1)] {
            let c = XzCurve::new(dims, g).unwrap();
            for b in all_boxes(dims, c.cells()) {
                let index = c.index(&b).unwrap();
                let (level, cell) = c.element(index).unwrap();
                assert_eq!(level, c.level(&b).unwrap());
                let Region::Bound { anchor, extent } = c.bounds(index).unwrap() else { panic!() };
                for (j, &(lo, hi)) in b.iter().enumerate() {
                    assert!(anchor[j].0 <= lo && lo <= anchor[j].1, "{b:?} anchor");
                    assert!(extent[j].0 <= lo && hi <= extent[j].1, "{b:?} extent");
                    assert!(extent[j].1 < c.cells(), "{b:?} reaches past the last cell");
                    assert_eq!(anchor[j].0 >> (g - level), cell[j]);
                }
                // Deepest: the next level's element cannot hold it.
                if level < g {
                    let shift = g - level - 1;
                    assert!(b.iter().any(|&(lo, hi)| u128::from(hi) >= (u128::from(lo >> shift) + 2) << shift));
                }
            }
        }
    }

    #[test]
    fn tree_partitions_runs_and_regions_nest() {
        for (dims, g) in [(1, 5), (2, 3), (3, 2), (4, 2), (5, 2), (8, 1)] {
            let c = XzCurve::new(dims, g).unwrap();
            let mut stack = vec![IndexTree::root(&c)];
            let mut kids = Vec::new();
            let mut leaves = 0u128;
            while let Some(node) = stack.pop() {
                // The first element of every run is the one the node stands for.
                assert_eq!(c.region(&node), c.bounds(node.lo).unwrap());
                kids.clear();
                c.children(&node, &mut kids);
                if kids.is_empty() {
                    assert!(node.is_leaf());
                    leaves += 1;
                    continue;
                }
                assert_eq!(kids.first().unwrap().lo, node.lo);
                assert_eq!(kids.last().unwrap().hi, node.hi);
                assert!(kids.windows(2).all(|w| w[0].hi + 1 == w[1].lo));
                let Region::Bound { extent: outer, .. } = c.region(&node) else { panic!() };
                for k in &kids {
                    let Region::Bound { extent: inner, .. } = c.region(k) else { panic!() };
                    assert!(inner.iter().zip(&outer).all(|(i, o)| o.0 <= i.0 && i.1 <= o.1));
                }
                stack.extend(kids.iter().copied());
            }
            assert_eq!(leaves, c.size());
        }
    }

    #[test]
    fn descents_at_the_highest_resolutions_reach_every_kind_of_cell() {
        // Here the cells take up to all 63 bits that a node has for them.
        let mut rng = SplitMix64::new(78);
        for (dims, g) in [(1, 63), (2, 31), (3, 21), (4, 15), (5, 12), (6, 10), (7, 9), (8, 7)] {
            let c = XzCurve::new(dims, g).unwrap();
            let top = c.cells() - 1;
            let mut cells: Vec<Vec<u64>> = vec![vec![0; dims], vec![top; dims]];
            // One dimension at an end and the others at the opposite one.
            for j in 0..dims {
                cells.push((0..dims).map(|i| if i == j { top } else { 0 }).collect());
                cells.push((0..dims).map(|i| if i == j { 0 } else { top }).collect());
            }
            cells.extend((0..50).map(|_| (0..dims).map(|_| rng.below(top + 1)).collect()));
            let mut kids = Vec::new();
            for cell in cells {
                let point: Vec<(u64, u64)> = cell.iter().map(|&v| (v, v)).collect();
                let index = c.index(&point).unwrap();
                assert_eq!(c.element(index).unwrap(), (g, cell.clone()));
                let mut node = IndexTree::root(&c);
                while !node.is_leaf() {
                    kids.clear();
                    c.children(&node, &mut kids);
                    node = *kids.iter().find(|k| k.contains(index)).unwrap();
                    assert_eq!(c.region(&node), c.bounds(node.lo).unwrap());
                }
                let Region::Bound { anchor, .. } = c.region(&node) else { panic!() };
                assert_eq!(anchor, point);
                let q = OrdinalBox::from_bounds(&point).unwrap();
                let hints = RangeComputeHints::default().with_max_ranges(20);
                let ranges = c.ranges(&q, Predicate::Within, &hints).unwrap();
                assert!(ranges.iter().any(|r| r.contains(index)));
                assert_eq!(c.matcher(&q, Predicate::Within).unwrap().next(index).unwrap(), Some(index));
            }
        }
    }

    #[test]
    fn node_counts_match_per_element_conditions() {
        let mut rng = SplitMix64::new(77);
        for (dims, g) in [(1, 5), (2, 3), (3, 2), (4, 2), (5, 1), (8, 1)] {
            let c = XzCurve::new(dims, g).unwrap();
            let boxes = all_boxes(dims, c.cells());
            let mut by_code = vec![Vec::new(); c.size() as usize];
            for b in &boxes {
                by_code[c.index(b).unwrap() as usize].push(b.clone());
            }
            for _ in 0..20 {
                let w = random_window(&mut rng, dims, c.cells());
                for predicate in [Predicate::Intersects, Predicate::Within] {
                    let mut stack = vec![IndexTree::root(&c)];
                    let mut kids = Vec::new();
                    while let Some(node) = stack.pop() {
                        let (lower, upper) = c.node_counts(&node, &w, Some(&w), predicate);
                        let codes = &by_code[node.lo as usize..=node.hi as usize];
                        let some = codes.iter().filter(|bs| bs.iter().any(|b| satisfies(b, &w, predicate))).count();
                        // Empty (dead) elements satisfy any "every box" test.
                        let all = codes.iter().filter(|bs| bs.iter().all(|b| satisfies(b, &w, predicate))).count();
                        assert!(some as u128 <= upper, "{predicate:?} upper too small");
                        assert!(lower <= all as u128, "{predicate:?} lower unsound");
                        assert!(lower <= upper);
                        kids.clear();
                        c.children(&node, &mut kids);
                        stack.extend(kids.iter().copied());
                    }
                }
            }
        }
    }

    #[test]
    fn plans_lose_no_match_and_contained_ranges_are_exact() {
        let mut rng = SplitMix64::new(5);
        for (dims, g) in [(1, 5), (2, 3), (3, 2), (4, 2), (5, 1), (8, 1)] {
            let c = XzCurve::new(dims, g).unwrap();
            let boxes = all_boxes(dims, c.cells());
            let codes: Vec<u64> = boxes.iter().map(|b| c.index(b).unwrap()).collect();
            for trial in 0..40 {
                let w = random_window(&mut rng, dims, c.cells());
                let q = OrdinalBox::from_bounds(&w).unwrap();
                for predicate in [Predicate::Intersects, Predicate::Within] {
                    let hints = match trial % 3 {
                        0 => RangeComputeHints::unbounded(),
                        1 => RangeComputeHints::default().with_max_ranges(3),
                        _ => RangeComputeHints::default().with_max_ranges(1),
                    };
                    let ranges = c.ranges(&q, predicate, &hints).unwrap();
                    if let Some(m) = hints.max_ranges {
                        assert!(ranges.len() <= m);
                    }
                    let find = |code: u64| ranges.iter().find(|r| r.lower <= code && code <= r.upper);
                    for (b, &code) in boxes.iter().zip(&codes) {
                        let hit = satisfies(b, &w, predicate);
                        match find(code) {
                            None => assert!(!hit, "{predicate:?}: lost {b:?} in window {w:?}"),
                            Some(r) if r.contained => assert!(hit, "{predicate:?}: {b:?} marked contained in {w:?}"),
                            Some(_) => {}
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn unbounded_plans_skip_elements_that_cannot_match() {
        let c = XzCurve::new(2, 4).unwrap();
        let w = vec![(3, 6), (9, 12)];
        let q = OrdinalBox::from_bounds(&w).unwrap();
        let ranges = c.ranges(&q, Predicate::Intersects, &RangeComputeHints::unbounded()).unwrap();
        let scanned: u128 = ranges.iter().map(IndexRange::cells).sum();
        let plan = c.plan(&q, Predicate::Intersects, &RangeComputeHints::unbounded()).unwrap();
        assert_eq!(scanned, plan.stats.matched);
        assert!(scanned * 6 < c.size(), "scanned {scanned} of {}", c.size());
    }

    #[test]
    fn user_space_xz2_and_xz3() {
        let xz = XZ2::new(12, (-180.0, 180.0), (-90.0, 90.0)).unwrap();
        let small = xz.index(10.0, 10.0, 10.1, 10.1).unwrap();
        let big = xz.index(-170.0, -80.0, 170.0, 80.0).unwrap();
        assert_eq!(big, 1);
        assert!(small > 1);
        assert!(xz.index(10.0, 10.0, 200.0, 10.0).is_err());
        assert_eq!(xz.index_lenient(-200.0, -100.0, 200.0, 100.0).unwrap(), 1);
        assert!(xz.index(11.0, 10.0, 10.0, 10.0).is_err());
        let ranges = xz.ranges(&[[9.0, 9.0, 11.0, 11.0]], Some(50)).unwrap();
        assert!(ranges.len() <= 50);
        assert!(ranges.iter().any(|r| r.lower <= small && small <= r.upper));
        assert!(ranges.iter().any(|r| r.lower <= big && big <= r.upper));
        let two = xz.ranges(&[[9.0, 9.0, 11.0, 11.0], [100.0, -50.0, 101.0, -49.0]], None).unwrap();
        let far = xz.index(100.5, -49.5, 100.6, -49.4).unwrap();
        assert!(two.iter().any(|r| r.lower <= far && far <= r.upper));
        assert!(two.windows(2).all(|p| p[0].upper < p[1].lower));

        let xz3 = XZ3::new(8, (-180.0, 180.0), (-90.0, 90.0), (0.0, 604_800.0)).unwrap();
        let track = xz3.index(1.0, 1.0, 3600.0, 1.5, 1.2, 7200.0).unwrap();
        let ranges = xz3.ranges(&[[0.0, 0.0, 0.0, 2.0, 2.0, 10_000.0]], Some(100)).unwrap();
        assert!(ranges.iter().any(|r| r.lower <= track && track <= r.upper));
        let within = xz3
            .ranges_with(&[[0.0, 0.0, 0.0, 2.0, 2.0, 10_000.0]], Predicate::Within, &RangeComputeHints::default())
            .unwrap();
        assert!(within.iter().any(|r| r.lower <= track && track <= r.upper));
    }
}
