//! Curves over non-rectangular tiles: hexagons, dragons and triangles.
//!
//! Each system is a *substitution*: a tile of level `m` in some orientation
//! splits into tiles of level `m - 1`, at offsets and in orientations given
//! by a small table. The index of a cell is its path through the
//! substitution, so every tile is one contiguous index run, as a quadrant is
//! on a Z-order curve. A digit order lists subtiles the same way in every
//! tile; a continuous order turns and reverses them so that consecutive
//! cells share an edge.
//!
//! | Tiles | Digit order | Continuous order |
//! |---|---|---|
//! | hexagons in Gosper islands | [`TileSystem::Hexagon`] | [`TileSystem::Gosper`] |
//! | squares in twindragons | [`TileSystem::Twindragon`] | [`TileSystem::Dragon`] |
//! | triangles | [`TileSystem::Triangle`] | [`TileSystem::Sierpinski`] |
//!
//! Tiles are not products of intervals, so these curves are not
//! [`Curve`](crate::Curve)s over independent ordinals. A [`TileCurve`] takes
//! points on a fine rectangular grid, laid over the largest rectangle it can
//! certify inside the root tile, and maps each to the cell holding it.
//! Cells outside that rectangle are dead: no record takes them.
//!
//! All geometry is in exact integers. Cell positions are Gaussian or
//! Eisenstein integers, and a tile's fractal outline is bounded by its
//! support function in a few directions, computed exactly from the table. The
//! directions include every cell's edge normals, so the bound is the cell
//! itself at the finest level and plans are exact there.

use std::fmt;
use std::str::FromStr;

use crate::curve::OrdinalBox;
use crate::engine::{refine_and_select, Cell, Matcher, Plan, Refine};
use crate::error::{Result, SfcError};
use crate::range::{IndexRange, RangeComputeHints};
use crate::tree::Node;

/// A family of tiles and the order that visits them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum TileSystem {
    /// Hexagons in digit order: each tile is a center and its six
    /// neighbors, as in generalized balanced ternary. 7 subtiles per level.
    Hexagon,
    /// Hexagons along the Gosper curve (flowsnake). 7 subtiles per level.
    Gosper,
    /// Squares in the digit order of base `-1 + i`, whose tiles are
    /// twindragons. 2 subtiles per level.
    Twindragon,
    /// Squares along two Heighway dragon curves joined end to end, which
    /// together fill a twindragon. 2 subtiles per level.
    Dragon,
    /// Equilateral triangles in digit order: three corners, then the center.
    /// 4 subtiles per level.
    Triangle,
    /// Right isosceles triangles along the Sierpiński curve, by repeated
    /// bisection of a square. 2 subtiles per level.
    Sierpinski,
}

impl TileSystem {
    /// Every system.
    pub const ALL: [Self; 6] =
        [Self::Hexagon, Self::Gosper, Self::Twindragon, Self::Dragon, Self::Triangle, Self::Sierpinski];

    /// Lower-case name, as [`FromStr`] reads it.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Hexagon => "hexagon",
            Self::Gosper => "gosper",
            Self::Twindragon => "twindragon",
            Self::Dragon => "dragon",
            Self::Triangle => "triangle",
            Self::Sierpinski => "sierpinski",
        }
    }

    /// Subtiles per level: a curve of `n` levels has `radix^n` cells.
    pub const fn radix(self) -> u64 {
        match self {
            Self::Hexagon | Self::Gosper => 7,
            Self::Triangle => 4,
            Self::Twindragon | Self::Dragon | Self::Sierpinski => 2,
        }
    }

    /// Whether consecutive cells always share an edge.
    pub const fn is_continuous(self) -> bool {
        matches!(self, Self::Gosper | Self::Dragon | Self::Sierpinski)
    }

    /// The radix of the index tree's splits. Triangles split in two binary
    /// steps, so that they line up with binary curves in a composition.
    pub(crate) const fn split_radix(self) -> u128 {
        match self {
            Self::Hexagon | Self::Gosper => 7,
            _ => 2,
        }
    }

    const fn min_levels(self) -> u32 {
        match self {
            Self::Dragon => 2,
            _ => 1,
        }
    }

    const fn max_levels(self) -> u32 {
        match self {
            Self::Hexagon | Self::Gosper => 22,
            Self::Triangle => 32,
            _ => 64,
        }
    }
}

impl fmt::Display for TileSystem {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

impl FromStr for TileSystem {
    type Err = SfcError;

    fn from_str(s: &str) -> Result<Self> {
        Self::ALL
            .into_iter()
            .find(|t| t.name() == s)
            .ok_or_else(|| SfcError::Unsupported(format!("no tile system is named '{s}'")))
    }
}

/// `a + b·i` or `a + b·ω`, by [`Ring`].
type Complex = (i64, i64);
/// A point of the plane, in integer units; see [`Ring::embed`].
type Point = (i64, i64);

/// The lattice that cell positions live on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Ring {
    /// Gaussian integers, `i² = -1`.
    Gauss,
    /// Eisenstein integers, `ω² = -1 - ω`.
    Eisenstein,
}

impl Ring {
    fn mul(self, (a, b): Complex, (c, d): Complex) -> Complex {
        match self {
            Self::Gauss => (a * c - b * d, a * d + b * c),
            Self::Eisenstein => (a * c - b * d, a * d + b * c - b * d),
        }
    }

    /// Plane coordinates, six units to a lattice step, so that every cell
    /// corner is an integer point. On the Eisenstein lattice, y is measured in
    /// units of `√3/2`, which axis-aligned boxes do not notice.
    fn embed(self, (a, b): Complex) -> Point {
        match self {
            Self::Gauss => (6 * a, 6 * b),
            Self::Eisenstein => (6 * a - 3 * b, 6 * b),
        }
    }

    /// Directions that bound tiles. The first four are the axes; the rest
    /// are the other edge normals of every cell on this lattice.
    fn directions(self) -> &'static [Point] {
        match self {
            Self::Gauss => &[(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)],
            Self::Eisenstein => &[
                (1, 0), (-1, 0), (0, 1), (0, -1),
                (2, 3), (-2, -3), (2, -3), (-2, 3),
                (2, 1), (-2, -1), (2, -1), (-2, 1),
            ],
        }
    }
}

/// A substitution: per orientation, the subtiles in index order as (offset
/// digit, orientation), and the cell's corners relative to its position.
#[derive(Clone, Debug)]
struct Rules {
    ring: Ring,
    children: Vec<Vec<(Complex, u8)>>,
    corners: Vec<Vec<Point>>,
    root: u8,
    /// `scale[m]`: what an offset digit is multiplied by to place a tile of
    /// level `m` within its parent.
    scale: Vec<Complex>,
}

/// Sixth roots of unity on the Eisenstein lattice, counterclockwise.
const SIXTHS: [Complex; 6] = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)];
/// Fourth roots of unity on the Gaussian lattice, counterclockwise.
const QUARTERS: [Complex; 4] = [(1, 0), (0, 1), (-1, 0), (0, -1)];

fn powers(ring: Ring, base: Complex, first: Complex, n: u32) -> Vec<Complex> {
    std::iter::successors(Some(first), |&p| Some(ring.mul(p, base))).take(n as usize + 1).collect()
}

impl Rules {
    /// The table for `depth` tree levels.
    fn new(system: TileSystem, depth: u32) -> Self {
        match system {
            TileSystem::Hexagon => Self::hexagons(depth, vec![Self::hexagon_digits()]),
            TileSystem::Gosper => Self::hexagons(depth, Self::gosper()),
            TileSystem::Twindragon => Self {
                ring: Ring::Gauss,
                children: vec![vec![((0, 0), 0), ((1, 0), 0)]],
                corners: vec![vec![(3, 3), (-3, 3), (-3, -3), (3, -3)]],
                root: 0,
                scale: powers(Ring::Gauss, (-1, 1), (1, 0), depth),
            },
            TileSystem::Dragon => Self::bisection(depth, false),
            TileSystem::Sierpinski => Self::bisection(depth, true),
            TileSystem::Triangle => Self::triangles(depth),
        }
    }

    fn hexagons(depth: u32, children: Vec<Vec<(Complex, u8)>>) -> Self {
        let hexagon = vec![(3, 2), (0, 4), (-3, 2), (-3, -2), (0, -4), (3, -2)];
        Self {
            ring: Ring::Eisenstein,
            corners: vec![hexagon; children.len()],
            children,
            root: 0,
            // 3 + ω has norm 7, and 0 with the six units are its digits.
            scale: powers(Ring::Eisenstein, (3, 1), (1, 0), depth),
        }
    }

    fn hexagon_digits() -> Vec<(Complex, u8)> {
        std::iter::once((0, 0)).chain(SIXTHS).map(|d| (d, 0)).collect()
    }

    /// The Gosper curve on the same tiles. Orientation `r + 6v` is the base
    /// path turned by `r` sixths, and reversed if `v` is 1. The base path and
    /// its subtiles' orientations are the solution, unique up to symmetry, of
    /// a search for a path that stays continuous under substitution.
    fn gosper() -> Vec<Vec<(Complex, u8)>> {
        const PATH: [Complex; 7] = [(1, 0), (1, 1), (0, 0), (0, -1), (-1, -1), (-1, 0), (0, 1)];
        const TURN: [(u8, u8); 7] = [(0, 0), (4, 1), (0, 1), (2, 0), (0, 0), (0, 0), (2, 1)];
        (0..12u8)
            .map(|o| {
                let (r, v) = (o % 6, o / 6);
                let mut tile: Vec<_> = PATH
                    .iter()
                    .zip(TURN)
                    .map(|(&d, (tr, tv))| {
                        (Ring::Eisenstein.mul(SIXTHS[r as usize], d), (tr + r) % 6 + 6 * (tv ^ v))
                    })
                    .collect();
                if v == 1 {
                    tile.reverse();
                }
                tile
            })
            .collect()
    }

    /// Repeated bisection of a segment, turning at its apex: the dragon
    /// curve and the Sierpiński curve, which differ only in which side the
    /// halves bend to.
    ///
    /// Orientation `k + 4v` is a segment from its position along the `k`-th
    /// quarter, with its apex to the left (`v = 0`) or right. Orientation 8 is
    /// the root: a segment out and the same segment back. The dragon's halves
    /// bend left then right, and its cell is the square around the segment's
    /// midpoint. The Sierpiński curve's halves both bend to the other side,
    /// and its cell is the right triangle on the segment.
    fn bisection(depth: u32, triangles: bool) -> Self {
        let ring = Ring::Gauss;
        // Turn odd-sized squares of triangles by an eighth, so that the root
        // square is always aligned with the axes.
        let first = if triangles && depth % 2 == 1 { (1, 1) } else { (1, 0) };
        let mut children = Vec::new();
        let mut corners = Vec::new();
        for o in 0..8u8 {
            let (k, v) = (o % 4, o / 4);
            let (k1, k2) = if v == 0 { ((k + 1) % 4, k) } else { (k, (k + 1) % 4) };
            let (v1, v2) = if triangles { (1 - v, 1 - v) } else { (0, 1) };
            children.push(vec![((0, 0), k1 + 4 * v1), (QUARTERS[k1 as usize], k2 + 4 * v2)]);
            let u = ring.mul(first, QUARTERS[k as usize]);
            // Corners in half steps: three plane units each.
            let at = |c: Complex| {
                let (x, y) = ring.mul(u, c);
                (3 * x, 3 * y)
            };
            let (left, right) = (at((1, 1)), at((1, -1)));
            corners.push(match (triangles, v) {
                (false, _) => vec![at((0, 0)), right, at((2, 0)), left],
                (true, 0) => vec![at((0, 0)), at((2, 0)), left],
                (true, _) => vec![at((0, 0)), at((2, 0)), right],
            });
        }
        children.push(vec![((0, 0), 0), ((1, 0), 2)]);
        corners.push(vec![(0, 0)]);
        Self { ring, children, corners, root: 8, scale: powers(ring, (1, 1), first, depth) }
    }

    /// Orientations 0 and 1 are triangles pointing up and down, placed by
    /// their bottom left or top right corner. Each splits into two pairs of
    /// subtiles, orientations 2 to 5: two corners, then a corner and the
    /// center.
    fn triangles(depth: u32) -> Self {
        let apex = SIXTHS[1];
        let flip = |(a, b): Complex| (-a, -b);
        let up = [
            vec![((0, 0), 2), ((0, 0), 3)],
            vec![((0, 0), 0), ((1, 0), 0)],
            vec![(apex, 0), ((1 + apex.0, apex.1), 1)],
        ];
        // Turning a tile by half a turn swaps orientations 0-1, 2-4, 3-5.
        let turned = |o: u8| [1, 0, 4, 5, 2, 3][o as usize];
        let down = up.clone().map(|t| t.into_iter().map(|(d, o)| (flip(d), turned(o))).collect::<Vec<_>>());
        let [u0, u1, u2] = up;
        let [d0, d1, d2] = down;
        let point = vec![(0, 0)];
        Self {
            ring: Ring::Eisenstein,
            children: vec![u0, d0, u1, u2, d1, d2],
            corners: vec![
                vec![(0, 0), (6, 0), (3, 6)],
                vec![(0, 0), (-6, 0), (-3, -6)],
                point.clone(),
                point.clone(),
                point.clone(),
                point,
            ],
            root: 0,
            scale: (0..=depth).map(|m| (1i64 << (m / 2), 0)).collect(),
        }
    }
}

/// Fixed-point steps to a plane unit, for placing grid points between
/// lattice points.
const FINE: i64 = 1 << 16;

/// An axis-aligned box in fixed-point plane coordinates, inclusive.
type PlaneBox = [(i64, i64); 2];

fn dot(n: Point, p: Point) -> i64 {
    n.0 * p.0 + n.1 * p.1
}

/// A curve over the tiles of a [`TileSystem`], taking points of a
/// rectangular grid.
#[derive(Clone, Debug)]
pub struct TileCurve {
    system: TileSystem,
    levels: u32,
    /// Tree levels, which exceed `levels` when a level splits in two steps.
    depth: u32,
    rules: Rules,
    /// `support[m][o][n]`: how far a tile of level `m` and orientation `o`
    /// reaches from its position in direction `n`, in fixed point.
    support: Vec<Vec<Vec<i64>>>,
    grid: [u64; 2],
    /// Center and half-size of the rectangle the grid covers, in fixed point.
    center: [i64; 2],
    half: [i64; 2],
}

impl TileCurve {
    /// A curve of `radix^levels` cells over a grid of `nx` by `ny` points.
    ///
    /// The grid covers the largest rectangle that can be certified inside the
    /// root tile: a square in the plane for hexagons, dragons and Sierpiński
    /// triangles, and half the base by half the height for equilateral
    /// triangles. The grid must be fine enough to tell cells apart.
    pub fn new(system: TileSystem, levels: u32, nx: u64, ny: u64) -> Result<Self> {
        if !(system.min_levels()..=system.max_levels()).contains(&levels) {
            return Err(SfcError::InvalidPrecision(format!(
                "a {system} curve takes {} to {} levels; got {levels}",
                system.min_levels(),
                system.max_levels()
            )));
        }
        let depth = if system == TileSystem::Triangle { 2 * levels } else { levels };
        let rules = Rules::new(system, depth);
        let support = supports(&rules, depth);
        let mut curve =
            Self { system, levels, depth, rules, support, grid: [nx, ny], center: [0; 2], half: [0; 2] };
        curve.fit();
        let needed = curve.min_grid();
        for (axis, (&n, need)) in curve.grid.iter().zip(needed).enumerate() {
            if n < need {
                return Err(SfcError::InvalidPrecision(format!(
                    "a {system} curve of {levels} levels needs a grid of at least {need} cells in dimension {axis} to tell its tiles apart; got {n}"
                )));
            }
        }
        Ok(curve)
    }

    /// The tile system.
    pub fn system(&self) -> TileSystem {
        self.system
    }

    /// Subdivision levels.
    pub fn levels(&self) -> u32 {
        self.levels
    }

    /// Grid points per dimension.
    pub fn grid(&self) -> [u64; 2] {
        self.grid
    }

    /// Number of index values, dead cells included.
    pub fn size(&self) -> u128 {
        u128::from(self.system.radix()).pow(self.levels)
    }

    /// Cells that fit in the grid's rectangle, by area.
    pub fn live_cells(&self) -> f64 {
        let area = |w: f64, h: f64| w * h / (FINE as f64 * FINE as f64);
        area(2.0 * self.half[0] as f64, 2.0 * self.half[1] as f64) / polygon_area(&self.leaf_corners(self.any_leaf()))
    }

    /// The index of the cell holding a grid point: the first in index order
    /// when it lies on an edge.
    pub fn index(&self, point: &[u64; 2]) -> Result<u64> {
        for (dim, (&v, &n)) in point.iter().zip(&self.grid).enumerate() {
            if v >= n {
                return Err(SfcError::OrdinalOutOfRange { dim, value: v, max: n - 1 });
            }
        }
        let at: PlaneBox = std::array::from_fn(|k| {
            let x = self.place(k, point[k]);
            (x, x)
        });
        Ok(self.first(self.root(), &at).expect("the grid's rectangle lies inside the root tile"))
    }

    /// The first cell under `node` whose tile meets a box.
    fn first(&self, node: Node, b: &PlaneBox) -> Option<u64> {
        if !self.meets(&node, b, false) {
            return None;
        }
        if level(&node) == 0 {
            return Some(node.lo);
        }
        self.subtiles(&node).find_map(|k| self.first(k, b))
    }

    /// A grid point in the cell at `index`, near the center of the part of it
    /// that the grid covers. `None` if the cell is dead.
    pub fn point(&self, index: u64) -> Result<Option<[u64; 2]>> {
        let leaf = self.leaf(index)?;
        let Some(cells) = self.ordinals(&leaf) else { return Ok(None) };
        let clipped = clip(self.leaf_corners(leaf), &self.rectangle());
        if polygon_area(&clipped) <= 0.0 {
            return Ok(None);
        }
        let middle = centroid(&clipped);
        let guess: [u64; 2] = std::array::from_fn(|k| self.nearest(k, middle[k]).clamp(cells[k].0, cells[k].1));
        if self.index(&guess)? == index {
            return Ok(Some(guess));
        }
        // Slivers cut off by the rectangle can miss the grid point nearest
        // their center; look at a spread of others.
        const STEPS: u64 = 16;
        let spread = |(a, b): (u64, u64), i: u64| a + ((u128::from(b - a) * u128::from(i)) / u128::from(STEPS)) as u64;
        for i in 0..=STEPS {
            for j in 0..=STEPS {
                let p = [spread(cells[0], i), spread(cells[1], j)];
                if self.index(&p)? == index {
                    return Ok(Some(p));
                }
            }
        }
        Ok(None)
    }

    /// The grid points the cell at `index` can hold: per dimension, the first
    /// and last. `None` if the cell is dead.
    pub fn bounds(&self, index: u64) -> Result<Option<[(u64, u64); 2]>> {
        let leaf = self.leaf(index)?;
        Ok(if self.meets(&leaf, &self.rectangle(), false) { self.ordinals(&leaf) } else { None })
    }

    /// The corners of the cell at `index`, as fractions of the grid: `(0, 0)`
    /// and `(1, 1)` are its corners. Cells at the edge, and dead ones, reach
    /// outside it.
    pub fn outline(&self, index: u64) -> Result<Vec<(f64, f64)>> {
        let leaf = self.leaf(index)?;
        Ok(self.leaf_corners(leaf).iter().map(|&(x, y)| (self.fraction(0, x), self.fraction(1, y))).collect())
    }

    /// Plans a window of grid ordinals.
    ///
    /// An unbounded plan is the cells that touch the window, give or take
    /// the spacing of the grid. `matched` and `waste` in the statistics are
    /// estimates by area.
    pub fn plan(&self, window: &OrdinalBox, hints: &RangeComputeHints) -> Result<Plan> {
        let Some(refine) = self.refiner(window)? else { return Ok(Plan::default()) };
        let matched = refine.root()?.upper;
        refine_and_select(&refine, hints, matched)
    }

    /// Index ranges holding every grid point in `window`.
    pub fn ranges(&self, window: &OrdinalBox, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        Ok(self.plan(window, hints)?.ranges)
    }

    /// A skip-scan [`Matcher`] for a window of grid ordinals.
    pub fn matcher(&self, window: &OrdinalBox) -> Result<Matcher<'_>> {
        Ok(self.refiner(window)?.map_or_else(Matcher::none, Matcher::new))
    }

    fn refiner(&self, window: &OrdinalBox) -> Result<Option<TileRefine<'_>>> {
        let cards: Vec<u128> = self.grid.iter().map(|&n| u128::from(n)).collect();
        Ok(window.clamp_to_cards(&cards)?.map(|w| {
            let window = [(w.lo()[0], w.hi()[0]), (w.lo()[1], w.hi()[1])];
            TileRefine { curve: self, window }
        }))
    }

    // ---- the index tree ----

    /// The root tile. A node's state is its level and orientation, then its
    /// position on the lattice.
    pub(crate) fn root(&self) -> Node {
        Node { lo: 0, hi: (self.size() - 1) as u64, state: state(self.depth, self.rules.root, (0, 0)) }
    }

    /// The subtiles of `node`, in index order.
    pub(crate) fn children(&self, node: &Node, out: &mut Vec<Node>) {
        if level(node) > 0 {
            out.extend(self.subtiles(node));
        }
    }

    /// The subtiles of a node above level 0, in index order.
    fn subtiles<'a>(&'a self, node: &Node) -> impl Iterator<Item = Node> + 'a {
        let m = level(node);
        let kids = &self.rules.children[orientation(node)];
        let (a, b) = position(node);
        let scale = self.rules.scale[m as usize - 1];
        let (first, part) = (u128::from(node.lo), node.len() / kids.len() as u128);
        kids.iter().enumerate().map(move |(k, &(digit, o))| {
            let (da, db) = self.rules.ring.mul(scale, digit);
            let lo = first + k as u128 * part;
            Node { lo: lo as u64, hi: (lo + part - 1) as u64, state: state(m - 1, o, (a + da, b + db)) }
        })
    }

    fn leaf(&self, index: u64) -> Result<Node> {
        if u128::from(index) >= self.size() {
            return Err(SfcError::IndexOutOfRange { index, max: (self.size() - 1) as u64 });
        }
        let mut node = self.root();
        while level(&node) > 0 {
            node = self.subtiles(&node).find(|k| k.hi >= index).expect("children cover their parent");
        }
        Ok(node)
    }

    fn any_leaf(&self) -> Node {
        self.leaf(0).expect("curves are not empty")
    }

    // ---- counting ----

    /// The number of values under `node` that surely match, may match, and
    /// can be taken at all.
    ///
    /// The extremes are sound: `upper` is 0 only if no point of `outer` is in
    /// the tile, and `lower == valid` only if every grid point of the tile is
    /// in `inner`. In between, fractal tiles have no cheap exact count, so
    /// the numbers are estimates by area, kept strictly between the extremes.
    pub(crate) fn node_counts(
        &self,
        node: &Node,
        outer: &[(u64, u64)],
        inner: Option<&[(u64, u64)]>,
    ) -> (u128, u128, u128) {
        let len = node.len();
        let rectangle = self.rectangle();
        let held = match self.ordinals(node) {
            Some(held) if self.meets(node, &rectangle, false) => held,
            _ => return (0, 0, 0),
        };
        if inner.is_some_and(|w| held.iter().zip(w).all(|(h, w)| w.0 <= h.0 && h.1 <= w.1)) {
            return (len, len, len);
        }
        let window: PlaneBox = std::array::from_fn(|k| (self.place(k, outer[k].0), self.place(k, outer[k].1)));
        let share = |b: &PlaneBox| -> f64 {
            let hull = self.hull(node);
            (0..2)
                .map(|k| {
                    let covered = (hull[k].1.min(b[k].1) - hull[k].0.max(b[k].0)).max(0) as f64;
                    covered / (hull[k].1 - hull[k].0) as f64
                })
                .product()
        };
        let part = |b: &PlaneBox, lo: u128, hi: u128| ((len as f64 * share(b)).round() as u128).clamp(lo, hi);
        let valid = part(&rectangle, len.min(2), len);
        if !self.meets(node, &window, false) {
            return (0, 0, valid);
        }
        (0, if len == 1 { 1 } else { part(&window, 1, valid - 1) }, valid)
    }

    // ---- geometry ----

    fn anchor(&self, node: &Node) -> Point {
        let (x, y) = self.rules.ring.embed(position(node));
        (x * FINE, y * FINE)
    }

    fn reach(&self, node: &Node) -> &[i64] {
        &self.support[level(node) as usize][orientation(node)]
    }

    /// Whether a tile's bound meets a box, edges included unless `strict`.
    /// Exact for single cells.
    fn meets(&self, node: &Node, b: &PlaneBox, strict: bool) -> bool {
        let p = self.anchor(node);
        self.rules.ring.directions().iter().zip(self.reach(node)).all(|(&n, &reach)| {
            let nearest = (if n.0 > 0 { b[0].0 } else { b[0].1 }, if n.1 > 0 { b[1].0 } else { b[1].1 });
            let gap = dot(n, nearest) - dot(n, p);
            if strict {
                gap < reach
            } else {
                gap <= reach
            }
        })
    }

    /// The smallest axis-aligned box around a tile.
    fn hull(&self, node: &Node) -> PlaneBox {
        let (x, y) = self.anchor(node);
        let r = self.reach(node);
        [(x - r[1], x + r[0]), (y - r[3], y + r[2])]
    }

    fn rectangle(&self) -> PlaneBox {
        std::array::from_fn(|k| (self.center[k] - self.half[k], self.center[k] + self.half[k]))
    }

    fn leaf_corners(&self, leaf: Node) -> Polygon {
        let (x, y) = self.anchor(&leaf);
        let corners = &self.rules.corners[orientation(&leaf)];
        corners.iter().map(|&(cx, cy)| ((x + cx * FINE) as f64, (y + cy * FINE) as f64)).collect()
    }

    /// Where grid ordinal `i` sits along an axis: the middle of its grid
    /// cell, rounded down.
    fn place(&self, axis: usize, i: u64) -> i64 {
        let along = (2 * i128::from(i) + 1) * i128::from(self.half[axis]) / i128::from(self.grid[axis]);
        self.center[axis] - self.half[axis] + along as i64
    }

    /// How many grid ordinals sit below coordinate `x`: the inverse of
    /// [`place`](Self::place).
    fn below(&self, axis: usize, x: i64) -> u64 {
        let along = i128::from(x) - i128::from(self.center[axis] - self.half[axis]);
        let (n, half) = (i128::from(self.grid[axis]), i128::from(self.half[axis]));
        // place(i) >= x  <=>  2i + 1 >= along * n / half
        let twice = -(-along * n).div_euclid(half);
        twice.div_euclid(2).clamp(0, n) as u64
    }

    /// The grid ordinals inside a tile's hull, or `None` if there are none.
    fn ordinals(&self, node: &Node) -> Option<[(u64, u64); 2]> {
        let hull = self.hull(node);
        let mut out = [(0, 0); 2];
        for k in 0..2 {
            let (first, end) = (self.below(k, hull[k].0), self.below(k, hull[k].1 + 1));
            if first >= end {
                return None;
            }
            out[k] = (first, end - 1);
        }
        Some(out)
    }

    fn fraction(&self, axis: usize, x: f64) -> f64 {
        (x - (self.center[axis] - self.half[axis]) as f64) / (2.0 * self.half[axis] as f64)
    }

    fn nearest(&self, axis: usize, x: f64) -> u64 {
        (self.fraction(axis, x) * self.grid[axis] as f64).max(0.0) as u64
    }

    /// The coarsest grid whose spacing stays within every cell's inscribed
    /// circle.
    fn min_grid(&self) -> [u64; 2] {
        // Inradius in plane units. Hexagons and equilateral triangles are
        // measured along y, where a unit is shortest.
        let inradius = match self.system {
            TileSystem::Hexagon | TileSystem::Gosper | TileSystem::Twindragon => 3.0,
            TileSystem::Dragon => 2.12,
            TileSystem::Triangle => 1.73,
            // Legs of 4.24 units, or 6 when turned.
            TileSystem::Sierpinski => 1.24,
        };
        self.half.map(|h| (2.0 * h as f64 / (inradius * FINE as f64)).ceil() as u64)
    }

    // ---- fitting the grid's rectangle ----

    fn fit(&mut self) {
        let hull = self.hull(&self.root());
        self.center = hull.map(|(a, b)| a + (b - a) / 2);
        let reach = hull.map(|(a, b)| (b - a) / 2);
        match self.system {
            // The root tile is the square.
            TileSystem::Sierpinski => self.half = reach,
            // The largest rectangle in a triangle: half its base, half its
            // height, resting on the base.
            TileSystem::Triangle => {
                self.half = [reach[0] / 2, reach[1] / 2];
                self.center[1] = hull[1].0 + self.half[1];
            }
            _ => {
                // Copies of the root tile fill the plane on a lattice, so a
                // rectangle lies inside the root when it meets no other copy.
                let ring = self.rules.ring;
                let aspect = move |s: i64| match ring {
                    Ring::Gauss => [s, s],
                    // A square, with y in units of √3/2.
                    Ring::Eisenstein => [s, (i128::from(s) * 1_154_700 / 1_000_000) as i64],
                };
                let clear = |c: [i64; 2], s: i64, finest: u32| {
                    let half = aspect(s);
                    let rect: PlaneBox = std::array::from_fn(|k| (c[k] - half[k], c[k] + half[k]));
                    (0..2).all(|k| hull[k].0 <= rect[k].0 && rect[k].1 <= hull[k].1) && !self.meets_neighbor(&rect, finest)
                };
                let grow = |c: [i64; 2], from: i64, finest: u32| {
                    let (mut good, mut bad) = (from, reach[0] + 1);
                    while bad - good > (bad >> 20).max(1) {
                        let s = good + (bad - good) / 2;
                        if clear(c, s, finest) {
                            good = s;
                        } else {
                            bad = s;
                        }
                    }
                    good
                };
                // Try centers on a grid at low precision, growing the square
                // only where it already beats the best; then size it finely.
                let (coarse, fine) = if self.rules.ring == Ring::Gauss { (10, 16) } else { (4, 6) };
                let mut best = (grow(self.center, 0, coarse), self.center);
                const STEPS: i64 = 24;
                for i in -STEPS..=STEPS {
                    for j in -STEPS..=STEPS {
                        let c = [self.center[0] + reach[0] / STEPS * i, self.center[1] + reach[1] / STEPS * j];
                        let better = best.0 + best.0 / 64 + 1;
                        if clear(c, better, coarse) {
                            best = (grow(c, better, coarse), c);
                        }
                    }
                }
                let half = aspect(grow(best.1, 0, fine));
                (self.center, self.half) = (best.1, half);
            }
        }
    }

    /// Whether the interior of a rectangle may meet a copy of the root tile
    /// other than the root itself. Tiles still undecided `finest` levels
    /// below the root count as meeting it.
    fn meets_neighbor(&self, rect: &PlaneBox, finest: u32) -> bool {
        let step = self.rules.scale[(self.depth - u32::from(self.system == TileSystem::Dragon)) as usize];
        let floor = self.depth.saturating_sub(finest);
        let mut stack: Vec<Node> = Vec::new();
        for a in -3..=3 {
            for b in -3..=3 {
                if (a, b) != (0, 0) {
                    let at = self.rules.ring.mul(step, (a, b));
                    stack.push(Node { state: state(self.depth, self.rules.root, at), ..self.root() });
                }
            }
        }
        while let Some(node) = stack.pop() {
            if self.meets(&node, rect, true) {
                if level(&node) <= floor {
                    return true;
                }
                self.children(&node, &mut stack);
            }
        }
        false
    }
}

fn state(level: u32, orientation: u8, (a, b): Complex) -> [u64; 4] {
    [u64::from(level) | u64::from(orientation) << 8, a as u64, b as u64, 0]
}

fn level(node: &Node) -> u32 {
    (node.state[0] & 0xff) as u32
}

fn orientation(node: &Node) -> usize {
    (node.state[0] >> 8) as usize
}

fn position(node: &Node) -> Complex {
    (node.state[1] as i64, node.state[2] as i64)
}

/// The support function of every tile, from the cells up.
fn supports(rules: &Rules, depth: u32) -> Vec<Vec<Vec<i64>>> {
    let directions = rules.ring.directions();
    let cells = rules
        .corners
        .iter()
        .map(|c| directions.iter().map(|&n| c.iter().map(|&p| dot(n, p) * FINE).max().unwrap_or(0)).collect())
        .collect();
    let mut out: Vec<Vec<Vec<i64>>> = vec![cells];
    for m in 0..depth as usize {
        let below = &out[m];
        let tiles = rules
            .children
            .iter()
            .map(|kids| {
                (0..directions.len())
                    .map(|n| {
                        kids.iter()
                            .map(|&(digit, o)| {
                                let (x, y) = rules.ring.embed(rules.ring.mul(rules.scale[m], digit));
                                dot(directions[n], (x * FINE, y * FINE)) + below[o as usize][n]
                            })
                            .max()
                            .expect("tiles have subtiles")
                    })
                    .collect()
            })
            .collect();
        out.push(tiles);
    }
    out
}

/// A cell, or the part of one inside a box. Hexagons have the most corners,
/// and each side of the box adds at most one.
#[derive(Clone, Copy, Default)]
struct Polygon {
    corners: [(f64, f64); 6 + 4],
    count: usize,
}

impl Polygon {
    fn push(&mut self, corner: (f64, f64)) {
        self.corners[self.count] = corner;
        self.count += 1;
    }
}

impl FromIterator<(f64, f64)> for Polygon {
    fn from_iter<I: IntoIterator<Item = (f64, f64)>>(corners: I) -> Self {
        let mut out = Self::default();
        corners.into_iter().for_each(|c| out.push(c));
        out
    }
}

impl std::ops::Deref for Polygon {
    type Target = [(f64, f64)];

    fn deref(&self) -> &Self::Target {
        &self.corners[..self.count]
    }
}

/// Twice-signed area and first moments of a polygon, about its first corner.
fn moments(p: &[(f64, f64)]) -> (f64, f64, f64) {
    let Some(&(ox, oy)) = p.first() else { return (0.0, 0.0, 0.0) };
    p.windows(2).fold((0.0, 0.0, 0.0), |(a, mx, my), w| {
        let (x1, y1, x2, y2) = (w[0].0 - ox, w[0].1 - oy, w[1].0 - ox, w[1].1 - oy);
        let c = x1 * y2 - x2 * y1;
        (a + c, mx + c * (x1 + x2), my + c * (y1 + y2))
    })
}

/// Area in square plane units.
fn polygon_area(p: &[(f64, f64)]) -> f64 {
    moments(p).0.abs() / 2.0 / (FINE as f64 * FINE as f64)
}

fn centroid(p: &[(f64, f64)]) -> [f64; 2] {
    let (a, mx, my) = moments(p);
    [p[0].0 + mx / (3.0 * a), p[0].1 + my / (3.0 * a)]
}

/// The part of a convex polygon inside a box.
fn clip(p: Polygon, b: &PlaneBox) -> Polygon {
    let edges = [(0, 1.0, b[0].0), (0, -1.0, b[0].1), (1, 1.0, b[1].0), (1, -1.0, b[1].1)];
    edges.iter().fold(p, |p, &(axis, sign, at)| {
        let depth = |q: (f64, f64)| sign * (if axis == 0 { q.0 } else { q.1 } - at as f64);
        let mut out = Polygon::default();
        for (i, &q) in p.iter().enumerate() {
            let next = p[(i + 1) % p.len()];
            let (d, e) = (depth(q), depth(next));
            if d >= 0.0 {
                out.push(q);
            }
            if (d > 0.0 && e < 0.0) || (d < 0.0 && e > 0.0) {
                let t = d / (d - e);
                out.push((q.0 + t * (next.0 - q.0), q.1 + t * (next.1 - q.1)));
            }
        }
        out
    })
}

struct TileRefine<'a> {
    curve: &'a TileCurve,
    window: [(u64, u64); 2],
}

impl TileRefine<'_> {
    fn cell(&self, node: Node, depth: u32) -> Cell<Node> {
        let (lower, upper, valid) = self.curve.node_counts(&node, &self.window, Some(&self.window));
        Cell { lo: node.lo, hi: node.hi, valid, lower, upper, depth, state: node }
    }
}

impl Refine for TileRefine<'_> {
    type State = Node;
    type Mark = ();

    fn root(&self) -> Result<Cell<Node>> {
        Ok(self.cell(self.curve.root(), 0))
    }

    fn split(&self, _: u64, depth: u32, node: &Node, child: &mut impl FnMut(Cell<Node>)) -> Result<()> {
        let mut nodes = Vec::new();
        self.curve.children(node, &mut nodes);
        nodes.into_iter().for_each(|n| child(self.cell(n, depth + 1)));
        Ok(())
    }

    fn mark(&self) {}
}

#[cfg(test)]
mod tests {
    use std::collections::{HashMap, HashSet};

    use super::*;
    use crate::testkit::SplitMix64;

    /// Small curves of every system, on grids a few points to a cell.
    fn small() -> Vec<TileCurve> {
        let mut out = Vec::new();
        for (system, levels) in [
            (TileSystem::Hexagon, 1..=3),
            (TileSystem::Gosper, 1..=3),
            (TileSystem::Twindragon, 1..=9),
            (TileSystem::Dragon, 2..=9),
            (TileSystem::Triangle, 1..=4),
            (TileSystem::Sierpinski, 1..=8),
        ] {
            out.extend(levels.map(|l| TileCurve::new(system, l, 97, 90).unwrap()));
        }
        out
    }

    fn grid_index(c: &TileCurve) -> HashMap<[u64; 2], u64> {
        let [nx, ny] = c.grid();
        (0..nx).flat_map(|x| (0..ny).map(move |y| [x, y])).map(|p| (p, c.index(&p).unwrap())).collect()
    }

    fn corner_set(c: &TileCurve, index: u64) -> Vec<Point> {
        let leaf = c.leaf(index).unwrap();
        let (x, y) = c.rules.ring.embed(position(&leaf));
        let mut v: Vec<Point> = c.rules.corners[orientation(&leaf)].iter().map(|&(a, b)| (x + a, y + b)).collect();
        v.sort_unstable();
        v
    }

    #[test]
    fn cells_are_distinct_and_fill_the_root_tile() {
        for c in small() {
            let n = c.size() as u64;
            let cells: HashSet<_> = (0..n).map(|i| corner_set(&c, i)).collect();
            assert_eq!(cells.len() as u64, n, "{} {}", c.system, c.levels);
            // Distinct cells of one lattice do not overlap: no cell's center
            // is inside another.
            for i in 0..n.min(300) {
                let m = centroid(&c.leaf_corners(c.leaf(i).unwrap()));
                let at: PlaneBox = std::array::from_fn(|k| (m[k] as i64, m[k] as i64));
                let holders = (0..n).filter(|&j| c.meets(&c.leaf(j).unwrap(), &at, true)).count();
                assert_eq!(holders, 1, "{} {} cell {i}", c.system, c.levels);
            }
        }
    }

    #[test]
    fn continuous_orders_step_across_shared_edges() {
        for c in small().into_iter().chain([TileCurve::new(TileSystem::Gosper, 5, 5000, 5000).unwrap()]) {
            let shared = |i: u64| {
                let a = corner_set(&c, i);
                corner_set(&c, i + 1).iter().filter(|p| a.contains(p)).count()
            };
            let broken = (0..c.size() as u64 - 1).filter(|&i| shared(i) < 2).count();
            // Very small digit-order tiles are continuous by accident.
            if c.system.is_continuous() || c.size() > 32 {
                assert_eq!(broken == 0, c.system.is_continuous(), "{} {}: {broken}", c.system, c.levels);
            }
        }
    }

    #[test]
    fn bounds_hold_every_subtile() {
        // Support functions are attained, and children stay in parents.
        for c in small() {
            let mut stack = vec![c.root()];
            while let Some(node) = stack.pop() {
                let mut kids = Vec::new();
                c.children(&node, &mut kids);
                let at = |n: &Node| {
                    let p = c.anchor(n);
                    let d = c.rules.ring.directions();
                    d.iter().zip(c.reach(n)).map(|(&n, r)| dot(n, p) + r).collect::<Vec<_>>()
                };
                if !kids.is_empty() {
                    let own = at(&node);
                    let most = (0..own.len()).map(|n| kids.iter().map(|k| at(k)[n]).max().unwrap()).collect::<Vec<_>>();
                    assert_eq!(own, most);
                    assert_eq!((kids[0].lo, kids.last().unwrap().hi), (node.lo, node.hi));
                    assert!(kids.windows(2).all(|w| w[0].hi + 1 == w[1].lo));
                }
                stack.extend(kids);
            }
        }
    }

    #[test]
    fn grid_points_index_to_the_cell_holding_them() {
        for c in small() {
            let at = grid_index(&c);
            let used: HashSet<u64> = at.values().copied().collect();
            let leaves: Vec<Node> = (0..c.size() as u64).map(|i| c.leaf(i).unwrap()).collect();
            for (p, &i) in &at {
                let held = c.bounds(i).unwrap().expect("a used cell is live");
                assert!((0..2).all(|k| held[k].0 <= p[k] && p[k] <= held[k].1));
                // On an edge, the first of the cells that share it.
                let here = std::array::from_fn(|k| (c.place(k, p[k]), c.place(k, p[k])));
                let first = leaves.iter().position(|leaf| c.meets(leaf, &here, false));
                assert_eq!(first, Some(i as usize), "{} {} at {p:?}", c.system, c.levels);
            }
            for i in 0..c.size() as u64 {
                match c.point(i).unwrap() {
                    Some(p) => assert_eq!(at[&p], i, "{} {}", c.system, c.levels),
                    None => assert!(!used.contains(&i), "{} {} cell {i} is used", c.system, c.levels),
                }
            }
            // The rectangle holds about the cells its area says.
            let ratio = used.len() as f64 / c.live_cells();
            assert!((0.99..4.5).contains(&ratio), "{} {}: {ratio}", c.system, c.levels);
            assert!(c.index(&[97, 0]).is_err() && c.index(&[0, 90]).is_err());
            assert!(c.point(c.size() as u64).is_err());
        }
    }

    #[test]
    fn placing_and_counting_grid_points_agree() {
        for c in small() {
            for k in 0..2 {
                for i in 0..c.grid[k] {
                    let x = c.place(k, i);
                    assert_eq!((c.below(k, x), c.below(k, x + 1)), (i, i + 1));
                }
            }
        }
    }

    #[test]
    fn plans_are_sound_and_exact_when_unbounded() {
        let mut rng = SplitMix64::new(11);
        for c in small() {
            let at = grid_index(&c);
            for _ in 0..12 {
                let mut side = |n: u64| {
                    let (a, b) = (rng.below(n), rng.below(n));
                    (a.min(b), a.max(b))
                };
                let w = [side(97), side(90)];
                let window = OrdinalBox::from_bounds(&w).unwrap();
                let inside = |p: &[u64; 2]| (0..2).all(|k| w[k].0 <= p[k] && p[k] <= w[k].1);
                let hits: HashSet<u64> = at.iter().filter(|(p, _)| inside(p)).map(|(_, &i)| i).collect();
                // The window up to, not including, the next grid points.
                let whole = c.rectangle();
                let edges: PlaneBox = std::array::from_fn(|k| {
                    let lo = if w[k].0 == 0 { whole[k].0 } else { c.place(k, w[k].0 - 1) };
                    (lo, if w[k].1 + 1 == c.grid[k] { whole[k].1 } else { c.place(k, w[k].1 + 1) })
                });
                for hints in [
                    RangeComputeHints::unbounded(),
                    RangeComputeHints::default().with_max_ranges(5),
                    RangeComputeHints::default().with_max_ranges(1),
                    RangeComputeHints::default().with_cost(1.0, 0.1).with_filter_price(0.5),
                ] {
                    let ranges = c.ranges(&window, &hints).unwrap();
                    assert!(hints.max_ranges.map_or(true, |m| ranges.len() <= m));
                    assert!(hits.iter().all(|&i| ranges.iter().any(|r| r.contains(i))), "{} {}", c.system, c.levels);
                    for (p, &i) in &at {
                        if !inside(p) {
                            assert!(!ranges.iter().any(|r| r.contained && r.contains(i)), "{} {}", c.system, c.levels);
                        }
                    }
                    if hints == RangeComputeHints::unbounded() {
                        for i in ranges.iter().flat_map(|r| r.lower..=r.upper) {
                            // A contained tile may span cells without points.
                            let empty = !at.values().any(|&j| j == i);
                            assert!(empty || c.meets(&c.leaf(i).unwrap(), &edges, false), "a cell off the window");
                        }
                    }
                }
                let m = c.matcher(&window).unwrap();
                let exact = c.ranges(&window, &RangeComputeHints::unbounded()).unwrap();
                for i in 0..c.size() as u64 {
                    // The matcher may also skip cells without points.
                    let want = exact.iter().find(|r| r.upper >= i).map(|r| r.lower.max(i));
                    let got = m.next(i).unwrap();
                    assert!(got.map_or(true, |g| exact.iter().any(|r| r.contains(g))));
                    let end = got.unwrap_or(c.size() as u64);
                    let skipped = want.map_or(end..end, |w| w..end);
                    assert!(!hits.iter().any(|h| skipped.contains(h)), "{} {}", c.system, c.levels);
                }
            }
        }
    }

    #[test]
    fn whole_grid_is_one_contained_range() {
        for c in small() {
            let all = OrdinalBox::from_bounds(&[(0, 96), (0, 89)]).unwrap();
            let r = c.ranges(&all, &RangeComputeHints::default()).unwrap();
            assert_eq!(r, [IndexRange::covered(0, (c.size() - 1) as u64)]);
        }
    }

    #[test]
    fn full_depth_curves_round_trip_and_plan() {
        let mut rng = SplitMix64::new(3);
        for system in TileSystem::ALL {
            let c = TileCurve::new(system, system.max_levels(), 1 << 40, 1 << 40).unwrap();
            for _ in 0..200 {
                let p = [rng.below(1 << 40), rng.below(1 << 40)];
                let i = c.index(&p).unwrap();
                let q = c.point(i).unwrap().unwrap();
                assert_eq!(c.index(&q).unwrap(), i, "{system}");
                assert!((0..2).all(|k| p[k].abs_diff(q[k]) < 1 << 12), "{system}");
            }
            for _ in 0..5 {
                let p = [rng.below(1 << 39), rng.below(1 << 39)];
                let w = OrdinalBox::from_bounds(&[(p[0], p[0] + (1 << 34)), (p[1], p[1] + (1 << 34))]).unwrap();
                let plan = c.plan(&w, &RangeComputeHints::default().with_max_ranges(64)).unwrap();
                assert!(plan.ranges.len() <= 64);
                let i = c.index(&[p[0] + 12345, p[1] + 999_999]).unwrap();
                assert!(plan.ranges.iter().any(|r| r.contains(i)), "{system}");
                // The scan stays near the window's own area.
                let area = c.live_cells() * 2f64.powi(-12);
                assert!((plan.stats.scanned as f64) < 2.5 * area, "{system}: {}", plan.stats.scanned as f64 / area);
            }
        }
    }

    #[test]
    fn rejects_bad_shapes() {
        let err = |s, l, n| TileCurve::new(s, l, n, n).unwrap_err().to_string();
        assert!(err(TileSystem::Gosper, 23, 1 << 40).contains("1 to 22 levels"));
        assert!(err(TileSystem::Dragon, 1, 100).contains("2 to 64 levels"));
        assert!(err(TileSystem::Triangle, 0, 100).contains("1 to 32 levels"));
        assert!(err(TileSystem::Gosper, 5, 16).contains("needs a grid of at least"));
        for s in TileSystem::ALL {
            assert_eq!(s.to_string().parse::<TileSystem>().unwrap(), s);
        }
        assert!("penrose".parse::<TileSystem>().is_err());
    }
}
