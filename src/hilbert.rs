//! Compact Hilbert curves (Hamilton and Rau-Chaplin, 2008).
//!
//! The curve walks the levels of an `n`-dimensional hypercube from the most
//! significant bit down. At each level a [`Frame`] (entry corner `e` and
//! intra-cell direction `d`) maps the level's coordinate bits into the
//! standard Gray-code orientation. Dimensions with fewer bits than the
//! deepest one stay inactive at the top levels. The compact rank keeps only
//! the active bits of each level's Gray-code position, so the index is dense
//! in `0..2^sum(precisions)` and keeps the order of the full Hilbert curve on
//! the bounding hypercube.
//!
//! For up to four dimensions, the steps from one level to the next are looked
//! up in tables, which hold what the functions of [`Frame`] return.

use crate::bits::{gray, gray_inverse, low_mask, rotl, rotr, shl, shr, trailing_set_bits};
use crate::boxes::{Shortcut, Steps};
use crate::curve::{check_index, check_len, check_point, validate_precisions, Curve, CurveFamily, OrdinalBox};
use crate::error::Result;
use crate::planner::{self, Corner, Decompose, Node};
use crate::range::{IndexRange, RangeComputeHints};
use crate::tree::{self, IndexTree, Region, Section};
use std::fmt;
use std::sync::OnceLock;

/// A compact Hilbert curve with per-dimension precision.
///
/// With equal precisions it is the ordinary Hilbert curve: consecutive
/// indices are neighboring cells. With unequal precisions it keeps the order
/// of the Hilbert curve on the enclosing hypercube, but may jump between
/// consecutive indices.
#[derive(Clone)]
pub struct CompactHilbertCurve {
    precisions: Vec<u32>,
    total: u32,
    /// `active[level]` has bit `j` set when dimension `j` has a bit at `level`.
    active: Vec<u64>,
    /// The table for each level, or none at all if there are too many
    /// dimensions for tables. They follow from the other fields, so they are
    /// left out when curves are compared or printed.
    turns: Vec<&'static Turns>,
    /// The same tables for each index bit, the highest bit first.
    turns_by_depth: Vec<&'static Turns>,
}

impl PartialEq for CompactHilbertCurve {
    fn eq(&self, other: &Self) -> bool {
        self.precisions == other.precisions
    }
}

impl Eq for CompactHilbertCurve {}

impl fmt::Debug for CompactHilbertCurve {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("CompactHilbertCurve")
            .field("precisions", &self.precisions)
            .field("total", &self.total)
            .field("active", &self.active)
            .finish()
    }
}

/// Orientation of the current sub-hypercube.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Frame {
    entry: u64,
    direction: u32,
}

impl Frame {
    const ORIGIN: Self = Self { entry: 0, direction: 0 };

    /// Global level bits to the standard orientation.
    #[inline]
    fn to_local(self, bits: u64, n: u32) -> u64 {
        rotr(bits ^ self.entry, self.direction + 1, n)
    }

    /// Standard orientation back to global level bits.
    #[inline]
    fn to_global(self, bits: u64, n: u32) -> u64 {
        rotl(bits, self.direction + 1, n) ^ self.entry
    }

    /// Frame of the child sub-hypercube at Gray-code position `w`.
    #[inline]
    fn descend(self, w: u64, n: u32) -> Self {
        Self {
            entry: self.entry ^ rotl(entry_point(w), self.direction + 1, n),
            direction: (self.direction + intra_direction(w, n) + 1) % n,
        }
    }

    /// Active mask in local orientation, and the local code bits that inactive
    /// dimensions are pinned to.
    #[inline]
    fn local_masks(self, active: u64, n: u32) -> (u64, u64) {
        let mask = rotr(active, self.direction + 1, n);
        let fixed = rotr(self.entry, self.direction + 1, n) & !mask & low_mask(n);
        (mask, fixed)
    }

    /// The rank and the frame of the child with these coordinate bits.
    #[inline]
    fn child_with(self, bits: u64, active: u64, n: u32) -> (u64, Self) {
        let (mask, _) = self.local_masks(active, n);
        let w = gray_inverse(self.to_local(bits, n));
        (rank(mask, w, n), self.descend(w, n))
    }

    /// The coordinate bits and the frame of the child of this rank.
    #[inline]
    fn child_at(self, rank: u64, active: u64, n: u32) -> (u64, Self) {
        let (mask, fixed) = self.local_masks(active, n);
        let (w, g) = unrank(mask, fixed, rank, n);
        (self.to_global(g, n), self.descend(w, n))
    }
}

/// The children of a cell in every frame, for one set of active dimensions.
///
/// Nothing else about a curve or a level matters to them. So each table is
/// made once, for the first curve that needs it, and later curves share it.
pub(crate) struct Turns {
    /// How many dimensions are active.
    active: u32,
    /// By frame and coordinate bits: the child's rank and frame.
    ranks: [(u8, u8); Turns::SIZE],
    /// By frame and rank: the child's coordinate bits and frame.
    bits: [(u8, u8); Turns::SIZE],
    /// By frame and the rank bits already taken, under a leading one: how
    /// what is left of the cell divides in two.
    halves: [Halves; Turns::SIZE],
}

/// One bit's step down the index tree.
#[derive(Clone, Copy, Default)]
struct Halves {
    dim: u8,
    /// Whether the first half in index order is the dimension's upper one.
    reversed: bool,
    /// Where the halves are in the table for the next bit.
    next: [u16; 2],
}

impl Turns {
    /// The most dimensions there are tables for.
    const MOST: u32 = 4;

    /// Two bits for a frame's direction, four for its entry corner, and four
    /// for a child.
    const SIZE: usize = 1 << 10;

    /// The table for `n` dimensions, up to [`MOST`](Self::MOST).
    fn of(n: u32, active: u64) -> &'static Self {
        // Only a constant can be repeated to fill the array.
        #[allow(clippy::declare_interior_mutable_const)]
        const EMPTY: OnceLock<Box<Turns>> = OnceLock::new();
        static TABLES: [OnceLock<Box<Turns>>; 2 << Turns::MOST] = [EMPTY; 2 << Turns::MOST];
        TABLES[(1 << n | active) as usize].get_or_init(|| Box::new(Self::new(n, active)))
    }

    fn new(n: u32, active: u64) -> Self {
        let mut turns = Self {
            active: active.count_ones(),
            ranks: [(0, 0); Self::SIZE],
            bits: [(0, 0); Self::SIZE],
            halves: [Halves::default(); Self::SIZE],
        };
        let number = |frame: Frame| u64::from(frame.direction) << n | frame.entry;
        for frame in (0..n).flat_map(|direction| (0..1 << n).map(move |entry| Frame { entry, direction })) {
            for child in 0..1 << n {
                let at = (number(frame) << n | child) as usize;
                let (rank, below) = frame.child_with(child, active, n);
                turns.ranks[at] = (rank as u8, number(below) as u8);
                if child <= low_mask(turns.active) {
                    let (bits, below) = frame.child_at(child, active, n);
                    turns.bits[at] = (bits as u8, number(below) as u8);
                }
            }
            for taken in 1..1 << turns.active {
                let frame = (number(frame) << n) as usize;
                turns.halves[frame | taken] = turns.halves(frame, taken, n);
            }
        }
        turns
    }

    /// Reads from `bits` how a cell divides once some rank bits are taken.
    fn halves(&self, frame: usize, taken: usize, n: u32) -> Halves {
        let left = self.active - taken.ilog2() - 1;
        let children = |half: usize| {
            let first = ((taken << 1 | half) << left) - (1 << self.active);
            &self.bits[frame | first..][..1 << left]
        };
        // The halves lie on opposite sides of one dimension.
        let upper = |half| children(half).iter().fold(u8::MAX, |all, &(bits, _)| all & bits);
        let lower = |half| children(half).iter().fold(u8::MAX, |all, &(bits, _)| all & !bits);
        let reversed = upper(0) & lower(1);
        let next = [0, 1].map(|half| match left {
            0 => (usize::from(children(half)[0].1) << n | 1) as u16,
            _ => (frame | taken << 1 | half) as u16,
        });
        Halves { dim: (reversed | lower(0) & upper(1)).trailing_zeros() as u8, reversed: reversed != 0, next }
    }

    /// The state of the whole curve, in the table for the highest bit.
    pub(crate) const START: u32 = 1;

    /// The dimension that a cell in this state divides, whether its first half
    /// is the upper one, and the states of the halves for the next bit.
    #[inline(always)]
    pub(crate) fn halve(&self, state: u32) -> (usize, bool, [u32; 2]) {
        let h = &self.halves[state as usize % Self::SIZE];
        (usize::from(h.dim), h.reversed, h.next.map(u32::from))
    }
}

/// Entry corner of the `w`-th sub-hypercube.
#[inline]
fn entry_point(w: u64) -> u64 {
    if w == 0 {
        0
    } else {
        gray(2 * ((w - 1) / 2))
    }
}

/// Axis along which the `w`-th sub-hypercube is traversed.
#[inline]
fn intra_direction(w: u64, n: u32) -> u32 {
    if w == 0 {
        0
    } else if w % 2 == 0 {
        trailing_set_bits(w - 1) % n
    } else {
        trailing_set_bits(w) % n
    }
}

/// Packs the bits of `w` under `mask`, most significant first.
#[inline]
fn rank(mask: u64, w: u64, n: u32) -> u64 {
    (0..n).rev().filter(|k| (mask >> k) & 1 == 1).fold(0, |r, k| (r << 1) | ((w >> k) & 1))
}

/// Rebuilds the Gray-code position `w` and its code `gray(w)` from a compact
/// rank. Bits outside `mask` come from `fixed`, the code bits of inactive
/// dimensions.
#[inline]
fn unrank(mask: u64, fixed: u64, r: u64, n: u32) -> (u64, u64) {
    let (mut w, mut g, mut prev) = (0u64, 0u64, 0u64);
    let mut j = mask.count_ones();
    for k in (0..n).rev() {
        let (wk, gk) = if (mask >> k) & 1 == 1 {
            j -= 1;
            let wk = (r >> j) & 1;
            (wk, wk ^ prev)
        } else {
            let gk = (fixed >> k) & 1;
            (gk ^ prev, gk)
        };
        w |= wk << k;
        g |= gk << k;
        prev = wk;
    }
    (w, g)
}

impl CompactHilbertCurve {
    /// Creates a compact Hilbert curve with `precisions[j]` bits for dimension `j`.
    pub fn new(precisions: &[u32]) -> Result<Self> {
        let p = validate_precisions(precisions)?;
        let levels = *p.iter().max().expect("validated non-empty");
        let active = (0..levels)
            .map(|level| p.iter().enumerate().filter(|&(_, &m)| m > level).fold(0, |acc, (j, _)| acc | (1 << j)))
            .collect();
        let total = p.iter().sum();
        let mut curve = Self { precisions: p, total, active, turns: Vec::new(), turns_by_depth: Vec::new() };
        if curve.n() <= Turns::MOST {
            curve.turns = curve.active.iter().map(|&active| Turns::of(curve.n(), active)).collect();
            curve.turns_by_depth.reserve_exact(total as usize);
            for &turns in curve.turns.iter().rev() {
                curve.turns_by_depth.extend((0..turns.active).map(|_| turns));
            }
        }
        Ok(curve)
    }

    fn n(&self) -> u32 {
        self.precisions.len() as u32
    }

    fn levels(&self) -> u32 {
        self.active.len() as u32
    }

    /// Active mask in local orientation, and the local code bits that inactive
    /// dimensions are pinned to.
    #[inline]
    fn local_masks(&self, n: u32, level: u32, frame: Frame) -> (u64, u64) {
        frame.local_masks(self.active[level as usize], n)
    }

    /// Index of a point whose ordinals are in range.
    pub(crate) fn encode(&self, point: &[u64]) -> u64 {
        match self.n() {
            1 => self.encode_by_table::<1>(point),
            2 => self.encode_by_table::<2>(point),
            3 => self.encode_by_table::<3>(point),
            4 => self.encode_by_table::<4>(point),
            _ => self.encode_by_bits(point),
        }
    }

    /// The point at an index in range, into `point`, which holds zeros.
    pub(crate) fn decode(&self, index: u64, point: &mut [u64]) {
        match self.n() {
            1 => self.decode_by_table::<1>(index, point),
            2 => self.decode_by_table::<2>(index, point),
            3 => self.decode_by_table::<3>(index, point),
            4 => self.decode_by_table::<4>(index, point),
            _ => self.decode_by_bits(index, point),
        }
    }

    fn encode_by_table<const N: usize>(&self, point: &[u64]) -> u64 {
        let point: &[u64; N] = point.try_into().expect("an ordinal for each dimension");
        let (mut frame, mut h) = (0, 0);
        for (level, turns) in self.turns.iter().enumerate().rev() {
            let bits = point.iter().rev().fold(0, |acc, &v| acc << 1 | (v >> level) as usize & 1);
            let (rank, below) = turns.ranks[(frame << N | bits) % Turns::SIZE];
            h = h << turns.active | u64::from(rank);
            frame = usize::from(below);
        }
        h
    }

    fn decode_by_table<const N: usize>(&self, index: u64, point: &mut [u64]) {
        let mut found = [0; N];
        let (mut frame, mut remaining) = (0, self.total);
        for turns in self.turns.iter().rev() {
            remaining -= turns.active;
            let rank = (index >> remaining) as usize & ((1 << turns.active) - 1);
            let (bits, below) = turns.bits[(frame << N | rank) % Turns::SIZE];
            for (j, v) in found.iter_mut().enumerate() {
                *v = *v << 1 | u64::from(bits >> j & 1);
            }
            frame = usize::from(below);
        }
        point.copy_from_slice(&found);
    }

    fn encode_by_bits(&self, point: &[u64]) -> u64 {
        let (mut frame, mut h) = (Frame::ORIGIN, 0);
        for (level, &active) in self.active.iter().enumerate().rev() {
            let bits = point.iter().enumerate().fold(0, |acc, (j, &v)| acc | ((v >> level) & 1) << j);
            let (rank, below) = frame.child_with(bits, active, self.n());
            h = shl(h, active.count_ones()) | rank;
            frame = below;
        }
        h
    }

    fn decode_by_bits(&self, index: u64, point: &mut [u64]) {
        let (mut frame, mut remaining) = (Frame::ORIGIN, self.total);
        for (level, &active) in self.active.iter().enumerate().rev() {
            remaining -= active.count_ones();
            let rank = shr(index, remaining) & low_mask(active.count_ones());
            let (bits, below) = frame.child_at(rank, active, self.n());
            for (j, p) in point.iter_mut().enumerate() {
                *p |= ((bits >> j) & 1) << level;
            }
            frame = below;
        }
    }
}

impl Curve for CompactHilbertCurve {
    fn family(&self) -> CurveFamily {
        CurveFamily::CompactHilbert
    }

    fn precisions(&self) -> &[u32] {
        &self.precisions
    }

    fn total_bits(&self) -> u32 {
        self.total
    }

    fn index(&self, point: &[u64]) -> Result<u64> {
        check_point(&self.precisions, point)?;
        Ok(self.encode(point))
    }

    fn invert(&self, index: u64) -> Result<Vec<u64>> {
        let mut point = vec![0; self.dims()];
        self.invert_into(index, &mut point)?;
        Ok(point)
    }

    fn invert_into(&self, index: u64, point: &mut [u64]) -> Result<()> {
        check_index(self.total, index)?;
        check_len(self.dims(), point.len())?;
        point.fill(0);
        self.decode(index, point);
        Ok(())
    }

    fn tree(&self) -> Option<&dyn IndexTree> {
        Some(self)
    }

    fn ranges(&self, query: &OrdinalBox, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        match hints.algorithm {
            crate::range::Algorithm::Phase1 => planner::plan(self, &self.precisions, query, hints),
            _ => Ok(crate::engine::plan(self, query, hints)?.ranges),
        }
    }
}

/// The bit-granular cursor behind the Hilbert index tree.
///
/// Within a level the rank's bits are taken one at a time. Each fixes one bit
/// of the Gray code `g` at an active local position `q`, because
/// `g(q) = w(q) XOR w(q + 1)` and `above` already holds `w(q + 1)`. The local
/// bit maps to global axis `(q + d + 1) mod n`, flipped by the entry corner.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Cursor {
    frame: Frame,
    level: u32,
    /// Rank bits already taken in this level.
    consumed: u32,
    /// Those rank bits.
    rank: u64,
    /// The bit of `w` just above the next active local position.
    above: u64,
}

impl Cursor {
    fn pack(self) -> [u64; 4] {
        let meta = u64::from(self.frame.direction)
            | u64::from(self.level) << 8
            | u64::from(self.consumed) << 16
            | self.above << 24;
        [self.frame.entry, self.rank, meta, 0]
    }

    fn unpack(state: [u64; 4]) -> Self {
        let meta = state[2];
        Self {
            frame: Frame { entry: state[0], direction: (meta & 0xff) as u32 },
            level: ((meta >> 8) & 0xff) as u32,
            consumed: ((meta >> 16) & 0xff) as u32,
            rank: state[1],
            above: (meta >> 24) & 1,
        }
    }
}

/// Position of the `t`-th highest set bit of `mask`, counting from 0.
fn nth_highest_bit(mask: u64, t: u32) -> u32 {
    let mut m = mask;
    for _ in 0..t {
        m &= !(1u64 << (63 - m.leading_zeros()));
    }
    63 - m.leading_zeros()
}

impl CompactHilbertCurve {
    /// `w` above the level's highest active position: the parity of the
    /// pinned code bits above it.
    fn above_for_level(&self, level: u32, frame: Frame) -> u64 {
        let (mask, fixed) = self.local_masks(self.n(), level, frame);
        let top = 63 - mask.leading_zeros();
        u64::from(shr(fixed, top + 1).count_ones() & 1)
    }

    fn cursor_root(&self) -> Cursor {
        let level = self.levels() - 1;
        Cursor { frame: Frame::ORIGIN, level, consumed: 0, rank: 0, above: self.above_for_level(level, Frame::ORIGIN) }
    }

    fn cursor_section(&self, c: &Cursor) -> Section {
        let n = self.n();
        let (mask, _) = self.local_masks(n, c.level, c.frame);
        let q = nth_highest_bit(mask, c.consumed);
        let axis = (q + c.frame.direction + 1) % n;
        Section { dim: axis as usize, radix: 2, reversed: (c.above ^ (c.frame.entry >> axis)) & 1 == 1 }
    }

    fn cursor_advance(&self, c: &Cursor, bit: u64) -> Cursor {
        let n = self.n();
        let (mask, fixed) = self.local_masks(n, c.level, c.frame);
        let rank = (c.rank << 1) | bit;
        let consumed = c.consumed + 1;
        if consumed < mask.count_ones() {
            let q = nth_highest_bit(mask, c.consumed);
            let next = nth_highest_bit(mask, consumed);
            let between = shr(fixed, next + 1) & low_mask(q - next - 1);
            Cursor { rank, consumed, above: bit ^ u64::from(between.count_ones() & 1), ..*c }
        } else {
            let (w, _) = unrank(mask, fixed, rank, n);
            let frame = c.frame.descend(w, n);
            if c.level == 0 {
                // Every bit is taken: the node is a leaf and is never advanced.
                Cursor { frame, level: 0, consumed: 0, rank: 0, above: 0 }
            } else {
                let level = c.level - 1;
                Cursor { frame, level, consumed: 0, rank: 0, above: self.above_for_level(level, frame) }
            }
        }
    }
}

impl IndexTree for CompactHilbertCurve {
    fn size(&self) -> u128 {
        1u128 << self.total
    }

    fn root(&self) -> tree::Node {
        tree::Node { lo: 0, hi: low_mask(self.total), state: self.cursor_root().pack() }
    }

    fn children(&self, node: &tree::Node, out: &mut Vec<tree::Node>) {
        if !node.is_leaf() {
            let cursor = Cursor::unpack(node.state);
            tree::split_equal(node, 2, |k| self.cursor_advance(&cursor, u64::from(k)).pack(), out);
        }
    }

    fn region(&self, node: &tree::Node) -> Region {
        let full = self.precisions.iter().map(|&m| (0, low_mask(m))).collect();
        tree::section_region(self, full, node)
    }

    fn section(&self, node: &tree::Node) -> Option<Section> {
        (!node.is_leaf()).then(|| self.cursor_section(&Cursor::unpack(node.state)))
    }

    fn shortcut(&self) -> Option<Shortcut<'_>> {
        (!self.turns.is_empty()).then(|| Shortcut(Steps::Turns(&self.turns_by_depth)))
    }
}

impl Decompose for CompactHilbertCurve {
    /// Frame of the node's sub-hypercube and the number of unresolved levels.
    type State = (Frame, u32);

    fn index_bits(&self) -> u32 {
        self.total
    }

    fn root<C: Corner>(&self) -> Node<Self::State, C> {
        Node {
            lo: C::new(self.precisions.iter().map(|_| 0)),
            hi: C::new(self.precisions.iter().map(|&m| low_mask(m))),
            lower: 0,
            free_bits: self.total,
            state: (Frame::ORIGIN, self.levels()),
        }
    }

    fn split<C: Corner>(&self, node: &Node<Self::State, C>, out: &mut Vec<Node<Self::State, C>>) {
        let n = self.n();
        let (frame, unresolved) = node.state;
        let level = unresolved - 1;
        let active = self.active[level as usize];
        let (mask, fixed) = self.local_masks(n, level, frame);
        let free_bits = node.free_bits - mask.count_ones();
        for r in 0..=low_mask(mask.count_ones()) {
            let (w, g) = unrank(mask, fixed, r, n);
            let bits = frame.to_global(g, n);
            let mut lo = node.lo.clone();
            let mut hi = node.hi.clone();
            for j in (0..self.precisions.len()).filter(|&j| (active >> j) & 1 == 1) {
                lo.as_mut()[j] |= ((bits >> j) & 1) << level;
                hi.as_mut()[j] = lo.as_ref()[j] | low_mask(level);
            }
            out.push(Node {
                lo,
                hi,
                lower: node.lower | shl(r, free_bits),
                free_bits,
                state: (frame.descend(w, n), level),
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::{self, SplitMix64};
    use crate::ZCurve;

    #[test]
    fn rank_and_unrank_are_inverse() {
        let n = 4;
        for mask in 1..16u64 {
            for fixed_seed in 0..16u64 {
                let fixed = fixed_seed & !mask;
                for r in 0..(1u64 << mask.count_ones()) {
                    let (w, g) = unrank(mask, fixed, r, n);
                    assert_eq!(gray(w), g);
                    assert_eq!(g & !mask, fixed);
                    assert_eq!(rank(mask, w, n), r);
                }
            }
        }
    }

    #[test]
    fn starts_at_origin_and_ends_on_an_adjacent_corner() {
        for shape in [&[3u32, 3][..], &[2, 2, 2], &[4]] {
            let c = CompactHilbertCurve::new(shape).unwrap();
            assert_eq!(c.index(&vec![0; shape.len()]).unwrap(), 0);
            let last = c.invert(low_mask(c.total_bits())).unwrap();
            let max = low_mask(shape[0]);
            assert_eq!(last.iter().filter(|&&v| v == max).count(), 1, "{last:?}");
            assert_eq!(last.iter().filter(|&&v| v == 0).count(), shape.len() - 1, "{last:?}");
        }
    }

    #[test]
    fn first_order_2d_curve_is_a_u() {
        let c = CompactHilbertCurve::new(&[1, 1]).unwrap();
        let path: Vec<Vec<u64>> = (0..4).map(|h| c.invert(h).unwrap()).collect();
        assert_eq!(path[0], vec![0, 0]);
        assert_eq!(path[3][0] + path[3][1], 1);
        testkit::assert_adjacent_walk(&c);
    }

    #[test]
    fn bijective_on_all_shapes() {
        for shape in testkit::SHAPES {
            testkit::assert_bijection(&CompactHilbertCurve::new(shape).unwrap());
        }
    }

    #[test]
    fn equal_precision_curves_are_continuous() {
        for shape in [&[5u32][..], &[1, 1], &[4, 4], &[6, 6], &[3, 3, 3], &[2, 2, 2, 2], &[1, 1, 1, 1, 1]] {
            testkit::assert_adjacent_walk(&CompactHilbertCurve::new(shape).unwrap());
        }
    }

    #[test]
    fn compact_order_matches_full_hilbert_order() {
        for shape in testkit::SHAPES {
            let compact = CompactHilbertCurve::new(shape).unwrap();
            let m = *shape.iter().max().unwrap();
            let full = CompactHilbertCurve::new(&vec![m; shape.len()]).unwrap();
            let mut points = testkit::all_points(shape);
            points.sort_by_key(|p| full.index(p).unwrap());
            let compact_order: Vec<u64> = points.iter().map(|p| compact.index(p).unwrap()).collect();
            let expected: Vec<u64> = (0..points.len() as u64).collect();
            assert_eq!(compact_order, expected, "shape {shape:?}");
        }
    }

    #[test]
    fn one_dimension_is_identity() {
        let c = CompactHilbertCurve::new(&[6]).unwrap();
        for v in 0..64 {
            assert_eq!(c.index(&[v]).unwrap(), v);
        }
    }

    #[test]
    fn wide_curves_round_trip() {
        let mut rng = SplitMix64::new(23);
        for shape in [&[32u32, 32][..], &[21, 21, 22], &[16, 16, 16, 16], &[40, 10, 14], &[1; 64]] {
            let c = CompactHilbertCurve::new(shape).unwrap();
            for _ in 0..300 {
                let p: Vec<u64> = shape.iter().map(|&m| rng.next_u64() & low_mask(m)).collect();
                let h = c.index(&p).unwrap();
                assert_eq!(c.invert(h).unwrap(), p);
            }
            assert!(c.invert(low_mask(c.total_bits())).is_ok());
        }
    }

    fn assert_table_agrees_with_bits(c: &CompactHilbertCurve, p: &[u64]) {
        let h = c.encode_by_bits(p);
        assert_eq!(c.encode(p), h, "{c:?}: {p:?}");
        let (mut by_table, mut by_bits) = (vec![0; p.len()], vec![0; p.len()]);
        c.decode(h, &mut by_table);
        c.decode_by_bits(h, &mut by_bits);
        assert_eq!((&by_table[..], &by_bits[..]), (p, p), "{c:?}: {h}");
    }

    /// Sizes of one to three bits, in every combination, give every set of
    /// active dimensions.
    #[test]
    fn tables_agree_with_bits_on_every_cell_of_small_curves() {
        for n in 1..=Turns::MOST {
            for shape in 0..3u32.pow(n) {
                let shape: Vec<u32> = (0..n).map(|j| 1 + shape / 3u32.pow(j) % 3).collect();
                let c = CompactHilbertCurve::new(&shape).unwrap();
                assert_eq!(c.turns.len(), c.active.len());
                testkit::all_points(&shape).iter().for_each(|p| assert_table_agrees_with_bits(&c, p));
            }
        }
    }

    #[test]
    fn tables_agree_with_bits_on_large_curves() {
        let mut rng = SplitMix64::new(43);
        let shapes: [&[u32]; 11] = [
            &[64], &[16, 16], &[32, 32], &[7, 40], &[63, 1], &[21, 21, 21], &[22, 21, 21], &[4, 9, 2],
            &[16, 16, 16, 16], &[15, 15, 15, 15], &[3, 20, 31, 9],
        ];
        for shape in shapes {
            let c = CompactHilbertCurve::new(shape).unwrap();
            for _ in 0..2000 {
                let p: Vec<u64> = shape.iter().map(|&m| rng.next_u64() & low_mask(m)).collect();
                assert_table_agrees_with_bits(&c, &p);
            }
        }
    }

    #[test]
    fn tables_divide_cells_as_the_tree_does() {
        fn check(c: &CompactHilbertCurve, node: &tree::Node, depth: usize, state: u32) {
            let Some(section) = c.section(node) else { return };
            let (dim, reversed, next) = c.turns_by_depth[depth].halve(state);
            assert_eq!((dim, reversed), (section.dim, section.reversed), "{c:?}: {node:?}");
            let mut children = Vec::new();
            c.children(node, &mut children);
            children.iter().zip(next).for_each(|(child, state)| check(c, child, depth + 1, state));
        }
        for n in 1..=Turns::MOST {
            for shape in 0..3u32.pow(n) {
                let shape: Vec<u32> = (0..n).map(|j| 1 + shape / 3u32.pow(j) % 3).collect();
                let c = CompactHilbertCurve::new(&shape).unwrap();
                assert_eq!(c.turns_by_depth.len() as u32, c.total);
                check(&c, &IndexTree::root(&c), 0, Turns::START);
            }
        }
        assert!(CompactHilbertCurve::new(&[2; 5]).unwrap().shortcut().is_none());
    }

    #[test]
    fn curves_share_tables_and_neither_print_nor_compare_them() {
        let a = CompactHilbertCurve::new(&[3, 5]).unwrap();
        let b = CompactHilbertCurve::new(&[7, 9]).unwrap();
        assert!(std::ptr::eq(a.turns[2], b.turns[6]) && std::ptr::eq(a.turns[4], b.turns[7]));
        assert!(!std::ptr::eq(a.turns[2], a.turns[3]));
        assert!(a == CompactHilbertCurve::new(&[3, 5]).unwrap() && a != b);
        assert_eq!(format!("{a:?}"), "CompactHilbertCurve { precisions: [3, 5], total: 8, active: [3, 3, 3, 2, 2] }");
    }

    #[test]
    fn rejects_bad_input() {
        let c = CompactHilbertCurve::new(&[2, 3]).unwrap();
        assert!(c.index(&[4, 0]).is_err());
        assert!(c.index(&[0, 0, 0]).is_err());
        assert!(c.invert(32).is_err());
    }

    #[test]
    fn unbounded_ranges_are_exact() {
        let mut rng = SplitMix64::new(29);
        for shape in testkit::SHAPES {
            let c = CompactHilbertCurve::new(shape).unwrap();
            for _ in 0..40 {
                let q = testkit::random_box(&mut rng, shape);
                testkit::assert_ranges(&c, &q, &c.ranges(&q, &RangeComputeHints::unbounded()).unwrap(), true);
            }
        }
    }

    #[test]
    fn budgeted_and_coarse_ranges_are_sound() {
        let mut rng = SplitMix64::new(31);
        for shape in testkit::SHAPES {
            let c = CompactHilbertCurve::new(shape).unwrap();
            for budget in [1, 3, 5] {
                let q = testkit::random_box(&mut rng, shape);
                let r = c.ranges(&q, &RangeComputeHints::unbounded().with_max_ranges(budget)).unwrap();
                assert!(r.len() <= budget);
                testkit::assert_ranges(&c, &q, &r, false);
            }
            for precision in 0..=c.total_bits() {
                let q = testkit::random_box(&mut rng, shape);
                let r = c.ranges(&q, &RangeComputeHints::unbounded().with_precision(precision)).unwrap();
                testkit::assert_ranges(&c, &q, &r, false);
            }
        }
    }

    #[test]
    fn hilbert_needs_fewer_ranges_than_z_order() {
        let shape = [6, 6];
        let h = CompactHilbertCurve::new(&shape).unwrap();
        let z = ZCurve::new(&shape).unwrap();
        let mut rng = SplitMix64::new(37);
        let (mut hs, mut zs) = (0, 0);
        for _ in 0..300 {
            let q = testkit::random_box(&mut rng, &shape);
            hs += h.ranges(&q, &RangeComputeHints::unbounded()).unwrap().len();
            zs += z.ranges(&q, &RangeComputeHints::unbounded()).unwrap().len();
        }
        assert!(hs < zs, "hilbert {hs} vs z {zs}");
    }
}
