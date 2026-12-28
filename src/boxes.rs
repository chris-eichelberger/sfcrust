//! Planning on curves over a few plain dimensions.
//!
//! A cell of such a curve is a box of ordinals, and splitting it divides one
//! side of the box. So a cell needs no more than its box and a small state,
//! and a split allocates nothing. Curves with more dimensions, custom curves
//! and all other compositions are planned through their trees.

use std::ops::Range;

use crate::compose::{span_split, Component, ComposedCurve, Kind, Schedule};
use crate::curve::OrdinalBox;
use crate::engine::{refine_and_select, Cell, Plan, Refine};
use crate::error::Result;
use crate::hilbert::Turns;
use crate::range::RangeComputeHints;

/// The most dimensions a box can have.
pub(crate) const MOST: usize = 4;

/// An inclusive run of ordinals.
pub(crate) type Interval = (u64, u64);

/// How a built-in curve divides its cells. Only this crate can look inside.
#[derive(Clone, Copy)]
pub struct Shortcut<'a>(pub(crate) Steps<'a>);

/// How a curve divides its cells.
#[derive(Clone, Copy)]
pub(crate) enum Steps<'a> {
    /// In halves of the dimension listed for each depth, the lower half first.
    Bits(&'a [(usize, u32)]),
    /// In halves that the table for each depth gives for the cell's state.
    Turns(&'a [&'static Turns]),
    /// As a combinator does with dimensions of any size.
    Spans(Schedule),
    /// As a curve of curves does.
    Nested(&'a Nest<'a>),
}

/// How a cell divides.
struct Split {
    /// The dimension that is divided.
    dim: usize,
    /// How many parts it is divided into, two or three.
    parts: u64,
    /// Whether the first part has the dimension's highest ordinals.
    reversed: bool,
    /// The state of each part, in index order.
    states: [u64; 3],
}

/// How many parts [`span_split`] makes of a side. Even lengths are no powers
/// of three.
#[inline(always)]
fn parts((a, b): Interval) -> u64 {
    if (b - a) % 2 == 1 {
        2
    } else {
        span_split(u128::from(b - a) + 1).0 as u64
    }
}

/// The length of every part but the last, as [`span_split`] has it.
#[inline(always)]
fn part_len((a, b): Interval, parts: u64) -> u64 {
    // The side's own length may be 2^64.
    let more = b - a;
    if parts == 2 {
        more / 2 + more % 2
    } else {
        more / 3 + (more % 3 + 1) / 3
    }
}

/// Ordinals in both runs, which are not all `2^64`.
#[inline(always)]
fn overlap((a, b): Interval, (lo, hi): Interval) -> u64 {
    let (lo, hi) = (a.max(lo), b.min(hi));
    if lo <= hi {
        hi - lo + 1
    } else {
        0
    }
}

/// A curve over `D` plain dimensions and a query.
struct Boxes<'a, const D: usize> {
    steps: Steps<'a>,
    /// The box of all cells.
    full: [Interval; D],
    /// Per dimension, the ordinals that a record can have, those that may
    /// match, and those that surely do.
    kinds: [[Interval; 3]; D],
}

impl<const D: usize> Boxes<'_, D> {
    #[inline(always)]
    fn divide(&self, state: u64, depth: u32, sides: &[Interval; D]) -> Split {
        match self.steps {
            Steps::Bits(steps) => Split { dim: steps[depth as usize].0, parts: 2, reversed: false, states: [0; 3] },
            Steps::Turns(turns) => {
                let (dim, reversed, [first, second]) = turns[depth as usize].halve(state as u32);
                Split { dim, parts: 2, reversed, states: [u64::from(first), u64::from(second), 0] }
            }
            Steps::Spans(schedule) => {
                let open = sides.iter().map(|&(a, b)| b - a).enumerate().filter(|&(_, more)| more > 0);
                let (dim, _) = schedule.pick(open).expect("a cell of several values has a side to split");
                Split { dim, parts: parts(sides[dim]), reversed: false, states: [0; 3] }
            }
            Steps::Nested(nest) => nest.divide(state, sides),
        }
    }
}

impl<const D: usize> Refine for Boxes<'_, D> {
    /// What the steps need to know of a cell, and its box.
    type State = (u64, [Interval; D]);
    type Mark = ();
    const ADDS_UP: bool = true;

    fn mark(&self) {}

    fn root(&self) -> Result<Cell<Self::State>> {
        let count = |k: usize| {
            self.full.iter().zip(&self.kinds).fold(1u128, |n, (&(a, b), kinds)| {
                let (lo, hi) = (a.max(kinds[k].0), b.min(kinds[k].1));
                if lo <= hi {
                    n * (u128::from(hi - lo) + 1)
                } else {
                    0
                }
            })
        };
        let values = self.full.iter().fold(1u128, |n, &(a, b)| n * (u128::from(b - a) + 1));
        let state = match self.steps {
            Steps::Bits(_) | Steps::Spans(_) => 0,
            Steps::Turns(_) => u64::from(Turns::START),
            Steps::Nested(nest) => nest.start(),
        };
        let (valid, upper, lower) = (count(0), count(1), count(2));
        Ok(Cell { lo: 0, hi: (values - 1) as u64, valid, lower, upper, depth: 0, state: (state, self.full) })
    }

    #[inline(always)]
    fn split(
        &self,
        lo: u64,
        depth: u32,
        &(state, sides): &Self::State,
        child: &mut impl FnMut(Cell<Self::State>),
    ) -> Result<()> {
        let Split { dim, parts, reversed, states } = self.divide(state, depth, &sides);
        // What each ordinal of the dimension stands for: index values, and
        // those of each kind. Below the root, all counts fit in 64 bits.
        let (mut values, mut of_kind) = (1, [1; 3]);
        for d in (0..D).filter(|&d| d != dim) {
            values *= sides[d].1 - sides[d].0 + 1;
            for (n, &kind) in of_kind.iter_mut().zip(&self.kinds[d]) {
                *n *= overlap(sides[d], kind);
            }
        }
        let ((a, b), part) = (sides[dim], part_len(sides[dim], parts));
        let mut lo = lo;
        for k in 0..parts {
            let j = if reversed { parts - 1 - k } else { k };
            let first = a + j * part;
            let side = (first, if j + 1 == parts { b } else { first + part - 1 });
            let [valid, upper, lower] =
                std::array::from_fn(|i| u128::from(of_kind[i] * overlap(side, self.kinds[dim][i])));
            let len = values * (side.1 - side.0 + 1);
            let sides = std::array::from_fn(|d| if d == dim { side } else { sides[d] });
            let state = (states[k as usize], sides);
            child(Cell { lo, hi: lo + (len - 1), valid, lower, upper, depth: depth + 1, state });
            lo = lo.wrapping_add(len);
        }
        Ok(())
    }
}

/// Plans a query on a curve over plain dimensions; `None` if it has too many
/// of them. `full` is the box of all cells. `kinds` holds, per dimension, the
/// ordinals that a record can have, those that may match, and those that
/// surely do.
pub(crate) fn plan(
    steps: Steps<'_>,
    full: &[Interval],
    kinds: &[[Interval; 3]],
    hints: &RangeComputeHints,
    matched: u128,
) -> Option<Result<Plan>> {
    fn run<const D: usize>(
        steps: Steps<'_>,
        full: &[Interval],
        kinds: &[[Interval; 3]],
        hints: &RangeComputeHints,
        matched: u128,
    ) -> Option<Result<Plan>> {
        let boxes = Boxes::<D> { steps, full: full.try_into().ok()?, kinds: kinds.try_into().ok()? };
        Some(refine_and_select(&boxes, hints, matched))
    }
    match full.len() {
        1 => run::<1>(steps, full, kinds, hints, matched),
        2 => run::<2>(steps, full, kinds, hints, matched),
        3 => run::<3>(steps, full, kinds, hints, matched),
        MOST => run::<MOST>(steps, full, kinds, hints, matched),
        _ => None,
    }
}

/// The kinds for a query of ordinals: records can have any, and those asked
/// for match.
pub(crate) fn ordinal_kinds(full: &[Interval], query: &OrdinalBox) -> Vec<[Interval; 3]> {
    let asked = query.lo().iter().copied().zip(query.hi().iter().copied());
    full.iter().zip(asked).map(|(&all, asked)| [all, asked, asked]).collect()
}

/// A curve of curves over plain dimensions, as a list of its curves.
pub(crate) struct Nest<'a> {
    /// The outermost curve comes first.
    curves: Vec<NestedCurve<'a>>,
    /// The box of all cells, padding included.
    pub(crate) full: Vec<Interval>,
}

struct NestedCurve<'a> {
    order: Order<'a>,
    slots: Vec<Slot>,
    /// The dimensions under this curve.
    leaves: Range<usize>,
}

/// How a nested curve divides its cells.
enum Order<'a> {
    /// See [`Steps::Spans`].
    Spans(Schedule),
    /// See [`Steps::Bits`].
    Bits(&'a [(usize, u32)]),
    /// See [`Steps::Turns`]. The curve's own state is in 16 bits of the
    /// cell's, from this bit on.
    Turns(&'a [&'static Turns], u32),
}

#[derive(Clone, Copy)]
enum Slot {
    Leaf(usize),
    /// Where the curve is in the list.
    Curve(usize),
}

impl<'a> Nest<'a> {
    /// `None` if some dimension of the curve is not plain, or if some part of
    /// it splits out of step with the curve around it.
    pub(crate) fn of(curve: &'a ComposedCurve) -> Option<Self> {
        let mut nest = Self { curves: Vec::new(), full: Vec::new() };
        nest.add(curve)?;
        Some(nest)
    }

    /// Adds a curve and those inside it. Returns where it is in the list.
    fn add(&mut self, curve: &'a ComposedCurve) -> Option<usize> {
        let turning = self.curves.iter().filter(|c| matches!(c.order, Order::Turns(..))).count() as u32;
        // A transform's slots are as large as its curve says. Dimensions may
        // have fewer cells than that.
        let (order, sizes) = match curve.kind() {
            Kind::Combinator { schedule, .. } => (Order::Spans(*schedule), None),
            Kind::Transform { curve, aligned } if aligned.iter().all(|&a| a) => {
                let order = match curve.tree()?.shortcut()?.0 {
                    Steps::Bits(steps) => Order::Bits(steps),
                    Steps::Turns(turns) if turning < 4 => Order::Turns(turns, 16 * turning),
                    _ => return None,
                };
                (order, Some(curve.cardinalities()))
            }
            _ => return None,
        };
        let (at, first) = (self.curves.len(), self.full.len());
        self.curves.push(NestedCurve { order, slots: Vec::new(), leaves: first..first });
        for (j, component) in curve.components().iter().enumerate() {
            let slot = match component {
                Component::Dimension(d) => {
                    let cells = sizes.as_ref().map_or(u128::from(d.cells()), |sizes| sizes[j]);
                    self.full.push((0, (cells - 1) as u64));
                    Slot::Leaf(self.full.len() - 1)
                }
                Component::Curve(inner) => Slot::Curve(self.add(inner)?),
                _ => return None,
            };
            self.curves[at].slots.push(slot);
        }
        self.curves[at].leaves.end = self.full.len();
        Some(at)
    }

    /// The state of the root: every curve that turns is at its start.
    fn start(&self) -> u64 {
        let shifts = self.curves.iter().filter_map(|c| match c.order {
            Order::Turns(_, shift) => Some(shift),
            _ => None,
        });
        shifts.fold(0, |state, shift| state | u64::from(Turns::START) << shift)
    }

    /// Goes from the outermost curve inward, to the dimension that divides.
    fn divide(&self, state: u64, sides: &[Interval]) -> Split {
        let (mut reversed, mut states) = (false, [state; 3]);
        let mut curve = &self.curves[0];
        loop {
            // How many of the curve's index bits are not yet taken. A side of
            // 2^64 ordinals wraps to 0, which has 64 trailing zeros as well.
            let left = || {
                let bits = |&(a, b): &Interval| (b - a).wrapping_add(1).trailing_zeros();
                sides[curve.leaves.clone()].iter().map(bits).sum::<u32>() as usize
            };
            let slot = match curve.order {
                Order::Spans(schedule) => {
                    let len = |&(a, b): &Interval| u128::from(b - a) + 1;
                    let lens = curve.slots.iter().map(|slot| match *slot {
                        Slot::Leaf(d) => len(&sides[d]),
                        Slot::Curve(c) => sides[self.curves[c].leaves.clone()].iter().map(len).product(),
                    });
                    let open = lens.enumerate().filter(|&(_, len)| len > 1);
                    schedule.pick(open).expect("a cell of several values has a slot to split").0
                }
                Order::Bits(steps) => steps[steps.len() - left()].0,
                Order::Turns(turns, shift) => {
                    let own = (state >> shift) as u32 & 0xffff;
                    let (slot, turned, next) = turns[turns.len() - left()].halve(own);
                    // Where the curves around it run backwards, this curve's
                    // second half comes first.
                    for (part, next) in [usize::from(reversed), usize::from(!reversed)].into_iter().zip(next) {
                        states[part] = states[part] & !(0xffff << shift) | u64::from(next) << shift;
                    }
                    reversed ^= turned;
                    slot
                }
            };
            match curve.slots[slot] {
                Slot::Leaf(dim) => return Split { dim, parts: parts(sides[dim]), reversed, states },
                Slot::Curve(c) => curve = &self.curves[c],
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sides_split_as_spans_do() {
        let all = 1u128 << 64;
        let near = |n: u128| [n - 1, n, n + 1];
        let mut lengths: Vec<u128> = (2..3000).collect();
        lengths.extend((2..=64).flat_map(|bits| near(1 << bits)));
        lengths.extend((1..=40).flat_map(|trits| near(3u128.pow(trits))));
        for len in lengths.into_iter().filter(|len| (2..=all).contains(len)) {
            for first in [0, 1, 77, (all - len) as u64] {
                if u128::from(first) + len <= all {
                    let side = (first, (u128::from(first) + (len - 1)) as u64);
                    let n = parts(side);
                    assert_eq!((u128::from(n), u128::from(part_len(side, n))), span_split(len), "{side:?}");
                }
            }
        }
    }
}
