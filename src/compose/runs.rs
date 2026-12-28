//! Index arithmetic for combinators over any cardinalities.
//!
//! Row-major order is mixed-radix arithmetic. Z-order over cardinalities that
//! are not all powers of two follows the combinator's own tree, whose splits
//! depend only on how long each slot's run is. So a cell's index needs run
//! lengths along one path, and none of the planner's states.

use super::{Component, ComposedCurve, Kind, Schedule};
use crate::curve::CurveFamily;
use crate::scratch::with_list;
use crate::tree::{IndexTree, Node};
use crate::xz::XzCurve;

/// How many parts a plain span of `len` values splits into, and the length of
/// each but the last, which takes the rest: thirds when the length is a power
/// of three, otherwise balanced halves with the smaller share first.
pub(crate) fn span_split(len: u128) -> (u128, u128) {
    if super::is_power_of(len, 3) {
        (3, len / 3)
    } else {
        (2, len / 2)
    }
}

/// A run of one component's values: how many there are and how they split.
#[derive(Clone, Copy, Default)]
struct Run<'a> {
    len: u128,
    splits: Splits<'a>,
}

#[derive(Clone, Copy, Default)]
enum Splits<'a> {
    /// Like consecutive ordinals of a dimension. So do the values of an opaque
    /// curve and of an extremes component.
    #[default]
    Plainly,
    /// Always into `radix` equal parts.
    Evenly { radix: u128 },
    /// Like the subtree of an XZ curve's element at `level`.
    Element { curve: &'a XzCurve, level: u32 },
    /// Like a node of a custom curve's tree.
    Tree { tree: &'a dyn IndexTree, node: Node },
    /// Like a combinator's cell, whose slots' runs are `count` in a row.
    Cell { schedule: Schedule, first: usize, count: usize },
}

/// A combinator's run and those of its slots, nested ones included, in one
/// list. The combinator's own comes first.
struct Runs<'r, 'a> {
    all: &'r mut [Run<'a>],
    used: usize,
    /// Room for the parts of a custom curve's node.
    parts: Vec<Node>,
}

impl<'a> Runs<'_, 'a> {
    /// All values of a combinator. The runs of its slots go into the list.
    fn cell(&mut self, curve: &'a ComposedCurve, schedule: Schedule) -> Run<'a> {
        let (first, count) = (self.used, curve.components.len());
        self.used += count;
        for (at, c) in (first..).zip(&curve.components) {
            self.all[at] = self.whole(c);
        }
        Run { len: curve.size, splits: Splits::Cell { schedule, first, count } }
    }

    /// All values of a component.
    fn whole(&mut self, c: &'a Component) -> Run<'a> {
        let splits = match c {
            _ if c.halves() => Splits::Evenly { radix: 2 },
            Component::Dimension(_) | Component::Extremes(_) => Splits::Plainly,
            Component::Tiling(t) => Splits::Evenly { radix: t.curve().system().split_radix() },
            Component::Extent(e) => Splits::Element { curve: e.curve(), level: 0 },
            Component::Curve(child) => match &child.kind {
                Kind::Opaque { .. } => Splits::Plainly,
                Kind::Combinator { schedule, .. } => return self.cell(child, *schedule),
                Kind::Transform { curve, .. } => match (super::family_radix(curve.family()), curve.tree()) {
                    (Some(radix), _) => Splits::Evenly { radix },
                    (None, Some(tree)) => Splits::Tree { tree, node: tree.root() },
                    (None, None) => unreachable!("transforms have trees"),
                },
            },
        };
        Run { len: c.cardinality(), splits }
    }

    /// Splits the cell at `at` in the list once, by the rule the composed tree
    /// uses, and keeps one part. `value` picks it: given the slot that splits
    /// and how many values of the cell share each value of that slot, it says
    /// which value of the slot the part must hold. Returns the slot, how many
    /// of its values come before the part, and how many values share each.
    fn split_cell(&mut self, at: usize, value: impl FnOnce(usize, u128) -> u128) -> Option<(usize, u128, u128)> {
        let Splits::Cell { schedule, first, count } = self.all[at].splits else { unreachable!("not a cell") };
        let open = self.all[first..first + count].iter().map(|r| r.len).enumerate().filter(|&(_, len)| len > 1);
        let (j, len) = schedule.pick(open)?;
        let others = self.all[at].len / len;
        let before = self.split(first + j, value(j, others));
        self.all[at].len = self.all[first + j].len * others;
        Some((j, before, others))
    }

    /// Splits the run at `at` in the list once and keeps the part that holds
    /// its `v`-th value. Returns how many values come before that part.
    fn split(&mut self, at: usize, v: u128) -> u128 {
        let Run { len, splits } = &mut self.all[at];
        match splits {
            Splits::Plainly => {
                let (parts, part) = span_split(*len);
                let k = (v / part).min(parts - 1);
                *len = if k + 1 == parts { *len - k * part } else { part };
                k * part
            }
            Splits::Evenly { radix } => {
                *len /= *radix;
                v / *len * *len
            }
            // The element itself comes before its subtrees.
            Splits::Element { .. } if v == 0 => {
                *len = 1;
                0
            }
            Splits::Element { curve, level } => {
                *level += 1;
                *len = curve.elements_from(*level);
                1 + (v - 1) / *len * *len
            }
            Splits::Tree { tree, node } => {
                self.parts.clear();
                tree.children(node, &mut self.parts);
                let at = u128::from(node.lo) + v;
                let start = node.lo;
                *node = *self.parts.iter().find(|p| at <= u128::from(p.hi)).expect("children cover their parent");
                *len = node.len();
                u128::from(node.lo - start)
            }
            Splits::Cell { .. } => {
                self.split_cell(at, |_, others| v / others).map_or(0, |(_, before, others)| before * others)
            }
        }
    }
}

/// Calls `f` with the runs of a combinator.
fn with_runs<'a, R>(curve: &'a ComposedCurve, schedule: Schedule, f: impl FnOnce(&mut Runs<'_, 'a>) -> R) -> R {
    with_list(1 + components_in(curve), |all| {
        let mut runs = Runs { all, used: 1, parts: Vec::new() };
        runs.all[0] = runs.cell(curve, schedule);
        f(&mut runs)
    })
}

/// How many components a curve has, those of nested curves included.
fn components_in(curve: &ComposedCurve) -> usize {
    let below = |c: &Component| if let Component::Curve(child) = c { components_in(child) } else { 0 };
    curve.components.iter().map(|c| 1 + below(c)).sum()
}

/// The index of the cell at `slots`, which must be in range.
pub(super) fn index(curve: &ComposedCurve, schedule: Schedule, slots: &[u64]) -> u64 {
    if schedule == Schedule::Concat {
        let step = |acc: u128, (c, &v): (&Component, &u64)| acc * c.cardinality() + u128::from(v);
        return curve.components.iter().zip(slots).fold(0, step) as u64;
    }
    with_list(slots.len(), |left| {
        left.copy_from_slice(slots);
        with_runs(curve, schedule, |runs| {
            let mut at = 0;
            while let Some((j, before, others)) = runs.split_cell(0, |j, _| u128::from(left[j])) {
                left[j] -= before as u64;
                at += before * others;
            }
            at as u64
        })
    })
}

/// The slots of the cell at `index`, which must be in range, into `slots`.
pub(super) fn invert(curve: &ComposedCurve, schedule: Schedule, index: u64, slots: &mut [u64]) {
    let mut left = u128::from(index);
    if schedule == Schedule::Concat {
        for (slot, c) in slots.iter_mut().zip(&curve.components).rev() {
            *slot = (left % c.cardinality()) as u64;
            left /= c.cardinality();
        }
        return;
    }
    slots.fill(0);
    with_runs(curve, schedule, |runs| {
        while let Some((j, before, others)) = runs.split_cell(0, |_, others| left / others) {
            slots[j] += before as u64;
            left -= before * others;
        }
    });
}

impl Component {
    /// Whether this component's tree halves every run, down to single values.
    /// Z-order over such components is the bit-level Z-order curve.
    pub(super) fn halves(&self) -> bool {
        self.cardinality().is_power_of_two()
            && match self {
                Self::Dimension(_) | Self::Extremes(_) => true,
                Self::Extent(_) => false,
                Self::Tiling(t) => t.curve().system().split_radix() == 2,
                Self::Curve(c) => match &c.kind {
                    Kind::Opaque { .. } => true,
                    Kind::Combinator { .. } => c.components.iter().all(Self::halves),
                    Kind::Transform { curve, .. } => curve.family() != CurveFamily::Custom,
                },
            }
    }
}
