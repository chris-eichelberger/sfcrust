//! Index arithmetic for combinators over any cardinalities.
//!
//! Row-major order is mixed-radix arithmetic. Z-order over cardinalities that
//! are not all powers of two follows the combinator's own tree, whose splits
//! depend only on how long each slot's run is. So a cell's index needs run
//! lengths along one path, and none of the planner's states.

use super::{Component, ComposedCurve, Kind, Schedule};
use crate::curve::CurveFamily;
use crate::tree::{IndexTree, Node};
use crate::xz::XzCurve;

/// How many parts a plain span of `len` values splits into, and the length of
/// each but the last, which takes the rest: thirds when the length is a power
/// of three, otherwise balanced halves with the smaller share first.
pub(super) fn span_split(len: u128) -> (u128, u128) {
    if super::is_power_of(len, 3) {
        (3, len / 3)
    } else {
        (2, len / 2)
    }
}

/// A run of one component's values, reduced to how it splits.
enum Run<'a> {
    /// Consecutive ordinals of a dimension, or values of an opaque curve or an
    /// extremes component.
    Span(u128),
    /// Values of a curve whose tree always splits into `radix` equal parts.
    Even { len: u128, radix: u128 },
    /// An element of an XZ curve at `level`, with its subtree or alone.
    Element { curve: &'a XzCurve, level: u32, alone: bool },
    /// A node of a custom curve's tree.
    Tree { tree: &'a dyn IndexTree, node: Node },
    /// A nested combinator's cell.
    Product(Product<'a>),
}

impl<'a> Run<'a> {
    fn new(c: &'a Component) -> Self {
        let whole = c.cardinality();
        if c.halves() {
            return Self::Even { len: whole, radix: 2 };
        }
        match c {
            Component::Dimension(_) | Component::Extremes(_) => Self::Span(whole),
            Component::Tiling(t) => Self::Even { len: whole, radix: t.curve().system().split_radix() },
            Component::Extent(e) => Self::Element { curve: e.curve(), level: 0, alone: false },
            Component::Curve(child) => match &child.kind {
                Kind::Opaque { .. } => Self::Span(whole),
                Kind::Combinator { schedule, .. } => Self::Product(Product::new(child, *schedule)),
                Kind::Transform { curve, .. } => match (super::family_radix(curve.family()), curve.tree()) {
                    (Some(radix), _) => Self::Even { len: whole, radix },
                    (None, Some(tree)) => Self::Tree { tree, node: tree.root() },
                    (None, None) => unreachable!("transforms have trees"),
                },
            },
        }
    }

    fn len(&self) -> u128 {
        match self {
            Self::Span(len) | Self::Even { len, .. } => *len,
            Self::Element { alone: true, .. } => 1,
            Self::Element { curve, level, .. } => curve.elements_from(*level),
            Self::Tree { node, .. } => node.len(),
            Self::Product(p) => p.len,
        }
    }

    /// Splits the run once and keeps the part that holds its `v`-th value.
    /// Returns how many values come before that part.
    fn narrow(&mut self, v: u128) -> u128 {
        match self {
            Self::Span(len) => {
                let (parts, part) = span_split(*len);
                let k = (v / part).min(parts - 1);
                *len = if k + 1 == parts { *len - k * part } else { part };
                k * part
            }
            Self::Even { len, radix } => {
                *len /= *radix;
                v / *len * *len
            }
            Self::Element { curve, level, alone } => {
                if v == 0 {
                    *alone = true;
                    return 0;
                }
                *level += 1;
                let below = curve.elements_from(*level);
                1 + (v - 1) / below * below
            }
            Self::Tree { tree, node } => {
                let mut parts = Vec::new();
                tree.children(node, &mut parts);
                let at = u128::from(node.lo) + v;
                let start = node.lo;
                *node = *parts.iter().find(|p| at <= u128::from(p.hi)).expect("children cover their parent");
                u128::from(node.lo - start)
            }
            Self::Product(p) => {
                let Some((j, others)) = p.pick() else { return 0 };
                p.narrow(j, others, v / others) * others
            }
        }
    }
}

/// A combinator's cell: a run of each slot.
struct Product<'a> {
    schedule: Schedule,
    len: u128,
    slots: Vec<Run<'a>>,
}

impl<'a> Product<'a> {
    fn new(curve: &'a ComposedCurve, schedule: Schedule) -> Self {
        Self { schedule, len: curve.size, slots: curve.components.iter().map(Run::new).collect() }
    }

    /// The slot that splits next, by the rule the composed tree uses, and how
    /// many values of the cell share each value of that slot.
    fn pick(&self) -> Option<(usize, u128)> {
        let open = self.slots.iter().map(Run::len).enumerate().filter(|&(_, len)| len > 1);
        let (j, len) = self.schedule.pick(open)?;
        Some((j, self.len / len))
    }

    /// Narrows slot `j` to the part holding its `v`-th value.
    fn narrow(&mut self, j: usize, others: u128, v: u128) -> u128 {
        let before = self.slots[j].narrow(v);
        self.len = self.slots[j].len() * others;
        before
    }
}

/// The index of the cell at `slots`, which must be in range.
pub(super) fn index(curve: &ComposedCurve, schedule: Schedule, slots: &[u64]) -> u64 {
    if schedule == Schedule::Concat {
        let step = |acc: u128, (c, &v): (&Component, &u64)| acc * c.cardinality() + u128::from(v);
        return curve.components.iter().zip(slots).fold(0, step) as u64;
    }
    let mut cell = Product::new(curve, schedule);
    let mut left: Vec<u128> = slots.iter().map(|&v| u128::from(v)).collect();
    let mut at = 0;
    while let Some((j, others)) = cell.pick() {
        let before = cell.narrow(j, others, left[j]);
        left[j] -= before;
        at += before * others;
    }
    at as u64
}

/// The slots of the cell at `index`, which must be in range.
pub(super) fn invert(curve: &ComposedCurve, schedule: Schedule, index: u64) -> Vec<u64> {
    let mut left = u128::from(index);
    let mut slots = vec![0u64; curve.components.len()];
    if schedule == Schedule::Concat {
        for (slot, c) in slots.iter_mut().zip(&curve.components).rev() {
            *slot = (left % c.cardinality()) as u64;
            left /= c.cardinality();
        }
        return slots;
    }
    let mut cell = Product::new(curve, schedule);
    while let Some((j, others)) = cell.pick() {
        let before = cell.narrow(j, others, left / others);
        slots[j] += before as u64;
        left -= before * others;
    }
    slots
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
