//! The composed index tree and the tree planner for compositions.
//!
//! A composed cell is a [`State`]: for a combinator, a tuple of child states
//! and the combined run; for a transform, the parent curve's tree node, its
//! region over slot ordinals, and the states of aligned nested slots. Leaf
//! dimensions and opaque curves are plain spans, split in balanced halves.
//!
//! States are small `Copy` values. Their variable parts (slot lists,
//! regions, cached slot counts) live in an append-only [`Arena`] owned by
//! the query's context, so making a child copies a few ids and nothing is
//! freed until the plan is done.
//!
//! Counting the matches in a cell is a product over slots. An aligned nested
//! slot counts from its own state. A misaligned slot asks the child's
//! interval oracle, which covers any run of child values with maximal child
//! nodes. An opaque slot counts against the child's own plan, as a sandwich:
//! its contained ranges certainly match, the rest possibly do. An extremes
//! slot counts the same way against its exact plan, but weighs each value by
//! the rows expected there: one value holds nearly all of them.

use std::cell::RefCell;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::{Mutex, PoisonError};

use super::{padded_region, span_split};
use super::{Component, ComposedCurve, Extent, Extremes, HullPlanner, Kind, Schedule, Tiling};
use crate::boxes::{self, Nest, Steps};
use crate::compose::ComposedPlanner;
use crate::density::Density;
use crate::engine::{refine_and_select, Cell, Matcher, Plan, PlanStats, Refine};
use crate::error::Result;
use crate::range::{Containment, IndexRange, RangeComputeHints};
use crate::tree::{section_part, IndexTree, Node, Region};
use crate::xz::Predicate;

/// An arena id; [`NONE`] marks an empty slot.
type Id = u32;
const NONE: Id = u32::MAX;

/// A run of entries in one of the arena's lists.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Ids {
    start: u32,
    len: u32,
}

impl Ids {
    const EMPTY: Self = Self { start: 0, len: 0 };

    fn range(self) -> std::ops::Range<usize> {
        self.start as usize..(self.start + self.len) as usize
    }
}

/// A cell of a composed index tree.
#[derive(Clone, Copy, Debug)]
pub(crate) enum State {
    /// An inclusive run of a leaf dimension's ordinals, or of the index values
    /// of an opaque curve or an extremes component.
    Span(u64, u64),
    /// A combinator cell: the run and one state id per slot.
    Product { lo: u64, len: u128, slots: Ids },
    /// A transform cell: the parent's node, its region over padded slot
    /// ordinals, and a state id (or [`NONE`]) for each nested slot.
    Transform { node: Node, region: Ids, slots: Ids },
    /// A node of an extent's XZ tree.
    Extent(Node),
    /// A node of a tiling's tree.
    Tile(Node),
}

impl State {
    fn run(&self) -> (u64, u128) {
        match self {
            Self::Span(a, b) => (*a, u128::from(b - a) + 1),
            Self::Product { lo, len, .. } => (*lo, *len),
            Self::Transform { node, .. } | Self::Extent(node) | Self::Tile(node) => (node.lo, node.len()),
        }
    }
}

/// Append-only storage behind states.
#[derive(Default)]
pub(crate) struct Arena {
    states: Vec<State>,
    ids: Vec<Id>,
    regions: Vec<(u64, u64)>,
    counts: Vec<Counts>,
}

impl Arena {
    fn state(&mut self, s: State) -> Id {
        self.states.push(s);
        (self.states.len() - 1) as Id
    }

    fn ids(&mut self, it: impl IntoIterator<Item = Id>) -> Ids {
        let start = self.ids.len() as u32;
        self.ids.extend(it);
        Ids { start, len: self.ids.len() as u32 - start }
    }

    fn region(&mut self, it: impl IntoIterator<Item = (u64, u64)>) -> Ids {
        let start = self.regions.len() as u32;
        self.regions.extend(it);
        Ids { start, len: self.regions.len() as u32 - start }
    }

    fn counts(&mut self, it: impl IntoIterator<Item = Counts>) -> Ids {
        let start = self.counts.len() as u32;
        self.counts.extend(it);
        Ids { start, len: self.counts.len() as u32 - start }
    }

    /// A copy of the id list `r` with entry `k` replaced by `id`.
    fn ids_with(&mut self, r: Ids, k: usize, id: Id) -> Ids {
        let start = self.ids.len() as u32;
        self.ids.extend_from_within(r.range());
        self.ids[start as usize + k] = id;
        Ids { start, len: r.len }
    }

    fn region_with(&mut self, r: Ids, k: usize, iv: (u64, u64)) -> Ids {
        let start = self.regions.len() as u32;
        self.regions.extend_from_within(r.range());
        self.regions[start as usize + k] = iv;
        Ids { start, len: r.len }
    }

    fn counts_with(&mut self, r: Ids, k: usize, c: Counts) -> Ids {
        let start = self.counts.len() as u32;
        self.counts.extend_from_within(r.range());
        self.counts[start as usize + k] = c;
        Ids { start, len: r.len }
    }
}

/// Bounds on the matching values of a cell, and how many of its values a
/// record can take.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Counts {
    pub lower: u128,
    pub upper: u128,
    pub valid: u128,
}

impl Counts {
    const ZERO: Self = Self { lower: 0, upper: 0, valid: 0 };
    const ONE: Self = Self { lower: 1, upper: 1, valid: 1 };

    fn exact(matches: u128, valid: u128) -> Self {
        Self { lower: matches, upper: matches, valid }
    }

    fn times(self, o: Self) -> Self {
        Self { lower: self.lower * o.lower, upper: self.upper * o.upper, valid: self.valid * o.valid }
    }

    fn plus(self, o: Self) -> Self {
        Self { lower: self.lower + o.lower, upper: self.upper + o.upper, valid: self.valid + o.valid }
    }
}

/// Per-query context.
pub(crate) struct Ctx {
    /// Per leaf, the ordinals of the cells meeting the query.
    leaves: Vec<(u64, u64)>,
    /// Per leaf, the ordinals of the cells that surely match: wholly inside
    /// the query under user-space containment, or `leaves` under ordinal.
    inner: Vec<Option<(u64, u64)>>,
    /// `inner` with gaps filled, so extents can borrow a slice of it.
    inner_flat: Vec<(u64, u64)>,
    /// Plans of opaque nested curves, by address.
    opaque: HashMap<usize, Vec<IndexRange>>,
    /// Exact plans of extremes components, by address.
    extremes: HashMap<usize, Vec<IndexRange>>,
    /// How extent leaves must relate to the query.
    predicate: Predicate,
    /// Treat every nested slot of a transform as misaligned (for tests).
    force_oracle: bool,
    /// Interval-oracle answers, by component address and interval: a section
    /// changes one slot, so siblings ask the same question many times.
    oracle: RefCell<OracleCache>,
    /// Storage behind this query's states.
    arena: RefCell<Arena>,
}

/// Oracle answers keyed by component address and interval.
type OracleCache = HashMap<(usize, u64, u64), Counts, BuildHasherDefault<Fx>>;

/// A multiply-rotate hasher for the oracle cache, whose keys are trusted.
#[derive(Default)]
pub(crate) struct Fx(u64);

impl Hasher for Fx {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(u64::from(b));
        }
    }
    fn write_u64(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    fn write_usize(&mut self, x: usize) {
        self.write_u64(x as u64);
    }
}

impl Ctx {
    fn new(leaves: Vec<(u64, u64)>, inner: Vec<Option<(u64, u64)>>, predicate: Predicate, force_oracle: bool) -> Self {
        let inner_flat = inner.iter().map(|iv| iv.unwrap_or((1, 0))).collect();
        Self {
            leaves,
            inner,
            inner_flat,
            opaque: HashMap::new(),
            extremes: HashMap::new(),
            predicate,
            force_oracle,
            oracle: RefCell::new(HashMap::default()),
            arena: RefCell::new(Arena::default()),
        }
    }

    /// A context for walking structure only, with no query (for tests).
    #[cfg(test)]
    pub(crate) fn structural() -> Self {
        Self::new(Vec::new(), Vec::new(), Predicate::Intersects, false)
    }

    fn get(&self, id: Id) -> State {
        self.arena.borrow().states[id as usize]
    }

    /// Slot `k`'s state id of a slot list.
    fn slot(&self, r: Ids, k: usize) -> Id {
        self.arena.borrow().ids[r.start as usize + k]
    }

    fn interval(&self, r: Ids, k: usize) -> (u64, u64) {
        self.arena.borrow().regions[r.start as usize + k]
    }

    fn count(&self, r: Ids, k: usize) -> Counts {
        self.arena.borrow().counts[r.start as usize + k]
    }

    fn alloc(&self, s: State) -> Id {
        self.arena.borrow_mut().state(s)
    }
}

fn key(c: &ComposedCurve) -> usize {
    c as *const ComposedCurve as usize
}

fn overlap(a: u64, b: u64, q: (u64, u64)) -> u128 {
    let (lo, hi) = (a.max(q.0), b.min(q.1));
    if lo <= hi {
        u128::from(hi - lo) + 1
    } else {
        0
    }
}

/// Splits a span by [`span_split`].
fn split_span(a: u64, b: u64, out: &mut Vec<State>) {
    if a < b {
        let (parts, part) = span_split(u128::from(b - a) + 1);
        for k in 0..parts as u64 {
            let lo = a + k * part as u64;
            out.push(State::Span(lo, if k + 1 == parts as u64 { b } else { lo + part as u64 - 1 }));
        }
    }
}

/// Counts of an opaque curve's values in `[a, b]` against its own plan.
fn sandwich(ranges: &[IndexRange], a: u64, b: u64) -> Counts {
    let start = ranges.partition_point(|r| r.upper < a);
    let mut c = Counts::exact(0, u128::from(b - a) + 1);
    for r in ranges[start..].iter().take_while(|r| r.lower <= b) {
        let n = overlap(r.lower, r.upper, (a, b));
        c.upper += n;
        if r.contained {
            c.lower += n;
        }
    }
    c
}

impl Extent {
    fn counts(&self, node: &Node, ctx: &Ctx, leaf: usize) -> Counts {
        let n = self.dimensions().len();
        let outer = &ctx.leaves[leaf..leaf + n];
        let inner = ctx.inner[leaf..leaf + n].iter().all(Option::is_some).then(|| &ctx.inner_flat[leaf..leaf + n]);
        let (lower, upper) = self.curve().node_counts(node, outer, inner, ctx.predicate);
        Counts { lower, upper, valid: node.len() }
    }

    /// Counts for the element indices `[a, b]`, covered by maximal nodes.
    fn cover(&self, node: &Node, a: u64, b: u64, ctx: &Ctx, leaf: usize) -> Counts {
        if node.hi < a || node.lo > b {
            return Counts::ZERO;
        }
        if a <= node.lo && node.hi <= b {
            return self.counts(node, ctx, leaf);
        }
        let mut parts = Vec::new();
        self.curve().children(node, &mut parts);
        parts.iter().fold(Counts::ZERO, |acc, p| acc.plus(self.cover(p, a, b, ctx, leaf)))
    }
}

impl Tiling {
    fn counts(&self, node: &Node, ctx: &Ctx, leaf: usize) -> Counts {
        let inner = ctx.inner[leaf..leaf + 2].iter().all(Option::is_some).then(|| &ctx.inner_flat[leaf..leaf + 2]);
        let (lower, upper, valid) = self.curve().node_counts(node, &ctx.leaves[leaf..leaf + 2], inner);
        Counts { lower, upper, valid }
    }

    /// Counts for the tile indices `[a, b]`, covered by maximal tiles.
    fn cover(&self, node: &Node, a: u64, b: u64, ctx: &Ctx, leaf: usize) -> Counts {
        if node.hi < a || node.lo > b {
            return Counts::ZERO;
        }
        if a <= node.lo && node.hi <= b {
            return self.counts(node, ctx, leaf);
        }
        let mut parts = Vec::new();
        self.curve().children(node, &mut parts);
        parts.iter().fold(Counts::ZERO, |acc, p| acc.plus(self.cover(p, a, b, ctx, leaf)))
    }
}

impl Extremes {
    fn key(&self) -> usize {
        self as *const Self as usize
    }

    /// Expected rows at the index values `[a, b]`, against the exact plan.
    fn counts(&self, a: u64, b: u64, ctx: &Ctx) -> Counts {
        let ranges = &ctx.extremes[&self.key()];
        let start = ranges.partition_point(|r| r.upper < a);
        let mut c = Counts::exact(0, u128::from(self.curve().expected(a, b)));
        for r in ranges[start..].iter().take_while(|r| r.lower <= b) {
            let n = u128::from(self.curve().expected(r.lower.max(a), r.upper.min(b)));
            c.upper += n;
            if r.contained {
                c.lower += n;
            }
        }
        c
    }

    /// Cuts the heaviest run that cannot match out of the index values
    /// `[a, b]`, or if all can, the heaviest that surely does. Leaves one
    /// part, or none, if there is nothing to cut.
    fn cut(&self, a: u64, b: u64, ctx: &Ctx) -> Vec<State> {
        let ranges = ctx.extremes.get(&self.key()).map_or(&[][..], Vec::as_slice);
        let near = ranges[ranges.partition_point(|r| r.upper < a)..].iter().take_while(|r| r.lower <= b);
        let mut runs = Vec::new();
        let mut at = a;
        for r in near.clone() {
            if at < r.lower {
                runs.push((at, r.lower - 1));
            }
            at = r.upper + 1;
        }
        if at <= b {
            runs.push((at, b));
        }
        if runs.is_empty() {
            runs.extend(near.filter(|r| r.contained).map(|r| (r.lower.max(a), r.upper.min(b))));
        }
        let Some((lo, hi)) = runs.into_iter().max_by_key(|&(lo, hi)| self.curve().expected(lo, hi)) else {
            return Vec::new();
        };
        let mut out = vec![State::Span(lo, hi)];
        if a < lo {
            out.insert(0, State::Span(a, lo - 1));
        }
        if hi < b {
            out.push(State::Span(hi + 1, b));
        }
        out
    }
}

impl Component {
    fn root_state(&self, ctx: &Ctx) -> State {
        match self {
            Self::Dimension(d) => State::Span(0, d.cells() - 1),
            Self::Extent(e) => State::Extent(IndexTree::root(e.curve())),
            Self::Tiling(t) => State::Tile(t.curve().root()),
            Self::Extremes(e) => State::Span(0, (e.curve().size() - 1) as u64),
            Self::Curve(c) if c.is_opaque() => State::Span(0, (c.size() - 1) as u64),
            Self::Curve(c) => c.root_state(ctx),
        }
    }

    fn children(&self, state: &State, ctx: &Ctx, out: &mut Vec<State>) {
        match (self, state) {
            (_, State::Span(a, b)) => split_span(*a, *b, out),
            (Self::Extent(e), State::Extent(node)) => {
                let mut nodes = Vec::new();
                e.curve().children(node, &mut nodes);
                out.extend(nodes.into_iter().map(State::Extent));
            }
            (Self::Tiling(t), State::Tile(node)) => {
                let mut nodes = Vec::new();
                t.curve().children(node, &mut nodes);
                out.extend(nodes.into_iter().map(State::Tile));
            }
            (Self::Curve(c), _) => c.children(state, ctx, out),
            _ => unreachable!("state does not belong to this component"),
        }
    }

    fn counts(&self, state: &State, ctx: &Ctx, leaf: usize) -> Counts {
        match (self, state) {
            (Self::Dimension(_), State::Span(a, b)) => Counts {
                lower: ctx.inner[leaf].map_or(0, |iv| overlap(*a, *b, iv)),
                upper: overlap(*a, *b, ctx.leaves[leaf]),
                valid: u128::from(b - a) + 1,
            },
            (Self::Curve(c), State::Span(a, b)) => sandwich(&ctx.opaque[&key(c)], *a, *b),
            (Self::Extent(e), State::Extent(node)) => e.counts(node, ctx, leaf),
            (Self::Tiling(t), State::Tile(node)) => t.counts(node, ctx, leaf),
            (Self::Extremes(e), State::Span(a, b)) => e.counts(*a, *b, ctx),
            (Self::Curve(c), _) => c.counts(state, ctx, leaf),
            _ => unreachable!("state does not belong to this component"),
        }
    }

    /// Values of this component that may match the query: the plan's
    /// `matched` statistic.
    fn matched(&self, ctx: &Ctx, leaf: usize) -> u128 {
        match self {
            Self::Dimension(_) => {
                let (a, b) = ctx.leaves[leaf];
                u128::from(b - a) + 1
            }
            Self::Extent(e) => e.counts(&IndexTree::root(e.curve()), ctx, leaf).upper,
            Self::Tiling(t) => t.counts(&t.curve().root(), ctx, leaf).upper,
            Self::Extremes(e) => ctx.extremes[&e.key()].iter().map(IndexRange::cells).sum(),
            Self::Curve(c) => c.matched(ctx, leaf),
        }
    }

    /// Counts for the run `[a, b]` of this component's values, clipped to
    /// its cardinality: the interval oracle.
    fn oracle(&self, a: u64, b: u64, ctx: &Ctx, leaf: usize) -> Counts {
        if u128::from(a) >= self.cardinality() {
            return Counts::ZERO;
        }
        let b = b.min((self.cardinality() - 1) as u64);
        if let Self::Dimension(_) | Self::Extremes(_) = self {
            return self.counts(&State::Span(a, b), ctx, leaf);
        }
        let key = (self as *const Self as usize, a, b);
        if let Some(&c) = ctx.oracle.borrow().get(&key) {
            return c;
        }
        let c = match self {
            Self::Dimension(_) | Self::Extremes(_) => unreachable!("plain spans are counted directly"),
            Self::Curve(c) if c.is_opaque() => self.counts(&State::Span(a, b), ctx, leaf),
            Self::Curve(c) => c.cover_from_root(a, b, ctx, leaf),
            Self::Extent(e) => e.cover(&IndexTree::root(e.curve()), a, b, ctx, leaf),
            Self::Tiling(t) => t.cover(&t.curve().root(), a, b, ctx, leaf),
        };
        ctx.oracle.borrow_mut().insert(key, c);
        c
    }
}

impl ComposedCurve {
    fn matched(&self, ctx: &Ctx, leaf: usize) -> u128 {
        let mut leaf = leaf;
        self.components.iter().fold(1, |acc, c| {
            let m = c.matched(ctx, leaf);
            leaf += c.leaf_count();
            acc * m
        })
    }

    pub(crate) fn root_state(&self, ctx: &Ctx) -> State {
        match &self.kind {
            Kind::Combinator { .. } => {
                let ids: Vec<Id> = self.components.iter().map(|c| { let s = c.root_state(ctx); ctx.alloc(s) }).collect();
                State::Product { lo: 0, len: self.size, slots: ctx.arena.borrow_mut().ids(ids) }
            }
            Kind::Transform { curve, aligned } => {
                let tree = curve.tree().expect("transforms have trees");
                let ids: Vec<Id> = self
                    .components
                    .iter()
                    .zip(aligned)
                    .map(|(c, &al)| match c {
                        Component::Curve(_) | Component::Tiling(_) if al && !ctx.force_oracle => {
                            let s = c.root_state(ctx);
                            ctx.alloc(s)
                        }
                        _ => NONE,
                    })
                    .collect();
                let mut arena = ctx.arena.borrow_mut();
                let slots = arena.ids(ids);
                let region = arena.region(padded_region(curve.as_ref()));
                State::Transform { node: tree.root(), region, slots }
            }
            Kind::Opaque { .. } => State::Span(0, (self.size - 1) as u64),
        }
    }

    /// The slot a combinator splits next.
    fn pick(&self, schedule: Schedule, slots: Ids, ctx: &Ctx) -> Option<usize> {
        let lens = (0..slots.len as usize).map(|k| (k, ctx.get(ctx.slot(slots, k)).run().1));
        schedule.pick(lens.filter(|&(_, len)| len > 1)).map(|(j, _)| j)
    }

    /// The parts slot `j` of a combinator splits into. Row-major order is the
    /// same however its slots split, so there an extremes slot is cut by its
    /// own plan.
    fn split_slot(&self, schedule: Schedule, j: usize, slot: &State, ctx: &Ctx) -> Vec<State> {
        if let (Schedule::Concat, Component::Extremes(e), State::Span(a, b)) = (schedule, &self.components[j], slot) {
            let parts = e.cut(*a, *b, ctx);
            if parts.len() > 1 {
                return parts;
            }
        }
        let mut parts = Vec::new();
        self.components[j].children(slot, ctx, &mut parts);
        parts
    }

    pub(crate) fn children(&self, state: &State, ctx: &Ctx, out: &mut Vec<State>) {
        match (&self.kind, *state) {
            (Kind::Combinator { schedule, .. }, State::Product { lo, len, slots }) => {
                let Some(j) = self.pick(*schedule, slots, ctx) else { return };
                let slot = ctx.get(ctx.slot(slots, j));
                let others = len / slot.run().1;
                let mut offset = u128::from(lo);
                for part in self.split_slot(*schedule, j, &slot, ctx) {
                    let part_len = part.run().1;
                    let id = ctx.alloc(part);
                    let child_slots = ctx.arena.borrow_mut().ids_with(slots, j, id);
                    out.push(State::Product { lo: offset as u64, len: part_len * others, slots: child_slots });
                    offset += part_len * others;
                }
            }
            (Kind::Transform { curve, .. }, State::Transform { node, region, slots }) => {
                let tree = curve.tree().expect("transforms have trees");
                let mut nodes = Vec::new();
                tree.children(&node, &mut nodes);
                match tree.section(&node) {
                    Some(s) => {
                        let d = s.dim;
                        let mut parts = Vec::new();
                        let nested = ctx.slot(slots, d);
                        if nested != NONE {
                            self.components[d].children(&ctx.get(nested), ctx, &mut parts);
                        }
                        let whole = ctx.interval(region, d);
                        for (k, child) in nodes.into_iter().enumerate() {
                            let (a, b) = section_part(whole, s, k);
                            let want = (a, u128::from(b - a) + 1);
                            let id = match parts.iter().find(|p| p.run() == want) {
                                Some(p) if nested != NONE => ctx.alloc(*p),
                                _ => NONE,
                            };
                            let mut arena = ctx.arena.borrow_mut();
                            let child_region = arena.region_with(region, d, (a, b));
                            let child_slots = if nested == NONE { slots } else { arena.ids_with(slots, d, id) };
                            out.push(State::Transform { node: child, region: child_region, slots: child_slots });
                        }
                    }
                    None => {
                        for child in nodes {
                            let Region::Exact(r) = tree.region(&child) else {
                                unreachable!("transform parents have exact regions")
                            };
                            let ids: Vec<Id> = (0..slots.len as usize)
                                .map(|j| {
                                    let nested = ctx.slot(slots, j);
                                    if nested == NONE || r[j] == ctx.interval(region, j) {
                                        return nested;
                                    }
                                    let (a, b) = r[j];
                                    let mut parts = Vec::new();
                                    self.components[j].children(&ctx.get(nested), ctx, &mut parts);
                                    parts
                                        .into_iter()
                                        .find(|p| p.run() == (a, u128::from(b - a) + 1))
                                        .map_or(NONE, |p| ctx.alloc(p))
                                })
                                .collect();
                            let mut arena = ctx.arena.borrow_mut();
                            let child_region = arena.region(r);
                            let child_slots = arena.ids(ids);
                            out.push(State::Transform { node: child, region: child_region, slots: child_slots });
                        }
                    }
                }
            }
            _ => {}
        }
    }

    /// Counts of slot `k` of a product or transform state.
    fn slot_count(&self, state: &State, k: usize, ctx: &Ctx, leaf: usize) -> Counts {
        let c = &self.components[k];
        match *state {
            State::Product { slots, .. } => c.counts(&ctx.get(ctx.slot(slots, k)), ctx, leaf),
            State::Transform { region, slots, .. } => match ctx.slot(slots, k) {
                NONE => {
                    let (a, b) = ctx.interval(region, k);
                    c.oracle(a, b, ctx, leaf)
                }
                id => c.counts(&ctx.get(id), ctx, leaf),
            },
            _ => unreachable!("only products and transforms have slots"),
        }
    }

    /// Per-slot counts of a product or transform cell, reusing `parent`'s
    /// for slots the split left unchanged; `None` for other states.
    fn slot_counts(&self, state: &State, ctx: &Ctx, parent: Option<(&State, Ids)>) -> Option<Ids> {
        if !matches!(state, State::Product { .. } | State::Transform { .. }) {
            return None;
        }
        let mut leaf = 0;
        let mut out = Vec::with_capacity(self.components.len());
        for (k, c) in self.components.iter().enumerate() {
            let unchanged = match (parent, state) {
                (Some((State::Product { slots: p, .. }, _)), State::Product { slots, .. }) => {
                    ctx.slot(*p, k) == ctx.slot(*slots, k)
                }
                (Some((State::Transform { region: pr, slots: p, .. }, _)), State::Transform { region, slots, .. }) => {
                    ctx.slot(*p, k) == ctx.slot(*slots, k) && ctx.interval(*pr, k) == ctx.interval(*region, k)
                }
                _ => false,
            };
            out.push(match parent {
                Some((_, pc)) if unchanged => ctx.count(pc, k),
                _ => self.slot_count(state, k, ctx, leaf),
            });
            leaf += c.leaf_count();
        }
        Some(ctx.arena.borrow_mut().counts(out))
    }

    pub(crate) fn counts(&self, state: &State, ctx: &Ctx, leaf: usize) -> Counts {
        match state {
            State::Span(a, b) => sandwich(&ctx.opaque[&key(self)], *a, *b),
            State::Extent(_) | State::Tile(_) => unreachable!("extents and tilings are components, not curves"),
            _ => {
                let mut leaf = leaf;
                let mut total = Counts::ONE;
                for (k, c) in self.components.iter().enumerate() {
                    total = total.times(self.slot_count(state, k, ctx, leaf));
                    leaf += c.leaf_count();
                }
                total
            }
        }
    }

    /// Counts for the values `[a, b]` of this curve, by covering the run with
    /// maximal cells of its tree. A transform over plain dimensions walks the
    /// parent curve's own tree, with the region on the stack.
    fn cover_from_root(&self, a: u64, b: u64, ctx: &Ctx, leaf: usize) -> Counts {
        if let Kind::Transform { curve, .. } = &self.kind {
            if self.components.iter().all(|c| matches!(c, Component::Dimension(_))) {
                let tree = curve.tree().expect("transforms have trees");
                let mut region = padded_region(curve.as_ref());
                return self.cover_tree(tree, &tree.root(), &mut region, a, b, ctx, leaf);
            }
        }
        self.cover(&self.root_state(ctx), a, b, ctx, leaf)
    }

    /// Valid values up to and including `index`. In row-major order that is
    /// mixed-radix arithmetic, with each digit worth what comes before it.
    pub(crate) fn valid_through(&self, index: u64, ctx: &Ctx) -> u128 {
        if !matches!(self.kind, Kind::Combinator { schedule: Schedule::Concat, .. }) {
            return self.cover_from_root(0, index, ctx, 0).valid;
        }
        let mut slots = vec![0; self.components.len()];
        super::runs::invert(self, Schedule::Concat, index, &mut slots);
        let (mut leaf, mut before, mut at) = (0, 0, 1);
        for (c, v) in self.components.iter().zip(slots) {
            let valid = |a, b| c.oracle(a, b, ctx, leaf).valid;
            before = before * valid(0, u64::MAX) + at * v.checked_sub(1).map_or(0, |b| valid(0, b));
            at *= valid(v, v);
            leaf += c.leaf_count();
        }
        before + at
    }

    #[allow(clippy::too_many_arguments)]
    fn cover_tree(
        &self,
        tree: &dyn IndexTree,
        node: &Node,
        region: &mut [(u64, u64)],
        a: u64,
        b: u64,
        ctx: &Ctx,
        leaf: usize,
    ) -> Counts {
        if node.hi < a || node.lo > b {
            return Counts::ZERO;
        }
        if a <= node.lo && node.hi <= b {
            let mut leaf = leaf;
            return self.components.iter().zip(region.iter()).fold(Counts::ONE, |acc, (c, &(x, y))| {
                let n = c.oracle(x, y, ctx, leaf);
                leaf += c.leaf_count();
                acc.times(n)
            });
        }
        let mut kids = Vec::new();
        tree.children(node, &mut kids);
        let section = tree.section(node);
        let mut total = Counts::ZERO;
        for (k, child) in kids.iter().enumerate() {
            if child.hi < a || child.lo > b {
                continue;
            }
            total = total.plus(match section {
                Some(s) => {
                    let saved = region[s.dim];
                    region[s.dim] = section_part(saved, s, k);
                    let c = self.cover_tree(tree, child, region, a, b, ctx, leaf);
                    region[s.dim] = saved;
                    c
                }
                None => {
                    let Region::Exact(mut r) = tree.region(child) else { unreachable!("exact regions") };
                    self.cover_tree(tree, child, &mut r, a, b, ctx, leaf)
                }
            });
        }
        total
    }

    fn cover(&self, state: &State, a: u64, b: u64, ctx: &Ctx, leaf: usize) -> Counts {
        let (lo, len) = state.run();
        let hi = (u128::from(lo) + len - 1) as u64;
        if hi < a || lo > b {
            return Counts::ZERO;
        }
        if a <= lo && hi <= b {
            return self.counts(state, ctx, leaf);
        }
        let mut parts = Vec::new();
        self.children(state, ctx, &mut parts);
        parts.iter().fold(Counts::ZERO, |acc, p| acc.plus(self.cover(p, a, b, ctx, leaf)))
    }
}

/// Descends a combinator's tree to the leaf whose slots hold `slots` (for
/// tests, as a check on the arithmetic that indexing uses).
#[cfg(test)]
pub(crate) fn product_index(curve: &ComposedCurve, slots: &[u64]) -> u64 {
    let ctx = Ctx::structural();
    let mut state = curve.root_state(&ctx);
    let mut parts = Vec::new();
    loop {
        parts.clear();
        curve.children(&state, &ctx, &mut parts);
        let Some(next) = parts.drain(..).find(|p| match p {
            State::Product { slots: s, .. } => slots.iter().enumerate().all(|(k, &v)| {
                let (lo, len) = ctx.get(ctx.slot(*s, k)).run();
                u128::from(lo) <= u128::from(v) && u128::from(v) < u128::from(lo) + len
            }),
            _ => false,
        }) else {
            return state.run().0;
        };
        state = next;
    }
}

/// Descends a combinator's tree to the leaf at `index`; returns its slots
/// (for tests).
#[cfg(test)]
pub(crate) fn product_invert(curve: &ComposedCurve, index: u64) -> Vec<u64> {
    let ctx = Ctx::structural();
    let mut state = curve.root_state(&ctx);
    let mut parts = Vec::new();
    loop {
        parts.clear();
        curve.children(&state, &ctx, &mut parts);
        let Some(next) = parts.drain(..).find(|p| {
            let (lo, len) = p.run();
            u128::from(lo) <= u128::from(index) && u128::from(index) < u128::from(lo) + len
        }) else {
            break;
        };
        state = next;
    }
    match state {
        State::Product { slots, .. } => (0..slots.len as usize).map(|k| ctx.get(ctx.slot(slots, k)).run().0).collect(),
        _ => unreachable!("combinators have product states"),
    }
}

/// A refinement cell's state: the composed state and its slots' counts.
type CellState = (State, Ids);

struct ComposedRefine<'a> {
    curve: &'a ComposedCurve,
    ctx: Ctx,
    /// First leaf of each root slot.
    leaf_at: Vec<usize>,
    /// Build every child's state, as before the lazy split (for tests).
    eager: bool,
    /// Weighs gaps, for plans of a composition whose counts are weights.
    weigher: Option<Weigher<'a>>,
}

impl<'a> ComposedRefine<'a> {
    fn new(curve: &'a ComposedCurve, ctx: Ctx) -> Self {
        let leaf_at = curve
            .components
            .iter()
            .scan(0, |at, c| {
                let first = *at;
                *at += c.leaf_count();
                Some(first)
            })
            .collect();
        Self { curve, ctx, leaf_at, eager: false, weigher: None }
    }

    /// A cell, with its root slots' counts kept so that children recount
    /// only the slot their split changed.
    fn cell(&self, state: State, depth: u32, parent: Option<&CellState>) -> Cell<CellState> {
        let slots = self.curve.slot_counts(&state, &self.ctx, parent.map(|p| (&p.0, p.1)));
        let c = match slots {
            Some(ids) => ids.range().fold(Counts::ONE, |acc, k| acc.times(self.ctx.arena.borrow().counts[k])),
            None => self.curve.counts(&state, &self.ctx, 0),
        };
        let (lo, len) = state.run();
        Self::with(lo, len, c, depth, (state, slots.unwrap_or(Ids::EMPTY)))
    }

    fn with(lo: u64, len: u128, c: Counts, depth: u32, state: CellState) -> Cell<CellState> {
        Cell { lo, hi: (u128::from(lo) + len - 1) as u64, valid: c.valid, lower: c.lower, upper: c.upper, depth, state }
    }

    /// Whether the engine settles a cell without looking at its state:
    /// dropped when nothing can match, emitted when everything does.
    fn decided(c: &Counts) -> bool {
        c.upper == 0 || c.lower == c.valid
    }

    /// The counts of a cell whose slot `j` changed to `cj`.
    fn replaced(&self, parent: Ids, j: usize, cj: Counts) -> Counts {
        let arena = self.ctx.arena.borrow();
        parent.range().enumerate().fold(Counts::ONE, |acc, (k, i)| acc.times(if k == j { cj } else { arena.counts[i] }))
    }

    /// A settled cell: its state is never read, so none is built.
    fn settled(lo: u64, len: u128, c: Counts, depth: u32) -> Cell<CellState> {
        Self::with(lo, len, c, depth, (State::Span(0, 0), Ids::EMPTY))
    }

    /// Splits a root combinator cell, building states only for children the
    /// engine will keep refining.
    fn split_product(
        &self,
        schedule: Schedule,
        depth: u32,
        state: &CellState,
        child: &mut impl FnMut(Cell<CellState>),
    ) {
        let (State::Product { lo, len, slots }, pc) = *state else { unreachable!() };
        let ctx = &self.ctx;
        let Some(j) = self.curve.pick(schedule, slots, ctx) else { return };
        let slot = ctx.get(ctx.slot(slots, j));
        let others = len / slot.run().1;
        let component = &self.curve.components[j];
        let mut offset = u128::from(lo);
        for part in self.curve.split_slot(schedule, j, &slot, ctx) {
            let child_len = part.run().1 * others;
            let cj = component.counts(&part, ctx, self.leaf_at[j]);
            let total = self.replaced(pc, j, cj);
            if Self::decided(&total) {
                child(Self::settled(offset as u64, child_len, total, depth + 1));
            } else {
                let id = ctx.alloc(part);
                let mut arena = ctx.arena.borrow_mut();
                let child_slots = arena.ids_with(slots, j, id);
                let counts = arena.counts_with(pc, j, cj);
                let state = State::Product { lo: offset as u64, len: child_len, slots: child_slots };
                child(Self::with(offset as u64, child_len, total, depth + 1, (state, counts)));
            }
            offset += child_len;
        }
    }

    /// Splits a root transform cell along its section, building states only
    /// for children the engine will keep refining. `false` if the parent has
    /// no section here.
    fn split_section(&self, depth: u32, state: &CellState, child: &mut impl FnMut(Cell<CellState>)) -> bool {
        let (State::Transform { node, region, slots }, pc) = *state else { unreachable!() };
        let Kind::Transform { curve, .. } = &self.curve.kind else { unreachable!() };
        let ctx = &self.ctx;
        let tree = curve.tree().expect("transforms have trees");
        let Some(section) = tree.section(&node) else { return false };
        let d = section.dim;
        let component = &self.curve.components[d];
        let nested = ctx.slot(slots, d);
        let mut parts = Vec::new();
        if nested != NONE {
            component.children(&ctx.get(nested), ctx, &mut parts);
        }
        let whole = ctx.interval(region, d);
        let mut nodes = Vec::new();
        tree.children(&node, &mut nodes);
        for (k, node) in nodes.into_iter().enumerate() {
            let (a, b) = section_part(whole, section, k);
            let want = (a, u128::from(b - a) + 1);
            let part = if nested == NONE { None } else { parts.iter().find(|p| p.run() == want).copied() };
            let cd = match &part {
                Some(p) => component.counts(p, ctx, self.leaf_at[d]),
                None => component.oracle(a, b, ctx, self.leaf_at[d]),
            };
            let total = self.replaced(pc, d, cd);
            if Self::decided(&total) {
                child(Self::settled(node.lo, node.len(), total, depth + 1));
            } else {
                let id = part.map_or(NONE, |p| ctx.alloc(p));
                let mut arena = ctx.arena.borrow_mut();
                let child_region = arena.region_with(region, d, (a, b));
                let child_slots = if nested == NONE { slots } else { arena.ids_with(slots, d, id) };
                let counts = arena.counts_with(pc, d, cd);
                let state = State::Transform { node, region: child_region, slots: child_slots };
                child(Self::with(node.lo, node.len(), total, depth + 1, (state, counts)));
            }
        }
        true
    }
}

/// The rows expected in runs of a weighted composition's index: what its
/// counts call valid, for a query that takes everything. Scaled so that the
/// average index value counts for one, as in other compositions.
pub(crate) struct Weigher<'a> {
    curve: &'a ComposedCurve,
    unit: f64,
    /// Counts up to and including an index value, for those asked about: the
    /// ends of a plan's ranges, over and over.
    through: Mutex<(Ctx, HashMap<u64, u128>)>,
}

impl<'a> Weigher<'a> {
    /// `None` for a composition that counts index values.
    pub(crate) fn of(curve: &'a ComposedCurve) -> Result<Option<Self>> {
        if !curve.is_weighted() {
            return Ok(None);
        }
        let any = vec![(f64::NEG_INFINITY, f64::INFINITY); curve.leaf_count()];
        let ctx = context(curve, &any, Predicate::Intersects, &RangeComputeHints::default(), false)?;
        let unit = curve.size as f64 / curve.weight as f64;
        Ok(ctx.map(|ctx| Self { curve, unit, through: Mutex::new((ctx, HashMap::new())) }))
    }

    fn through(&self, index: u64) -> u128 {
        let mut guard = self.through.lock().unwrap_or_else(PoisonError::into_inner);
        let (ctx, known) = &mut *guard;
        *known.entry(index).or_insert_with(|| {
            let valid = self.curve.valid_through(index, ctx);
            *ctx.arena.borrow_mut() = Arena::default();
            valid
        })
    }
}

impl std::fmt::Debug for Weigher<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Weigher").field("curve", self.curve).finish()
    }
}

impl Density for Weigher<'_> {
    fn mass(&self, lo: u64, hi: u64) -> f64 {
        let before = lo.checked_sub(1).map_or(0, |i| self.through(i));
        (self.through(hi) - before) as f64 * self.unit
    }
}

impl Refine for ComposedRefine<'_> {
    type State = CellState;
    /// The lengths of the arena's four lists.
    type Mark = [usize; 4];

    fn density(&self) -> Option<&dyn Density> {
        self.weigher.as_ref().map(|w| w as &dyn Density)
    }

    fn unit(&self) -> f64 {
        self.weigher.as_ref().map_or(1.0, |w| w.unit)
    }

    fn mark(&self) -> Self::Mark {
        let a = self.ctx.arena.borrow();
        [a.states.len(), a.ids.len(), a.regions.len(), a.counts.len()]
    }

    fn reset(&self, [s, i, r, c]: Self::Mark) {
        let mut a = self.ctx.arena.borrow_mut();
        a.states.truncate(s);
        a.ids.truncate(i);
        a.regions.truncate(r);
        a.counts.truncate(c);
    }

    #[cfg(test)]
    fn scratch(&self) -> usize {
        self.mark().iter().sum()
    }

    fn root(&self) -> Result<Cell<Self::State>> {
        Ok(self.cell(self.curve.root_state(&self.ctx), 0, None))
    }

    fn split(
        &self,
        _: u64,
        depth: u32,
        state: &Self::State,
        child: &mut impl FnMut(Cell<Self::State>),
    ) -> Result<()> {
        if !self.eager && state.1.len > 0 {
            match (&self.curve.kind, &state.0) {
                (Kind::Combinator { schedule, .. }, State::Product { .. }) => {
                    self.split_product(*schedule, depth, state, child);
                    return Ok(());
                }
                (Kind::Transform { .. }, State::Transform { .. }) if self.split_section(depth, state, child) => {
                    return Ok(());
                }
                _ => {}
            }
        }
        let mut parts = Vec::new();
        self.curve.children(&state.0, &self.ctx, &mut parts);
        parts.into_iter().for_each(|p| child(self.cell(p, depth + 1, Some(state))));
        Ok(())
    }
}

/// Plans opaque nested curves under `curve`, depth-first.
fn plan_opaque(
    curve: &ComposedCurve,
    query: &[(f64, f64)],
    hints: &RangeComputeHints,
    out: &mut HashMap<usize, Vec<IndexRange>>,
) -> Result<()> {
    let mut cursor = 0;
    for c in &curve.components {
        let n = c.leaf_count();
        if let Component::Curve(child) = c {
            let sub = &query[cursor..cursor + n];
            if child.is_opaque() {
                out.insert(key(child), child.ranges(sub, Some(&hints.without_density()))?);
            } else {
                plan_opaque(child, sub, hints, out)?;
            }
        }
        cursor += n;
    }
    Ok(())
}

/// Exact plans of the extremes components under `curve`, depth-first.
fn plan_extremes(curve: &ComposedCurve, ctx: &mut Ctx, leaf: &mut usize) {
    for c in &curve.components {
        match c {
            Component::Extremes(e) => {
                let own = *leaf..*leaf + e.dimensions().len();
                let ranges = e.curve().matches(&ctx.leaves[own.clone()], &ctx.inner[own.clone()]);
                ctx.extremes.insert(e.key(), ranges);
                *leaf = own.end;
            }
            Component::Curve(child) => plan_extremes(child, ctx, leaf),
            other => *leaf += other.leaf_count(),
        }
    }
}

/// The per-query context, or `None` if the query misses a leaf entirely.
fn context(
    curve: &ComposedCurve,
    query: &[(f64, f64)],
    predicate: Predicate,
    hints: &RangeComputeHints,
    force_oracle: bool,
) -> Result<Option<Ctx>> {
    let mut leaves = Vec::with_capacity(curve.leaf_count());
    let mut inner = Vec::with_capacity(curve.leaf_count());
    for (d, &(lo, hi)) in curve.leaves().iter().zip(query) {
        match d.ordinal_interval(lo, hi)? {
            Some(iv) => {
                leaves.push(iv);
                inner.push(match hints.containment {
                    Containment::UserSpace => d.certain_interval(lo, hi)?,
                    Containment::Ordinal => Some(iv),
                });
            }
            None => return Ok(None),
        }
    }
    let mut ctx = Ctx::new(leaves, inner, predicate, force_oracle);
    if !curve.is_opaque() {
        plan_opaque(curve, query, hints, &mut ctx.opaque)?;
    }
    plan_extremes(curve, &mut ctx, &mut 0);
    Ok(Some(ctx))
}

pub(crate) fn plan(
    curve: &ComposedCurve,
    query: &[(f64, f64)],
    predicate: Predicate,
    hints: &RangeComputeHints,
    force_oracle: bool,
) -> Result<Plan> {
    let Some(ctx) = context(curve, query, predicate, hints, force_oracle)? else {
        return Ok(Plan { ranges: Vec::new(), stats: PlanStats::default() });
    };
    let matched = curve.matched(&ctx, 0);
    if curve.is_opaque() {
        let ranges = HullPlanner.plan(curve, query, hints)?;
        let scanned = ranges.iter().map(IndexRange::cells).sum::<u128>();
        let stats = PlanStats { matched, scanned, waste: scanned.saturating_sub(matched), ..PlanStats::default() };
        return Ok(Plan { ranges, stats });
    }
    if !force_oracle {
        if let Some(plan) = plan_boxes(curve, &ctx, hints, matched) {
            return plan;
        }
    }
    let r = ComposedRefine { weigher: Weigher::of(curve)?, ..ComposedRefine::new(curve, ctx) };
    refine_and_select(&r, hints, matched)
}

/// Plans a curve, or a curve of curves, over a few plain dimensions. `None`
/// for other compositions.
fn plan_boxes(curve: &ComposedCurve, ctx: &Ctx, hints: &RangeComputeHints, matched: u128) -> Option<Result<Plan>> {
    if curve.leaves.len() > boxes::MOST {
        return None;
    }
    let kinds: Vec<_> = (curve.leaves.iter().zip(&ctx.leaves).zip(&ctx.inner_flat))
        .map(|((d, &may), &must)| [(0, d.cells() - 1), may, must])
        .collect();
    let plain = curve.components.iter().all(|c| matches!(c, Component::Dimension(_)));
    let single = match &curve.kind {
        _ if !plain => None,
        Kind::Combinator { raw: None, schedule } => {
            Some((Steps::Spans(*schedule), kinds.iter().map(|k| k[0]).collect()))
        }
        Kind::Combinator { raw: Some(raw), .. } | Kind::Transform { curve: raw, .. } => {
            raw.tree().and_then(IndexTree::shortcut).map(|s| (s.0, padded_region(raw.as_ref())))
        }
        Kind::Opaque { .. } => None,
    };
    match single {
        Some((steps, full)) => boxes::plan(steps, &full, &kinds, hints, matched),
        None => {
            let nest = Nest::of(curve)?;
            boxes::plan(Steps::Nested(&nest), &nest.full, &kinds, hints, matched)
        }
    }
}

/// A skip-scan matcher for `query` on `curve`. Opaque curves are matched
/// through their own ranges, planned with default hints.
pub(crate) fn matcher<'a>(curve: &'a ComposedCurve, query: &[(f64, f64)], predicate: Predicate) -> Result<Matcher<'a>> {
    let hints = RangeComputeHints::default();
    let Some(ctx) = context(curve, query, predicate, &hints, false)? else {
        return Ok(Matcher::none());
    };
    if curve.is_opaque() {
        return Ok(Matcher::over(HullPlanner.plan(curve, query, &hints)?));
    }
    Ok(Matcher::new(ComposedRefine::new(curve, ctx)))
}

/// The tree planner with every child's state built, as before lazy splits
/// (for tests).
#[cfg(test)]
pub(crate) fn plan_eager(curve: &ComposedCurve, query: &[(f64, f64)], predicate: Predicate, hints: &RangeComputeHints) -> Result<Plan> {
    let Some(ctx) = context(curve, query, predicate, hints, false)? else {
        return Ok(Plan { ranges: Vec::new(), stats: PlanStats::default() });
    };
    let matched = curve.matched(&ctx, 0);
    if curve.is_opaque() {
        return plan(curve, query, predicate, hints, false);
    }
    let r = ComposedRefine { eager: true, weigher: Weigher::of(curve)?, ..ComposedRefine::new(curve, ctx) };
    refine_and_select(&r, hints, matched)
}

/// Tree-planner entry point used by tests to force oracle classification.
#[cfg(test)]
pub(crate) fn plan_forcing_oracle(curve: &ComposedCurve, query: &[(f64, f64)], hints: &RangeComputeHints) -> Result<Plan> {
    plan(curve, query, Predicate::Intersects, hints, true)
}
