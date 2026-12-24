//! Static analysis: predicts, from a composition's split schedule alone, how
//! many ranges and how much waste a kind of query costs at each tree depth.
//!
//! **Resolution timeline.** Every split of the composed tree divides one
//! leaf (a Z-order or row-major step, or a section of a Hilbert or Peano
//! parent passed down to its slot). The digits that the first `t` splits
//! assign to each leaf give `r(t)`, the cells it is divided into.
//!
//! **Estimate.** A [`QueryProfile`] gives the fraction of each leaf a query
//! spans. At depth `t` the query keeps an interval of each leaf's cells; the
//! kept depth-`t` cells are their product. The number of ranges is the
//! number of maximal runs of kept cells in index order, counted exactly for
//! the digit order (Hilbert and Peano reflections are ignored). The frontier
//! is the kept cells that straddle the query boundary; about half of each is
//! waste. Extent leaves keep one more cell below the window, since XZ
//! elements reach twice their side upward. Each estimate averages a few
//! query positions.
//!
//! **Range amplification.** The same estimate for a reference layout, one
//! Z-order interleave over the same leaves, puts a number on how much a
//! composition's order costs a workload.

use super::diagnostics::{Diagnostic, DiagnosticKind, Severity};
use super::{Component, ComposedCurve, Kind, Schedule, Tiling};
use crate::error::{Result, SfcError};
use crate::tree::IndexTree;

/// The shape of a kind of query: for each leaf, in [`ComposedCurve::leaves`]
/// order, the fraction of its range the query spans, or `None` if the query
/// leaves it unconstrained.
#[derive(Clone, Debug, PartialEq)]
pub struct QueryProfile {
    spans: Vec<Option<f64>>,
}

impl QueryProfile {
    /// A profile from per-leaf span fractions, each in `(0, 1]`.
    pub fn new(spans: Vec<Option<f64>>) -> Result<Self> {
        if let Some(bad) = spans.iter().flatten().find(|s| !(**s > 0.0 && **s <= 1.0)) {
            return Err(SfcError::InvalidQuery(format!("span fractions lie in (0, 1]; got {bad}")));
        }
        Ok(Self { spans })
    }

    /// The profile of a concrete user-space query on `curve`. A leaf the
    /// query covers entirely counts as unconstrained.
    pub fn of(curve: &ComposedCurve, query: &[(f64, f64)]) -> Result<Self> {
        if query.len() != curve.leaf_count() {
            return Err(SfcError::DimensionMismatch { expected: curve.leaf_count(), actual: query.len() });
        }
        let spans = curve
            .leaves()
            .iter()
            .zip(query)
            .map(|(d, &(lo, hi))| {
                let s = d.share(lo, hi).clamp(1e-12, 1.0);
                (s < 1.0).then_some(s)
            })
            .collect();
        Ok(Self { spans })
    }

    /// The per-leaf span fractions.
    pub fn spans(&self) -> &[Option<f64>] {
        &self.spans
    }
}

/// The predicted cost of stopping refinement at one depth.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Estimate {
    /// Splits from the root.
    pub depth: u32,
    /// Cells each leaf is divided into at this depth.
    pub resolution: Vec<u128>,
    /// Ranges: maximal runs of kept cells.
    pub ranges: f64,
    /// Kept cells straddling the query boundary.
    pub frontier: f64,
    /// Wasted index values: about half of each frontier cell.
    pub waste: f64,
}

/// One digit of the composed index: a split of leaf `.0` into `.1` parts.
type Digit = (usize, u32);

/// A composition reduced to its split schedule.
enum Timeline {
    Leaf { leaf: usize, cells: u128, radix: u32, resolved: u128 },
    Extent { leaves: Vec<usize>, levels: u32, level: u32 },
    Combinator { schedule: Schedule, kids: Vec<Timeline>, resolved: u128 },
    Transform { sections: Vec<Digit>, at: usize, kids: Vec<Timeline>, resolved: u128 },
}

impl Timeline {
    fn of_curve(c: &ComposedCurve, leaf: &mut usize) -> Self {
        let kids: Vec<Timeline> = c.components.iter().map(|k| Self::of_component(k, leaf)).collect();
        let sections = match &c.kind {
            Kind::Transform { curve, .. } => curve.tree().and_then(leftmost_sections),
            _ => None,
        };
        match (&c.kind, sections) {
            (Kind::Combinator { schedule, .. }, _) => Self::Combinator { schedule: *schedule, kids, resolved: 1 },
            (Kind::Transform { .. }, Some(sections)) => Self::Transform { sections, at: 0, kids, resolved: 1 },
            // Opaque curves and trees without sections: modeled as Z-order.
            _ => Self::Combinator { schedule: Schedule::Interleave, kids, resolved: 1 },
        }
    }

    fn of_component(c: &Component, leaf: &mut usize) -> Self {
        let first = *leaf;
        *leaf += c.leaf_count();
        match c {
            Component::Dimension(d) => {
                let cells = u128::from(d.cells());
                let radix = if cells > 1 && super::is_power_of(cells, 3) { 3 } else { 2 };
                Self::Leaf { leaf: first, cells, radix, resolved: 1 }
            }
            Component::Extent(e) => {
                Self::Extent { leaves: (first..*leaf).collect(), levels: e.curve().resolution(), level: 0 }
            }
            // Modeled as an interleaved grid of as many square cells.
            Component::Tiling(t) => {
                let side = tiles_per_side(t);
                let kids = (first..*leaf).map(|leaf| Self::Leaf { leaf, cells: side, radix: 2, resolved: 1 }).collect();
                Self::Combinator { schedule: Schedule::Interleave, kids, resolved: 1 }
            }
            Component::Extremes(_) => unreachable!("leaf_info rejects extremes"),
            Component::Curve(child) => {
                let mut l = first;
                Self::of_curve(child, &mut l)
            }
        }
    }

    /// A flat Z-order interleave over the same leaves: the reference layout.
    fn reference(c: &ComposedCurve) -> Self {
        fn flatten(c: &ComposedCurve, leaf: &mut usize, out: &mut Vec<Timeline>) {
            for k in &c.components {
                match k {
                    Component::Curve(child) => flatten(child, leaf, out),
                    other => out.push(Timeline::of_component(other, leaf)),
                }
            }
        }
        let mut kids = Vec::new();
        flatten(c, &mut 0, &mut kids);
        Self::Combinator { schedule: Schedule::Interleave, kids, resolved: 1 }
    }

    fn size(&self) -> f64 {
        match self {
            Self::Leaf { cells, .. } => *cells as f64,
            Self::Extent { leaves, levels, .. } => 2f64.powi((leaves.len() as u32 * (levels + 1)) as i32),
            Self::Combinator { kids, .. } => kids.iter().map(Self::size).product(),
            Self::Transform { sections, .. } => sections.iter().map(|&(_, r)| f64::from(r)).product(),
        }
    }

    fn resolved(&self) -> f64 {
        match self {
            Self::Leaf { resolved, .. } | Self::Combinator { resolved, .. } | Self::Transform { resolved, .. } => {
                *resolved as f64
            }
            Self::Extent { leaves, level, .. } => 2f64.powi((leaves.len() as u32 * level) as i32),
        }
    }

    fn remaining(&self) -> f64 {
        self.size() / self.resolved()
    }

    /// Performs this node's next split, appending the leaf digits it makes.
    /// Returns its radix, or `None` when nothing is left to split.
    fn step(&mut self, out: &mut Vec<Digit>) -> Option<u32> {
        match self {
            Self::Leaf { leaf, cells, radix, resolved } => {
                if *resolved >= *cells {
                    return None;
                }
                *resolved *= u128::from(*radix);
                out.push((*leaf, *radix));
                Some(*radix)
            }
            Self::Extent { leaves, levels, level } => {
                if *level >= *levels {
                    return None;
                }
                *level += 1;
                out.extend(leaves.iter().map(|&l| (l, 2)));
                Some(1 << leaves.len())
            }
            Self::Combinator { schedule, kids, resolved } => {
                let open = kids.iter().enumerate().filter(|(_, k)| k.remaining() > 1.0);
                let pick = match schedule {
                    Schedule::Interleave => open
                        .fold(None, |best: Option<(usize, f64)>, (j, k)| match best {
                            Some((_, b)) if b > k.remaining() => best,
                            _ => Some((j, k.remaining())),
                        })
                        .map(|(j, _)| j),
                    Schedule::Concat => open.map(|(j, _)| j).next(),
                }?;
                let r = kids[pick].step(out)?;
                *resolved *= u128::from(r);
                Some(r)
            }
            Self::Transform { sections, at, kids, resolved } => {
                let &(slot, radix) = sections.get(*at)?;
                *at += 1;
                kids[slot].advance(radix, out);
                *resolved *= u128::from(radix);
                Some(radix)
            }
        }
    }

    /// Splits until this node has divided by at least `factor` more.
    fn advance(&mut self, factor: u32, out: &mut Vec<Digit>) {
        let target = self.resolved() * f64::from(factor);
        while self.resolved() < target && self.step(out).is_some() {}
    }
}

/// The sections along a tree's leftmost path: the split schedule of a
/// section curve. `None` if the tree is not a section curve.
fn leftmost_sections(tree: &dyn IndexTree) -> Option<Vec<Digit>> {
    let mut node = tree.root();
    let mut out = Vec::new();
    let mut kids = Vec::new();
    while !node.is_leaf() {
        let s = tree.section(&node)?;
        out.push((s.dim, s.radix));
        kids.clear();
        tree.children(&node, &mut kids);
        node = kids[0];
    }
    Some(out)
}

/// Tiles across each side of a tiling's rectangle, were they square.
fn tiles_per_side(t: &Tiling) -> u128 {
    t.curve().live_cells().sqrt().ceil().max(1.0) as u128
}

/// Leaf facts the estimate needs.
struct LeafInfo {
    cells: f64,
    extent: bool,
}

/// Facts for every leaf, depth-first. Fails on extremes: their index does not
/// divide its leaves step by step, so no digit order describes it.
fn leaf_info(c: &ComposedCurve, out: &mut Vec<LeafInfo>) -> Result<()> {
    for k in &c.components {
        match k {
            Component::Dimension(d) => out.push(LeafInfo { cells: d.cells() as f64, extent: false }),
            Component::Extent(e) => {
                out.extend(e.dimensions().iter().map(|d| LeafInfo { cells: d.cells() as f64, extent: true }))
            }
            Component::Tiling(t) => {
                let cells = tiles_per_side(t) as f64;
                out.extend(t.dimensions().iter().map(|_| LeafInfo { cells, extent: false }))
            }
            Component::Extremes(_) => {
                return Err(SfcError::Unsupported(
                    "estimates do not cover extremes components; the statistics of a sample plan give the cost".into(),
                ))
            }
            Component::Curve(child) => leaf_info(child, out)?,
        }
    }
    Ok(())
}

/// Integers in `[lo, hi]`.
fn span(lo: i128, hi: i128) -> i128 {
    (hi - lo + 1).max(0)
}

/// Integers in `[lo, hi]` that are not multiples of `rho`.
fn non_multiples(lo: i128, hi: i128, rho: i128) -> i128 {
    if lo > hi {
        return 0;
    }
    span(lo, hi) - span(lo.div_euclid(rho) + i128::from(lo.rem_euclid(rho) != 0), hi.div_euclid(rho))
}

fn ceil_div(a: i128, b: i128) -> i128 {
    -(-a).div_euclid(b)
}

/// Maximal runs of the product of per-leaf intervals `kept[l]` (cell
/// coordinates) in the index order given by `digits`, most significant first.
fn runs(digits: &[Digit], kept: &[(i128, i128)]) -> f64 {
    let mut place = vec![1i128; kept.len()];
    let mut total: i128 = i128::from(kept.iter().all(|&(a, _)| a == 0));
    for &(owner, radix) in digits.iter().rev() {
        let rho = i128::from(radix);
        let (mut with, mut both) = (1i128, 1i128);
        for (l, &(a, b)) in kept.iter().enumerate() {
            let p = place[l];
            let (n1, n2) = if l == owner {
                (
                    non_multiples(ceil_div(a, p), b.div_euclid(p), rho),
                    non_multiples(ceil_div(a + 1, p), b.div_euclid(p), rho),
                )
            } else {
                (span(ceil_div(a, p), b.div_euclid(p)), span(ceil_div(a, p), (b - p + 1).div_euclid(p)))
            };
            with *= n1;
            both *= n2;
        }
        total += with - both;
        place[owner] *= rho;
    }
    total as f64
}

/// The cells of a leaf divided into `r` that a window (fractions of the
/// leaf, `None` for unconstrained) keeps, and those wholly inside it. At full
/// resolution the two agree: the planner's leaves are exact.
fn cells_kept(info: &LeafInfo, r: u128, window: Option<(f64, f64)>) -> ((i128, i128), (i128, i128)) {
    let last = r as i128 - 1;
    let Some((lo, hi)) = window else { return ((0, last), (0, last)) };
    let r_f = r as f64;
    let resolved = r_f >= info.cells;
    let a = ((lo * r_f).floor() as i128 - i128::from(info.extent && !resolved)).max(0);
    let b = ((hi * r_f).ceil() as i128 - 1).clamp(a, last);
    if resolved {
        ((a, b), (a, b))
    } else {
        ((a, b), ((lo * r_f).ceil() as i128, (hi * r_f).floor() as i128 - 1))
    }
}

/// Predicted ranges of one concrete window (fractions per leaf) at `depth`.
#[cfg(test)]
pub(crate) fn runs_at(c: &ComposedCurve, depth: u32, window: &[Option<(f64, f64)>]) -> f64 {
    let mut leaves = Vec::new();
    leaf_info(c, &mut leaves).expect("no extremes");
    let mut t = Timeline::of_curve(c, &mut 0);
    let mut digits = Vec::new();
    for _ in 0..depth {
        if t.step(&mut digits).is_none() {
            break;
        }
    }
    let mut resolution = vec![1u128; leaves.len()];
    for &(l, r) in &digits {
        resolution[l] *= u128::from(r);
    }
    let kept: Vec<_> = leaves.iter().zip(&resolution).zip(window).map(|((i, &r), &w)| cells_kept(i, r, w).0).collect();
    runs(&digits, &kept)
}

/// Golden-ratio offsets, so that averaged positions avoid aligning with any
/// power of two or three.
const POSITIONS: usize = 8;

fn estimates(mut timeline: Timeline, leaves: &[LeafInfo], profile: &QueryProfile) -> Vec<Estimate> {
    let size = timeline.size();
    let mut digits = Vec::new();
    let mut out = Vec::new();
    let mut depth = 0u32;
    loop {
        let mut resolution = vec![1u128; leaves.len()];
        for &(l, r) in &digits {
            resolution[l] *= u128::from(r);
        }
        let cell_values = size / timeline.resolved();
        let (mut ranges, mut frontier) = (0.0, 0.0);
        for k in 0..POSITIONS {
            let phase = (k as f64 * 0.618_033_988_749_895 + 0.25).fract();
            let mut kept = Vec::with_capacity(leaves.len());
            let (mut all, mut inside) = (1.0, 1.0);
            for ((info, &r), s) in leaves.iter().zip(&resolution).zip(profile.spans()) {
                let window = s.map(|s| {
                    let lo = (1.0 - s) * phase;
                    (lo, lo + s)
                });
                let ((a, b), (ia, ib)) = cells_kept(info, r, window);
                all *= span(a, b) as f64;
                inside *= span(ia, ib) as f64;
                kept.push((a, b));
            }
            ranges += runs(&digits, &kept);
            frontier += all - inside;
        }
        let (ranges, frontier) = (ranges / POSITIONS as f64, frontier / POSITIONS as f64);
        out.push(Estimate { depth, resolution, ranges, frontier, waste: frontier * cell_values / 2.0 });
        if timeline.step(&mut digits).is_none() {
            return out;
        }
        depth += 1;
    }
}

impl ComposedCurve {
    fn check_profile(&self, profile: &QueryProfile) -> Result<Vec<LeafInfo>> {
        if profile.spans().len() != self.leaf_count() {
            return Err(SfcError::DimensionMismatch { expected: self.leaf_count(), actual: profile.spans().len() });
        }
        let mut leaves = Vec::new();
        leaf_info(self, &mut leaves)?;
        Ok(leaves)
    }

    /// The predicted ranges and waste of stopping refinement at each depth,
    /// from the root to full resolution, for queries shaped like `profile`.
    /// Fails for a composition with [`Extremes`](super::Extremes), like every
    /// method here that takes a profile.
    pub fn estimate(&self, profile: &QueryProfile) -> Result<Vec<Estimate>> {
        let leaves = self.check_profile(profile)?;
        Ok(estimates(Timeline::of_curve(self, &mut 0), &leaves, profile))
    }

    /// Predicted ranges for this layout over those of a flat Z-order
    /// interleave of the same leaves, each at the shallowest depth where its
    /// predicted waste falls to the matched volume.
    pub fn range_amplification(&self, profile: &QueryProfile) -> Result<f64> {
        let leaves = self.check_profile(profile)?;
        // Values such a query matches, in leaf cells.
        let matched: f64 = leaves.iter().zip(profile.spans()).map(|(l, s)| (l.cells * s.unwrap_or(1.0)).max(1.0)).product();
        let needed = |e: Vec<Estimate>| {
            e.iter().find(|x| x.waste <= matched).or(e.last()).map_or(1.0, |x| x.ranges.max(1.0))
        };
        let mine = needed(estimates(Timeline::of_curve(self, &mut 0), &leaves, profile));
        let reference = needed(estimates(Timeline::reference(self), &leaves, profile));
        Ok(mine / reference)
    }

    /// The deepest refinement depth whose predicted ranges fit `max_ranges`:
    /// a depth cap for [`RangeComputeHints::with_precision`](crate::RangeComputeHints::with_precision).
    pub fn suggest_precision(&self, profile: &QueryProfile, max_ranges: usize) -> Result<u32> {
        let e = self.estimate(profile)?;
        Ok(e.iter().take_while(|x| x.ranges <= max_ranges as f64).last().map_or(0, |x| x.depth))
    }

    /// Workload diagnostics for queries shaped like `profile`: a
    /// [`DiagnosticKind::RangeAmplification`] warning when this layout is
    /// predicted to need at least [`Self::AMPLIFICATION_LIMIT`] times the
    /// ranges of the reference layout.
    pub fn diagnose(&self, profile: &QueryProfile) -> Result<Vec<Diagnostic>> {
        self.diagnose_with(profile, Self::AMPLIFICATION_LIMIT)
    }

    /// [`diagnose`](Self::diagnose) with a chosen amplification limit.
    pub fn diagnose_with(&self, profile: &QueryProfile, limit: f64) -> Result<Vec<Diagnostic>> {
        let factor = self.range_amplification(profile)?;
        Ok(if factor >= limit {
            vec![Diagnostic {
                severity: Severity::Warning,
                kind: DiagnosticKind::RangeAmplification { factor: factor.round() as u64 },
                path: "$".into(),
                message: format!(
                    "for this query profile the layout is predicted to need {factor:.1} times the ranges of a flat Z-order interleave of its leaves"
                ),
            }]
        } else {
            Vec::new()
        })
    }

    /// Default limit for [`diagnose`](Self::diagnose).
    pub const AMPLIFICATION_LIMIT: f64 = 8.0;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_match_brute_force() {
        // Every product of intervals over a few digit orders, against a scan.
        let orders: Vec<Vec<Digit>> = vec![
            vec![(0, 2), (1, 2), (0, 2), (1, 2), (0, 2), (1, 2)],
            vec![(0, 2), (0, 2), (0, 2), (1, 2), (1, 2)],
            vec![(1, 3), (0, 2), (1, 3), (0, 2), (2, 2)],
            vec![(0, 3), (1, 3), (0, 3), (1, 3)],
        ];
        for digits in orders {
            let leaves = digits.iter().map(|d| d.0).max().unwrap() + 1;
            let mut r = vec![1i128; leaves];
            for &(l, x) in &digits {
                r[l] *= i128::from(x);
            }
            let total: i128 = r.iter().product();
            let decode = |mut i: i128| {
                let mut c = vec![0i128; leaves];
                let mut place = vec![1i128; leaves];
                for &(l, x) in digits.iter().rev() {
                    c[l] += (i % i128::from(x)) * place[l];
                    place[l] *= i128::from(x);
                    i /= i128::from(x);
                }
                c
            };
            let mut rng = crate::testkit::SplitMix64::new(77);
            for _ in 0..200 {
                let kept: Vec<(i128, i128)> = r
                    .iter()
                    .map(|&n| {
                        let (a, b) = (rng.below(n as u64) as i128, rng.below(n as u64) as i128);
                        (a.min(b), a.max(b))
                    })
                    .collect();
                let inside = |i: i128| decode(i).iter().zip(&kept).all(|(&c, &(a, b))| a <= c && c <= b);
                let brute = (0..total).filter(|&i| inside(i) && (i == 0 || !inside(i - 1))).count();
                assert_eq!(runs(&digits, &kept), brute as f64, "{digits:?} {kept:?}");
            }
        }
    }
}
