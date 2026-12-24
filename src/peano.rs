//! Peano curves: each step splits one dimension into thirds.
//!
//! Index digits are trits, taken most significant first and assigned to the
//! dimensions in turn. A digit is reflected (`t -> 2 - t`) when the earlier
//! digits of the other dimensions sum to an odd number, which makes the
//! curve continuous: consecutive indices are neighboring cells.

use crate::curve::{check_len, Curve, CurveFamily, OrdinalBox};
use crate::engine;
use crate::error::{Result, SfcError};
use crate::range::{IndexRange, RangeComputeHints};
use crate::tree::{self, IndexTree, Region, Section};

/// An N-dimensional Peano curve with `levels` trits per dimension, so each
/// dimension has `3^levels` cells.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PeanoCurve {
    dims: usize,
    levels: u32,
    cells: u64,
    /// Bits needed per dimension, for the bit-oriented parts of [`Curve`].
    precisions: Vec<u32>,
}

impl PeanoCurve {
    /// Largest number of trits in an index: `3^40` fits in 64 bits, `3^41`
    /// does not.
    pub const MAX_TRITS: u32 = 40;

    /// Creates a curve over `dims` dimensions of `3^levels` cells each.
    pub fn new(dims: usize, levels: u32) -> Result<Self> {
        if dims == 0 || levels == 0 || dims as u64 * u64::from(levels) > u64::from(Self::MAX_TRITS) {
            return Err(SfcError::InvalidPrecision(format!(
                "a Peano curve needs 1 or more dimensions and levels, with at most {} trits in all; got {dims} x {levels}",
                Self::MAX_TRITS
            )));
        }
        let cells = 3u64.pow(levels);
        let bits = 64 - (cells - 1).leading_zeros();
        Ok(Self { dims, levels, cells, precisions: vec![bits; dims] })
    }

    /// Trits per dimension.
    pub fn levels(&self) -> u32 {
        self.levels
    }

    /// Cells per dimension, `3^levels`.
    pub fn cells(&self) -> u64 {
        self.cells
    }

    fn trits(&self) -> u32 {
        self.dims as u32 * self.levels
    }

    /// Whether dimension `d`'s next digit is reflected, given the parities
    /// of each dimension's digits so far.
    fn reflected(parity: u64, d: usize) -> bool {
        (parity & !(1 << d)).count_ones() % 2 == 1
    }
}

impl Curve for PeanoCurve {
    fn family(&self) -> CurveFamily {
        CurveFamily::Peano
    }

    fn precisions(&self) -> &[u32] {
        &self.precisions
    }

    fn total_bits(&self) -> u32 {
        128 - (Curve::size(self) - 1).leading_zeros()
    }

    fn cardinalities(&self) -> Vec<u128> {
        vec![u128::from(self.cells); self.dims]
    }

    fn size(&self) -> u128 {
        3u128.pow(self.trits())
    }

    fn index(&self, point: &[u64]) -> Result<u64> {
        if point.len() != self.dims {
            return Err(SfcError::DimensionMismatch { expected: self.dims, actual: point.len() });
        }
        if let Some((dim, &value)) = point.iter().enumerate().find(|(_, &v)| v >= self.cells) {
            return Err(SfcError::OrdinalOutOfRange { dim, value, max: self.cells - 1 });
        }
        let mut parity = 0u64;
        let mut h = 0u64;
        for level in (0..self.levels).rev() {
            let scale = 3u64.pow(level);
            for (d, &v) in point.iter().enumerate() {
                let c = (v / scale) % 3;
                let t = if Self::reflected(parity, d) { 2 - c } else { c };
                h = h * 3 + t;
                parity ^= (t & 1) << d;
            }
        }
        Ok(h)
    }

    fn invert(&self, index: u64) -> Result<Vec<u64>> {
        let mut point = vec![0; self.dims];
        self.invert_into(index, &mut point)?;
        Ok(point)
    }

    fn invert_into(&self, index: u64, point: &mut [u64]) -> Result<()> {
        if u128::from(index) >= Curve::size(self) {
            return Err(SfcError::IndexOutOfRange { index, max: (Curve::size(self) - 1) as u64 });
        }
        check_len(self.dims, point.len())?;
        point.fill(0);
        let mut parity = 0u64;
        let mut scale = 3u64.pow(self.trits() - 1);
        for step in 0..self.trits() as usize {
            let d = step % self.dims;
            let t = (index / scale) % 3;
            let c = if Self::reflected(parity, d) { 2 - t } else { t };
            point[d] = point[d] * 3 + c;
            parity ^= (t & 1) << d;
            scale = scale.max(3) / 3;
        }
        Ok(())
    }

    fn tree(&self) -> Option<&dyn IndexTree> {
        Some(self)
    }

    /// Plans through the tree planner: Peano has no bit-level planner.
    fn ranges(&self, query: &OrdinalBox, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        Ok(engine::plan(self, query, hints)?.ranges)
    }
}

impl IndexTree for PeanoCurve {
    fn size(&self) -> u128 {
        Curve::size(self)
    }

    /// The state is the number of trits taken and each dimension's digit
    /// parity so far.
    fn root(&self) -> tree::Node {
        tree::Node { lo: 0, hi: (Curve::size(self) - 1) as u64, state: [0; 4] }
    }

    fn children(&self, node: &tree::Node, out: &mut Vec<tree::Node>) {
        if !node.is_leaf() {
            let [step, parity, ..] = node.state;
            let d = step as usize % self.dims;
            tree::split_equal(node, 3, |k| [step + 1, parity ^ (u64::from(k & 1) << d), 0, 0], out);
        }
    }

    fn region(&self, node: &tree::Node) -> Region {
        tree::section_region(self, vec![(0, self.cells - 1); self.dims], node)
    }

    fn section(&self, node: &tree::Node) -> Option<Section> {
        (!node.is_leaf()).then(|| {
            let [step, parity, ..] = node.state;
            let d = step as usize % self.dims;
            Section { dim: d, radix: 3, reversed: Self::reflected(parity, d) }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::SplitMix64;

    fn points(c: &PeanoCurve) -> Vec<Vec<u64>> {
        (0..c.dims).fold(vec![Vec::new()], |acc, _| {
            acc.into_iter().flat_map(|p| (0..c.cells).map(move |v| [p.clone(), vec![v]].concat())).collect()
        })
    }

    #[test]
    fn construction_limits() {
        assert!(PeanoCurve::new(0, 2).is_err());
        assert!(PeanoCurve::new(2, 0).is_err());
        assert!(PeanoCurve::new(2, 21).is_err());
        let c = PeanoCurve::new(2, 20).unwrap();
        assert_eq!((Curve::size(&c), c.cells(), c.total_bits()), (3u128.pow(40), 3u64.pow(20), 64));
    }

    #[test]
    fn classic_2d_order() {
        // Level 1: the 3x3 serpentine, up the first column, down the second.
        let c = PeanoCurve::new(2, 1).unwrap();
        let path: Vec<Vec<u64>> = (0..9).map(|h| c.invert(h).unwrap()).collect();
        let expected = [[0, 0], [0, 1], [0, 2], [1, 2], [1, 1], [1, 0], [2, 0], [2, 1], [2, 2]];
        assert_eq!(path, expected.map(|p| p.to_vec()).to_vec());
    }

    #[test]
    fn bijective_and_continuous() {
        for (dims, levels) in [(1, 4), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1)] {
            let c = PeanoCurve::new(dims, levels).unwrap();
            let mut seen = vec![false; Curve::size(&c) as usize];
            for p in points(&c) {
                let h = c.index(&p).unwrap();
                assert!(!seen[h as usize]);
                seen[h as usize] = true;
                assert_eq!(c.invert(h).unwrap(), p);
            }
            let mut prev = c.invert(0).unwrap();
            for h in 1..Curve::size(&c) as u64 {
                let p = c.invert(h).unwrap();
                let dist: u64 = p.iter().zip(&prev).map(|(a, b)| a.abs_diff(*b)).sum();
                assert_eq!(dist, 1, "{dims}-D level {levels}: jump at {h}");
                prev = p;
            }
        }
    }

    #[test]
    fn tree_matches_index_on_every_cell() {
        for (dims, levels) in [(2, 2), (3, 1), (2, 3)] {
            let c = PeanoCurve::new(dims, levels).unwrap();
            let mut stack = vec![IndexTree::root(&c)];
            let mut kids = Vec::new();
            while let Some(node) = stack.pop() {
                let Region::Exact(region) = c.region(&node) else { panic!() };
                let volume: u128 = region.iter().map(|&(a, b)| u128::from(b - a) + 1).product();
                assert_eq!(volume, node.len());
                for h in node.lo..=node.hi {
                    let p = c.invert(h).unwrap();
                    assert!(p.iter().zip(&region).all(|(&v, &(a, b))| a <= v && v <= b));
                }
                kids.clear();
                c.children(&node, &mut kids);
                stack.extend(kids.iter().copied());
            }
        }
    }

    #[test]
    fn wide_round_trips_and_exact_plans() {
        let c = PeanoCurve::new(2, 20).unwrap();
        let mut rng = SplitMix64::new(301);
        for _ in 0..500 {
            let p = vec![rng.below(c.cells()), rng.below(c.cells())];
            assert_eq!(c.invert(c.index(&p).unwrap()).unwrap(), p);
        }
        let small = PeanoCurve::new(2, 2).unwrap();
        for _ in 0..50 {
            let (a, b) = (rng.below(9), rng.below(9));
            let (e, f) = (rng.below(9), rng.below(9));
            let q = OrdinalBox::from_bounds(&[(a.min(b), a.max(b)), (e.min(f), e.max(f))]).unwrap();
            let ranges = small.ranges(&q, &RangeComputeHints::unbounded()).unwrap();
            let mut expect: Vec<u64> =
                points(&small).iter().filter(|p| q.contains(p)).map(|p| small.index(p).unwrap()).collect();
            expect.sort_unstable();
            let got: Vec<u64> = ranges.iter().flat_map(|r| {
                assert!(r.contained);
                r.lower..=r.upper
            }).collect();
            assert_eq!(got, expect);
        }
    }
}
