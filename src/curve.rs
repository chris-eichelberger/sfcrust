//! The raw-curve abstraction: ordinal vectors in, `u64` indices out.

use std::fmt;

use crate::bits::low_mask;
use crate::error::{Result, SfcError};
use crate::range::{IndexRange, RangeComputeHints};
use crate::tree::IndexTree;
use crate::{CompactHilbertCurve, RowMajorCurve, ZCurve};

/// The families of curves this crate implements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CurveFamily {
    /// Bit-interleaving (Morton) order.
    ZOrder,
    /// Hamilton and Rau-Chaplin's compact Hilbert curve.
    CompactHilbert,
    /// Lexicographic order, first dimension most significant.
    RowMajor,
    /// Peano's curve: each step splits one dimension into thirds.
    Peano,
    /// A user-supplied [`Curve`] implementation.
    Custom,
}

impl CurveFamily {
    /// Builds a curve of this family with the given precision per dimension.
    pub fn build(self, precisions: &[u32]) -> Result<Box<dyn Curve>> {
        Ok(match self {
            Self::ZOrder => Box::new(ZCurve::new(precisions)?),
            Self::CompactHilbert => Box::new(CompactHilbertCurve::new(precisions)?),
            Self::RowMajor => Box::new(RowMajorCurve::new(precisions)?),
            Self::Peano => {
                return Err(SfcError::Composition(
                    "Peano curves are sized in trits; build one with PeanoCurve::new".into(),
                ))
            }
            Self::Custom => {
                return Err(SfcError::Composition(
                    "custom curves cannot be built by family; supply an instance".into(),
                ))
            }
        })
    }

    /// Human-readable name.
    pub const fn name(self) -> &'static str {
        match self {
            Self::ZOrder => "z-order",
            Self::CompactHilbert => "compact Hilbert",
            Self::RowMajor => "row-major",
            Self::Peano => "Peano",
            Self::Custom => "custom",
        }
    }
}

/// A space-filling curve over ordinal coordinates.
///
/// Dimension `j` accepts ordinals in `0..cardinalities()[j]`, which is
/// `2^precisions()[j]` for binary curves; the index lies in `0..size()`.
/// Implementations must be bijections, because composition depends on
/// lossless inversion.
pub trait Curve: fmt::Debug + Send + Sync {
    /// The curve's family.
    fn family(&self) -> CurveFamily;

    /// Bits of precision per dimension.
    fn precisions(&self) -> &[u32];

    /// Number of dimensions.
    fn dims(&self) -> usize {
        self.precisions().len()
    }

    /// Total index bits: enough to hold every index.
    fn total_bits(&self) -> u32 {
        self.precisions().iter().sum()
    }

    /// Number of ordinals per dimension. Binary curves have `2^precision`;
    /// others, such as Peano, override this.
    fn cardinalities(&self) -> Vec<u128> {
        self.precisions().iter().map(|&m| 1u128 << m).collect()
    }

    /// Number of index values: the product of the cardinalities.
    fn size(&self) -> u128 {
        self.cardinalities().iter().product()
    }

    /// Maps an ordinal vector to its index.
    fn index(&self, point: &[u64]) -> Result<u64>;

    /// Maps an index back to its ordinal vector.
    fn invert(&self, index: u64) -> Result<Vec<u64>>;

    /// Like [`invert`](Self::invert), but into `point`, which has one place
    /// per dimension and may hold anything. Compositions decode through this.
    /// It calls `invert` unless a curve overrides it, which saves a list per
    /// index.
    fn invert_into(&self, index: u64, point: &mut [u64]) -> Result<()> {
        let ordinals = self.invert(index)?;
        check_len(self.dims(), point.len())?;
        check_len(point.len(), ordinals.len())?;
        point.copy_from_slice(&ordinals);
        Ok(())
    }

    /// The curve's index tree, if it has one. Curves without a tree can still
    /// be composed, but only as opaque components.
    fn tree(&self) -> Option<&dyn IndexTree> {
        None
    }

    /// Returns sorted, disjoint index ranges that together cover every cell
    /// of `query`. The query is clamped to the curve's extent.
    fn ranges(&self, query: &OrdinalBox, hints: &RangeComputeHints) -> Result<Vec<IndexRange>>;
}

/// An axis-aligned box of ordinals with inclusive bounds.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct OrdinalBox {
    lo: Vec<u64>,
    hi: Vec<u64>,
}

/// How a cell relates to a query box.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Relation {
    Disjoint,
    Contained,
    Overlapping,
}

impl OrdinalBox {
    /// Creates a box from inclusive lower and upper corners.
    pub fn new(lo: Vec<u64>, hi: Vec<u64>) -> Result<Self> {
        if lo.len() != hi.len() {
            return Err(SfcError::DimensionMismatch { expected: lo.len(), actual: hi.len() });
        }
        if lo.is_empty() {
            return Err(SfcError::InvalidQuery("a box needs at least one dimension".into()));
        }
        if let Some(j) = (0..lo.len()).find(|&j| lo[j] > hi[j]) {
            return Err(SfcError::InvalidQuery(format!(
                "dimension {j} has lower bound {} above upper bound {}",
                lo[j], hi[j]
            )));
        }
        Ok(Self { lo, hi })
    }

    /// Creates a box from `(lo, hi)` pairs, one per dimension.
    pub fn from_bounds(bounds: &[(u64, u64)]) -> Result<Self> {
        Self::new(bounds.iter().map(|b| b.0).collect(), bounds.iter().map(|b| b.1).collect())
    }

    /// A box holding a single cell.
    pub fn point(p: &[u64]) -> Result<Self> {
        Self::new(p.to_vec(), p.to_vec())
    }

    /// Lower corner.
    pub fn lo(&self) -> &[u64] {
        &self.lo
    }

    /// Upper corner.
    pub fn hi(&self) -> &[u64] {
        &self.hi
    }

    /// Number of dimensions.
    pub fn dims(&self) -> usize {
        self.lo.len()
    }

    /// Whether the box contains `p`.
    pub fn contains(&self, p: &[u64]) -> bool {
        p.len() == self.dims() && (0..p.len()).all(|j| self.lo[j] <= p[j] && p[j] <= self.hi[j])
    }

    pub(crate) fn relation(&self, lo: &[u64], hi: &[u64]) -> Relation {
        let mut contained = true;
        for j in 0..self.lo.len() {
            if hi[j] < self.lo[j] || lo[j] > self.hi[j] {
                return Relation::Disjoint;
            }
            if lo[j] < self.lo[j] || hi[j] > self.hi[j] {
                contained = false;
            }
        }
        if contained {
            Relation::Contained
        } else {
            Relation::Overlapping
        }
    }

    /// Clamps the box to per-dimension cardinalities; `None` if it lies
    /// entirely outside.
    pub(crate) fn clamp_to_cards(&self, cards: &[u128]) -> Result<Option<Self>> {
        if self.dims() != cards.len() {
            return Err(SfcError::DimensionMismatch { expected: cards.len(), actual: self.dims() });
        }
        let mut hi = self.hi.clone();
        for (j, &c) in cards.iter().enumerate() {
            let max = (c - 1) as u64;
            if self.lo[j] > max {
                return Ok(None);
            }
            hi[j] = hi[j].min(max);
        }
        Ok(Some(Self { lo: self.lo.clone(), hi }))
    }

    /// Clamps the box to a curve's extent; `None` if it lies entirely outside.
    pub(crate) fn clamp_to(&self, precisions: &[u32]) -> Result<Option<Self>> {
        if self.dims() != precisions.len() {
            return Err(SfcError::DimensionMismatch { expected: precisions.len(), actual: self.dims() });
        }
        let mut hi = self.hi.clone();
        for (j, &m) in precisions.iter().enumerate() {
            let max = low_mask(m);
            if self.lo[j] > max {
                return Ok(None);
            }
            hi[j] = hi[j].min(max);
        }
        Ok(Some(Self { lo: self.lo.clone(), hi }))
    }
}

pub(crate) fn validate_precisions(precisions: &[u32]) -> Result<Vec<u32>> {
    if precisions.is_empty() {
        return Err(SfcError::InvalidPrecision("a curve needs at least one dimension".into()));
    }
    if let Some(j) = precisions.iter().position(|&m| m == 0) {
        return Err(SfcError::InvalidPrecision(format!("dimension {j} has zero bits")));
    }
    let total: u64 = precisions.iter().map(|&m| u64::from(m)).sum();
    if total > 64 {
        return Err(SfcError::InvalidPrecision(format!(
            "total precision of {total} bits exceeds the 64-bit index"
        )));
    }
    Ok(precisions.to_vec())
}

pub(crate) fn check_point(precisions: &[u32], point: &[u64]) -> Result<()> {
    if point.len() != precisions.len() {
        return Err(SfcError::DimensionMismatch { expected: precisions.len(), actual: point.len() });
    }
    for (dim, (&value, &m)) in point.iter().zip(precisions).enumerate() {
        let max = low_mask(m);
        if value > max {
            return Err(SfcError::OrdinalOutOfRange { dim, value, max });
        }
    }
    Ok(())
}

pub(crate) fn check_len(expected: usize, actual: usize) -> Result<()> {
    if actual != expected {
        return Err(SfcError::DimensionMismatch { expected, actual });
    }
    Ok(())
}

pub(crate) fn check_index(total_bits: u32, index: u64) -> Result<()> {
    let max = low_mask(total_bits);
    if index > max {
        return Err(SfcError::IndexOutOfRange { index, max });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CompactHilbertCurve, PeanoCurve, RowMajorCurve, ZCurve};

    #[test]
    fn precision_validation() {
        assert!(validate_precisions(&[]).is_err());
        assert!(validate_precisions(&[3, 0]).is_err());
        assert!(validate_precisions(&[32, 33]).is_err());
        assert_eq!(validate_precisions(&[32, 32]).unwrap(), vec![32, 32]);
    }

    #[test]
    fn curves_decode_into_used_lists() {
        for shape in crate::testkit::SHAPES {
            let curves: [Box<dyn Curve>; 4] = [
                Box::new(ZCurve::new(shape).unwrap()),
                Box::new(RowMajorCurve::new(shape).unwrap()),
                Box::new(CompactHilbertCurve::new(shape).unwrap()),
                Box::new(PeanoCurve::new(shape.len(), 2).unwrap()),
            ];
            for c in curves {
                let (dims, size) = (c.dims(), c.size() as u64);
                for h in 0..size {
                    let mut point = vec![u64::MAX; dims];
                    c.invert_into(h, &mut point).unwrap();
                    assert_eq!(point, c.invert(h).unwrap(), "{c:?} at {h}");
                }
                let max = size - 1;
                assert_eq!(c.invert_into(size, &mut vec![0; dims]), Err(SfcError::IndexOutOfRange { index: size, max }));
                for actual in [dims - 1, dims + 1] {
                    let wrong = SfcError::DimensionMismatch { expected: dims, actual };
                    assert_eq!(c.invert_into(max, &mut vec![0; actual]), Err(wrong), "{c:?}");
                }
            }
        }
    }

    #[test]
    fn box_validation_and_relations() {
        assert!(OrdinalBox::new(vec![1], vec![0]).is_err());
        assert!(OrdinalBox::new(vec![], vec![]).is_err());
        assert!(OrdinalBox::new(vec![0, 0], vec![1]).is_err());

        let q = OrdinalBox::from_bounds(&[(2, 5), (0, 3)]).unwrap();
        assert!(q.contains(&[2, 3]) && !q.contains(&[6, 0]) && !q.contains(&[2]));
        assert_eq!(q.relation(&[3, 1], &[4, 2]), Relation::Contained);
        assert_eq!(q.relation(&[0, 0], &[3, 3]), Relation::Overlapping);
        assert_eq!(q.relation(&[6, 0], &[7, 3]), Relation::Disjoint);
        assert_eq!(OrdinalBox::point(&[4, 4]).unwrap().lo(), &[4, 4]);
    }

    #[test]
    fn clamping() {
        let q = OrdinalBox::from_bounds(&[(1, 100), (0, 2)]).unwrap();
        let c = q.clamp_to(&[3, 2]).unwrap().unwrap();
        assert_eq!(c.hi(), &[7, 2]);
        assert!(OrdinalBox::from_bounds(&[(9, 10)]).unwrap().clamp_to(&[3]).unwrap().is_none());
        assert!(q.clamp_to(&[3]).is_err());
    }

    #[test]
    fn point_and_index_checks() {
        assert!(check_point(&[2, 3], &[3, 7]).is_ok());
        assert_eq!(
            check_point(&[2, 3], &[4, 0]),
            Err(SfcError::OrdinalOutOfRange { dim: 0, value: 4, max: 3 })
        );
        assert!(check_point(&[2], &[0, 0]).is_err());
        assert!(check_index(5, 31).is_ok());
        assert!(check_index(5, 32).is_err());
        assert!(check_index(64, u64::MAX).is_ok());
    }

    #[test]
    fn family_build() {
        for f in [CurveFamily::ZOrder, CurveFamily::CompactHilbert, CurveFamily::RowMajor] {
            let c = f.build(&[3, 2]).unwrap();
            assert_eq!(c.family(), f);
            assert_eq!(c.total_bits(), 5);
            assert_eq!(c.dims(), 2);
        }
        assert!(CurveFamily::Custom.build(&[3]).is_err());
        assert_eq!(CurveFamily::CompactHilbert.name(), "compact Hilbert");
    }
}
