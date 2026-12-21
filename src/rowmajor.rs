//! Row-major (lexicographic) curves.

use crate::curve::{validate_precisions, CurveFamily};
use crate::error::Result;
use crate::scheduled::{impl_scheduled_curve, BitSchedule};

/// Lexicographic order: the index concatenates the coordinates, dimension 0
/// most significant. Box queries that do not span the trailing dimensions
/// fragment into many ranges.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RowMajorCurve {
    schedule: BitSchedule,
}

impl RowMajorCurve {
    /// Creates a row-major curve with `precisions[j]` bits for dimension `j`.
    pub fn new(precisions: &[u32]) -> Result<Self> {
        let p = validate_precisions(precisions)?;
        let steps = (0..p.len()).flat_map(|j| (0..p[j]).rev().map(move |b| (j, b))).collect();
        Ok(Self { schedule: BitSchedule::new(p, steps) })
    }
}

impl_scheduled_curve!(RowMajorCurve, CurveFamily::RowMajor);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::{self, SplitMix64};
    use crate::{Curve, IndexRange, OrdinalBox, RangeComputeHints};

    #[test]
    fn known_values() {
        let c = RowMajorCurve::new(&[2, 3]).unwrap();
        assert_eq!(c.index(&[1, 2]).unwrap(), 0b01_010);
        assert_eq!(c.index(&[3, 7]).unwrap(), 31);
        assert_eq!(c.invert(10).unwrap(), vec![1, 2]);
    }

    #[test]
    fn bijective_on_all_shapes() {
        for shape in testkit::SHAPES {
            testkit::assert_bijection(&RowMajorCurve::new(shape).unwrap());
        }
    }

    #[test]
    fn full_rows_are_contiguous_and_partial_rows_fragment() {
        let c = RowMajorCurve::new(&[3, 3]).unwrap();
        let full = OrdinalBox::from_bounds(&[(2, 4), (0, 7)]).unwrap();
        assert_eq!(c.ranges(&full, &RangeComputeHints::unbounded()).unwrap(), vec![IndexRange::covered(16, 39)]);
        let partial = OrdinalBox::from_bounds(&[(2, 4), (1, 2)]).unwrap();
        let r = c.ranges(&partial, &RangeComputeHints::unbounded()).unwrap();
        assert_eq!(r, vec![IndexRange::covered(17, 18), IndexRange::covered(25, 26), IndexRange::covered(33, 34)]);
    }

    #[test]
    fn ranges_are_exact_and_budgets_hold() {
        let mut rng = SplitMix64::new(17);
        for shape in testkit::SHAPES {
            let c = RowMajorCurve::new(shape).unwrap();
            for _ in 0..30 {
                let q = testkit::random_box(&mut rng, shape);
                testkit::assert_ranges(&c, &q, &c.ranges(&q, &RangeComputeHints::unbounded()).unwrap(), true);
                let r = c.ranges(&q, &RangeComputeHints::unbounded().with_max_ranges(2)).unwrap();
                assert!(r.len() <= 2);
                testkit::assert_ranges(&c, &q, &r, false);
            }
        }
    }
}
