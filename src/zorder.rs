//! Z-order (Morton) curves.

use crate::curve::{validate_precisions, CurveFamily};
use crate::error::Result;
use crate::scheduled::{impl_scheduled_curve, BitSchedule};

/// An N-dimensional Z-order curve with per-dimension precision.
///
/// Bits are interleaved level by level from the most significant. Within a
/// level, dimension 0 takes the least significant position, so with equal
/// precisions this matches [`Z2`] and [`Z3`]. A dimension with fewer bits joins
/// the interleave once the levels reach its precision.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ZCurve {
    schedule: BitSchedule,
}

impl ZCurve {
    /// Creates a Z-order curve with `precisions[j]` bits for dimension `j`.
    pub fn new(precisions: &[u32]) -> Result<Self> {
        let precisions = validate_precisions(precisions)?;
        let p = &precisions;
        let levels = *p.iter().max().expect("validated non-empty");
        let steps = (0..levels)
            .rev()
            .flat_map(|level| (0..p.len()).rev().filter(move |&j| p[j] > level).map(move |j| (j, level)))
            .collect();
        Ok(Self { schedule: BitSchedule::new(precisions, steps) })
    }
}

impl_scheduled_curve!(ZCurve, CurveFamily::ZOrder);

/// A 2-D Z-order value over two 32-bit coordinates, using constant-time bit
/// spreading. `x` takes the even bits.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Z2(pub u64);

impl Z2 {
    /// Interleaves `x` and `y`.
    pub const fn new(x: u32, y: u32) -> Self {
        Self(spread2(x) | (spread2(y) << 1))
    }

    /// Recovers `(x, y)`.
    pub const fn decode(self) -> (u32, u32) {
        (compact2(self.0), compact2(self.0 >> 1))
    }
}

/// A 3-D Z-order value over three 21-bit coordinates. Higher input bits are
/// discarded. `x` takes bits `0, 3, 6, ...`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Z3(pub u64);

impl Z3 {
    /// Bits per coordinate.
    pub const BITS: u32 = 21;

    /// Interleaves the low 21 bits of `x`, `y` and `z`.
    pub const fn new(x: u32, y: u32, z: u32) -> Self {
        Self(spread3(x) | (spread3(y) << 1) | (spread3(z) << 2))
    }

    /// Recovers `(x, y, z)`.
    pub const fn decode(self) -> (u32, u32, u32) {
        (compact3(self.0), compact3(self.0 >> 1), compact3(self.0 >> 2))
    }
}

const fn spread2(v: u32) -> u64 {
    let mut x = v as u64;
    x = (x | (x << 16)) & 0x0000_FFFF_0000_FFFF;
    x = (x | (x << 8)) & 0x00FF_00FF_00FF_00FF;
    x = (x | (x << 4)) & 0x0F0F_0F0F_0F0F_0F0F;
    x = (x | (x << 2)) & 0x3333_3333_3333_3333;
    (x | (x << 1)) & 0x5555_5555_5555_5555
}

const fn compact2(z: u64) -> u32 {
    let mut x = z & 0x5555_5555_5555_5555;
    x = (x | (x >> 1)) & 0x3333_3333_3333_3333;
    x = (x | (x >> 2)) & 0x0F0F_0F0F_0F0F_0F0F;
    x = (x | (x >> 4)) & 0x00FF_00FF_00FF_00FF;
    x = (x | (x >> 8)) & 0x0000_FFFF_0000_FFFF;
    ((x | (x >> 16)) & 0xFFFF_FFFF) as u32
}

const fn spread3(v: u32) -> u64 {
    let mut x = (v as u64) & 0x1F_FFFF;
    x = (x | (x << 32)) & 0x001F_0000_0000_FFFF;
    x = (x | (x << 16)) & 0x001F_0000_FF00_00FF;
    x = (x | (x << 8)) & 0x100F_00F0_0F00_F00F;
    x = (x | (x << 4)) & 0x10C3_0C30_C30C_30C3;
    (x | (x << 2)) & 0x1249_2492_4924_9249
}

const fn compact3(z: u64) -> u32 {
    let mut x = z & 0x1249_2492_4924_9249;
    x = (x | (x >> 2)) & 0x10C3_0C30_C30C_30C3;
    x = (x | (x >> 4)) & 0x100F_00F0_0F00_F00F;
    x = (x | (x >> 8)) & 0x001F_0000_FF00_00FF;
    x = (x | (x >> 16)) & 0x001F_0000_0000_FFFF;
    ((x | (x >> 32)) & 0x1F_FFFF) as u32
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::{self, SplitMix64};
    use crate::{Curve, OrdinalBox, RangeComputeHints, SfcError};

    #[test]
    fn known_values_2d() {
        let z = ZCurve::new(&[2, 2]).unwrap();
        let expected = [((0, 0), 0), ((1, 0), 1), ((0, 1), 2), ((1, 1), 3), ((2, 0), 4), ((3, 3), 15)];
        for ((x, y), h) in expected {
            assert_eq!(z.index(&[x, y]).unwrap(), h);
            assert_eq!(z.invert(h).unwrap(), vec![x, y]);
        }
    }

    #[test]
    fn unequal_precision_puts_wide_dimension_on_top() {
        // Precisions [1, 3]: the top two levels hold only dimension 1.
        let z = ZCurve::new(&[1, 3]).unwrap();
        assert_eq!(z.index(&[0, 0b100]).unwrap(), 0b1000);
        assert_eq!(z.index(&[0, 0b010]).unwrap(), 0b0100);
        assert_eq!(z.index(&[1, 0b000]).unwrap(), 0b0001);
        assert_eq!(z.index(&[0, 0b001]).unwrap(), 0b0010);
    }

    #[test]
    fn bijective_on_all_shapes() {
        for shape in testkit::SHAPES {
            testkit::assert_bijection(&ZCurve::new(shape).unwrap());
        }
    }

    #[test]
    fn z2_and_z3_agree_with_general_curve() {
        let z2c = ZCurve::new(&[32, 32]).unwrap();
        let z3c = ZCurve::new(&[21, 21, 21]).unwrap();
        let mut rng = SplitMix64::new(11);
        for _ in 0..2000 {
            let (x, y) = (rng.next_u64() as u32, rng.next_u64() as u32);
            let z2 = Z2::new(x, y);
            assert_eq!(z2.decode(), (x, y));
            assert_eq!(z2.0, z2c.index(&[x as u64, y as u64]).unwrap());

            let m = (1u32 << Z3::BITS) - 1;
            let (a, b, c) = (rng.next_u64() as u32 & m, rng.next_u64() as u32 & m, rng.next_u64() as u32 & m);
            let z3 = Z3::new(a, b, c);
            assert_eq!(z3.decode(), (a, b, c));
            assert_eq!(z3.0, z3c.index(&[a as u64, b as u64, c as u64]).unwrap());
        }
        assert_eq!(Z3::new(u32::MAX, 0, 0).decode(), ((1 << 21) - 1, 0, 0));
        assert_eq!(Z2::new(u32::MAX, u32::MAX).0, u64::MAX);
    }

    #[test]
    fn full_width_index_round_trips() {
        let z = ZCurve::new(&[32, 32]).unwrap();
        let p = [u32::MAX as u64, 0x1234_5678];
        assert_eq!(z.invert(z.index(&p).unwrap()).unwrap(), p.to_vec());
        assert_eq!(z.invert(u64::MAX).unwrap(), vec![u32::MAX as u64; 2]);
    }

    #[test]
    fn rejects_bad_input() {
        let z = ZCurve::new(&[2, 3]).unwrap();
        assert!(matches!(z.index(&[4, 0]), Err(SfcError::OrdinalOutOfRange { dim: 0, .. })));
        assert!(matches!(z.index(&[0]), Err(SfcError::DimensionMismatch { .. })));
        assert!(matches!(z.invert(32), Err(SfcError::IndexOutOfRange { .. })));
        assert!(ZCurve::new(&[40, 30]).is_err());
    }

    #[test]
    fn unbounded_ranges_are_exact() {
        let mut rng = SplitMix64::new(3);
        for shape in testkit::SHAPES {
            let z = ZCurve::new(shape).unwrap();
            for _ in 0..40 {
                let q = testkit::random_box(&mut rng, shape);
                let r = z.ranges(&q, &RangeComputeHints::unbounded()).unwrap();
                testkit::assert_ranges(&z, &q, &r, true);
            }
        }
    }

    #[test]
    fn budgeted_ranges_are_sound() {
        let mut rng = SplitMix64::new(5);
        for shape in testkit::SHAPES {
            let z = ZCurve::new(shape).unwrap();
            for budget in [1, 2, 3, 7] {
                let q = testkit::random_box(&mut rng, shape);
                let r = z.ranges(&q, &RangeComputeHints::unbounded().with_max_ranges(budget)).unwrap();
                assert!(r.len() <= budget);
                testkit::assert_ranges(&z, &q, &r, false);
            }
        }
    }

    #[test]
    fn aligned_quadrant_is_one_range() {
        let z = ZCurve::new(&[3, 3]).unwrap();
        let q = OrdinalBox::from_bounds(&[(4, 7), (0, 3)]).unwrap();
        assert_eq!(z.ranges(&q, &RangeComputeHints::default()).unwrap(), vec![crate::IndexRange::covered(16, 31)]);
    }
}
