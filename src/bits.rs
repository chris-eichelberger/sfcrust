//! Bit-level primitives shared by the curves.

/// Mask of the `bits` least-significant bits, saturating at 64.
#[inline]
pub(crate) const fn low_mask(bits: u32) -> u64 {
    if bits >= 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    }
}

/// Left shift that yields 0 instead of panicking for shifts of 64 or more.
#[inline]
pub(crate) const fn shl(x: u64, k: u32) -> u64 {
    if k >= 64 {
        0
    } else {
        x << k
    }
}

/// Right shift that yields 0 instead of panicking for shifts of 64 or more.
#[inline]
pub(crate) const fn shr(x: u64, k: u32) -> u64 {
    if k >= 64 {
        0
    } else {
        x >> k
    }
}

/// Rotates the low `n` bits of `x` right by `k`.
#[inline]
pub(crate) fn rotr(x: u64, k: u32, n: u32) -> u64 {
    debug_assert!((1..=64).contains(&n));
    let x = x & low_mask(n);
    let k = k % n;
    if k == 0 {
        x
    } else {
        ((x >> k) | (x << (n - k))) & low_mask(n)
    }
}

/// Rotates the low `n` bits of `x` left by `k`.
#[inline]
pub(crate) fn rotl(x: u64, k: u32, n: u32) -> u64 {
    rotr(x, n - k % n, n)
}

/// Binary-reflected Gray code.
#[inline]
pub(crate) const fn gray(i: u64) -> u64 {
    i ^ (i >> 1)
}

/// Inverse of [`gray`].
#[inline]
pub(crate) const fn gray_inverse(g: u64) -> u64 {
    let mut i = g;
    i ^= i >> 1;
    i ^= i >> 2;
    i ^= i >> 4;
    i ^= i >> 8;
    i ^= i >> 16;
    i ^= i >> 32;
    i
}

/// Number of trailing one bits.
#[inline]
pub(crate) const fn trailing_set_bits(i: u64) -> u32 {
    (!i).trailing_zeros()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn masks_and_shifts_saturate() {
        assert_eq!(low_mask(0), 0);
        assert_eq!(low_mask(3), 0b111);
        assert_eq!(low_mask(64), u64::MAX);
        assert_eq!(shl(1, 64), 0);
        assert_eq!(shr(u64::MAX, 64), 0);
        assert_eq!(shl(1, 63), 1 << 63);
    }

    #[test]
    fn rotations_are_inverse_and_bounded() {
        for n in 1..=8 {
            for x in 0..(1u64 << n) {
                for k in 0..(2 * n) {
                    let r = rotr(x, k, n);
                    assert!(r <= low_mask(n));
                    assert_eq!(rotl(r, k, n), x);
                }
            }
        }
        assert_eq!(rotr(0b001, 1, 3), 0b100);
        assert_eq!(rotl(0b100, 1, 3), 0b001);
        assert_eq!(rotr(1, 1, 64), 1 << 63);
    }

    #[test]
    fn gray_code_round_trips_and_steps_one_bit() {
        for i in 0..4096u64 {
            assert_eq!(gray_inverse(gray(i)), i);
            assert_eq!((gray(i) ^ gray(i + 1)).count_ones(), 1);
        }
        assert_eq!(gray_inverse(gray(u64::MAX)), u64::MAX);
    }

    #[test]
    fn trailing_set_bits_counts_ones() {
        assert_eq!(trailing_set_bits(0), 0);
        assert_eq!(trailing_set_bits(0b0111), 3);
        assert_eq!(trailing_set_bits(0b1011), 2);
        assert_eq!(trailing_set_bits(u64::MAX), 64);
    }
}
