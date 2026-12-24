//! Short-lived lists that stay off the heap.

/// Calls `f` with a list of `len` default items, which is on the stack unless
/// it is longer than 64. Encoding or decoding a point through a composition
/// takes several such lists, and the allocator would cost more than some
/// curves do.
///
/// An index has 64 bits, so few compositions need more: one that does has an
/// [`Extremes`](crate::compose::Extremes) of 64 columns next to a time.
pub(crate) fn with_list<T: Copy + Default, R>(len: usize, f: impl FnOnce(&mut [T]) -> R) -> R {
    let (mut few, mut many, mut heap);
    let list = match len {
        // Filling the array takes time as well, so most lists get a small one.
        0..=8 => {
            few = [T::default(); 8];
            &mut few[..len]
        }
        9..=64 => {
            many = [T::default(); 64];
            &mut many[..len]
        }
        _ => {
            heap = vec![T::default(); len];
            &mut heap[..]
        }
    };
    f(list)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lists_of_any_length_start_out_blank() {
        for len in (0..=66).chain([200]) {
            // Twice, since the second may get the memory that the first wrote to.
            for _ in 0..2 {
                let sum = with_list(len, |list: &mut [u64]| {
                    assert_eq!(list, vec![0; len]);
                    list.iter_mut().zip(1..).for_each(|(v, k)| *v = k);
                    list.iter().sum::<u64>()
                });
                assert_eq!(sum, (len * (len + 1) / 2) as u64);
            }
        }
    }
}
