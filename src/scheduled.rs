//! Curves defined by a bit schedule.
//!
//! Z-order and row-major are both permutations of coordinate bits: the index
//! is the concatenation, most significant first, of `(dimension, bit)` pairs
//! in a fixed schedule. They differ only in the schedule, so they share the
//! codec and the planner. The planner splits one index bit at a time, which
//! halves a box along exactly one dimension.

use crate::bits::low_mask;
use crate::planner::{Corner, Decompose, Node};
use crate::tree::{self, Section};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BitSchedule {
    precisions: Vec<u32>,
    /// `(dimension, bit)` pairs, most significant index bit first.
    steps: Vec<(usize, u32)>,
}

impl BitSchedule {
    pub(crate) fn new(precisions: Vec<u32>, steps: Vec<(usize, u32)>) -> Self {
        debug_assert_eq!(steps.len() as u32, precisions.iter().sum::<u32>());
        Self { precisions, steps }
    }

    pub(crate) fn precisions(&self) -> &[u32] {
        &self.precisions
    }

    pub(crate) fn steps(&self) -> &[(usize, u32)] {
        &self.steps
    }

    pub(crate) fn index(&self, point: &[u64]) -> u64 {
        self.steps.iter().fold(0, |h, &(j, b)| (h << 1) | ((point[j] >> b) & 1))
    }

    pub(crate) fn tree_root(&self) -> tree::Node {
        tree::Node { lo: 0, hi: low_mask(self.index_bits()), state: [0; 4] }
    }

    /// The state is the number of schedule steps already taken.
    pub(crate) fn tree_children(&self, node: &tree::Node, out: &mut Vec<tree::Node>) {
        if !node.is_leaf() {
            let depth = node.state[0];
            tree::split_equal(node, 2, |_| [depth + 1, 0, 0, 0], out);
        }
    }

    pub(crate) fn tree_section(&self, node: &tree::Node) -> Option<Section> {
        (!node.is_leaf()).then(|| Section { dim: self.steps[node.state[0] as usize].0, radix: 2, reversed: false })
    }

    pub(crate) fn full_box(&self) -> Vec<(u64, u64)> {
        self.precisions.iter().map(|&m| (0, low_mask(m))).collect()
    }

    pub(crate) fn invert(&self, index: u64, point: &mut [u64]) {
        let n = self.steps.len();
        point.fill(0);
        for (k, &(j, b)) in self.steps.iter().enumerate() {
            point[j] |= ((index >> (n - 1 - k)) & 1) << b;
        }
    }
}

impl Decompose for BitSchedule {
    /// Position in the schedule of the next bit to split on.
    type State = usize;

    fn index_bits(&self) -> u32 {
        self.steps.len() as u32
    }

    fn root<C: Corner>(&self) -> Node<usize, C> {
        Node {
            lo: C::new(self.precisions.iter().map(|_| 0)),
            hi: C::new(self.precisions.iter().map(|&m| low_mask(m))),
            lower: 0,
            free_bits: self.index_bits(),
            state: 0,
        }
    }

    fn split<C: Corner>(&self, node: &Node<usize, C>, out: &mut Vec<Node<usize, C>>) {
        let (j, b) = self.steps[node.state];
        let free_bits = node.free_bits - 1;

        let mut low = Node { free_bits, state: node.state + 1, ..node.clone() };
        low.hi.as_mut()[j] &= !(1 << b);

        let mut high = Node { free_bits, state: node.state + 1, ..node.clone() };
        high.lo.as_mut()[j] |= 1 << b;
        high.lower |= 1 << free_bits;

        out.push(low);
        out.push(high);
    }
}

/// Implements [`Curve`](crate::Curve) for a struct with a `schedule: BitSchedule` field.
macro_rules! impl_scheduled_curve {
    ($ty:ty, $family:expr) => {
        impl $crate::curve::Curve for $ty {
            fn family(&self) -> $crate::curve::CurveFamily {
                $family
            }

            fn precisions(&self) -> &[u32] {
                self.schedule.precisions()
            }

            fn index(&self, point: &[u64]) -> $crate::Result<u64> {
                $crate::curve::check_point(self.precisions(), point)?;
                Ok(self.schedule.index(point))
            }

            fn invert(&self, index: u64) -> $crate::Result<Vec<u64>> {
                let mut point = vec![0; self.dims()];
                self.invert_into(index, &mut point)?;
                Ok(point)
            }

            fn invert_into(&self, index: u64, point: &mut [u64]) -> $crate::Result<()> {
                $crate::curve::check_index(self.total_bits(), index)?;
                $crate::curve::check_len(self.dims(), point.len())?;
                self.schedule.invert(index, point);
                Ok(())
            }

            fn tree(&self) -> Option<&dyn $crate::tree::IndexTree> {
                Some(self)
            }

            fn ranges(
                &self,
                query: &$crate::curve::OrdinalBox,
                hints: &$crate::range::RangeComputeHints,
            ) -> $crate::Result<Vec<$crate::range::IndexRange>> {
                match hints.algorithm {
                    $crate::range::Algorithm::Phase1 => $crate::planner::plan(&self.schedule, self.precisions(), query, hints),
                    _ => Ok($crate::engine::plan(self, query, hints)?.ranges),
                }
            }
        }

        impl $crate::tree::IndexTree for $ty {
            fn size(&self) -> u128 {
                1u128 << $crate::curve::Curve::total_bits(self)
            }

            fn root(&self) -> $crate::tree::Node {
                self.schedule.tree_root()
            }

            fn children(&self, node: &$crate::tree::Node, out: &mut Vec<$crate::tree::Node>) {
                self.schedule.tree_children(node, out)
            }

            fn region(&self, node: &$crate::tree::Node) -> $crate::tree::Region {
                $crate::tree::section_region(self, self.schedule.full_box(), node)
            }

            fn section(&self, node: &$crate::tree::Node) -> Option<$crate::tree::Section> {
                self.schedule.tree_section(node)
            }

            fn shortcut(&self) -> Option<$crate::boxes::Shortcut<'_>> {
                Some($crate::boxes::Shortcut($crate::boxes::Steps::Bits(self.schedule.steps())))
            }
        }
    };
}

pub(crate) use impl_scheduled_curve;
