//! Index trees: the planner's view of a curve.
//!
//! An index tree is a hierarchy of contiguous runs of index values. The root
//! covers every value, each node's children split its run into consecutive
//! runs in index order, and leaves are single values. Every node has a region
//! that bounds where the records with those index values lie.
//!
//! Section curves (Z-order, row-major, compact Hilbert) also describe each
//! step as a split of one dimension into equal parts, which lets a planner
//! track regions incrementally instead of asking for them.

use crate::curve::Curve;
use crate::error::{Result, SfcError};

/// A node of an index tree: the inclusive run `lo..=hi` plus curve-specific
/// state. Four words of state are enough for the built-in curves.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Node {
    /// First index value in the run.
    pub lo: u64,
    /// Last index value in the run, inclusive.
    pub hi: u64,
    /// Curve-specific cursor.
    pub state: [u64; 4],
}

// A run always holds at least one value, so `is_empty` would always be false.
#[allow(clippy::len_without_is_empty)]
impl Node {
    /// Number of index values in the run.
    pub const fn len(&self) -> u128 {
        (self.hi - self.lo) as u128 + 1
    }

    /// Whether the run is a single index value.
    pub const fn is_leaf(&self) -> bool {
        self.lo == self.hi
    }

    /// Whether the run contains `index`.
    pub const fn contains(&self, index: u64) -> bool {
        self.lo <= index && index <= self.hi
    }
}

/// Where the records of a node can lie.
#[derive(Clone, Debug, PartialEq)]
pub enum Region {
    /// Exactly the records whose ordinals fall in these inclusive intervals,
    /// one per dimension.
    Exact(Vec<(u64, u64)>),
    /// Records that are boxes of ordinals, as in XZ ordering: each record's
    /// lower corner lies in `anchor` and the whole record lies in `extent`,
    /// one inclusive interval per dimension. Extents of different nodes may
    /// overlap.
    Bound {
        /// Where records' lower corners lie.
        anchor: Vec<(u64, u64)>,
        /// Where records lie.
        extent: Vec<(u64, u64)>,
    },
}

/// One step of a section curve: the node's run is split into `radix` equal
/// parts, which divide dimension `dim` into `radix` equal parts. With
/// `reversed`, the first part of the run is the last part of the dimension.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Section {
    /// Dimension that the step divides.
    pub dim: usize,
    /// Number of parts.
    pub radix: u32,
    /// Whether index order runs against the dimension's order.
    pub reversed: bool,
}

/// A curve's index hierarchy.
pub trait IndexTree: Send + Sync {
    /// Number of index values, which may be `2^64`.
    fn size(&self) -> u128;

    /// The node covering every index value.
    fn root(&self) -> Node;

    /// Appends the children of `node` to `out`, in index order. Their runs
    /// partition the node's run. A leaf has no children.
    fn children(&self, node: &Node, out: &mut Vec<Node>);

    /// The region holding the records of `node`.
    fn region(&self, node: &Node) -> Region;

    /// For section curves, how the next step splits `node`; `None` for a leaf
    /// or a curve that is not a section curve.
    fn section(&self, node: &Node) -> Option<Section> {
        let _ = node;
        None
    }

    /// How a built-in curve divides its cells, which spares planners the
    /// nodes. Other curves have nothing to give here.
    #[doc(hidden)]
    fn shortcut(&self) -> Option<crate::boxes::Shortcut<'_>> {
        None
    }
}

/// Splits `node` into `radix` equal runs, with child `k`'s state given by
/// `state(k)`.
pub(crate) fn split_equal(node: &Node, radix: u32, state: impl Fn(u32) -> [u64; 4], out: &mut Vec<Node>) {
    // Most splits are in two, which needs no wide divisions.
    if radix == 2 {
        let middle = node.lo + (node.hi - node.lo) / 2;
        out.push(Node { lo: node.lo, hi: middle, state: state(0) });
        out.push(Node { lo: middle + 1, hi: node.hi, state: state(1) });
        return;
    }
    let part = node.len() / u128::from(radix);
    debug_assert_eq!(part * u128::from(radix), node.len());
    for k in 0..radix {
        let lo = u128::from(node.lo) + part * u128::from(k);
        out.push(Node { lo: lo as u64, hi: (lo + part - 1) as u64, state: state(k) });
    }
}

/// The part of `interval` that child `k` of a `section` step covers.
pub(crate) fn section_part(interval: (u64, u64), section: Section, k: usize) -> (u64, u64) {
    let (a, b) = interval;
    if section.radix == 2 {
        let middle = a + (b - a) / 2;
        return if section.reversed == (k == 0) { (middle + 1, b) } else { (a, middle) };
    }
    let width = (u128::from(b) - u128::from(a) + 1) / u128::from(section.radix);
    let part = if section.reversed { section.radix as usize - 1 - k } else { k } as u128;
    let start = u128::from(a) + part * width;
    (start as u64, (start + width - 1) as u64)
}

/// Derives a section curve's region for `node` by descending from the root
/// and applying each step's section to `full`, the box of the whole curve.
pub(crate) fn section_region(tree: &dyn IndexTree, mut region: Vec<(u64, u64)>, node: &Node) -> Region {
    let mut current = tree.root();
    let mut children = Vec::new();
    while current.len() > node.len() {
        let section = tree.section(&current).expect("an inner node of a section curve has a section");
        children.clear();
        tree.children(&current, &mut children);
        let k = children.iter().position(|c| c.contains(node.lo)).expect("children partition the run");
        region[section.dim] = section_part(region[section.dim], section, k);
        current = children[k];
    }
    debug_assert_eq!((current.lo, current.hi), (node.lo, node.hi), "node is not in this tree");
    Region::Exact(region)
}

/// Checks a curve's index tree against the curve along `paths` random
/// root-to-leaf paths, with `seed` choosing them. At every node on a path:
///
/// - children are in index order and partition the node's run, and only
///   single values are leaves;
/// - an exact region holds as many cells as the run has values;
/// - a few sampled indices of the run invert to points inside the region,
///   and index back to themselves;
/// - a section, if the tree gives one, divides the region the way the
///   children's regions say.
///
/// Custom curves should call this from their tests;
/// [`ComposedCurve::with_curve`](crate::compose::ComposedCurve::with_curve)
/// runs a short version in debug builds. Fails with
/// [`SfcError::InvalidTree`] if the curve has no tree or a check fails.
pub fn verify(curve: &dyn Curve, paths: usize, seed: u64) -> Result<()> {
    let fail = |why: String| Err(SfcError::InvalidTree(why));
    let Some(tree) = curve.tree() else { return fail(format!("the {} curve has no index tree", curve.family().name())) };
    if tree.size() != curve.size() {
        return fail(format!("tree size {} differs from curve size {}", tree.size(), curve.size()));
    }
    let root = tree.root();
    if root.lo != 0 || root.len() != tree.size() {
        return fail(format!("root covers {}..={}, not the whole index", root.lo, root.hi));
    }
    let mut state = seed;
    let mut next = move || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };
    let mut kids = Vec::new();
    for _ in 0..paths {
        let mut node = root;
        loop {
            let region = tree.region(&node);
            if let Region::Exact(r) = &region {
                if r.len() != curve.dims() {
                    return fail(format!("region of {}..={} has {} dimensions, not {}", node.lo, node.hi, r.len(), curve.dims()));
                }
                let volume = r.iter().try_fold(1u128, |acc, &(a, b)| (a <= b).then(|| acc * (u128::from(b - a) + 1)));
                if volume != Some(node.len()) {
                    return fail(format!("region {r:?} does not hold the {} values of {}..={}", node.len(), node.lo, node.hi));
                }
                for _ in 0..3 {
                    let h = node.lo + (u128::from(next()) % node.len()) as u64;
                    let p = curve.invert(h)?;
                    if !p.iter().zip(r).all(|(&v, &(a, b))| a <= v && v <= b) {
                        return fail(format!("index {h} inverts to {p:?}, outside its node's region {r:?}"));
                    }
                    if curve.index(&p)? != h {
                        return fail(format!("index {h} inverts to {p:?}, which indexes elsewhere"));
                    }
                }
            }
            kids.clear();
            tree.children(&node, &mut kids);
            if kids.is_empty() {
                if node.len() != 1 {
                    return fail(format!("leaf {}..={} holds more than one value", node.lo, node.hi));
                }
                break;
            }
            let mut at = u128::from(node.lo);
            for k in &kids {
                if u128::from(k.lo) != at || k.hi < k.lo {
                    return fail(format!("children of {}..={} do not partition it in order", node.lo, node.hi));
                }
                at = u128::from(k.hi) + 1;
            }
            if at != u128::from(node.hi) + 1 {
                return fail(format!("children of {}..={} stop at {}", node.lo, node.hi, at - 1));
            }
            if let (Some(s), Region::Exact(r)) = (tree.section(&node), &region) {
                if kids.len() != s.radix as usize || s.dim >= r.len() {
                    return fail(format!("section {s:?} of {}..={} does not match its {} children", node.lo, node.hi, kids.len()));
                }
                for (k, child) in kids.iter().enumerate() {
                    let mut expected = r.clone();
                    expected[s.dim] = section_part(r[s.dim], s, k);
                    if tree.region(child) != Region::Exact(expected.clone()) {
                        return fail(format!("child {k} of {}..={} does not have the region its section gives, {expected:?}", node.lo, node.hi));
                    }
                }
            }
            node = kids[(next() % kids.len() as u64) as usize];
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::{self, SplitMix64};
    use crate::{CompactHilbertCurve, Curve, RowMajorCurve, ZCurve};

    fn curves(shape: &[u32]) -> Vec<Box<dyn Curve>> {
        vec![
            Box::new(ZCurve::new(shape).unwrap()),
            Box::new(RowMajorCurve::new(shape).unwrap()),
            Box::new(CompactHilbertCurve::new(shape).unwrap()),
        ]
    }

    fn exact(region: Region) -> Vec<(u64, u64)> {
        match region {
            Region::Exact(b) => b,
            Region::Bound { .. } => panic!("built-in curves have exact regions"),
        }
    }

    /// The node's region, split along `section` into part `k` of its radix.
    fn split_box(parent: &[(u64, u64)], section: Section, k: usize) -> Vec<(u64, u64)> {
        let mut b = parent.to_vec();
        let (a, z) = b[section.dim];
        let width = (u128::from(z) - u128::from(a) + 1) / u128::from(section.radix);
        let part = if section.reversed { section.radix as usize - 1 - k } else { k } as u128;
        let start = u128::from(a) + part * width;
        b[section.dim] = (start as u64, (start + width - 1) as u64);
        b
    }

    /// Walks the whole tree, checking every node against brute force.
    fn assert_tree(curve: &dyn Curve) {
        let tree = curve.tree().expect("built-in curves have trees");
        assert_eq!(tree.size(), 1u128 << curve.total_bits());
        let root = tree.root();
        assert_eq!((root.lo, root.len()), (0, tree.size()));
        let mut stack = vec![root];
        let mut children = Vec::new();
        let mut leaves = 0u64;
        while let Some(node) = stack.pop() {
            let region = exact(tree.region(&node));
            let volume: u128 = region.iter().map(|&(a, b)| u128::from(b - a) + 1).product();
            assert_eq!(volume, node.len(), "{curve:?}: region {region:?} is not exact for {node:?}");
            for h in node.lo..=node.hi {
                let p = curve.invert(h).unwrap();
                assert!(p.iter().zip(&region).all(|(&v, &(a, b))| a <= v && v <= b), "{curve:?}: {p:?} outside {region:?}");
            }
            children.clear();
            tree.children(&node, &mut children);
            if node.is_leaf() {
                assert!(children.is_empty() && tree.section(&node).is_none());
                let cell: Vec<u64> = region.iter().map(|&(a, _)| a).collect();
                assert_eq!(curve.index(&cell).unwrap(), node.lo, "{curve:?}: leaf descent disagrees with index");
                leaves += 1;
                continue;
            }
            let section = tree.section(&node).expect("inner nodes have sections");
            assert_eq!(children.len(), section.radix as usize);
            assert_eq!((children[0].lo, children.last().unwrap().hi), (node.lo, node.hi));
            for (k, child) in children.iter().enumerate() {
                assert!(child.lo <= child.hi);
                if k > 0 {
                    assert_eq!(children[k - 1].hi + 1, child.lo, "children are not consecutive");
                }
                assert_eq!(exact(tree.region(child)), split_box(&region, section, k), "{curve:?}: section disagrees");
            }
            stack.extend(children.iter().copied());
        }
        assert_eq!(u128::from(leaves), tree.size());
    }

    #[test]
    fn trees_match_brute_force_on_all_shapes() {
        for shape in testkit::SHAPES {
            for curve in curves(shape) {
                assert_tree(curve.as_ref());
            }
        }
    }

    #[test]
    fn deep_descents_reproduce_index_on_wide_curves() {
        let mut rng = SplitMix64::new(71);
        for shape in [&[32u32, 32][..], &[21, 21, 22], &[16, 16, 16, 16], &[40, 10, 14], &[64], &[1; 64]] {
            for curve in curves(shape) {
                let tree = curve.tree().unwrap();
                for _ in 0..50 {
                    let h = rng.next_u64() & crate::bits::low_mask(curve.total_bits());
                    let mut node = tree.root();
                    let mut children = Vec::new();
                    let mut region = exact(tree.region(&node));
                    while !node.is_leaf() {
                        let section = tree.section(&node).unwrap();
                        children.clear();
                        tree.children(&node, &mut children);
                        let k = children.iter().position(|c| c.contains(h)).unwrap();
                        region = split_box(&region, section, k);
                        node = children[k];
                    }
                    let cell: Vec<u64> = region.iter().map(|&(a, b)| {
                        assert_eq!(a, b);
                        a
                    }).collect();
                    assert_eq!(cell, curve.invert(h).unwrap(), "{curve:?} at {h}");
                    assert_eq!(exact(tree.region(&node)), region);
                }
            }
        }
    }

    #[test]
    fn hilbert_sections_follow_the_u_shape() {
        let c = CompactHilbertCurve::new(&[1, 1]).unwrap();
        let root = c.root();
        // First bit splits x, lower half first; the second splits y, reversed in the upper x half.
        assert_eq!(c.section(&root), Some(Section { dim: 0, radix: 2, reversed: false }));
        let mut kids = Vec::new();
        c.children(&root, &mut kids);
        assert_eq!(c.section(&kids[0]), Some(Section { dim: 1, radix: 2, reversed: false }));
        assert_eq!(c.section(&kids[1]), Some(Section { dim: 1, radix: 2, reversed: true }));
    }

    #[test]
    fn node_helpers() {
        let n = Node { lo: 4, hi: 7, state: [0; 4] };
        assert_eq!(n.len(), 4);
        assert!(n.contains(4) && n.contains(7) && !n.contains(8) && !n.is_leaf());
        assert_eq!(Node { lo: 0, hi: u64::MAX, state: [0; 4] }.len(), 1u128 << 64);
    }

    /// A Z curve whose tree reports regions from a different curve.
    #[derive(Debug)]
    struct Mislabeled {
        inner: crate::ZCurve,
        regions: crate::CompactHilbertCurve,
    }

    impl IndexTree for Mislabeled {
        fn size(&self) -> u128 {
            IndexTree::size(&self.inner)
        }
        fn root(&self) -> Node {
            IndexTree::root(&self.inner)
        }
        fn children(&self, node: &Node, out: &mut Vec<Node>) {
            IndexTree::children(&self.inner, node, out)
        }
        fn region(&self, node: &Node) -> Region {
            IndexTree::region(&self.regions, node)
        }
    }

    impl Curve for Mislabeled {
        fn family(&self) -> crate::CurveFamily {
            crate::CurveFamily::Custom
        }
        fn precisions(&self) -> &[u32] {
            self.inner.precisions()
        }
        fn index(&self, p: &[u64]) -> crate::Result<u64> {
            self.inner.index(p)
        }
        fn invert(&self, i: u64) -> crate::Result<Vec<u64>> {
            self.inner.invert(i)
        }
        fn tree(&self) -> Option<&dyn IndexTree> {
            Some(self)
        }
        fn ranges(&self, q: &crate::OrdinalBox, h: &crate::RangeComputeHints) -> crate::Result<Vec<crate::IndexRange>> {
            self.inner.ranges(q, h)
        }
    }

    #[test]
    fn verify_accepts_built_in_trees_and_rejects_a_wrong_one() {
        for shape in [&[8u32, 8][..], &[3, 5, 7], &[16, 16, 16, 15]] {
            for curve in curves(shape) {
                verify(curve.as_ref(), 50, 1).unwrap();
            }
        }
        verify(&crate::PeanoCurve::new(2, 6).unwrap(), 50, 2).unwrap();
        verify(&crate::PeanoCurve::new(3, 4).unwrap(), 50, 3).unwrap();

        let bad = Mislabeled {
            inner: crate::ZCurve::new(&[4, 4]).unwrap(),
            regions: crate::CompactHilbertCurve::new(&[4, 4]).unwrap(),
        };
        assert!(matches!(verify(&bad, 20, 4), Err(SfcError::InvalidTree(_))));
        if cfg!(debug_assertions) {
            let dims = || vec![crate::Dimension::new("x", 0.0, 1.0, 4).unwrap().into(), crate::Dimension::new("y", 0.0, 1.0, 4).unwrap().into()];
            let composed = crate::compose::ComposedCurve::with_curve(Box::new(bad), dims());
            assert!(matches!(composed, Err(SfcError::InvalidTree(_))));
        }
    }
}
