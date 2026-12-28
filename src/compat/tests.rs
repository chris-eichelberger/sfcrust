use super::*;
use crate::compose::{Extent, Extremes, Tiling};
use crate::range::Containment;
use crate::testkit::SplitMix64;
use crate::TileSystem;

/// The resolution, a longitude, a latitude, their index, and the point that
/// this decodes to.
type Known = (u32, f64, f64, u64, f64, f64);

/// Printed by SFCurve's `ZCurve2D` (commit 8d993bb).
const Z: [Known; 48] = [
    (1, -77.0365, 38.8977, 0, 0.0, 0.0),
    (1, 0.0, 51.4779, 0, 0.0, 0.0),
    (1, -78.4678, 0.0, 0, 0.0, 0.0),
    (1, 178.4419, -18.1416, 0, 0.0, 0.0),
    (1, -180.0, -90.0, 2, 0.0, -90.0),
    (1, 180.0, 90.0, 1, 180.0, 0.0),
    (1, 180.0, -90.0, 3, 180.0, -90.0),
    (1, -180.0, 90.0, 0, 0.0, 0.0),
    (10, -77.0365, 38.8977, 12, -90.0, 45.0),
    (10, 0.0, 51.4779, 25, 18.0, 45.0),
    (10, -78.4678, 0.0, 38, -90.0, -9.0),
    (10, 178.4419, -18.1416, 105, 162.0, -27.0),
    (10, -180.0, -90.0, 136, -162.0, -90.0),
    (10, 180.0, 90.0, 68, 180.0, 81.0),
    (10, 180.0, -90.0, 204, 180.0, -90.0),
    (10, -180.0, 90.0, 0, -162.0, 81.0),
    (169, -77.0365, 38.8977, 3498, -76.68639053254437, 39.408284023668635),
    (169, 0.0, 51.4779, 6448, 1.1546319456101628E-14, 51.124260355029584),
    (169, -78.4678, 0.0, 9845, -78.81656804733727, -5.773159728050814E-15),
    (169, 178.4419, -18.1416, 27746, 178.93491124260356, -18.106508875739657),
    (169, -180.0, -90.0, 34944, -178.93491124260356, -89.46745562130178),
    (169, 180.0, 90.0, 17472, 178.93491124260356, 89.46745562130178),
    (169, 180.0, -90.0, 52416, 178.93491124260356, -89.46745562130178),
    (169, -180.0, 90.0, 0, -178.93491124260356, 89.46745562130178),
    (65536, -77.0365, 38.8977, 817991095, -77.03887939453125, 38.898468017578125),
    (65536, 0.0, 51.4779, 1244176514, 0.00274658203125, 51.477813720703125),
    (65536, -78.4678, 0.0, 2420114693, -78.46710205078125, -0.001373291015625),
    (65536, 178.4419, -18.1416, 3621188786, 178.44268798828125, -18.142547607421875),
    (65536, -180.0, -90.0, 8589934592, -179.99725341796875, -90.0),
    (65536, 180.0, 90.0, 4294967296, 180.0, 89.99862670898438),
    (65536, 180.0, -90.0, 12884901888, 180.0, -90.0),
    (65536, -180.0, 90.0, 0, -179.99725341796875, 89.99862670898438),
    (1073741824, -77.0365, 38.8977, 219577812846636386, -77.03650010749698, 38.89769998379052),
    (1073741824, 0.0, 51.4779, 333981089924295330, 1.6763806343078613E-7, 51.47789997048676),
    (1073741824, -78.4678, 0.0, 649644591205929300, -78.46779992803931, -8.381903171539307E-8),
    (1073741824, 178.4419, -18.1416, 972055463058667915, 178.44189992174506, -18.141600033268332),
    (1073741824, -180.0, -90.0, 2305843009213693952, -179.99999983236194, -90.0),
    (1073741824, 180.0, 90.0, 1152921504606846976, 180.0, 89.99999991618097),
    (1073741824, 180.0, -90.0, 3458764513820540928, 180.0, -90.0),
    (1073741824, -180.0, 90.0, 0, -179.99999983236194, 89.99999991618097),
    (2147483647, -77.0365, 38.8977, 878311251386545545, -77.03649997573183, 38.89770000190367),
    (2147483647, 0.0, 51.4779, 567310023292616669, 3.903127820947816E-17, 51.47789999445803),
    (2147483647, -78.4678, 0.0, 1061349692014587898, -78.46779996457873, -1.951563910473908E-17),
    (2147483647, 178.4419, -18.1416, 3888221852234671660, 178.44190000483854, -18.141600041716174),
    (2147483647, -180.0, -90.0, 3074457345618258602, -179.99999991618097, -90.0),
    (2147483647, 180.0, 90.0, 1537228672809129301, 180.0, 89.99999995809048),
    (2147483647, 180.0, -90.0, 4611686018427387903, 180.0, -90.0),
    (2147483647, -180.0, 90.0, 0, -179.99999991618097, 89.99999995809048),
];

/// Printed by SFCurve's `HilbertCurve2D` (commit 8d993bb).
const HILBERT: [Known; 40] = [
    (1, -77.0365, 38.8977, 0, -180.0, -90.0),
    (1, 0.0, 51.4779, 0, -180.0, -90.0),
    (1, -78.4678, 0.0, 0, -180.0, -90.0),
    (1, 178.4419, -18.1416, 0, -180.0, -90.0),
    (1, -180.0, -90.0, 0, -180.0, -90.0),
    (1, 180.0, 90.0, 2, 180.0, 90.0),
    (1, 180.0, -90.0, 3, 180.0, -90.0),
    (1, -180.0, 90.0, 1, -180.0, 90.0),
    (4, -77.0365, 38.8977, 118, -84.0, 30.0),
    (4, 0.0, 51.4779, 112, -12.0, 42.0),
    (4, -78.4678, 0.0, 47, -84.0, -6.0),
    (4, 178.4419, -18.1416, 199, 156.0, -30.0),
    (4, -180.0, -90.0, 0, -180.0, -90.0),
    (4, 180.0, 90.0, 170, 180.0, 90.0),
    (4, 180.0, -90.0, 255, 180.0, -90.0),
    (4, -180.0, 90.0, 85, -180.0, 90.0),
    (16, -77.0365, 38.8977, 1976972476, -77.04005493247882, 38.89631494621196),
    (16, 0.0, 51.4779, 1874787012, -0.002746623941419557, 51.47585259784847),
    (16, -78.4678, 0.0, 801108208, -78.46829938200962, -0.0013733119707097785),
    (16, 178.4419, -18.1416, 3284333321, 178.43991760128176, -18.142824444953078),
    (16, -180.0, -90.0, 0, -180.0, -90.0),
    (16, 180.0, 90.0, 2863311530, 180.0, 90.0),
    (16, 180.0, -90.0, 4294967295, 180.0, -90.0),
    (16, -180.0, 90.0, 1431655765, -180.0, 90.0),
    (31, -77.0365, 38.8977, 2122758032325947547, -77.03650005955086, 38.897699959994156),
    (31, 0.0, 51.4779, 2013037225604109647, -8.381903171539307E-8, 51.47789995254851),
    (31, -78.4678, 0.0, 860183389469151237, -78.46780004839776, -4.190951585769653E-8),
    (31, 178.4419, -18.1416, 3526526099335504492, 178.4418999210195, -18.14160008362569),
    (31, -180.0, -90.0, 0, -180.0, -90.0),
    (31, 180.0, 90.0, 3074457345618258602, 180.0, 90.0),
    (31, 180.0, -90.0, 4611686018427387903, 180.0, -90.0),
    (31, -180.0, 90.0, 1537228672809129301, -180.0, 90.0),
    (32, -77.0365, 38.8977, 8491032129303790189, -77.03650008352392, 38.89769997189234),
    (32, 0.0, 51.4779, 8052148902416438588, -4.190951585769653E-8, 51.477899961517636),
    (32, -78.4678, 0.0, 3440733557876604949, -78.46780007203756, -2.0954757928848267E-8),
    (32, 178.4419, -18.1416, 14106104397342017975, 178.4418999213823, -18.141600016537495),
    (32, -180.0, -90.0, 0, -180.0, -90.0),
    (32, 180.0, 90.0, 12297829382473034410, 180.0, 90.0),
    (32, 180.0, -90.0, 18446744073709551615, 180.0, -90.0),
    (32, -180.0, 90.0, 6148914691236517205, -180.0, 90.0),
];

/// Both curves with `bits` bits; the Z-order one has `extra` more cells.
fn curves(bits: u32, extra: u32) -> Vec<Box<dyn Compat>> {
    vec![Box::new(ZCurve2D::new((1 << bits) + extra).unwrap()), Box::new(HilbertCurve2D::new(bits).unwrap())]
}

trait Compat: SpaceFillingCurve2D {
    fn inner(&self) -> &ComposedCurve;
}

impl Compat for ZCurve2D {
    fn inner(&self) -> &ComposedCurve {
        self.composed()
    }
}

impl Compat for HilbertCurve2D {
    fn inner(&self) -> &ComposedCurve {
        self.composed()
    }
}

#[test]
fn indexes_and_points_are_sfcurves() {
    let z = |n| Box::new(ZCurve2D::new(n).unwrap()) as Box<dyn Compat>;
    let hilbert = |n| Box::new(HilbertCurve2D::new(n).unwrap()) as Box<dyn Compat>;
    for (known, new) in [(&Z[..], &z as &dyn Fn(u32) -> Box<dyn Compat>), (&HILBERT, &hilbert)] {
        for &(resolution, x, y, index, px, py) in known {
            let c = new(resolution);
            assert_eq!(c.to_index(x, y), index, "({x}, {y}) at {resolution}");
            assert_eq!(c.to_point(index).unwrap(), (px, py), "{index} at {resolution}");
            assert_eq!(c.inner().index(&[x, y]).unwrap(), index, "({x}, {y}) at {resolution}");
            assert_eq!(c.inner().invert(index).unwrap(), [px, py], "{index} at {resolution}");
        }
    }
}

#[test]
fn resolution_limits() {
    assert!(ZCurve2D::new(0).is_err() && ZCurve2D::new(1 << 31).is_err());
    assert!(HilbertCurve2D::new(0).is_err() && HilbertCurve2D::new(33).is_err());
    assert_eq!(ZCurve2D::new(65_536).unwrap().composed().total_bits(), 34);
    assert_eq!(ZCurve2D::new(65_535).unwrap().composed().total_bits(), 32);
    assert_eq!(ZCurve2D::new(i32::MAX as u32).unwrap().composed().total_bits(), 62);
    assert_eq!(HilbertCurve2D::new(32).unwrap().composed().total_bits(), 64);
}

#[test]
fn values_out_of_bounds_go_to_the_nearest_cell() {
    for c in curves(4, 0) {
        let inf = f64::INFINITY;
        assert_eq!(c.to_index(500.0, 500.0), c.to_index(180.0, 90.0));
        assert_eq!(c.to_index(-inf, -inf), c.to_index(-180.0, -90.0));
        assert_eq!(c.to_index(180.0f64.next_up(), 95.0), c.to_index(180.0, 90.0));
        assert!(c.inner().index(&[180.5, 0.0]).is_err());
    }
}

#[test]
fn cells_that_no_point_has_are_refused() {
    let z = ZCurve2D::new(4).unwrap();
    let live = (0..64).filter(|&i| z.to_point(i).is_ok()).count();
    assert_eq!(live, 25);
    assert_eq!(z.to_point(63), Err(SfcError::DeadCell(63)));
    assert!(matches!(z.to_point(64), Err(SfcError::IndexOutOfRange { index: 64, max: 63 })));
    assert!(z.composed().invert(63).is_err());
}

/// Coordinates that could go wrong: cell edges and their neighbors, the ends,
/// zero, and random ones.
fn values(d: &Dimension, rng: &mut SplitMix64) -> Vec<f64> {
    let mut out = vec![d.min(), d.max(), 0.0, -0.0];
    for _ in 0..12 {
        let (lo, hi) = d.cell(rng.below(d.cells()));
        out.extend([lo, hi, lo.next_up(), hi.next_down(), d.min() + rng.unit() * (d.max() - d.min())]);
    }
    out.iter().map(|v| v.clamp(d.min(), d.max())).collect()
}

#[test]
fn ranges_cover_the_box_and_certify_only_what_is_inside() {
    let mut rng = SplitMix64::new(83);
    let (mut inside_seen, mut contained_seen) = (0, 0);
    for (bits, extra) in [(1, 0), (2, 1), (3, 0), (5, 17), (8, 0), (16, 0), (20, 3)] {
        for c in curves(bits, extra) {
            let [lon, lat] = c.inner().leaves()[..] else { unreachable!() };
            for round in 0..60 {
                let (xs, ys) = (values(lon, &mut rng), values(lat, &mut rng));
                let mut pick = |v: &[f64]| {
                    let (a, b) = (v[rng.below(v.len() as u64) as usize], v[rng.below(v.len() as u64) as usize]);
                    (a.min(b), a.max(b))
                };
                let ((x0, x1), (y0, y1)) = (pick(&xs), pick(&ys));
                let hints = match round % 4 {
                    0 if bits < 9 => RangeComputeHints::unbounded(),
                    1 => RangeComputeHints::default().with_max_ranges(8),
                    2 => RangeComputeHints::default().with_containment(Containment::Ordinal),
                    _ => RangeComputeHints::default(),
                };
                let ranges = c.to_ranges(x0, y0, x1, y1, Some(&hints)).unwrap();
                assert!(ranges.windows(2).all(|w| w[0].upper < w[1].lower));
                // Values beyond the ends are stored in the cells there.
                let beyond = |v: &[f64]| [v, &[-1e9, 1e9, f64::NAN]].concat();
                for &x in &beyond(&xs) {
                    for &y in &beyond(&ys) {
                        let index = c.to_index(x, y);
                        let inside = x0 <= x && x <= x1 && y0 <= y && y <= y1;
                        let range = ranges.iter().find(|r| r.contains(index));
                        assert!(range.is_some() || !inside, "{:?}: ({x}, {y}) is missing", c.inner());
                        if round % 4 != 2 && range.is_some_and(|r| r.contained) {
                            assert!(inside, "{:?}: ({x}, {y}) is certified", c.inner());
                            contained_seen += 1;
                        }
                        inside_seen += inside as usize;
                    }
                }
            }
        }
    }
    assert!(inside_seen > 10_000 && contained_seen > 1_000, "{inside_seen} {contained_seen}");
}

#[test]
fn exact_ranges_read_only_cells_the_box_touches() {
    for (bits, extra) in [(3, 0), (3, 2), (4, 0)] {
        for c in curves(bits, extra) {
            let (x0, y0, x1, y1) = (-100.0, -90.0, 180.0, 33.0);
            let ranges = c.to_ranges(x0, y0, x1, y1, Some(&RangeComputeHints::unbounded())).unwrap();
            let mut touched = 0;
            for index in 0..c.inner().size() as u64 {
                let Ok(cell) = c.inner().invert_cells(index) else { continue };
                // Edges that belong to the next cell don't count: ask the index.
                let [(a, b), (s, n)] = cell[..] else { unreachable!() };
                let touches = [(x0.max(a), y0.max(s)), (x0.max(a), y1.min(n)), (x1.min(b), y0.max(s)), (x1.min(b), y1.min(n))]
                    .iter()
                    .any(|&(x, y)| x0 <= x && x <= x1 && y0 <= y && y <= y1 && c.to_index(x, y) == index);
                assert_eq!(ranges.iter().any(|r| r.contains(index)), touches, "{:?}: {index}", c.inner());
                touched += touches as usize;
            }
            assert!(touched > 20);
        }
    }
}

#[test]
fn compose_with_other_dimensions() {
    let mut rng = SplitMix64::new(89);
    let hour = || Dimension::with_cells("hour", 0.0, 168.0, 168).unwrap();
    let nested = [ZCurve2D::new(1 << 10).unwrap().into_composed(), HilbertCurve2D::new(10).unwrap().into_composed()];
    let alone: [Box<dyn Compat>; 2] =
        [Box::new(ZCurve2D::new(1 << 10).unwrap()), Box::new(HilbertCurve2D::new(10).unwrap())];
    for (inner, alone) in nested.into_iter().zip(alone) {
        let size = inner.size() as u64;
        let c = ComposedCurve::row_major(vec![hour().into(), inner.into()]).unwrap();
        for _ in 0..200 {
            let (h, x, y) = (rng.below(168), rng.unit() * 360.0 - 180.0, rng.unit() * 180.0 - 90.0);
            let index = c.index(&[h as f64 + 0.5, x, y]).unwrap();
            assert_eq!(index, h * size + alone.to_index(x, y));
            let query = [(h as f64, h as f64 + 0.9), ((x - 5.0).max(-180.0), x), (y, (y + 5.0).min(90.0))];
            assert!(c.ranges(&query, None).unwrap().iter().any(|r| r.contains(index)));
        }
    }
}

#[test]
fn components_that_need_rising_cells_refuse_these() {
    let z = ZCurve2D::new(8).unwrap();
    let dims: Vec<Dimension> = z.composed().leaves().into_iter().cloned().collect();
    let [x, y] = &dims[..] else { unreachable!() };
    let errors = [
        Extent::new(dims.clone()).unwrap_err(),
        Extremes::new(dims.clone()).unwrap_err(),
        Tiling::new(TileSystem::Gosper, 2, x.clone(), y.clone()).unwrap_err(),
    ];
    for e in errors {
        assert!(e.to_string().contains("SFCurve-compatible"), "{e}");
    }
}
