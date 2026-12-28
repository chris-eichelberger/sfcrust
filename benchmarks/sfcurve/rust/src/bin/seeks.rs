//! Counts the ranges of every timed plan: `seeks <data folder>`. Nothing here is timed.
//!
//! It prints the curve, setting, data set, number of the box, ranges returned, and ranges once touching ones are
//! joined, with tabs between. This crate splits a range where `contained` changes, though a store can scan both parts
//! with one seek. SFCurve never returns ranges that touch.

use sfcurve::geo::{HilbertCurve2D, SpaceFillingCurve2D, ZCurve2D};
use sfcurve::{Algorithm, Curve, IndexRange, OrdinalBox, RangeComputeHints, ZCurve};

const SETS: [&str; 6] = ["uniform", "cities", "gps_tracks", "roads", "sensor_grid", "bursts"];

/// Reads rows of `K` numbers.
fn read<const K: usize>(file: String) -> Vec<[f64; K]> {
    std::fs::read(file)
        .unwrap()
        .chunks_exact(8 * K)
        .map(|row| std::array::from_fn(|i| f64::from_le_bytes(row[i * 8..i * 8 + 8].try_into().unwrap())))
        .collect()
}

/// The cell of a point on a raw curve.
fn cell(point: [f64; 3], bits: u32) -> [u64; 3] {
    let n = (1i64 << bits) as f64;
    let ordinal = |u: f64| ((u * n) as i64).clamp(0, (1i64 << bits) - 1) as u64;
    [ordinal((point[0] + 180.0) / 360.0), ordinal((point[1] + 90.0) / 180.0), ordinal(point[2])]
}

fn main() {
    let folder = std::env::args().nth(1).expect("the folder with the data");
    let (z, hilbert) = (ZCurve2D::new(16).unwrap(), HilbertCurve2D::new(16).unwrap());
    let limit = |m| RangeComputeHints::default().with_max_ranges(m);
    for set in SETS {
        for (i, q) in read::<7>(format!("{folder}/{set}.qry")).iter().step_by(4).enumerate() {
            let show = |curve: &str, setting: &str, ranges: Vec<IndexRange>| {
                let touching = ranges.windows(2).filter(|w| w[0].upper + 1 == w[1].lower).count();
                println!("{curve}\t{setting}\t{set}\t{i}\t{}\t{}", ranges.len(), ranges.len() - touching);
            };
            for (name, bits, dims) in [("Z2", 31, 2), ("Z3", 21, 3)] {
                let curve = ZCurve::new(&vec![bits; dims]).unwrap();
                let (a, b) = (cell([q[0], q[2], q[4]], bits), cell([q[1], q[3], q[5]], bits));
                let bounds: Vec<(u64, u64)> = (0..dims).map(|j| (a[j], b[j])).collect();
                let bounds = OrdinalBox::from_bounds(&bounds).unwrap();
                show(name, "default", curve.ranges(&bounds, &RangeComputeHints::default()).unwrap());
                for m in [16, 64, 256, 1024] {
                    show(name, &format!("max={m}"), curve.ranges(&bounds, &limit(m)).unwrap());
                    let phase1 = limit(m).with_algorithm(Algorithm::Phase1);
                    show(name, &format!("max={m},phase1"), curve.ranges(&bounds, &phase1).unwrap());
                }
            }
            for (name, curve) in [("ZCurve2D", &z as &dyn SpaceFillingCurve2D), ("HilbertCurve2D", &hilbert)] {
                for (setting, hints) in
                    [("default", RangeComputeHints::default()), ("exact", RangeComputeHints::unbounded())]
                {
                    show(name, setting, curve.to_ranges(q[0], q[2], q[1], q[3], Some(&hints)).unwrap());
                }
            }
        }
    }
}
