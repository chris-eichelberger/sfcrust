//! Times one curve of this crate: `bench <data folder> <curve> <round> [points|ranges]`.
//!
//! The twin of `scala/Bench.scala`, with the same inputs, loops and output. It prints lines with tabs between:
//!
//! - `P`, round, library, curve, data set, operation, and nanoseconds for each point.
//! - `R`, round, library, curve, data set, setting, number of the box, and nanoseconds for its plan, or `ERR` if SFCurve
//!   fails. Round 1 also counts the ranges, the records in them, and the records that match. These never vary.

use sfcurve::geo::{HilbertCurve2D, SpaceFillingCurve2D, ZCurve2D};
use sfcurve::{Algorithm, Curve, IndexRange, OrdinalBox, RangeComputeHints, ZCurve, Z2, Z3};
use std::hint::black_box;
use std::time::Instant;

const SETS: [&str; 6] = ["uniform", "cities", "gps_tracks", "roads", "sensor_grid", "bursts"];

/// Reads rows of `K` numbers.
fn read<const K: usize>(file: String) -> Vec<[f64; K]> {
    std::fs::read(file)
        .unwrap()
        .chunks_exact(8 * K)
        .map(|row| std::array::from_fn(|i| f64::from_le_bytes(row[i * 8..i * 8 + 8].try_into().unwrap())))
        .collect()
}

/// The cell of a point on a raw curve. For boxes on raw curves, this is part of the time on both sides.
fn cell(point: [f64; 3], bits: u32) -> [u32; 3] {
    let n = (1i64 << bits) as f64;
    let ordinal = |u: f64| ((u * n) as i64).clamp(0, (1i64 << bits) - 1) as u32;
    [ordinal((point[0] + 180.0) / 360.0), ordinal((point[1] + 90.0) / 180.0), ordinal(point[2])]
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

struct Set {
    points: Vec<[f64; 3]>,
    cells: Vec<[u32; 3]>,
    /// The ends of each box: longitude, latitude and time. The seventh number is the kind of box.
    boxes: Vec<[f64; 7]>,
    indexes: Vec<u64>,
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (folder, curve, round) = (&args[1], args[2].as_str(), &args[3]);
    let bits = if curve == "Z3" { 21 } else { 31 };
    let (z, hilbert) = (ZCurve2D::new(16).unwrap(), HilbertCurve2D::new(16).unwrap());
    let raw = ZCurve::new(&vec![bits; if curve == "Z3" { 3 } else { 2 }]).unwrap();
    let mut sets: Vec<Set> = SETS
        .iter()
        .map(|name| {
            let points = read::<3>(format!("{folder}/{name}.pts"));
            Set {
                cells: points.iter().map(|p| cell(*p, bits)).collect(),
                points,
                boxes: read::<7>(format!("{folder}/{name}.qry")).into_iter().step_by(4).collect(),
                indexes: vec![],
            }
        })
        .collect();

    // Points: a tenth of a second to warm up, then the median of 7 passes over each set.
    let mut out = vec![0u64; sets[0].points.len()];
    let mut decoded = vec![0f64; out.len()];
    macro_rules! time_points {
        ($operation:literal, $pass:expr) => {
            if args.get(4).map_or(true, |part| part != "ranges") {
                let mut pass = $pass;
                let start = Instant::now();
                let mut i = 0;
                while start.elapsed().as_millis() < 100 {
                    pass(&sets[i % 6]);
                    i += 1
                }
                for (set, name) in sets.iter().zip(SETS) {
                    let times = (0..7)
                        .map(|_| {
                            let t = Instant::now();
                            pass(set);
                            t.elapsed().as_nanos() as f64 / set.points.len() as f64
                        })
                        .collect();
                    println!("P\t{round}\tsfcrust\t{curve}\t{name}\t{}\t{:.4}", $operation, median(times));
                }
            }
        };
    }
    macro_rules! each {
        ($from:ident, $to:ident, $convert:expr) => {
            |set: &Set| {
                for (to, from) in $to.iter_mut().zip(black_box(&set.$from)) {
                    *to = $convert(from)
                }
                black_box(&$to);
            }
        };
    }
    match curve {
        "Z2" => time_points!("encode", each!(cells, out, |k: &[u32; 3]| Z2::new(k[0], k[1]).0)),
        "Z3" => time_points!("encode", each!(cells, out, |k: &[u32; 3]| Z3::new(k[0], k[1], k[2]).0)),
        "ZCurve2D" => time_points!("encode", each!(points, out, |p: &[f64; 3]| z.to_index(p[0], p[1]))),
        _ => time_points!("encode", each!(points, out, |p: &[f64; 3]| hilbert.to_index(p[0], p[1]))),
    }
    for set in &mut sets {
        set.indexes = (0..set.points.len())
            .map(|i| {
                let (k, p) = (set.cells[i], set.points[i]);
                match curve {
                    "Z2" => Z2::new(k[0], k[1]).0,
                    "Z3" => Z3::new(k[0], k[1], k[2]).0,
                    "ZCurve2D" => z.to_index(p[0], p[1]),
                    _ => hilbert.to_index(p[0], p[1]),
                }
            })
            .collect()
    }
    match curve {
        "Z2" => time_points!(
            "decode",
            each!(indexes, out, |index: &u64| {
                let d = Z2(*index).decode();
                d.0 as u64 + d.1 as u64
            })
        ),
        "Z3" => time_points!(
            "decode",
            each!(indexes, out, |index: &u64| {
                let d = Z3(*index).decode();
                d.0 as u64 + d.1 as u64 + d.2 as u64
            })
        ),
        "ZCurve2D" => time_points!(
            "decode",
            each!(indexes, decoded, |index: &u64| {
                let d = z.to_point(*index).unwrap();
                d.0 + d.1
            })
        ),
        _ => time_points!(
            "decode",
            each!(indexes, decoded, |index: &u64| {
                let d = hilbert.to_point(*index).unwrap();
                d.0 + d.1
            })
        ),
    }
    if args.get(4).is_some_and(|part| part == "points") {
        return;
    }

    // Plans. The order of the settings changes with each round. max=1024 is the default, so round 1 alone has it.
    let mut settings: Vec<(String, RangeComputeHints)> = vec![("default".into(), RangeComputeHints::default())];
    if curve == "Z2" || curve == "Z3" {
        for limit in [16, 64, 256, 1024] {
            settings.push((format!("max={limit}"), RangeComputeHints::default().with_max_ranges(limit)));
            settings.push((
                format!("max={limit},phase1"),
                RangeComputeHints::default().with_max_ranges(limit).with_algorithm(Algorithm::Phase1),
            ));
        }
    } else {
        settings.push(("exact".into(), RangeComputeHints::unbounded()))
    }
    let number: usize = round.parse().unwrap();
    if number > 1 {
        settings.retain(|s| s.0 != "max=1024");
        let n = settings.len();
        settings.rotate_left((number - 1) % n)
    }
    for (setting, hints) in &settings {
        let plan = |q: &[f64; 7]| -> Vec<IndexRange> {
            match curve {
                "ZCurve2D" => z.to_ranges(q[0], q[2], q[1], q[3], Some(hints)).unwrap(),
                "HilbertCurve2D" => hilbert.to_ranges(q[0], q[2], q[1], q[3], Some(hints)).unwrap(),
                _ => {
                    let (a, b) = (cell([q[0], q[2], q[4]], bits), cell([q[1], q[3], q[5]], bits));
                    let bounds: Vec<(u64, u64)> = (0..raw.dims()).map(|j| (a[j] as u64, b[j] as u64)).collect();
                    raw.ranges(&OrdinalBox::from_bounds(&bounds).unwrap(), hints).unwrap()
                }
            }
        };
        let start = Instant::now();
        let mut i = 0;
        let all: Vec<&[f64; 7]> = sets.iter().flat_map(|set| &set.boxes).collect();
        while start.elapsed().as_millis() < 100 {
            black_box(plan(all[i * 7 % all.len()]));
            i += 1
        }
        for (set, name) in sets.iter().zip(SETS) {
            let mut times = vec![vec![]; set.boxes.len()];
            let start = Instant::now();
            let mut pass = 0;
            while pass < (if number > 1 { 1 } else { 2 }) || (pass < 50 && start.elapsed().as_millis() < 120) {
                for (i, q) in set.boxes.iter().enumerate() {
                    let t = Instant::now();
                    let ranges = plan(black_box(q));
                    let elapsed = t.elapsed();
                    black_box(&ranges);
                    drop(ranges);
                    times[i].push(elapsed.as_nanos() as f64)
                }
                pass += 1
            }
            let mut sorted = set.indexes.clone();
            if round == "1" {
                sorted.sort_unstable()
            }
            for (i, (q, times)) in set.boxes.iter().zip(times).enumerate() {
                let counts = if round == "1" {
                    let ranges = plan(q);
                    let read: usize = ranges
                        .iter()
                        .map(|r| sorted.partition_point(|x| *x <= r.upper) - sorted.partition_point(|x| *x < r.lower))
                        .sum();
                    let (a, b) = (cell([q[0], q[2], q[4]], bits), cell([q[1], q[3], q[5]], bits));
                    let by_cell = curve == "Z2" || curve == "Z3";
                    let matched = (0..set.points.len())
                        .filter(|&j| {
                            if by_cell {
                                (0..raw.dims()).all(|d| a[d] <= set.cells[j][d] && set.cells[j][d] <= b[d])
                            } else {
                                let p = set.points[j];
                                q[0] <= p[0] && p[0] <= q[1] && q[2] <= p[1] && p[1] <= q[3]
                            }
                        })
                        .count();
                    format!("{}\t{read}\t{matched}", ranges.len())
                } else {
                    "\t\t".into()
                };
                println!("R\t{round}\tsfcrust\t{curve}\t{name}\t{setting}\t{i}\t{}\t{counts}", median(times));
            }
        }
    }
}
