//! Looks for records that this crate's plans miss: `check <data folder> [threads]`. The twin of `scala/Check.scala`.
//!
//! It plans every box of every data set, and compares each plan with a search through all records. A line of output is
//! one curve, data set and setting. Its columns are in [`HEADER`]:
//!
//! - `errors`: boxes that couldn't be planned.
//! - `boxes_with_misses`, `matches`, `missed`: records in the boxes, and those of them that no range covers.
//! - `missed_at_end`: missed records in the last row or column of the box's cells.
//! - `missed_inside`: missed records that aren't on the border of the box.
//! - `contained_outside`: records in ranges marked `contained` that aren't in the box.
//! - `contained_outside_cells`: the same, but not even in the cells that the box touches.
//! - `unordered`, `over_limit`, `most_ranges`: plans with ranges out of order or too many of them, and the most ranges.
//! - `read`: records in all ranges.
//! - `wrong_cells`: records whose index doesn't decode to their cell.
//! - `digest`: a digest of the index values of all records, to compare the libraries.
//!
//! The setting `CONTROL` drops the last range of each plan, which shows that the check notices misses.

use sfcurve::geo::{HilbertCurve2D, SpaceFillingCurve2D, ZCurve2D};
use sfcurve::{Curve, Dimension, IndexRange, OrdinalBox, RangeComputeHints, Result, ZCurve, Z2, Z3};
use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};
use std::sync::Mutex;

const HEADER: &str = "library\tcurve\tset\tsetting\tboxes\terrors\tboxes_with_misses\tmatches\tmissed\tmissed_at_end\t\
    missed_inside\tcontained_outside\tcontained_outside_cells\tunordered\tover_limit\tmost_ranges\tread\twrong_cells\t\
    digest\tmessage";
const LARGE: [&str; 6] = ["uniform", "cities", "gps_tracks", "roads", "sensor_grid", "bursts"];
const SMALL: [&str; 4] = ["all16x16", "all8x8x8", "edges_aligned", "edges_random"];

/// A longitude, a latitude and a time.
type Point = [f64; 3];
/// The lowest and highest longitude, latitude and time, and the kind of box.
type Query = [f64; 7];
type Cell = [i64; 3];

/// Reads rows of `K` numbers.
fn read<const K: usize>(file: String) -> Vec<[f64; K]> {
    std::fs::read(file)
        .unwrap()
        .chunks_exact(8 * K)
        .map(|row| std::array::from_fn(|i| f64::from_le_bytes(row[i * 8..i * 8 + 8].try_into().unwrap())))
        .collect()
}

trait Tested {
    /// Whether a record is in a box if its cell is. Raw curves know only cells.
    fn by_cell(&self) -> bool;
    fn cell(&self, p: &Point) -> Cell;
    fn index(&self, p: &Point) -> u64;
    /// Whether an index leads back to its cell.
    fn decodes(&self, index: u64, cell: &Cell) -> bool;
    fn plan(&self, q: &Query, hints: &RangeComputeHints) -> Result<Vec<IndexRange>>;
}

/// `Z2` or `Z3`.
struct Raw {
    curve: ZCurve,
    bits: u32,
}

impl Tested for Raw {
    fn by_cell(&self) -> bool {
        true
    }

    fn cell(&self, p: &Point) -> Cell {
        let n = (1i64 << self.bits) as f64;
        let ordinal = |u: f64| ((u * n) as i64).clamp(0, (1i64 << self.bits) - 1);
        let time = if self.curve.dims() == 3 { ordinal(p[2]) } else { 0 };
        [ordinal((p[0] + 180.0) / 360.0), ordinal((p[1] + 90.0) / 180.0), time]
    }

    fn index(&self, p: &Point) -> u64 {
        let [x, y, t] = self.cell(p).map(|v| v as u32);
        if self.curve.dims() == 3 {
            Z3::new(x, y, t).0
        } else {
            Z2::new(x, y).0
        }
    }

    fn decodes(&self, index: u64, cell: &Cell) -> bool {
        let decoded = if self.curve.dims() == 3 {
            let (x, y, t) = Z3(index).decode();
            [x, y, t]
        } else {
            let (x, y) = Z2(index).decode();
            [x, y, 0]
        };
        // The planner's curve must agree with `Z2` and `Z3` as well.
        let ordinals = cell.map(|v| v as u64);
        decoded.map(i64::from) == *cell && self.curve.index(&ordinals[..self.curve.dims()]).unwrap() == index
    }

    fn plan(&self, q: &Query, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        let (a, b) = (self.cell(&[q[0], q[2], q[4]]), self.cell(&[q[1], q[3], q[5]]));
        let bounds: Vec<(u64, u64)> = (0..self.curve.dims()).map(|j| (a[j] as u64, b[j] as u64)).collect();
        self.curve.ranges(&OrdinalBox::from_bounds(&bounds)?, hints)
    }
}

/// `ZCurve2D` or `HilbertCurve2D`.
struct LonLat {
    curve: Box<dyn SpaceFillingCurve2D>,
    longitude: Dimension,
    latitude: Dimension,
}

impl Tested for LonLat {
    fn by_cell(&self) -> bool {
        false
    }

    fn cell(&self, p: &Point) -> Cell {
        [self.longitude.ordinal_lenient(p[0]) as i64, self.latitude.ordinal_lenient(p[1]) as i64, 0]
    }

    fn index(&self, p: &Point) -> u64 {
        self.curve.to_index(p[0], p[1])
    }

    fn decodes(&self, index: u64, cell: &Cell) -> bool {
        let (x, y) = self.curve.to_point(index).unwrap();
        self.cell(&[x, y, 0.0]) == *cell
    }

    fn plan(&self, q: &Query, hints: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        self.curve.to_ranges(q[0], q[2], q[1], q[3], Some(hints))
    }
}

/// A curve with the resolution used for the large or the small sets.
fn curve(name: &str, large: bool) -> Box<dyn Tested> {
    let raw = |dims: usize, bits: u32| Raw { curve: ZCurve::new(&vec![bits; dims]).unwrap(), bits };
    let bits = if large { 16 } else { 4 };
    let lon_lat = |curve: Box<dyn SpaceFillingCurve2D>| LonLat {
        curve,
        longitude: Dimension::longitude(bits).unwrap(),
        latitude: Dimension::latitude(bits).unwrap(),
    };
    match name {
        "Z2" => Box::new(raw(2, if large { 31 } else { 4 })),
        "Z3" => Box::new(raw(3, if large { 21 } else { 3 })),
        "ZCurve2D" => Box::new(lon_lat(Box::new(ZCurve2D::new(bits).unwrap()))),
        _ => Box::new(lon_lat(Box::new(HilbertCurve2D::new(bits).unwrap()))),
    }
}

/// Plans all boxes and returns the columns of [`HEADER`] that follow the setting.
fn check(curve: &dyn Tested, points: &[Point], boxes: &[Query], limit: Option<usize>, control: bool) -> String {
    let hints = limit.map_or(RangeComputeHints::unbounded(), |m| RangeComputeHints::default().with_max_ranges(m));
    let mut records: Vec<(u64, Point, Cell)> = points.iter().map(|p| (curve.index(p), *p, curve.cell(p))).collect();
    let digest = records.iter().fold(0xcbf29ce484222325u64, |d, r| (d ^ r.0).wrapping_mul(0x100000001b3));
    let wrong_cells = records.iter().filter(|r| !curve.decodes(r.0, &r.2)).count();
    records.sort_by_key(|r| r.0);

    let (mut errors, mut message) = (0, String::new());
    let (mut boxes_with_misses, mut matches, mut missed, mut missed_at_end, mut missed_inside) = (0, 0, 0, 0, 0);
    let (mut contained_outside, mut contained_outside_cells) = (0, 0);
    let (mut unordered, mut over_limit, mut most_ranges, mut read) = (0, 0, 0, 0);
    for q in boxes {
        let (a, b) = (curve.cell(&[q[0], q[2], q[4]]), curve.cell(&[q[1], q[3], q[5]]));
        let in_cells = |k: &Cell| (0..3).all(|j| a[j].min(b[j]) <= k[j] && k[j] <= a[j].max(b[j]));
        let in_box = |(_, p, k): &(u64, Point, Cell)| {
            if curve.by_cell() {
                in_cells(k)
            } else {
                q[0] <= p[0] && p[0] <= q[1] && q[2] <= p[1] && p[1] <= q[3]
            }
        };
        let mut ranges = match curve.plan(q, &hints) {
            Ok(ranges) => ranges,
            Err(e) => {
                errors += 1;
                message = e.to_string();
                continue;
            }
        };
        if control {
            ranges.pop();
        }
        most_ranges = most_ranges.max(ranges.len());
        over_limit += limit.is_some_and(|m| ranges.len() > m) as usize;
        unordered += ranges.windows(2).any(|w| w[1].lower <= w[0].upper) as usize;
        ranges.sort_by_key(|r| r.lower);

        let before = missed;
        for r in records.iter().filter(|r| in_box(r)) {
            matches += 1;
            let i = ranges.partition_point(|range| range.lower <= r.0);
            if i == 0 || ranges[i - 1].upper < r.0 {
                let (_, p, k) = r;
                missed += 1;
                missed_at_end += (k[0] == b[0] || k[1] == b[1]) as usize;
                missed_inside += (q[0] < p[0] && p[0] < q[1] && q[2] < p[1] && p[1] < q[3]) as usize;
            }
        }
        boxes_with_misses += (missed > before) as usize;
        for range in &ranges {
            let first = records.partition_point(|r| r.0 < range.lower);
            let end = records.partition_point(|r| r.0 <= range.upper);
            read += end - first;
            if range.contained {
                contained_outside += records[first..end].iter().filter(|r| !in_box(r)).count();
                contained_outside_cells +=
                    records[first..end].iter().filter(|r| !in_box(r) && !in_cells(&r.2)).count();
            }
        }
    }
    format!(
        "{}\t{errors}\t{boxes_with_misses}\t{matches}\t{missed}\t{missed_at_end}\t{missed_inside}\t\
        {contained_outside}\t{contained_outside_cells}\t{unordered}\t{over_limit}\t{most_ranges}\t{read}\t\
        {wrong_cells}\t{digest:016x}\t{message}",
        boxes.len()
    )
}

/// How far the middle of a `ZCurve2D` cell can be from SFCurve's formula for it, in degrees of longitude.
fn farthest_middle() -> f64 {
    let (curve, width) = (ZCurve2D::new(16).unwrap(), 360.0 / 65_536.0);
    let distance = |column: u32| {
        let theirs = f64::from(column) * width - 180.0 + width / 2.0;
        (curve.to_point(curve.to_index(theirs, 0.0)).unwrap().0 - theirs).abs()
    };
    (0..65_536).map(distance).fold(0.0, f64::max)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let folder = args.get(1).expect("the folder with the data");
    let threads = match args.get(2) {
        Some(n) => n.parse().unwrap(),
        None => std::thread::available_parallelism().unwrap().get(),
    };

    let mut jobs: Vec<(&str, &str, String, Option<usize>)> = vec![];
    for set in LARGE.into_iter().chain(SMALL) {
        for name in ["Z2", "Z3", "ZCurve2D", "HilbertCurve2D"] {
            let large = LARGE.contains(&set);
            if !large && (set == "all8x8x8") != (name == "Z3") {
                continue;
            }
            for m in [16, 64, 256, 1024] {
                jobs.push((set, name, format!("max={m}"), Some(m)));
            }
            // On raw curves, a large box has billions of cells on its border: too many to plan it exactly.
            if !large || name.ends_with("2D") {
                jobs.push((set, name, "unbounded".into(), None));
            }
            if set == "cities" {
                jobs.push((set, name, "CONTROL".into(), Some(256)));
            }
        }
    }
    let (next, lines) = (AtomicUsize::new(0), Mutex::new(vec![]));
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                while let Some((set, name, setting, limit)) = jobs.get(next.fetch_add(1, SeqCst)) {
                    let points = read::<3>(format!("{folder}/{set}.pts"));
                    let boxes = read::<7>(format!("{folder}/{set}.qry"));
                    let curve = curve(name, LARGE.contains(set));
                    let counts = check(&*curve, &points, &boxes, *limit, setting == "CONTROL");
                    lines.lock().unwrap().push(format!("sfcrust\t{name}\t{set}\t{setting}\t{counts}"));
                }
            });
        }
    });
    let mut lines = lines.into_inner().unwrap();
    lines.sort();
    let degrees = farthest_middle();
    println!("# The middle of a ZCurve2D cell is at most {:.1} nanometers from SFCurve's formula", degrees * 111.32e12);
    println!("{HEADER}");
    lines.iter().for_each(|line| println!("{line}"));
}
