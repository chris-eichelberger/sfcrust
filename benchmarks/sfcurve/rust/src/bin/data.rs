//! Writes the data sets and boxes that both libraries use: `data <folder>`.
//!
//! `<set>.pts` has the longitude, latitude and time of each record. `<set>.qry` has the lowest and highest longitude,
//! latitude and time of each box, and then the kind of box. All are 64-bit floats, little-endian. The seed is fixed, so
//! the files are the same every time.

use std::f64::consts::TAU;
use std::path::Path;

/// Records in each of the six larger sets.
const N: usize = 100_000;

type Point = [f64; 3];
type Query = [f64; 7];

/// SplitMix64.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Spread evenly from 0 to 1.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Normally distributed.
    fn normal(&mut self) -> f64 {
        (-2.0 * (1.0 - self.unit()).ln()).sqrt() * (TAU * self.unit()).cos()
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn anywhere(&mut self) -> Point {
        [longitude(self.unit()), latitude(self.unit()), self.unit()]
    }
}

fn longitude(unit: f64) -> f64 {
    unit * 360.0 - 180.0
}

fn latitude(unit: f64) -> f64 {
    unit * 180.0 - 90.0
}

/// Moves a point that strayed off the map, or past the end of time, to just inside it.
fn on_map(p: Point) -> Point {
    [p[0].clamp(-179.999, 179.999), p[1].clamp(-89.999, 89.999), p[2].clamp(0.0, 0.999999)]
}

fn save(folder: &Path, name: &str, points: &[Point], boxes: &[Query]) {
    let bytes = |v: &mut dyn Iterator<Item = &f64>| v.flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>();
    std::fs::write(folder.join(format!("{name}.pts")), bytes(&mut points.iter().flatten())).unwrap();
    std::fs::write(folder.join(format!("{name}.qry")), bytes(&mut boxes.iter().flatten())).unwrap();
}

/// A small set with a record at every combination of the coordinates, and every box between two of them.
fn save_grid(folder: &Path, name: &str, units: &[f64], times: &[f64]) {
    fn pairs(v: &[f64]) -> Vec<(f64, f64)> {
        (0..v.len()).flat_map(|i| (i..v.len()).map(move |j| (i, j))).map(|(i, j)| (v[i], v[j])).collect()
    }
    let (mut points, mut boxes) = (vec![], vec![]);
    for &x in units {
        for &y in units {
            for &t in times {
                points.push([longitude(x), latitude(y), t]);
            }
        }
    }
    for x in pairs(units) {
        for y in pairs(units) {
            for t in pairs(times) {
                boxes.push([longitude(x.0), longitude(x.1), latitude(y.0), latitude(y.1), t.0, t.1, 0.0]);
            }
        }
    }
    save(folder, name, &points, &boxes);
}

/// The longitude, latitude and size of 300 cities.
fn city_centers(r: &mut Random) -> Vec<(f64, f64, f64)> {
    (0..300).map(|_| (longitude(r.unit()), r.unit() * 120.0 - 55.0, 0.02 + 0.3 * r.unit())).collect()
}

/// Clusters with very different numbers of records: the second city has half as many as the first, the third a third,
/// and so on. Some records are far out.
fn cities(r: &mut Random, centers: &[(f64, f64, f64)]) -> Vec<Point> {
    let sums: Vec<f64> = (0..centers.len())
        .scan(0.0, |sum, k| {
            *sum += 1.0 / (k as f64 + 1.0);
            Some(*sum)
        })
        .collect();
    let last = centers.len() - 1;
    (0..N)
        .map(|_| {
            let v = r.unit() * sums[last];
            let (x, y, size) = centers[sums.partition_point(|&sum| sum < v).min(last)];
            let far = (1.0 - r.unit()).powf(-0.4);
            on_map([x + r.normal() * size * far, y + r.normal() * size * far, r.unit()])
        })
        .collect()
}

/// 200 tracks of 500 records. Each starts in a city and turns a little at every step.
fn gps_tracks(r: &mut Random, centers: &[(f64, f64, f64)]) -> Vec<Point> {
    let mut points = vec![];
    for _ in 0..N / 500 {
        let (mut x, mut y, _) = centers[r.below(centers.len())];
        let (mut heading, start) = (r.unit() * TAU, r.unit() * 0.9);
        for k in 0..500 {
            heading += r.normal() * 0.2;
            x += heading.cos() * 0.001;
            y += heading.sin() * 0.001;
            points.push(on_map([x, y, start + k as f64 * 1e-5]));
        }
    }
    points
}

/// 40 lines of 2,500 records, at any time.
fn roads(r: &mut Random) -> Vec<Point> {
    let mut points = vec![];
    for _ in 0..40 {
        let (mut x, mut y) = (longitude(r.unit()), latitude(0.15 + 0.7 * r.unit()));
        let mut heading = r.unit() * TAU;
        for _ in 0..N / 40 {
            heading += r.normal() * 0.05;
            x += heading.cos() * 0.01;
            y += heading.sin() * 0.01;
            points.push(on_map([x + r.normal() * 1e-4, y + r.normal() * 1e-4, r.unit()]));
        }
    }
    points
}

/// 250 by 200 sensors, 0.1 degrees apart, at two times.
fn sensor_grid() -> Vec<Point> {
    (0..N)
        .map(|i| {
            let (column, row) = ((i % 250) as f64, (i / 250 % 200) as f64);
            [-120.0 + column * 0.1, 30.0 + row * 0.1, (i / 50_000) as f64 * 0.25]
        })
        .collect()
}

/// 60 bursts, each in one place and at one time. Every fifth record is anywhere.
fn bursts(r: &mut Random) -> Vec<Point> {
    let centers: Vec<Point> =
        (0..60).map(|_| [longitude(r.unit()), latitude(0.1 + 0.8 * r.unit()), r.unit()]).collect();
    (0..N)
        .map(|i| {
            if i % 5 == 0 {
                return r.anywhere();
            }
            let [x, y, t] = centers[r.below(60)];
            on_map([x + r.normal() * 0.2, y + r.normal() * 0.2, t + r.normal() * 0.002])
        })
        .collect()
}

/// 460 boxes. The timing programs use every fourth.
fn boxes(r: &mut Random, points: &[Point]) -> Vec<Query> {
    let mut boxes = vec![];
    // 200 around a record (kind 1), and 200 anywhere (kind 2), with sides of 0.001% to 10% of the map.
    for k in 0..400 {
        let center = if k < 200 { points[r.below(N)] } else { r.anywhere() };
        let share = 10f64.powf(-5.0 + 4.0 * r.unit());
        let sides = [share * 360.0, share * 180.0, share.max(0.01)];
        let ends = |j: usize, min: f64, max: f64| {
            ((center[j] - sides[j] / 2.0).max(min), (center[j] + sides[j] / 2.0).min(max))
        };
        let (x, y, t) = (ends(0, -180.0, 180.0), ends(1, -90.0, 90.0), ends(2, 0.0, 1.0));
        boxes.push([x.0, x.1, y.0, y.1, t.0, t.1, if k < 200 { 1.0 } else { 2.0 }]);
    }
    // 40 with records exactly on two corners (kind 3), and 20 that are a single record (kind 4).
    for k in 0..60 {
        let i = r.below(N - 50);
        let (a, b) = (points[i], if k < 40 { points[i + 1 + r.below(49)] } else { points[i] });
        let ends = |j: usize| (a[j].min(b[j]), a[j].max(b[j]));
        let (x, y, t) = (ends(0), ends(1), ends(2));
        boxes.push([x.0, x.1, y.0, y.1, t.0, t.1, if k < 40 { 3.0 } else { 4.0 }]);
    }
    boxes
}

fn main() {
    let folder = std::env::args().nth(1).expect("the folder to write to");
    let folder = Path::new(&folder);
    let mut r = Random(20261224);

    // Four small sets. The first two have records in the middle of each cell, and the others on the edges.
    let middles = |n: usize| (0..n).map(|i| (i as f64 + 0.5) / n as f64).collect::<Vec<_>>();
    save_grid(folder, "all16x16", &middles(16), &[0.5]);
    save_grid(folder, "all8x8x8", &middles(8), &middles(8));
    save_grid(folder, "edges_aligned", &(0..17).map(|i| i as f64 / 16.0).collect::<Vec<_>>(), &[0.5]);
    let mut units: Vec<f64> = (0..15).map(|_| r.unit()).collect();
    units.extend([0.0, 1.0]);
    units.sort_by(f64::total_cmp);
    save_grid(folder, "edges_random", &units, &[0.5]);

    // Six larger ones that resemble real data.
    let uniform = (0..N).map(|_| r.anywhere()).collect();
    let centers = city_centers(&mut r);
    let sets: [(&str, Vec<Point>); 6] = [
        ("uniform", uniform),
        ("cities", cities(&mut r, &centers)),
        ("gps_tracks", gps_tracks(&mut r, &centers)),
        ("roads", roads(&mut r)),
        ("sensor_grid", sensor_grid()),
        ("bursts", bursts(&mut r)),
    ];
    for (name, points) in &sets {
        save(folder, name, points, &boxes(&mut r, points));
    }
}
