//! Which layout suits which data: the measurements behind "Choosing a layout"
//! in the README. Prints Markdown.
//!
//! `cargo run --release --example use_cases [section] [seed]`
//!
//! Sections: layouts, priorities, telemetry, files, extremes, curves, boxes,
//! skew, stores, dimensions, skip. All of them by default, in about two
//! minutes.
//!
//! Every section builds synthetic records, sorts them by index as a key-value
//! store would, and counts what plans read. The main measure is records read
//! per matching record: 1.0 is perfect. A seek is a range that does not start
//! where the one before it ended.

use std::collections::{BTreeMap, HashMap};
use std::hint::black_box;
use std::ops::AddAssign;
use std::sync::Arc;
use std::time::Instant;

use sfcurve::compose::{Component, ComposedCurve, Extent, Extremes, Tiling};
use sfcurve::engine::Plan;
use sfcurve::{Density, Dimension, Histogram, IndexRange, Predicate, RangeComputeHints, TileSystem};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn exponential(&mut self) -> f64 {
        -(1.0 - self.unit()).ln()
    }
    fn normal(&mut self) -> f64 {
        (2.0 * self.exponential()).sqrt() * (std::f64::consts::TAU * self.unit()).cos()
    }
    /// An interval of `width` that holds `at`, moved to fit in `[lo, hi]`.
    fn around(&mut self, at: f64, width: f64, lo: f64, hi: f64) -> (f64, f64) {
        let a = (at - width * self.unit()).min(hi - width).max(lo);
        (a, (a + width).min(hi))
    }
}

// ---- layouts, tables and scans ----

/// A record or a query: an interval per attribute. Points have equal ends.
type Row<const N: usize> = [(f64, f64); N];
/// An interval per leaf of a curve.
type Bounds = Vec<(f64, f64)>;

fn meets<const N: usize>(a: &Row<N>, b: &Row<N>) -> bool {
    a.iter().zip(b).all(|(a, b)| a.0 <= b.1 && b.0 <= a.1)
}

/// Something worked out from a record or a query.
type Of<const N: usize, T> = Box<dyn Fn(&Row<N>) -> T>;

/// A curve, and how records and queries map to its leaves.
struct Layout<const N: usize> {
    name: String,
    curve: ComposedCurve,
    leaves: Of<N, Bounds>,
    boxes: Of<N, Vec<Bounds>>,
}

impl<const N: usize> Layout<N> {
    /// A layout whose leaves are the attributes `order`.
    fn plain(name: &str, curve: ComposedCurve, order: &'static [usize]) -> Self {
        let pick = move |r: &Row<N>| -> Bounds { order.iter().map(|&k| r[k]).collect() };
        Self { name: name.into(), curve, leaves: Box::new(pick), boxes: Box::new(move |q| vec![pick(q)]) }
    }

    /// A layout whose leaves are all of the attributes, in order.
    fn whole(name: &str, curve: ComposedCurve) -> Self {
        Self { name: name.into(), curve, leaves: Box::new(|r| r.to_vec()), boxes: Box::new(|q| vec![q.to_vec()]) }
    }
}

/// Records in index order.
struct Table<'a, const N: usize> {
    layout: &'a Layout<N>,
    keys: Vec<u64>,
    rows: Vec<&'a Row<N>>,
}

/// What a set of queries cost.
#[derive(Clone, Copy, Default)]
struct Cost {
    queries: usize,
    read: usize,
    matched: usize,
    /// Matches in ranges marked contained, which need no filter.
    certified: usize,
    seeks: usize,
}

impl AddAssign for Cost {
    fn add_assign(&mut self, o: Self) {
        self.queries += o.queries;
        self.read += o.read;
        self.matched += o.matched;
        self.certified += o.certified;
        self.seeks += o.seeks;
    }
}

impl Cost {
    fn per_match(&self) -> f64 {
        self.read as f64 / self.matched.max(1) as f64
    }
    fn seeks(&self) -> f64 {
        self.seeks as f64 / self.queries as f64
    }
    /// Mean cost per query in records, when a seek costs `seek` records.
    fn price(&self, seek: f64) -> f64 {
        (self.read as f64 + seek * self.seeks as f64) / self.queries as f64
    }
    fn cell(&self) -> String {
        format!("{} ({:.0})", short(self.per_match()), self.seeks())
    }
}

/// Two or three significant digits.
fn short(x: f64) -> String {
    match x {
        x if x < 1.095 => format!("{x:.2}"),
        x if x < 100.0 => format!("{x:.1}"),
        x => format!("{x:.0}"),
    }
}

impl<'a, const N: usize> Table<'a, N> {
    fn new(layout: &'a Layout<N>, records: &'a [Row<N>]) -> Self {
        let mut v: Vec<(u64, &Row<N>)> =
            records.iter().map(|r| (layout.curve.index_extent(&(layout.leaves)(r)).unwrap(), r)).collect();
        v.sort_unstable_by_key(|&(k, _)| k);
        let (keys, rows) = v.into_iter().unzip();
        Self { layout, keys, rows }
    }

    /// Record counts in equal index buckets, for the density hint.
    fn histogram(&self, buckets: usize) -> Arc<Histogram> {
        let size = self.layout.curve.size();
        let width = size.div_ceil(buckets as u128);
        let mut counts = vec![0.0; buckets];
        self.keys.iter().for_each(|&k| counts[(u128::from(k) / width) as usize] += 1.0);
        Arc::new(Histogram::new(size, &counts).unwrap())
    }

    fn plan(&self, query: &Row<N>, hints: &RangeComputeHints) -> Plan {
        self.layout.curve.plan_many(&(self.layout.boxes)(query), Predicate::Intersects, Some(hints)).unwrap()
    }

    fn scan(&self, query: &Row<N>, ranges: &[IndexRange]) -> Cost {
        let mut c = Cost { queries: 1, ..Cost::default() };
        let mut end = None;
        for r in ranges {
            let (a, b) = (self.keys.partition_point(|&k| k < r.lower), self.keys.partition_point(|&k| k <= r.upper));
            let matched = self.rows[a..b].iter().filter(|x| meets(x, query)).count();
            c.read += b - a;
            c.matched += matched;
            c.certified += if r.contained { matched } else { 0 };
            c.seeks += usize::from(end != Some(r.lower));
            end = r.upper.checked_add(1);
        }
        c
    }

    fn run(&self, queries: &[Row<N>], hints: &RangeComputeHints) -> Cost {
        let mut total = Cost::default();
        queries.iter().for_each(|q| total += self.scan(q, &self.plan(q, hints).ranges));
        total
    }
}

fn budget(m: usize) -> RangeComputeHints {
    RangeComputeHints::default().with_max_ranges(m)
}

fn heading(title: &str, columns: &[&str]) {
    println!("\n### {title}\n\n| {} |\n|{}", columns.join(" | "), "---|".repeat(columns.len()));
}

fn row(cells: impl IntoIterator<Item = String>) {
    println!("| {} |", cells.into_iter().collect::<Vec<_>>().join(" | "));
}

fn dim(name: &str, lo: f64, hi: f64, cells: u64) -> Component {
    Dimension::with_cells(name, lo, hi, cells).unwrap().into()
}
fn unit(name: &str, bits: u32) -> Component {
    dim(name, 0.0, 1.0, 1 << bits)
}
fn z(c: Vec<Component>) -> ComposedCurve {
    ComposedCurve::z_order(c).unwrap()
}
fn h(c: Vec<Component>) -> ComposedCurve {
    ComposedCurve::hilbert(c).unwrap()
}
fn r(c: Vec<Component>) -> ComposedCurve {
    ComposedCurve::row_major(c).unwrap()
}

// ---- events in space and time ----

const DAYS: f64 = 728.0;
const T: usize = 0;
const LON: usize = 1;
const LAT: usize = 2;

fn t(bits: u32) -> Component {
    dim("t", 0.0, DAYS, 1 << bits)
}
fn lon(bits: u32) -> Component {
    dim("lon", -180.0, 180.0, 1 << bits)
}
fn lat(bits: u32) -> Component {
    dim("lat", -90.0, 90.0, 1 << bits)
}

/// Points as (t in days, lon, lat): 85% around 300 cities of Zipf-distributed
/// size, the rest anywhere, mostly by day, over two years.
fn events(rng: &mut Rng, n: usize) -> Vec<Row<3>> {
    let cities: Vec<(f64, f64, f64)> = (0..300)
        .map(|_| (rng.unit() * 340.0 - 170.0, rng.unit() * 110.0 - 50.0, 0.1 + 0.4 * rng.unit()))
        .collect();
    let zipf: Vec<f64> = (0..300).map(|k| 1.0 / f64::from(k + 1)).collect();
    let total: f64 = zipf.iter().sum();
    (0..n)
        .map(|_| {
            let hour = loop {
                let hour = rng.unit();
                if rng.unit() < 0.55 - 0.45 * (std::f64::consts::TAU * hour).cos() {
                    break hour;
                }
            };
            let day = rng.below(DAYS as usize) as f64;
            let (x, y) = if rng.unit() < 0.15 {
                (rng.unit() * 360.0 - 180.0, rng.unit() * 180.0 - 90.0)
            } else {
                let mut at = rng.unit() * total;
                let city = zipf.iter().position(|w| { at -= w; at < 0.0 }).unwrap_or(0);
                let (x, y, spread) = cities[city];
                (x + spread * rng.normal(), y + spread * rng.normal())
            };
            [day + hour, x.clamp(-180.0, 180.0), y.clamp(-90.0, 90.0)].map(|v| (v, v))
        })
        .collect()
}

/// Queries of `degrees` by `days` around random events: people look where the
/// data is.
fn around(rng: &mut Rng, events: &[Row<3>], degrees: f64, days: f64, n: usize) -> Vec<Row<3>> {
    (0..n)
        .map(|_| {
            let e = events[rng.below(events.len())];
            [
                rng.around(e[T].0, days, 0.0, DAYS),
                rng.around(e[LON].0, degrees.min(360.0), -180.0, 180.0),
                rng.around(e[LAT].0, degrees.min(180.0), -90.0, 90.0),
            ]
        })
        .collect()
}

/// Space and time interleaved within bins of `days`. A query becomes one box
/// for each partly covered bin and one for the whole bins between them.
fn binned(name: &str, days: f64) -> Layout<3> {
    let bins = (DAYS / days).ceil();
    let within = z(vec![dim("t", 0.0, days, 1 << 18), lon(18), lat(18)]);
    let bin = move |t: f64| (t / days).floor().min(bins - 1.0);
    Layout {
        name: name.into(),
        curve: r(vec![dim("bin", 0.0, bins, bins as u64), within.into()]),
        leaves: Box::new(move |e| {
            let b = bin(e[T].0);
            let t = e[T].0 - b * days;
            vec![(b, b), (t, t), e[LON], e[LAT]]
        }),
        boxes: Box::new(move |q| {
            let (first, last) = (bin(q[T].0), bin(q[T].1));
            let (from, to) = (q[T].0 - first * days, q[T].1 - last * days);
            let part = |a: f64, b: f64, t: (f64, f64)| vec![(a, b), t, q[LON], q[LAT]];
            if first == last {
                return vec![part(first, first, (from, to))];
            }
            let mut out = vec![part(first, first, (from, days)), part(last, last, (0.0, to))];
            if last - first > 1.0 {
                out.push(part(first + 1.0, last - 1.0, (0.0, days)));
            }
            out
        }),
    }
}

/// Where and when: four layouts, and two of them used together.
fn layouts(rng: &mut Rng) {
    let events = events(rng, 1_000_000);
    let shapes = [
        ("city, 1 day", 0.5, 1.0),
        ("city, 1 month", 0.5, 30.0),
        ("city, 1 year", 0.5, 364.0),
        ("region, 1 month", 10.0, 30.0),
        ("world, 1 day", 360.0, 1.0),
        ("world, 1 hour", 360.0, 1.0 / 24.0),
    ];
    let queries: Vec<Vec<Row<3>>> = shapes.iter().map(|&(_, deg, days)| around(rng, &events, deg, days, 100)).collect();
    let all = [
        Layout::plain("`z(t, lon, lat)`", z(vec![t(20), lon(20), lat(20)]), &[T, LON, LAT]),
        binned("`r(quarter, z(t, lon, lat))`", 91.0),
        binned("`r(week, z(t, lon, lat))`", 7.0),
        binned("`r(day, z(t, lon, lat))`", 1.0),
        Layout::plain("`r(day, h(lon, lat))`", r(vec![dim("day", 0.0, DAYS, 728), h(vec![lon(20), lat(20)]).into()]), &[T, LON, LAT]),
        Layout::plain("`r(h(lon:2^9, lat:2^9), t)`", r(vec![h(vec![lon(9), lat(9)]).into(), t(20)]), &[LON, LAT, T]),
    ];
    let columns: Vec<&str> = std::iter::once("Layout").chain(shapes.iter().map(|s| s.0)).collect();
    heading("Events in space and time: records read per match (seeks), at most 256 ranges", &columns);
    let tables: Vec<Table<3>> = all.iter().map(|l| Table::new(l, &events)).collect();
    for table in &tables {
        let cells = queries.iter().map(|q| table.run(q, &budget(256)).cell());
        row(std::iter::once(table.layout.name.clone()).chain(cells));
    }
    // Two indexes, choosing one per query by what each expects to read.
    let pair = [&tables[4], &tables[5]];
    let hints = pair.map(|t| budget(256).with_density(t.histogram(1 << 14)));
    let cells = queries.iter().map(|queries| {
        let mut total = Cost::default();
        for q in queries {
            let plans = [0, 1].map(|k| pair[k].plan(q, &hints[k]));
            let expected = [0, 1].map(|k| plans[k].stats.expected_records.unwrap_or(f64::MAX));
            let k = usize::from(expected[1] < expected[0]);
            total += pair[k].scan(q, &plans[k].ranges);
        }
        total.cell()
    });
    row(std::iter::once("the last two, chosen per query".into()).chain(cells));
}

/// The component with the most bits is split first.
fn priorities(rng: &mut Rng) {
    let events = events(rng, 1_000_000);
    heading("Bits are priorities: records read per match (seeks), at most 64 ranges", &["Query", "Layout", "Reads"]);

    // Weekday mornings around a place, whatever the date.
    let hours: Vec<Row<3>> = events.iter().map(|e| { let h = e[T].0 % 7.0 * 24.0; [(h, h), e[LON], e[LAT]] }).collect();
    let mornings: Vec<Vec<Row<3>>> = (0..5)
        .map(|day| (day, Rng(77)))
        .map(|(day, mut same)| {
            let mut v = around(&mut same, &events, 0.5, 1.0, 100);
            v.iter_mut().for_each(|q| q[T] = (f64::from(day) * 24.0 + 7.0, f64::from(day) * 24.0 + 8.999));
            v
        })
        .collect();
    let hour = |cells| dim("hour", 0.0, 168.0, cells);
    for l in [
        Layout::plain("`z(hour:168, h(lon:2^18, lat:2^18))`", z(vec![hour(168), h(vec![lon(18), lat(18)]).into()]), &[T, LON, LAT]),
        Layout::plain("`z(hour:2^18, lon:2^18, lat:2^18)`", z(vec![hour(1 << 18), lon(18), lat(18)]), &[T, LON, LAT]),
        Layout::plain("`r(hour:168, h(lon:2^18, lat:2^18))`", r(vec![hour(168), h(vec![lon(18), lat(18)]).into()]), &[T, LON, LAT]),
        Layout::plain("`h(lon:2^18, lat:2^18)`, ignoring the hour", h(vec![lon(18), lat(18)]), &[LON, LAT]),
    ] {
        let table = Table::new(&l, &hours);
        // The five mornings are five boxes of one query, sharing its ranges.
        let mut total = Cost::default();
        for k in 0..100 {
            let boxes: Vec<Bounds> = mornings.iter().flat_map(|m| (l.boxes)(&m[k])).collect();
            let ranges = l.curve.plan_many(&boxes, Predicate::Intersects, Some(&budget(64))).unwrap().ranges;
            let mut costs = mornings.iter().map(|m| table.scan(&m[k], &ranges));
            let mut c = costs.next().unwrap();
            costs.for_each(|o| c.matched += o.matched);
            total += c;
        }
        row(["city, weekdays 7–9 am".into(), l.name.clone(), total.cell()]);
    }

    // One tenant of 200, whose sizes follow Zipf's law.
    let zipf: Vec<f64> = (0..200).map(|k| 1.0 / f64::from(k + 1)).collect();
    let total: f64 = zipf.iter().sum();
    let owned: Vec<Row<3>> = events
        .iter()
        .map(|e| {
            let mut at = rng.unit() * total;
            let k = zipf.iter().position(|w| { at -= w; at < 0.0 }).unwrap_or(0) as f64;
            [(k, k), e[LON], e[LAT]]
        })
        .collect();
    let queries: Vec<Row<3>> = (0..100)
        .map(|_| {
            let e = owned[rng.below(owned.len())];
            [e[0], rng.around(e[1].0, 2.0, -180.0, 180.0), rng.around(e[2].0, 2.0, -90.0, 90.0)]
        })
        .collect();
    let tenant = || dim("tenant", 0.0, 200.0, 200);
    for l in [
        Layout::plain("`z(tenant:200, lon:2^20, lat:2^20)`", z(vec![tenant(), lon(20), lat(20)]), &[0, 1, 2]),
        Layout::plain("`r(tenant:200, h(lon:2^20, lat:2^20))`", r(vec![tenant(), h(vec![lon(20), lat(20)]).into()]), &[0, 1, 2]),
    ] {
        row(["one tenant, 2°".into(), l.name.clone(), Table::new(&l, &owned).run(&queries, &budget(64)).cell()]);
    }
}

/// Readings of many devices over time.
fn telemetry(rng: &mut Rng) {
    let point = |v: f64| (v, v);
    let readings: Vec<Row<2>> =
        (0..1_000_000).map(|_| [point(rng.below(2000) as f64), point(rng.unit() * 365.0)]).collect();
    let mut queries = |devices: bool, days: f64| -> Vec<Row<2>> {
        (0..100)
            .map(|_| {
                let one = point(rng.below(2000) as f64);
                let at = rng.unit() * 365.0;
                [if devices { (0.0, 2000.0) } else { one }, rng.around(at, days, 0.0, 365.0)]
            })
            .collect()
    };
    let shapes = [
        ("one device, 1 day", queries(false, 1.0)),
        ("one device, all year", queries(false, 365.0)),
        ("all devices, 1 day", queries(true, 1.0)),
        ("all devices, 1 hour", queries(true, 1.0 / 24.0)),
    ];
    let columns: Vec<&str> = std::iter::once("Layout").chain(shapes.iter().map(|s| s.0)).collect();
    heading("2,000 devices, a million readings in a year: records read per match (seeks), at most 64 ranges", &columns);
    let device = |cells| dim("device", 0.0, 2000.0, cells);
    let time = |cells| dim("t", 0.0, 365.0, cells);
    for l in [
        Layout::plain("`r(device, t)`", r(vec![device(2000), time(1 << 20)]), &[0, 1]),
        Layout::plain("`r(day, device)`", r(vec![time(365), device(2000)]), &[1, 0]),
        Layout::plain("`z(device:2^20, t:2^20)`", z(vec![device(1 << 20), time(1 << 20)]), &[0, 1]),
    ] {
        let table = Table::new(&l, &readings);
        row(std::iter::once(l.name.clone()).chain(shapes.iter().map(|(_, q)| table.run(q, &budget(64)).cell())));
    }
}

/// A sales table sorted by index and cut into files; queries skip files by
/// their columns' minimum and maximum. No planner is involved.
fn files(rng: &mut Rng) {
    const ROWS: usize = 2_000_000;
    // Customer, date and amount; amounts are log-normal, so mostly small.
    let sales: Vec<[f64; 3]> = (0..ROWS).map(|_| [rng.unit(), rng.unit(), (4.0 + 1.5 * rng.normal()).exp()]).collect();
    let mut amounts: Vec<f64> = sales.iter().map(|s| s[2]).collect();
    amounts.sort_by(f64::total_cmp);
    let top = amounts[ROWS - 1] * 1.001;
    let rank = |v: f64| amounts.partition_point(|&a| a < v) as f64 / ROWS as f64;

    type Filter = Vec<(usize, (f64, f64))>;
    let mut filters = |columns: &[usize]| -> Vec<Filter> {
        (0..60)
            .map(|_| {
                let one = |&c: &usize| {
                    let share = [0.01, 1.0 / 24.0, 0.05][c];
                    let at = rng.unit() * (1.0 - share);
                    let value = |p: f64| if c == 2 { amounts[((p * ROWS as f64) as usize).min(ROWS - 1)] } else { p };
                    (c, (value(at), value(at + share)))
                };
                columns.iter().map(one).collect()
            })
            .collect()
    };
    let sets = [
        ("1 month", filters(&[1])),
        ("1% of customers", filters(&[0])),
        ("both", filters(&[0, 1])),
        ("5% of amounts", filters(&[2])),
    ];
    let columns: Vec<&str> = std::iter::once("Sorted by").chain(sets.iter().map(|s| s.0)).collect();
    heading("Share of 1,000 files read, skipping by minimum and maximum", &columns);

    type Order<'a> = Box<dyn Fn(&[f64; 3]) -> u64 + 'a>;
    fn by<'a>(curve: ComposedCurve, pick: impl Fn(&[f64; 3]) -> Vec<f64> + 'a) -> Order<'a> {
        Box::new(move |s| curve.index(&pick(s)).unwrap())
    }
    let orders: Vec<(&str, Order)> = vec![
        ("date", Box::new(|s| (s[1] * 1e15) as u64)),
        ("`h(customer:2^20, date:2^20)`", by(h(vec![unit("c", 20), unit("d", 20)]), |s| vec![s[0], s[1]])),
        ("`z(customer:2^20, date:2^20)`", by(z(vec![unit("c", 20), unit("d", 20)]), |s| vec![s[0], s[1]])),
        ("`z(customer:2^20, date:730)`", by(z(vec![unit("c", 20), dim("d", 0.0, 1.0, 730)]), |s| vec![s[0], s[1]])),
        ("`h(customer, date, amount)`, 2^20 each", by(h(vec![unit("c", 20), unit("d", 20), dim("a", 0.0, top, 1 << 20)]), |s| s.to_vec())),
        ("the same, amount as its logarithm", by(h(vec![unit("c", 20), unit("d", 20), dim("a", amounts[0].ln(), top.ln(), 1 << 20)]), |s| vec![s[0], s[1], s[2].ln()])),
        ("the same, amount as its rank", by(h(vec![unit("c", 20), unit("d", 20), unit("a", 20)]), |s| vec![s[0], s[1], rank(s[2])])),
    ];
    for (name, key) in &orders {
        let mut order: Vec<(u64, &[f64; 3])> = sales.iter().map(|s| (key(s), s)).collect();
        order.sort_unstable_by_key(|&(k, _)| k);
        let extremes = |file: &[(u64, &[f64; 3])]| -> [(f64, f64); 3] {
            std::array::from_fn(|c| file.iter().fold((f64::MAX, f64::MIN), |(lo, hi), (_, s)| (lo.min(s[c]), hi.max(s[c]))))
        };
        let zones: Vec<[(f64, f64); 3]> = order.chunks(ROWS / 1000).map(extremes).collect();
        let share = |filters: &Vec<Filter>| {
            let hit = |f: &Filter| zones.iter().filter(|zone| f.iter().all(|&(c, (a, b))| zone[c].0 <= b && a <= zone[c].1)).count();
            let read: usize = filters.iter().map(hit).sum();
            format!("{:.1}%", 100.0 * read as f64 / (filters.len() * zones.len()) as f64)
        };
        row(std::iter::once((*name).to_string()).chain(sets.iter().map(|(_, f)| share(f))));
    }
}

/// A query interval that holds everything.
const ANY: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

/// Rows of many columns, with each value replaced by the share of its column
/// below it: any distribution looks the same that way. `shared` correlates
/// the normal values behind them.
fn wide<const N: usize>(rng: &mut Rng, rows: usize, shared: f64) -> Vec<Row<N>> {
    let mut table: Vec<Row<N>> = (0..rows)
        .map(|_| {
            let common = shared.sqrt() * rng.normal();
            [(); N].map(|()| (common + (1.0 - shared).sqrt() * rng.normal(), 0.0))
        })
        .collect();
    for k in 0..N {
        let mut order: Vec<(f64, u32)> = table.iter().zip(0..).map(|(r, i)| (r[k].0, i)).collect();
        order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        for (place, (_, i)) in order.into_iter().enumerate() {
            let share = place as f64 / rows as f64;
            table[i as usize][k] = (share, share);
        }
    }
    table
}

/// The rows in the top share of one column, for each of the first `n` columns.
fn extreme<const N: usize>(n: usize, top: f64) -> Vec<Row<N>> {
    (0..n).map(|k| std::array::from_fn(|j| if j == k { (1.0 - top, f64::INFINITY) } else { ANY })).collect()
}

/// The records at each index value: what a perfect histogram would know.
#[derive(Debug)]
struct Counts(Vec<u64>);

impl Density for Counts {
    fn mass(&self, lo: u64, hi: u64) -> f64 {
        (self.0.partition_point(|&k| k <= hi) - self.0.partition_point(|&k| k < lo)) as f64
    }
}

/// Wide tables, any column of which may be asked for its extreme values.
fn extremes(rng: &mut Rng) {
    const TOPS: [f64; 3] = [0.01, 0.001, 0.0001];
    let levels = |n: usize| -> Vec<Dimension> {
        (0..n).map(|k| Dimension::with_levels(format!("c{k}"), &TOPS.map(|t| 1.0 - t)).unwrap()).collect()
    };
    let runner_up = |n: usize| -> Component { Extremes::new(levels(n)).unwrap().into() };
    let hilbert = |n: usize| h(levels(n).into_iter().map(Component::from).collect());
    let ranks = |n: usize, bits: u32| h((0..n).map(|k| unit(&format!("c{k}"), bits)).collect());

    let columns = ["Layout", "top 1%, 4 ranges", "16", "64", "top 0.1%, 4 ranges", "16", "64", "top 0.01%, 4 ranges", "16", "64"];
    for (what, shared) in [("independent", 0.0), ("correlated by 0.5", 0.5)] {
        let rows = wide::<16>(rng, 1_000_000, shared);
        heading(&format!("Extreme values of any one of 16 columns, {what}: records read per match (seeks)"), &columns);
        for (l, exact) in [
            (Layout::whole("`h` over 16 equal ranks", ranks(16, 4)), false),
            (Layout::whole("`h` over the levels", hilbert(16)), false),
            (Layout::whole("the same, given exact counts", hilbert(16)), true),
            (Layout::whole("`runnerup`", r(vec![runner_up(16)])), false),
        ] {
            let table = Table::new(&l, &rows);
            let counts = Arc::new(Counts(table.keys.clone()));
            let hints = |m| if exact { budget(m).with_density(counts.clone()) } else { budget(m) };
            let cells = TOPS.iter().flat_map(|&t| [4, 16, 64].map(|m| table.run(&extreme(16, t), &hints(m)).cell()));
            row(std::iter::once(l.name.clone()).chain(cells));
        }
        // Filed by the most extreme column alone, a row in the top of column
        // k can be under any column, wherever that one is as extreme.
        let cells = TOPS.iter().flat_map(|&top| {
            let read = rows.iter().filter(|r| r.iter().any(|v| v.0 >= 1.0 - top)).count();
            let matched = (0..16).map(|k| rows.iter().filter(|r| r[k].0 >= 1.0 - top).count()).sum();
            [String::new(), Cost { queries: 16, read: 16 * read, matched, certified: 0, seeks: 16 * 16 }.cell(), String::new()]
        });
        row(std::iter::once("by the most extreme column, then its level".into()).chain(cells));
    }

    let columns = ["Columns", "`h` over the levels, given exact counts, 16 ranges", "`runnerup`, 4 ranges", "Index bits: `h`", "`runnerup`"];
    heading("The top 0.1% by number of columns, in a quarter of a million rows", &columns);
    fn across<const N: usize>(rng: &mut Rng, other: Option<ComposedCurve>, mine: ComposedCurve) {
        let rows = wide::<N>(rng, 250_000, 0.0);
        let bits = [2 * N as u32, mine.total_bits()].map(|b| b.to_string());
        let mine = Layout::whole("", mine);
        let mine = Table::new(&mine, &rows).run(&extreme(N, 0.001), &budget(4)).cell();
        let other = other.map_or("does not fit".into(), |curve| {
            let l = Layout::whole("", curve);
            let table = Table::new(&l, &rows);
            let counts = Arc::new(Counts(table.keys.clone()));
            table.run(&extreme(N, 0.001), &budget(16).with_density(counts)).cell()
        });
        row([N.to_string(), other, mine].into_iter().chain(bits));
    }
    across::<4>(rng, Some(hilbert(4)), r(vec![runner_up(4)]));
    across::<8>(rng, Some(hilbert(8)), r(vec![runner_up(8)]));
    across::<16>(rng, Some(hilbert(16)), r(vec![runner_up(16)]));
    across::<32>(rng, Some(hilbert(32)), r(vec![runner_up(32)]));
    across::<64>(rng, None, r(vec![runner_up(64)]));

    // Sixteen columns and the day.
    let mut rows = wide::<17>(rng, 1_000_000, 0.0);
    rows.iter_mut().for_each(|r| { let day = (r[16].0 * 365.0).floor(); r[16] = (day, day) });
    let over = |days: f64| -> Vec<Row<17>> {
        let mut queries = extreme(16, 0.001);
        for (k, q) in queries.iter_mut().enumerate() {
            let first = k as f64 * (365.0 - days) / 15.0;
            q[16] = (first.floor(), first.floor() + days - 1.0);
        }
        queries
    };
    let shapes = [over(7.0), over(365.0)];
    let columns = ["Layout", "1 week, 16 ranges", "64 ranges", "1 year, 16 ranges", "64 ranges"];
    heading("The top 0.1% of any one of 16 columns, within a period: records read per match (seeks)", &columns);
    let day = || dim("day", 0.0, 365.0, 365);
    const LAST_FIRST: [usize; 17] = [16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
    for l in [
        Layout::plain("`r(day)`", r(vec![day()]), &LAST_FIRST[..1]),
        Layout::plain("`r(day, runnerup)`", r(vec![day(), runner_up(16)]), &LAST_FIRST),
        Layout::whole("`r(runnerup, day)`", r(vec![runner_up(16), day()])),
    ] {
        let table = Table::new(&l, &rows);
        let cells = shapes.iter().flat_map(|q| [16, 64].map(|m| table.run(q, &budget(m)).cell()));
        row(std::iter::once(l.name.clone()).chain(cells));
    }

    // Files skipped by each column's largest value. No planner is involved.
    let rows = wide::<16>(rng, 1_000_000, 0.0);
    heading("Share of 1,000 files read for the extreme values of one of 16 columns, skipping by maximum", &["Sorted by", "top 1%", "top 0.1%", "top 0.01%"]);
    for (name, curve) in [
        ("arrival", None),
        ("`h` over 16 equal ranks", Some(ranks(16, 4))),
        ("`h` over the levels", Some(hilbert(16))),
        ("`runnerup`", Some(r(vec![runner_up(16)]))),
    ] {
        let mut order: Vec<(u64, &Row<16>)> =
            rows.iter().map(|r| (curve.as_ref().map_or(0, |c| c.index(&r.map(|v| v.0)).unwrap()), r)).collect();
        order.sort_by_key(|&(k, _)| k);
        let largest = |file: &[(u64, &Row<16>)]| -> [f64; 16] {
            std::array::from_fn(|k| file.iter().map(|(_, r)| r[k].0).fold(0.0, f64::max))
        };
        let files: Vec<[f64; 16]> = order.chunks(1000).map(largest).collect();
        let cells = TOPS.map(|top| {
            let read: usize = (0..16).map(|k| files.iter().filter(|f| f[k] >= 1.0 - top).count()).sum();
            format!("{:.1}%", 100.0 * read as f64 / (16 * files.len()) as f64)
        });
        row(std::iter::once(name.to_string()).chain(cells));
    }
}

/// The curves on their own: reads for square windows, cost, and shards.
fn curves(rng: &mut Rng) {
    let points: Vec<Row<2>> = (0..1_000_000).map(|_| [rng.unit(), rng.unit()].map(|v| (v, v))).collect();
    let windows: Vec<Row<2>> = (0..200)
        .map(|_| {
            let side = 2f64.powf(-3.0 - 4.0 * rng.unit());
            [rng.unit(), rng.unit()].map(|v| (v * (1.0 - side), v * (1.0 - side) + side))
        })
        .collect();
    let columns = ["Curve", "Reads, 1 range", "4 ranges", "16 ranges", "64 ranges", "Shard border", "Parts per shard", "Index, ns"];
    heading("Square windows over uniform points, and 100 equal shards", &columns);
    let square = |f: fn(Vec<Component>) -> ComposedCurve, n: u64| f(vec![dim("x", 0.0, 1.0, n), dim("y", 0.0, 1.0, n)]);
    let tiles = |s: TileSystem, levels: u32| {
        let side = |n: &str| Dimension::with_cells(n, 0.0, 1.0, 1 << 24).unwrap();
        r(vec![Tiling::new(s, levels, side("x"), side("y")).unwrap().into()])
    };
    // Each curve twice: about 2^32 cells to index, and about 2^14 to cut up.
    let list: Vec<(&str, ComposedCurve, ComposedCurve)> = vec![
        ("Row-major", square(r, 1 << 16), square(r, 128)),
        ("Z-order", square(z, 1 << 16), square(z, 128)),
        ("Hilbert", square(h, 1 << 16), square(h, 128)),
        ("Peano", square(|c| ComposedCurve::peano(c).unwrap(), 59_049), square(|c| ComposedCurve::peano(c).unwrap(), 81)),
        ("Hexagon digits", tiles(TileSystem::Hexagon, 12), tiles(TileSystem::Hexagon, 5)),
        ("Gosper", tiles(TileSystem::Gosper, 12), tiles(TileSystem::Gosper, 5)),
        ("Twindragon", tiles(TileSystem::Twindragon, 35), tiles(TileSystem::Twindragon, 14)),
        ("Dragon", tiles(TileSystem::Dragon, 35), tiles(TileSystem::Dragon, 14)),
        ("Triangle digits", tiles(TileSystem::Triangle, 16), tiles(TileSystem::Triangle, 7)),
        ("Sierpinski", tiles(TileSystem::Sierpinski, 32), tiles(TileSystem::Sierpinski, 14)),
    ];
    for (name, curve, small) in list {
        let start = Instant::now();
        for p in points.iter().take(200_000) {
            black_box(curve.index(&[p[0].0, p[1].0]).unwrap());
        }
        let nanos = start.elapsed().as_nanos() / 200_000;
        let layout = Layout::plain(name, curve, &[0, 1]);
        let table = Table::new(&layout, &points);
        let reads = [1, 4, 16, 64].map(|m| short(table.run(&windows, &budget(m)).per_match()));
        let (border, parts) = shards(&small, 100);
        row([name.to_string()].into_iter().chain(reads).chain([format!("{border:.2}"), format!("{parts:.1}"), format!("{nanos}")]));
    }
}

/// Cuts a curve's cells into `n` equal runs. Returns the mean length of a
/// shard's border, relative to that of a square of its area, and how many
/// separate parts a shard has.
fn shards(curve: &ComposedCurve, n: usize) -> (f64, f64) {
    type Corner = (i64, i64);
    let grid: Vec<f64> = curve.leaves().iter().map(|d| d.cell_width()).collect();
    // Equilateral triangles are drawn on a rectangle 1.1547 as wide as high.
    let system = curve.components().iter().find_map(|c| match c {
        Component::Tiling(t) => Some(t.curve().system()),
        _ => None,
    });
    let wide = if system == Some(TileSystem::Triangle) { 1.1547 } else { 1.0 };
    let cells: Vec<Vec<(f64, f64)>> = (0..curve.size() as u64)
        .map(|i| match curve.outlines(i).unwrap().pop() {
            Some(tile) => tile.into_iter().map(|(x, y)| (x * wide, y)).collect(),
            None => {
                let v = curve.invert(i).unwrap();
                let (x, y, w, h) = (v[0], v[1], grid[0] / 2.0, grid[1] / 2.0);
                vec![(x - w, y - h), (x + w, y - h), (x + w, y + h), (x - w, y + h)]
            }
        })
        .collect();
    let shard = |cell: usize| cell * n / cells.len();
    let mut sides: HashMap<(Corner, Corner), (f64, Vec<usize>)> = HashMap::new();
    let mut area = vec![0.0; n];
    for (i, cell) in cells.iter().enumerate() {
        for (k, &a) in cell.iter().enumerate() {
            let b = cell[(k + 1) % cell.len()];
            let corner = |p: (f64, f64)| ((p.0 * 1e7).round() as i64, (p.1 * 1e7).round() as i64);
            let (p, q) = (corner(a), corner(b));
            sides.entry((p.min(q), p.max(q))).or_insert_with(|| ((a.0 - b.0).hypot(a.1 - b.1), Vec::new())).1.push(i);
            area[shard(i)] += (a.0 * b.1 - a.1 * b.0) / 2.0;
        }
    }
    let mut border = vec![0.0; n];
    let mut part: Vec<usize> = (0..cells.len()).collect();
    fn root(part: &mut [usize], mut i: usize) -> usize {
        while part[i] != i {
            part[i] = part[part[i]];
            i = part[i];
        }
        i
    }
    for (length, owners) in sides.values() {
        match owners[..] {
            [a, b] if shard(a) == shard(b) => {
                let (a, b) = (root(&mut part, a), root(&mut part, b));
                part[a] = b;
            }
            _ => owners.iter().for_each(|&c| border[shard(c)] += length),
        }
    }
    let parts = (0..cells.len()).filter(|&i| part[i] == i).count();
    let ratio: f64 = border.iter().zip(&area).map(|(b, a): (&f64, &f64)| b / (4.0 * a.abs().sqrt())).sum();
    (ratio / n as f64, parts as f64 / n as f64)
}

/// Records with a size: boxes on a map, and tracks in space and time.
fn boxes(rng: &mut Rng) {
    let mut footprints = |large: f64| -> Vec<Row<2>> {
        (0..500_000)
            .map(|_| {
                let side = if rng.unit() < large { 1.0 / 16.0 } else { 2f64.powf(-14.0 + 5.0 * rng.unit()) };
                [(); 2].map(|()| {
                    let side = side * (0.5 + rng.unit());
                    let a = rng.unit() * (1.0 - side);
                    (a, a + side)
                })
            })
            .collect()
    };
    let data = [("all small", footprints(0.0)), ("1% large", footprints(0.01))];
    let mut windows = |side: f64| -> Vec<Row<2>> {
        (0..100).map(|_| [rng.unit(), rng.unit()].map(|v| (v * (1.0 - side), v * (1.0 - side) + side))).collect()
    };
    let queries = [windows(1.0 / 16.0), windows(1.0 / 128.0)];
    let columns = ["Layout", "all small, 1/16 window", "1/128 window", "1% large, 1/16 window", "1/128 window"];
    heading("Half a million boxes, most 1/16,000 to 1/500 of the map: records read per match (seeks), at most 64 ranges", &columns);
    let xz = |g: u32| r(vec![Extent::new(["x", "y"].iter().map(|n| Dimension::new(*n, 0.0, 1.0, g).unwrap()).collect()).unwrap().into()]);
    let mut lines: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    for (_, boxes) in &data {
        let reach = boxes.iter().flatten().map(|b| (b.1 - b.0) / 2.0).fold(0.0, f64::max);
        let middle = |b: (f64, f64)| ((b.0 + b.1) / 2.0, (b.0 + b.1) / 2.0);
        for (k, l) in [
            Layout::plain("`xz(x:2^16, y:2^16)`", xz(16), &[0, 1]),
            Layout::plain("`xz(x:2^6, y:2^6)`", xz(6), &[0, 1]),
            Layout {
                name: "centers on `h(x, y)`, queries grown to suit".into(),
                curve: h(vec![unit("x", 20), unit("y", 20)]),
                leaves: Box::new(move |b| b.iter().map(|&b| middle(b)).collect()),
                boxes: Box::new(move |q| vec![q.iter().map(|q| (q.0 - reach, q.1 + reach)).collect()]),
            },
        ]
        .into_iter()
        .enumerate()
        {
            let table = Table::new(&l, boxes);
            let line = lines.entry(k).or_insert_with(|| vec![l.name.clone()]);
            line.extend(queries.iter().map(|q| table.run(q, &budget(64)).cell()));
        }
    }
    lines.into_values().for_each(row);

    // Trips of up to 3 degrees and 8 hours or so.
    let starts = events(rng, 300_000);
    let trips: Vec<Row<3>> = starts
        .iter()
        .map(|e| {
            let degrees = 10f64.powf(-2.0 + 2.5 * rng.unit());
            let (dy, dx) = (rng.unit() * std::f64::consts::FRAC_PI_2).sin_cos();
            let days = degrees / 12.0 + 0.01 * rng.exponential();
            let from = |v: f64, size: f64, top: f64| { let a = v.min(top - size); (a, a + size) };
            [from(e[T].0, days, DAYS), from(e[LON].0, dx * degrees, 180.0), from(e[LAT].0, dy * degrees, 90.0)]
        })
        .collect();
    let longest = trips.iter().map(|t| t[T].1 - t[T].0).fold(0.0, f64::max);
    let shapes = [("city, 1 day", 0.5, 1.0), ("region, 1 week", 10.0, 7.0), ("city, all time", 0.5, DAYS)];
    let queries: Vec<Vec<Row<3>>> = shapes.iter().map(|&(_, deg, days)| around(rng, &starts, deg, days, 100)).collect();
    let columns: Vec<&str> = std::iter::once("Layout").chain(shapes.iter().map(|s| s.0)).collect();
    heading("Trips as boxes in space and time: records read per match (seeks), at most 256 ranges", &columns);
    let xz2 = |g: u32| Extent::new(vec![Dimension::longitude(g).unwrap(), Dimension::latitude(g).unwrap()]).unwrap();
    let xz3 = Extent::new(vec![
        Dimension::new("t", 0.0, DAYS, 18).unwrap(),
        Dimension::longitude(18).unwrap(),
        Dimension::latitude(18).unwrap(),
    ]);
    // Indexed by when they start, so queries reach back by the longest trip.
    let back = move |q: &Row<3>| (q[T].0 - longest, q[T].1);
    let start = |b: &Row<3>| (b[T].0, b[T].0);
    for l in [
        Layout::plain("`xz(t, lon, lat)`", r(vec![xz3.unwrap().into()]), &[T, LON, LAT]),
        Layout {
            name: "`r(day, xz(lon, lat))`, by start".into(),
            curve: r(vec![dim("day", 0.0, DAYS, 728), xz2(16).into()]),
            leaves: Box::new(move |b| vec![start(b), b[LON], b[LAT]]),
            boxes: Box::new(move |q| vec![vec![back(q), q[LON], q[LAT]]]),
        },
        Layout {
            name: "`r(xz(lon, lat), t)`, by start".into(),
            curve: r(vec![xz2(12).into(), t(20)]),
            leaves: Box::new(move |b| vec![b[LON], b[LAT], start(b)]),
            boxes: Box::new(move |q| vec![vec![q[LON], q[LAT], back(q)]]),
        },
    ] {
        let table = Table::new(&l, &trips);
        row(std::iter::once(l.name.clone()).chain(queries.iter().map(|q| table.run(q, &budget(256)).cell())));
    }
}

/// Clustered and correlated data, with and without a density hint.
fn skew(rng: &mut Rng) {
    heading("A density hint of 2^14 buckets: records read per match, at most 16 ranges", &["Data and query", "Layout", "Without", "With"]);
    let events = events(rng, 1_000_000);
    let compare = |what: &str, table: &Table<3>, queries: &[Row<3>]| {
        let hinted = budget(16).with_density(table.histogram(1 << 14));
        let (a, b) = (table.run(queries, &budget(16)), table.run(queries, &hinted));
        row([what.into(), table.layout.name.clone(), short(a.per_match()), short(b.per_match())]);
    };
    let place = Layout::plain("`h(lon, lat)`", h(vec![lon(20), lat(20)]), &[LON, LAT]);
    let anywhere: Vec<Row<3>> = (0..200)
        .map(|_| {
            let (x, y) = (rng.unit() * 320.0 - 170.0, rng.unit() * 90.0 - 50.0);
            [(0.0, DAYS), (x, x + 20.0), (y, y + 20.0)]
        })
        .collect();
    compare("events, 20° anywhere", &Table::new(&place, &events), &anywhere);
    let flat = Layout::plain("`z(t, lon, lat)`", z(vec![t(20), lon(20), lat(20)]), &[T, LON, LAT]);
    let table = Table::new(&flat, &events);
    compare("events, region and month", &table, &around(rng, &events, 10.0, 30.0, 100));
    compare("events, world and day", &table, &around(rng, &events, 360.0, 1.0, 100));

    // Jobs updated a few days after they were created: nearly a line.
    let jobs: Vec<Row<3>> = (0..1_000_000)
        .map(|_| {
            let created = rng.unit() * 700.0;
            let lag = (3.0 * rng.exponential()).min(27.0);
            [(created, created), (created + lag, created + lag), (lag, lag)]
        })
        .collect();
    let updated: Vec<Row<3>> = (0..100)
        .map(|_| { let a = rng.unit() * 699.0; [(0.0, 730.0), (a, a + 1.0), (0.0, 30.0)] })
        .collect();
    let slow: Vec<Row<3>> = (0..100)
        .map(|_| { let a = rng.unit() * 670.0; [(a, a + 30.0), (0.0, 730.0), (10.0, 30.0)] })
        .collect();
    let day = |n| dim(n, 0.0, 730.0, 1 << 20);
    let pair = Layout::plain("`z(created, updated)`", z(vec![day("created"), day("updated")]), &[0, 1]);
    let lag = Layout::plain("`z(created, lag)`", z(vec![day("created"), dim("lag", 0.0, 30.0, 1 << 20)]), &[0, 2]);
    let table = Table::new(&pair, &jobs);
    compare("jobs updated on a day", &table, &updated);
    compare("jobs that took over 10 days", &table, &slow);
    compare("jobs that took over 10 days", &Table::new(&lag, &jobs), &slow);
}

/// What a seek is worth, and what the planner's settings do.
fn stores(rng: &mut Rng) {
    let events = events(rng, 1_000_000);
    let place = Layout::plain("`h(lon, lat)`", h(vec![lon(20), lat(20)]), &[LON, LAT]);
    let table = Table::new(&place, &events);
    let mut queries: Vec<Row<3>> = Vec::new();
    for degrees in [0.5, 2.0, 8.0, 30.0] {
        queries.extend(around(rng, &events, degrees, DAYS, 50));
    }
    let histogram = table.histogram(1 << 14);
    let count = Arc::new(Histogram::new(place.curve.size(), &[events.len() as f64]).unwrap());
    let budgets = [1, 4, 16, 64, 256, 1024];
    let columns = ["A seek costs", "Best fixed range limit", "Its cost", "Cost model, histogram", "Cost model, record count", "Cost model alone"];
    heading("Map windows on `h(lon, lat)`: mean cost per query, in records", &columns);
    let fixed = budgets.map(|m| table.run(&queries, &budget(m)));
    for seek in [30.0, 1_000.0, 30_000.0] {
        let best = (0..budgets.len()).min_by(|&a, &b| fixed[a].price(seek).total_cmp(&fixed[b].price(seek))).unwrap();
        let priced = budget(1024).with_cost(seek, 1.0);
        let cost = |hints: RangeComputeHints| format!("{:.0}", table.run(&queries, &hints).price(seek));
        row([
            format!("{seek} records"),
            budgets[best].to_string(),
            format!("{:.0}", fixed[best].price(seek)),
            cost(priced.clone().with_density(histogram.clone())),
            cost(priced.clone().with_density(count.clone())),
            cost(priced),
        ]);
    }

    heading("In memory (times depend on the machine)", &["Ranges", "Plan, µs", "Scan, µs", "Total, µs"]);
    for m in [1, 4, 16, 64, 256] {
        let (mut plan, mut scan) = (0.0, 0.0);
        for q in &queries {
            let start = Instant::now();
            let ranges = table.plan(q, &budget(m)).ranges;
            plan += start.elapsed().as_secs_f64() * 1e6 / queries.len() as f64;
            let start = Instant::now();
            black_box(table.scan(q, &ranges).matched);
            scan += start.elapsed().as_secs_f64() * 1e6 / queries.len() as f64;
        }
        row([m.to_string(), format!("{plan:.0}"), format!("{scan:.0}"), format!("{:.0}", plan + scan)]);
    }

    let start = Instant::now();
    for q in queries.iter().take(20) {
        black_box(table.rows.iter().filter(|e| meets(e, q)).count());
    }
    let every = format!("{:.0}", start.elapsed().as_secs_f64() * 1e6 / 20.0);
    row(["read every record".into(), "0".into(), every.clone(), every]);

    let columns = ["Setting", "Map window: reads", "Need no filter", "Plan, µs", "Region and month: reads", "Need no filter", "Plan, µs"];
    heading("Planner settings, on `h(lon, lat)` and `z(t, lon, lat)`, at most 64 ranges", &columns);
    let flat = Layout::plain("`z(t, lon, lat)`", z(vec![t(20), lon(20), lat(20)]), &[T, LON, LAT]);
    let deep = Table::new(&flat, &events);
    let work = [(&table, around(rng, &events, 4.0, DAYS, 100)), (&deep, around(rng, &events, 10.0, 30.0, 100))];
    type Setting = fn(Arc<Histogram>) -> RangeComputeHints;
    let settings: [(&str, Setting); 5] = [
        ("default", |_| budget(64)),
        ("`with_refine_factor(1)`", |_| budget(64).with_refine_factor(1)),
        ("`with_density(..)`", |d| budget(64).with_density(d)),
        ("`with_cost(0, 1)` and `with_filter_price(1)`", |_| budget(64).with_cost(0.0, 1.0).with_filter_price(1.0)),
        ("those and `with_density(..)`", |d| budget(64).with_cost(0.0, 1.0).with_filter_price(1.0).with_density(d)),
    ];
    for (name, setting) in settings {
        let cells = work.iter().flat_map(|(table, queries)| {
            let hints = setting(table.histogram(1 << 14));
            let start = Instant::now();
            queries.iter().for_each(|q| drop(black_box(table.plan(q, &hints))));
            let micros = start.elapsed().as_micros() / queries.len() as u128;
            let c = table.run(queries, &hints);
            [format!("{:.2}", c.per_match()), format!("{:.0}%", 100.0 * c.certified as f64 / c.matched as f64), micros.to_string()]
        });
        row(std::iter::once(name.to_string()).chain(cells));
    }
}

/// How many columns can be interleaved.
fn dimensions(rng: &mut Rng) {
    let columns = ["Columns", "Two constrained to 3%", "All constrained, 0.1% of rows"];
    heading("Uniform rows on flat Z-order: records read per match, at most 256 ranges", &columns);
    fn measure<const D: usize>(rng: &mut Rng) {
        let rows: Vec<Row<D>> = (0..1_000_000).map(|_| [(); D].map(|()| { let v = rng.unit(); (v, v) })).collect();
        let mut queries = |constrained: usize, side: f64| -> Vec<Row<D>> {
            (0..50)
                .map(|_| std::array::from_fn(|k| if k < constrained { let a = rng.unit() * (1.0 - side); (a, a + side) } else { (0.0, 1.0) }))
                .collect()
        };
        let (two, all) = (queries(2, 0.03), queries(D, 0.001f64.powf(1.0 / D as f64)));
        const ORDER: [usize; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
        let bits = 60 / D as u32;
        let flat = Layout::plain("", z((0..D).map(|k| unit(&format!("c{k}"), bits)).collect()), &ORDER[..D]);
        let table = Table::new(&flat, &rows);
        let cost = |q: &[Row<D>]| short(table.run(q, &budget(256)).per_match());
        row([D.to_string(), cost(&two), cost(&all)]);
    }
    measure::<2>(rng);
    measure::<3>(rng);
    measure::<4>(rng);
    measure::<5>(rng);
    measure::<6>(rng);
    measure::<8>(rng);
}

/// Seeking from inside the scan instead of planning ahead.
fn skip(rng: &mut Rng) {
    let columns = ["Events", "Query", "Matches", "Skip-scan", "64 ranges", "1,024 ranges"];
    heading("Skip-scan on `z(t, lon, lat)`: records read (seeks) per query", &columns);
    let flat = Layout::plain("`z(t, lon, lat)`", z(vec![t(20), lon(20), lat(20)]), &[T, LON, LAT]);
    for n in [10_000, 1_000_000] {
        let events = events(rng, n);
        let table = Table::new(&flat, &events);
        for (name, degrees, days) in [("city, 1 day", 0.5, 1.0), ("region, 1 month", 10.0, 30.0), ("city, all time", 0.5, DAYS)] {
            let queries = around(rng, &events, degrees, days, 60);
            let (mut seeks, mut read, mut matched) = (0, 0, 0);
            for q in &queries {
                let matcher = flat.curve.matcher(q, Predicate::Intersects).unwrap();
                let mut from = 0;
                // Seek to the next index that may match, then read on while
                // the store's own keys may match.
                while let Some(next) = matcher.next(from).unwrap() {
                    seeks += 1;
                    let start = table.keys.partition_point(|&k| k < next);
                    let run = table.keys[start..].iter().take_while(|&&k| matcher.may_match(k).unwrap()).count();
                    matched += table.rows[start..start + run].iter().filter(|e| meets(e, q)).count();
                    read += run;
                    // The key that ended the run was read too.
                    let Some(&key) = table.keys.get(start + run) else { break };
                    read += 1;
                    from = key;
                }
            }
            let [few, many] = [64, 1024].map(|m| table.run(&queries, &budget(m)));
            assert_eq!(matched, few.matched, "skip-scan and plans must find the same records");
            let mean = |x: usize| x as f64 / queries.len() as f64;
            let pair = |read: usize, seeks: usize| format!("{:.0} ({:.0})", mean(read), mean(seeks));
            let plans = [few, many].map(|c| pair(c.read, c.seeks));
            row([n.to_string(), name.into(), format!("{:.0}", mean(matched)), pair(read, seeks)].into_iter().chain(plans));
        }
    }
}

type Section = (&'static str, fn(&mut Rng));

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let seed = args.iter().find_map(|a| a.parse().ok()).unwrap_or(7);
    let wanted: Vec<&String> = args.iter().filter(|a| a.parse::<u64>().is_err()).collect();
    let sections: [Section; 11] = [
        ("layouts", layouts),
        ("priorities", priorities),
        ("telemetry", telemetry),
        ("files", files),
        ("extremes", extremes),
        ("curves", curves),
        ("boxes", boxes),
        ("skew", skew),
        ("stores", stores),
        ("dimensions", dimensions),
        ("skip", skip),
    ];
    if let Some(unknown) = wanted.iter().find(|w| sections.iter().all(|s| s.0 != w.as_str())) {
        eprintln!("no section '{unknown}'; choose from {}", sections.map(|s| s.0).join(", "));
        std::process::exit(2);
    }
    for (name, run) in sections {
        if wanted.is_empty() || wanted.iter().any(|w| *w == name) {
            // Each section draws its own data, so it prints the same alone.
            run(&mut Rng(seed));
        }
    }
}
