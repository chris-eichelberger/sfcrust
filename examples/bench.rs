//! Phase 2 evaluation harness: the corpus C1-C14 under the evaluation plan's
//! workloads, metrics, baselines and success criteria. Prints Markdown.
//!
//! `cargo run --release --example bench [queries per workload]`

use std::sync::Arc;
use std::time::{Duration, Instant};

use sfcurve::compose::{Component, ComposedCurve, ComposedPlanner, Extent, HullPlanner, QueryProfile};
use sfcurve::{
    Curve, CurveFamily, Density, Dimension, Histogram, IndexRange, OrdinalBox, RangeComputeHints, Result,
    ZCurve,
};

const BUDGETS: [usize; 4] = [16, 64, 256, 1024];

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
}

/// A Z-order curve presented as a custom curve without an index tree.
#[derive(Debug)]
struct Opaque(ZCurve);
impl Curve for Opaque {
    fn family(&self) -> CurveFamily {
        CurveFamily::Custom
    }
    fn precisions(&self) -> &[u32] {
        self.0.precisions()
    }
    fn index(&self, p: &[u64]) -> Result<u64> {
        self.0.index(p)
    }
    fn invert(&self, i: u64) -> Result<Vec<u64>> {
        self.0.invert(i)
    }
    fn ranges(&self, q: &OrdinalBox, h: &RangeComputeHints) -> Result<Vec<IndexRange>> {
        self.0.ranges(q, h)
    }
}

fn bits(name: &str, b: u32) -> Component {
    Dimension::new(name, 0.0, 1.0, b).unwrap().into()
}
fn cells(name: &str, n: u64) -> Component {
    Dimension::with_cells(name, 0.0, 1.0, n).unwrap().into()
}
fn z(c: Vec<Component>) -> ComposedCurve {
    ComposedCurve::z_order(c).unwrap()
}
fn h(c: Vec<Component>) -> ComposedCurve {
    ComposedCurve::hilbert(c).unwrap()
}
fn rm(c: Vec<Component>) -> ComposedCurve {
    ComposedCurve::row_major(c).unwrap()
}
fn p(c: Vec<Component>) -> ComposedCurve {
    ComposedCurve::peano(c).unwrap()
}
fn extent(dims: &[&str], g: u32) -> Component {
    Extent::new(dims.iter().map(|n| Dimension::new(*n, 0.0, 1.0, g).unwrap()).collect()).unwrap().into()
}

fn corpus() -> Vec<(&'static str, ComposedCurve)> {
    let p3 = 3u64.pow(8);
    vec![
        ("C1 Z(2^16, 2^16)", z(vec![bits("x", 16), bits("y", 16)])),
        ("C1 H(2^16, 2^16)", h(vec![bits("x", 16), bits("y", 16)])),
        ("C1 RM(2^16, 2^16)", rm(vec![bits("x", 16), bits("y", 16)])),
        ("C2 Z(3 x 2^12)", z(vec![bits("x", 12), bits("y", 12), bits("t", 12)])),
        ("C2 H(3 x 2^12)", h(vec![bits("x", 12), bits("y", 12), bits("t", 12)])),
        ("C3 Z(t 2^20, H(2^18, 2^18))", z(vec![bits("t", 20), h(vec![bits("x", 18), bits("y", 18)]).into()])),
        ("C4 H(t 2^16, Z(2^16, 2^16))", h(vec![bits("t", 16), z(vec![bits("x", 16), bits("y", 16)]).into()])),
        ("C5 RM(week 2^10, Z(2^18, 2^18, 2^16))", rm(vec![bits("w", 10), z(vec![bits("x", 18), bits("y", 18), bits("t", 16)]).into()])),
        ("C6 H(RM(2^8, 2^8), 2^16)", h(vec![rm(vec![bits("a", 8), bits("b", 8)]).into(), bits("c", 16)])),
        ("C7 Z(2^4, 2^28)", z(vec![bits("x", 4), bits("y", 28)])),
        ("C8 Z(t 2^12, H(Z(2^8, 2^8), 2^16))", z(vec![bits("t", 12), h(vec![z(vec![bits("a", 8), bits("b", 8)]).into(), bits("c", 16)]).into()])),
        ("C9 Z(t 2^20, opaque(2^18, 2^18))", z(vec![
            bits("t", 20),
            ComposedCurve::with_curve(Box::new(Opaque(ZCurve::new(&[18, 18]).unwrap())), vec![bits("x", 18), bits("y", 18)]).unwrap().into(),
        ])),
        ("C10 P(3^10, 3^10)", p(vec![cells("x", 3u64.pow(10)), cells("y", 3u64.pow(10))])),
        ("C11 Z(t 2^16, P(3^8, 3^8))", z(vec![bits("t", 16), p(vec![cells("x", p3), cells("y", p3)]).into()])),
        ("C12 H(t 2^16, P(3^8, 3^8))", h(vec![bits("t", 16), p(vec![cells("x", p3), cells("y", p3)]).into()])),
        ("C13 RM(week 2^10, XZ3 g=10)", rm(vec![bits("w", 10), extent(&["x", "y", "t"], 10)])),
        ("C14 XZ2 g=12", z(vec![extent(&["x", "y"], 12)])),
    ]
}

#[derive(Clone, Copy, PartialEq)]
enum Workload {
    Box,
    Cube,
    Slab,
    Thin,
    Point,
}
const WORKLOADS: [Workload; 5] = [Workload::Box, Workload::Cube, Workload::Slab, Workload::Thin, Workload::Point];

fn log_uniform(rng: &mut Rng) -> f64 {
    2f64.powf(-1.0 - 11.0 * rng.unit())
}

/// A query on `leaves` unit dimensions, as fractions.
fn query(rng: &mut Rng, c: &ComposedCurve, w: Workload) -> Vec<(f64, f64)> {
    let leaves = c.leaves();
    let n = leaves.len();
    let cube = log_uniform(rng);
    let free = rng.below(n);
    let thin = rng.below(n);
    leaves
        .iter()
        .enumerate()
        .map(|(j, d)| {
            let cell = 1.0 / d.cells() as f64;
            let s = match w {
                Workload::Box => log_uniform(rng),
                Workload::Cube => cube,
                Workload::Slab if j == free => 1.0,
                Workload::Slab => log_uniform(rng),
                Workload::Thin if j == thin => cell * 0.5,
                Workload::Thin => log_uniform(rng),
                Workload::Point => 0.0,
            };
            let lo = (1.0 - s) * rng.unit();
            (lo, (lo + s).min(1.0))
        })
        .collect()
}

fn pct(v: &mut [f64], q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    v[((v.len() - 1) as f64 * q).round() as usize]
}

fn ratio(scanned: u128, matched: u128) -> f64 {
    scanned as f64 / matched.max(1) as f64 - 1.0
}

/// Waste of the best cover with at most `m` ranges, from an exact cover:
/// bridge the smallest gaps.
fn optimal_waste(exact: &[IndexRange], m: usize) -> u128 {
    let mut gaps: Vec<u128> = exact.windows(2).map(|w| u128::from(w[1].lower - w[0].upper - 1)).collect();
    gaps.sort_unstable();
    let bridge = exact.len().saturating_sub(m);
    gaps[..bridge].iter().sum()
}

fn exact_cover(c: &ComposedCurve, q: &[(f64, f64)]) -> Option<Vec<IndexRange>> {
    const CAP: u64 = 50_000;
    let hints = RangeComputeHints::unbounded().with_max_splits(CAP);
    let plan = c.plan(q, Some(&hints)).ok()?;
    (plan.stats.splits < CAP).then_some(plan.ranges)
}

#[derive(Default)]
struct Cell {
    ranges: Vec<f64>,
    waste: Vec<f64>,
    filter: Vec<f64>,
    time: Vec<f64>,
    heap: usize,
    vs_opt: Vec<f64>,
    zero_opt: Vec<f64>,
    hull_worse: usize,
    hull_n: usize,
    phase1: Vec<f64>,
}

fn main() {
    let per = std::env::args().nth(1).and_then(|a| a.parse().ok()).unwrap_or(40usize);
    let mut rng = Rng(2027);
    let corpus = corpus();

    println!("## Planner results ({per} queries per workload, 5 workloads)\n");
    println!("| Composition | M | ranges | waste ratio median | p99 | filter fraction | time median | p99 | peak heap |");
    println!("|---|---|---|---|---|---|---|---|---|");
    let mut summary = Vec::new();
    for (name, c) in &corpus {
        let mut cells: Vec<Cell> = BUDGETS.iter().map(|_| Cell::default()).collect();
        for &w in &WORKLOADS {
            for _ in 0..per {
                let q = query(&mut rng, c, w);
                let exact = matches!(w, Workload::Box | Workload::Cube | Workload::Point).then(|| exact_cover(c, &q)).flatten();
                for (k, &m) in BUDGETS.iter().enumerate() {
                    let hints = RangeComputeHints::default().with_max_ranges(m);
                    let start = Instant::now();
                    let plan = c.plan(&q, Some(&hints)).unwrap();
                    let t = start.elapsed();
                    let s = &plan.stats;
                    let cell = &mut cells[k];
                    cell.ranges.push(plan.ranges.len() as f64);
                    cell.waste.push(ratio(s.scanned, s.matched));
                    cell.filter.push(s.filtered as f64 / s.scanned.max(1) as f64);
                    cell.time.push(t.as_secs_f64() * 1e3);
                    cell.heap = cell.heap.max(s.peak_heap);
                    if let Some(exact) = &exact {
                        let best = optimal_waste(exact, m);
                        if best == 0 {
                            cell.zero_opt.push(s.waste as f64 / s.matched.max(1) as f64);
                        } else {
                            cell.vs_opt.push(s.waste as f64 / best as f64);
                        }
                    }
                    // The doc's baseline: the hull planner as it was, Phase 1 inside.
                    if let Ok(hull) = HullPlanner.plan(c, &q, &hints.clone().with_algorithm(sfcurve::Algorithm::Phase1)) {
                        let scanned: u128 = hull.iter().map(IndexRange::cells).sum();
                        cell.hull_n += 1;
                        if s.scanned > scanned {
                            cell.hull_worse += 1;
                        }
                    }
                    if name.starts_with("C1 ") || name.starts_with("C2 ") {
                        let raw = c.curve().unwrap();
                        let iv: Vec<(u64, u64)> = c.leaves().iter().zip(&q).map(|(d, &(a, b))| d.ordinal_interval(a, b).unwrap().unwrap()).collect();
                        let phase1 = raw.ranges(&OrdinalBox::from_bounds(&iv).unwrap(), &hints.clone().with_algorithm(sfcurve::Algorithm::Phase1)).unwrap();
                        let scanned: u128 = phase1.iter().map(IndexRange::cells).sum();
                        cell.phase1.push(ratio(scanned, s.matched));
                    }
                }
            }
        }
        for (k, cell) in cells.iter_mut().enumerate() {
            let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len().max(1) as f64;
            println!(
                "| {name} | {} | {:.0} | {:.3} | {:.2} | {:.2} | {:.2} ms | {:.2} ms | {} |",
                BUDGETS[k],
                mean(&cell.ranges),
                pct(&mut cell.waste, 0.5),
                pct(&mut cell.waste, 0.99),
                mean(&cell.filter),
                pct(&mut cell.time, 0.5),
                pct(&mut cell.time, 0.99),
                cell.heap
            );
        }
        summary.push((*name, cells));
    }

    println!("\n## Criteria\n");
    println!("| Composition | M | waste / optimal median | p99 | zero-optimum max waste | worse than hull | Phase 1 waste median | tree waste median |");
    println!("|---|---|---|---|---|---|---|---|");
    for (name, cells) in &mut summary {
        for (k, cell) in cells.iter_mut().enumerate() {
            let p1 = if cell.phase1.is_empty() { "-".to_string() } else { format!("{:.3}", pct(&mut cell.phase1, 0.5)) };
            let zero = if cell.zero_opt.is_empty() { "-".to_string() } else { format!("{:.4}", cell.zero_opt.iter().cloned().fold(0.0, f64::max)) };
            println!(
                "| {name} | {} | {:.2} ({}) | {:.2} | {zero} | {}/{} | {p1} | {:.3} |",
                BUDGETS[k],
                pct(&mut cell.vs_opt, 0.5),
                cell.vs_opt.len(),
                pct(&mut cell.vs_opt, 0.99),
                cell.hull_worse,
                cell.hull_n,
                pct(&mut cell.waste, 0.5),
            );
        }
    }

    linearity(&corpus, &mut rng);
    static_model(&corpus, &mut rng);
    density(&mut rng);
    skip_scan(&corpus, &mut rng);
}

/// Planning time against M, on cube queries of side 2^-6.
fn linearity(corpus: &[(&str, ComposedCurve)], rng: &mut Rng) {
    println!("\n## Planning time against M (median of 30 cube queries, side 2^-6)\n");
    println!("| Composition | M=256 | M=1024 | M=4096 | 4096 / 1024 |");
    println!("|---|---|---|---|---|");
    for (name, c) in corpus {
        let qs: Vec<Vec<(f64, f64)>> = (0..30)
            .map(|_| {
                c.leaves()
                    .iter()
                    .map(|_| {
                        let lo = (1.0 - 1.0 / 64.0) * rng.unit();
                        (lo, lo + 1.0 / 64.0)
                    })
                    .collect()
            })
            .collect();
        let time = |m: usize| {
            let mut t: Vec<f64> = qs
                .iter()
                .map(|q| {
                    let s = Instant::now();
                    c.plan(q, Some(&RangeComputeHints::default().with_max_ranges(m))).unwrap();
                    s.elapsed().as_secs_f64() * 1e3
                })
                .collect();
            pct(&mut t, 0.5)
        };
        let (a, b, d) = (time(256), time(1024), time(4096));
        println!("| {name} | {a:.2} ms | {b:.2} ms | {d:.2} ms | {:.1} |", d / b);
    }
}

/// Spearman correlation between predicted and measured ranges at matched
/// waste (waste equal to the matched volume), across section-curve layouts.
fn static_model(corpus: &[(&str, ComposedCurve)], rng: &mut Rng) {
    println!("\n## Static model ranking (ranges needed for waste <= matched)\n");
    println!("| Profile | Spearman | layouts |");
    println!("|---|---|---|");
    let sections: Vec<&(&str, ComposedCurve)> = corpus.iter().filter(|(n, _)| !n.starts_with("C9") && !n.starts_with("C13") && !n.starts_with("C14")).collect();
    for (label, side, slab) in [("cubes 2^-6", 1.0 / 64.0, false), ("cubes 2^-10", 1.0 / 1024.0, false), ("slabs 2^-6", 1.0 / 64.0, true)] {
        let mut predicted = Vec::new();
        let mut measured = Vec::new();
        for (_, c) in &sections {
            let spans: Vec<Option<f64>> = (0..c.leaf_count()).map(|j| (!(slab && j == 0)).then_some(side)).collect();
            let profile = QueryProfile::new(spans.clone()).unwrap();
            let est = c.estimate(&profile).unwrap();
            let matched: f64 = c.leaves().iter().zip(&spans).map(|(d, s)| (d.cells() as f64 * s.unwrap_or(1.0)).max(1.0)).product();
            predicted.push(est.iter().find(|e| e.waste <= matched).or(est.last()).unwrap().ranges.max(1.0));
            // Measured: the smallest budget whose median waste ratio is at most 1.
            let qs: Vec<Vec<(f64, f64)>> = (0..8)
                .map(|_| {
                    spans
                        .iter()
                        .map(|s| {
                            let s = s.unwrap_or(1.0);
                            let lo = (1.0 - s) * rng.unit();
                            (lo, (lo + s).min(1.0))
                        })
                        .collect()
                })
                .collect();
            let mut need = 1u64 << 14;
            for k in 0..=14 {
                let m = 1usize << k;
                let mut w: Vec<f64> = qs
                    .iter()
                    .map(|q| {
                        let plan = c.plan(q, Some(&RangeComputeHints::default().with_max_ranges(m))).unwrap();
                        ratio(plan.stats.scanned, plan.stats.matched)
                    })
                    .collect();
                if pct(&mut w, 0.5) <= 1.0 {
                    need = m as u64;
                    break;
                }
            }
            measured.push(need as f64);
        }
        println!("| {label} | {:.2} | {} |", spearman(&predicted, &measured), sections.len());
    }
}

fn ranks(v: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| v[a].total_cmp(&v[b]));
    let mut r = vec![0.0; v.len()];
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && v[idx[j + 1]] == v[idx[i]] {
            j += 1;
        }
        for k in i..=j {
            r[idx[k]] = (i + j) as f64 / 2.0 + 1.0;
        }
        i = j + 1;
    }
    r
}

fn spearman(a: &[f64], b: &[f64]) -> f64 {
    let (ra, rb) = (ranks(a), ranks(b));
    let n = a.len() as f64;
    let (ma, mb) = (ra.iter().sum::<f64>() / n, rb.iter().sum::<f64>() / n);
    let cov: f64 = ra.iter().zip(&rb).map(|(x, y)| (x - ma) * (y - mb)).sum();
    let va: f64 = ra.iter().map(|x| (x - ma).powi(2)).sum();
    let vb: f64 = rb.iter().map(|y| (y - mb).powi(2)).sum();
    cov / (va * vb).sqrt()
}

/// Scanned records with and without a density hint on clustered data.
fn density(rng: &mut Rng) {
    println!("\n## Density hint on clustered geo-temporal points (C3 layout at 2^12 per leaf)\n");
    let c = z(vec![bits("t", 12), h(vec![bits("x", 12), bits("y", 12)]).into()]);
    let hot: Vec<[f64; 3]> = (0..8).map(|_| [rng.unit(), rng.unit(), rng.unit()]).collect();
    let mut codes = Vec::new();
    let buckets = 1 << 14;
    let mut counts = vec![0.0; buckets];
    for k in 0..100_000 {
        let c0 = hot[k % hot.len()];
        let pt: Vec<f64> = c0.iter().map(|&v| (v + (rng.unit() - 0.5) * 0.05).clamp(0.0, 1.0)).collect();
        let i = c.index(&pt).unwrap();
        counts[(u128::from(i) * buckets as u128 / c.size()) as usize] += 1.0;
        codes.push(i);
    }
    codes.sort_unstable();
    let dens: Arc<dyn Density> = Arc::new(Histogram::new(c.size(), &counts).unwrap());
    let records = |ranges: &[IndexRange]| -> usize {
        ranges.iter().map(|r| codes.partition_point(|&x| x <= r.upper) - codes.partition_point(|&x| x < r.lower)).sum()
    };
    println!("| Workload | M | scanned records, uniform | with density | change | time, uniform | with density |");
    println!("|---|---|---|---|---|---|---|");
    for &w in &[Workload::Box, Workload::Cube, Workload::Slab] {
        for m in [64, 256] {
            let (mut a, mut b, mut ta, mut tb) = (0usize, 0usize, Duration::ZERO, Duration::ZERO);
            for _ in 0..60 {
                let q = query(rng, &c, w);
                let s = Instant::now();
                let plain = c.plan(&q, Some(&RangeComputeHints::default().with_max_ranges(m))).unwrap();
                ta += s.elapsed();
                let s = Instant::now();
                let dense = c.plan(&q, Some(&RangeComputeHints::default().with_max_ranges(m).with_density(dens.clone()))).unwrap();
                tb += s.elapsed();
                a += records(&plain.ranges);
                b += records(&dense.ranges);
            }
            let name = match w {
                Workload::Box => "boxes",
                Workload::Cube => "cubes",
                _ => "slabs",
            };
            println!(
                "| {name} | {m} | {a} | {b} | {:+.0}% | {:.2} ms | {:.2} ms |",
                (b as f64 / a.max(1) as f64 - 1.0) * 100.0,
                ta.as_secs_f64() * 1e3 / 60.0,
                tb.as_secs_f64() * 1e3 / 60.0
            );
        }
    }
}

/// Skip-scan cost: time per `next` call from random positions inside the
/// overlapping ranges of a 64-range plan, and per step of a forward scan
/// that jumps from each answer to the next value.
fn skip_scan(corpus: &[(&str, ComposedCurve)], rng: &mut Rng) {
    println!("\n## Skip-scan (cubes of side 2^-6, plans of 64 ranges)\n");
    println!("| Composition | random next, median | forward step, median | values skipped per step |");
    println!("|---|---|---|---|");
    for (name, c) in corpus {
        let (mut random, mut forward, mut skipped, mut steps) = (Vec::new(), Vec::new(), 0f64, 0f64);
        for _ in 0..10 {
            let q: Vec<(f64, f64)> = c
                .leaves()
                .iter()
                .map(|_| {
                    let lo = (1.0 - 1.0 / 64.0) * rng.unit();
                    (lo, lo + 1.0 / 64.0)
                })
                .collect();
            let plan = c.plan(&q, Some(&RangeComputeHints::default().with_max_ranges(64))).unwrap();
            let open: Vec<IndexRange> = plan.ranges.iter().copied().filter(|r| !r.contained).collect();
            if open.is_empty() {
                continue;
            }
            let m = c.matcher(&q, sfcurve::Predicate::Intersects).unwrap();
            for _ in 0..200 {
                let r = open[rng.below(open.len())];
                let h = r.lower + (rng.next() % (u128::from(r.upper - r.lower) + 1) as u64);
                let s = Instant::now();
                let _ = m.next(h).unwrap();
                random.push(s.elapsed().as_secs_f64() * 1e6);
            }
            for r in open.iter().take(8) {
                let mut h = r.lower;
                for _ in 0..200 {
                    let s = Instant::now();
                    let Some(v) = m.next(h).unwrap() else { break };
                    forward.push(s.elapsed().as_secs_f64() * 1e6);
                    if v > r.upper {
                        break;
                    }
                    skipped += (v - h) as f64;
                    steps += 1.0;
                    h = v + 1;
                }
            }
        }
        if random.is_empty() {
            continue;
        }
        println!(
            "| {name} | {:.1} \u{b5}s | {:.2} \u{b5}s | {:.0} |",
            pct(&mut random, 0.5),
            pct(&mut forward, 0.5),
            skipped / steps.max(1.0)
        );
    }
}
