# sfcurve

[![Code mostly written by Claude](https://img.shields.io/badge/code_mostly_written_by-Claude-D97757?logo=claude&logoColor=white)](#who-wrote-this)

Space-filling curves for multi-dimensional indexing, in Rust.

`sfcurve` maps points (and boxes) in several dimensions to a single `u64`
index so that nearby points tend to get nearby indices, and turns a query box
into a short list of index ranges to scan in a sorted key-value store. It
follows the API shape of [LocationTech SFCurve](https://github.com/locationtech/sfcurve)
and adds curve composition, a planner for composed curves, skip-scan and
bindings for Python and Java.

- **Native and self-contained.** No dependencies, and `#![forbid(unsafe_code)]`
  in the core crate.
- **Curves on boxes.** Z-order (Morton), compact Hilbert, row-major, Peano
  and XZ.
- **Curves on other tiles.** Hexagons (with the Gosper curve), dragon tiles
  (with the Heighway dragon) and triangles (with the Sierpiński curve).
- **A new curve for extremes.** The [runner-up curve](#the-runner-up-curve)
  finds the rows with extreme values in any one of up to 64 columns.
- **Composition.** Nest curves and dimensions, such as time Z-ordered with a
  Hilbert curve over longitude and latitude. Compositions that defeat
  locality are reported as diagnostics.
- **Planning that scales.** Each curve exposes an index tree, and one planner
  refines any composition best-first under a range budget, without enumerating
  combinations of child ranges.
- **Skip-scan.** A matcher answers "what is the next index at or after `i`
  that may match?" in bounded memory.
- **Bindings.** A C ABI, a Python package (standard library `ctypes`) and a
  Java package (JNI, Java 11+).

Status: version 0.2.0. The API may change before 1.0.

New to these curves? [Choosing a layout](#choosing-a-layout) matches common
kinds of data and queries to curves that suit them.

Using SFCurve, or choosing between the two?
[Compared with SFCurve](docs/sfcurve-comparison.md) has timings of both, why they
differ, and what that means in practice.

## Who wrote this

Most of the code here, with its tests, was written by
[Claude](https://claude.com), an AI assistant. A human sets the goals, guides
the design and decides what goes in. Two earlier projects, written by people,
shaped this one: the API follows LocationTech SFCurve, and the composition
model draws on [sfcs](https://github.com/cne1x/sfcs).

## Curves

| Curve | Type | Dimensions | Cells per dimension |
|---|---|---|---|
| Z-order | `ZCurve`, `Z2`, `Z3` | any number; total bits ≤ 64 | power of two, may differ per dimension |
| Compact Hilbert | `CompactHilbertCurve` | any number; total bits ≤ 64 | power of two, may differ per dimension |
| Row-major | `RowMajorCurve` | any number; total bits ≤ 64 | power of two, may differ per dimension |
| Peano | `PeanoCurve` | any number; dimensions × levels ≤ 40 | power of three, equal |
| XZ (extents) | `XzCurve`, `XZ2`, `XZ3` | 1 to 8; levels up to 15 in 4-D, 7 in 8-D | power of two, equal |
| Runner-up (extremes) | `RunnerUpCurve` | 2 to 64 | 2 to 64 levels, may differ per dimension |

| Z-order | Compact Hilbert | Peano |
|:---:|:---:|:---:|
| <img src="docs/images/z_order.png" width="270" alt="A Z-order path over 16 by 16 cells, jumping between blocks"> | <img src="docs/images/hilbert.png" width="270" alt="A Hilbert path over 16 by 16 cells, always stepping to a neighbor"> | <img src="docs/images/peano.png" width="270" alt="A Peano path over 27 by 27 cells, in vertical switchbacks"> |

Each path visits cells in index order, from light (circle) to dark (square).

Inside a composition, a dimension may have any number of cells, not only a
power of two or three. A composition's total cardinality must fit in 64 bits.

To see curves on the globe, [`visualizations/hollow-earth`](visualizations/hollow-earth/README.md)
has Blender scripts that animate them over NASA imagery of the Earth: Z-order,
Hilbert, Gosper and most of the others here. The videos are not in the
repository, but the scripts make them.

### Hexagons, dragons and triangles

`TileCurve` indexes a plane by tiles that are not boxes. Every tile, at every
level, is one contiguous index run, so these curves plan, skip-scan and
compose like the others.

| System | Cells | Order | Subtiles per level | Levels |
|---|---|---|---|---|
| `Hexagon` | hexagons | digits (generalized balanced ternary) | 7 | 1 to 22 |
| `Gosper` | hexagons | continuous: Gosper curve | 7 | 1 to 22 |
| `Twindragon` | squares | digits in base −1 + i | 2 | 1 to 64 |
| `Dragon` | squares | continuous: Heighway dragon | 2 | 2 to 64 |
| `Triangle` | equilateral triangles | digits | 4 | 1 to 32 |
| `Sierpinski` | right triangles | continuous: Sierpiński curve | 2 | 1 to 64 |

The Gosper curve, and the same cells grouped into tiles of 49. The dashed box
is the space being indexed:

![The Gosper curve over 343 hexagons, and the seven interlocking tiles it is built from](docs/images/tiles_gosper.png)

<details>
<summary>The dragon and Sierpiński curves</summary>

![The Heighway dragon curve over 512 squares, and its eight dragon-shaped tiles](docs/images/tiles_dragon.png)

![The Sierpiński curve over 512 right triangles filling a square, and its eight triangular tiles](docs/images/tiles_sierpinski.png)

</details>

- They are two-dimensional. For more dimensions, put a `compose::Tiling` in a
  composition, such as time with a Gosper curve over x and y.
- Points are given on a fine rectangular grid, which spans the largest
  rectangle found inside the root tile. The rest of the root tile is dead index
  space: none for `Sierpinski`, about half for hexagons and `Triangle`, and
  almost nine tenths for the dragons. Dead tiles hold no records, so they
  cost index bits (about three for the dragons), not reads.
- Tiles are regular in the plane. If x and y have different units or spans,
  tiles are stretched to match.
- Counts in a plan's statistics (`matched`, `waste`) are estimates by area.
  Ranges are always sound.

```rust
use sfcurve::compose::{ComposedCurve, Tiling};
use sfcurve::{Dimension, TileSystem};

let xy = Tiling::new(
    TileSystem::Gosper,
    8, // 7^8 hexagons
    Dimension::new("x", 0.0, 100.0, 20)?, // rounded to 2^20 steps first
    Dimension::new("y", 0.0, 100.0, 20)?,
)?;
let curve = ComposedCurve::z_order(vec![Dimension::with_cells("hour", 0.0, 168.0, 168)?.into(), xy.into()])?;
let i = curve.index(&[36.5, 20.0, 70.0])?;
let hexagon = &curve.outlines(i)?[0]; // its corners, in x and y
```

### The runner-up curve

Which rows are extreme in *this* column, when it could be any of dozens? Alerts
on one of 16 server metrics ask that, and so do searches for the largest values
of one of 40 sensors. An index for each column answers it, if you can keep that
many up to date. The other curves here cannot: they share 64 bits among all of
the columns, and a query that narrows only one reads most of the table.

The runner-up curve is an order made for this question. Cut each column into
levels: 0 for ordinary values, and higher the rarer they are. In every row, the
column with the highest level is the winner, and the next highest is the
runner-up. Rows are ordered by

1. the runner-up's level, highest first;
2. the winner;
3. the winner's level, highest first.

Without the first step, each column would have a leaderboard of the rows it
wins. What spoils that plan is a row that stands out in two columns. It belongs
on two leaderboards but is stored on one, so a query for the other column has to
look through all of them. Few rows are like that, so this curve puts them
first, where one range reads them all. What is left on the leaderboards is tidy:

![Where the top 1% of each of 16 columns falls in index order. Along a Hilbert curve, rows that stand out twice are scattered through every column's block. Along the runner-up curve they come first, followed by one block for each column](docs/images/extremes.png)

**What it guarantees.** The rows at level `q` or above in one column lie in at
most `q + 1` ranges, however many columns there are. Any other row in those
ranges has two other columns at level `q` or above. With `d` independent columns
and a share `e` of rows at level `q` or above in each, that is about
`1 + (d − 1)(d − 2)e / 2` rows read for each match.

**What it saves.** Rows read for each match, in a million rows of 16 independent
columns with levels at the top 1%, 0.1% and 0.01%:

| Layout | top 1%, 4 ranges | 16 ranges | top 0.1%, 4 ranges | 16 ranges | top 0.01%, 4 ranges | 16 ranges |
|---|---|---|---|---|---|---|
| Hilbert over 16 equal ranks | 85.9 | 79.7 | 859 | 797 | 8594 | 7968 |
| Hilbert over the same levels, given exact counts | 19.0 | 3.4 | 6.9 | 1.02 | 66.8 | 1.3 |
| By the most extreme column, then its level | | 14.8 | | 15.9 | | 16.0 |
| **Runner-up** | 1.9 | 1.7 | 1.09 | 1.07 | 1.01 | 1.01 |

"Exact counts" is a density hint with the number of rows at every index value,
which is the most that any histogram could tell the planner. The runner-up curve
had no hint.

In a composition, `compose::Extremes` puts the curve over your columns:

```rust
use sfcurve::compose::{ComposedCurve, Extremes};
use sfcurve::{Dimension, RangeComputeHints};

let curve = ComposedCurve::row_major(vec![
    Extremes::new(vec![
        // Levels start at the thresholds people ask about.
        Dimension::with_levels("cpu", &[70.0, 90.0, 99.0])?,
        Dimension::with_levels("errors", &[10.0, 100.0, 1000.0])?,
        Dimension::with_levels("latency", &[250.0, 1000.0, 5000.0])?,
        // and so on, up to 64 columns
    ])?
    .into(),
    Dimension::with_cells("day", 0.0, 365.0, 365)?.into(),
])?;

// 100 errors or more, in the week from day 100.
let any = (f64::NEG_INFINITY, f64::INFINITY);
let query = [any, (100.0, f64::INFINITY), any, (100.0, 106.0)];
let ranges = curve.ranges(&query, Some(&RangeComputeHints::default().with_max_ranges(16)))?;
```

**Choosing levels**

- Start where a value is rarer than about 1 in `d² / 2`: the top 3% with 8
  columns, 0.8% with 16, 0.2% with 32 and 0.05% with 64. If the columns are
  independent, that keeps rows read below two for each match.
- Then add only the thresholds that people ask for. A query for one that falls
  between two levels reads from the lower, and every level adds a range to the
  queries above it.
- If low values are the extreme ones, index the negative. If both ends are,
  index the distance from normal.

**Put a date after it, not before.** With 64 ranges, `r(runnerup(…), day)` read
1.08 rows for each match of the top 0.1% in one week, and 1.07 in a year. With
the day first, the week cost the same but the year read 838, because each day
needs a range of its own.

**It sorts files, too.** With a table's rows in this order, queries for the top
1% of one column read 2.1% of 1,000 files, skipping the rest by their maximum.
Hilbert order read 3.4% of them over the same levels, and 71% over ranks.

**When it is the wrong choice**

- *For ordinary values.* Rows that are below the first level in every column
  share one index value, so nothing narrows a query for them.
- *When columns rise together.* At a correlation of 0.5, the runner-up row above
  becomes 3.4, 3.0, 2.9, 2.5, 1.9 and 1.9. Keep one column of each group that
  moves as one.
- *When seeks are cheap, counts are exact and columns are few.* With 64 ranges,
  Hilbert over the same levels read 1.2, 1.00 and 1.01 in this test. More columns
  defeat it: with 32, it read 10.8 for the top 0.1% in 16 ranges, and the
  runner-up curve 1.5 in 4.

**How new is it?** Filing a row under its most extreme column is known from
[iMinMax](https://www.comp.nus.edu.sg/~ooibc/iminmax.pdf), whose queries then
have to look under every column, as in the third row of the table. What seems to
be new is the use of the runner-up. A search of the literature found no order
built on it; if you know of one, please open an issue.

Strictly speaking, it visits every cell once only when there are two columns, as
drawn below. With more, one index value stands for all rows with the same winner
and the same two levels. That is how 16 columns of four levels fit in 8 bits.

<img src="docs/images/runnerup.png" width="400" alt="The runner-up path over 8 by 8 levels, in L-shaped shells that start at the corner where both columns are most extreme and end at the corner where neither is">

## Quick start

The crate is not yet on crates.io; depend on it by path or Git URL.

### SFCurve-style 2-D curves

```rust
use sfcurve::geo::{HilbertCurve2D, SpaceFillingCurve2D};

let sfc = HilbertCurve2D::new(16)?; // 16 bits each for longitude and latitude
let idx = sfc.to_index(-77.0365, 38.8977);
let (lon, lat) = sfc.to_point(idx)?; // center of the cell

for r in sfc.to_ranges(-77.1, 38.8, -76.9, 39.0, None)? {
    let (lower, upper, contained) = r.tuple();
    // Scan [lower, upper]. When `contained` is true, every record in the
    // range matches the query and needs no filtering.
}
```

`ZCurve2D` has the same interface.

To work with data that SFCurve itself indexed, use the curves of the same names in
`compat`. They give [SFCurve's index values](#relationship-to-sfcurve).

### Composed curves

```rust
use sfcurve::compose::ComposedCurve;
use sfcurve::{Containment, Dimension, RangeComputeHints};

// Hour of the week, then a Hilbert curve over longitude and latitude.
let curve = ComposedCurve::row_major(vec![
    Dimension::with_cells("hour", 0.0, 168.0, 168)?.into(),
    ComposedCurve::hilbert(vec![
        Dimension::longitude(18)?.into(),
        Dimension::latitude(18)?.into(),
    ])?
    .into(),
])?;

let idx = curve.index(&[36.5, -77.0365, 38.8977])?;

let query = [(24.0, 48.0), (-77.1, -76.9), (38.8, 39.0)];
let hints = RangeComputeHints::default()
    .with_max_ranges(256)
    .with_containment(Containment::UserSpace);
let plan = curve.plan(&query, Some(&hints))?;
println!("{} ranges, {} values to scan", plan.ranges.len(), plan.stats.scanned);
```

The library checks a composition as it builds it. Combine the same two parts
with `z_order` instead, and it objects:

```rust
for d in curve.diagnostics() {
    println!("{d}");
}
// warning at $: component precisions range from 8 to 36 bits; the top 28
// levels of this z-order curve order only the widest components
```

In other words, the hour would be split last and could hardly narrow a query:
[bits are priorities](#bits-are-priorities).

Tilings compose the same way. Here row-major order puts each Gosper slice
after the last:

![Row-major over t and a Gosper curve of x and y, drawn as three slices](docs/images/tiles_composed_r_t_gosper.png)

`ComposedCurve::strict()` turns warnings into an error, for callers who want
to reject a questionable layout outright. Diagnostics cover redundant
nesting, row-major curves nested inside other curves, precision imbalance,
duplicate dimensions, misaligned slots, dead cells from padding, opaque
subtrees, bounding-region extents, dead tiles, and range amplification for a given query
profile (`ComposedCurve::diagnose` with a `compose::QueryProfile`).

### Skip-scan

```rust
use sfcurve::Predicate;

let matcher = curve.matcher(&query, Predicate::Intersects)?;
let mut next = matcher.next(0)?;
while let Some(i) = next {
    // Seek the store to `i`, read the record at key k, then continue from k + 1.
    next = matcher.next(i + 1)?;
}
```

A matcher keeps its position in the index tree between calls, so forward
scans are cheap and memory stays bounded.

### Extents

Records with an extent, such as tracks or bounding boxes, are indexed with XZ
ordering. Use `XZ2` and `XZ3` directly, or put a `compose::Extent` inside a
composition alongside ordinary dimensions. An `Extent` takes up to 8 dimensions;
for boxes in more than three, use one even if it is the only component. A curve over
`d` dimensions of `2^g` cells needs `(2^(d(g+1)) - 1) / (2^d - 1)` to fit in 64
bits, and each step of its planner looks at `2^d` children, so planning slows down
as dimensions are added. `Predicate::Intersects` and
`Predicate::Within` select which records a query matches.

## Choosing a layout

Which curve, over which columns, in what order? The advice here comes from
measurements, not folklore. This prints them in about two minutes:

```sh
cargo run --release --example use_cases
```

It builds synthetic data (a million events around 300 cities over two years,
device readings, sales, wide tables, boxes, trips), sorts each set by index as a
store would, and counts the records that plans read. **Reads** below are records
read for each one that matches: 1.0 is perfect. Unless a table says otherwise,
plans were limited to between 16 and 256 ranges; the program prints each limit.
Real data will differ, so try your own queries the same way before you commit.

Layouts are written in a short form of the [spec language](#bindings): `z` is
Z-order, `h` Hilbert, `r` row-major, `p` Peano, `xz` XZ, `runnerup` the runner-up
curve, and `lon:2^9` is a column of 2^9 cells. Interleaved columns without a count
have the same number of cells.

### Start from the use case

| Data | Typical question | Layout | Why it fits |
|---|---|---|---|
| Points on a map: shops, sensors, photos | What is in this window? | `h(lon, lat)` | Never jumps, so it wastes least when ranges are few |
| Events in space and time: sightings, calls, check-ins | This area, this period? | `r(bin, z(t, lon, lat))` | Narrows by place and time together; [rule 4](#rules-of-thumb) picks the bin |
| The same, asked by the day | This area, these days? | `r(day, h(lon, lat))` | Simple, and an expired day is one range to delete |
| History of places: weather, traffic, land | This place, any period? | `r(h(lon:2^9, lat:2^9), t)` | About four seeks, whatever the period |
| Device readings, logs, prices | This device, any period? | `r(device, t)` | One seek, no waste |
| Many tenants or categories | This tenant, then anything | `r(tenant, …)` | Each tenant is one run |
| Weekly rhythms: rush hours, opening times | Weekday mornings near here? | `r(hour:168, h(lon, lat))` | Any number of cells works; five mornings are five boxes for `plan_many` |
| Things with a size: buildings, fields, coverage | What touches this window? | `xz(x, y)` | One entry each, whatever the size |
| Trips, bookings, outages | What was going on here, then? | `r(day, xz(lon, lat))` by first day | Start the query earlier by the longest trip |
| Tables in files: Parquet, Delta, Iceberg | Filters on two or three columns | sort rows by `h(a, b)` | Gives each file a narrow range of values, which engines already skip by. No planner needed |
| Wide tables: server metrics, sensors, transactions | Which rows are extreme in this column, whichever it is? | `r(runnerup(a, b, c, …), day)` | A few ranges for any of up to 64 columns: see [the runner-up curve](#the-runner-up-curve) |
| Work to share out: meshes, map tiles, batch jobs | Equal parts, short borders | `sierpinski` or `h`, cut into equal runs | Parts are compact and in one piece |
| Densities, flows, coverage | Count per cell, compare neighbors, zoom out | `gosper`, on projected meters | All six neighbors are equally far, and `index / 7^k` is the tile `k` levels up |
| Grids refined by three, as in some solvers | Walk or share out the cells | `p(x:3^k, y:3^k)` | No padding and no jumps |

All but the runner-up curve are established uses. [GeoMesa](https://www.geomesa.org/documentation/latest/user/datastores/index_config.html)
indexes points in space and time on Z-order curves, by default in week-long bins.
[Microsoft Fabric](https://learn.microsoft.com/en-au/fabric/data-engineering/liquid-clustering)
clusters tables on two or more columns along a Hilbert curve, and
[S2](https://s2geometry.io/devguide/s2cell_hierarchy) numbers its cells along one.
[sam(oa)²](https://portal.fis.tum.de/en/publications/parallel-memory-efficient-adaptive-mesh-refinement-on-structured-/)
partitions adaptive triangle meshes along the Sierpiński curve, and
[Peano](https://arxiv.org/abs/1506.04496) traverses grids refined by three
along the Peano curve.

### Rules of thumb

1. **Put columns that queries match exactly first, in row-major order.** A
   tenant's 2° map window read 1.02 as `r(tenant:200, h(lon, lat))` and 18 as
   `z(tenant:200, lon, lat)`.
2. **Interleave only columns that queries narrow together, and no more than
   three or four.** Queries that narrowed two columns read 1.0 when only those
   two were interleaved, 2.2 with a third column, 15 with a fourth and 58 with
   a fifth.
3. **Give interleaved columns the same number of cells**, however few values
   they hold. [Bits are priorities](#bits-are-priorities).
4. **Match the time bin to the query's shape.** A typical query should cover
   about the same fraction of each interleaved column, so
   `bin ≈ duration ÷ fraction of the map's width`. One day in a 0.5° window
   gives 1 ÷ (0.5 / 360) = 720 days: use long bins, or none (reads: 1.3 with
   none or quarters, 2.8 with days). One hour worldwide gives one hour: use
   short bins (2.9 with days, 751 with none).
5. **Straighten columns before indexing them.**
   - *Mostly small values* (amounts, sizes, counts): index the logarithm or
     the rank. A filter for 5% of sales by amount read every file when amounts
     were indexed as they are, 28% as logarithms and 17% as ranks. For ranks,
     give `Dimension::with_levels` the quantiles where cells should start.
   - *Two columns that rise together* (created, updated): give the planner a
     density hint (16.7 down to 1.9), or index the difference if that is what
     you ask about (54 down to 2.5).
   - *Cycles* (hour of week, compass bearing): index the position in the
     cycle. A query across the wrap, or across the date line, is two boxes for
     `plan_many`.
6. **Index things with a size as boxes, not as centers.** Centers on `h(x, y)`
   did well while every box was small (1.7 for a small window), but with 1% of
   large ones they read 87 where `xz(x, y)` read 2.9. Give `xz` enough cells
   that one is smaller than a typical box; more cost nothing.
7. **Keep two layouts if the questions vary.** None was good at everything.
   But `r(day, h(lon, lat))` and `r(h(lon:2^9, lat:2^9), t)` together, taking
   whichever plan has the smaller `stats.expected_records`, read 2.6 or less
   for every shape of query tried except an hour of the whole world (19).
   Alone, their worst were 63 and 13,426. Plans need a density hint to fill in
   `expected_records`.

Bins in front put all new records at the end of the index. That makes old data
easy to drop, but in a distributed store it sends every write to one server.
Putting a small hash column before the bin spreads writes out, at the price of
one set of ranges per hash value.

A query on a binned layout becomes up to three boxes: the first bin, the last,
and the whole ones between. `binned` in
[`examples/use_cases.rs`](examples/use_cases.rs) shows how.

### Bits are priorities

Inside `z(…)` and `h(…)`, the component with the most bits is split first, until
the others catch up. So a column's cell count sets its place in the queue as
well as its resolution. Here are the same four slices of `t` and the same 8 × 8
grid under two layouts. In row-major order `t` comes first, and the slices
follow one another from light to dark:

![Row-major over t and a Hilbert curve of x and y: four slices, each darker than the last](docs/images/composed_r_t_h.png)

In Z-order, `t` has 2 bits against the grid's 6, so it is split last. Every
slice runs through all the shades, and a query for one value of `t` finds its
records scattered along the whole index:

![Z-order over t and a Hilbert curve of x and y: four slices that all run from light to dark](docs/images/composed_z_t_h.png)

The effect on real queries is large:

| Query | Layout | Result |
|---|---|---|
| Weekday mornings near a place | `z(hour:168, h(lon:2^18, lat:2^18))` | 12.8 reads, no better than ignoring the hour (12.3) |
| | `z(hour:2^18, lon:2^18, lat:2^18)` | 2.3 reads |
| | `r(hour:168, h(lon:2^18, lat:2^18))` | 1.2 reads |
| One month of a sales table in 1,000 files | `z(customer:2^20, date:730)` | reads all of the files |
| | `z(customer:2^20, date:2^20)` | reads 8.5% of them |

More cells than values cost index bits and nothing else. To favor a column,
give it more cells than the others; to put it strictly first, use row-major.

### What each curve is good for

| Curve | What is special about it | Use it for | Reads with 4 / 16 ranges | Border of a shard |
|---|---|---|---|---|
| Row-major | Records that share the first columns form one run | exact matches, time bins | 15.0 / 14.7 | 5.09 |
| Z-order | About four times quicker to compute than Hilbert; any cell counts, no padding; the index never falls as a coordinate rises | uneven columns, fast loading, stores that take a single range | 2.0 / 1.2 | 1.42, often in two parts |
| Hilbert | Always steps to a neighbor | map windows, file clustering, shards | 1.6 / 1.1 | 1.34 |
| Peano | The same, in base 3 | grids refined by three | 1.7 / 1.1 | 1.35 |
| Gosper | The same, over hexagons | densities, flows, coverage | 1.9 / 1.2 | 1.80 |
| Hexagon digits | Hexagons without the turns | the same, when only the cells matter | 2.4 / 1.3 | 2.13, in parts |
| Sierpinski | The same, over triangles; no dead space | meshes and shards | 1.8 / 1.2 | 1.23 |
| Triangle digits | Equilateral triangles | triangular grids | 3.8 / 1.3 | 2.18, in parts |
| Runner-up | Keeps each column's rarest values together | extreme values in wide tables | not for windows | |
| Dragon, Twindragon | Squares in dragon-shaped tiles | teaching and research; nine tenths of the index is dead space | 2.4 / 1.3, 3.6 / 1.5 | 2.82, and 4.60 in parts |

Reads are for square windows over uniform points. Borders are for 100 equal
shards of the whole curve, as multiples of the border of a square of the same
area.

- **With 64 ranges or more, the choice hardly matters.** Every curve but
  row-major read between 1.03 and 1.1, so choose by the other qualities above.
- **For stores that take one range, use Z-order.** Every match lies between
  the index of the query's lowest corner and that of its highest, so
  `WHERE key BETWEEN a AND b` misses nothing. On a Hilbert curve the same query
  loses records. But one range is costly (15 reads, against 2.0 for four), so
  `OR` a few together if you can.
- **For shards, use Sierpinski or Hilbert.** Their shards come in one piece. When
  the number of shards is a power of four, Hilbert and Z-order shards are both
  perfect squares.
- **Hexagons do not save reads.** A circle touches only 1–3% fewer hexagons than
  squares. Their point is that all six neighbors are equally far away, and that
  tiles nest exactly, where [H3's](https://h3geo.org/docs/highlights/indexing)
  only roughly contain their children.

![A square cut into ten equal shards along four curves: strips, blocks with two of them split, compact interlocking blocks, and triangular blocks](docs/images/shards.png)

### When not to use one

- **Every query matches all its columns exactly**, or sorts by one. An ordinary
  composite key does that.
- **More than four columns matter.** Index the two or three that narrow
  queries most, and filter by the rest. The exception is asking for extreme
  values, which [the runner-up curve](#the-runner-up-curve) finds in any of 64.
- **You want nearest neighbors among embeddings.** Use a vector index.
- **The data is small.** A million records took about 17 ms to read in memory,
  and 0.7 ms through the index. Below some tens of thousands, just read them.
- **You need cells of similar size all over the globe.** These curves are flat,
  so cells in degrees narrow toward the poles. S2 and H3 work on the sphere.

<details>
<summary>The measurements for events, files, boxes, trips and extreme values</summary>

Events in space and time: reads (seeks) with at most 256 ranges. "City" is 0.5°
wide and "region" 10°.

| Layout | city, 1 day | city, 1 month | city, 1 year | region, 1 month | world, 1 day | world, 1 hour |
|---|---|---|---|---|---|---|
| `z(t, lon, lat)` | 1.3 (250) | 1.6 (239) | 2.8 (247) | 1.2 (250) | 42.7 (252) | 751 (256) |
| `r(quarter, z(t, lon, lat))` | 1.3 (255) | 2.6 (251) | 4.7 (256) | 1.2 (254) | 6.5 (246) | 97.5 (254) |
| `r(week, z(t, lon, lat))` | 1.9 (247) | 5.0 (256) | 9.1 (256) | 1.3 (256) | 1.6 (231) | 9.5 (246) |
| `r(day, z(t, lon, lat))` | 2.8 (256) | 7.8 (256) | 88.9 (256) | 1.7 (256) | 1.08 (256) | 2.9 (218) |
| `r(day, h(lon, lat))` | 1.8 (249) | 1.3 (252) | 63.2 (256) | 1.1 (250) | 2.0 (1) | 18.7 (1) |
| `r(h(lon:2^9, lat:2^9), t)` | 2.3 (4) | 2.8 (4) | 2.6 (4) | 11.2 (256) | 726 (1) | 13426 (1) |
| the last two, chosen per query | 1.9 (214) | 1.3 (234) | 2.6 (4) | 1.1 (251) | 2.0 (1) | 18.7 (1) |

Sales in 1,000 files: share of files that minimum and maximum values cannot rule
out.

| Sorted by | 1 month | 1% of customers | both | 5% of amounts |
|---|---|---|---|---|
| date | 4.3% | 100.0% | 4.3% | 100.0% |
| `h(customer:2^20, date:2^20)` | 8.0% | 4.8% | 0.4% | 100.0% |
| `z(customer:2^20, date:2^20)` | 8.5% | 7.4% | 0.6% | 100.0% |
| `z(customer:2^20, date:730)` | 100.0% | 1.1% | 1.1% | 100.0% |
| `h(customer, date, amount)`, 2^20 each | 8.7% | 6.2% | 0.7% | 100.0% |
| the same, amount as its logarithm | 13.4% | 10.8% | 1.7% | 28.3% |
| the same, amount as its rank | 15.7% | 13.5% | 2.1% | 17.2% |

Half a million boxes, most of them 1/16,000 to 1/500 of the map: reads (seeks)
with at most 64 ranges.

| Layout | all small, 1/16 window | 1/128 window | 1% large, 1/16 window | 1/128 window |
|---|---|---|---|---|
| `xz(x:2^16, y:2^16)` | 1.3 (64) | 1.4 (64) | 1.3 (64) | 2.9 (64) |
| `xz(x:2^6, y:2^6)` | 2.2 (24) | 21.3 (15) | 2.2 (24) | 14.3 (15) |
| centers on `h(x, y)`, queries grown to suit | 1.1 (64) | 1.7 (64) | 5.8 (63) | 86.5 (63) |

Trips of up to 3° and 8 hours, as boxes: reads (seeks) with at most 256 ranges.
XZ-order files a box by its longest side, as a fraction of each column. A trip is
a bigger part of the map than of two years, so `xz(t, lon, lat)` blurs the time.

| Layout | city, 1 day | region, 1 week | city, all time |
|---|---|---|---|
| `xz(t, lon, lat)` | 6.1 (256) | 2.0 (256) | 2.2 (256) |
| `r(day, xz(lon, lat))`, by start | 2.6 (256) | 1.3 (256) | 70.2 (200) |
| `r(xz(lon, lat), t)`, by start | 1.7 (197) | 105 (156) | 1.4 (58) |

The extreme values of any one of 16 independent columns, in a million rows: reads
(seeks). Levels start at the top 1%, 0.1% and 0.01%.

| Layout | top 1%, 4 ranges | 16 | 64 | top 0.1%, 4 ranges | 16 | 64 | top 0.01%, 4 ranges | 16 | 64 |
|---|---|---|---|---|---|---|---|---|---|
| `h` over 16 equal ranks | 85.9 (1) | 79.7 (4) | 73.4 (12) | 859 (1) | 797 (4) | 734 (12) | 8594 (1) | 7968 (4) | 7344 (12) |
| `h` over the levels | 100 (1) | 100 (1) | 100 (1) | 688 (1) | 563 (4) | 438 (12) | 6880 (1) | 5632 (4) | 4385 (12) |
| the same, given exact counts | 19.0 (2) | 3.4 (9) | 1.2 (58) | 6.9 (2) | 1.02 (12) | 1.00 (32) | 66.8 (2) | 1.3 (13) | 1.01 (39) |
| `runnerup` | 1.9 (4) | 1.7 (8) | 1.7 (8) | 1.09 (4) | 1.07 (9) | 1.07 (10) | 1.01 (4) | 1.01 (4) | 1.01 (4) |
| by the most extreme column, then its level |  | 14.8 (16) |  |  | 15.9 (16) |  |  | 16.0 (16) |  |

The same, when the columns have a correlation of 0.5:

| Layout | top 1%, 4 ranges | 16 | 64 | top 0.1%, 4 ranges | 16 | 64 | top 0.01%, 4 ranges | 16 | 64 |
|---|---|---|---|---|---|---|---|---|---|
| `h` over 16 equal ranks | 85.5 (1) | 79.5 (4) | 73.3 (12) | 855 (1) | 795 (4) | 733 (12) | 8552 (1) | 7946 (4) | 7335 (12) |
| `h` over the levels | 100 (1) | 100 (1) | 100 (1) | 688 (1) | 563 (4) | 438 (12) | 6880 (1) | 5632 (4) | 4384 (12) |
| the same, given exact counts | 17.0 (2) | 3.0 (8) | 2.0 (43) | 5.8 (2) | 1.6 (11) | 1.2 (39) | 56.9 (2) | 10.7 (11) | 6.1 (43) |
| `runnerup` | 3.4 (4) | 3.0 (8) | 3.0 (8) | 2.9 (4) | 2.5 (9) | 2.5 (10) | 1.9 (4) | 1.9 (4) | 1.9 (4) |
| by the most extreme column, then its level |  | 9.1 (16) |  |  | 12.1 (16) |  |  | 13.7 (16) |  |

The top 0.1% by number of columns, in a quarter of a million rows:

| Columns | `h` over the levels, given exact counts, 16 ranges | `runnerup`, 4 ranges | Index bits: `h` | `runnerup` |
|---|---|---|---|---|
| 4 | 1.00 (2) | 1.00 (3) | 8 | 6 |
| 8 | 1.00 (7) | 1.01 (4) | 16 | 7 |
| 16 | 1.01 (11) | 1.08 (4) | 32 | 8 |
| 32 | 10.8 (8) | 1.5 (4) | 64 | 9 |
| 64 | does not fit | 2.8 (4) | 128 | 10 |

The top 0.1% of any one of 16 columns, within a period:

| Layout | 1 week, 16 ranges | 64 ranges | 1 year, 16 ranges | 64 ranges |
|---|---|---|---|---|
| `r(day)` | 1000 (1) | 1000 (1) | 1000 (1) | 1000 (1) |
| `r(day, runnerup)` | 3.4 (16) | 1.08 (51) | 1000 (1) | 838 (64) |
| `r(runnerup, day)` | 4.1 (16) | 1.08 (43) | 1.07 (9) | 1.07 (10) |

Share of 1,000 files that hold a value in the top 1%, 0.1% or 0.01% of the column
asked about, and so cannot be skipped by its maximum:

| Sorted by | top 1% | top 0.1% | top 0.01% |
|---|---|---|---|
| arrival | 100.0% | 63.2% | 9.5% |
| `h` over 16 equal ranks | 71.3% | 50.9% | 9.2% |
| `h` over the levels | 3.4% | 0.6% | 0.2% |
| `runnerup` | 2.1% | 0.4% | 0.3% |

</details>

## Planning

All curves, raw and composed, plan through one engine:

1. **Refine.** Walk the curve's index tree best-first by estimated waste
   (values scanned that do not match). Stop at about `refine_factor × max_ranges`
   distinct ranges.
2. **Select.** Bridge the cheapest gaps until at most `max_ranges` ranges
   remain. With a nonzero filter price, a dynamic program chooses instead.

One query on each tile system, limited to 12 ranges. Blue cells touch the
query; orange cells are read only to stay within the limit:

![A box query planned on six tile systems, with a few extra cells around each edge](docs/images/tiles_query_plans.png)

`RangeComputeHints` controls this:

| Hint | Default | Effect |
|---|---|---|
| `with_max_ranges(m)` | 1024 | Range budget. `RangeComputeHints::unbounded()` plans exactly. |
| `with_precision(d)` | none | Stop refining below tree depth `d`. |
| `with_refine_factor(ρ)` | 4 | How far refinement runs past the budget before Select. |
| `with_max_splits(n)` | none | Hard cap on planner work. |
| `with_cost(α, β)`, `with_filter_price(γ)` | | Cost per range, per scanned value, and per filtered record. |
| `with_containment(c)` | `UserSpace` | What `contained` promises; see below. |
| `with_priority(p)` | `Waste` | `WastePerRange` scans 0.5–1.6% less at small budgets but plans more slowly. |
| `with_density(d)` | uniform | A `Histogram` makes waste estimates follow the data. |
| `with_algorithm(a)` | `Tree` | `Phase1` selects the earlier per-curve planners, kept as a baseline. |

`plan` returns ranges plus `PlanStats` (splits, values scanned, matched,
waste, expected records). `plan_many` and `ranges_many` plan the union of
several boxes. `compose::QueryProfile`, `estimate` and `suggest_precision`
analyze a layout before any data is written, unless it holds a `runnerup`.

### Which settings when

| Situation | Setting | What it did |
|---|---|---|
| Records in memory | `with_max_ranges(4)` to `(16)`, and `with_refine_factor(1)` | Each range takes about 1 µs to plan, more than it saves past 16. The refine factor cut planning to under a third, for 3–7% more reads |
| Seeks are expensive: disks, remote and object stores | `with_cost(s, 1.0)` and `with_density(…)`, where `s` is the number of records you could read in the time of one seek | Beat the best fixed limit by 4–18%, whether a seek cost 30, 1,000 or 30,000 records |
| The store can seek during a scan: embedded B-trees, LSM iterators | a `matcher`, not a plan | On a region and month, reads of a 1,024-range plan with a ninth of the seeks |
| Filters are expensive: polygon tests, decoding | `with_filter_price` | 92% of a map window's matches skipped the filter, up from none. Planning took four times as long |
| Clustered or correlated data | `with_density`, one bucket per 60 or so records | 1.9 down to 1.6 on a region and month; 16.7 down to 1.9 on correlated columns |
| Planning time must be bounded | `with_max_splits` | |
| Each bin is its own table or file | one plan per bin | The range limit then applies to each bin, not to all of them |
| Several boxes: weekday mornings, the date line, lists of ids | `plan_many` | One range limit for all of the boxes |

Two traps:

- **`with_cost` needs `with_density`.** Without it, every index *value* counts as a
  record, no gap looks cheap enough to bridge, and plans cost up to 68 times as
  much. If you only know how many records there are,
  `Histogram::new(curve.size(), &[count])` puts prices in records. That came
  within a third of the best fixed limit. It does not suit `runnerup`, which has
  most of the records at one index value: give it a histogram that shows that.
- **Few ranges are marked `contained` by default.** Neighboring ranges are
  merged to stay within the limit, and one that needs a filter spoils the rest.
  Set a filter price if you rely on the flag.

Python and Java can set the range limit and containment. The other settings are
in Rust only.

### Containment

`Containment::UserSpace` (the default) marks a range contained only when
every record that can be stored in it lies inside the user-space query. Edge
cells also hold clamped and out-of-bounds values, so they are certified only when
the query takes those in: an upper bound of `f64::INFINITY` admits a column's last
cell, and a column left open at both ends admits all of its cells.
Under this setting a caller can safely skip filtering contained ranges.

`Containment::Ordinal` matches SFCurve: a range is contained when every cell
lies inside the query's ordinal box. A cell at the edge of the query can then
hold values just outside it.

## Bindings

The `ffi` crate (`sfcurve-ffi`) builds a shared library with a C ABI and JNI
entry points. Bindings describe curves with a small spec language:

```
curve    := ("z" | "h" | "r" | "p") "(" item ("," item)* ")" | sfcurve
sfcurve  := "sfcurve_z(" cells ")" | "sfcurve_h(" bits ")"
item     := curve | "xz(" dim ("," dim)* ")" | tiling | extremes | dim
tiling   := ("hexagon" | "gosper" | "twindragon" | "dragon" | "triangle" | "sierpinski")
            "(" levels "," dim "," dim ")"
extremes := "runnerup(" dim ("," dim)* ")"
dim      := name ":" min ":" max ":" cells | name ":[" threshold ("," threshold)* "]"
cells    := int | int "^" int
```

For example, `r(hour:0:168:168, h(lon:-180:180:2^18, lat:-90:90:2^18))`, or
`r(w:0:4:4, xz(x:0:16:16, y:0:16:16))` for an extent. Thresholds cut a column into
levels, as in `r(runnerup(cpu:[70,90,99], errors:[10,100]), day:0:365:365)`. A
tiling or a `runnerup` can also be a whole spec, as in
`gosper(5, x:0:1:2^20, y:0:1:2^20)`. `sfcurve_z(65536)` and `sfcurve_h(16)` give
[SFCurve's index values](#relationship-to-sfcurve) for `lon` and `lat`. Query bounds may be infinite.

Build the library with:

```sh
cargo build --release -p sfcurve-ffi   # target/release/libsfcurve_ffi.{so,dylib} or sfcurve_ffi.dll
```

### Python

`bindings/python/sfcurve` uses only the standard library. It finds the
library through `SFCURVE_LIB`, the package directory, or `target/release`.

```python
import sfcurve

with sfcurve.Curve("r(hour:0:168:168, h(lon:-180:180:2^18, lat:-90:90:2^18))") as curve:
    i = curve.index([36.5, -77.0365, 38.8977])
    box = [(24, 48), (-77.1, -76.9), (38.8, 39.0)]
    for r in curve.ranges(box, max_ranges=256):   # IndexRange(lower, upper, contained)
        ...
    with curve.matcher(box) as m:
        first = m.next(0)
```

Two scripts in `bindings/python/examples` draw the curves as PNGs (they need
matplotlib): `draw_curves.py` and `draw_tiles.py`.

### Java

`bindings/java` has package `org.eichelberger.sfcurve` and targets Java 11. It
loads the library from the `sfcurve.library` system property or
`java.library.path`. Index values are unsigned 64-bit numbers held in `long`s;
compare them with `Long.compareUnsigned`.

```java
try (Curve curve = new Curve("r(hour:0:168:168, h(lon:-180:180:2^18, lat:-90:90:2^18))")) {
    long i = curve.index(36.5, -77.0365, 38.8977);
    double[][] box = {{24, 48}, {-77.1, -76.9}, {38.8, 39.0}};
    for (IndexRange r : curve.ranges(box, 256)) { /* r.lower(), r.upper(), r.contained() */ }
    try (Matcher m = curve.matcher(java.util.Collections.singletonList(box), Predicate.INTERSECTS)) {
        java.util.OptionalLong first = m.next(0);
    }
}
```

### C

The C functions are declared and documented, including their safety
contracts, in `ffi/src/capi.rs`. There is no generated header yet. Functions
return 0 for success, 1 for "none", and −1 for an error, whose message is
available from `sfc_last_error()`.

## Relationship to SFCurve

| SFCurve (Scala) | sfcurve (Rust) |
|---|---|
| `SpaceFillingCurve2D` | `geo::SpaceFillingCurve2D` |
| `toIndex` / `toPoint` / `toRanges` | `to_index` / `to_point` / `to_ranges` |
| `ZCurve2D`, `HilbertCurve2D` | `geo::ZCurve2D`, `geo::HilbertCurve2D` |
| the same, with the same index values | `compat::ZCurve2D`, `compat::HilbertCurve2D` |
| `IndexRange`, `CoveredRange`, `OverlappingRange` | `IndexRange` with a `contained` flag |
| `RangeComputeHints` | `RangeComputeHints` |
| `Z2`, `Z3` | `Z2`, `Z3` |

The API has the same shape, but the longitude/latitude curves in `geo` give index
values that are **not** bit-identical to SFCurve's, so data indexed with one cannot
be queried with the other. Raw `Z2` and `Z3` values are the same. The default
containment semantics also differ (see [Containment](#containment)).

For data that SFCurve indexed, or will read, use `compat`:

```rust
use sfcurve::compat::{HilbertCurve2D, ZCurve2D};

let z = ZCurve2D::new(65_536)?;    // cells per dimension, as in SFCurve
let h = HilbertCurve2D::new(16)?;  // bits per dimension
```

These give SFCurve's index for every longitude and latitude in bounds, and decode it
to the same point. Two things differ on purpose: values out of bounds go to the
nearest cell, where SFCurve fails or returns an index with no meaning, and ranges
come from this crate's planner, so they never miss a record. For new data that
SFCurve never touches, prefer `geo`.

[Compared with SFCurve](docs/sfcurve-comparison.md) times both libraries and
explains the differences. The code and raw results are in
[`benchmarks/sfcurve`](benchmarks/sfcurve/README.md). In short:

- Hilbert is 8 to 14 times faster here. SFCurve is faster for points on
  `ZCurve2D`: 1.3 times to encode, and almost 5 times to decode.
- With the same range limit, the default planner here takes 5 to 10 times as
  long as SFCurve's, and its plans read less. On raw curves, `Phase1` is as fast
  as SFCurve or faster.
- SFCurve's Hilbert queries can miss records.

The composition model draws on [sfcs](https://github.com/cne1x/sfcs).

## Development

```sh
cargo test --workspace                       # unit and integration tests
cargo test --workspace --release
cargo clippy --workspace --all-targets -- -D warnings
cargo run --release --example bench          # planner benchmark over 14 layouts
cargo run --release --example plan_timing
cargo run --release --example use_cases      # the numbers in "Choosing a layout"

# bindings (after building the library)
python3 -m unittest discover -s bindings/python/tests
javac --release 11 -d bindings/java/out $(find bindings/java/src -name '*.java')
java -Djava.library.path=target/release -cp bindings/java/out org.eichelberger.sfcurve.CurveTest
```

Most tests compare planner output against brute force: plans must cover every
matching cell, `contained` must never be wrong, and unbounded plans must be
exact. CI runs all of the above, a build on the minimum Rust version, and
the bindings on JDK 11, 17 and 21.

### Layout

```
src/            core crate: curves, dimensions, index trees, planner engine
src/compose/    composition, diagnostics, the composed planner, analysis
src/tile.rs     hexagon, dragon and triangle curves
src/runnerup.rs the runner-up curve
src/geo.rs      SFCurve-style 2-D API
src/compat.rs   the same curves with SFCurve's index values
ffi/            C ABI, JNI and the spec parser (the only unsafe code)
bindings/       Python and Java packages and their tests
examples/       benchmarks, and the measurements in "Choosing a layout"
benchmarks/     the comparison with SFCurve: code and results
docs/           the page about that comparison, and the images in this file
tests/          public-API integration tests
visualizations/ Blender scripts that animate curves on the globe
```

## Minimum Rust version

1.75 for the libraries.

## License

Apache-2.0.
