# Compared with SFCurve

This crate follows the API of
[LocationTech SFCurve](https://github.com/locationtech/sfcurve), a Scala
library. This page shows how long both take to do the same work, why the times
differ, and what that means when you choose or use one of them.

| Average, on one thread | This crate | SFCurve |
|---|---|---|
| Encode a longitude and latitude, Z-order | 8.0 ns | **6.4 ns** |
| Decode one | 22.4 ns | **4.7 ns** |
| Encode a longitude and latitude, Hilbert | **29 ns** | 407 ns |
| Decode one | **59 ns** | 473 ns |
| Plan a box on `Z2`, with at most 256 ranges | 227 µs, or **18 µs** with `Phase1` | 24 µs |
| Plan a box on `Z3`, with at most 256 ranges | 260 µs, or **20 µs** with `Phase1` | 43 µs |
| Plan a box exactly on `ZCurve2D` | **252 µs** | 579 µs |
| Plan a box exactly on `HilbertCurve2D` | **259 µs** | 2,478 µs, after [a fix](#sfcurves-hilbert-queries-can-miss-records) |

`Z2` and `Z3` are raw curves over whole numbers. `ZCurve2D` and
`HilbertCurve2D` index longitude and latitude. `Phase1` is this crate's simpler
planner, for raw curves only:
`RangeComputeHints::default().with_algorithm(Algorithm::Phase1)`.

These are the results of 28 December 2026, for commit `bdd1533` of this crate
and
[`8d993bb`](https://github.com/locationtech/sfcurve/commit/8d993bb810ca0470141cfbfe673cb610adc3c2c1)
of SFCurve, its latest. This project timed them itself, on synthetic data and
one computer. [How it was measured](#how-it-was-measured) has the details. The
code and raw results are in
[`benchmarks/sfcurve`](../benchmarks/sfcurve/README.md), so you can check them
or run it yourself.

## What this means in practice

- **Choose by language first.** SFCurve runs inside the JVM. From Java, a call
  to this crate's native library takes 0.1 µs to encode a point and 0.2 µs to
  decode one. For Z-order, that's many times as long as SFCurve needs. For
  Hilbert, it's 3 to 5 times as fast as SFCurve. From Rust, Python and C, this
  crate is the one to use.
- **The speed of points rarely matters for Z-order, but can for Hilbert.** On
  one thread, encoding a billion Z-order points takes 8.0 seconds here and 6.4
  in SFCurve, which is little next to storing them. With Hilbert it's 29
  seconds against almost 7 minutes. Decoding a billion Z-order points takes 22
  seconds here and 5 in SFCurve. That counts only if you turn indexes back into
  coordinates in bulk.
- **Set a range limit in both.** Their defaults are far apart. With no
  settings, `ZCurve2D` here returns 378 ranges on average and reads 1.5% too
  much, while SFCurve returns 40 and reads 11% too much. The extra ranges suit
  large results. If a seek costs as much as reading 100 records, they pay off
  only when a box holds about 350,000 records or more.
  - Here, see [Which settings when](../README.md#which-settings-when).
  - In SFCurve, pass `maxRanges` to `Z2.zranges` or `Z3.zranges`, and
    `maxRecurse = Some(32)` with it, or planning still stops after 7 levels.
    `ZCurve2D.toRanges` takes only a number of levels. Without a limit,
    `Z3.zranges` returned up to 15,589 ranges for one box.
- **Spend planning time where seeks are slow.** For the same reads, the default
  planner here needs the fewest ranges: about half as many as SFCurve on `Z3`,
  and a tenth fewer on `Z2`. That makes up for its longer planning once a seek
  takes more than about 1 µs on `Z3` or 6 µs on `Z2`, as it does on any disk or
  network. For records in memory, use few ranges, or `Phase1` on a raw curve.
- **`contained` lets you skip more here.** This crate marks a range only if
  every record in it must be [inside the box](../README.md#containment), so you
  don't need to filter those records. SFCurve marks a range if the box touches
  all of its cells, and records near the border can still be outside. This
  crate marks few ranges by default:
  [a filter price](../README.md#which-settings-when) gets you more.
- **Don't rely on SFCurve's `HilbertCurve2D.toRanges` as it is.** A quarter of
  the test queries failed or missed records:
  [see below](#sfcurves-hilbert-queries-can-miss-records).
- **Switching means indexing again, unless you use `compat`.** The curves
  compared here give a longitude and latitude different index values. Only raw
  `Z2` and `Z3` values are the same. SFCurve's Hilbert curve also decodes to the
  corner of a cell, not to its middle. For existing data, `compat::ZCurve2D` and
  `compat::HilbertCurve2D` in this crate give SFCurve's index values. They were
  not timed for this page.

## Points

Nanoseconds for each point:

| Curve | Encode: this crate | SFCurve | Decode: this crate | SFCurve |
|---|---|---|---|---|
| `Z2` (raw, 2 × 31 bits) | **1.6** | 4.1 | **1.5** | 2.9 |
| `Z3` (raw, 3 × 21 bits) | **3.6** | 5.1 | **2.4** | 4.5 |
| `ZCurve2D` (lon/lat, 2 × 16 bits) | 8.0 | **6.4** | 22.4 | **4.7** |
| `HilbertCurve2D` (lon/lat, 2 × 16 bits) | **28.8** | 407 | **59** | 473 |

The reasons on this page come from reading the code of both libraries, not from
profiling SFCurve.

**Raw `Z2` and `Z3`.** Both libraries spread and collect the bits with the same
shifts and masks. The Rust compiler turned the benchmark's loops into vector
code, which handles two points at once, so expect a smaller gap in code that
takes one point at a time. SFCurve's encoding times also include following a
pointer to each point, because of how the benchmark stores them.

**`ZCurve2D`.** To find the cell, SFCurve subtracts and divides. This crate
also multiplies first, so that edges at round numbers stay exact, and puts
values out of bounds in the nearest cell. To decode, SFCurve multiplies and
adds. This crate finds both edges of the cell, exactly as encoding rounds them,
and returns the middle. For the middle itself, that care makes no practical
difference: the two agree to within a few nanometers. The exact edges are there
for queries, where they decide which ranges can be marked `contained`.

**`HilbertCurve2D`.** This crate looks up one table entry for each level of the
curve. SFCurve uses [uzaygezen](https://github.com/aioaneid/uzaygezen), which
works out each turn for any number of dimensions. It also creates several
objects for each point.

## Plans

- **Ranges** counts separate stretches of the index, each of which costs a
  store one seek. This crate also splits a range where `contained` changes.
  Those parts touch and can be scanned in one go, so they count once here.
- **Reads** is the number of records read for each one that matches. 1.10 means
  10% too many.

### With the same limit

Each entry has the time, the ranges and the reads, as averages over 690 boxes:

| Curve and limit | This crate, default | This crate, `Phase1` | SFCurve |
|---|---|---|---|
| `Z2`, 16 | 20.8 µs · 15 · 1.27 | 2.2 µs · 7 · 1.58 | 2.3 µs · 6 · 1.69 |
| `Z2`, 64 | 64 µs · 61 · 1.10 | 6.2 µs · 23 · 1.26 | 7.3 µs · 20 · 1.28 |
| `Z2`, 256 | 227 µs · 244 · 1.04 | 17.9 µs · 83 · 1.10 | 23.8 µs · 69 · 1.11 |
| `Z2`, 1,024 | 868 µs · 975 · 1.01 | 61 µs · 340 · 1.04 | 87 µs · 269 · 1.06 |
| `Z3`, 16 | 27.2 µs · 15 · 2.16 | 2.8 µs · 9 · 3.32 | 5.2 µs · 12 · 3.39 |
| `Z3`, 64 | 75 µs · 60 · 1.58 | 7.0 µs · 31 · 1.92 | 13.9 µs · 38 · 2.16 |
| `Z3`, 256 | 260 µs · 240 · 1.34 | 20.1 µs · 109 · 1.49 | 43 µs · 122 · 1.64 |
| `Z3`, 1,024 | 982 µs · 952 · 1.20 | 67 µs · 375 · 1.32 | 147 µs · 386 · 1.36 |

At the same limit, the default planner here takes 5 to 10 times as long as
SFCurve's, and reads less. It's fairer to compare plans that read about the
same. For 1.10 on `Z2`, the default planner takes 64 µs and needs 61 ranges,
`Phase1` takes 18 µs and needs 83, and SFCurve takes 24 µs and needs 69. For
about 1.6 on `Z3`, the default planner takes 75 µs and needs 60 ranges, and
SFCurve takes 43 µs and needs 122. `Phase1` gets down to 1.5 in 20 µs, with
109.

**Why the default planner takes longer.** SFCurve splits cells level by level.
It stops as soon as its ranges and unfinished cells reach the limit, and then
joins neighbors. That leaves a quarter to three quarters of the ranges allowed.
This crate's default planner splits the cell with the most waste first. It goes
on to about four times the limit, then closes the smallest gaps until the plan
fits. So it does several times the work, and uses about 95% of the limit. Each
range takes 1 to 2 µs to plan, against 0.3 to 0.5 µs in SFCurve.

**Why `Phase1` is quick.** It goes level by level too, but keeps its cells in
plain arrays, where SFCurve creates an object for each cell.

### Without settings, and exact

Times are in microseconds, and "typical" is the median box:

| Curve | Library | Time: typical | average | longest | Ranges: typical | average | most | Reads |
|---|---|---|---|---|---|---|---|---|
| `Z2` | this crate | 844 | 868 | 3,960 | 1,024 | 975 | 1,024 | 1.015 |
| `Z2` | SFCurve | 18.5 | 21.2 | 84 | 48 | 60 | 304 | 1.112 |
| `Z3` | this crate | 926 | 982 | 7,793 | 1,024 | 952 | 1,024 | 1.199 |
| `Z3` | SFCurve | 54 | 569 | 11,113 | 162 | 924 | 15,589 | 1.196 |
| `ZCurve2D` | this crate | 15.2 | 185 | 1,225 | 90 | 378 | 1,024 | 1.015 |
| `ZCurve2D` | SFCurve | 7.6 | 12.2 | 59 | 22 | 40 | 256 | 1.112 |
| `HilbertCurve2D` | this crate | 17.1 | 207 | 2,028 | 47 | 308 | 1,024 | 1.008 |
| `ZCurve2D`, exact | this crate | 9.0 | 252 | 8,223 | 90 | 3,211 | 107,346 | 1.001 |
| `ZCurve2D`, exact | SFCurve | 19.1 | 579 | 17,119 | 90 | 3,234 | 107,346 | 1.001 |
| `HilbertCurve2D`, exact | this crate | 9.6 | 259 | 7,630 | 47 | 1,646 | 49,227 | 1.001 |
| `HilbertCurve2D`, exact | SFCurve | 76 | 2,478 | 76,853 | 48 | 1,582 | 50,068 | 1.001 |

SFCurve's Hilbert plans are always exact, as it ignores the settings.

**Why the defaults differ.** This crate stops at 1,024 ranges. SFCurve stops
after 7 levels, however many ranges that makes. So it plans a typical `Z3` box
17 times as fast, but its slowest takes 11 milliseconds, against 8 here.

**Why exact plans are quicker here.** This crate goes through the index in
order and holds only the cells on the way to the current one. SFCurve puts each
cell in a queue as an object, and sorts all ranges at the end. For Hilbert, it
uses uzaygezen's general query builder. The exact Z-order plans themselves have
the same number of ranges for all but four boxes. Those reach 180° E or 90° S,
which SFCurve puts in an extra column or row.

## SFCurve's Hilbert queries can miss records

SFCurve's `HilbertCurve2D.toRanges` leaves out the last row and column of cells
of the box. It fails if the box is only one cell wide or high:

```scala
val curve = new HilbertCurve2D(16)
val i = curve.toIndex(10.0, 10.0)
val ranges = curve.toRanges(9.0, 9.0, 10.0001, 10.0001)  // a box with that point in it
ranges.exists(r => r.lower <= i && i <= r.upper)         // false
curve.toRanges(10.0, 10.0, 10.0001, 10.0001)             // IllegalArgumentException
```

In uzaygezen, a range stops just before its end. But SFCurve
[passes the last row and column as the end](https://github.com/locationtech/sfcurve/blob/8d993bb810ca0470141cfbfe673cb610adc3c2c1/hilbert/src/main/scala/org/locationtech/sfcurve/hilbert/HilbertCurve2D.scala#L101-L102),
and returns ranges as if they included theirs. In 2,760 test queries on the
data below, 207 failed and 473 missed records. They missed only 0.1% of all
matches, so this is easy to overlook.

SFCurve's times for Hilbert plans on this page come from a copy with three
changes: `+ 1` on the end of both ranges passed to uzaygezen, and `- 1` on the
end of those returned. The copy missed nothing in the same queries, and is no
slower. SFCurve's Z-order queries don't have this problem.

## How it was measured

**Data.** Six synthetic sets of 100,000 records, each with a longitude, a
latitude and a time:

| Set | What is in it |
|---|---|
| Uniform | records spread evenly |
| Cities | 300 clusters, from very large to very small |
| GPS tracks | 200 tracks of 500 records |
| Roads | 40 lines of 2,500 records |
| Sensor grid | 250 × 200 sensors, 0.1° apart, at two times |
| Bursts | 60 bursts in space and time, and a fifth spread evenly |

**Boxes.** 115 for each set, out of the 460 used to check for missed records.
Most are around a record or anywhere, with sides of 0.001% to 10% of each axis.
The rest have records exactly on two corners, or are a single point. A typical
box matches one record, and the average is 1,206.

**Curves.** `Z2` has 31 bits for each dimension and `Z3` has 21. `ZCurve2D` and
`HilbertCurve2D` have 65,536 cells each way.

**Programs.** The same loops, written in Rust and in Scala. Each ran alone, on
one thread and the same three cores of an AMD Ryzen 9 3900X. Rust was 1.100.1
with a default release build. Scala was 2.13.8 on JDK 17, after 1.5 to 2.5
seconds of warming up.

**Averages.** A round times each set of points 7 times and each box up to 50
times, and takes the medians. The page has the median of three rounds for this
crate, and of four to eight for SFCurve. SFCurve's rounds come from three runs
of the same build, on 24 and 28 December. Whatever ran first in a new JVM took
up to 1.8 times as long as later, so those rounds are left out, in SFCurve's
favor. Calls from Java to this crate have the median of five runs.

**Checks.** Both libraries' queries were compared with a search through all
records. This crate missed nothing in 1,262,670 queries, and SFCurve's Z-order
curves missed nothing in 835,568. Four of SFCurve's times were also taken with
[JMH](https://github.com/openjdk/jmh), the usual tool for timing Java code, and
agreed to within 8%.

**What it leaves out:**

- Reading and filtering records. Only the work on the index was timed.
- The first calls in a new JVM, which are slower.
- Planning from Python or Java.
- Larger data. That doesn't change the time to plan, but each extra range then
  saves more reads.
- Differences between computers. Even on this one, rounds differed by up to 6%
  for this crate and 14% for SFCurve. In one of SFCurve's three runs, `Z2`
  plans with 256 and 1,024 ranges took 1.4 times as long as in the others.

### Results by data set

<details>
<summary>Points, in nanoseconds: this crate / SFCurve</summary>

| Curve | Uniform | Cities | GPS tracks | Roads | Sensor grid | Bursts |
|---|---|---|---|---|---|---|
| `Z2`, encode | 1.6 / 4.1 | 1.6 / 4.1 | 1.6 / 4.1 | 1.6 / 4.1 | 1.6 / 4.1 | 1.6 / 4.1 |
| `Z2`, decode | 1.5 / 2.9 | 1.5 / 2.9 | 1.5 / 2.9 | 1.6 / 2.9 | 1.5 / 2.9 | 1.5 / 2.9 |
| `Z3`, encode | 3.7 / 5.1 | 3.7 / 5.1 | 3.7 / 5.1 | 3.6 / 5.1 | 3.6 / 5.1 | 3.6 / 5.1 |
| `Z3`, decode | 2.4 / 4.5 | 2.4 / 4.5 | 2.4 / 4.5 | 2.4 / 4.6 | 2.3 / 4.5 | 2.3 / 4.5 |
| `ZCurve2D`, encode | 8.0 / 6.6 | 8.0 / 6.4 | 8.0 / 6.4 | 8.0 / 6.4 | 8.0 / 6.4 | 8.0 / 6.4 |
| `ZCurve2D`, decode | 22.4 / 4.7 | 22.4 / 4.7 | 22.4 / 4.7 | 22.4 / 4.6 | 22.4 / 4.7 | 22.4 / 4.7 |
| `HilbertCurve2D`, encode | 28.8 / 460 | 28.8 / 432 | 28.8 / 346 | 28.9 / 373 | 28.8 / 391 | 28.9 / 439 |
| `HilbertCurve2D`, decode | 59 / 515 | 59 / 498 | 59 / 416 | 59 / 442 | 59 / 462 | 59 / 505 |

</details>

<details>
<summary>Plans, in microseconds: this crate / SFCurve</summary>

| Curve and setting | Uniform | Cities | GPS tracks | Roads | Sensor grid | Bursts |
|---|---|---|---|---|---|---|
| `Z2`, no settings | 884 / 21.4 | 835 / 22.1 | 937 / 21.1 | 860 / 19.1 | 857 / 19.8 | 837 / 23.9 |
| `Z2`, 16 ranges | 20.7 / 2.3 | 20.9 / 2.2 | 20.9 / 2.3 | 21.0 / 2.3 | 21.0 / 2.3 | 20.5 / 2.2 |
| `Z2`, 64 ranges | 64 / 7.3 | 63 / 7.2 | 61 / 7.3 | 63 / 7.4 | 64 / 7.4 | 66 / 7.3 |
| `Z2`, 256 ranges | 241 / 23.2 | 217 / 23.5 | 223 / 23.4 | 221 / 23.6 | 230 / 24.8 | 228 / 24.2 |
| `Z2`, 16 ranges, `Phase1` | 2.2 / 2.3 | 2.1 / 2.2 | 2.2 / 2.3 | 2.3 / 2.3 | 2.3 / 2.3 | 2.2 / 2.2 |
| `Z2`, 64 ranges, `Phase1` | 6.2 / 7.3 | 5.9 / 7.2 | 6.3 / 7.3 | 6.5 / 7.4 | 6.2 / 7.4 | 6.4 / 7.3 |
| `Z2`, 256 ranges, `Phase1` | 17.7 / 23.2 | 17.6 / 23.5 | 17.5 / 23.4 | 18.6 / 23.6 | 18.0 / 24.8 | 17.8 / 24.2 |
| `Z2`, 1,024 ranges, `Phase1` | 59 / 87 | 62 / 87 | 61 / 87 | 61 / 86 | 61 / 89 | 63 / 87 |
| `Z3`, no settings | 985 / 758 | 944 / 621 | 966 / 529 | 998 / 351 | 982 / 360 | 1,017 / 796 |
| `Z3`, 16 ranges | 25.7 / 4.9 | 26.9 / 5.0 | 27.3 / 4.9 | 28.1 / 5.6 | 27.6 / 5.9 | 27.3 / 5.0 |
| `Z3`, 64 ranges | 75 / 12.8 | 77 / 13.4 | 73 / 13.5 | 76 / 15.1 | 76 / 14.9 | 75 / 13.6 |
| `Z3`, 256 ranges | 268 / 40 | 263 / 41 | 251 / 41 | 261 / 46 | 256 / 46 | 262 / 42 |
| `Z3`, 16 ranges, `Phase1` | 2.7 / 4.9 | 2.7 / 5.0 | 2.8 / 4.9 | 2.9 / 5.6 | 3.0 / 5.9 | 2.6 / 5.0 |
| `Z3`, 64 ranges, `Phase1` | 6.7 / 12.8 | 7.0 / 13.4 | 6.9 / 13.5 | 7.3 / 15.1 | 7.2 / 14.9 | 6.7 / 13.6 |
| `Z3`, 256 ranges, `Phase1` | 19.2 / 40 | 19.5 / 41 | 20.0 / 41 | 21.1 / 46 | 20.0 / 46 | 20.5 / 42 |
| `Z3`, 1,024 ranges, `Phase1` | 68 / 143 | 67 / 140 | 65 / 145 | 68 / 152 | 69 / 162 | 66 / 140 |
| `ZCurve2D`, no settings | 224 / 13.4 | 237 / 12.7 | 140 / 12.8 | 141 / 9.5 | 128 / 10.2 | 243 / 14.2 |
| `ZCurve2D`, exact | 427 / 995 | 377 / 884 | 100 / 233 | 95 / 210 | 80 / 183 | 435 / 967 |
| `HilbertCurve2D`, no settings | 244 / – | 283 / – | 147 / – | 145 / – | 139 / – | 285 / – |
| `HilbertCurve2D`, exact | 443 / 4,319 | 396 / 4,026 | 105 / 1,047 | 94 / 888 | 82 / 729 | 435 / 3,858 |

</details>
