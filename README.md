# sfcurve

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

## Curves

| Curve | Type | Dimensions | Cells per dimension |
|---|---|---|---|
| Z-order | `ZCurve`, `Z2`, `Z3` | any number; total bits ≤ 64 | power of two, may differ per dimension |
| Compact Hilbert | `CompactHilbertCurve` | any number; total bits ≤ 64 | power of two, may differ per dimension |
| Row-major | `RowMajorCurve` | any number; total bits ≤ 64 | power of two, may differ per dimension |
| Peano | `PeanoCurve` | any number; dimensions × levels ≤ 40 | power of three, equal |
| XZ (extents) | `XzCurve`, `XZ2`, `XZ3` | 1 to 3 (see [TODO](#todo)) | power of two, equal |

| Z-order | Compact Hilbert | Peano |
|:---:|:---:|:---:|
| <img src="docs/images/z_order.png" width="270" alt="A Z-order path over 16 by 16 cells, jumping between blocks"> | <img src="docs/images/hilbert.png" width="270" alt="A Hilbert path over 16 by 16 cells, always stepping to a neighbour"> | <img src="docs/images/peano.png" width="270" alt="A Peano path over 27 by 27 cells, in vertical switchbacks"> |

Each path visits cells in index order, from light (circle) to dark (square).

Inside a composition, a dimension may have any number of cells, not only a
power of two or three. A composition's total cardinality must fit in 64 bits.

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

## Quick start

The crate is not yet on crates.io; depend on it by path or Git URL.

### SFCurve-style 2-D curves

```rust
use sfcurve::geo::{HilbertCurve2D, SpaceFillingCurve2D};

let sfc = HilbertCurve2D::new(16)?; // 16 bits each for longitude and latitude
let idx = sfc.to_index(-77.0365, 38.8977);
let (lon, lat) = sfc.to_point(idx)?; // centre of the cell

for r in sfc.to_ranges(-77.1, 38.8, -76.9, 39.0, None)? {
    let (lower, upper, contained) = r.tuple();
    // Scan [lower, upper]. When `contained` is true, every record in the
    // range matches the query and needs no filtering.
}
```

`ZCurve2D` has the same interface.

### Composed curves

```rust
use sfcurve::compose::ComposedCurve;
use sfcurve::{Containment, Dimension, RangeComputeHints};

// Hour of the week, Z-ordered with a Hilbert curve over longitude and latitude.
let curve = ComposedCurve::z_order(vec![
    Dimension::with_cells("hour", 0.0, 168.0, 168)?.into(),
    ComposedCurve::hilbert(vec![
        Dimension::longitude(18)?.into(),
        Dimension::latitude(18)?.into(),
    ])?
    .into(),
])?;

for d in curve.diagnostics() {
    println!("{d}");
}
// warning at $: component precisions range from 8 to 36 bits; the top 28
// levels of this z-order curve order only the widest components

let idx = curve.index(&[36.5, -77.0365, 38.8977])?;

let query = [(24.0, 48.0), (-77.1, -76.9), (38.8, 39.0)];
let hints = RangeComputeHints::default()
    .with_max_ranges(256)
    .with_containment(Containment::UserSpace);
let plan = curve.plan(&query, Some(&hints))?;
println!("{} ranges, {} values to scan", plan.ranges.len(), plan.stats.scanned);
```

The same layout at a small size, one panel per value of `t`. Every slice
follows a Hilbert curve, and the matching colours show the slices interleaved
along the index:

![Z-order over t and a Hilbert curve of x and y, drawn as four slices](docs/images/composed_z_t_h.png)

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
composition alongside ordinary dimensions. `Predicate::Intersects` and
`Predicate::Within` select which records a query matches.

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
analyse a layout before any data is written.

### Containment

`Containment::UserSpace` (the default) marks a range contained only when
every record that can be stored in it lies inside the user-space query. Edge
cells, which hold clamped and out-of-bounds values, are never certified.
Under this setting a caller can safely skip filtering contained ranges.

`Containment::Ordinal` matches SFCurve: a range is contained when every cell
lies inside the query's ordinal box. A cell at the edge of the query can then
hold values just outside it.

## Bindings

The `ffi` crate (`sfcurve-ffi`) builds a shared library with a C ABI and JNI
entry points. Bindings describe curves with a small spec language:

```
curve := ("z" | "h" | "r" | "p") "(" item ("," item)* ")"
item  := curve | "xz(" dim ("," dim)* ")" | tiling | dim
tiling := ("hexagon" | "gosper" | "twindragon" | "dragon" | "triangle" | "sierpinski")
          "(" levels "," dim "," dim ")"
dim   := name ":" min ":" max ":" cells      cells := int | int "^" int
```

For example, `z(hour:0:168:168, h(lon:-180:180:2^18, lat:-90:90:2^18))`, or
`r(w:0:4:4, xz(x:0:16:16, y:0:16:16))` for an extent. A tiling can also be a
whole spec: `gosper(5, x:0:1:2^20, y:0:1:2^20)`.

Build the library with:

```sh
cargo build --release -p sfcurve-ffi   # target/release/libsfcurve_ffi.{so,dylib} or sfcurve_ffi.dll
```

### Python

`bindings/python/sfcurve` uses only the standard library. It finds the
library through `SFCURVE_LIB`, the package directory, or `target/release`.

```python
import sfcurve

with sfcurve.Curve("z(hour:0:168:168, h(lon:-180:180:2^18, lat:-90:90:2^18))") as curve:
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
try (Curve curve = new Curve("z(hour:0:168:168, h(lon:-180:180:2^18, lat:-90:90:2^18))")) {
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
| `IndexRange`, `CoveredRange`, `OverlappingRange` | `IndexRange` with a `contained` flag |
| `RangeComputeHints` | `RangeComputeHints` |
| `Z2`, `Z3` | `Z2`, `Z3` |

The API has the same shape, but index values are **not** bit-identical to
SFCurve's, so data indexed with one cannot be queried with the other. The
default containment semantics also differ (see [Containment](#containment)).

The composition model draws on [sfcs](https://github.com/cne1x/sfcs).

## Development

```sh
cargo test --workspace                       # unit and integration tests
cargo test --workspace --release
cargo clippy --workspace --all-targets -- -D warnings
cargo run --release --example bench          # planner benchmark over 14 layouts
cargo run --release --example plan_timing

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
src/geo.rs      SFCurve-style 2-D API
ffi/            C ABI, JNI and the spec parser (the only unsafe code)
bindings/       Python and Java packages and their tests
examples/       benchmarks
docs/images/    the images in this file
tests/          public-API integration tests
```

## Minimum Rust version

1.75 for the libraries.

## License

Apache-2.0.

## TODO

- **XZ curves beyond 3 dimensions.** XZ-ordering has no dimension limit, but
  `XzCurve` caps dimensions at `MAX_DIMS = 3` because its tree walk stores
  `[level | SELF flag, cell per dimension]` in the shared `tree::Node` state,
  a fixed `[u64; 4]`. Raising the constant alone would make `index` and
  `invert` work, but planning, matchers and tree checks would panic: with
  d = 4, `children()` writes `state[4]` (`src/xz.rs`).
  1. Give `XzCurve` its own refinement state (a level and flag word plus
     per-dimension cells, as a small vector or `[u64; 1 + MAX_DIMS]`). The
     engine is generic over the state type, so the change stays in
     `src/xz.rs`. Do not widen `tree::Node::state`: that would grow every
     curve's planner nodes to serve one curve.
  2. Raise or remove `MAX_DIMS`. The existing 64-bit element-count check,
     `(2^(d(g+1)) - 1) / (2^d - 1) <= 2^64`, already limits resolution:
     g <= 15 for d = 4 and g <= 12 for d = 5.
  3. Add tests at d >= 4: exhaustive plans against brute force and tree
     checks at small resolutions, the extent index round trip, and a 4-D
     `xz(...)` component in a composition and through the Python and Java
     bindings.
