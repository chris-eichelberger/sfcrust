# Hollow Earth

A Blender animation of a space-filling curve over the whole Earth. The curve
is a chain of straight segments inside a hollow globe, so at first it cannot be
seen. As the Earth turns, its cells lift off in the curve's order, carrying the
curve with them, and it shows through the gaps. Then they close again.

The order comes from this repository's `sfcurve` library, so any
two-dimensional curve it can describe will work.

## Run it

Needs Blender (written for 5.0) and, for the curves, Rust. No Python packages.

```bash
./fetch_assets.sh                          # 76 MB from NASA
cargo build --release -p sfcurve-ffi       # skip if build/ has the library
./render.sh zorder --curve zorder          # makes out/zorder.mp4
```

`render.sh` runs three Blenders at once; set `JOBS` to change that (each used
about 3 GB of GPU memory here). If it is interrupted, run it again and it
finishes the missing frames. For a quick look, render single frames instead:

```bash
blender -b --factory-startup --python scene.py -- --curve hilbert --still 1 900 --out out/test
```

`--save scene.blend` saves the scene, to open in Blender.

## Compare ten curves

```bash
./composite.sh                             # makes out/composite.mp4
```

This makes one 4K (3840 x 2160) video with ten panels that run in step: row-major,
Z-order, Hilbert, Peano and hexagon above; Gosper, dragon, twin dragon, triangle
and Sierpiński below. Each panel is rendered at its full size, not scaled. It
takes `JOBS` and the options below, except `--size`, and it too picks up where it
was interrupted. Once the panels are rendered, this makes a 4K picture of one frame:

```bash
blender -b --factory-startup --python composite.py -- --still 900
```

All panels have about 500 cells but three: Peano has 729, and hexagon and Gosper
have 203, as their next size is 1,307.

## Choosing the curve

| `--curve` | |
|---|---|
| `zorder`, `hilbert`, `rowmajor` | 32 x 16 cells; `--bits 3` for 16 x 8, `--bits 5` for 64 x 32 |
| `peano` | 27 x 27 cells, as it needs powers of three |
| `gosper`, `hexagon` | 203 hexagons; `--bits 5` for 1,307 |
| `dragon`, `twindragon` | 495 and 506 squares, in dragon-shaped groups |
| `triangle`, `sierpinski` | 528 and 512 triangles |
| `"h(lat:-90:90:2^4, lon:-180:180:2^4)"` | any `z`, `h`, `r` or `p` spec with exactly the dimensions `lon` and `lat` |
| `"sierpinski(9, lon:-180:180:2^14, lat:-90:90:2^14)"` | the tile curves above, with any number of levels |
| `my-order.csv` | any order: one `column,row` per line, from 0, with row 0 in the south |

`--title` changes the caption. `python3 cells.py` counts each curve's jumps:
steps to a cell that is not next to the last.

The count treats the grid as flat. The Hilbert curve's one jump, halfway along,
is from the first column to the last, and on the globe those touch at 180
degrees. The last cell touches the first there too, so on the globe the Hilbert
curve is a closed loop.

Only the Sierpinski triangles fill the map exactly. Of the other tiles, some lie
off it. Those are left out, and the ones on its edge are cut there. Where the
curve leaves the map, a straight segment joins its last cell to the one where it
comes back: 9 of the Gosper curve's 202 steps are to a cell that is not next to
the last. Tiles are regular on a flat map of degrees, so on the globe they
narrow toward the poles, as the boxes do.

## Other options

| Option | Default | |
|---|---|---|
| `--seconds`, `--fps` | 60, 30 | |
| `--turns` | 1 | whole numbers loop seamlessly |
| `--start` | -100 | longitude facing the camera at first |
| `--lift` | 0.42 | how far cells rise, in Earth radii |
| `--curve-stays` | off | leave the curve inside, rather than on its cells |
| `--shrink` | 0.72 | size of risen cells; 1 keeps their true size, with narrower gaps |
| `--relief` | 15 | vertical exaggeration; 0 for a smooth globe |
| `--size`, `--samples` | 1920x1080, 32 | |

## What you are seeing

- Color runs along the curve: blue, violet, pink, then orange. A white pulse
  runs along it as the cells open, again while they are open, and as they close.
- Each corner of the curve touches the middle of its own cell's inner face, and
  stays there as the cell moves. `--curve-stays` leaves the curve inside
  instead: its whole shape is easier to see, but not which cell is which.
- The far side of the curve is dimmer.
- The sea floor is drawn at its depth, as if the oceans were drained.
- North is up along the Earth's axis, and the stars are placed around that axis.
  The Sun is placed for good light, not for a real date.

See [ATTRIBUTION.md](ATTRIBUTION.md) for credits and terms.
