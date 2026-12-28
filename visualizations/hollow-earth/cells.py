"""The cells that a curve cuts the Earth into, in the order it visits them.

Any curve over longitude and latitude that sfcurve can describe works, and so does any order at all, from a
CSV file. Uses only the standard library, and does not need Blender.
"""

import csv
import os
import sys
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


class Layout(NamedTuple):
    """Cells in curve order: (column, row) pairs of a grid of `cols` x `rows`
    boxes with row 0 in the south, or else `outlines`, which are convex, run
    counterclockwise in (longitude, latitude) and are cut off at the map's edge."""
    title: str
    note: str
    cols: int = 0
    rows: int = 0
    order: list = []
    outlines: list = []


# name -> (title, sfcurve spec for `bits` of latitude)
def _binary(letter):
    return lambda bits: f"{letter}(lon:-180:180:2^{bits + 1}, lat:-90:90:2^{bits})"


def _tiles(name, levels):
    return lambda bits: f"{name}({max(1, levels(bits))}, lon:-180:180:2^14, lat:-90:90:2^14)"


PRESETS = {
    "zorder": ("Z-order curve", _binary("z")),
    "hilbert": ("Hilbert curve", _binary("h")),
    "rowmajor": ("Row-major order", lambda bits: f"r(lat:-90:90:2^{bits}, lon:-180:180:2^{bits + 1})"),
    # powers of three: 27 x 27 stands in for 4 bits, 9 x 9 for 3
    "peano": ("Peano curve", lambda bits: "p(lon:-180:180:3^{0}, lat:-90:90:3^{0})".format(max(1, bits - 1))),
    # levels of sevenfold hexagons: 203 of them on the map for 4 bits
    "gosper": ("Gosper curve", _tiles("gosper", lambda bits: bits - 1)),
    "hexagon": ("Hexagon order", _tiles("hexagon", lambda bits: bits - 1)),
    # and of the rest, about as many as there are boxes
    "dragon": ("Dragon curve", _tiles("dragon", lambda bits: 2 * bits + 4)),
    "twindragon": ("Twin dragon order", _tiles("twindragon", lambda bits: 2 * bits + 4)),
    "triangle": ("Triangle order", _tiles("triangle", lambda bits: bits + 1)),
    "sierpinski": ("Sierpiński curve", _tiles("sierpinski", lambda bits: 2 * bits + 1)),
}


def _sfcurve():
    built = HERE / "build" / "libsfcurve_ffi.so"
    if built.exists():
        os.environ.setdefault("SFCURVE_LIB", str(built))
    sys.path.insert(0, str(REPO / "bindings" / "python"))
    sys.dont_write_bytecode = True  # leave no __pycache__ in the bindings
    import sfcurve
    return sfcurve


SHAPES = {"hexagon": "hexagons", "gosper": "hexagons", "triangle": "triangles", "sierpinski": "triangles"}


def area(outline):
    """Positive if the outline runs counterclockwise."""
    return sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(outline, outline[1:] + outline[:1])) / 2


def on_the_map(outline):
    """The part of a convex outline within the map; empty if there is none."""
    for axis, limit, sign in ((0, -180, 1), (0, 180, -1), (1, -90, 1), (1, 90, -1)):
        kept = []
        for a, b in zip(outline, outline[1:] + outline[:1]):
            da, db = (a[axis] - limit) * sign, (b[axis] - limit) * sign
            if da >= 0:
                kept.append(a)
            if (da >= 0) != (db >= 0):
                p = [u + da / (da - db) * (v - u) for u, v in zip(a, b)]
                p[axis] = float(limit)  # exactly, so that both sides of 180 degrees meet
                kept.append(tuple(p))
        outline = kept
    # a corner on the edge can come out twice
    return [p for p, q in zip(outline, outline[-1:] + outline[:-1]) if max(abs(p[0] - q[0]), abs(p[1] - q[1])) > 1e-9]


def from_tiling(curve, swap):
    """The outlines of the tiles that touch the map, in curve order."""
    outlines = []
    for i in range(curve.size):
        outline = curve.outlines(i)[0]
        if swap:
            outline = [(lon, lat) for lat, lon in outline]
        if area(outline) < 0:
            outline.reverse()
        whole, outline = area(outline), on_the_map(outline)
        if len(outline) > 2 and area(outline) > 1e-6 * whole:
            outlines.append(outline)
    if abs(sum(map(area, outlines)) / (360 * 180) - 1) > 1e-6:
        raise SystemExit("the tiles do not cover the map exactly once")
    return outlines


def from_spec(spec):
    """The Layout of a spec, with the name of its outermost curve as its title."""
    name = spec.split("(")[0].strip()
    with _sfcurve().Curve(spec) as curve:
        leaves = {leaf.name: (i, leaf) for i, leaf in enumerate(curve.leaves)}
        if set(leaves) != {"lon", "lat"}:
            raise SystemExit(f"the spec needs exactly the dimensions lon and lat, not {sorted(leaves)}")
        (ilon, lon), (ilat, lat) = leaves["lon"], leaves["lat"]
        if (lon.min, lon.max, lat.min, lat.max) != (-180, 180, -90, 90):
            raise SystemExit("the spec must cover the Earth: lon:-180:180:..., lat:-90:90:...")
        if curve.size > 20_000:
            raise SystemExit(f"{curve.size} cells are too many to draw; use fewer")
        if name in ("hexagon", "gosper", "twindragon", "dragon", "triangle", "sierpinski"):
            outlines = from_tiling(curve, swap=ilon == 1)
            return Layout(name, f"{len(outlines)} {SHAPES.get(name, 'squares')}", outlines=outlines)
        order = []
        for c in range(lon.cells):
            for r in range(lat.cells):
                p = [0.0, 0.0]
                p[ilon] = lon.min + (c + 0.5) * (lon.max - lon.min) / lon.cells
                p[ilat] = lat.min + (r + 0.5) * (lat.max - lat.min) / lat.cells
                order.append((curve.index(p), c, r))
        order.sort()
        return grid(name, lon.cells, lat.cells, [(c, r) for _, c, r in order])


def from_csv(path):
    """Rows of `column,row` in visiting order, both from 0, row 0 in the south."""
    with open(path, newline="") as f:
        order = [(int(c), int(r)) for c, r in csv.reader(line for line in f if line[0].isdigit())]
    return grid(Path(path).stem, max(c for c, _ in order) + 1, max(r for _, r in order) + 1, order)


def grid(name, cols, rows, order):
    if len(order) != cols * rows or len(set(order)) != cols * rows:
        raise SystemExit(f"{name}: does not visit each of {cols} x {rows} cells exactly once")
    return Layout(name, f"{cols} x {rows} cells", cols, rows, order)


def load(curve, bits=4, title=None):
    """`curve` is a preset, a .csv file or an sfcurve spec."""
    if curve in PRESETS:
        name, spec = PRESETS[curve]
        return from_spec(spec(bits))._replace(title=title or name)
    layout = from_csv(curve) if curve.endswith(".csv") else from_spec(curve)
    return layout._replace(title=title or layout.title)


def jumps(layout):
    """How many steps, on a flat map, are to a cell that shares no edge."""
    if not layout.outlines:
        return sum(abs(a[0] - b[0]) + abs(a[1] - b[1]) > 1 for a, b in zip(layout.order, layout.order[1:]))
    corners = [{(round(x, 6), round(y, 6)) for x, y in o} for o in layout.outlines]
    return sum(len(a & b) < 2 for a, b in zip(corners, corners[1:]))


if __name__ == "__main__":
    for name in sys.argv[1:] or PRESETS:
        layout = load(name)
        print(f"{layout.title}: {layout.note}, {jumps(layout)} steps not to a neighbor")
