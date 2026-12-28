"""The order in which a curve visits the cells of a longitude/latitude grid.

Any curve that sfcurve can describe works, and so does any order at all, from a
CSV file. Uses only the standard library, and does not need Blender.
"""

import csv
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

# name -> (title, sfcurve spec for `bits` of latitude)
def _binary(letter):
    return lambda bits: f"{letter}(lon:-180:180:2^{bits + 1}, lat:-90:90:2^{bits})"


PRESETS = {
    "zorder": ("Z-order curve", _binary("z")),
    "hilbert": ("Hilbert curve", _binary("h")),
    "rowmajor": ("Row-major order", lambda bits: f"r(lat:-90:90:2^{bits}, lon:-180:180:2^{bits + 1})"),
    # powers of three: 27 x 27 stands in for 4 bits, 9 x 9 for 3
    "peano": ("Peano curve", lambda bits: "p(lon:-180:180:3^{0}, lat:-90:90:3^{0})".format(max(1, bits - 1))),
}


def _sfcurve():
    built = HERE / "build" / "libsfcurve_ffi.so"
    if built.exists():
        os.environ.setdefault("SFCURVE_LIB", str(built))
    sys.path.insert(0, str(REPO / "bindings" / "python"))
    sys.dont_write_bytecode = True  # leave no __pycache__ in the bindings
    import sfcurve
    return sfcurve


def from_spec(spec):
    """(columns, rows, [(column, row), ...] in curve order); row 0 is south."""
    with _sfcurve().Curve(spec) as curve:
        leaves = {leaf.name: (i, leaf) for i, leaf in enumerate(curve.leaves)}
        if set(leaves) != {"lon", "lat"}:
            raise SystemExit(f"the spec needs exactly the dimensions lon and lat, not {sorted(leaves)}")
        (ilon, lon), (ilat, lat) = leaves["lon"], leaves["lat"]
        if lon.cells * lat.cells > 20_000:
            raise SystemExit(f"{lon.cells} x {lat.cells} cells is too many to draw; use fewer")
        order = []
        for c in range(lon.cells):
            for r in range(lat.cells):
                p = [0.0, 0.0]
                p[ilon] = lon.min + (c + 0.5) * (lon.max - lon.min) / lon.cells
                p[ilat] = lat.min + (r + 0.5) * (lat.max - lat.min) / lat.cells
                order.append((curve.index(p), c, r))
        order.sort()
        return lon.cells, lat.cells, [(c, r) for _, c, r in order]


def from_csv(path):
    """Rows of `column,row` in visiting order, both from 0, row 0 in the south."""
    with open(path, newline="") as f:
        order = [(int(c), int(r)) for c, r in csv.reader(line for line in f if line[0].isdigit())]
    return max(c for c, _ in order) + 1, max(r for _, r in order) + 1, order


def load(curve, bits=4, title=None):
    """`curve` is a preset, a .csv file or an sfcurve spec."""
    if curve in PRESETS:
        name, spec = PRESETS[curve]
        cols, rows, order = from_spec(spec(bits))
    elif curve.endswith(".csv"):
        name, (cols, rows, order) = Path(curve).stem, from_csv(curve)
    else:
        name, (cols, rows, order) = curve.split("(")[0], from_spec(curve)
    if len(order) != cols * rows or len(set(order)) != cols * rows:
        raise SystemExit(f"{curve}: does not visit each of {cols} x {rows} cells exactly once")
    return title or name, cols, rows, order


if __name__ == "__main__":
    for name in sys.argv[1:] or PRESETS:
        title, cols, rows, order = load(name)
        jumps = sum(abs(a[0] - b[0]) + abs(a[1] - b[1]) > 1 for a, b in zip(order, order[1:]))
        print(f"{title}: {cols} x {rows} = {len(order)} cells, {jumps} steps not to a neighbor")
