"""Draws pure and composed curves as PNGs, using the sfcurve Python binding.

Usage:
    python draw_curves.py [OUTPUT_DIR]

Build the native library first (cargo build --release -p sfcurve-ffi), or point
SFCURVE_LIB at it. Requires matplotlib.

Each image draws the curve's path through its cells in index order. Color runs
from light to dark blue along the path, so it also shows where the order goes.
Curves with three leaves are drawn as one panel per value of the first leaf:
each panel connects that slice's cells in index order, and the color is the
position in the whole curve, so the panels show how the slices interleave.

The last image, extremes.png, shows where the extreme values of 16 columns end
up in a table sorted along a Hilbert curve and along the runner-up curve.
"""

import itertools
import math
import os
import random
import sys
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch

try:
    import sfcurve
except ImportError:  # run from the repository without installing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    import sfcurve

# Sequential blue ramp, light to dark (steps 250 to 700): the lightest step
# still reads on white.
RAMP = LinearSegmentedColormap.from_list(
    "path", ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]
)
TEXT = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"
ALONE, SHARED = "#257de0", "#f47230"

PURE = [
    ("z_order", "z(x:0:1:2^4, y:0:1:2^4)", "Z-order (Morton), 16 x 16"),
    ("hilbert", "h(x:0:1:2^4, y:0:1:2^4)", "Compact Hilbert, 16 x 16"),
    ("row_major", "r(x:0:1:2^4, y:0:1:2^4)", "Row-major, 16 x 16"),
    ("peano", "p(x:0:1:3^3, y:0:1:3^3)", "Peano, 27 x 27"),
    ("z_order_unequal", "z(x:0:1:2^3, y:0:1:2^5)", "Z-order, 8 x 32 (unequal precision)"),
    ("hilbert_unequal", "h(x:0:1:2^3, y:0:1:2^5)", "Compact Hilbert, 8 x 32 (unequal precision)"),
    ("hilbert_padded", "h(x:0:1:12, y:0:1:10)", "Hilbert over 12 x 10 cells (padded to 16 x 16)"),
    ("runnerup", "runnerup(x:[1,2,3,4,5,6,7], y:[1,2,3,4,5,6,7])", "Runner-up, 8 x 8 levels"),
]

COMPOSED = [
    ("composed_r_t_h", "r(t:0:4:4, h(x:0:1:2^3, y:0:1:2^3))", "Row-major(t, Hilbert(x, y))"),
    ("composed_z_t_h", "z(t:0:4:4, h(x:0:1:2^3, y:0:1:2^3))", "Z-order(t, Hilbert(x, y))"),
    ("composed_h_t_z", "h(t:0:4:4, z(x:0:1:2^3, y:0:1:2^3))", "Hilbert(t, Z-order(x, y))"),
    ("composed_p_t_h", "p(t:0:3:3, h(x:0:1:2^3, y:0:1:2^3))", "Peano(t, Hilbert(x, y))"),
]


def has_levels(leaf):
    """Levels have no bounds, so their range overflows."""
    return leaf.max - leaf.min == math.inf


def cells(curve):
    """Every cell as (index, ordinals), in index order. Levels must start at
    1, 2, 3 and so on."""
    leaves = curve.leaves
    center = [
        [k + 0.5 if has_levels(leaf) else leaf.min + (k + 0.5) * (leaf.max - leaf.min) / leaf.cells
         for k in range(leaf.cells)]
        for leaf in leaves
    ]
    out = []
    for ordinals in itertools.product(*(range(leaf.cells) for leaf in leaves)):
        out.append((curve.index([center[j][o] for j, o in enumerate(ordinals)]), ordinals))
    out.sort()
    return out


def draw_path(ax, points, ranks, norm, last):
    """Draws consecutive points as segments colored by rank, marking the
    curve's first and last cells if they are among the points."""
    segments = [[points[i], points[i + 1]] for i in range(len(points) - 1)]
    colors = [(ranks[i] + ranks[i + 1]) / 2 for i in range(len(points) - 1)]
    lines = LineCollection(segments, cmap=RAMP, norm=norm, linewidths=2, capstyle="round")
    lines.set_array(colors)
    ax.add_collection(lines)
    if ranks[0] == 0:
        ax.plot(*points[0], "o", ms=8, color=RAMP(0.0), mec="white", mew=2, zorder=3)
    if ranks[-1] == last:
        ax.plot(*points[-1], "s", ms=8, color=RAMP(1.0), mec="white", mew=2, zorder=3)


def frame(ax, nx, ny, xlabel, ylabel):
    ax.set_xlim(-0.5, nx - 0.5)
    ax.set_ylim(-0.5, ny - 0.5)
    ax.set_aspect("equal")
    for k in range(nx + 1):
        ax.axvline(k - 0.5, color=GRID, lw=0.6, zorder=0)
    for k in range(ny + 1):
        ax.axhline(k - 0.5, color=GRID, lw=0.6, zorder=0)
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)
    ax.set_xlabel(xlabel, color=MUTED)
    ax.set_ylabel(ylabel, color=MUTED)


def colorbar(fig, axes, norm, count):
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=RAMP), ax=axes, shrink=0.8, pad=0.02)
    bar.set_ticks([0, count - 1])
    bar.set_ticklabels(["start (o)", "end (s)"])
    bar.outline.set_visible(False)
    bar.ax.tick_params(colors=MUTED, length=0)
    bar.set_label("position along the curve", color=MUTED)


def title(ax, heading, spec, curve):
    """Writes the heading and spec above the left edge of `ax`."""
    notes = [d.message for d in curve.diagnostics if d.severity == "warning"]
    sub = "\n".join([spec] + [textwrap.fill("warning: " + n, 72, subsequent_indent="  ") for n in notes])
    lines = sub.count("\n") + 1
    ax.annotate(sub, (0, 1), xycoords="axes fraction", xytext=(0, 28), textcoords="offset points",
                color=MUTED, fontsize=9, family="monospace", ha="left", va="bottom")
    ax.annotate(heading, (0, 1), xycoords="axes fraction", xytext=(0, 34 + 12 * lines),
                textcoords="offset points", color=TEXT, fontsize=14, ha="left", va="bottom")


def draw_pure(spec, heading, path):
    with sfcurve.Curve(spec) as curve:
        visits = cells(curve)
        nx, ny = (leaf.cells for leaf in curve.leaves)
        names = [("level of " if has_levels(leaf) else "") + leaf.name for leaf in curve.leaves]
        points = [o for _, o in visits]
        norm = Normalize(0, len(points) - 1)
        scale = 7.0 / max(nx, ny)
        fig, ax = plt.subplots(figsize=(nx * scale + 1.8, ny * scale + 1.4), dpi=150)
        frame(ax, nx, ny, names[0], names[1])
        draw_path(ax, points, list(range(len(points))), norm, len(points) - 1)
        colorbar(fig, ax, norm, len(points))
        title(ax, heading, spec, curve)
        fig.savefig(path, facecolor="white", bbox_inches="tight", pad_inches=0.3)
        plt.close(fig)


def draw_composed(spec, heading, path):
    with sfcurve.Curve(spec) as curve:
        visits = cells(curve)
        nt, nx, ny = (leaf.cells for leaf in curve.leaves)
        names = [leaf.name for leaf in curve.leaves]
        norm = Normalize(0, len(visits) - 1)
        fig, axes = plt.subplots(1, nt, figsize=(3.2 * nt + 1.4, 4.6), dpi=150)
        fig.subplots_adjust(wspace=0.08)
        for t, ax in enumerate(axes):
            mine = [(rank, o[1:]) for rank, (_, o) in enumerate(visits) if o[0] == t]
            frame(ax, nx, ny, names[1], names[2] if t == 0 else "")
            draw_path(ax, [p for _, p in mine], [r for r, _ in mine], norm, len(visits) - 1)
            ax.set_title(f"{names[0]} = {t}", color=TEXT, fontsize=10)
        colorbar(fig, list(axes), norm, len(visits))
        title(axes[0], heading, spec, curve)
        fig.savefig(path, facecolor="white", bbox_inches="tight", pad_inches=0.3)
        plt.close(fig)


def draw_extremes(path, columns=16, rows=40_000, top=0.01):
    """Which rows hold the top values of each column, in index order."""
    rng = random.Random(7)
    table = [[rng.random() for _ in range(columns)] for _ in range(rows)]
    dims = ", ".join(f"c{k}:[{1 - top}]" for k in range(columns))
    panels = [
        (f"h({dims})", "Hilbert curve: rows that stand out in two columns lie scattered among the rest"),
        (f"runnerup({dims})", "Runner-up curve: they come first, and then each column has a single run"),
    ]
    fig, axes = plt.subplots(2, 1, figsize=(12, 7.8), dpi=150)
    for ax, (spec, heading) in zip(axes, panels):
        with sfcurve.Curve(spec) as curve:
            order = sorted(table, key=curve.index)
        tops = [[k for k, v in enumerate(row) if v >= 1 - top] for row in order]
        tops = [ks for ks in tops if ks]
        for color, alone in [(ALONE, True), (SHARED, False)]:
            marks = [(at, k) for at, ks in enumerate(tops) if (len(ks) == 1) == alone for k in ks]
            ax.vlines([at for at, _ in marks], [k + 0.12 for _, k in marks], [k + 0.88 for _, k in marks],
                      color=color, lw=0.7)
        for k in range(1, columns):
            ax.axhline(k, color=GRID, lw=0.6, zorder=0)
        ax.set_xlim(-10, len(tops) + 10)
        ax.set_ylim(columns, 0)
        ax.set_xticks([])
        ax.set_yticks([0.5, columns - 0.5], ["column 1", f"column {columns}"], color=MUTED)
        ax.tick_params(length=0)
        for side in ax.spines.values():
            side.set_color(GRID)
        ax.set_title(heading, loc="left", color=TEXT, fontsize=12)
    ordinary = 1 - len(tops) / rows
    axes[1].set_xlabel(f"rows in index order, leaving out the {ordinary:.0%} with no value in the top {top:.0%} of its column",
                       color=MUTED)
    keys = [Patch(color=ALONE, label=f"in the top {top:.0%} of this column only"),
            Patch(color=SHARED, label=f"also in the top {top:.0%} of another")]
    fig.tight_layout(rect=(0, 0.045, 1, 1))
    fig.legend(handles=keys, loc="lower center", ncols=2, frameon=False, labelcolor=MUTED)
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "curve-images"
    os.makedirs(out, exist_ok=True)
    for name, spec, heading in PURE:
        draw_pure(spec, heading, os.path.join(out, name + ".png"))
    for name, spec, heading in COMPOSED:
        draw_composed(spec, heading, os.path.join(out, name + ".png"))
    draw_extremes(os.path.join(out, "extremes.png"))
    print(f"wrote {len(PURE) + len(COMPOSED) + 1} images to {out}")


if __name__ == "__main__":
    main()
