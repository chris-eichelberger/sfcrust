"""Draws the hexagon, dragon and triangle curves as PNGs, using the sfcurve
Python binding.

Usage:
    python draw_tiles.py [OUTPUT_DIR]

Build the native library first (cargo build --release -p sfcurve-ffi), or point
SFCURVE_LIB at it. Requires matplotlib.

Writes one image per tile system (its path, and its nested tiles), one of the
same query planned on all six, one per composition, and one of four curves cut
into shards.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Rectangle

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import sfcurve

RAMP = LinearSegmentedColormap.from_list(
    "path", ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]
)
TEXT, MUTED, GRID = "#191919", "#666666", "#dcdcdc"
NEEDED, EXTRA = "#257de0", "#f47230"

# System, levels, cells per tile in the nested view, heading, and the width of
# the grid's rectangle for a height of 1, which makes the tiles regular.
SYSTEMS = [
    ("hexagon", 3, 49, "Hexagons, digit order", 1.0),
    ("gosper", 3, 49, "Hexagons, Gosper curve", 1.0),
    ("twindragon", 9, 64, "Squares, twindragon digit order (base -1 + i)", 1.0),
    ("dragon", 9, 64, "Squares, Heighway dragon curve", 1.0),
    ("triangle", 4, 16, "Triangles, digit order", 1.1547),
    ("sierpinski", 9, 64, "Triangles, Sierpinski curve", 1.0),
]


def spec(system, levels, width, grid="2^10"):
    return f"{system}({levels}, x:0:{width:g}:{grid}, y:0:1:{grid})"


def middle(polygon):
    return (sum(x for x, _ in polygon) / len(polygon), sum(y for _, y in polygon) / len(polygon))


def bare(ax, polygons):
    xs = [x for p in polygons for x, _ in p]
    ys = [y for p in polygons for _, y in p]
    pad = 0.02 * (max(xs) - min(xs))
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.set_aspect("equal")
    ax.set_anchor("N")
    ax.axis("off")


def path(ax, points, ranks, last, width=1.8):
    lines = LineCollection(list(zip(points, points[1:])), cmap=RAMP, norm=Normalize(0, last),
                           linewidths=width, capstyle="round", zorder=2)
    lines.set_array([(a + b) / 2 for a, b in zip(ranks, ranks[1:])])
    ax.add_collection(lines)
    if ranks[0] == 0:
        ax.plot(*points[0], "o", ms=8, color=RAMP(0.0), mec="white", mew=1.5, zorder=3)
    if ranks[-1] == last:
        ax.plot(*points[-1], "s", ms=8, color=RAMP(1.0), mec="white", mew=1.5, zorder=3)


def domain(ax, width, **kw):
    ax.add_patch(Rectangle((0, 0), width, 1, fill=False, ec=TEXT, lw=1.4, ls=(0, (4, 3)), zorder=4, **kw))


def heading(fig, text, sub):
    fig.text(0.02, 0.975, text, color=TEXT, fontsize=15, ha="left", va="top")
    fig.text(0.02, 0.925, sub, color=MUTED, fontsize=9.5, ha="left", va="top", linespacing=1.4)


def draw_system(system, levels, block, title, width, out):
    text = spec(system, levels, width)
    with sfcurve.Curve(text) as curve:
        size = curve.size
        cells = [curve.outlines(i)[0] for i in range(size)]
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 7.4), dpi=130)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.82, bottom=0.02, wspace=0.04)

    left.add_collection(PolyCollection(cells, facecolors="none", edgecolors=GRID, linewidths=0.7, zorder=1))
    path(left, [middle(c) for c in cells], list(range(size)), size - 1)
    domain(left, width)
    left.set_title("Path in index order, from circle to square", color=TEXT, fontsize=11)
    bare(left, cells)

    tiles = size // block
    # Dark enough at every step for white numerals.
    shade = [RAMP(0.3 + 0.7 * (i // block) / (tiles - 1)) for i in range(size)]
    right.add_collection(PolyCollection(cells, facecolors=shade, edgecolors=shade, linewidths=0.4, zorder=1))
    # Tile borders: cell edges that no other cell of the same tile shares.
    borders = []
    for t in range(tiles):
        edges = {}
        for c in cells[t * block:(t + 1) * block]:
            for a, b in zip(c, c[1:] + c[:1]):
                key = tuple(sorted((tuple(round(v, 6) for v in a), tuple(round(v, 6) for v in b))))
                edges[key] = edges.get(key, 0) + 1
        borders.append([e for e, n in edges.items() if n == 1])
    right.add_collection(LineCollection([e for b in borders for e in b], colors="white", linewidths=2, zorder=2))
    for t in range(tiles):
        mine = cells[t * block:(t + 1) * block]
        centres = [middle(c) for c in mine]
        cx, cy = middle(centres)
        # Label the cell deepest inside the tile, nearest its middle on ties.
        rim = [middle(e) for e in borders[t]]
        at = max(centres, key=lambda p: (round(min((p[0] - x) ** 2 + (p[1] - y) ** 2 for x, y in rim), 6),
                                         -(p[0] - cx) ** 2 - (p[1] - cy) ** 2))
        right.text(*at, str(t), color="white", fontsize=12, ha="center", va="center", zorder=5, weight="bold")
    domain(right, width)
    right.set_title(f"Tiles of {block} cells: each is one index run", color=TEXT, fontsize=11)
    bare(right, cells)
    heading(fig, title, f"{text}   {size} cells\nThe dashed box is the space being indexed; tiles outside it stay empty.")
    fig.savefig(os.path.join(out, f"tiles_{system}.png"), facecolor="white")
    plt.close(fig)


def draw_queries(out, budget=12):
    fig, axes = plt.subplots(2, 3, figsize=(13, 9.8), dpi=130)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.84, bottom=0.06, wspace=0.06, hspace=0.12)
    for ax, (system, _, _, title, width) in zip(axes.flat, SYSTEMS):
        levels = {"hexagon": 4, "gosper": 4, "triangle": 6, "sierpinski": 10}.get(system, 13)
        with sfcurve.Curve(spec(system, levels, width)) as curve:
            box = [(0.22 * width, 0.71 * width), (0.31, 0.68)]
            plan = curve.ranges(box, max_ranges=budget)
            exact = curve.ranges(box, max_ranges=None)
            live = []
            for i in range(curve.size):
                try:
                    curve.invert(i)
                    live.append(i)
                except sfcurve.SfcError:
                    pass
            cells = {i: curve.outlines(i)[0] for i in live}
        kind = {}
        for ranges, colour in [(plan, EXTRA), (exact, NEEDED)]:
            kind.update((i, colour) for r in ranges for i in range(r.lower, r.upper + 1) if i in cells)
        extra = sum(c == EXTRA for c in kind.values())
        colours = [kind.get(i, "#f4f4f4") for i in live]
        shown = list(cells.values())
        ax.add_collection(PolyCollection(shown, facecolors=colours, edgecolors="white", linewidths=0.35))
        ax.add_patch(Rectangle((box[0][0], box[1][0]), box[0][1] - box[0][0], box[1][1] - box[1][0],
                               fill=False, ec=TEXT, lw=1.8, zorder=4))
        bare(ax, shown)
        ax.set_title(f"{title}\n{len(plan)} ranges instead of {len(exact)}; {extra} extra cells for {len(kind) - extra} needed",
                     color=TEXT, fontsize=10)
    fig.legend(handles=[Patch(color=NEEDED, label="cell touches the query"),
                        Patch(color=EXTRA, label="cell read only to save ranges"),
                        Patch(facecolor="none", edgecolor=TEXT, lw=1.8, label="query")],
               loc="lower center", ncol=3, frameon=False, labelcolor=TEXT)
    heading(fig, f"One box query on every tile system, at most {budget} ranges",
            "Blue cells must be read. Orange cells are read to stay within the range limit. Grey cells are not read.")
    fig.savefig(os.path.join(out, "tiles_query_plans.png"), facecolor="white")
    plt.close(fig)


SHARDED = [
    ("Row-major", "r(x:0:1:32, y:0:1:32)"),
    ("Z-order", "z(x:0:1:32, y:0:1:32)"),
    ("Hilbert", "h(x:0:1:32, y:0:1:32)"),
    ("Sierpinski", "sierpinski(10, x:0:1:2^10, y:0:1:2^10)"),
]


def sides(polygon):
    """A cell's sides, each the same whichever cell it is seen from."""
    ends = [tuple(round(v, 6) for v in corner) for corner in polygon]
    return [tuple(sorted(side)) for side in zip(ends, ends[1:] + ends[:1])]


def draw_shards(out, shards=10):
    fig, axes = plt.subplots(1, len(SHARDED), figsize=(14, 4.7), dpi=130)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.76, bottom=0.02, wspace=0.06)
    for ax, (title, text) in zip(axes, SHARDED):
        with sfcurve.Curve(text) as curve:
            cells = [curve.outlines(i) for i in range(curve.size)]
            if cells[0]:
                cells = [c[0] for c in cells]
            else:  # a curve over boxes: draw each cell from its centre
                half = 0.5 / 32
                centres = [curve.invert(i) for i in range(curve.size)]
                cells = [[(x + a * half, y + b * half) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
                         for x, y in centres]
        shard = [i * shards // len(cells) for i in range(len(cells))]
        owners = {}
        for i, cell in enumerate(cells):
            for side in sides(cell):
                owners.setdefault(side, []).append(i)
        near = {i: set() for i in range(len(cells))}
        border, length = [], 0.0
        for side, who in owners.items():
            if len(who) == 2 and shard[who[0]] == shard[who[1]]:
                near[who[0]].add(who[1])
                near[who[1]].add(who[0])
            else:
                border.append(side)
                (ax0, ay0), (ax1, ay1) = side
                length += len(who) * ((ax0 - ax1) ** 2 + (ay0 - ay1) ** 2) ** 0.5
        parts, seen = [], set()
        for i in range(len(cells)):
            if i not in seen:
                part, stack = [], [i]
                seen.add(i)
                while stack:
                    j = stack.pop()
                    part.append(j)
                    fresh = near[j] - seen
                    seen |= fresh
                    stack += fresh
                parts.append(part)
        shade = [RAMP(0.15 + 0.85 * k / (shards - 1)) for k in shard]
        ax.add_collection(PolyCollection(cells, facecolors=shade, edgecolors=shade, linewidths=0.4, zorder=1))
        ax.add_collection(LineCollection(border, colors="white", linewidths=2.2, zorder=2))
        for part in parts:
            centres = [middle(cells[i]) for i in part]
            rim = [middle(s) for i in part for s in sides(cells[i]) if s in set(border)]
            at = max(centres, key=lambda p: min((p[0] - x) ** 2 + (p[1] - y) ** 2 for x, y in rim))
            ax.text(*at, str(shard[part[0]]), color="white", fontsize=11, ha="center", va="center", weight="bold", zorder=3)
        bare(ax, cells)
        square = 4 * (1 / shards) ** 0.5 * shards
        split = "no shard split" if len(parts) == shards else f"{len(parts) - shards} split in two"
        ax.set_title(f"{title}\nborders {length / square:.2f} × a square's, {split}", color=TEXT, fontsize=10.5)
    fig.text(0.02, 0.965, f"A square cut into {shards} equal shards", color=TEXT, fontsize=15, ha="left", va="top")
    fig.savefig(os.path.join(out, "shards.png"), facecolor="white")
    plt.close(fig)


COMPOSED = [
    ("r_t_gosper", "r(t:0:3:3, {})", "gosper", 2, "Row-major(t, Gosper(x, y))", 3),
    ("z_t_dragon", "z(t:0:4:4, {})", "dragon", 7, "Z-order(t, dragon(x, y))", 4),
    ("h_t_sierpinski", "h(t:0:4:4, {})", "sierpinski", 6, "Hilbert(t, Sierpinski(x, y))", 4),
    ("h_t_gosper", "h(t:0:4:4, {})", "gosper", 2, "Hilbert(t, Gosper(x, y))", 4),
]


def draw_composed(name, outer, system, levels, title, slices, out):
    text = outer.format(spec(system, levels, 1))
    with sfcurve.Curve(text) as curve:
        visits = []
        for i in range(curve.size):
            try:
                visits.append((curve.outlines(i)[0], int(curve.invert(i)[0])))
            except sfcurve.SfcError:
                continue  # padding, or a tile outside the space
        notes = [d.kind.split(" ")[0] for d in curve.diagnostics if d.severity == "warning"]
    fig, axes = plt.subplots(1, slices, figsize=(3.5 * slices + 0.4, 4.9), dpi=130)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.76, bottom=0.02, wspace=0.06)
    everything = [p for p, _ in visits]
    for t, ax in enumerate(axes):
        mine = [(rank, p) for rank, (p, at) in enumerate(visits) if at == t]
        polygons = [p for _, p in mine]
        ax.add_collection(PolyCollection(polygons, facecolors="none", edgecolors=GRID, linewidths=0.7, zorder=1))
        path(ax, [middle(p) for p in polygons], [r for r, _ in mine], len(visits) - 1, 2)
        domain(ax, 1)
        ax.set_title(f"t = {t}", color=TEXT, fontsize=11)
        bare(ax, everything)
    fig.text(0.02, 0.965, title, color=TEXT, fontsize=14, ha="left", va="top")
    sub = text + ("\nwarnings: " + ", ".join(notes) if notes else "\nno warnings")
    fig.text(0.02, 0.895, sub, color=MUTED, fontsize=9, ha="left", va="top", linespacing=1.4)
    fig.savefig(os.path.join(out, f"tiles_composed_{name}.png"), facecolor="white")
    plt.close(fig)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "tile-images"
    os.makedirs(out, exist_ok=True)
    for row in SYSTEMS:
        draw_system(*row, out)
    draw_queries(out)
    for name, outer, system, levels, title, slices in COMPOSED:
        draw_composed(name, outer, system, levels, title, slices, out)
    draw_shards(out)
    print(f"wrote {len(SYSTEMS) + 2 + len(COMPOSED)} images to {out}")


if __name__ == "__main__":
    main()
