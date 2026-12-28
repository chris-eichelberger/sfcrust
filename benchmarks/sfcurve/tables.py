"""Makes the tables of docs/sfcurve-comparison.md: python3 tables.py [results folder]

- A time is the median of all rounds, and then the average over all boxes and data sets.
- In each round of SFCurve, the setting that ran first is left out if there are other rounds. The JVM was still warming
  up, so it took longer.
- Counts of ranges and records never vary, so only round 1 has them. Ranges that touch count as one.
"""

import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean, median

RESULTS = Path(__file__).parent / "results"
SETS = {
    "uniform": "Uniform",
    "cities": "Cities",
    "gps_tracks": "GPS tracks",
    "roads": "Roads",
    "sensor_grid": "Sensor grid",
    "bursts": "Bursts",
}
CURVES = {
    "Z2": "raw, 2 × 31 bits",
    "Z3": "raw, 3 × 21 bits",
    "ZCurve2D": "lon/lat, 2 × 16 bits",
    "HilbertCurve2D": "lon/lat, 2 × 16 bits",
}
RAW = ["Z2", "Z3"]
LIMITS = [16, 64, 256, 1024]


def rows(file):
    with open(file) as lines:
        return [line.rstrip("\n").split("\t") for line in lines]


class Library:
    """The results of one library: `sfcrust`, which is this crate, or `sfcurve`."""

    def __init__(self, folder, name):
        # Nanoseconds for a point in each round, by curve, operation and data set.
        self.point_times = defaultdict(dict)
        # Microseconds for a plan in each round, by curve and setting, and then by data set and number of the box.
        self.plan_times = defaultdict(lambda: defaultdict(dict))
        # The same for settings that are left out because they ran first.
        self.left_out = defaultdict(lambda: defaultdict(dict))
        # Ranges, records in those ranges, and records in the box, by the same keys.
        self.counts = defaultdict(dict)

        for file in sorted(Path(folder).glob(f"*/{name}-*.tsv")):
            first = None
            for kind, _, _, curve, data, *row in rows(file):
                if kind == "P":
                    operation, time = row
                    if file.parent.name != "counts":
                        self.point_times[curve, operation, data][file] = float(time)
                    continue
                setting, box, time, *counts = row
                first = first or setting
                if time != "ERR" and file.parent.name != "counts":
                    times = self.left_out if name == "sfcurve" and setting == first else self.plan_times
                    times[curve, setting][data, box][file] = float(time) / 1000
                if counts[0]:
                    self.counts[curve, setting][data, box] = [int(count) for count in counts]
        for key, times in self.left_out.items():
            self.plan_times.setdefault(key, times)
        if name == "sfcrust":
            for curve, setting, data, box, returned, joined in rows(Path(folder) / "seeks.tsv"):
                counts = self.counts[curve, setting].get((data, box))
                if counts:
                    assert counts[0] == int(returned)
                    counts[0] = int(joined)

    def point(self, curve, operation, sets=SETS):
        """Average time for a point, in nanoseconds."""
        return fmean(median(self.point_times[curve, operation, data].values()) for data in sets)

    def plans(self, curve, setting, sets=SETS):
        """The time for each box, in microseconds."""
        boxes = self.plan_times.get((curve, setting), {})
        return [median(times.values()) for (data, _), times in boxes.items() if data in sets]

    def plan(self, curve, setting, sets=SETS):
        """Average time for a box, in microseconds."""
        return fmean(self.plans(curve, setting, sets))

    def ranges(self, curve, setting):
        """The number of ranges for each box."""
        return [ranges for ranges, _, _ in self.counts[curve, setting].values()]

    def reads(self, curve, setting):
        """Records read for each one that matches."""
        counts = self.counts[curve, setting].values()
        return sum(read for _, read, _ in counts) / sum(matches for _, _, matches in counts)


def load(folder=RESULTS):
    """The results of this crate, and those of SFCurve."""
    return Library(folder, "sfcrust"), Library(folder, "sfcurve")


def limited(limit):
    """This crate's setting with a limit. 1,024 is the default."""
    return "default" if limit == 1024 else f"max={limit}"


def number(x):
    return f"{x:.1f}" if x < 29.5 else f"{x:,.0f}"


def table(header, lines):
    columns = [" | ".join(line) for line in [header, ["---"] * len(header), *lines]]
    return "\n".join(f"| {line} |" for line in columns).replace("| --- ", "|---").replace("--- |", "---|")


def points(ours, theirs):
    lines = []
    for curve, bits in CURVES.items():
        line = [f"`{curve}` ({bits})"]
        for operation in ("encode", "decode"):
            times = ours.point(curve, operation), theirs.point(curve, operation)
            line += [f"**{number(t)}**" if t == min(times) else number(t) for t in times]
        lines.append(line)
    return table(["Curve", "Encode: this crate", "SFCurve", "Decode: this crate", "SFCurve"], lines)


def limits(ours, theirs):
    def entry(library, curve, setting):
        time, ranges = library.plan(curve, setting), fmean(library.ranges(curve, setting))
        return f"{number(time)} µs · {ranges:,.0f} · {library.reads(curve, setting):.2f}"

    lines = [
        [
            f"`{curve}`, {limit:,}",
            entry(ours, curve, limited(limit)),
            entry(ours, curve, f"max={limit},phase1"),
            entry(theirs, curve, f"max={limit}"),
        ]
        for curve in RAW
        for limit in LIMITS
    ]
    return table(["Curve and limit", "This crate, default", "This crate, `Phase1`", "SFCurve"], lines)


def settings(ours, theirs):
    lines = []
    exact = [("ZCurve2D", "exact"), ("HilbertCurve2D", "exact")]
    for curve, setting in [*((curve, "default") for curve in CURVES), *exact]:
        for library, name in ((ours, "this crate"), (theirs, "SFCurve")):
            times, ranges = library.plans(curve, setting), library.ranges(curve, setting)
            if times:
                lines.append([
                    f"`{curve}`" + (", exact" if setting == "exact" else ""),
                    name,
                    *(number(time) for time in (median(times), fmean(times), max(times))),
                    *(f"{count:,.0f}" for count in (median(ranges), fmean(ranges), max(ranges))),
                    f"{library.reads(curve, setting):.3f}",
                ])
    header = ["Curve", "Library", "Time: typical", "average", "longest", "Ranges: typical", "average", "most", "Reads"]
    return table(header, lines)


def set_points(ours, theirs):
    lines = [
        [f"`{curve}`, {operation}"]
        + [" / ".join(number(library.point(curve, operation, [data])) for library in (ours, theirs)) for data in SETS]
        for curve in CURVES
        for operation in ("encode", "decode")
    ]
    return table(["Curve", *SETS.values()], lines)


def set_plans(ours, theirs):
    lines = []
    for curve in CURVES:
        # The name in the table, and the settings of this crate and of SFCurve.
        compared = [("no settings", "default", "default")]
        if curve in RAW:
            compared += [(f"{n} ranges", f"max={n}", f"max={n}") for n in LIMITS if n != 1024]
            compared += [(f"{n:,} ranges, `Phase1`", f"max={n},phase1", f"max={n}") for n in LIMITS]
        else:
            compared += [("exact", "exact", "exact")]
        for name, mine, other in compared:
            line = [f"`{curve}`, {name}"]
            for data in SETS:
                known = theirs.plans(curve, other, [data])
                line.append(f"{number(ours.plan(curve, mine, [data]))} / {number(fmean(known)) if known else '–'}")
            lines.append(line)
    return table(["Curve and setting", *SETS.values()], lines)


TABLES = [points, limits, settings, set_points, set_plans]


def misses(folder):
    """Results of the check for missed records. `CONTROL` drops a range from each plan, so it has to miss some."""
    lines = []
    for library in ("sfcrust", "sfcurve"):
        totals = defaultdict(lambda: [0] * 5)
        for row in rows(Path(folder) / f"check-{library}.tsv"):
            if row[0] == library:
                _, curve, _, setting, *numbers = row
                total = totals[curve + (", CONTROL" if setting == "CONTROL" else "")]
                total[:] = [a + int(b) for a, b in zip(total, numbers)]
        lines += [[library, curve, *(f"{n:,}" for n in total)] for curve, total in sorted(totals.items())]
    return table(["Library", "Curve", "Boxes", "Errors", "Boxes with misses", "Records in boxes", "Missed"], lines)


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else RESULTS
    libraries = load(folder)
    for table_of in TABLES:
        print(table_of(*libraries), end="\n\n")
    if (folder / "check-sfcurve.tsv").exists():
        print(misses(folder))
