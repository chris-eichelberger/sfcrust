"""Checks that the figures of docs/sfcurve-comparison.md, and those in README.md, follow from results/."""

import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean, median

import tables
from tables import CURVES, LIMITS, RAW, RESULTS, SETS, limited

ROOT = Path(__file__).resolve().parents[2]
wrong = 0


def prose(file):
    """The text as one line, without the marks of lists."""
    return re.sub(r"\s+", " ", re.sub(r"\n\s*[-*] ", "\n", (ROOT / file).read_text()))


PAGE, README = prose("docs/sfcurve-comparison.md"), prose("README.md")


def claim(quote, *facts, where=PAGE):
    """The page says this, and all the facts are true."""
    global wrong
    problem = "NOT THERE: " if quote not in where else "" if all(facts) else "NOT TRUE: "
    wrong += bool(problem)
    print((problem or "ok: ") + quote[:150])


def figures(quote, *values, where=PAGE):
    """The page says this, with these values in it."""
    claim(quote.format(*values), where=where)


def mean_ranges(library, curve, setting):
    return fmean(library.ranges(curve, setting))


ours, theirs = tables.load()

# The tables.
for table in tables.TABLES:
    claim(re.sub(r"\s+", " ", table(ours, theirs)))

for curve, kind, quote in (
    ("ZCurve2D", "Z-order", "{:.1f} ns | **{:.1f} ns** | | Decode one | {:.1f} ns | **{:.1f} ns** |"),
    ("HilbertCurve2D", "Hilbert", "**{:.0f} ns** | {:.0f} ns | | Decode one | **{:.0f} ns** | {:.0f} ns |"),
):
    times = [library.point(curve, operation) for operation in ("encode", "decode") for library in (ours, theirs)]
    figures("| Encode a longitude and latitude, " + kind + " | " + quote, *times)
for curve in RAW:
    figures(
        "| Plan a box on `{}`, with at most 256 ranges | {:.0f} µs, or **{:.0f} µs** with `Phase1` | {:.0f} µs |",
        curve,
        ours.plan(curve, "max=256"),
        ours.plan(curve, "max=256,phase1"),
        theirs.plan(curve, "max=256"),
    )
for curve in ("ZCurve2D", "HilbertCurve2D"):
    exact = [library.plan(curve, "exact") for library in (ours, theirs)]
    figures("| Plan a box exactly on `{}` | **{:.0f} µs** | {:,.0f} µs", curve, *exact)

# "What this means in practice".
encode = [library.point("ZCurve2D", "encode") for library in (ours, theirs)]
decode = [library.point("ZCurve2D", "decode") for library in (ours, theirs)]
hilbert = [theirs.point("HilbertCurve2D", operation) for operation in ("encode", "decode")]

calls = defaultdict(list)
for curve, *times in tables.rows(RESULTS / "java-calls.tsv"):
    calls[curve].append([int(time) for time in times])
claim("have the median of five runs", *(len(runs) == 5 for runs in calls.values()))
calls = {curve: [median(times) for times in zip(*runs)] for curve, runs in calls.items()}
for times in calls.values():
    figures("takes {:.1f} µs to encode a point and {:.1f} µs to decode one", *(time / 1000 for time in times))
longer = [here / there for here, there in zip(calls["Z(lon, lat)"], (encode[1], decode[1]))]
claim("For Z-order, that's many times as long as SFCurve needs", min(longer) > 10)
faster = [there / here for here, there in zip(calls["H(lon, lat)"], hilbert)]
figures("For Hilbert, it's {:.0f} to {:.0f} times as fast as SFCurve", min(faster), max(faster))

figures("encoding a billion Z-order points takes {:.1f} seconds here and {:.1f} in SFCurve", *encode)
figures("With Hilbert it's {:.0f} seconds against", ours.point("HilbertCurve2D", "encode"))
claim("against almost 7 minutes", 6.7 <= hilbert[0] / 60 <= 7)
figures("Decoding a billion Z-order points takes {:.0f} seconds here and {:.0f} in SFCurve", *decode)

many, few = (mean_ranges(library, "ZCurve2D", "default") for library in (ours, theirs))
waste_here, waste_there = (library.reads("ZCurve2D", "default") - 1 for library in (ours, theirs))
figures("`ZCurve2D` here returns {:.0f} ranges on average and reads {:.1%} too much", many, waste_here)
figures("while SFCurve returns {:.0f} and reads {:.0%} too much", few, waste_there)
worth_it = (many - few) * 100 / (waste_there - waste_here)
claim("costs as much as reading 100 records, they pay off", 340_000 <= worth_it <= 360_000)
claim("only when a box holds about 350,000 records")
figures("`Z3.zranges` returned up to {:,} ranges for one box", max(theirs.ranges("Z3", "default")))

# Limits here and in SFCurve with which this crate reads no more.
SAME_READS = {"Z2": [(64, 256), (256, 1024)], "Z3": [(16, 64), (64, 256), (256, 1024)]}
fewer, seek = defaultdict(list), defaultdict(list)
for curve, pairs in SAME_READS.items():
    for here, there in pairs:
        here, there = f"max={here}", f"max={there}"
        assert ours.reads(curve, here) <= theirs.reads(curve, there) + 0.001
        a, b = mean_ranges(ours, curve, here), mean_ranges(theirs, curve, there)
        fewer[curve].append(1 - a / b)
        # How long a seek must take for the saved ranges to make up for the longer planning, in microseconds.
        seek[curve].append((ours.plan(curve, here) - theirs.plan(curve, there)) / (b - a))
claim("about half as many as SFCurve on `Z3`", 0.45 <= fmean(fewer["Z3"]) <= 0.55)
claim("a tenth fewer on `Z2`", *(0.08 <= share <= 0.12 for share in fewer["Z2"]))
claim("once a seek takes more than about 1 µs on `Z3`", *(0.5 <= time <= 1 for time in seek["Z3"]))
claim("or 6 µs on `Z2`", *(5 <= time <= 6 for time in seek["Z2"]))

# "Plans".
figures("as averages over {} boxes", len(ours.plans("Z2", "default")))
limits = [(curve, limit) for curve in RAW for limit in LIMITS]
slower = [ours.plan(c, limited(n)) / theirs.plan(c, f"max={n}") for c, n in limits]
reads_less = [ours.reads(c, limited(n)) < theirs.reads(c, f"max={n}") for c, n in limits]
figures("takes {:.0f} to {:.0f} times as long as SFCurve's", min(slower), max(slower))
claim("as long as SFCurve's, and reads less", *reads_less)


Z2 = [(ours, "max=64"), (ours, "max=256,phase1"), (theirs, "max=256")]
Z3 = [(ours, "max=64"), (theirs, "max=256"), (ours, "max=256,phase1")]


def time_and_ranges(curve, plans):
    pairs = [(library.plan(curve, setting), mean_ranges(library, curve, setting)) for library, setting in plans]
    return [value for pair in pairs for value in pair]


figures(
    "For 1.10 on `Z2`, the default planner takes {:.0f} µs and needs {:.0f} ranges, `Phase1` takes {:.0f} µs and "
    "needs {:.0f}, and SFCurve takes {:.0f} µs and needs {:.0f}.",
    *time_and_ranges("Z2", Z2),
)
claim("For 1.10 on `Z2`", *(1.09 <= library.reads("Z2", setting) <= 1.12 for library, setting in Z2))
figures(
    "For about 1.6 on `Z3`, the default planner takes {:.0f} µs and needs {:.0f} ranges, and SFCurve takes {:.0f} µs "
    "and needs {:.0f}. `Phase1` gets down to 1.5 in {:.0f} µs, with {:.0f}.",
    *time_and_ranges("Z3", Z3),
)
claim("For about 1.6 on `Z3`", *(1.55 <= library.reads("Z3", setting) <= 1.65 for library, setting in Z3[:2]))
claim("`Phase1` gets down to 1.5", 1.45 <= ours.reads("Z3", "max=256,phase1") <= 1.55)

used_here = [mean_ranges(ours, c, limited(n)) / n for c, n in limits]
used_there = [mean_ranges(theirs, c, f"max={n}") / n for c, n in limits]
claim("a quarter to three quarters of the ranges allowed", 0.24 <= min(used_there), max(used_there) <= 0.76)
claim("uses about 95% of the limit", *(0.92 <= share <= 0.97 for share in used_here))
each_here = [ours.plan(c, limited(n)) / mean_ranges(ours, c, limited(n)) for c, n in limits]
each_there = [theirs.plan(c, f"max={n}") / mean_ranges(theirs, c, f"max={n}") for c, n in limits]
claim("Each range takes 1 to 2 µs to plan", 0.85 <= min(each_here), max(each_here) <= 2)
claim("against 0.3 to 0.5 µs in SFCurve", 0.3 <= min(each_there), max(each_there) <= 0.5)

z3_here, z3_there = (library.plans("Z3", "default") for library in (ours, theirs))
figures("a typical `Z3` box {:.0f} times as fast", median(z3_here) / median(z3_there))
figures("its slowest takes {:.0f} milliseconds, against {:.0f} here", max(z3_there) / 1000, max(z3_here) / 1000)
ranges_here, ranges_there = (library.counts["ZCurve2D", "exact"] for library in (ours, theirs))
different = [box for box, counts in ranges_here.items() if counts[0] != ranges_there[box][0]]
claim("the same number of ranges for all but four boxes", len(different) == 4)


# "SFCurve's Hilbert queries can miss records", and "Checks".
def check(library):
    lines = tables.rows(RESULTS / f"check-{library}.tsv")
    header = next(line for line in lines if line[0] == "library")
    return [dict(zip(header, line)) for line in lines if line[0] == library]


CHECKS = {library: check(library) for library in ("sfcrust", "sfcurve")}


def total(library, curves, sets=None):
    """The boxes, those that failed, those with misses, the records in them, and those of them that were missed."""
    chosen = [row for row in CHECKS[library] if row["curve"] in curves and row["setting"] != "CONTROL"]
    chosen = [row for row in chosen if not sets or row["set"] in sets]
    columns = ("boxes", "errors", "boxes_with_misses", "matches", "missed")
    return [sum(int(row[column]) for row in chosen) for column in columns]


def digests(library, curve):
    """For each data set, a digest of the index values of its records."""
    return {row["set"]: row["digest"] for row in CHECKS[library] if row["curve"] == curve}


boxes, failed, incomplete, matches, missed = total("sfcurve", ["HilbertCurve2D"], SETS)
figures("In {:,} test queries on the data below, {} failed and {} missed records.", boxes, failed, incomplete)
claim("A quarter of the test queries failed or missed records", 0.24 <= (failed + incomplete) / boxes <= 0.26)
claim("They missed only 0.1% of all matches", 0.0005 <= missed / matches <= 0.0015)
corrected = total("sfcurve", ["HilbertCurve2D corrected"], SETS)
claim("The copy missed nothing in the same queries", corrected[:3] == [boxes, 0, 0])
slow, fixed = (theirs.plan_times["HilbertCurve2D", setting] for setting in ("INCORRECT original", "exact"))
slow, fixed = (fmean(median(times[box].values()) for box in slow) for times in (slow, fixed))
claim("and is no slower", fixed <= slow)

boxes, *problems, _, missed = total("sfcrust", CURVES)
figures("This crate missed nothing in {:,} queries", boxes)
claim("This crate missed nothing", problems == [0, 0], missed == 0)
boxes, *problems, _, missed = total("sfcurve", ["Z2", "Z3", "ZCurve2D"])
figures("SFCurve's Z-order curves missed nothing in {:,}", boxes)
claim("SFCurve's Z-order curves missed nothing", problems == [0, 0], missed == 0)
for curve in CURVES:
    here, there = digests("sfcrust", curve), digests("sfcurve", curve)
    same = [here[data] == there[data] for data in here]
    claim("Only raw `Z2` and `Z3` values are the same", all(same) if curve in RAW else not any(same))
nanometers = re.search(r"at most ([\d.]+) nanometers", (RESULTS / "check-sfcrust.tsv").read_text())
claim("the two agree to within a few nanometers", float(nanometers[1]) < 5)

# "How it was measured".
matches = [matches for _, _, matches in ours.counts["ZCurve2D", "default"].values()]
claim("A typical box matches one record", median(matches) == 1)
figures("the average is {:,.0f}", fmean(matches))


def by_round(results):
    """The average in each round."""
    rounds = defaultdict(list)
    for times in results:
        for file, time in times.items():
            rounds[file].append(time)
    return {file: fmean(times) for file, times in rounds.items()}


def all_rounds(library, unused):
    """The average in each round, for each curve and operation or setting on the page."""
    results = defaultdict(list)
    for (curve, operation, _), times in library.point_times.items():
        results[curve, operation].append(times)
    for (curve, setting), times in library.plan_times.items():
        if setting != unused:
            results[curve, setting] += times.values()
    return {key: by_round(times) for key, times in results.items()}


def spread(times):
    return max(times.values()) / min(times.values()) - 1


here, there = all_rounds(ours, unused="max=1024"), all_rounds(theirs, unused="INCORRECT original")
claim("the median of three rounds for this crate", {len(times) for times in here.values()} == {3})
lengths = [len(times) for times in there.values()]
claim("and of four to eight for SFCurve", min(lengths) == 4, max(lengths) == 8)
ran_first = {key: by_round(times.values()) for key, times in theirs.left_out.items() if key in there}
slowdown = max(max(times.values()) / median(there[key].values()) for key, times in ran_first.items())
figures("Whatever ran first in a new JVM took up to {:.1f} times as long as later", slowdown)

slow_run = [there.pop(("Z2", setting)) for setting in ("max=256", "max=1024")]
figures(
    "rounds differed by up to {:.0%} for this crate and {:.0%} for SFCurve",
    max(spread(times) for times in here.values()),
    max(spread(times) for times in there.values()),
)
for times in slow_run:
    runs = defaultdict(list)
    for file, time in times.items():
        runs[file.parent].append(time)
    *others, slow = sorted(fmean(times) for times in runs.values())
    figures("with 256 and 1,024 ranges took {:.1f} times as long as in the others", slow / fmean(others))

# JMH gives microseconds for all of the uniform set, which has 100,000 points and 115 boxes.
jmh = re.findall(r"^\w+\.run +\S+ +\S+ +avgt +4 +([\d.]+)", (RESULTS / "jmh.txt").read_text(), re.M)
timed = []
for curve, setting in (("Z2", "max=256"), ("HilbertCurve2D", "exact")):
    timed += [theirs.point(curve, "encode", ["uniform"]) * 100, theirs.plan(curve, setting, ["uniform"]) * 115]
claim("Four of SFCurve's times were also taken with", len(jmh) == 4)
claim("agreed to within 8%", *(abs(float(a) / b - 1) <= 0.08 for a, b in zip(jmh, timed)))

# README.md.
faster = [theirs.point("HilbertCurve2D", op) / ours.point("HilbertCurve2D", op) for op in ("encode", "decode")]
faster.append(theirs.plan("HilbertCurve2D", "exact") / ours.plan("HilbertCurve2D", "exact"))
figures("Hilbert is {:.0f} to {:.0f} times faster here", min(faster), max(faster), where=README)
ratios = encode[0] / encode[1], decode[0] / decode[1]
figures("{:.1f} times to encode, and almost {:.0f} times to decode", *ratios, where=README)
figures("takes {:.0f} to {:.0f} times as long as SFCurve's", min(slower), max(slower), where=README)
claim("and its plans read less", *reads_less, where=README)
phase1 = [ours.plan(c, f"max={n},phase1") <= theirs.plan(c, f"max={n}") for c, n in limits]
claim("`Phase1` is as fast as SFCurve or faster", *phase1, where=README)

print(f"{wrong} wrong")
sys.exit(wrong > 0)
