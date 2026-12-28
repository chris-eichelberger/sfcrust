# Benchmark against SFCurve

This folder has the code and the results behind
[Compared with SFCurve](../../docs/sfcurve-comparison.md).

## Run it

You need Linux, Rust, JDK 17, Python 3, git, curl and patch.

```sh
./run.sh setup                   # gets SFCurve and builds both sides
./run.sh check                   # looks for records that plans miss
CORES=2-4 ./run.sh time          # times three rounds, on cores 2 to 4
python3 tables.py build/results  # makes the tables of the page
```

`setup` downloads SFCurve from GitHub, and 24 MB of libraries from Maven
Central. `check` takes about two minutes on three threads, and `time` about two
for each round. Let nothing else run during `time`, or the times will vary.
`./run.sh` alone lists the other steps.

Everything goes into `build/`, apart from a `Cargo.lock` in `rust/`. Git
ignores both.

## What is here

| File | What it does |
|---|---|
| `run.sh` | runs each step, from downloading to timing |
| `rust/src/bin/data.rs` | makes the data and the boxes, the same every time |
| `rust/src/bin/bench.rs`, `scala/Bench.scala` | time this crate and SFCurve, with the same loops |
| `rust/src/bin/check.rs`, `scala/Check.scala` | compare each plan with a search through all records |
| `rust/src/bin/seeks.rs` | counts the ranges of this crate, once those that touch are joined |
| `hilbert-fix.patch` | corrects SFCurve's `HilbertCurve2D.toRanges` |
| `java/Calls.java` | times calls from Java to this crate |
| `java/Jmh.java` | times SFCurve with JMH |
| `tables.py` | makes the tables of the page |
| `check_page.py` | checks every figure on the page against `results/` |

## The results

These are the results that the page uses. In their names, `sfcrust` is this
crate, and the number at the end is the round. The comments at the top of
`bench.rs` and `check.rs` explain the columns. For SFCurve's `HilbertCurve2D`,
the setting `exact` is the corrected copy, and `INCORRECT original` is SFCurve
as it is.

| In `results/` | Date | What it has |
|---|---|---|
| `run1/` | 24 December 2026 | SFCurve, rounds 2 to 5 |
| `run2/` | 24 December | SFCurve, rounds 2 and 3 |
| `run3/` | 28 December | this crate at commit `bdd1533`, rounds 1 to 3, and SFCurve, rounds 2 and 3 |
| `counts/` | 24 December | SFCurve, round 1 |
| `seeks.tsv` | 28 December | the output of `seeks.rs` |
| `check-*.tsv` | 28 December | the output of `check.rs` and `Check.scala` |
| `java-calls.tsv` | 24 December | the output of `Calls.java`, before this crate's latest speedups |
| `jmh.txt` | 24 December | the output of JMH |

They come from an AMD Ryzen 9 3900X with Linux 7.3, Rust 1.100.1 and Temurin
JDK 17.0.21. The rounds and JMH ran on cores 3 to 5 (`CORES=3-5,15-17`), and
`Calls.java` on cores 4 to 7.

- **SFCurve's round 1 is only used for its counts.** `Bench.scala` changed
  after it, so its times may not compare with the others.
- **The programs were tidied up after these runs**, for publication. The names
  and comments are new, but the timed code still compiles to the same machine
  code (`bench.rs`) and bytecode (`Bench.scala`). `Calls.java` also timed a
  third curve then, which the page doesn't use.

To update the page, put new results here and paste in the new tables. Then
`check_page.py` lists the figures in the text that no longer hold.
