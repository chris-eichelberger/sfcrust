import itertools
import math
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import sfcurve  # noqa: E402
from sfcurve import Curve, IndexRange, SfcError  # noqa: E402

SMALL = "z(t:0:8:8, h(x:0:4:4, y:0:4:4))"


def brute(curve, box):
    """Indices of every cell whose center lies in the box, by inversion."""
    return {i for i in range(curve.size) if all(lo <= v <= hi for v, (lo, hi) in zip(curve.invert(i), box))}


def covered(ranges):
    return {i for r in ranges for i in range(r.lower, r.upper + 1)}


class CurveTest(unittest.TestCase):
    def test_spec_and_shape(self):
        with Curve("z(t:0:168:168, h(lon:-180:180:2^16, lat:-90:90:2^16))") as c:
            self.assertEqual([leaf.name for leaf in c.leaves], ["t", "lon", "lat"])
            self.assertEqual(c.leaves[1], sfcurve.Leaf("lon", -180.0, 180.0, 65536))
            self.assertEqual(c.size, 168 << 32)

    def test_index_round_trips(self):
        with Curve(SMALL) as c:
            for i in range(c.size):
                self.assertEqual(c.index(c.invert(i)), i)

    def test_unbounded_plans_equal_brute_force(self):
        rng = random.Random(5)
        with Curve(SMALL) as c:
            for _ in range(40):
                box = [(a + 0.5, b + 0.5) for a, b in (sorted(rng.randrange(n) for _ in range(2)) for n in (8, 4, 4))]
                ranges = c.ranges(box, max_ranges=None, containment=sfcurve.ORDINAL)
                self.assertEqual(covered(ranges), brute(c, box))
                self.assertTrue(all(r.contained for r in ranges))
                capped = c.ranges(box, max_ranges=2)
                self.assertLessEqual(len(capped), 2)
                self.assertTrue(brute(c, box) <= covered(capped))

    def test_several_boxes_and_matchers(self):
        with Curve(SMALL) as c:
            boxes = [[(0.5, 2.5), (0.5, 1.5), (2.5, 3.5)], [(5.5, 7.5), (2.5, 3.5), (0.5, 0.5)]]
            union = brute(c, boxes[0]) | brute(c, boxes[1])
            self.assertEqual(covered(c.ranges(boxes, max_ranges=None, containment=sfcurve.ORDINAL)), union)
            m = c.matcher(boxes)
            for i in range(c.size):
                self.assertEqual(m.next(i), min((v for v in union if v >= i), default=None))
            self.assertTrue(all(m.may_match(v) for v in union))
            c.close()
            # The matcher keeps the curve alive.
            self.assertEqual(m.next(0), min(union))
            m.close()
            with self.assertRaises(SfcError):
                m.next(0)

    def test_extents(self):
        with Curve("r(w:0:4:4, xz(x:0:16:16, y:0:16:16))") as c:
            track = c.index_extent([(1.5, 1.5), (2.0, 5.0), (3.0, 4.0)])
            hits = c.ranges([(1.0, 2.0), (4.0, 6.0), (3.5, 3.6)], max_ranges=None)
            self.assertTrue(any(r.lower <= track <= r.upper for r in hits))
            within = c.ranges([(1.0, 2.0), (4.0, 6.0), (3.5, 3.6)], predicate=sfcurve.WITHIN, max_ranges=None)
            self.assertFalse(any(r.lower <= track <= r.upper and r.contained for r in within))
            self.assertIn("BoundingRegions", {d.kind for d in c.diagnostics})
        with Curve("r(xz(x:0:16:16, y:0:16:16, z:0:16:16, t:0:16:16))") as c:
            flight = c.index_extent([(1.0, 2.5), (4.0, 5.0), (0.0, 1.5), (7.0, 9.0)])
            for box, found in [([(2.0, 3.0), (4.5, 4.6), (1.0, 8.0), (8.0, 8.1)], True),
                               ([(2.0, 3.0), (4.5, 4.6), (1.0, 8.0), (14.0, 15.0)], False)]:
                hits = c.ranges(box, max_ranges=None)
                self.assertEqual(any(r.lower <= flight <= r.upper for r in hits), found)

    def test_tilings(self):
        for system, levels, corners in [("hexagon", 3, 6), ("gosper", 3, 6), ("twindragon", 8, 4),
                                        ("dragon", 8, 4), ("triangle", 4, 3), ("sierpinski", 8, 3)]:
            with Curve(f"{system}({levels}, x:0:1:200, y:0:1:200)") as c:
                live = set()
                for i in range(c.size):
                    try:
                        x, y = c.invert(i)
                    except SfcError:
                        continue
                    live.add(i)
                    self.assertEqual(c.index([x, y]), i, system)
                    (polygon,) = c.outlines(i)
                    self.assertEqual(len(polygon), corners, system)
                box = [(0.2, 0.6), (0.3, 0.5)]
                hits = {i for r in c.ranges(box, max_ranges=None) for i in range(r.lower, r.upper + 1)}
                inside = {i for i in live if all(lo <= v <= hi for v, (lo, hi) in zip(c.invert(i), box))}
                self.assertTrue(inside and inside <= hits, system)
        with Curve("z(t:0:8:8, dragon(6, x:0:1:64, y:0:1:64))") as c:
            self.assertEqual(len(c.outlines(100)), 1)
            with self.assertRaises(SfcError):
                c.outlines(c.size)

    def test_extremes(self):
        rng = random.Random(9)
        with Curve("r(day:0:5:5, runnerup(cpu:[90,99], errors:[10,100,1000], lag:[5,50]))") as c:
            self.assertEqual([leaf.cells for leaf in c.leaves], [5, 3, 4, 3])
            for i in range(c.size):
                self.assertEqual(c.index(c.invert(i)), i)
            rows = [[rng.randrange(5), rng.uniform(0, 100), rng.paretovariate(0.7), rng.expovariate(0.1)]
                    for _ in range(3000)]
            for leaf, least in [(1, 99), (2, 100), (3, 5)]:
                box = [(-math.inf, math.inf)] * 4
                box[leaf] = (least, math.inf)
                ranges = c.ranges(box, max_ranges=20)
                for row in rows:
                    held = [r for r in ranges if r.lower <= c.index(row) <= r.upper]
                    self.assertTrue(held if row[leaf] >= least else not any(r.contained for r in held))
                ordinary = {c.index([day, 0, 0, 0]) for day in range(5)}
                self.assertFalse(ordinary & covered(ranges))
        with self.assertRaisesRegex(SfcError, "rising order"):
            Curve("runnerup(cpu:[99,90], errors:[10])")

    def test_sfcurve_indexes(self):
        # Printed by SFCurve itself.
        for spec, known in [
            ("sfcurve_z(65536)", {(-77.0365, 38.8977): 817991095, (180, -90): 12884901888, (-180, 90): 0}),
            ("sfcurve_h(16)", {(-77.0365, 38.8977): 1976972476, (178.4419, -18.1416): 3284333321, (-180, -90): 0}),
        ]:
            with Curve(spec) as c:
                self.assertEqual([leaf.name for leaf in c.leaves], ["lon", "lat"])
                for (lon, lat), index in known.items():
                    self.assertEqual(c.index([lon, lat]), index, spec)
                    box = [(max(lon - 1, -180), lon), (lat, min(lat + 1, 90))]
                    self.assertTrue(any(r.lower <= index <= r.upper for r in c.ranges(box, max_ranges=20)), spec)
                    with c.matcher(box) as m:
                        self.assertEqual(m.next(index), index, spec)
        with self.assertRaisesRegex(SfcError, "1 to 32 bits"):
            Curve("sfcurve_h(33)")

    def test_errors_carry_messages(self):
        with self.assertRaisesRegex(SfcError, "unknown curve family"):
            Curve("q(x:0:1:4)")
        with Curve(SMALL) as c:
            with self.assertRaisesRegex(SfcError, "expected 3"):
                c.index([1.0])
            with self.assertRaisesRegex(SfcError, "predicate"):
                c.ranges([(0, 1), (0, 1), (0, 1)], predicate=5)
            with self.assertRaises(SfcError):
                c.index([100.0, 1.0, 1.0])
        with self.assertRaisesRegex(SfcError, "closed"):
            c.index([1.0, 1.0, 1.0])

    def test_index_range_is_a_tuple(self):
        self.assertEqual(IndexRange(1, 2, True), (1, 2, True))


if __name__ == "__main__":
    unittest.main()
