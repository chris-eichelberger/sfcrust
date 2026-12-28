package org.eichelberger.sfcurve;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.OptionalLong;
import java.util.Random;
import java.util.TreeSet;

/** Tests the Java binding without a test framework: run its main method. */
public final class CurveTest {
    private static int run = 0;

    private static void check(boolean ok, String what) {
        run++;
        if (!ok) throw new AssertionError(what);
    }

    private static TreeSet<Long> brute(Curve c, double[][] box) {
        TreeSet<Long> out = new TreeSet<>();
        long size = c.size().longValueExact();
        for (long i = 0; i < size; i++) {
            double[] v = c.invert(i);
            boolean in = true;
            for (int j = 0; j < v.length; j++) in &= box[j][0] <= v[j] && v[j] <= box[j][1];
            if (in) out.add(i);
        }
        return out;
    }

    private static TreeSet<Long> covered(List<IndexRange> ranges) {
        TreeSet<Long> out = new TreeSet<>();
        for (IndexRange r : ranges) for (long i = r.lower(); i <= r.upper(); i++) out.add(i);
        return out;
    }

    private static void throwsIllegalArgument(Runnable r, String needle) {
        try {
            r.run();
        } catch (IllegalArgumentException e) {
            check(e.getMessage().contains(needle), "message '" + e.getMessage() + "' lacks '" + needle + "'");
            return;
        }
        throw new AssertionError("expected an IllegalArgumentException containing '" + needle + "'");
    }

    public static void main(String[] args) {
        String small = "z(t:0:8:8, h(x:0:4:4, y:0:4:4))";
        try (Curve c = new Curve("z(t:0:168:168, h(lon:-180:180:2^16, lat:-90:90:2^16))")) {
            check(c.leaves().size() == 3 && c.leaves().get(1).name().equals("lon"), "leaves");
            check(c.size().longValueExact() == (168L << 32), "size");
        }
        try (Curve c = new Curve(small)) {
            for (long i = 0; i < 128; i++) check(c.index(c.invert(i)) == i, "round trip " + i);
            Random rng = new Random(5);
            for (int k = 0; k < 40; k++) {
                double[][] box = new double[3][];
                int[] n = {8, 4, 4};
                for (int j = 0; j < 3; j++) {
                    int a = rng.nextInt(n[j]), b = rng.nextInt(n[j]);
                    box[j] = new double[] {Math.min(a, b) + 0.5, Math.max(a, b) + 0.5};
                }
                List<IndexRange> exact = c.ranges(Collections.singletonList(box), Predicate.INTERSECTS, 0, Containment.ORDINAL);
                check(covered(exact).equals(brute(c, box)), "unbounded plan equals brute force");
                check(exact.stream().allMatch(IndexRange::contained), "ordinal containment");
                List<IndexRange> capped = c.ranges(box, 2);
                check(capped.size() <= 2 && covered(capped).containsAll(brute(c, box)), "capped plan is sound");
            }
            double[][] a = {{0.5, 2.5}, {0.5, 1.5}, {2.5, 3.5}};
            double[][] b = {{5.5, 7.5}, {2.5, 3.5}, {0.5, 0.5}};
            TreeSet<Long> union = brute(c, a);
            union.addAll(brute(c, b));
            List<double[][]> boxes = Arrays.asList(a, b);
            check(covered(c.ranges(boxes, Predicate.INTERSECTS, 0, Containment.ORDINAL)).equals(union), "several boxes");
            Matcher m = c.matcher(boxes, Predicate.INTERSECTS);
            for (long i = 0; i < 128; i++) {
                Long expect = union.ceiling(i);
                OptionalLong got = m.next(i);
                check(expect == null ? !got.isPresent() : got.isPresent() && got.getAsLong() == expect, "matcher from " + i);
            }
            c.close();
            check(m.next(0).getAsLong() == union.first(), "the matcher keeps the curve alive");
            m.close();
            try {
                m.next(0);
                throw new AssertionError("a closed matcher must refuse");
            } catch (IllegalStateException expected) {
                run++;
            }
        }
        try (Curve c = new Curve("r(w:0:4:4, xz(x:0:16:16, y:0:16:16))")) {
            long track = c.indexExtent(new double[] {1.5, 2.0, 3.0}, new double[] {1.5, 5.0, 4.0});
            double[][] box = {{1.0, 2.0}, {4.0, 6.0}, {3.5, 3.6}};
            check(c.ranges(box, 0).stream().anyMatch(r -> r.contains(track)), "extent found");
            check(c.diagnostics().stream().anyMatch(d -> d.kind().equals("BoundingRegions")), "extent diagnostic");
        }
        try (Curve c = new Curve("r(xz(x:0:16:16, y:0:16:16, z:0:16:16, t:0:16:16))")) {
            long flight = c.indexExtent(new double[] {1.0, 4.0, 0.0, 7.0}, new double[] {2.5, 5.0, 1.5, 9.0});
            double[][] during = {{2.0, 3.0}, {4.5, 4.6}, {1.0, 8.0}, {8.0, 8.1}};
            double[][] after = {{2.0, 3.0}, {4.5, 4.6}, {1.0, 8.0}, {14.0, 15.0}};
            check(c.ranges(during, 0).stream().anyMatch(r -> r.contains(flight)), "4-D extent found");
            check(c.ranges(after, 0).stream().noneMatch(r -> r.contains(flight)), "4-D extent left out");
        }
        try (Curve c = new Curve("z(t:0:8:8, gosper(4, x:0:1:400, y:0:1:400))")) {
            long i = c.index(3.5, 0.4, 0.6);
            check(c.index(c.invert(i)) == i, "tiling round trip");
            check(c.outlines(i).size() == 1 && c.outlines(i).get(0).length == 6, "a hexagon");
            double[][] box = {{3.0, 4.0}, {0.3, 0.5}, {0.5, 0.7}};
            check(c.ranges(box, 32).stream().anyMatch(r -> r.contains(i)), "tiling plan");
            throwsIllegalArgument(() -> c.outlines(-1L), "");
        }
        try (Curve c = new Curve("r(runnerup(cpu:[90,99], errors:[10,100,1000], lag:[5,50]), day:0:5:5)")) {
            double inf = Double.POSITIVE_INFINITY;
            double[][] box = {{-inf, inf}, {100, inf}, {-inf, inf}, {2, 3.5}};
            List<IndexRange> ranges = c.ranges(box, 8);
            Random rng = new Random(9);
            for (int k = 0; k < 3000; k++) {
                double[] row = {100 * rng.nextDouble(), 1 / rng.nextDouble(), 10 * rng.nextDouble(), rng.nextInt(5)};
                long i = c.index(row);
                boolean match = row[1] >= 100 && row[3] >= 2 && row[3] <= 3.5;
                check(!match || ranges.stream().anyMatch(r -> r.contains(i)), "extreme row found");
                check(match || ranges.stream().noneMatch(r -> r.contained() && r.contains(i)), "certified rows match");
            }
            long ordinary = c.index(0, 0, 0, 2);
            check(ranges.stream().noneMatch(r -> r.contains(ordinary)), "ordinary rows are not read");
        }
        // Index values printed by SFCurve itself.
        try (Curve z = new Curve("sfcurve_z(65536)"); Curve h = new Curve("sfcurve_h(16)")) {
            check(z.index(-77.0365, 38.8977) == 817991095L, "SFCurve's Z-order index");
            check(z.index(180, -90) == 12884901888L, "SFCurve's Z-order index at the corner");
            check(h.index(-77.0365, 38.8977) == 1976972476L, "SFCurve's Hilbert index");
            double[][] box = {{-77.1, -77}, {38.8, 38.9}};
            check(z.ranges(box, 20).stream().anyMatch(r -> r.contains(817991095L)), "SFCurve's Z-order found");
            check(h.ranges(box, 20).stream().anyMatch(r -> r.contains(1976972476L)), "SFCurve's Hilbert found");
        }
        throwsIllegalArgument(() -> new Curve("sfcurve_z(0)"), "cells per dimension");
        throwsIllegalArgument(() -> new Curve("runnerup(cpu:[99,90], errors:[10])"), "rising order");
        throwsIllegalArgument(() -> new Curve("q(x:0:1:4)"), "unknown curve family");
        try (Curve c = new Curve(small)) {
            throwsIllegalArgument(() -> c.index(1.0), "expected 3");
            throwsIllegalArgument(() -> c.index(100.0, 1.0, 1.0), "outside [0, 8]");
        }
        check(new IndexRange(-1L, -1L, true).contains(-1L), "unsigned contains");
        check(!new IndexRange(0, 5, true).contains(-1L), "unsigned order");
        System.out.println("CurveTest: " + run + " checks passed");
    }
}
