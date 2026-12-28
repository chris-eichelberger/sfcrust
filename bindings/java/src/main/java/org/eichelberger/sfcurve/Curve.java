package org.eichelberger.sfcurve;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 * A composed space-filling curve, described in the sfcurve spec language,
 * for example {@code r(t:0:168:168, h(lon:-180:180:2^16, lat:-90:90:2^16))}.
 *
 * <p>{@code sfcurve_z(65536)} and {@code sfcurve_h(16)} give the index values of
 * LocationTech SFCurve's {@code ZCurve2D(65536)} and {@code HilbertCurve2D(16)}.
 *
 * <p>Index values are unsigned 64-bit numbers held in {@code long}s. A query
 * box is a {@code double[leaves][2]} of {@code {lo, hi}} pairs, which may be
 * infinite. Close the curve when done; matchers made from it stay valid.
 */
public final class Curve implements AutoCloseable {
    private long handle;
    private final int leaves;

    /** Parses a spec; throws {@link IllegalArgumentException} with the reason on error. */
    public Curve(String spec) {
        this.handle = Native.newCurve(spec);
        this.leaves = Native.leaves(handle);
    }

    private long live() {
        if (handle == 0) throw new IllegalStateException("the curve is closed");
        return handle;
    }

    /** The leaf dimensions, in order. */
    public List<Leaf> leaves() {
        List<Leaf> out = new ArrayList<>();
        for (String line : Native.describe(live()).split("\n")) {
            if (line.isEmpty()) continue;
            String[] f = line.split("\t");
            out.add(new Leaf(f[0], Double.parseDouble(f[1]), Double.parseDouble(f[2]), Long.parseLong(f[3])));
        }
        return out;
    }

    /** Number of index values. */
    public BigInteger size() {
        long[] s = Native.size(live());
        BigInteger hi = new BigInteger(Long.toUnsignedString(s[0]));
        return hi.shiftLeft(64).add(new BigInteger(Long.toUnsignedString(s[1])));
    }

    public long index(double... values) {
        return Native.index(live(), values);
    }

    /** Index of a record with an extent: lower and upper bounds per leaf. */
    public long indexExtent(double[] lo, double[] hi) {
        return Native.indexExtent(live(), lo, hi);
    }

    /** Center of the cell at {@code index}, one value per leaf. */
    public double[] invert(long index) {
        return Native.invert(live(), index);
    }

    /**
     * The corners of the tiles {@code index} falls in, as {@code {x, y}}
     * pairs: one polygon per tiling ({@code gosper(...)}, {@code dragon(...)}
     * and so on) in the composition.
     */
    public List<double[][]> outlines(long index) {
        List<double[][]> out = new ArrayList<>();
        for (String line : Native.outlines(live(), index).split("\n")) {
            if (line.isEmpty()) continue;
            String[] corners = line.split("\t");
            double[][] polygon = new double[corners.length][];
            for (int i = 0; i < corners.length; i++) {
                String[] xy = corners[i].split(" ");
                polygon[i] = new double[] {Double.parseDouble(xy[0]), Double.parseDouble(xy[1])};
            }
            out.add(polygon);
        }
        return out;
    }

    private double[][] flatten(List<double[][]> boxes) {
        double[] lo = new double[boxes.size() * leaves];
        double[] hi = new double[boxes.size() * leaves];
        for (int b = 0; b < boxes.size(); b++) {
            double[][] box = boxes.get(b);
            if (box.length != leaves) {
                throw new IllegalArgumentException("a box has " + box.length + " bounds; the curve has " + leaves + " leaves");
            }
            for (int j = 0; j < leaves; j++) {
                lo[b * leaves + j] = box[j][0];
                hi[b * leaves + j] = box[j][1];
            }
        }
        return new double[][] {lo, hi};
    }

    /**
     * Ranges covering every record matching any of the boxes. {@code maxRanges}
     * of zero or less plans without a cap.
     */
    public List<IndexRange> ranges(List<double[][]> boxes, Predicate predicate, long maxRanges, Containment containment) {
        double[][] f = flatten(boxes);
        long[] flat = Native.plan(live(), f[0], f[1], boxes.size(), predicate.ordinal(), maxRanges, containment.ordinal());
        List<IndexRange> out = new ArrayList<>(flat.length / 3);
        for (int i = 0; i < flat.length; i += 3) {
            out.add(new IndexRange(flat[i], flat[i + 1], flat[i + 2] != 0));
        }
        return out;
    }

    /** Ranges for one box, extents by intersection, user-space containment. */
    public List<IndexRange> ranges(double[][] box, long maxRanges) {
        return ranges(Collections.singletonList(box), Predicate.INTERSECTS, maxRanges, Containment.USER_SPACE);
    }

    /** A skip-scan matcher for any of the boxes. */
    public Matcher matcher(List<double[][]> boxes, Predicate predicate) {
        double[][] f = flatten(boxes);
        return new Matcher(Native.newMatcher(live(), f[0], f[1], boxes.size(), predicate.ordinal()));
    }

    /** The composition's warnings and notes. */
    public List<Diagnostic> diagnostics() {
        List<Diagnostic> out = new ArrayList<>();
        for (String line : Native.diagnostics(live()).split("\n")) {
            if (line.isEmpty()) continue;
            String[] f = line.split("\t", 4);
            out.add(new Diagnostic(f[0], f[1], f[2], f[3]));
        }
        return out;
    }

    @Override public void close() {
        if (handle != 0) {
            Native.freeCurve(handle);
            handle = 0;
        }
    }
}
