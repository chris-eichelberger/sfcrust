package org.eichelberger.sfcurve;

/**
 * The JNI entry points of the {@code sfcurve_ffi} library. Loaded from the
 * path in the {@code sfcurve.library} system property if set, otherwise from
 * {@code java.library.path}.
 */
final class Native {
    static {
        String path = System.getProperty("sfcurve.library");
        if (path != null) {
            System.load(path);
        } else {
            System.loadLibrary("sfcurve_ffi");
        }
    }

    private Native() {}

    static native long newCurve(String spec);
    static native void freeCurve(long curve);
    static native int leaves(long curve);
    static native long[] size(long curve);
    static native long index(long curve, double[] values);
    static native long indexExtent(long curve, double[] lo, double[] hi);
    static native double[] invert(long curve, long index);
    static native long[] plan(long curve, double[] lo, double[] hi, int boxes, int predicate, long maxRanges, int containment);
    static native long newMatcher(long curve, double[] lo, double[] hi, int boxes, int predicate);
    static native boolean matcherNext(long matcher, long from, long[] out);
    static native void freeMatcher(long matcher);
    static native String diagnostics(long curve);
    static native String describe(long curve);
    static native String outlines(long curve, long index);
}
