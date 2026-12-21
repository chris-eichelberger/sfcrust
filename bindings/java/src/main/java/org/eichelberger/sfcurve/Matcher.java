package org.eichelberger.sfcurve;

import java.util.OptionalLong;

/**
 * Skip-scan: the next index at or after a value that may hold a match. Not
 * thread-safe; it keeps its curve alive, so the curve may be closed first.
 */
public final class Matcher implements AutoCloseable {
    private long handle;
    private final long[] out = new long[1];

    Matcher(long handle) {
        this.handle = handle;
    }

    /** The next index at or after {@code from} (unsigned) that may match. */
    public OptionalLong next(long from) {
        if (handle == 0) throw new IllegalStateException("the matcher is closed");
        return Native.matcherNext(handle, from, out) ? OptionalLong.of(out[0]) : OptionalLong.empty();
    }

    /** Whether a record at {@code index} may match. */
    public boolean mayMatch(long index) {
        OptionalLong n = next(index);
        return n.isPresent() && n.getAsLong() == index;
    }

    @Override public void close() {
        if (handle != 0) {
            Native.freeMatcher(handle);
            handle = 0;
        }
    }
}
