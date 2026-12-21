package org.eichelberger.sfcurve;

import java.util.Objects;

/**
 * An inclusive run of index values. Indices are unsigned 64-bit values held
 * in {@code long}s: compare them with {@link Long#compareUnsigned}.
 */
public final class IndexRange {
    private final long lower;
    private final long upper;
    private final boolean contained;

    public IndexRange(long lower, long upper, boolean contained) {
        this.lower = lower;
        this.upper = upper;
        this.contained = contained;
    }

    public long lower() { return lower; }
    public long upper() { return upper; }
    /** Whether every record in the range matches the query. */
    public boolean contained() { return contained; }

    /** Whether the range holds {@code index}, compared unsigned. */
    public boolean contains(long index) {
        return Long.compareUnsigned(lower, index) <= 0 && Long.compareUnsigned(index, upper) <= 0;
    }

    @Override public boolean equals(Object o) {
        if (!(o instanceof IndexRange)) return false;
        IndexRange r = (IndexRange) o;
        return lower == r.lower && upper == r.upper && contained == r.contained;
    }

    @Override public int hashCode() { return Objects.hash(lower, upper, contained); }

    @Override public String toString() {
        return "IndexRange(" + Long.toUnsignedString(lower) + ", " + Long.toUnsignedString(upper) + ", " + contained + ")";
    }
}
