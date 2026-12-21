package org.eichelberger.sfcurve;

/** A leaf dimension of a curve. */
public final class Leaf {
    private final String name;
    private final double min;
    private final double max;
    private final long cells;

    Leaf(String name, double min, double max, long cells) {
        this.name = name;
        this.min = min;
        this.max = max;
        this.cells = cells;
    }

    public String name() { return name; }
    public double min() { return min; }
    public double max() { return max; }
    public long cells() { return cells; }

    @Override public String toString() { return name + "[" + min + ", " + max + "] x " + cells; }
}
