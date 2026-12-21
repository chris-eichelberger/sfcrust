package org.eichelberger.sfcurve;

/** How records with extents must relate to a query box. */
public enum Predicate {
    /** The record shares at least one cell with the box. */
    INTERSECTS,
    /** The record lies inside the box. */
    WITHIN
}
