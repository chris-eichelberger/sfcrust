package org.eichelberger.sfcurve;

/** What a range flagged contained promises. */
public enum Containment {
    /** Every record in the range lies inside the user-space query: safe to skip filtering. */
    USER_SPACE,
    /** Every cell's ordinal lies inside the query's ordinal box, as in SFCurve. */
    ORDINAL
}
