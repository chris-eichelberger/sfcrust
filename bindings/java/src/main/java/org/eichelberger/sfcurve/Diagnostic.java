package org.eichelberger.sfcurve;

/** A note about a composition: a warning or information. */
public final class Diagnostic {
    private final String severity;
    private final String kind;
    private final String path;
    private final String message;

    Diagnostic(String severity, String kind, String path, String message) {
        this.severity = severity;
        this.kind = kind;
        this.path = path;
        this.message = message;
    }

    /** {@code "warning"} or {@code "info"}. */
    public String severity() { return severity; }
    public String kind() { return kind; }
    /** Location in the composition: {@code $} is the root. */
    public String path() { return path; }
    public String message() { return message; }

    @Override public String toString() { return severity + " " + kind + " at " + path + ": " + message; }
}
