import java.util.Arrays;
import java.util.Random;
import org.eichelberger.sfcurve.Curve;

/**
 * Times calls from Java to this crate's native library. It prints each curve, and the nanoseconds for one call to index
 * a point and one to invert an index. {@code -Djava.library.path} says where the library is.
 */
public class Calls {
    static double sink;

    public static void main(String[] args) {
        String lon = "lon:-180:180:2^16", lat = "lat:-90:90:2^16";
        String[][] curves = {
            {"Z(lon, lat)", "z(" + lon + ", " + lat + ")"},
            {"H(lon, lat)", "h(" + lon + ", " + lat + ")"},
        };
        for (String[] named : curves) {
            try (Curve curve = new Curve(named[1])) {
                Random random = new Random(7);
                int n = 4000;
                double[][] points = new double[n][];
                long[] indexes = new long[n];
                for (int i = 0; i < n; i++) {
                    points[i] = new double[] {random.nextDouble() * 360 - 180, random.nextDouble() * 180 - 90};
                    indexes[i] = curve.index(points[i]);
                }
                // 100 passes to warm up, then the median of 60.
                double[] index = new double[60], invert = new double[60];
                for (int pass = 0; pass < 160; pass++) {
                    long start = System.nanoTime();
                    long all = 0;
                    for (double[] point : points) all ^= curve.index(point);
                    double indexTime = (System.nanoTime() - start) / (double) n;
                    start = System.nanoTime();
                    double sum = 0;
                    for (long i : indexes) sum += curve.invert(i)[0];
                    double invertTime = (System.nanoTime() - start) / (double) n;
                    sink += all + sum;
                    if (pass >= 100) {
                        index[pass - 100] = indexTime;
                        invert[pass - 100] = invertTime;
                    }
                }
                Arrays.sort(index);
                Arrays.sort(invert);
                System.out.printf("%s\t%.0f\t%.0f%n", named[0], index[30], invert[30]);
            }
        }
    }
}
