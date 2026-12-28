package jmh;

import java.util.concurrent.TimeUnit;
import org.openjdk.jmh.annotations.*;

/**
 * Times SFCurve with JMH, to check the times of {@code scala/Bench.scala}. One operation goes through the whole uniform
 * set: 100,000 points, or 115 boxes.
 */
@State(Scope.Benchmark)
@BenchmarkMode(Mode.AverageTime)
@OutputTimeUnit(TimeUnit.MICROSECONDS)
@Fork(1)
@Warmup(iterations = 3, time = 1)
@Measurement(iterations = 4, time = 1)
public class Jmh {
    @Param({"Z2", "HilbertCurve2D"})
    public String curve;

    @Param({"encode", "ranges"})
    public String op;

    Runnable task;

    @Setup
    public void setup() throws Exception {
        // Found by name, as Bench is compiled by another compiler.
        Class<?> bench = Class.forName("Bench");
        task = (Runnable) bench
            .getMethod("task", String.class, String.class, String.class)
            .invoke(null, "build/data", curve, op);
    }

    @Benchmark
    public void run() {
        task.run();
    }
}
