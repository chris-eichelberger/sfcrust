import java.nio.{ByteBuffer, ByteOrder}
import java.nio.file.{Files, Paths}
import java.util.concurrent.{Callable, Executors}

import org.locationtech.sfcurve._
import org.locationtech.sfcurve.hilbert.HilbertCurve2D
import org.locationtech.sfcurve.zorder._

/** A curve to test. A point is a longitude, a latitude and a time. A box is the lowest and highest of each. */
trait Tested {
  /** Whether a record is in a box if its cell is. Raw curves know only cells. */
  def byCell: Boolean
  def cell(p: Array[Double]): Array[Long]
  def index(p: Array[Double]): Long
  /** Whether an index leads back to the cell of its point. */
  def decodes(index: Long, p: Array[Double]): Boolean
  def ranges(q: Array[Double]): Seq[IndexRange]
}

/** `Z2` or `Z3`. */
class Raw(dims: Int, bits: Int, limit: Option[Int], levels: Option[Int]) extends Tested {
  val byCell = true

  def cell(p: Array[Double]) = {
    val n = (1L << bits).toDouble
    def ordinal(u: Double) = math.min(math.max((u * n).toLong, 0L), (1L << bits) - 1)
    Array(ordinal((p(0) + 180.0) / 360.0), ordinal((p(1) + 90.0) / 180.0), if (dims == 3) ordinal(p(2)) else 0L)
  }

  private def index(k: Array[Long]): Long =
    if (dims == 3) Z3(k(0).toInt, k(1).toInt, k(2).toInt).z else Z2(k(0).toInt, k(1).toInt).z

  def index(p: Array[Double]): Long = index(cell(p))

  def decodes(index: Long, p: Array[Double]) = {
    val k = cell(p).map(_.toInt)
    if (dims == 3) new Z3(index).decode == ((k(0), k(1), k(2))) else new Z2(index).decode == ((k(0), k(1)))
  }

  def ranges(q: Array[Double]) = {
    val box = ZRange(index(cell(Array(q(0), q(2), q(4)))), index(cell(Array(q(1), q(3), q(5)))))
    val curve: ZN = if (dims == 3) Z3 else Z2
    curve.zranges(Array(box), 64, limit, levels)
  }
}

/** A curve over longitude and latitude. */
class LonLat(curve: SpaceFillingCurve2D, toCell: (Double, Double) => (Long, Long), hints: Option[RangeComputeHints])
    extends Tested {
  val byCell = false
  def cell(p: Array[Double]) = { val (x, y) = toCell(p(0), p(1)); Array(x, y, 0L) }
  def index(p: Array[Double]) = curve.toIndex(p(0), p(1))

  /** The Hilbert curve decodes to the lower corner of a cell, which rounding can put in the cell before. */
  def decodes(index: Long, p: Array[Double]) = {
    val (x, y) = curve.toPoint(index)
    val (a, b) = (cell(p), cell(Array(x, y, 0.0)))
    math.abs(a(0) - b(0)) <= 1 && math.abs(a(1) - b(1)) <= 1
  }

  def ranges(q: Array[Double]) = curve.toRanges(q(0), q(2), q(1), q(3), hints)
}

/** Looks for records that SFCurve's plans miss: `Check <data folder> [threads]`.
  *
  * The twin of `rust/src/bin/check.rs`, which describes the output. `HilbertCurve2D corrected` is the copy that
  * `run.sh` makes with `hilbert-fix.patch`.
  */
object Check {
  val Large = Seq("uniform", "cities", "gps_tracks", "roads", "sensor_grid", "bursts")
  val Small = Seq("all16x16", "all8x8x8", "edges_aligned", "edges_random")
  val Header = Seq("library", "curve", "set", "setting", "boxes", "errors", "boxes_with_misses", "matches", "missed",
    "missed_at_end", "missed_inside", "contained_outside", "contained_outside_cells", "unordered", "over_limit",
    "most_ranges", "read", "wrong_cells", "digest", "message")

  /** Reads rows of `k` numbers. */
  def read(file: String, k: Int): Array[Array[Double]] = {
    val bytes = ByteBuffer.wrap(Files.readAllBytes(Paths.get(file)))
    val numbers = bytes.order(ByteOrder.LITTLE_ENDIAN).asDoubleBuffer()
    Array.fill(numbers.remaining / k)(Array.fill(k)(numbers.get()))
  }

  /** How many of the sorted numbers are below `x`, or up to it if `orEqual`. */
  def bound(sorted: Array[Long], x: Long, orEqual: Boolean) = {
    var (low, high) = (0, sorted.length)
    while (low < high) {
      val middle = (low + high) >>> 1
      if (sorted(middle) < x || (orEqual && sorted(middle) == x)) low = middle + 1 else high = middle
    }
    low
  }

  /** A curve with the resolution used for the large or the small sets. */
  def curve(name: String, large: Boolean, limit: Option[Int], levels: Option[Int]): Tested = {
    val bits = if (large) 16 else 4
    // Only the ranges of the corrected copy differ, so both curves use the cells of the original.
    def hilbert(curve: SpaceFillingCurve2D) = {
      val cells = new HilbertCurve2D(bits)
      new LonLat(curve, (x, y) => (cells.getNormalizedLongitude(x), cells.getNormalizedLatitude(y)), None)
    }
    name match {
      case "Z2" => new Raw(2, if (large) 31 else 4, limit, levels)
      case "Z3" => new Raw(3, if (large) 21 else 3, limit, levels)
      case "ZCurve2D" =>
        val z = new ZCurve2D(1 << bits)
        new LonLat(z, (x, y) => (z.mapToCol(x).toLong, z.mapToRow(y).toLong), levels.flatMap(ZCurve2D.hints(_)))
      case "HilbertCurve2D" => hilbert(new HilbertCurve2D(bits))
      case _ => hilbert(new corrected.HilbertCurve2D(bits))
    }
  }

  /** Plans all boxes and returns the columns after the setting. */
  def check(curve: Tested, points: Array[Array[Double]], boxes: Array[Array[Double]], limit: Option[Int],
      control: Boolean): Seq[Any] = {
    val unsorted = points.map(curve.index)
    val digest = unsorted.foldLeft(0xcbf29ce484222325L)((d, index) => (d ^ index) * 0x100000001b3L)
    val wrongCells = points.indices.count(i => !curve.decodes(unsorted(i), points(i)))
    val order = points.indices.sortBy(unsorted(_)).toArray
    val (indexes, records) = (order.map(unsorted(_)), order.map(points(_)))
    val cells = records.map(curve.cell)

    var (errors, message) = (0, "")
    var boxesWithMisses, missedAtEnd, missedInside, containedOutside, containedOutsideCells = 0
    var unordered, overLimit, mostRanges = 0
    var matches, missed, read = 0L
    for (q <- boxes) {
      val (a, b) = (curve.cell(Array(q(0), q(2), q(4))), curve.cell(Array(q(1), q(3), q(5))))
      def inCells(i: Int) =
        (0 until 3).forall(j => math.min(a(j), b(j)) <= cells(i)(j) && cells(i)(j) <= math.max(a(j), b(j)))
      def inBox(i: Int) = {
        val p = records(i)
        if (curve.byCell) inCells(i) else q(0) <= p(0) && p(0) <= q(1) && q(2) <= p(1) && p(1) <= q(3)
      }
      val plan =
        try Some(curve.ranges(q).toArray)
        catch { case e: Exception => errors += 1; message = e.toString; None }
      for (all <- plan) {
        val planned = if (control) all.dropRight(1) else all
        mostRanges = math.max(mostRanges, planned.length)
        if (limit.exists(planned.length > _)) overLimit += 1
        if ((1 until planned.length).exists(i => planned(i).lower <= planned(i - 1).upper)) unordered += 1
        val ranges = planned.sortBy(_.lower)
        val starts = ranges.map(_.lower)

        val before = missed
        for (i <- records.indices if inBox(i)) {
          matches += 1
          val last = bound(starts, indexes(i), true) - 1
          if (last < 0 || ranges(last).upper < indexes(i)) {
            val p = records(i)
            missed += 1
            if (cells(i)(0) == b(0) || cells(i)(1) == b(1)) missedAtEnd += 1
            if (q(0) < p(0) && p(0) < q(1) && q(2) < p(1) && p(1) < q(3)) missedInside += 1
          }
        }
        if (missed > before) boxesWithMisses += 1
        for (range <- ranges) {
          val (first, end) = (bound(indexes, range.lower, false), bound(indexes, range.upper, true))
          read += end - first
          if (range.contained) for (i <- first until end if !inBox(i)) {
            containedOutside += 1
            if (!inCells(i)) containedOutsideCells += 1
          }
        }
      }
    }
    Seq(boxes.length, errors, boxesWithMisses, matches, missed, missedAtEnd, missedInside, containedOutside,
      containedOutsideCells, unordered, overLimit, mostRanges, read, wrongCells, f"$digest%016x", message)
  }

  def main(args: Array[String]): Unit = {
    val threads = if (args.length > 1) args(1).toInt else Runtime.getRuntime.availableProcessors
    val limits = Seq(16, 64, 256, 1024).map(m => (s"max=$m", Some(m), Some(32)))
    val jobs = for {
      set <- Large ++ Small
      large = Large.contains(set)
      name <- Seq("Z2", "Z3", "ZCurve2D", "HilbertCurve2D", "HilbertCurve2D corrected")
      if large || (set == "all8x8x8") == (name == "Z3")
      control = if (set == "cities") Seq("CONTROL") else Nil
      (setting, limit, levels) <- name match {
        // On raw curves, a large box has billions of cells on its border: too many to plan it exactly.
        case "Z2" | "Z3" =>
          Seq(("default", None, Some(7))) ++ limits ++ (if (large) Nil else Seq(("unbounded", None, Some(32)))) ++
            control.map((_, Some(256), Some(32)))
        case "ZCurve2D" => Seq(("default", None, None), ("recurse=32", None, Some(32))) ++ control.map((_, None, None))
        case _ => Seq(("default", None, None)) ++ control.map((_, None, None))
      }
    } yield () => {
      val (points, boxes) = (read(s"${args(0)}/$set.pts", 3), read(s"${args(0)}/$set.qry", 7))
      val counts = check(curve(name, large, limit, levels), points, boxes, limit, setting == "CONTROL")
      (Seq("sfcurve", name, set, setting) ++ counts).mkString("\t")
    }
    val pool = Executors.newFixedThreadPool(threads)
    val lines = jobs.map(job => pool.submit(new Callable[String] { def call() = job() }))
    println(Header.mkString("\t"))
    try lines.map(_.get).sorted.foreach(println) finally pool.shutdownNow()
  }
}
