import org.locationtech.sfcurve._
import org.locationtech.sfcurve.hilbert.HilbertCurve2D
import org.locationtech.sfcurve.zorder._

/** Times one curve of SFCurve: `Bench <data folder> <curve> <round>`.
  *
  * The twin of `rust/src/bin/bench.rs`, with the same inputs, loops and output. The comment there describes the output.
  * Only the warm-ups are longer here, for the JVM.
  */
object Bench {
  val Sets = Seq("uniform", "cities", "gps_tracks", "roads", "sensor_grid", "bursts")

  /** The cell of a point on a raw curve. For boxes on raw curves, this is part of the time on both sides. */
  def cell(point: Array[Double], bits: Int): Array[Int] = {
    val n = (1L << bits).toDouble
    def ordinal(u: Double) = math.min(math.max((u * n).toLong, 0L), (1L << bits) - 1).toInt
    Array(ordinal((point(0) + 180.0) / 360.0), ordinal((point(1) + 90.0) / 180.0), ordinal(point(2)))
  }

  def median(v: Array[Double]) = { java.util.Arrays.sort(v); v(v.length / 2) }

  class Data(folder: String, name: String, bits: Int) {
    val points = Check.read(s"$folder/$name.pts", 3)
    val cells = points.map(cell(_, bits))
    val n = points.length
    /** The ends of each box: longitude, latitude and time. The seventh number is the kind of box. */
    val boxes = { val all = Check.read(s"$folder/$name.qry", 7); all.indices.by(4).map(all(_)).toArray }
    var indexes = new Array[Long](n)
    val out = new Array[Long](n)
    val decoded = new Array[Double](n)
  }

  /** Results go here, so that the JVM can't skip the work. */
  @volatile var sink: Any = _

  val z = new ZCurve2D(65536)
  val original = new HilbertCurve2D(16)
  val fixed = new corrected.HilbertCurve2D(16)

  def encode(curve: String, data: Data): Unit = {
    var i = 0
    val out = data.out
    val n = data.n
    curve match {
      case "Z2" => while (i < n) { val k = data.cells(i); out(i) = Z2(k(0), k(1)).z; i += 1 }
      case "Z3" => while (i < n) { val k = data.cells(i); out(i) = Z3(k(0), k(1), k(2)).z; i += 1 }
      case "ZCurve2D" => while (i < n) { val p = data.points(i); out(i) = z.toIndex(p(0), p(1)); i += 1 }
      case _ => while (i < n) { val p = data.points(i); out(i) = fixed.toIndex(p(0), p(1)); i += 1 }
    }
    sink = out
  }

  def decode(curve: String, data: Data): Unit = {
    var i = 0
    val indexes = data.indexes
    val n = data.n
    curve match {
      case "Z2" => while (i < n) { val d = new Z2(indexes(i)); data.out(i) = d.d0.toLong + d.d1; i += 1 }
      case "Z3" => while (i < n) { val d = new Z3(indexes(i)); data.out(i) = d.d0.toLong + d.d1 + d.d2; i += 1 }
      case "ZCurve2D" => while (i < n) { val p = z.toPoint(indexes(i)); data.decoded(i) = p._1 + p._2; i += 1 }
      case _ => while (i < n) { val p = fixed.toPoint(indexes(i)); data.decoded(i) = p._1 + p._2; i += 1 }
    }
    sink = data.out
  }

  /** Plans a box. Without settings, SFCurve stops after 7 levels. With a limit, it may go as deep as it likes. */
  def ranges(curve: String, setting: String): Array[Double] => Seq[IndexRange] = {
    val limit = if (setting.startsWith("max=")) Some(setting.drop(4).toInt) else None
    val levels = if (setting == "default") Some(7) else Some(32)
    curve match {
      case "Z2" => q => {
        val (a, b) = (cell(Array(q(0), q(2), q(4)), 31), cell(Array(q(1), q(3), q(5)), 31))
        Z2.zranges(Array(ZRange(Z2(a(0), a(1)), Z2(b(0), b(1)))), 64, limit, levels)
      }
      case "Z3" => q => {
        val (a, b) = (cell(Array(q(0), q(2), q(4)), 21), cell(Array(q(1), q(3), q(5)), 21))
        Z3.zranges(Array(ZRange(Z3(a(0), a(1), a(2)), Z3(b(0), b(1), b(2)))), 64, limit, levels)
      }
      case "ZCurve2D" =>
        val hints = if (setting == "exact") ZCurve2D.hints(32) else None
        q => z.toRanges(q(0), q(2), q(1), q(3), hints)
      case _ =>
        val hilbert: SpaceFillingCurve2D = if (setting.startsWith("exact")) fixed else original
        // The original fails for boxes that are one cell wide or high.
        q => try hilbert.toRanges(q(0), q(2), q(1), q(3)) catch { case _: IllegalArgumentException => null }
    }
  }

  /** The same work for `java/Jmh.java`. */
  def task(folder: String, curve: String, operation: String): Runnable = {
    val data = new Data(folder, "uniform", 31)
    val plan = ranges(curve, if (curve == "Z2") "max=256" else "exact")
    if (operation == "encode") () => encode(curve, data)
    else () => { var i = 0; while (i < data.boxes.length) { sink = plan(data.boxes(i)); i += 1 } }
  }

  def settings(curve: String) = curve match {
    case "Z2" | "Z3" => Seq("default", "max=16", "max=64", "max=256", "max=1024")
    case "ZCurve2D" => Seq("default", "exact")
    case _ => Seq("exact", "INCORRECT original")
  }

  def main(args: Array[String]): Unit = {
    val Array(folder, curve, round) = args
    val bits = if (curve == "Z3") 21 else 31
    val sets = Sets.map(s => new Data(folder, s, bits)).toArray
    val lines = new StringBuilder
    def ms(start: Long) = (System.nanoTime - start) / 1000000

    // Points: one and a half seconds to warm up, then the median of 7 passes over each set.
    def time(operation: String, pass: Data => Unit) = {
      val start = System.nanoTime
      var i = 0
      while (ms(start) < 1500) { pass(sets(i % 6)); i += 1 }
      for ((data, name) <- sets.zip(Sets)) {
        val times = Array.fill(7) { val t = System.nanoTime; pass(data); (System.nanoTime - t).toDouble / data.n }
        lines ++= f"P\t$round\tsfcurve\t$curve\t$name\t$operation\t${median(times)}%.4f\n"
      }
    }
    time("encode", encode(curve, _))
    for (data <- sets) { encode(curve, data); data.indexes = data.out.clone }
    time("decode", decode(curve, _))

    // Plans. The order of the settings changes with each round.
    val all = settings(curve)
    val first = (round.toInt - 1) % all.length
    for (setting <- all.drop(first) ++ all.take(first)) {
      val plan = ranges(curve, setting)
      val boxes = sets.flatMap(_.boxes)
      val start = System.nanoTime
      var warm = 0
      while (ms(start) < 2500) { sink = plan(boxes((warm * 7L % boxes.length).toInt)); warm += 1 }
      for ((data, name) <- sets.zip(Sets)) {
        val times = Array.fill(data.boxes.length)(new scala.collection.mutable.ArrayBuffer[Double])
        val start = System.nanoTime
        var pass = 0
        while (pass < (if (round.toInt > 1) 2 else 3) || (pass < 50 && ms(start) < 200)) {
          var i = 0
          while (i < data.boxes.length) {
            val q = data.boxes(i)
            val t = System.nanoTime
            val ranges = plan(q)
            val elapsed = System.nanoTime - t
            sink = ranges
            times(i) += elapsed.toDouble
            i += 1
          }
          pass += 1
        }
        val sorted = data.indexes.clone
        if (round == "1") java.util.Arrays.sort(sorted)
        for (i <- data.boxes.indices) {
          val q = data.boxes(i)
          val ranges = plan(q)
          val time = if (ranges == null) "ERR" else median(times(i).toArray).toString
          val counts = if (round == "1" && ranges != null) {
            val read = ranges.iterator
              .map(r => (Check.bound(sorted, r.upper, true) - Check.bound(sorted, r.lower, false)).toLong)
              .sum
            val (a, b) = (cell(Array(q(0), q(2), q(4)), bits), cell(Array(q(1), q(3), q(5)), bits))
            val byCell = curve.length == 2
            val dims = if (curve == "Z3") 3 else 2
            val matched = data.points.indices.count(j =>
              if (byCell) (0 until dims).forall(d => a(d) <= data.cells(j)(d) && data.cells(j)(d) <= b(d))
              else { val p = data.points(j); q(0) <= p(0) && p(0) <= q(1) && q(2) <= p(1) && p(1) <= q(3) })
            s"${ranges.length}\t$read\t$matched"
          } else "\t\t"
          lines ++= s"R\t$round\tsfcurve\t$curve\t$name\t$setting\t$i\t$time\t$counts\n"
        }
      }
    }
    print(lines)
  }
}
