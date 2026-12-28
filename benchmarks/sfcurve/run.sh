#!/bin/bash
# Compares this crate with LocationTech SFCurve. README.md has the details.
#
#   ./run.sh setup              gets SFCurve and its libraries, and builds both sides
#   ./run.sh check [threads]    looks for records that plans miss
#   ./run.sh time [first last]  times rounds 1 to 3, or others. Round 1 also counts ranges, for the tables.
#   ./run.sh java               times calls from Java to this crate, five times
#   ./run.sh jmh                times SFCurve with JMH, to check the times from "time"
#
# Everything it makes goes into build/. With CORES=2-4, the timed programs stay on those cores.
set -euo pipefail
cd "$(dirname "$0")"

commit=8d993bb810ca0470141cfbfe673cb610adc3c2c1 # the latest of SFCurve on 28 December 2026
repository=${SFCURVE_REPOSITORY:-https://github.com/locationtech/sfcurve.git}
maven=${MAVEN_REPOSITORY:-https://repo1.maven.org/maven2}
build=$PWD/build
pin=${CORES:+taskset -c $CORES}

# fetch <folder in build> <path of a jar on Maven Central> <its SHA-256>
fetch() {
  local file=$build/$1/${2##*/}
  mkdir -p "$build/$1"
  if [ ! -f "$file" ]; then
    curl -fsSL "$maven/$2" -o "$file.part"
    mv "$file.part" "$file"
  fi
  echo "$3  $file" | sha256sum --check --quiet
}

# All jars in a folder of build, for a class path.
jars() { printf '%s:' "$build/$1"/*.jar; }

# scala_compile <folder in build/classes> <class path> <files>
scala_compile() {
  local classes=$build/classes/$1 path=$2
  shift 2
  mkdir -p "$classes"
  java -cp "$(jars scalac)$(jars lib)" scala.tools.nsc.Main -nowarn -cp "$path" -d "$classes" "$@"
}

# The class path of the Scala programs here.
programs() { echo "$build/classes/programs:$build/classes/sfcurve:$(jars lib)"; }

setup() {
  # What SFCurve needs, with the versions that its build asks for, and the Scala compiler.
  fetch lib org/scala-lang/scala-library/2.13.8/scala-library-2.13.8.jar \
    a0882b82514190c2bac7d1a459872a75f005fc0f3e88b2bc0390367146e35db7
  fetch lib com/google/uzaygezen/uzaygezen-core/0.2/uzaygezen-core-0.2.jar \
    29aabe951d220f03b3789332f9f455ca2eba953c91ecef8aa06f76f458cedc4e
  fetch lib com/google/guava/guava/14.0-rc1/guava-14.0-rc1.jar \
    650bc0babffc9e92a6ed040d4b797fce2d6c2a41a89991c7f172f33fe3d733e2
  fetch lib org/apache/commons/commons-lang3/3.1/commons-lang3-3.1.jar \
    131f0519a8e4602e47cf024bfd7e0834bcf5592a7207f9a2fdb711d4f5afc166
  fetch lib log4j/log4j/1.2.17/log4j-1.2.17.jar \
    1d31696445697720527091754369082a6651bd49781b6005deb94e56753406f9
  fetch scalac org/scala-lang/scala-compiler/2.13.8/scala-compiler-2.13.8.jar \
    b248cb6f390ee8bceb912af3da471146fdf003702a173d750f986b1d4a3362e6
  fetch scalac org/scala-lang/scala-reflect/2.13.8/scala-reflect-2.13.8.jar \
    fdfbcc92e87f424578b303bcb47e0f55fee990c4b6da0006c9e75879d1e442e4

  [ -d "$build/source" ] || git clone -q "$repository" "$build/source"
  git -C "$build/source" checkout -q "$commit"
  scala_compile sfcurve "$(jars lib)" $(find build/source/{api,zorder,hilbert}/src/main -name '*.scala')

  # SFCurve's Hilbert curve once more, with the fix, as corrected.HilbertCurve2D.
  mkdir -p "$build/corrected"
  local hilbert=hilbert/src/main/scala/org/locationtech/sfcurve/hilbert/HilbertCurve2D.scala
  patch --silent --output=- "$build/source/$hilbert" hilbert-fix.patch |
    sed 's/^package .*/package corrected/' > "$build/corrected/HilbertCurve2D.scala"
  scala_compile programs "$(programs)" scala/*.scala "$build/corrected/HilbertCurve2D.scala"

  cargo build --release --manifest-path rust/Cargo.toml --target-dir "$build/target"
  mkdir -p "$build/data"
  "$build/target/release/data" "$build/data"
}

check() {
  mkdir -p "$build/results"
  "$build/target/release/check" "$build/data" "$@" > "$build/results/check-sfcrust.tsv"
  java -cp "$(programs)" Check "$build/data" "$@" > "$build/results/check-sfcurve.tsv"
}

# One program at a time. This crate goes first in odd rounds, and SFCurve in even ones.
time_rounds() {
  local round curve library order
  mkdir -p "$build/results/run1"
  for round in $(seq "${1:-1}" "${2:-${1:-3}}"); do
    for curve in Z2 Z3 ZCurve2D HilbertCurve2D; do
      order="sfcrust sfcurve"
      ((round % 2)) || order="sfcurve sfcrust"
      for library in $order; do
        echo "Round $round: $curve, $library"
        case $library in
          sfcrust) $pin "$build/target/release/bench" "$build/data" $curve "$round" ;;
          sfcurve) $pin java -Xms4g -Xmx4g -cp "$(programs)" Bench "$build/data" $curve "$round" ;;
        esac > "$build/results/run1/$library-$curve-$round.tsv"
      done
    done
  done
  "$build/target/release/seeks" "$build/data" > "$build/results/seeks.tsv"
}

java_calls() {
  mkdir -p "$build/results"
  # This build writes a Cargo.lock at the top of the repository. If there was none, remove it again.
  local lock=../../Cargo.lock had_lock=
  [ ! -f $lock ] || had_lock=yes
  cargo build --release -p sfcurve-ffi --manifest-path ../../Cargo.toml --target-dir "$build/target"
  [ "$had_lock" ] || rm $lock
  javac -d "$build/classes/calls" $(find ../../bindings/java/src/main -name '*.java') java/Calls.java
  for _ in 1 2 3 4 5; do
    $pin java -Djava.library.path="$build/target/release" -cp "$build/classes/calls" Calls
  done | tee "$build/results/java-calls.tsv"
}

jmh() {
  fetch jmh org/openjdk/jmh/jmh-core/1.37/jmh-core-1.37.jar \
    dc0eaf2bbf0036a70b60798c785d6e03a9daf06b68b8edb0f1ba9eb3421baeb3
  fetch jmh org/openjdk/jmh/jmh-generator-annprocess/1.37/jmh-generator-annprocess-1.37.jar \
    6a5604b5b804e0daca1145df1077609321687734a8b49387e49f10557c186c77
  fetch jmh net/sf/jopt-simple/jopt-simple/5.0.4/jopt-simple-5.0.4.jar \
    df26cc58f235f477db07f753ba5a3ab243ebe5789d9f89ecf68dd62ea9a66c28
  fetch jmh org/apache/commons/commons-math3/3.6.1/commons-math3-3.6.1.jar \
    1e56d7b058d28b65abd256b8458e3885b674c1d588fa43cd7d1cbb9c7ef2b308
  mkdir -p "$build/results"
  javac -processorpath "$(jars jmh)" -cp "$(jars jmh)" -d "$build/classes/jmh" java/Jmh.java
  $pin java -cp "$build/classes/jmh:$(jars jmh)$(programs)" org.openjdk.jmh.Main -jvmArgs "-Xms4g -Xmx4g" |
    tee "$build/results/jmh.txt"
}

case ${1:-} in
  setup) setup ;;
  check) check "${@:2}" ;;
  time) time_rounds "${@:2}" ;;
  java) java_calls ;;
  jmh) jmh ;;
  *) sed -n '2,/^set/s/^# \{0,1\}//p' run.sh ;;
esac
