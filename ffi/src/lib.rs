//! Language bindings for `sfcurve`: a C ABI ([`capi`]) and JNI exports
//! ([`jni`]) over one safe core. Compositions cross the boundary as text in
//! the [`spec`] language; everything else is numbers and flat arrays.
//!
//! Unsafe code lives only here, at the boundary; the `sfcurve` crate itself
//! forbids it.

pub mod capi;
pub mod jni;
pub mod spec;

use std::sync::Arc;

use sfcurve::compose::{ComposedCurve, Severity};
use sfcurve::{Containment, IndexRange, Matcher, Predicate, RangeComputeHints};

/// A curve shared between its handle and any matchers over it.
pub struct Curve {
    inner: Arc<ComposedCurve>,
}

/// A skip-scan matcher that keeps its curve alive.
pub struct CurveMatcher {
    // Declared first, so dropped before the curve it borrows.
    matcher: Matcher<'static>,
    _curve: Arc<ComposedCurve>,
}

/// Plans and matchers take the query as flat arrays: `boxes` boxes of
/// `leaves` bounds each, box after box.
pub struct Query<'a> {
    pub lo: &'a [f64],
    pub hi: &'a [f64],
    pub leaves: usize,
    pub boxes: usize,
}

fn predicate(code: i32) -> Result<Predicate, String> {
    match code {
        0 => Ok(Predicate::Intersects),
        1 => Ok(Predicate::Within),
        other => Err(format!("unknown predicate {other}: use 0 (intersects) or 1 (within)")),
    }
}

fn containment(code: i32) -> Result<Containment, String> {
    match code {
        0 => Ok(Containment::UserSpace),
        1 => Ok(Containment::Ordinal),
        other => Err(format!("unknown containment {other}: use 0 (user space) or 1 (ordinal)")),
    }
}

impl Curve {
    /// Parses a spec.
    pub fn new(spec: &str) -> Result<Self, String> {
        Ok(Self { inner: Arc::new(spec::parse(spec)?) })
    }

    pub fn curve(&self) -> &ComposedCurve {
        &self.inner
    }

    pub fn leaves(&self) -> usize {
        self.inner.leaf_count()
    }

    pub fn size(&self) -> u128 {
        self.inner.size()
    }

    pub fn index(&self, values: &[f64]) -> Result<u64, String> {
        self.inner.index(values).map_err(|e| e.to_string())
    }

    pub fn index_extent(&self, lo: &[f64], hi: &[f64]) -> Result<u64, String> {
        if lo.len() != hi.len() {
            return Err(format!("{} lower bounds but {} upper bounds", lo.len(), hi.len()));
        }
        let extent: Vec<(f64, f64)> = lo.iter().copied().zip(hi.iter().copied()).collect();
        self.inner.index_extent(&extent).map_err(|e| e.to_string())
    }

    pub fn invert(&self, index: u64) -> Result<Vec<f64>, String> {
        self.inner.invert(index).map_err(|e| e.to_string())
    }

    fn boxes(&self, q: &Query) -> Result<Vec<Vec<(f64, f64)>>, String> {
        if q.leaves != self.leaves() {
            return Err(format!("the curve has {} leaves; the query gives {}", self.leaves(), q.leaves));
        }
        let n = q.leaves * q.boxes;
        if q.boxes == 0 || q.lo.len() != n || q.hi.len() != n {
            return Err(format!("expected {} boxes of {} bounds", q.boxes.max(1), q.leaves));
        }
        Ok((0..q.boxes)
            .map(|b| (0..q.leaves).map(|j| (q.lo[b * q.leaves + j], q.hi[b * q.leaves + j])).collect())
            .collect())
    }

    /// Ranges for the query's boxes. `max_ranges <= 0` means no cap.
    pub fn plan(&self, q: &Query, pred: i32, max_ranges: i64, contain: i32) -> Result<Vec<IndexRange>, String> {
        let boxes = self.boxes(q)?;
        let mut hints = RangeComputeHints::default().with_containment(containment(contain)?);
        hints = match max_ranges {
            m if m <= 0 => RangeComputeHints::unbounded().with_containment(hints.containment),
            m => hints.with_max_ranges(m as usize),
        };
        let plan = self.inner.plan_many(&boxes, predicate(pred)?, Some(&hints)).map_err(|e| e.to_string())?;
        Ok(plan.ranges)
    }

    /// A matcher for the query's boxes.
    pub fn matcher(&self, q: &Query, pred: i32) -> Result<CurveMatcher, String> {
        let boxes = self.boxes(q)?;
        let pred = predicate(pred)?;
        // The matcher borrows the curve on the heap behind the Arc, whose
        // address is stable; the Arc travels with it and outlives it.
        let curve: &'static ComposedCurve = unsafe { &*Arc::as_ptr(&self.inner) };
        let matcher = curve.matcher_many(&boxes, pred).map_err(|e| e.to_string())?;
        Ok(CurveMatcher { matcher, _curve: Arc::clone(&self.inner) })
    }

    /// One line per diagnostic: severity, kind, path and message, tab-separated.
    pub fn diagnostics(&self) -> String {
        self.inner
            .diagnostics()
            .iter()
            .map(|d| {
                let severity = if d.severity == Severity::Warning { "warning" } else { "info" };
                format!("{severity}\t{:?}\t{}\t{}\n", d.kind, d.path, d.message)
            })
            .collect()
    }

    /// The corners of the tiles that `index` falls in: one line per tiling in
    /// the composition, as `x y` pairs separated by tabs.
    pub fn outlines(&self, index: u64) -> Result<String, String> {
        let polygons = self.inner.outlines(index).map_err(|e| e.to_string())?;
        let line = |p: &Vec<(f64, f64)>| p.iter().map(|(x, y)| format!("{x} {y}")).collect::<Vec<_>>().join("\t") + "\n";
        Ok(polygons.iter().map(line).collect())
    }

    /// One line per leaf: name, min, max and cells, tab-separated.
    pub fn describe(&self) -> String {
        self.inner
            .leaves()
            .iter()
            .map(|d| format!("{}\t{}\t{}\t{}\n", d.name(), d.min(), d.max(), d.cells()))
            .collect()
    }
}

impl CurveMatcher {
    /// The next index at or after `from` that may match.
    pub fn next(&self, from: u64) -> Result<Option<u64>, String> {
        self.matcher.next(from).map_err(|e| e.to_string())
    }
}

/// Ranges as `[lower, upper, contained]` triples.
pub fn flatten(ranges: &[IndexRange]) -> Vec<u64> {
    ranges.iter().flat_map(|r| [r.lower, r.upper, u64::from(r.contained)]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q<'a>(lo: &'a [f64], hi: &'a [f64], leaves: usize) -> Query<'a> {
        Query { lo, hi, leaves, boxes: lo.len() / leaves }
    }

    #[test]
    fn core_round_trips_plans_and_matches() {
        let c = Curve::new("z(t:0:168:168, h(lon:-180:180:2^10, lat:-90:90:2^10))").unwrap();
        assert_eq!(c.leaves(), 3);
        let h = c.index(&[30.5, -77.0, 38.9]).unwrap();
        let back = c.invert(h).unwrap();
        assert!((back[0] - 30.5).abs() <= 0.5 && (back[1] + 77.0).abs() < 0.4);
        let lo = [24.0, -78.0, 38.0];
        let hi = [48.0, -76.0, 40.0];
        let ranges = c.plan(&q(&lo, &hi, 3), 0, 64, 0).unwrap();
        assert!(ranges.len() <= 64 && ranges.iter().any(|r| r.contains(h)));
        let unbounded = c.plan(&q(&lo, &hi, 3), 0, 0, 1).unwrap();
        assert!(unbounded.iter().all(|r| r.contained));
        let m = c.matcher(&q(&lo, &hi, 3), 0).unwrap();
        assert_eq!(m.next(h).unwrap(), Some(h));
        assert_eq!(m.next(0).unwrap(), Some(unbounded[0].lower));
        drop(c);
        // The matcher keeps the curve alive.
        assert_eq!(m.next(h).unwrap(), Some(h));
        assert_eq!(flatten(&unbounded[..1]), [unbounded[0].lower, unbounded[0].upper, 1]);
    }

    #[test]
    fn core_reports_errors() {
        let c = Curve::new("z(x:0:1:16, y:0:1:16)").unwrap();
        assert!(c.index(&[0.5]).is_err());
        assert!(c.plan(&q(&[0.0], &[1.0], 1), 0, 4, 0).unwrap_err().contains("2 leaves"));
        assert!(c.plan(&q(&[0.0, 0.0], &[1.0, 1.0], 2), 7, 4, 0).unwrap_err().contains("predicate"));
        assert!(c.plan(&q(&[0.0, 0.0], &[1.0, 1.0], 2), 0, 4, 9).unwrap_err().contains("containment"));
        assert!(c.index_extent(&[0.0], &[0.0, 1.0]).is_err());
        assert!(Curve::new("nope").is_err());
        assert!(c.describe().starts_with("x\t0\t1\t16\n"));
        assert_eq!(c.outlines(3).unwrap(), "");
        assert!(c.outlines(256).is_err());
        let s = Curve::new("sierpinski(1, x:0:1:64, y:0:1:64)").unwrap();
        assert_eq!(s.outlines(0).unwrap().trim_end().split('\t').count(), 3);
    }
}
