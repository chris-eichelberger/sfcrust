//! User-space dimensions: continuous intervals discretized into ordinal cells.

use std::sync::Arc;

use crate::error::{Result, SfcError};

/// A named interval `[min, max]` split into any number of cells: equal ones,
/// or [levels](Self::with_levels) cut at thresholds.
///
/// The cardinality need not be a power of two. The value `max` belongs to the
/// last cell.
#[derive(Debug, Clone, PartialEq)]
pub struct Dimension {
    name: String,
    min: f64,
    max: f64,
    cells: u64,
    /// How the cells are cut, unless they are equal.
    cuts: Option<Cuts>,
}

/// Cells other than equal ones that share out `[min, max]`.
#[derive(Debug, Clone, PartialEq)]
enum Cuts {
    /// Levels: where each cell but the first starts.
    Levels(Arc<[f64]>),
    /// The cells of an SFCurve curve, with this many steps from one end to the
    /// other. The far end has a cell of its own, unless rounding keeps it out.
    SfCurve(SfCurveCells, f64),
}

/// The formulas by which SFCurve's curves find a cell. They must stay as they
/// are, down to the order of operations: stores hold the results.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum SfCurveCells {
    /// Either dimension of `HilbertCurve2D`.
    Hilbert,
    /// Longitude in `ZCurve2D`.
    Columns,
    /// Latitude in `ZCurve2D`, which counts down from the maximum.
    Rows,
}

/// A float as an unsigned key in value order (for non-NaN floats), so that
/// adjacent keys are adjacent floats.
#[inline]
fn key(f: f64) -> u64 {
    let bits = f.to_bits();
    if f.is_sign_negative() {
        !bits
    } else {
        bits | (1 << 63)
    }
}

#[inline]
fn unkey(k: u64) -> f64 {
    f64::from_bits(if k >> 63 == 1 { k & !(1 << 63) } else { !k })
}

/// The first float in `bounds` whose key `reaches`, searching outwards from
/// `estimate`. The lower bound must not reach, the upper one must, and no float
/// may fall back once one before it has reached.
#[inline]
fn search(bounds: (f64, f64), estimate: f64, reaches: impl Fn(u64) -> bool) -> f64 {
    // Invariant: `lo` does not reach, and `hi` does.
    let (mut lo, mut hi) = (key(bounds.0), key(bounds.1));
    // Step away from the estimate until the edge lies between `lo` and `hi`.
    // Strides square, because floats near zero are so dense that a tiny
    // distance can be 2^60 of them.
    let mut k = key(estimate).clamp(lo + 1, hi);
    let mut stride = 1u64;
    let down = reaches(k);
    loop {
        if down {
            hi = k;
            k = k.saturating_sub(stride);
        } else {
            lo = k;
            k = k.saturating_add(stride);
        }
        stride = stride.saturating_mul(stride).max(2);
        if k <= lo || k >= hi {
            break;
        }
        if reaches(k) != down {
            if down {
                lo = k;
            } else {
                hi = k;
            }
            break;
        }
    }
    // Binary search on ordered keys is binary search on values, at most
    // 64 steps.
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if reaches(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    unkey(hi)
}

/// A number of cells as a float. Many processors convert signed integers in
/// one step and unsigned ones in several, and cells need no more than 52 bits.
#[inline]
fn to_float(cells: u64) -> f64 {
    cells as i64 as f64
}

impl Dimension {
    /// Largest supported precision: beyond the 52-bit `f64` mantissa, extra
    /// cells cannot be distinguished. In practice the usable precision is
    /// lower when the bounds are far from zero: once a cell is only a few ulps
    /// of its values wide, cell centers may round into a neighboring cell.
    pub const MAX_BITS: u32 = 52;

    /// Largest supported cardinality, `2^MAX_BITS`.
    pub const MAX_CELLS: u64 = 1 << Self::MAX_BITS;

    /// Creates a dimension of `2^bits` cells.
    pub fn new(name: impl Into<String>, min: f64, max: f64, bits: u32) -> Result<Self> {
        let name = name.into();
        if bits == 0 || bits > Self::MAX_BITS {
            return Err(SfcError::InvalidDimension(format!(
                "'{name}' needs 1..={} bits, got {bits}",
                Self::MAX_BITS
            )));
        }
        Self::with_cells(name, min, max, 1 << bits)
    }

    /// Creates a dimension of `cells` cells, any cardinality from 2 to
    /// [`MAX_CELLS`](Self::MAX_CELLS).
    pub fn with_cells(name: impl Into<String>, min: f64, max: f64, cells: u64) -> Result<Self> {
        let name = name.into();
        if !(min.is_finite() && max.is_finite() && min < max) {
            return Err(SfcError::InvalidDimension(format!(
                "'{name}' needs finite bounds with min < max, got [{min}, {max}]"
            )));
        }
        if !(2..=Self::MAX_CELLS).contains(&cells) {
            return Err(SfcError::InvalidDimension(format!(
                "'{name}' needs 2..={} cells, got {cells}",
                Self::MAX_CELLS
            )));
        }
        Ok(Self { name, min, max, cells, cuts: None })
    }

    /// Creates a dimension of levels cut at `thresholds`, which must rise.
    /// Level 0 holds everything below the first threshold, and level `k`
    /// everything from the `k`-th up to the next. There are no bounds: the
    /// first and last levels reach to the smallest and largest `f64`.
    ///
    /// Use it for the values people ask about (alert limits, the 99th
    /// percentile and up), or give it quantiles to index a column by rank.
    pub fn with_levels(name: impl Into<String>, thresholds: &[f64]) -> Result<Self> {
        let name = name.into();
        let rising = thresholds.windows(2).all(|w| w[0] < w[1]);
        if thresholds.is_empty() || !rising || !thresholds.iter().all(|t| t.is_finite() && *t > f64::MIN) {
            return Err(SfcError::InvalidDimension(format!(
                "'{name}' needs one or more finite thresholds in rising order, got {thresholds:?}"
            )));
        }
        let cells = thresholds.len() as u64 + 1;
        Ok(Self { name, min: f64::MIN, max: f64::MAX, cells, cuts: Some(Cuts::Levels(thresholds.into())) })
    }

    /// Where each level but the first starts, for a dimension made
    /// [`with_levels`](Self::with_levels).
    pub fn thresholds(&self) -> Option<&[f64]> {
        match &self.cuts {
            Some(Cuts::Levels(t)) => Some(t),
            _ => None,
        }
    }

    /// A dimension cut as SFCurve does it, `steps` steps long.
    pub(crate) fn sfcurve(name: &str, min: f64, max: f64, steps: u32, rule: SfCurveCells) -> Result<Self> {
        let mut d = Self::with_cells(name, min, max, u64::from(steps) + 1)?;
        d.cuts = Some(Cuts::SfCurve(rule, f64::from(steps)));
        // With some numbers of steps, rounding puts the far end in the cell
        // before, and nothing in its own.
        d.cells = d.scale(min).max(d.scale(max)) + 1;
        Ok(d)
    }

    /// Whether the cells are SFCurve's. Rows run against their values, so
    /// components that need runs of cells in value order cannot take them.
    pub(crate) fn is_sfcurve(&self) -> bool {
        matches!(self.cuts, Some(Cuts::SfCurve(..)))
    }

    /// Longitude in degrees, `[-180, 180]`.
    pub fn longitude(bits: u32) -> Result<Self> {
        Self::new("lon", -180.0, 180.0, bits)
    }

    /// Latitude in degrees, `[-90, 90]`.
    pub fn latitude(bits: u32) -> Result<Self> {
        Self::new("lat", -90.0, 90.0, bits)
    }

    /// Name.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Lower bound.
    pub fn min(&self) -> f64 {
        self.min
    }

    /// Upper bound.
    pub fn max(&self) -> f64 {
        self.max
    }

    /// Bits of precision, when the cardinality is a power of two.
    pub fn bits(&self) -> Option<u32> {
        self.cells.is_power_of_two().then(|| self.cells.trailing_zeros())
    }

    /// Number of cells.
    pub fn cells(&self) -> u64 {
        self.cells
    }

    /// Width of one cell; infinite for levels, which have no common width.
    pub fn cell_width(&self) -> f64 {
        match self.cuts {
            Some(Cuts::SfCurve(_, steps)) => (self.max - self.min) / steps,
            _ => (self.max - self.min) / self.cells() as f64,
        }
    }

    /// The share of the dimension that `[lo, hi]` spans: of its range, or for
    /// levels, of their number.
    pub(crate) fn share(&self, lo: f64, hi: f64) -> f64 {
        let (lo, hi) = (lo.max(self.min), hi.min(self.max));
        match &self.cuts {
            Some(Cuts::Levels(_)) if lo <= hi => (self.scale(hi) - self.scale(lo) + 1) as f64 / self.cells as f64,
            _ => (hi - lo) / (self.max - self.min),
        }
    }

    /// The ordinal of the cell holding `value`; an error outside the bounds.
    pub fn ordinal(&self, value: f64) -> Result<u64> {
        if !(self.min..=self.max).contains(&value) {
            return Err(SfcError::ValueOutOfBounds {
                dimension: self.name.clone(),
                value,
                min: self.min,
                max: self.max,
            });
        }
        Ok(self.scale(value))
    }

    /// Like [`ordinal`](Self::ordinal), but clamps out-of-bounds values to
    /// the nearest cell. NaN maps to cell 0.
    #[inline]
    pub fn ordinal_lenient(&self, value: f64) -> u64 {
        match &self.cuts {
            Some(Cuts::Levels(_)) if value.is_nan() => 0,
            Some(Cuts::Levels(t)) => t.partition_point(|&t| t <= value) as u64,
            Some(Cuts::SfCurve(rule, steps)) => self.sfcurve_scale(*rule, *steps, value),
            // Positions never fall as values rise. So a value below `min` has
            // a position of 0 or less, and one above `max` has one in the last
            // cell or past it: `floor` clamps both.
            None => self.floor(self.position(value)),
        }
    }

    /// The midpoint of a cell; for the first and last levels, which have
    /// none, the value nearest their threshold; for the curves of
    /// [`compat`](crate::compat), what SFCurve decodes it to. Ordinals past the
    /// last cell are clamped.
    #[inline]
    pub fn value(&self, ordinal: u64) -> f64 {
        let o = ordinal.min(self.cells() - 1);
        match &self.cuts {
            Some(Cuts::Levels(_)) if o == 0 => self.last_value(0),
            Some(Cuts::Levels(_)) if o == self.cells() - 1 => self.first_value(o),
            Some(Cuts::SfCurve(rule, steps)) => self.sfcurve_value(*rule, *steps, o),
            _ => {
                let (lo, hi) = self.cell(o);
                lo + (hi - lo) / 2.0
            }
        }
    }

    /// The bounds of a cell: its first value, and the first value of the
    /// next cell (or the upper bound for the last cell). Ordinals past the
    /// last cell are clamped. Both are exact for [`ordinal`](Self::ordinal):
    /// a value maps to the cell iff it lies in `[lo, hi)`, or `[lo, max]` for
    /// the last cell.
    ///
    /// The latitudes of [`compat::ZCurve2D`](crate::compat::ZCurve2D) count
    /// down from the north, so there the cell is `(lo, hi]`, or `[min, hi]` for
    /// the last.
    #[inline]
    pub fn cell(&self, ordinal: u64) -> (f64, f64) {
        let o = ordinal.min(self.cells() - 1);
        if self.is_sfcurve() {
            let end = if o == self.cells() - 1 { self.upward(self.min, self.max).1 } else { self.first_value(o + 1) };
            let (lo, hi) = self.upward(self.first_value(o), end);
            // Turning a zero around makes it negative; adding zero undoes that.
            return (lo + 0.0, hi + 0.0);
        }
        let hi = if o == self.cells() - 1 { self.max } else { self.first_value(o + 1) };
        (self.first_value(o), hi)
    }

    /// The smallest value in bounds that maps to cell `o` or later: exact for
    /// [`ordinal`](Self::ordinal), however far rounding moved the arithmetic
    /// edge `min + o * width`.
    ///
    /// [`scale`](Self::scale) decides, not arithmetic. It never falls as
    /// values rise, so the answer is the one float that it puts in cell `o` or
    /// later while it puts the float just below in an earlier cell. Arithmetic
    /// only says where to look first: a bad estimate costs time, and cannot
    /// change the answer.
    ///
    /// Like [`last_value`](Self::last_value), it is on the
    /// [`upward`](Self::upward) axis.
    #[inline]
    fn first_value(&self, o: u64) -> f64 {
        if let Some(Cuts::SfCurve(rule, steps)) = self.cuts {
            self.sfcurve_first(rule, steps, o)
        } else if o == 0 {
            self.min
        } else {
            self.first_by_offset(o).unwrap_or_else(|| self.first_by_search(o))
        }
    }

    /// The first value of any cell but cell 0, without dividing. `None` if
    /// floats cannot hold every cell's offset from `min`, or if the estimate
    /// turns out wrong, which is rare.
    ///
    /// They can if there are `2^k` cells and the last `k` of the span's 53
    /// binary digits are zeros, as with longitude and latitude to 47 bits.
    /// Then cell `o` starts `o * span / 2^k` above `min`, with no digit lost,
    /// and `scale` puts a value there or later exactly when `value - min`, as
    /// rounded, is no less than this offset:
    ///
    /// - If it is no less, the position is `o` or more, and rounding the
    ///   position cannot take it below `o`.
    /// - If it is less, it falls short by a share of `2^-53` or more, because
    ///   floats are no closer than that. The position falls short of `o` by
    ///   the same share, and rounding makes up for less: at most half the
    ///   distance to the float below `o`.
    #[inline]
    fn first_by_offset(&self, o: u64) -> Option<f64> {
        let span = self.max - self.min;
        let k = self.cells.trailing_zeros();
        let zeros = (span.to_bits() | 1 << 52).trailing_zeros();
        // In this range nothing below overflows or loses digits near zero.
        // Levels are outside: their span is infinite.
        if !self.cells.is_power_of_two() || zeros < k || !(1e-200..1e200).contains(&span) {
            return None;
        }
        // Dividing by `2^k` takes `k` off the exponent.
        let offset = to_float(o) * f64::from_bits(span.to_bits() - (u64::from(k) << 52));
        // `value - min` is rounded, so values get there from half a rounding
        // step lower.
        let below = f64::from_bits(offset.to_bits() - 1);
        let first = (self.min + below) + (offset - below) / 2.0;
        // The float before it: one step nearer to zero, or away if negative.
        let bits = first.to_bits() as i64;
        let before = f64::from_bits((bits - (bits >> 63 | 1)) as u64);
        let found = first - self.min >= offset && before - self.min < offset;
        // The search tells the two zeros apart, and this does not.
        (found && first != 0.0).then_some(first)
    }

    /// The first value of any cell but cell 0, by search.
    #[inline(never)]
    fn first_by_search(&self, o: u64) -> f64 {
        if let Some(t) = self.thresholds() {
            return t[o as usize - 1];
        }
        // `scale` rounds a position down, so it gives cell `o` or later exactly
        // when the position is at least `o`.
        let reaches = |k: u64| self.position(unkey(k)) >= o as f64;
        // On paper the cell starts `offset` above `min`. `scale` rounds
        // `value - min`, though, so values get there from half a rounding step
        // lower. That is nearly always the answer, and two tests confirm it.
        let offset = o as f64 * (self.max - self.min) / self.cells as f64;
        let below = unkey(key(offset) - 1);
        let estimate = (self.min + below) + (offset - below) / 2.0;

        // Otherwise step away from it.
        search((self.min, self.max), estimate, reaches)
    }

    /// The largest value in bounds that maps to cell `o`.
    fn last_value(&self, o: u64) -> f64 {
        if o >= self.cells() - 1 {
            self.upward(self.min, self.max).1
        } else {
            unkey(key(self.first_value(o + 1)) - 1)
        }
    }

    /// The ordinal interval of cells that intersect `[lo, hi]`, clamped to the
    /// bounds; `None` if the interval misses the dimension entirely.
    pub fn ordinal_interval(&self, lo: f64, hi: f64) -> Result<Option<(u64, u64)>> {
        if lo.is_nan() || hi.is_nan() || lo > hi {
            return Err(SfcError::InvalidQuery(format!(
                "interval [{lo}, {hi}] for dimension '{}' is empty or NaN",
                self.name
            )));
        }
        if hi < self.min || lo > self.max {
            return Ok(None);
        }
        let (a, b) = (self.scale(lo.max(self.min)), self.scale(hi.min(self.max)));
        Ok(Some((a.min(b), a.max(b))))
    }

    /// The ordinal interval of cells lying wholly inside `[lo, hi]`; `None`
    /// if no cell does. A subset of [`ordinal_interval`](Self::ordinal_interval).
    pub fn inner_interval(&self, lo: f64, hi: f64) -> Result<Option<(u64, u64)>> {
        let Some((mut a, mut b)) = self.ordinal_interval(lo, hi)? else {
            return Ok(None);
        };
        let (lo, hi) = self.upward(lo, hi);
        // A cell is wholly inside when every value that maps to it does:
        // decided on the exact first and last such values, not on the
        // arithmetic edges, which can be a rounding step off.
        while a <= b && self.first_value(a) < lo {
            a += 1;
        }
        while a <= b && self.last_value(b) > hi {
            if b == 0 {
                return Ok(None);
            }
            b -= 1;
        }
        Ok((a <= b).then_some((a, b)))
    }

    /// The cells user-space containment may certify for `[lo, hi]`: those
    /// wholly inside it, less the first and last cells of the dimension.
    /// Lenient indexing clamps out-of-bounds values (and NaN, into the first)
    /// into the edge cells, so a record there may lie outside a query.
    ///
    /// Infinite bounds take those values in. With `hi` infinite (or `lo`, if
    /// the cells count down from the maximum) the last cell can be certified
    /// too, and an interval infinite both ways constrains nothing, so it
    /// certifies every cell.
    pub fn certain_interval(&self, lo: f64, hi: f64) -> Result<Option<(u64, u64)>> {
        let last = self.cells() - 1;
        if lo == f64::NEG_INFINITY && hi == f64::INFINITY {
            return Ok(Some((0, last)));
        }
        let end = self.upward(lo, hi).1;
        Ok(self.inner_interval(lo, hi)?.and_then(|(a, b)| {
            let (a, b) = (a.max(1), if end == f64::INFINITY { b } else { b.min(last - 1) });
            (a <= b).then_some((a, b))
        }))
    }

    fn scale(&self, value: f64) -> u64 {
        match &self.cuts {
            Some(Cuts::Levels(t)) => return t.partition_point(|&t| t <= value) as u64,
            Some(Cuts::SfCurve(rule, steps)) => return self.sfcurve_scale(*rule, *steps, value),
            None => {}
        }
        self.floor(self.position(value))
    }

    /// Distance of `value` from `min` in cells, for equal ones.
    #[inline]
    fn position(&self, value: f64) -> f64 {
        // Multiplying before dividing keeps edges that are exact in decimal,
        // such as 3.0 on [0, 7] with 7 cells, exact here too.
        (value - self.min) * to_float(self.cells) / (self.max - self.min)
    }

    /// The cell at a position, for equal ones: the first if it is below 0 or
    /// NaN, and the last if it is past the end.
    #[inline]
    fn floor(&self, position: f64) -> u64 {
        if position >= to_float(self.cells) {
            self.cells - 1
        } else {
            // The cast rounds down: it drops the fraction, and turns NaN to 0.
            (position as i64).max(0) as u64
        }
    }

    /// An interval on the axis along which ordinals rise: the same one, or for
    /// SFCurve's rows, the one of the negated values. Its own inverse.
    #[inline]
    fn upward(&self, lo: f64, hi: f64) -> (f64, f64) {
        match self.cuts {
            Some(Cuts::SfCurve(SfCurveCells::Rows, _)) => (-hi, -lo),
            _ => (lo, hi),
        }
    }

    /// The ordinal by SFCurve's formula. Values out of bounds go to the nearest
    /// cell, where SFCurve fails or gives an index with no meaning; NaN goes to
    /// cell 0, as it does there.
    #[inline]
    fn sfcurve_scale(&self, rule: SfCurveCells, steps: f64, value: f64) -> u64 {
        // The cast rounds down, and turns NaN to 0.
        self.sfcurve_position(rule, steps, value.clamp(self.min, self.max)) as u64
    }

    #[inline]
    fn sfcurve_position(&self, rule: SfCurveCells, steps: f64, value: f64) -> f64 {
        let span = self.max - self.min;
        match rule {
            SfCurveCells::Hilbert => (value - self.min) * steps / span,
            SfCurveCells::Columns => (value - self.min) / (span / steps),
            SfCurveCells::Rows => (self.max - value) / (span / steps),
        }
    }

    /// What SFCurve decodes an ordinal to: the middle of a cell, or for
    /// Hilbert, the start of it.
    #[inline]
    fn sfcurve_value(&self, rule: SfCurveCells, steps: f64, o: u64) -> f64 {
        let (o, span) = (to_float(o), self.max - self.min);
        let width = span / steps;
        match rule {
            SfCurveCells::Hilbert => o * span / steps + self.min,
            SfCurveCells::Columns => (o * width + self.min + width / 2.0).clamp(self.min, self.max),
            SfCurveCells::Rows => (self.max - o * width - width / 2.0).clamp(self.min, self.max),
        }
    }

    /// [`first_value`](Self::first_value) for SFCurve's cells.
    fn sfcurve_first(&self, rule: SfCurveCells, steps: f64, o: u64) -> f64 {
        let (low, high) = self.upward(self.min, self.max);
        if o == 0 {
            return low;
        }
        let estimate = low + to_float(o) * (high - low) / steps;
        let reaches = |k: u64| {
            let (value, _) = self.upward(unkey(k), unkey(k));
            self.sfcurve_position(rule, steps, value) >= to_float(o)
        };
        search((low, high), estimate, reaches)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::SplitMix64;

    #[test]
    fn construction_is_validated() {
        assert!(Dimension::new("x", 1.0, 1.0, 4).is_err());
        assert!(Dimension::new("x", 0.0, f64::INFINITY, 4).is_err());
        assert!(Dimension::new("x", f64::NAN, 1.0, 4).is_err());
        assert!(Dimension::new("x", 0.0, 1.0, 0).is_err());
        assert!(Dimension::new("x", 0.0, 1.0, Dimension::MAX_BITS + 1).is_err());
        let d = Dimension::longitude(8).unwrap();
        assert_eq!((d.name(), d.min(), d.max(), d.bits(), d.cells()), ("lon", -180.0, 180.0, Some(8), 256));
        assert_eq!(Dimension::latitude(1).unwrap().cell_width(), 90.0);
    }

    #[test]
    fn any_cardinality() {
        let d = Dimension::with_cells("week", 0.0, 7.0, 7).unwrap();
        assert_eq!((d.cells(), d.bits()), (7, None));
        assert_eq!(d.ordinal(0.5).unwrap(), 0);
        assert_eq!(d.ordinal(6.99).unwrap(), 6);
        assert_eq!(d.ordinal(7.0).unwrap(), 6);
        assert_eq!(d.cell(3), (3.0, 4.0));
        assert_eq!(d.ordinal_interval(2.5, 4.5).unwrap(), Some((2, 4)));
        assert!(Dimension::with_cells("x", 0.0, 1.0, 1).is_err());
        assert!(Dimension::with_cells("x", 0.0, 1.0, Dimension::MAX_CELLS + 1).is_err());
        let peano = Dimension::with_cells("x", 0.0, 1.0, 3u64.pow(10)).unwrap();
        assert_eq!(peano.ordinal(1.0).unwrap(), 3u64.pow(10) - 1);
    }

    #[test]
    fn ordinals_at_edges() {
        let d = Dimension::new("x", 0.0, 8.0, 3).unwrap();
        assert_eq!(d.ordinal(0.0).unwrap(), 0);
        assert_eq!(d.ordinal(0.999).unwrap(), 0);
        assert_eq!(d.ordinal(1.0).unwrap(), 1);
        assert_eq!(d.ordinal(7.999).unwrap(), 7);
        assert_eq!(d.ordinal(8.0).unwrap(), 7);
        assert!(d.ordinal(-0.1).is_err());
        assert!(d.ordinal(8.1).is_err());
        assert!(d.ordinal(f64::NAN).is_err());
    }

    #[test]
    fn levels_start_at_their_thresholds() {
        let d = Dimension::with_levels("ms", &[250.0, 1000.0, 5000.0]).unwrap();
        assert_eq!((d.cells(), d.bits(), d.thresholds()), (4, Some(2), Some(&[250.0, 1000.0, 5000.0][..])));
        for (v, level) in [(-1e300, 0), (249.9, 0), (250.0, 1), (999.0, 1), (1000.0, 2), (5000.0, 3), (1e300, 3)] {
            assert_eq!((d.ordinal(v).unwrap(), d.ordinal_lenient(v)), (level, level), "{v}");
        }
        assert!(d.ordinal(f64::INFINITY).is_err());
        assert_eq!([f64::INFINITY, f64::NEG_INFINITY, f64::NAN].map(|v| d.ordinal_lenient(v)), [3, 0, 0]);
        assert_eq!((d.cell(1), d.cell(3).0), ((250.0, 1000.0), 5000.0));
        for level in 0..4 {
            assert_eq!(d.ordinal(d.value(level)).unwrap(), level, "the value given for a level lies in it");
        }
        assert_eq!((d.value(0), d.value(1), d.value(3)), (250f64.next_down(), 625.0, 5000.0));
        assert_eq!(d.ordinal_interval(300.0, 2000.0).unwrap(), Some((1, 2)));
        assert_eq!(d.inner_interval(250.0, 2000.0).unwrap(), Some((1, 1)));
        assert_eq!((d.share(1000.0, f64::INFINITY), d.share(0.0, 1.0)), (0.5, 0.25));
        for bad in [&[][..], &[1.0, 1.0], &[2.0, 1.0], &[f64::NAN], &[f64::INFINITY], &[f64::MIN]] {
            assert!(Dimension::with_levels("ms", bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn infinite_bounds_take_in_clamped_values() {
        let any = (f64::NEG_INFINITY, f64::INFINITY);
        let even = Dimension::new("x", 0.0, 8.0, 3).unwrap();
        let levels = Dimension::with_levels("x", &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]).unwrap();
        for d in [&even, &levels] {
            // Edge cells hold values from outside the query's bounds, unless it has none there.
            assert_eq!(d.certain_interval(0.0, 8.0).unwrap(), Some((1, 6)));
            assert_eq!(d.certain_interval(2.0, any.1).unwrap(), Some((2, 7)));
            assert_eq!(d.certain_interval(7.0, any.1).unwrap(), Some((7, 7)));
            assert_eq!(d.certain_interval(7.5, any.1).unwrap(), None);
            // NaN goes to the first cell, and only a query for anything holds it.
            assert_eq!(d.certain_interval(any.0, 3.0).unwrap(), Some((1, 2)));
            assert_eq!(d.certain_interval(any.0, any.1).unwrap(), Some((0, 7)));
        }
    }

    #[test]
    fn lenient_ordinals_clamp() {
        let d = Dimension::new("x", 0.0, 8.0, 3).unwrap();
        assert_eq!(d.ordinal_lenient(-5.0), 0);
        assert_eq!(d.ordinal_lenient(50.0), 7);
        assert_eq!(d.ordinal_lenient(f64::NAN), 0);
        assert_eq!(d.ordinal_lenient(3.5), 3);
    }

    #[test]
    fn cells_and_values() {
        let d = Dimension::new("x", -4.0, 4.0, 2).unwrap();
        assert_eq!(d.cell(0), (-4.0, -2.0));
        // Floats just below 2.0 already map to cell 3: adding the lower bound
        // rounds them up to exactly 6.0. Cell edges are exact, not arithmetic.
        let (lo, hi) = d.cell(3);
        assert!(lo < 2.0 && hi == 4.0);
        assert_eq!((d.scale(lo), d.scale(lo.next_down())), (3, 2));
        assert_eq!(d.cell(99), d.cell(3));
        assert_eq!(d.value(1), -1.0);
    }

    #[test]
    fn values_round_trip_through_their_cell() {
        let mut rng = SplitMix64::new(7);
        for bits in [1, 5, 13, 31, 52] {
            let d = Dimension::new("t", -1234.5, 98765.25, bits).unwrap();
            for _ in 0..500 {
                let v = d.min() + rng.unit() * (d.max() - d.min());
                let o = d.ordinal(v).unwrap();
                let (lo, hi) = d.cell(o);
                let eps = d.cell_width() * 1e-6 + 1e-9;
                assert!(lo - eps <= v && v <= hi + eps, "{v} not in [{lo}, {hi}] at {bits} bits");
                // Near the f64 limit a cell is only a few ulps wide, so its
                // center may round into a neighbor.
                if bits <= 40 {
                    assert_eq!(d.ordinal(d.value(o)).unwrap(), o);
                }
            }
        }
    }

    #[test]
    fn intervals() {
        let d = Dimension::new("x", 0.0, 8.0, 3).unwrap();
        assert_eq!(d.ordinal_interval(1.5, 3.2).unwrap(), Some((1, 3)));
        assert_eq!(d.ordinal_interval(-10.0, 100.0).unwrap(), Some((0, 7)));
        assert_eq!(d.ordinal_interval(9.0, 10.0).unwrap(), None);
        assert_eq!(d.ordinal_interval(-3.0, -1.0).unwrap(), None);
        assert!(d.ordinal_interval(3.0, 2.0).is_err());
        assert!(d.ordinal_interval(f64::NAN, 2.0).is_err());
    }

    #[test]
    fn inner_intervals_hold_only_whole_cells() {
        let d = Dimension::with_cells("t", 0.0, 10.0, 10).unwrap();
        assert_eq!(d.inner_interval(0.0, 10.0).unwrap(), Some((0, 9)));
        assert_eq!(d.inner_interval(-5.0, 50.0).unwrap(), Some((0, 9)));
        assert_eq!(d.inner_interval(2.0, 5.0).unwrap(), Some((2, 4)));
        assert_eq!(d.ordinal_interval(2.0, 5.0).unwrap(), Some((2, 5)));
        assert_eq!(d.inner_interval(2.5, 5.5).unwrap(), Some((3, 4)));
        assert_eq!(d.inner_interval(2.5, 3.5).unwrap(), None);
        assert_eq!(d.inner_interval(0.2, 0.7).unwrap(), None);
        assert_eq!(d.inner_interval(20.0, 30.0).unwrap(), None);
        let lon = Dimension::longitude(16).unwrap();
        let mut rng = crate::testkit::SplitMix64::new(9);
        for _ in 0..1000 {
            let (a, b) = (rng.unit() * 360.0 - 180.0, rng.unit() * 360.0 - 180.0);
            let (lo, hi) = (a.min(b), a.max(b));
            let outer = lon.ordinal_interval(lo, hi).unwrap().unwrap();
            if let Some((x, y)) = lon.inner_interval(lo, hi).unwrap() {
                assert!(outer.0 <= x && y <= outer.1);
                assert!(lon.cell(x).0 >= lo && lon.cell(y).1 <= hi);
                assert!(x == 0 || lon.cell(x - 1).0 < lo);
            }
        }
    }

    #[test]
    fn cell_edges_are_exact_for_awkward_bounds() {
        let mut rng = crate::testkit::SplitMix64::new(11);
        for _ in 0..3000 {
            let min = (rng.unit() - 0.5) * 1000.0;
            let max = min + rng.unit() * 500.0 + 1e-3;
            let cells = 2 + rng.below(100_000);
            let d = Dimension::with_cells("p", min, max, cells).unwrap();
            for _ in 0..5 {
                let o = rng.below(cells);
                let (lo, hi) = d.cell(o);
                assert_eq!(d.scale(lo), o, "first value of {o}");
                if o > 0 {
                    assert_eq!(d.scale(lo.next_down()), o - 1, "below cell {o}");
                }
                if o < cells - 1 {
                    assert_eq!(d.scale(hi), o + 1);
                    assert_eq!(d.scale(hi.next_down()), o);
                }
            }
        }
    }

    /// The slow way to a cell's first value: a binary search of every float in
    /// bounds, which starts from no estimate.
    fn first_value_by_search(d: &Dimension, o: u64) -> f64 {
        if o == 0 {
            return d.min;
        }
        let (mut lo, mut hi) = (key(d.min), key(d.max));
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if d.scale(unkey(mid)) >= o {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        unkey(hi)
    }

    fn assert_edge_is_exact(d: &Dimension, o: u64) {
        let (found, expected) = (d.first_value(o), first_value_by_search(d, o));
        // Compare bits, because 0.0 == -0.0.
        assert_eq!(found.to_bits(), expected.to_bits(), "{found:e} is not {expected:e} for cell {o} of {d:?}");
    }

    #[test]
    fn longitude_and_latitude_cells_match_a_full_search() {
        let assert_cell_is_exact = |d: &Dimension, o: u64| {
            assert_edge_is_exact(d, o);
            // The center is halfway between exact edges.
            let lo = first_value_by_search(d, o);
            let hi = if o == d.cells() - 1 { d.max } else { first_value_by_search(d, o + 1) };
            assert_eq!(d.value(o).to_bits(), (lo + (hi - lo) / 2.0).to_bits(), "center of cell {o} of {d:?}");
        };
        let mut rng = SplitMix64::new(17);
        for bits in 1..=Dimension::MAX_BITS {
            for d in [Dimension::longitude(bits).unwrap(), Dimension::latitude(bits).unwrap()] {
                let last = d.cells() - 1;
                if bits <= 9 {
                    (0..=last).for_each(|o| assert_cell_is_exact(&d, o));
                    continue;
                }
                // Both ends, and the middle: floats are densest around zero.
                for k in 0..20 {
                    for o in [k, last - k, last / 2 + k, last / 2 - k, rng.below(last), rng.below(last)] {
                        assert_cell_is_exact(&d, o);
                    }
                }
            }
        }
    }

    #[test]
    fn awkward_edges_match_a_full_search() {
        let mut rng = SplitMix64::new(19);
        for k in 0..20_000 {
            // Any float at all, and spans of a few floats, across zero, below
            // the normal range, from a signed zero, and too wide for an f64.
            let any = |rng: &mut SplitMix64| f64::from_bits(rng.next_u64());
            let (a, b) = match k % 6 {
                0 => (any(&mut rng), any(&mut rng)),
                1 => {
                    let a = any(&mut rng);
                    (a, unkey(key(a).saturating_add(1 + rng.below(1000))))
                }
                2 => (-rng.unit(), rng.unit()),
                3 => (f64::from_bits(rng.next_u64() >> 12), f64::from_bits(rng.next_u64() >> 12)),
                4 => (if rng.below(2) == 0 { 0.0 } else { -0.0 }, any(&mut rng).abs()),
                _ => (f64::MIN * rng.unit(), f64::MAX * rng.unit()),
            };
            let cells = 2 + rng.next_u64() % (1 << (1 + rng.below(52)));
            let Ok(d) = Dimension::with_cells("p", a.min(b), a.max(b), cells.min(Dimension::MAX_CELLS)) else {
                continue; // Infinite, NaN or empty.
            };
            let zero = d.ordinal_lenient(0.0);
            for o in [zero, zero + 1, 1, d.cells() - 1, rng.below(d.cells()), rng.below(d.cells())] {
                assert_edge_is_exact(&d, o.min(d.cells() - 1));
            }
        }
    }

    #[test]
    fn offsets_give_the_same_edges_as_a_search() {
        let mut rng = SplitMix64::new(29);
        let mut found = 0;
        for _ in 0..20_000 {
            // Spans of few enough digits, at any distance from zero.
            let bits = 1 + rng.below(u64::from(Dimension::MAX_BITS)) as u32;
            let digits = 1 + rng.below(1 << (53 - bits));
            let span = digits as f64 * 2f64.powi(rng.below(400) as i32 - 200);
            let min = match rng.below(4) {
                0 => 0.0,
                1 => -span / 2.0,
                2 => -span * rng.unit(),
                _ => (rng.unit() - 0.5) * span * 2f64.powi(rng.below(50) as i32),
            };
            let Ok(d) = Dimension::new("p", min, min + span, bits) else {
                continue; // The span is lost to rounding.
            };
            let last = d.cells() - 1;
            for o in [1, last, d.ordinal_lenient(0.0), 1 + rng.below(last), 1 + rng.below(last)] {
                if let Some(first) = d.first_by_offset(o.max(1)) {
                    found += 1;
                    assert_eq!(first.to_bits(), first_value_by_search(&d, o.max(1)).to_bits(), "cell {o} of {d:?}");
                }
            }
        }
        assert!(found > 80_000, "only {found} of 100,000 edges needed no search");
    }

    #[test]
    fn longitude_and_latitude_edges_need_no_search() {
        let mut rng = SplitMix64::new(31);
        // With one bit more, some edges lie halfway between two floats, and
        // the estimate can be the wrong one.
        for bits in 1..=46 {
            for d in [Dimension::longitude(bits).unwrap(), Dimension::latitude(bits).unwrap()] {
                let last = d.cells() - 1;
                for o in [1, last, last / 2 + 1, 1 + rng.below(last), 1 + rng.below(last)] {
                    assert!(d.first_by_offset(o).is_some(), "cell {o} of {d:?}");
                }
            }
        }
        // Spans that do not divide evenly, levels, and more cells than the
        // span has digits for.
        let thirds = Dimension::with_cells("p", 0.0, 1.0, 3).unwrap();
        let tenths = Dimension::new("p", 0.0, 0.1, 8).unwrap();
        let levels = Dimension::with_levels("p", &[1.0, 2.0, 3.0]).unwrap();
        for d in [thirds, tenths, levels, Dimension::longitude(48).unwrap()] {
            assert_eq!(d.first_by_offset(1), None, "{d:?}");
        }
    }

    #[test]
    fn values_out_of_bounds_go_to_the_cells_at_the_ends() {
        let mut rng = SplitMix64::new(37);
        for _ in 0..20_000 {
            // Bounds of any size, with spans too wide for an f64 among them.
            let any = |rng: &mut SplitMix64| f64::from_bits(rng.next_u64());
            let (a, b) = (any(&mut rng), any(&mut rng));
            let cells = 2 + rng.next_u64() % (1 << (1 + rng.below(52)));
            let Ok(d) = Dimension::with_cells("p", a.min(b), a.max(b), cells.min(Dimension::MAX_CELLS)) else {
                continue;
            };
            for v in [d.min.next_down(), d.max.next_up(), any(&mut rng), f64::NEG_INFINITY, f64::INFINITY, f64::NAN] {
                let expected = if v.is_nan() { 0 } else { d.scale(v.clamp(d.min, d.max)) };
                assert_eq!(d.ordinal_lenient(v), expected, "{v:e} in {d:?}");
            }
        }
    }

    #[test]
    fn values_round_into_the_cell_east_of_greenwich() {
        // `value + 180` rounds up to 180 from half a rounding step below it, so
        // the cell starts just west of zero, and its edge has to say so.
        let lon = Dimension::longitude(16).unwrap();
        let (cell, start) = (1 << 15, -(2f64.powi(-46)));
        assert_eq!(lon.cell(cell).0, start);
        assert_eq!(lon.ordinal(start).unwrap(), cell);
        assert_eq!(lon.ordinal(start.next_down()).unwrap(), cell - 1);
    }

    #[test]
    fn ordinals_round_down() {
        let by_floor = |d: &Dimension, value: f64| {
            let x = ((value - d.min) * d.cells as f64 / (d.max - d.min)).floor();
            (x.max(0.0) as u64).min(d.cells - 1)
        };
        let mut rng = SplitMix64::new(23);
        for bits in [1, 8, 16, 31, 32, 52] {
            let awkward = Dimension::with_cells("p", -0.1, 0.7, (1 << bits) - u64::from(bits > 1)).unwrap();
            for d in [Dimension::longitude(bits).unwrap(), awkward] {
                for _ in 0..500 {
                    let edge = d.cell(rng.below(d.cells())).0;
                    for v in [edge, edge.next_down(), edge.next_up(), d.min + rng.unit() * (d.max - d.min)] {
                        assert_eq!(d.scale(v), by_floor(&d, v), "{v:e} in {d:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn inner_intervals_hold_every_value_that_maps_there() {
        let mut rng = crate::testkit::SplitMix64::new(13);
        for _ in 0..3000 {
            let min = (rng.unit() - 0.5) * 1000.0;
            let max = min + rng.unit() * 500.0 + 1e-3;
            let cells = 2 + rng.below(10_000);
            let d = Dimension::with_cells("p", min, max, cells).unwrap();
            // Query bounds on computed edges, the case rounding used to break.
            let (x, y) = (rng.below(cells), rng.below(cells));
            let w = d.cell_width();
            let lo = min + x.min(y) as f64 * w;
            let hi = (min + (x.max(y) + 1) as f64 * w).min(max);
            if let Some((a, b)) = d.inner_interval(lo, hi).unwrap() {
                assert!(d.first_value(a) >= lo && d.last_value(b) <= hi);
                for v in [lo.next_down(), hi.next_up()] {
                    if (min..=max).contains(&v) {
                        let o = d.ordinal(v).unwrap();
                        assert!(o < a || o > b, "{v} outside [{lo}, {hi}] maps to certified cell {o}");
                    }
                }
                // Tight: the cells next to the interval are not wholly inside.
                assert!(a == 0 || d.first_value(a - 1) < lo);
                assert!(b == cells - 1 || d.last_value(b + 1) > hi);
            }
        }
    }

    fn sfcurve_dimensions() -> Vec<Dimension> {
        let mut out = vec![];
        // With 169 steps, 360 / (360 / 169) is less than 169.
        for steps in [1, 2, 3, 7, 10, 15, 64, 169, 100, 1000, 65_535, 65_536, 1 << 30, i32::MAX as u32] {
            for rule in [SfCurveCells::Hilbert, SfCurveCells::Columns, SfCurveCells::Rows] {
                out.push(Dimension::sfcurve("lon", -180.0, 180.0, steps, rule).unwrap());
                out.push(Dimension::sfcurve("lat", -90.0, 90.0, steps, rule).unwrap());
            }
        }
        out
    }

    #[test]
    fn sfcurve_cells_have_exact_edges() {
        let mut rng = SplitMix64::new(71);
        for d in sfcurve_dimensions() {
            let last = d.cells() - 1;
            let down = d.upward(1.0, 1.0).0 < 0.0;
            assert_eq!(d.ordinal(if down { d.max() } else { d.min() }).unwrap(), 0, "{d:?}");
            assert_eq!(d.ordinal(if down { d.min() } else { d.max() }).unwrap(), last, "{d:?}");
            let some = (0..200).map(|_| rng.below(d.cells())).chain([0, last, last - 1]);
            for o in some {
                let (lo, hi) = d.cell(o);
                assert!(d.min() <= lo && lo <= hi && hi <= d.max(), "{d:?} {o}");
                // The end that belongs to the cell, and the one that does not.
                let (own, other, outside) = if down { (hi, lo, hi.next_up()) } else { (lo, hi, lo.next_down()) };
                assert_eq!(d.ordinal(own).unwrap(), o, "{d:?}");
                assert_eq!(d.ordinal(other).unwrap(), (o + 1).min(last), "{d:?}");
                assert_eq!(d.ordinal_lenient(outside), o.saturating_sub(1), "{d:?}");
                if o < last {
                    let inside = if down { lo.next_up() } else { hi.next_down() };
                    assert_eq!(d.ordinal(inside).unwrap(), o, "{d:?}");
                }
            }
        }
    }

    #[test]
    fn sfcurve_cells_certify_only_values_inside() {
        let mut rng = SplitMix64::new(73);
        for d in sfcurve_dimensions().into_iter().filter(|d| d.cells() <= 170) {
            // The first and last value of every cell, so that all of a cell is
            // inside an interval exactly when these are.
            let values: Vec<(f64, u64)> = (0..d.cells())
                .flat_map(|o| {
                    let (lo, hi) = d.cell(o);
                    [lo, lo.next_up(), hi.next_down(), hi].map(|v| v.clamp(d.min(), d.max()))
                })
                .map(|v| (v, d.ordinal(v).unwrap()))
                .collect();
            for _ in 0..300 {
                let mut pick = || values[rng.below(values.len() as u64) as usize].0;
                let (a, b) = (pick(), pick());
                let (lo, hi) = (a.min(b), a.max(b));
                let inside = |v: f64| lo <= v && v <= hi;
                let (first, end) = d.ordinal_interval(lo, hi).unwrap().unwrap();
                let whole = d.inner_interval(lo, hi).unwrap();
                for o in 0..d.cells() {
                    let mut own = values.iter().filter(|v| v.1 == o).map(|v| v.0);
                    assert_eq!((first..=end).contains(&o), own.clone().any(inside), "{d:?} [{lo}, {hi}] {o}");
                    assert_eq!(whole.is_some_and(|(a, b)| a <= o && o <= b), own.all(inside), "{d:?} [{lo}, {hi}] {o}");
                }
                if let Some((a, b)) = d.certain_interval(lo, hi).unwrap() {
                    assert!(0 < a && b < d.cells() - 1, "clamped values are in the cells at the ends");
                }
            }
            // A side left open takes in what is clamped there; cell 0 has NaN.
            let (open, shut) = if d.upward(1.0, 1.0).0 < 0.0 {
                ((f64::NEG_INFINITY, d.max()), (d.min(), f64::INFINITY))
            } else {
                ((d.min(), f64::INFINITY), (f64::NEG_INFINITY, d.max()))
            };
            let last = d.cells() - 1;
            assert_eq!(d.certain_interval(open.0, open.1).unwrap(), Some((1, last)));
            assert_eq!(d.certain_interval(shut.0, shut.1).unwrap(), (last > 1).then_some((1, last.max(1) - 1)));
        }
    }
}
