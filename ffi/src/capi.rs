//! The C ABI. Every function returns a status (`0` success, `1` nothing
//! found, `-1` error) or a pointer that is null on error; after an error,
//! [`sfc_last_error`] explains it. Handles and arrays returned here are freed
//! with the matching `*_free` function.

use std::cell::RefCell;
use std::ffi::{c_char, CStr, CString};
use std::ptr;
use std::slice;

use crate::{flatten, Curve, CurveMatcher, Query};

thread_local! {
    static LAST_ERROR: RefCell<CString> = RefCell::new(CString::default());
}

fn fail(message: String) -> i32 {
    LAST_ERROR.with(|e| *e.borrow_mut() = CString::new(message.replace('\0', " ")).unwrap_or_default());
    -1
}

fn status(r: Result<(), String>) -> i32 {
    match r {
        Ok(()) => 0,
        Err(e) => fail(e),
    }
}

/// A slice from a pointer and length; empty for a null pointer.
///
/// # Safety
/// `p` must be null or point to `n` readable values.
unsafe fn view<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if p.is_null() || n == 0 {
        &[]
    } else {
        slice::from_raw_parts(p, n)
    }
}

/// The message of the last error on this thread; valid until the next call
/// that fails.
#[no_mangle]
pub extern "C" fn sfc_last_error() -> *const c_char {
    LAST_ERROR.with(|e| e.borrow().as_ptr())
}

/// Parses a composition spec. Returns null on error.
///
/// # Safety
/// `spec` must be a NUL-terminated string.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_new(spec: *const c_char) -> *mut Curve {
    if spec.is_null() {
        fail("the spec is null".into());
        return ptr::null_mut();
    }
    let parsed = CStr::from_ptr(spec).to_str().map_err(|e| e.to_string()).and_then(Curve::new);
    match parsed {
        Ok(c) => Box::into_raw(Box::new(c)),
        Err(e) => {
            fail(e);
            ptr::null_mut()
        }
    }
}

/// Frees a curve. Matchers made from it stay valid.
///
/// # Safety
/// `c` must be null or a curve from [`sfc_curve_new`], freed once.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_free(c: *mut Curve) {
    if !c.is_null() {
        drop(Box::from_raw(c));
    }
}

/// Number of leaf dimensions.
///
/// # Safety
/// `c` must be a live curve.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_leaves(c: *const Curve) -> usize {
    (*c).leaves()
}

/// Number of index values, as high and low 64-bit halves.
///
/// # Safety
/// `c` must be a live curve; `hi` and `lo` writable.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_size(c: *const Curve, hi: *mut u64, lo: *mut u64) -> i32 {
    let size = (*c).size();
    *hi = (size >> 64) as u64;
    *lo = size as u64;
    0
}

/// Index of a point, one value per leaf.
///
/// # Safety
/// `c` live; `values` holds `n` values; `out` writable.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_index(c: *const Curve, values: *const f64, n: usize, out: *mut u64) -> i32 {
    status((*c).index(view(values, n)).map(|h| *out = h))
}

/// Index of a record with an extent: lower and upper bounds per leaf.
///
/// # Safety
/// `c` live; `lo` and `hi` hold `n` values; `out` writable.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_index_extent(
    c: *const Curve,
    lo: *const f64,
    hi: *const f64,
    n: usize,
    out: *mut u64,
) -> i32 {
    status((*c).index_extent(view(lo, n), view(hi, n)).map(|h| *out = h))
}

/// Centre of the cell at `index`, one value per leaf, into `out`.
///
/// # Safety
/// `c` live; `out` has room for `n` values.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_invert(c: *const Curve, index: u64, out: *mut f64, n: usize) -> i32 {
    status((*c).invert(index).and_then(|v| {
        if v.len() != n {
            return Err(format!("the curve has {} leaves; room was given for {n}", v.len()));
        }
        slice::from_raw_parts_mut(out, n).copy_from_slice(&v);
        Ok(())
    }))
}

/// Plans `boxes` boxes of `leaves` bounds each (box after box in `lo` and
/// `hi`). `predicate`: 0 intersects, 1 within. `max_ranges <= 0`: no cap.
/// `containment`: 0 user space, 1 ordinal. On success `*ranges` holds
/// `3 * *count` values, `[lower, upper, contained]` per range; free it with
/// [`sfc_ranges_free`].
///
/// # Safety
/// `c` live; `lo` and `hi` hold `leaves * boxes` values; `ranges` and
/// `count` writable.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn sfc_curve_plan(
    c: *const Curve,
    lo: *const f64,
    hi: *const f64,
    leaves: usize,
    boxes: usize,
    predicate: i32,
    max_ranges: i64,
    containment: i32,
    ranges: *mut *mut u64,
    count: *mut usize,
) -> i32 {
    let n = leaves * boxes;
    let q = Query { lo: view(lo, n), hi: view(hi, n), leaves, boxes };
    status((*c).plan(&q, predicate, max_ranges, containment).map(|r| {
        *count = r.len();
        *ranges = Box::into_raw(flatten(&r).into_boxed_slice()).cast::<u64>();
    }))
}

/// Frees ranges from [`sfc_curve_plan`].
///
/// # Safety
/// `ranges` and `count` must come from one successful plan, freed once.
#[no_mangle]
pub unsafe extern "C" fn sfc_ranges_free(ranges: *mut u64, count: usize) {
    if !ranges.is_null() {
        drop(Box::from_raw(ptr::slice_from_raw_parts_mut(ranges, 3 * count)));
    }
}

/// A skip-scan matcher for the query's boxes. Returns null on error. It
/// keeps its curve alive, so the curve may be freed first.
///
/// # Safety
/// As for [`sfc_curve_plan`].
#[no_mangle]
pub unsafe extern "C" fn sfc_matcher_new(
    c: *const Curve,
    lo: *const f64,
    hi: *const f64,
    leaves: usize,
    boxes: usize,
    predicate: i32,
) -> *mut CurveMatcher {
    let n = leaves * boxes;
    let q = Query { lo: view(lo, n), hi: view(hi, n), leaves, boxes };
    match (*c).matcher(&q, predicate) {
        Ok(m) => Box::into_raw(Box::new(m)),
        Err(e) => {
            fail(e);
            ptr::null_mut()
        }
    }
}

/// The next index at or after `from` that may match: `0` with `*out` set,
/// `1` if there is none, `-1` on error.
///
/// # Safety
/// `m` live; `out` writable.
#[no_mangle]
pub unsafe extern "C" fn sfc_matcher_next(m: *const CurveMatcher, from: u64, out: *mut u64) -> i32 {
    match (*m).next(from) {
        Ok(Some(v)) => {
            *out = v;
            0
        }
        Ok(None) => 1,
        Err(e) => fail(e),
    }
}

/// Frees a matcher.
///
/// # Safety
/// `m` must be null or a matcher from [`sfc_matcher_new`], freed once.
#[no_mangle]
pub unsafe extern "C" fn sfc_matcher_free(m: *mut CurveMatcher) {
    if !m.is_null() {
        drop(Box::from_raw(m));
    }
}

fn string(s: String) -> *mut c_char {
    CString::new(s.replace('\0', " ")).unwrap_or_default().into_raw()
}

/// The curve's diagnostics, one per line: severity, kind, path and message,
/// tab-separated. Free with [`sfc_string_free`].
///
/// # Safety
/// `c` live.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_diagnostics(c: *const Curve) -> *mut c_char {
    string((*c).diagnostics())
}

/// The curve's leaves, one per line: name, min, max and cells,
/// tab-separated. Free with [`sfc_string_free`].
///
/// # Safety
/// `c` live.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_describe(c: *const Curve) -> *mut c_char {
    string((*c).describe())
}

/// The corners of the tiles that `index` falls in, one line per tiling in the
/// composition: `x y` pairs separated by tabs. Null on error. Free with
/// [`sfc_string_free`].
///
/// # Safety
/// `c` live.
#[no_mangle]
pub unsafe extern "C" fn sfc_curve_outlines(c: *const Curve, index: u64) -> *mut c_char {
    match (*c).outlines(index) {
        Ok(s) => string(s),
        Err(e) => {
            fail(e);
            ptr::null_mut()
        }
    }
}

/// Frees a string from this library.
///
/// # Safety
/// `s` must be null or a string from this library, freed once.
#[no_mangle]
pub unsafe extern "C" fn sfc_string_free(s: *mut c_char) {
    if !s.is_null() {
        drop(CString::from_raw(s));
    }
}
