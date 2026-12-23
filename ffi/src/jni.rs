//! JNI exports for `org.eichelberger.sfcurve.Native`, written against the
//! JNI function table directly (no third-party crate). Handles are boxed
//! pointers passed as `long`; failures throw `IllegalArgumentException`.
//! Strings cross as modified UTF-8, which equals UTF-8 except for NUL and
//! characters outside the Basic Multilingual Plane.

use std::ffi::{c_char, c_void, CStr, CString};
use std::ptr;

use crate::{flatten, Curve, CurveMatcher, Query};

type JObject = *mut c_void;
/// A `JNIEnv*`: a pointer to the pointer to the function table.
type Env = *mut *const *const c_void;

// Function-table indices from the JNI specification (jni.h).
const FIND_CLASS: usize = 6;
const THROW_NEW: usize = 14;
const NEW_STRING_UTF: usize = 167;
const GET_STRING_UTF_CHARS: usize = 169;
const RELEASE_STRING_UTF_CHARS: usize = 170;
const GET_ARRAY_LENGTH: usize = 171;
const NEW_LONG_ARRAY: usize = 180;
const NEW_DOUBLE_ARRAY: usize = 182;
const GET_DOUBLE_ARRAY_REGION: usize = 206;
const SET_LONG_ARRAY_REGION: usize = 212;
const SET_DOUBLE_ARRAY_REGION: usize = 214;

/// The function at `index` of the environment's table, as type `F`.
///
/// # Safety
/// `env` must be a live `JNIEnv*` and `F` the function's exact type.
unsafe fn func<F: Copy>(env: Env, index: usize) -> F {
    let table: *const *const c_void = *env;
    let f: *const c_void = *table.add(index);
    std::mem::transmute_copy(&f)
}

unsafe fn throw(env: Env, message: &str) {
    let find: extern "system" fn(Env, *const c_char) -> JObject = func(env, FIND_CLASS);
    let throw_new: extern "system" fn(Env, JObject, *const c_char) -> i32 = func(env, THROW_NEW);
    let class = find(env, b"java/lang/IllegalArgumentException\0".as_ptr().cast());
    if !class.is_null() {
        let msg = CString::new(message.replace('\0', " ")).unwrap_or_default();
        throw_new(env, class, msg.as_ptr());
    }
}

unsafe fn string_in(env: Env, s: JObject) -> Result<String, String> {
    if s.is_null() {
        return Err("the spec is null".into());
    }
    let get: extern "system" fn(Env, JObject, *mut u8) -> *const c_char = func(env, GET_STRING_UTF_CHARS);
    let release: extern "system" fn(Env, JObject, *const c_char) = func(env, RELEASE_STRING_UTF_CHARS);
    let chars = get(env, s, ptr::null_mut());
    if chars.is_null() {
        return Err("could not read the string".into());
    }
    let out = CStr::from_ptr(chars).to_string_lossy().into_owned();
    release(env, s, chars);
    Ok(out)
}

unsafe fn string_out(env: Env, s: &str) -> JObject {
    let new: extern "system" fn(Env, *const c_char) -> JObject = func(env, NEW_STRING_UTF);
    let c = CString::new(s.replace('\0', " ")).unwrap_or_default();
    new(env, c.as_ptr())
}

unsafe fn doubles_in(env: Env, a: JObject) -> Result<Vec<f64>, String> {
    if a.is_null() {
        return Err("an array is null".into());
    }
    let len: extern "system" fn(Env, JObject) -> i32 = func(env, GET_ARRAY_LENGTH);
    let region: extern "system" fn(Env, JObject, i32, i32, *mut f64) = func(env, GET_DOUBLE_ARRAY_REGION);
    let n = len(env, a);
    let mut v = vec![0.0; n as usize];
    region(env, a, 0, n, v.as_mut_ptr());
    Ok(v)
}

unsafe fn longs_out(env: Env, v: &[u64]) -> JObject {
    let new: extern "system" fn(Env, i32) -> JObject = func(env, NEW_LONG_ARRAY);
    let set: extern "system" fn(Env, JObject, i32, i32, *const i64) = func(env, SET_LONG_ARRAY_REGION);
    let a = new(env, v.len() as i32);
    if !a.is_null() {
        set(env, a, 0, v.len() as i32, v.as_ptr().cast());
    }
    a
}

unsafe fn doubles_out(env: Env, v: &[f64]) -> JObject {
    let new: extern "system" fn(Env, i32) -> JObject = func(env, NEW_DOUBLE_ARRAY);
    let set: extern "system" fn(Env, JObject, i32, i32, *const f64) = func(env, SET_DOUBLE_ARRAY_REGION);
    let a = new(env, v.len() as i32);
    if !a.is_null() {
        set(env, a, 0, v.len() as i32, v.as_ptr());
    }
    a
}

/// Runs `f`, throwing its error into Java and returning `fallback`.
unsafe fn guard<T>(env: Env, fallback: T, f: impl FnOnce() -> Result<T, String>) -> T {
    match f() {
        Ok(v) => v,
        Err(e) => {
            throw(env, &e);
            fallback
        }
    }
}

unsafe fn curve<'a>(handle: i64) -> Result<&'a Curve, String> {
    (handle as *const Curve).as_ref().ok_or_else(|| "the curve is closed".to_string())
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_newCurve(env: Env, _: JObject, spec: JObject) -> i64 {
    guard(env, 0, || Ok(Box::into_raw(Box::new(Curve::new(&string_in(env, spec)?)?)) as i64))
}

/// # Safety
/// Called by the JVM with a handle from `newCurve`, once.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_freeCurve(_: Env, _: JObject, c: i64) {
    if c != 0 {
        drop(Box::from_raw(c as *mut Curve));
    }
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_leaves(env: Env, _: JObject, c: i64) -> i32 {
    guard(env, 0, || Ok(curve(c)?.leaves() as i32))
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_size(env: Env, _: JObject, c: i64) -> JObject {
    guard(env, ptr::null_mut(), || {
        let size = curve(c)?.size();
        Ok(longs_out(env, &[(size >> 64) as u64, size as u64]))
    })
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_index(env: Env, _: JObject, c: i64, values: JObject) -> i64 {
    guard(env, 0, || Ok(curve(c)?.index(&doubles_in(env, values)?)? as i64))
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_indexExtent(
    env: Env,
    _: JObject,
    c: i64,
    lo: JObject,
    hi: JObject,
) -> i64 {
    guard(env, 0, || Ok(curve(c)?.index_extent(&doubles_in(env, lo)?, &doubles_in(env, hi)?)? as i64))
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_invert(env: Env, _: JObject, c: i64, index: i64) -> JObject {
    guard(env, ptr::null_mut(), || Ok(doubles_out(env, &curve(c)?.invert(index as u64)?)))
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_plan(
    env: Env,
    _: JObject,
    c: i64,
    lo: JObject,
    hi: JObject,
    boxes: i32,
    predicate: i32,
    max_ranges: i64,
    containment: i32,
) -> JObject {
    guard(env, ptr::null_mut(), || {
        let curve = curve(c)?;
        let (lo, hi) = (doubles_in(env, lo)?, doubles_in(env, hi)?);
        let q = Query { lo: &lo, hi: &hi, leaves: curve.leaves(), boxes: boxes.max(0) as usize };
        Ok(longs_out(env, &flatten(&curve.plan(&q, predicate, max_ranges, containment)?)))
    })
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_newMatcher(
    env: Env,
    _: JObject,
    c: i64,
    lo: JObject,
    hi: JObject,
    boxes: i32,
    predicate: i32,
) -> i64 {
    guard(env, 0, || {
        let curve = curve(c)?;
        let (lo, hi) = (doubles_in(env, lo)?, doubles_in(env, hi)?);
        let q = Query { lo: &lo, hi: &hi, leaves: curve.leaves(), boxes: boxes.max(0) as usize };
        Ok(Box::into_raw(Box::new(curve.matcher(&q, predicate)?)) as i64)
    })
}

/// # Safety
/// Called by the JVM; `out` must be a `long[]` of length at least 1.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_matcherNext(
    env: Env,
    _: JObject,
    m: i64,
    from: i64,
    out: JObject,
) -> u8 {
    guard(env, 0, || {
        let m = (m as *const CurveMatcher).as_ref().ok_or("the matcher is closed")?;
        match m.next(from as u64)? {
            Some(v) => {
                // An array too short makes the JVM throw on return.
                let set: extern "system" fn(Env, JObject, i32, i32, *const i64) = func(env, SET_LONG_ARRAY_REGION);
                set(env, out, 0, 1, &(v as i64));
                Ok(1)
            }
            None => Ok(0),
        }
    })
}

/// # Safety
/// Called by the JVM with a handle from `newMatcher`, once.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_freeMatcher(_: Env, _: JObject, m: i64) {
    if m != 0 {
        drop(Box::from_raw(m as *mut CurveMatcher));
    }
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_diagnostics(env: Env, _: JObject, c: i64) -> JObject {
    guard(env, ptr::null_mut(), || Ok(string_out(env, &curve(c)?.diagnostics())))
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_describe(env: Env, _: JObject, c: i64) -> JObject {
    guard(env, ptr::null_mut(), || Ok(string_out(env, &curve(c)?.describe())))
}

/// # Safety
/// Called by the JVM.
#[no_mangle]
pub unsafe extern "system" fn Java_org_eichelberger_sfcurve_Native_outlines(
    env: Env,
    _: JObject,
    c: i64,
    index: i64,
) -> JObject {
    guard(env, ptr::null_mut(), || Ok(string_out(env, &curve(c)?.outlines(index as u64)?)))
}
