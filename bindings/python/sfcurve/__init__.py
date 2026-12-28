"""Python bindings for sfcurve, over its C ABI with ctypes (standard library only).

Curves are described in the composition spec language, for example::

    r(t:0:168:168, h(lon:-180:180:2^16, lat:-90:90:2^16))

``sfcurve_z(65536)`` and ``sfcurve_h(16)`` give the index values of LocationTech
SFCurve's ``ZCurve2D(65536)`` and ``HilbertCurve2D(16)``.

The shared library is found through the ``SFCURVE_LIB`` environment variable,
next to this package, or in the Cargo workspace's ``target/release``.
"""

from __future__ import annotations

import ctypes
import os
import sys
from pathlib import Path
from typing import Iterable, List, NamedTuple, Optional, Sequence, Tuple, Union

__all__ = [
    "Curve", "Matcher", "IndexRange", "Leaf", "Diagnostic", "SfcError",
    "INTERSECTS", "WITHIN", "USER_SPACE", "ORDINAL",
]

#: Extent predicates.
INTERSECTS, WITHIN = 0, 1
#: What a contained range promises: every record inside the query, or every
#: cell's ordinal inside the query's ordinal box (SFCurve's rule).
USER_SPACE, ORDINAL = 0, 1


class SfcError(ValueError):
    """An error reported by the library."""


class IndexRange(NamedTuple):
    lower: int
    upper: int
    contained: bool


class Leaf(NamedTuple):
    name: str
    min: float
    max: float
    cells: int


class Diagnostic(NamedTuple):
    severity: str
    kind: str
    path: str
    message: str


Box = Sequence[Tuple[float, float]]


def _library_name() -> str:
    if sys.platform == "darwin":
        return "libsfcurve_ffi.dylib"
    if sys.platform.startswith("win"):
        return "sfcurve_ffi.dll"
    return "libsfcurve_ffi.so"


def _find_library() -> str:
    explicit = os.environ.get("SFCURVE_LIB")
    if explicit:
        return explicit
    here = Path(__file__).resolve().parent
    for candidate in (here / _library_name(), here.parents[2] / "target" / "release" / _library_name()):
        if candidate.exists():
            return str(candidate)
    raise SfcError(f"cannot find {_library_name()}: build the sfcurve-ffi crate or set SFCURVE_LIB")


_lib = ctypes.CDLL(_find_library())
_P = ctypes.c_void_p
_F = ctypes.POINTER(ctypes.c_double)
_U = ctypes.POINTER(ctypes.c_uint64)
for name, args, res in [
    ("sfc_last_error", [], ctypes.c_char_p),
    ("sfc_curve_new", [ctypes.c_char_p], _P),
    ("sfc_curve_free", [_P], None),
    ("sfc_curve_leaves", [_P], ctypes.c_size_t),
    ("sfc_curve_size", [_P, _U, _U], ctypes.c_int),
    ("sfc_curve_index", [_P, _F, ctypes.c_size_t, _U], ctypes.c_int),
    ("sfc_curve_index_extent", [_P, _F, _F, ctypes.c_size_t, _U], ctypes.c_int),
    ("sfc_curve_invert", [_P, ctypes.c_uint64, _F, ctypes.c_size_t], ctypes.c_int),
    ("sfc_curve_plan", [_P, _F, _F, ctypes.c_size_t, ctypes.c_size_t, ctypes.c_int, ctypes.c_int64, ctypes.c_int,
                        ctypes.POINTER(_U), ctypes.POINTER(ctypes.c_size_t)], ctypes.c_int),
    ("sfc_ranges_free", [_U, ctypes.c_size_t], None),
    ("sfc_matcher_new", [_P, _F, _F, ctypes.c_size_t, ctypes.c_size_t, ctypes.c_int], _P),
    ("sfc_matcher_next", [_P, ctypes.c_uint64, _U], ctypes.c_int),
    ("sfc_matcher_free", [_P], None),
    ("sfc_curve_diagnostics", [_P], _P),
    ("sfc_curve_describe", [_P], _P),
    ("sfc_curve_outlines", [_P, ctypes.c_uint64], _P),
    ("sfc_string_free", [_P], None),
]:
    fn = getattr(_lib, name)
    fn.argtypes, fn.restype = args, res


def _error() -> SfcError:
    return SfcError(_lib.sfc_last_error().decode("utf-8", "replace"))


def _check(status: int) -> int:
    if status < 0:
        raise _error()
    return status


def _doubles(values: Iterable[float]):
    values = [float(v) for v in values]
    return (ctypes.c_double * max(len(values), 1))(*values), len(values)


def _take_string(p) -> str:
    try:
        return ctypes.cast(p, ctypes.c_char_p).value.decode("utf-8", "replace")
    finally:
        _lib.sfc_string_free(p)


def _boxes(query: Union[Box, Sequence[Box]]) -> List[Box]:
    """One box, as a sequence of (lo, hi) pairs, or several boxes."""
    query = list(query)
    if query and isinstance(query[0], (tuple, list)) and query[0] and isinstance(query[0][0], (int, float)):
        return [query]
    return [list(b) for b in query]


class Curve:
    """A composed space-filling curve. Use as a context manager, or call
    :meth:`close`; matchers made from it stay valid after it is closed."""

    def __init__(self, spec: str):
        self._h = _lib.sfc_curve_new(spec.encode("utf-8"))
        if not self._h:
            raise _error()
        self._n = _lib.sfc_curve_leaves(self._h)

    def close(self) -> None:
        if getattr(self, "_h", None):
            _lib.sfc_curve_free(self._h)
            self._h = None

    def __enter__(self) -> "Curve":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __del__(self) -> None:
        self.close()

    def _live(self):
        if not self._h:
            raise SfcError("the curve is closed")
        return self._h

    @property
    def leaves(self) -> List[Leaf]:
        lines = _take_string(_lib.sfc_curve_describe(self._live())).splitlines()
        return [Leaf(n, float(a), float(b), int(c)) for n, a, b, c in (line.split("\t") for line in lines)]

    @property
    def size(self) -> int:
        hi, lo = ctypes.c_uint64(), ctypes.c_uint64()
        _check(_lib.sfc_curve_size(self._live(), ctypes.byref(hi), ctypes.byref(lo)))
        return (hi.value << 64) | lo.value

    def index(self, values: Sequence[float]) -> int:
        arr, n = _doubles(values)
        out = ctypes.c_uint64()
        _check(_lib.sfc_curve_index(self._live(), arr, n, ctypes.byref(out)))
        return out.value

    def index_extent(self, extent: Box) -> int:
        """Index of a record given as one (lo, hi) pair per leaf."""
        lo, n = _doubles(e[0] for e in extent)
        hi, _ = _doubles(e[1] for e in extent)
        out = ctypes.c_uint64()
        _check(_lib.sfc_curve_index_extent(self._live(), lo, hi, n, ctypes.byref(out)))
        return out.value

    def invert(self, index: int) -> List[float]:
        out = (ctypes.c_double * self._n)()
        _check(_lib.sfc_curve_invert(self._live(), index, out, self._n))
        return list(out)

    def outlines(self, index: int) -> List[List[Tuple[float, float]]]:
        """The corners of the tiles ``index`` falls in, one polygon per tiling
        (``gosper(...)``, ``dragon(...)`` and so on) in the composition."""
        p = _lib.sfc_curve_outlines(self._live(), index)
        if not p:
            raise _error()
        return [[tuple(map(float, corner.split(" "))) for corner in line.split("\t")]
                for line in _take_string(p).splitlines()]

    def _flat(self, query):
        boxes = _boxes(query)
        lo, _ = _doubles(b[0] for box in boxes for b in box)
        hi, _ = _doubles(b[1] for box in boxes for b in box)
        return lo, hi, len(boxes)

    def ranges(self, query, predicate: int = INTERSECTS, max_ranges: Optional[int] = 1024,
               containment: int = USER_SPACE) -> List[IndexRange]:
        """Ranges covering every record matching one box or any of several.
        Bounds may be infinite. ``max_ranges=None`` plans without a cap."""
        lo, hi, boxes = self._flat(query)
        ptr, count = _U(), ctypes.c_size_t()
        _check(_lib.sfc_curve_plan(self._live(), lo, hi, self._n, boxes, predicate,
                                   0 if max_ranges is None else max_ranges, containment,
                                   ctypes.byref(ptr), ctypes.byref(count)))
        try:
            return [IndexRange(ptr[3 * i], ptr[3 * i + 1], bool(ptr[3 * i + 2])) for i in range(count.value)]
        finally:
            _lib.sfc_ranges_free(ptr, count.value)

    def matcher(self, query, predicate: int = INTERSECTS) -> "Matcher":
        lo, hi, boxes = self._flat(query)
        h = _lib.sfc_matcher_new(self._live(), lo, hi, self._n, boxes, predicate)
        if not h:
            raise _error()
        return Matcher(h)

    @property
    def diagnostics(self) -> List[Diagnostic]:
        lines = _take_string(_lib.sfc_curve_diagnostics(self._live())).splitlines()
        return [Diagnostic(*line.split("\t", 3)) for line in lines]


class Matcher:
    """Skip-scan: the next index at or after a value that may hold a match."""

    def __init__(self, handle):
        self._h = handle

    def next(self, start: int) -> Optional[int]:
        if not self._h:
            raise SfcError("the matcher is closed")
        out = ctypes.c_uint64()
        status = _check(_lib.sfc_matcher_next(self._h, start, ctypes.byref(out)))
        return out.value if status == 0 else None

    def may_match(self, index: int) -> bool:
        return self.next(index) == index

    def close(self) -> None:
        if getattr(self, "_h", None):
            _lib.sfc_matcher_free(self._h)
            self._h = None

    def __enter__(self) -> "Matcher":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __del__(self) -> None:
        self.close()
