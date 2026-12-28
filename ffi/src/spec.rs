//! The composition spec language, shared by every binding.
//!
//! ```text
//! curve    := family "(" item ("," item)* ")" | sfcurve
//! family   := "z" | "h" | "r" | "p"          Z-order, compact Hilbert, row-major, Peano
//! sfcurve  := "sfcurve_z" "(" cells ")" | "sfcurve_h" "(" bits ")"
//! item     := curve | extent | tiling | extremes | dim
//! extent   := "xz" "(" dim ("," dim)* ")"    boxes over the dims, in XZ order
//! tiling   := system "(" levels "," dim "," dim ")"
//! system   := "hexagon" | "gosper" | "twindragon" | "dragon" | "triangle" | "sierpinski"
//! extremes := "runnerup" "(" dim ("," dim)* ")"
//! dim      := name ":" number ":" number ":" cells
//!           | name ":" "[" number ("," number)* "]"
//! cells    := integer | integer "^" integer
//! ```
//!
//! For example `r(t:0:168:168, h(lon:-180:180:2^16, lat:-90:90:2^16))`.
//! Whitespace between tokens is ignored.
//!
//! A tiling has `levels` subdivisions; its dimensions' cells are the fine grid
//! that values are rounded to, not the tiles. The second form of a dimension
//! gives the thresholds where its levels start, in place of equal cells, as in
//! `r(day:0:365:365, runnerup(cpu:[90,99], errors:[10,100,1000]))`.
//!
//! `sfcurve_z(65536)` and `sfcurve_h(16)` are LocationTech SFCurve's
//! `ZCurve2D(65536)` and `HilbertCurve2D(16)`, with the same index values. Each
//! has two dimensions, `lon` and `lat`, in degrees.
//!
//! A tiling or extremes may also stand alone as the whole spec, as in
//! `gosper(5, x:0:1:2^20, y:0:1:2^20)`.

use sfcurve::compat;
use sfcurve::compose::{Component, ComposedCurve, Extent, Extremes, Tiling};
use sfcurve::{Dimension, TileSystem};

/// Parses a spec into a composed curve, or explains where it went wrong.
pub fn parse(spec: &str) -> Result<ComposedCurve, String> {
    let mut p = Parser { s: spec.as_bytes(), at: 0 };
    let word = p.word();
    let alone = word == "runnerup" || word.parse::<TileSystem>().is_ok();
    p.at = 0;
    let curve = if alone {
        // A row-major curve over one component keeps its index.
        ComposedCurve::row_major(vec![p.item()?]).map_err(|e| p.error(&e.to_string()))?
    } else {
        p.curve()?
    };
    p.space();
    if p.at != p.s.len() {
        return Err(p.error("unexpected text after the curve"));
    }
    Ok(curve)
}

struct Parser<'a> {
    s: &'a [u8],
    at: usize,
}

impl Parser<'_> {
    fn error(&self, what: &str) -> String {
        format!("{what} at position {}", self.at)
    }

    fn space(&mut self) {
        while self.s.get(self.at).is_some_and(u8::is_ascii_whitespace) {
            self.at += 1;
        }
    }

    fn eat(&mut self, c: u8) -> bool {
        self.space();
        if self.s.get(self.at) == Some(&c) {
            self.at += 1;
            true
        } else {
            false
        }
    }

    fn expect(&mut self, c: u8) -> Result<(), String> {
        if self.eat(c) {
            Ok(())
        } else {
            Err(self.error(&format!("expected '{}'", c as char)))
        }
    }

    fn word(&mut self) -> &str {
        self.space();
        let start = self.at;
        while self.s.get(self.at).is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_') {
            self.at += 1;
        }
        std::str::from_utf8(&self.s[start..self.at]).unwrap_or("")
    }

    fn number(&mut self) -> Result<f64, String> {
        self.space();
        let start = self.at;
        while self.s.get(self.at).is_some_and(|c| c.is_ascii_digit() || b"+-.eE".contains(c)) {
            self.at += 1;
        }
        let text = std::str::from_utf8(&self.s[start..self.at]).unwrap_or("");
        text.parse().map_err(|_| self.error(&format!("expected a number, found '{text}'")))
    }

    fn integer(&mut self) -> Result<u64, String> {
        self.space();
        let start = self.at;
        while self.s.get(self.at).is_some_and(u8::is_ascii_digit) {
            self.at += 1;
        }
        let text = std::str::from_utf8(&self.s[start..self.at]).unwrap_or("");
        text.parse().map_err(|_| self.error(&format!("expected an integer, found '{text}'")))
    }

    fn cells(&mut self) -> Result<u64, String> {
        let base = self.integer()?;
        if !self.eat(b'^') {
            return Ok(base);
        }
        let exp = self.integer()?;
        u32::try_from(exp)
            .ok()
            .and_then(|e| base.checked_pow(e))
            .ok_or_else(|| self.error(&format!("{base}^{exp} does not fit in 64 bits")))
    }

    fn dim_after_name(&mut self, name: &str) -> Result<Dimension, String> {
        self.expect(b':')?;
        let dim = if self.eat(b'[') {
            let mut thresholds = vec![self.number()?];
            while self.eat(b',') {
                thresholds.push(self.number()?);
            }
            self.expect(b']')?;
            Dimension::with_levels(name, &thresholds)
        } else {
            let min = self.number()?;
            self.expect(b':')?;
            let max = self.number()?;
            self.expect(b':')?;
            Dimension::with_cells(name, min, max, self.cells()?)
        };
        dim.map_err(|e| self.error(&format!("dimension '{name}': {e}")))
    }

    /// Dimensions in parentheses.
    fn dims(&mut self) -> Result<Vec<Dimension>, String> {
        self.expect(b'(')?;
        let mut dims = Vec::new();
        loop {
            let name = self.word().to_string();
            dims.push(self.dim_after_name(&name)?);
            if !self.eat(b',') {
                self.expect(b')')?;
                return Ok(dims);
            }
        }
    }

    fn items(&mut self) -> Result<Vec<Component>, String> {
        self.expect(b'(')?;
        let mut items = vec![self.item()?];
        while self.eat(b',') {
            items.push(self.item()?);
        }
        self.expect(b')')?;
        Ok(items)
    }

    fn tiling(&mut self, system: TileSystem) -> Result<Tiling, String> {
        self.expect(b'(')?;
        let levels = self.integer()?;
        let levels = u32::try_from(levels).map_err(|_| self.error("too many levels"))?;
        let mut dim = || {
            self.expect(b',')?;
            let name = self.word().to_string();
            self.dim_after_name(&name)
        };
        let (x, y) = (dim()?, dim()?);
        self.expect(b')')?;
        Tiling::new(system, levels, x, y).map_err(|e| self.error(&e.to_string()))
    }

    fn item(&mut self) -> Result<Component, String> {
        let start = self.at;
        let word = self.word().to_string();
        if word.is_empty() {
            return Err(self.error("expected a curve, an extent or a dimension"));
        }
        self.space();
        match self.s.get(self.at) {
            Some(b'(') if word == "xz" => {
                let dims = self.dims()?;
                Ok(Extent::new(dims).map_err(|e| self.error(&format!("extent: {e}")))?.into())
            }
            Some(b'(') if word == "runnerup" => {
                let dims = self.dims()?;
                Ok(Extremes::new(dims).map_err(|e| self.error(&format!("runnerup: {e}")))?.into())
            }
            Some(b'(') => match word.parse::<TileSystem>() {
                Ok(system) => Ok(self.tiling(system)?.into()),
                Err(_) => {
                    self.at = start;
                    Ok(self.curve()?.into())
                }
            },
            _ => Ok(self.dim_after_name(&word)?.into()),
        }
    }

    /// A curve with SFCurve's index values, from its resolution.
    fn sfcurve(&mut self, name: &str) -> Result<ComposedCurve, String> {
        self.expect(b'(')?;
        let resolution = self.cells()?;
        self.expect(b')')?;
        // Both curves refuse resolutions far below this.
        let resolution = u32::try_from(resolution).unwrap_or(u32::MAX);
        let curve = match name {
            "sfcurve_z" => compat::ZCurve2D::new(resolution).map(compat::ZCurve2D::into_composed),
            _ => compat::HilbertCurve2D::new(resolution).map(compat::HilbertCurve2D::into_composed),
        };
        curve.map_err(|e| self.error(&format!("{name}: {e}")))
    }

    fn curve(&mut self) -> Result<ComposedCurve, String> {
        let family = self.word().to_string();
        if family == "sfcurve_z" || family == "sfcurve_h" {
            return self.sfcurve(&family);
        }
        let build = match family.as_str() {
            "z" => ComposedCurve::z_order,
            "h" => ComposedCurve::hilbert,
            "r" => ComposedCurve::row_major,
            "p" => ComposedCurve::peano,
            other => {
                return Err(self.error(&format!("unknown curve family '{other}': use z, h, r or p, sfcurve_z or sfcurve_h, a tile system or runnerup")))
            }
        };
        let items = self.items()?;
        build(items).map_err(|e| self.error(&format!("{family}(...): {e}")))
    }
}

#[cfg(test)]
mod tests {
    use super::parse;

    #[test]
    fn parses_nested_compositions_and_extents() {
        let c = parse("z(t:0:168:168, h(lon:-180:180:2^16, lat:-90:90:2^16))").unwrap();
        assert_eq!(c.leaf_count(), 3);
        assert_eq!(c.size(), 168 << 32);
        let e = parse(" r( week : 0 : 1e3 : 2^4 , xz( x:0:1:2^3, y:0:1:8 ) ) ").unwrap();
        assert_eq!(e.leaf_count(), 3);
        let p = parse("p(x:0:1:3^4,y:0:1:81)").unwrap();
        assert_eq!(p.size(), 81 * 81);
        let g = parse(" gosper( 5, x:0:1:2^12, y:0:1:2^12 )").unwrap();
        assert_eq!((g.size(), g.leaf_count()), (7u128.pow(5), 2));
        let t = parse("z(t:0:24:16, dragon(8, x:0:1:2^10, y:0:1:2^10))").unwrap();
        assert_eq!((t.size(), t.leaf_count()), (1 << 12, 3));
        let x = parse("runnerup( cpu:[90, 99], errors : [1e1,100,1000], lag:[-5] )").unwrap();
        assert_eq!((x.size(), x.leaf_count()), (14, 3));
        assert_eq!(x.leaves()[1].thresholds(), Some(&[10.0, 100.0, 1000.0][..]));
        let d = parse("r(day:0:365:365, runnerup(cpu:[90,99], errors:[10,100,1000]))").unwrap();
        assert_eq!((d.size(), d.leaf_count()), (365 * 12, 3));
        // Levels work wherever a dimension does, such as quantiles on a Hilbert curve.
        assert_eq!(parse("h(price:[1,5,20], qty:[2,10,50])").unwrap().size(), 16);
    }

    #[test]
    fn parses_sfcurves_curves() {
        for (spec, index) in [("sfcurve_z(65536)", 817991095), (" sfcurve_z( 2^16 ) ", 817991095), ("sfcurve_h(16)", 1976972476)] {
            let c = parse(spec).unwrap();
            assert_eq!(c.index(&[-77.0365, 38.8977]).unwrap(), index, "{spec}");
        }
        let c = parse("r(hour:0:168:168, sfcurve_h(16))").unwrap();
        assert_eq!(c.leaves().iter().map(|d| d.name()).collect::<Vec<_>>(), ["hour", "lon", "lat"]);
        assert_eq!(c.index(&[2.5, -77.0365, 38.8977]).unwrap(), (2 << 32) + 1976972476);
    }

    #[test]
    fn explains_errors() {
        for (spec, needle) in [
            ("q(x:0:1:4)", "unknown curve family 'q'"),
            ("z(x:0:1:4", "expected ')'"),
            ("z(x:0:1)", "expected ':'"),
            ("z(x:a:1:4)", "expected a number"),
            ("z(x:0:1:1)", "dimension 'x'"),
            ("z(x:0:1:2^99)", "does not fit"),
            ("z(xz(x:0:1:4, y:0:1:8))", "extent"),
            ("z(x:0:1:4) extra", "unexpected text"),
            ("", "unknown curve family ''"),
            ("gosper(x:0:1:4, y:0:1:4)", "expected an integer"),
            ("gosper(3, x:0:1:2^10)", "expected ','"),
            ("gosper(6, x:0:1:4, y:0:1:4)", "needs a grid of at least"),
            ("z(t:0:1:4, dragon(99, x:0:1:4, y:0:1:4))", "2 to 64 levels"),
            ("sfcurve_z(0)", "1 to 2147483647 cells"),
            ("sfcurve_z(2^40)", "1 to 2147483647 cells"),
            ("sfcurve_h(33)", "1 to 32 bits"),
            ("sfcurve_h(x:0:1:4)", "expected an integer"),
            ("runnerup(x:[1])", "runnerup: "),
            ("runnerup(x:[1], y:[2,1])", "rising order"),
            ("runnerup(x:[1], y:[2 3])", "expected ']'"),
            ("r(runnerup(x:[1], y:[]))", "expected a number"),
            ("gosper(3, x:[1,2], y:0:1:2^10)", "evenly spaced"),
        ] {
            let err = parse(spec).unwrap_err();
            assert!(err.contains(needle), "{spec}: {err}");
        }
    }
}
