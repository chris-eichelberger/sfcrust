//! Soft checks on composition structure.

use std::collections::HashSet;
use std::fmt;

use super::{Component, ComposedCurve, Kind};
use crate::curve::CurveFamily;

/// How serious a diagnostic is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Severity {
    /// Worth knowing; never rejected by strict mode.
    Info,
    /// Likely a mistake or a performance trap; rejected by strict mode.
    Warning,
}

/// What a diagnostic is about.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum DiagnosticKind {
    /// A curve with a single component: an extra level that reorders nothing.
    RedundantNesting,
    /// A multi-dimensional row-major curve nested inside another curve. Its
    /// index splits any box query that does not span its trailing dimensions
    /// into many disjoint runs, which the parent then sees as a fragmented
    /// query on one of its dimensions.
    RowMajorInterior,
    /// Component precisions of a Z-order or Hilbert curve differ by more than
    /// a factor of two. The top `max - min` levels then order only the widest
    /// components, so locality approaches row-major order.
    PrecisionImbalance {
        /// Narrowest component, in bits of resolution.
        min: u32,
        /// Widest component, in bits of resolution.
        max: u32,
    },
    /// The same dimension name appears more than once in the tree.
    DuplicateDimension(String),
    /// A nested curve whose tree does not split in the parent's radix. Plans
    /// stay exact, but each classification of the slot goes through the
    /// child's interval oracle.
    MisalignedSlot,
    /// A slot padded to a power of the parent's radix: index values that no
    /// record can take, in thousandths of the slot's padded range.
    DeadCells {
        /// Dead share of the slot, in thousandths.
        per_mille: u32,
    },
    /// A curve without an index tree: planned soundly, but only through its
    /// own ranges.
    OpaqueSubtree,
    /// An extent component: records are boxes stored in overlapping XZ
    /// elements, so a plan covers every element that may hold a match and
    /// ranges not marked contained need a residual filter.
    BoundingRegions,
    /// A tiling component whose tiles do not all lie in its dimensions'
    /// rectangle: index values no record can take, in thousandths. They cost
    /// index space but no reads.
    DeadTiles {
        /// Dead share of the tiles, by area, in thousandths.
        per_mille: u32,
    },
    /// For a query profile given to
    /// [`ComposedCurve::diagnose`](super::ComposedCurve::diagnose): the static
    /// model predicts this many times the ranges of a flat Z-order
    /// interleave of the same leaves.
    RangeAmplification {
        /// Predicted ratio, rounded.
        factor: u64,
    },
}

/// A finding about a composition.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Diagnostic {
    /// Severity.
    pub severity: Severity,
    /// Category.
    pub kind: DiagnosticKind,
    /// Location in the tree: `$` is the root, `$.1.0` the first component of
    /// its second component.
    pub path: String,
    /// Explanation.
    pub message: String,
}

impl fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let level = match self.severity {
            Severity::Info => "info",
            Severity::Warning => "warning",
        };
        write!(f, "{level} at {}: {}", self.path, self.message)
    }
}

pub(super) fn analyze(root: &ComposedCurve) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    visit(root, "$", true, &mut HashSet::new(), &mut out);
    out
}

fn visit(node: &ComposedCurve, path: &str, is_root: bool, names: &mut HashSet<String>, out: &mut Vec<Diagnostic>) {
    let family = node.family();
    let components = node.components();
    let mut warn = |kind, message: String| {
        out.push(Diagnostic { severity: Severity::Warning, kind, path: path.to_string(), message })
    };

    match node.kind() {
        Kind::Opaque { .. } => warn(
            DiagnosticKind::OpaqueSubtree,
            format!("{} curve has no index tree, so it is planned only through its own ranges", family.name()),
        ),
        Kind::Transform { curve, aligned } => {
            for (j, (c, padded)) in components.iter().zip(curve.cardinalities()).enumerate() {
                if c.cardinality() < padded {
                    let per_mille = ((padded - c.cardinality()) * 1000 / padded) as u32;
                    warn(
                        DiagnosticKind::DeadCells { per_mille },
                        format!(
                            "slot {j} holds {} values padded to {padded}; {per_mille} per mille of its index values are dead",
                            c.cardinality()
                        ),
                    );
                }
                let oracle = match c {
                    Component::Curve(child) => !aligned[j] && !matches!(child.kind(), Kind::Opaque { .. }),
                    Component::Extent(_) => true,
                    Component::Tiling(_) => !aligned[j],
                    Component::Dimension(_) => false,
                };
                if oracle {
                    warn(
                        DiagnosticKind::MisalignedSlot,
                        format!(
                            "slot {j} does not split in the radix of its {} parent; it is planned through its interval oracle, and a Z-order or row-major parent would align it",
                            family.name()
                        ),
                    );
                }
            }
        }
        Kind::Combinator { .. } => {}
    }

    // A curve over one tiling is how a tiling is used on its own.
    if components.len() == 1 && !(is_root && matches!(components[0], Component::Tiling(_))) {
        warn(
            DiagnosticKind::RedundantNesting,
            format!("{} curve has a single component and reorders nothing", family.name()),
        );
    }
    if !is_root && family == CurveFamily::RowMajor && components.len() > 1 {
        warn(
            DiagnosticKind::RowMajorInterior,
            "nested row-major curve fragments box queries into many index runs for its parent".into(),
        );
    }
    if matches!(family, CurveFamily::ZOrder | CurveFamily::CompactHilbert | CurveFamily::Peano) && components.len() > 1 {
        let bits = components.iter().map(Component::resolution_bits);
        let (min, max) = (bits.clone().min().unwrap_or(0), bits.max().unwrap_or(0));
        if max > 2 * min {
            warn(
                DiagnosticKind::PrecisionImbalance { min, max },
                format!(
                    "component precisions range from {min} to {max} bits; the top {} levels of this {} curve order only the widest components",
                    max - min,
                    family.name()
                ),
            );
        }
    }

    for (j, component) in components.iter().enumerate() {
        let child_path = format!("{path}.{j}");
        match component {
            Component::Dimension(d) => {
                if !names.insert(d.name().to_string()) {
                    out.push(Diagnostic {
                        severity: Severity::Warning,
                        kind: DiagnosticKind::DuplicateDimension(d.name().to_string()),
                        path: child_path,
                        message: format!("dimension '{}' appears more than once", d.name()),
                    });
                }
            }
            Component::Curve(child) => visit(child, &child_path, false, names, out),
            Component::Tiling(t) => {
                for d in t.dimensions() {
                    if !names.insert(d.name().to_string()) {
                        out.push(Diagnostic {
                            severity: Severity::Warning,
                            kind: DiagnosticKind::DuplicateDimension(d.name().to_string()),
                            path: child_path.clone(),
                            message: format!("dimension '{}' appears more than once", d.name()),
                        });
                    }
                }
                let share = 1.0 - t.curve().live_cells() / t.curve().size() as f64;
                let per_mille = (share * 1000.0).round().max(0.0) as u32;
                if per_mille > 0 {
                    out.push(Diagnostic {
                        severity: Severity::Info,
                        kind: DiagnosticKind::DeadTiles { per_mille },
                        path: child_path,
                        message: format!(
                            "{} tiles do not form a rectangle; about {per_mille} per mille of them lie outside the dimensions' ranges",
                            t.curve().system()
                        ),
                    });
                }
            }
            Component::Extent(e) => {
                for d in e.dimensions() {
                    if !names.insert(d.name().to_string()) {
                        out.push(Diagnostic {
                            severity: Severity::Warning,
                            kind: DiagnosticKind::DuplicateDimension(d.name().to_string()),
                            path: child_path.clone(),
                            message: format!("dimension '{}' appears more than once", d.name()),
                        });
                    }
                }
                out.push(Diagnostic {
                    severity: Severity::Info,
                    kind: DiagnosticKind::BoundingRegions,
                    path: child_path,
                    message: format!(
                        "extent over {} dimensions stores boxes in overlapping XZ elements; ranges not marked contained need a residual filter",
                        e.dimensions().len()
                    ),
                });
            }
        }
    }
}
