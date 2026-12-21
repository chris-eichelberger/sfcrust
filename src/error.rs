use std::fmt;

use crate::compose::Diagnostic;

/// Errors produced by curves, dimensions and compositions.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SfcError {
    /// A precision vector is empty, has a zero entry, or exceeds 64 bits in total.
    InvalidPrecision(String),
    /// A dimension has invalid bounds or bit count.
    InvalidDimension(String),
    /// The number of coordinates or components does not match the curve.
    DimensionMismatch {
        /// Number the curve expects.
        expected: usize,
        /// Number supplied.
        actual: usize,
    },
    /// An ordinal does not fit in its dimension's precision.
    OrdinalOutOfRange {
        /// Dimension position.
        dim: usize,
        /// Offending ordinal.
        value: u64,
        /// Largest valid ordinal.
        max: u64,
    },
    /// An index does not fit in the curve's total precision.
    IndexOutOfRange {
        /// Offending index.
        index: u64,
        /// Largest valid index.
        max: u64,
    },
    /// A user-space value lies outside its dimension's bounds.
    ValueOutOfBounds {
        /// Dimension name.
        dimension: String,
        /// Offending value.
        value: f64,
        /// Lower bound.
        min: f64,
        /// Upper bound.
        max: f64,
    },
    /// A query is malformed (NaN bounds, inverted interval, empty box).
    InvalidQuery(String),
    /// Components do not fit the curve they are composed into.
    Composition(String),
    /// Strict composition rejected a curve because of warnings.
    Rejected(Vec<Diagnostic>),
    /// The index value is a dead cell: padding that no record can take.
    DeadCell(u64),
    /// A curve's index tree contradicts the curve: what [`tree::verify`](crate::tree::verify) found.
    InvalidTree(String),
    /// The operation needs a capability the curve does not offer, such as an
    /// index tree.
    Unsupported(String),
}

/// Result alias used throughout the crate.
pub type Result<T> = std::result::Result<T, SfcError>;

impl fmt::Display for SfcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPrecision(m) => write!(f, "invalid precision: {m}"),
            Self::InvalidDimension(m) => write!(f, "invalid dimension: {m}"),
            Self::DimensionMismatch { expected, actual } => {
                write!(f, "expected {expected} dimensions, got {actual}")
            }
            Self::OrdinalOutOfRange { dim, value, max } => {
                write!(f, "ordinal {value} in dimension {dim} exceeds maximum {max}")
            }
            Self::IndexOutOfRange { index, max } => {
                write!(f, "index {index} exceeds maximum {max}")
            }
            Self::ValueOutOfBounds { dimension, value, min, max } => {
                write!(f, "value {value} outside [{min}, {max}] for dimension '{dimension}'")
            }
            Self::InvalidQuery(m) => write!(f, "invalid query: {m}"),
            Self::Composition(m) => write!(f, "invalid composition: {m}"),
            Self::DeadCell(i) => write!(f, "index {i} is a dead cell that no record can take"),
            Self::InvalidTree(why) => write!(f, "invalid index tree: {why}"),
            Self::Unsupported(m) => write!(f, "unsupported: {m}"),
            Self::Rejected(ds) => {
                write!(f, "composition rejected with {} warning(s)", ds.len())?;
                for d in ds {
                    write!(f, "; {d}")?;
                }
                Ok(())
            }
        }
    }
}

impl std::error::Error for SfcError {}
