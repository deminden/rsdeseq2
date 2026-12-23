//! DESeq2-compatible RNA-seq differential expression in Rust.
//!
//! The library provides normalization, dispersion estimation, negative-binomial
//! GLMs, Wald and likelihood-ratio tests, contrasts, Cook's diagnostics and
//! replacement/refitting, independent filtering, transformations and supported
//! normal, ashr and apeglm shrinkage. The CLI and optional R interface share
//! this numerical core; standalone Rust execution requires no R runtime.
//!
//! Start with [`prelude`] and [`core::DeseqBuilder`]. Individual statistical
//! stages are available through their public modules. Compatibility is bounded
//! by the documented workflow contracts; the complete Bioconductor object API
//! is outside scope. See the repository's compatibility and testing guides for
//! supported settings and independent reference validation.

#![cfg_attr(not(test), deny(clippy::unwrap_used, clippy::expect_used))]
#![deny(unsafe_code, clippy::undocumented_unsafe_blocks)]

// Compile the README example as a doctest.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

pub(crate) mod all_zero;
#[cfg(feature = "cli")]
pub mod cli;
pub mod contrasts;
/// Cook's distances, outlier cutoffs and outlier replacement with refits.
pub mod cooks;
pub mod core;
pub use rcompat_formula::design;
/// Per-gene fit diagnostics and their tabular exports.
pub mod diagnostics;
pub mod dispersion;
pub mod errors;
/// DESeq2's independent filtering on the mean of normalized counts.
mod filtering;
pub mod glm;
pub mod independent_filtering;
pub mod io;
pub mod math;
pub mod matrix;
/// Benjamini-Hochberg adjustment as R's `p.adjust(method = "BH")`.
pub mod multiple_testing;
/// Size factors, normalization factors, offsets and base means.
pub mod normalization;
#[cfg(test)]
#[allow(unsafe_code)]
mod test_allocations;
pub use numeric::{NumericProfile, numeric_profile, set_numeric_profile};
pub(crate) use rcompat_numeric::numeric;
/// Shared option enums (dispersion trend type, test type, size-factor method).
pub mod options;
pub use options::Precision;
mod parallel;
pub mod prelude;
pub(crate) use rcompat_numeric::probability;
pub mod results;
#[cfg(feature = "shrinkage")]
pub use rcompat_shrinkage::shrinkage;
pub mod transform;

pub use crate::errors::DeseqError;
