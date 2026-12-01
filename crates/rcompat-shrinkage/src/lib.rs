//! R-compatible empirical-Bayes shrinkage: ashr-style mixture posteriors
//! and apeglm-style heavy-tailed posteriors.
//!
//! Part of the rcompat series; used by `rsdeseq2` as `rsdeseq2::shrinkage`.
//! Errors are [`Error`].

#![cfg_attr(not(test), deny(clippy::unwrap_used, clippy::expect_used))]
#![deny(unsafe_code, clippy::undocumented_unsafe_blocks)]

pub mod shrinkage;

pub mod errors;
pub use errors::Error;
pub use rcompat_numeric::Precision;

// The shrinkage sources use `crate::<module>` paths for these modules.
pub(crate) use rcompat_formula::design;
pub(crate) use rcompat_numeric::{math, matrix, numeric, probability};
