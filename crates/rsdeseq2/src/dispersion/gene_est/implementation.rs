//! Private implementation behind the stable public module API.
//!
//! The source is split by workflow so the public module can stay small
//! while preserving existing paths through re-exports.

use crate::normalization::{
    validate_normalization_factor_matrix, validate_normalization_factor_value,
    validate_size_factor_values,
};
use crate::numeric::checked::{self, CheckedExt};
use rayon::prelude::*;

// Public options, inputs, outputs, and private diagnostics types.
mod types;
pub use types::*;

// Linear-mu and GLM-mu gene-wise estimation entry points.
mod estimate;
pub use estimate::*;

// Initial estimates and dispatch to the dispersion solvers.
mod fit;
pub use fit::*;

mod compatible;
mod grid;
pub use grid::grid_search_dispersion;
pub(crate) use grid::grid_search_dispersion_with_scratch;
mod root;

// Negative-binomial likelihood kernels and derivatives.
mod converged_likelihood;
mod count_cache;
mod distinct_counts;
mod likelihood;
mod portable_sums;
pub use likelihood::*;

// Cox-Reid adjustment and derivative helpers.
mod cox_reid;
pub use cox_reid::*;

// Dispersion prior and posterior objective helpers.
mod posterior;
pub use posterior::*;

// Validation, compaction, and checked numeric helpers.
mod validation;
use validation::*;

// Unit tests for gene-wise dispersion numeric checks.
#[cfg(test)]
mod tests;
