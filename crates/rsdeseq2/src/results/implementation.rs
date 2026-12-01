//! Private implementation behind the stable public module API.
//!
//! The source is split by workflow so the public module can stay small
//! while preserving existing paths through re-exports.

// Result row, table, metadata, and beta-prior workflow types.
#[path = "implementation/types.rs"]
mod types;
pub use types::*;

// Shared adjusted/public and deferred/private row construction.
#[path = "implementation/row_builders.rs"]
mod row_builders;
pub use row_builders::*;

// Core Wald builders and caller-supplied expanded beta-prior workflows.
#[path = "implementation/beta_prior_core.rs"]
mod beta_prior_core;
pub use beta_prior_core::*;

// Cook's replacement merge and formula offset helpers.
#[path = "implementation/cooks_replacement.rs"]
mod cooks_replacement;
use cooks_replacement::attach_cooks_to_results;
pub(crate) use cooks_replacement::{
    ReplacementResultKind, formula_normalization_factor_offsets, formula_size_factor_offsets,
    merge_replacement_refit_results,
};

// Cook filtering and explicit adjustment updates.
#[path = "implementation/wald_lrt.rs"]
mod wald_lrt;
pub use wald_lrt::*;

// Validation, column assembly, and result metadata descriptions.
#[path = "implementation/metadata_validation.rs"]
mod metadata_validation;
use metadata_validation::*;
