//! Shared numerical building blocks for the statistical stages.

pub mod checked;
pub mod gamma_difference;
pub mod math;
pub mod normal_tail;
pub mod profile;
pub mod special;
pub mod validate;

pub use profile::{NumericProfile, numeric_profile, set_numeric_profile};
