//! Imports for the standard analysis example.
//!
//! Use [`DeseqBuilder::run`] with an [`Analysis`] and a [`DesignMatrix`].
//! Use [`ResultColumn`] to choose a coefficient or contrast. Individual stages
//! and options are available through their documented modules.

pub use crate::core::{Analysis, DeseqBuilder, ResultColumn};
pub use crate::design::DesignMatrix;
