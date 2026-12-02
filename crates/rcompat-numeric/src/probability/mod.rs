//! Standalone probability primitives shared by inference and row policy.

mod digamma;
mod f_quantile;
mod gamma;
mod normal;
pub mod quadrature;
mod student_t;

pub use crate::numeric::elementary::log1pmx;
pub use crate::numeric::normal_log::{normal_log_two_sided_tail, normal_log_upper_tail};
pub use digamma::digamma_positive;
pub use f_quantile::f_99_quantile;
pub use gamma::{chi_square_quantile, large_shape_chi_square_tail};
pub use gamma::{log_half_gamma_ratio_correction, stirling_correction};
pub use normal::{normal_two_sided_tail, normal_upper_quantile, normal_upper_tail};
pub use student_t::{student_t_log_two_sided_tail, student_t_log_upper_tail, student_t_upper_tail};
