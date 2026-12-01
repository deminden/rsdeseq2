//! Dispersion trend models, fitting, and row selection.

mod local;
mod mean;
mod model;
mod numerics;
mod parametric;
mod selection;
#[cfg(test)]
mod tests;
mod thresholds;

pub use parametric::{
    ParametricDispersionTrend, ParametricDispersionTrendFit, ParametricDispersionTrendOptions,
    fit_parametric_dispersion_trend,
};

pub use local::{
    LocalDispersionTrend, LocalDispersionTrendFit, LocalDispersionTrendOptions,
    fit_local_dispersion_trend,
};

pub use mean::{
    MeanDispersionTrend, MeanDispersionTrendFit, MeanDispersionTrendOptions,
    fit_mean_dispersion_trend,
};

pub use model::DispersionTrendFit;
pub use thresholds::{DispersionScreen, DispersionThreshold};
pub(crate) use thresholds::{record_threshold, trend_thresholds};

pub(crate) use selection::estimate_dispersion_trend_with_precision;
pub use selection::{
    estimate_dispersion_trend, fit_dispersion_trend, local_trend_use_for_fit,
    mean_trend_use_for_fit, mean_trend_use_for_mean, parametric_trend_use_for_fit,
};
