//! Armijo search using the documented DESeq2 stopping rules.

use super::*;
use crate::numeric::math::ProfileMath;

pub(super) fn armijo_search(
    objective: DispersionObjectiveInput<'_>,
    options: GeneWiseDispersionOptions,
    initial_dispersion: f64,
    max_disp: f64,
) -> Result<DispersionSolution, DeseqError> {
    let min_log_alpha = (options.min_disp / 10.0).ln_p();
    let initial_log_alpha = initial_dispersion.max(options.min_disp).ln_p();
    let mut log_alpha = initial_log_alpha;
    let mut lp = dispersion_log_posterior_objective(objective, log_alpha)?;
    let mut dlp = dispersion_log_posterior_derivative_objective(objective, log_alpha)?;
    let initial_lp = lp;
    let initial_dlp = dlp;
    let mut kappa = options.kappa_0;
    let mut iter = 0_usize;
    let mut iter_accept = 0_usize;
    let mut last_change = -1.0;
    let epsilon = 1.0e-4;
    let recheck_map_gain =
        objective.prior.is_some() && crate::numeric_profile() == crate::NumericProfile::Portable;

    for _ in 0..options.maxit {
        iter += 1;
        if !dlp.is_finite() || !kappa.is_finite() || kappa <= 0.0 {
            break;
        }

        // Keep this evaluation order. Black-box comparisons showed that
        // one ULP can change step acceptance on nearly flat objectives at high dispersion.
        let mut proposed_log_alpha = log_alpha + kappa * dlp;
        if !proposed_log_alpha.is_finite() {
            return Err(DeseqError::NonFiniteValue {
                context: "dispersion line-search proposal".to_string(),
                index: Some(0),
                value: proposed_log_alpha,
            });
        }
        if proposed_log_alpha < -30.0 {
            kappa = (-30.0 - log_alpha) / dlp;
            proposed_log_alpha = log_alpha + kappa * dlp;
        }
        if proposed_log_alpha > 10.0 {
            kappa = (10.0 - log_alpha) / dlp;
            proposed_log_alpha = log_alpha + kappa * dlp;
        }
        if !kappa.is_finite() || kappa <= 0.0 || !proposed_log_alpha.is_finite() {
            break;
        }

        let theta_kappa = -dispersion_log_posterior_objective(objective, proposed_log_alpha)?;
        let theta_hat_kappa = -lp - kappa * epsilon * dlp * dlp;
        // The objective is infinite only under CoxReidDeterminant::Deseq2. The
        // comparisons below then follow IEEE arithmetic, as DESeq2's do.
        if !theta_hat_kappa.is_finite() && lp.is_finite() {
            return Err(DeseqError::NonFiniteValue {
                context: "dispersion line-search Armijo bound".to_string(),
                index: Some(0),
                value: theta_hat_kappa,
            });
        }
        let mut lp_new = -theta_kappa;
        let finite = lp.is_finite() && lp_new.is_finite();
        let rounded_acceptance = theta_kappa <= theta_hat_kappa;
        let roundoff = f64::EPSILON * lp.abs().max(lp_new.abs());
        // On short steps, integrating the score avoids subtracting two
        // large rounded posterior values near the optimum.
        let (accepted, recovered) = if recheck_map_gain
            && finite
            && (theta_kappa - theta_hat_kappa).abs() <= 4.0 * roundoff
            && (proposed_log_alpha - log_alpha).abs() <= 0.001
        {
            let required_gain = kappa * epsilon * dlp * dlp;
            if rounded_acceptance {
                let accepted = integrated_dispersion_gain(objective, log_alpha, proposed_log_alpha)
                    .is_none_or(|gain| gain >= required_gain);
                (accepted, None)
            } else {
                (
                    false,
                    recover_map_step(
                        objective,
                        log_alpha,
                        proposed_log_alpha,
                        dlp,
                        required_gain,
                        roundoff,
                    ),
                )
            }
        } else {
            (rounded_acceptance, None)
        };
        // Below one objective ulp, keep the last accepted point when
        // the original proposal leaves the score on the same side of zero.
        if iter_accept > 0
            && let Some((_, gain)) = recovered
            && gain < options.disp_tol
            && gain <= lp.abs().next_up() - lp.abs()
            && let Ok(end_slope) =
                dispersion_log_posterior_derivative_objective(objective, proposed_log_alpha)
            && end_slope != 0.0
            && dlp.is_sign_positive() == end_slope.is_sign_positive()
        {
            break;
        }
        if let Some((point, _)) = recovered
            && point != proposed_log_alpha
        {
            kappa *= 0.5;
            proposed_log_alpha = point;
            lp_new = dispersion_log_posterior_objective(objective, point)?;
        }
        if accepted || recovered.is_some() {
            iter_accept += 1;
            let previous_log_alpha = log_alpha;
            log_alpha = proposed_log_alpha;
            last_change = match recovered {
                Some((_, gain)) => gain,
                None if !finite => lp_new - lp,
                None => checked::try_sub(lp_new, lp)
                    .nonfinite_at("dispersion line-search accepted objective change", Some(0))?,
            };
            lp = lp_new;
            // A positive gain this close to the cutoff cannot reliably
            // resolve convergence from the two rounded posterior values.
            let cutoff_band = 2.0 * roundoff;
            let unresolved_cutoff = recheck_map_gain
                && finite
                && recovered.is_none()
                && last_change > 0.0
                && options.disp_tol - last_change <= cutoff_band;
            let confirmed_small_gain = unresolved_cutoff
                && last_change >= options.disp_tol
                && last_change - options.disp_tol <= cutoff_band
                && (log_alpha - previous_log_alpha).abs() <= 0.001
                && integrated_dispersion_gain(objective, previous_log_alpha, log_alpha)
                    .is_some_and(|gain| 0.0 <= gain && gain < options.disp_tol - cutoff_band);
            if (last_change < options.disp_tol && !unresolved_cutoff) || confirmed_small_gain {
                break;
            }
            if log_alpha < min_log_alpha {
                break;
            }
            dlp = dispersion_log_posterior_derivative_objective(objective, log_alpha)?;
            kappa = (kappa * 1.1).min(options.kappa_0);
            if iter_accept.is_multiple_of(5) {
                kappa /= 2.0;
            }
        } else {
            kappa /= 2.0;
        }
    }

    let dispersion = log_alpha.exp_p().clamp(options.min_disp, max_disp);
    Ok(DispersionSolution {
        dispersion,
        log_alpha,
        iter,
        iter_accept,
        initial_log_alpha,
        initial_lp,
        initial_dlp: Some(initial_dlp),
        last_lp: lp,
        last_change,
        converged: iter < options.maxit && iter != 1,
        root_diagnostics: None,
    })
}

pub(super) fn recover_map_step(
    objective: DispersionObjectiveInput<'_>,
    start: f64,
    end: f64,
    start_slope: f64,
    required_gain: f64,
    roundoff: f64,
) -> Option<(f64, f64)> {
    let gain = integrated_dispersion_gain(objective, start, end)?;
    if gain < required_gain {
        return None;
    }
    // If the gain is still at the resolution of the posterior and the
    // score changes sign, prefer a shorter step that meets the Armijo bound.
    if gain <= 2.0 * roundoff
        && let Ok(end_slope) = dispersion_log_posterior_derivative_objective(objective, end)
        && start_slope * end_slope < 0.0
    {
        let midpoint = start + (end - start) * 0.5;
        if let Some(half_gain) = integrated_dispersion_gain(objective, start, midpoint)
            && half_gain >= required_gain * 0.5
        {
            return Some((midpoint, half_gain));
        }
    }
    Some((end, gain))
}

fn integrated_dispersion_gain(
    objective: DispersionObjectiveInput<'_>,
    start: f64,
    end: f64,
) -> Option<f64> {
    // Two-point Gauss–Legendre quadrature integrates cubic scores exactly.
    const NODE: f64 = 0.288_675_134_594_812_87;
    let width = end - start;
    let left =
        dispersion_log_posterior_derivative_objective(objective, start + width * (0.5 - NODE))
            .ok()?;
    let right =
        dispersion_log_posterior_derivative_objective(objective, start + width * (0.5 + NODE))
            .ok()?;
    let gain = width * (0.5 * left + 0.5 * right);
    gain.is_finite().then_some(gain)
}
