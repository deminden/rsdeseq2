//! Evaluate Portable numeric functions at binary64 oracle inputs.

use rcompat_numeric::math::{elementary, trigamma};
use rcompat_numeric::numeric::{math::ProfileMath, special};
use rcompat_numeric::probability;
use std::io::{self, BufRead, Write};

fn evaluate(operation: &str, x: f64, y: f64) -> Option<f64> {
    Some(match operation {
        "ln" => x.ln_p(),
        "exp" => x.exp_p(),
        "log10" => x.log10_p(),
        "log2" => x.log2_p(),
        "log1p" => x.ln_1p_p(),
        "expm1" => x.exp_m1_p(),
        "sin" => x.sin_p(),
        "cos" => x.cos_p(),
        "tan" => x.tan_p(),
        "sinh" => x.sinh_p(),
        "asinh" => x.asinh_p(),
        "hypot" => x.hypot_p(y),
        "pow" => x.powf_p(y),
        "language_exp" => elementary::language_exp(x),
        "language_log1p" => elementary::language_log1p(x),
        "language_expm1" => elementary::language_expm1(x),
        "expm1mx" => elementary::expm1mx(x),
        "log1pmx" => probability::log1pmx(x),
        "ln_gamma" => special::ln_gamma(x),
        "gamma" => special::gamma(x),
        "digamma" => special::digamma(x),
        "digamma_positive" => probability::digamma_positive(x),
        "trigamma" => trigamma(x).unwrap_or(f64::NAN),
        "beta" => special::beta(x, y),
        "ln_beta" => special::ln_beta(x, y),
        "normal_pdf" => special::standard_normal_pdf(x),
        "normal_upper" => probability::normal_upper_tail(x),
        "normal_two_sided" => probability::normal_two_sided_tail(x),
        "normal_log_upper" => probability::normal_log_upper_tail(x),
        "normal_quantile" => special::standard_normal_inverse_cdf(x),
        "normal_upper_quantile" => probability::normal_upper_quantile(x),
        "log_half_gamma_ratio" => probability::log_half_gamma_ratio_correction(x),
        "stirling_correction" => probability::stirling_correction(x),
        "gamma_lower" => special::gamma_lr(x, y),
        "gamma_upper" => special::gamma_ur(x, y),
        "gamma_log_upper" => special::gamma_log_ur(x, y),
        "student_upper" => probability::student_t_upper_tail(x, y).unwrap_or(f64::NAN),
        "student_log_upper" => probability::student_t_log_upper_tail(x, y).unwrap_or(f64::NAN),
        "chi_square_lower" => special::GammaDistribution::chi_squared(y)?.cdf(x),
        "chi_square_upper" => special::GammaDistribution::chi_squared(y)?.sf(x),
        "large_chi_square_upper" => probability::large_shape_chi_square_tail(x, y),
        "chi_square_quantile" => probability::chi_square_quantile(x, y, true),
        "chi_square_upper_quantile" => probability::chi_square_quantile(x, y, false),
        "gamma_rate2_quantile" => special::GammaDistribution::new(y, 2.0)?.inverse_cdf(x),
        "f_99_quantile" => probability::f_99_quantile(x, y),
        _ => return None,
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::var("RSDESEQ2_NUMERIC_PROFILE").as_deref() != Ok("portable") {
        return Err("run this probe with RSDESEQ2_NUMERIC_PROFILE=portable".into());
    }

    let mut lines = io::stdin().lock().lines();
    let header = "operation\tfirst_bits\tsecond_bits\texpected_bits\tlimit_ulps";
    if lines.next().transpose()?.as_deref() != Some(header) {
        return Err("invalid binary64 oracle header".into());
    }
    let mut writer = io::BufWriter::new(io::stdout().lock());
    writeln!(writer, "{header}\tactual_bits")?;
    for line in lines {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        let [operation, first, second, _, _] = fields.as_slice() else {
            return Err(format!("invalid binary64 oracle row {line:?}").into());
        };
        let parse = |value| u64::from_str_radix(value, 16).map(f64::from_bits);
        let fitted = evaluate(operation, parse(first)?, parse(second)?)
            .ok_or_else(|| format!("unrecognized operation {operation}"))?;
        writeln!(writer, "{line}\t{:016x}", fitted.to_bits())?;
    }
    writer.flush()?;
    Ok(())
}
