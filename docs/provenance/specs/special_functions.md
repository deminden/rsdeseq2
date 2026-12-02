# Special functions and the gamma distribution

The implementation was written independently from published papers, the
NIST Digital Library of Mathematical Functions (DLMF), R help pages and
black-box runs of R 4.6.2.

## Purpose

`crates/rcompat-numeric/src/numeric/special.rs` provides the special
functions the pipeline uses: log-gamma in the negative-binomial likelihood,
digamma in the dispersion score, regularized incomplete gamma for
chi-square tails, beta functions in the shrinkage likelihoods, the normal
density and quantile, and a gamma distribution with cdf, survival function
and quantile.

## Public API

```rust
pub fn ln_gamma(x: f64) -> f64;
pub fn gamma(x: f64) -> f64;
pub fn gamma_ur(a: f64, x: f64) -> f64;
pub fn gamma_log_ur(a: f64, x: f64) -> f64;
pub fn gamma_lr(a: f64, x: f64) -> f64;
pub fn digamma(x: f64) -> f64;
pub fn ln_beta(a: f64, b: f64) -> f64;
pub fn beta(a: f64, b: f64) -> f64;
pub fn standard_normal_pdf(x: f64) -> f64;
pub fn standard_normal_inverse_cdf(p: f64) -> f64;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GammaDistribution { shape: f64, rate: f64 }
impl GammaDistribution {
    pub fn new(shape: f64, rate: f64) -> Option<Self>;
    pub fn chi_squared(freedom: f64) -> Option<Self>;
    pub fn freedom(&self) -> f64;
    pub fn cdf(&self, x: f64) -> f64;
    pub fn sf(&self, x: f64) -> f64;
    pub fn inverse_cdf(&self, p: f64) -> f64;
}
```

## Behaviour

Domain and special values follow R's `lgamma`, `gamma`, `digamma`,
`pgamma`, `beta`, `lbeta`, `dnorm`, `qnorm` and `qgamma` (their help pages,
and R runs for edge values), with these contract points that callers rely on:

- `ln_gamma(x)` is log |Gamma(x)|; +Inf at 0 and negative integers.
- `gamma(x)`: NaN at 0 and negative integers; overflow gives +Inf.
- `gamma_lr(a, x)` is P(a, x). `gamma_ur(a, x)` is Q(a, x). The
  evaluation switches formulas across the domain to preserve small tail
  probabilities. `gamma_log_ur(a, x)` gives the log-scale upper tail.
  NaN arguments give NaN.
  They panic (`assert!`) unless a > 0 and finite and x >= 0 and finite;
  P(a, 0) = 0, Q(a, 0) = 1.
- `digamma(x)`: psi(x); NaN at 0 and negative integers.
- `ln_beta(a, b)`, `beta(a, b)`: panic unless a > 0 and b > 0. `ln_beta`
  uses a combined Stirling expression when one argument is very large.
- `standard_normal_pdf(x)` = exp(-x^2/2) / sqrt(2 pi).
- `standard_normal_inverse_cdf(p)`: panics outside [0, 1]; -Inf at 0,
  +Inf at 1. It uses Wichura, M. J. (1988), "Algorithm AS 241: The percentage
  points of the normal distribution", Applied Statistics 37(3):477-484,
  coefficients as printed in the paper.
- `GammaDistribution::new(shape, rate)`: None unless shape and rate are
  finite and > 0. `chi_squared(k)` = new(k/2, 1/2); `freedom()` = 2*shape.
  `cdf(x)` = P(shape, rate*x) and `sf(x)` = Q(shape, rate*x) for x > 0;
  cdf = 0 and sf = 1 for x <= 0; cdf = 1 and sf = 0 for x = +Inf.
  `inverse_cdf(p)` panics outside [0, 1]; returns 0 at p = 0 and +Inf at
  p = 1. For interior probabilities it applies bracketed Newton steps to
  the log of the smaller tail. The starting candidates are the Wilson–Hilferty
  approximation (Wilson and Hilferty, 1931), the leading tail approximation
  and the gamma shape.

Logarithms, exponentials and related elementary functions use
`crate::numeric::math::ProfileMath`. The Portable profile uses the
Rust implementations on its supported targets and the R profiles select
the host C library. [Platform arithmetic](../../platform_arithmetic.md)

## Numerical methods

- Log-gamma and gamma reduce moderate arguments by the gamma recurrence
  (DLMF 5.5.1) and use the Taylor series about 2 (DLMF 5.7.3). The
  recurrence product uses two-word arithmetic. Large arguments use
  Stirling's series (DLMF 5.11.1) and far negative arguments use reflection
  (DLMF 5.5.3).
- Digamma uses a Taylor series about the positive zero. It applies the
  recurrence for moderate positive arguments, the asymptotic expansion
  from 10 and reflection for negative arguments (DLMF 5.5.2, 5.11.2 and 5.5.4).
- Incomplete gamma uses the lower series and an upper calculation for small
  shape below the transition. It uses the even part of the upper continued
  fraction above the transition, and Temme's uniform expansion for large
  shapes near it (DLMF 8.7.1, 8.9.2 and 8.12).
- Beta and log-beta use gamma ratios for moderate arguments. Their
  large-argument branches combine the leading Stirling terms with
  `ln_1p` and `ln_1p(x) - x` (DLMF 5.11.1).

## Validation

The unit tests compare with base R references for small, moderate and large
arguments, negative non-integers and the distribution tails. The Portable
sweep compares with independently evaluated multi-precision values and
records the cases that exceed their ULP target.
[Accuracy specification](special_function_accuracy.md) ·
[Portable sweep](../../reports/special-functions-0.8.0.md)
