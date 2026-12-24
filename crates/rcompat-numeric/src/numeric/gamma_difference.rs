//! Differences of the gamma family over an integer count interval.

use super::elementary::log1pmx;
use super::math::ProfileMath;

const RECURRENCE_LIMIT: u32 = 32;
const STIRLING_START: f64 = 16.0;
const BERNOULLI: [f64; 8] = [
    1.0 / 6.0,
    -1.0 / 30.0,
    1.0 / 42.0,
    -1.0 / 30.0,
    5.0 / 66.0,
    -691.0 / 2730.0,
    7.0 / 6.0,
    -3617.0 / 510.0,
];

#[derive(Clone, Copy, PartialEq, Eq)]
enum GammaFamily {
    LogGamma,
    CenteredLogGamma,
    Digamma,
    Trigamma,
    DigammaIntegral,
    TrigammaIntegral,
}

/// Returns `ln Gamma(a + y) - ln Gamma(a)` for a positive finite shape.
pub fn ln_gamma_diff(a: f64, y: u32) -> f64 {
    difference(a, y, GammaFamily::LogGamma)
}

/// Returns `digamma(a + y) - digamma(a)` for a positive finite shape.
pub fn digamma_diff(a: f64, y: u32) -> f64 {
    difference(a, y, GammaFamily::Digamma)
}

/// Returns `trigamma(a + y) - trigamma(a)` for a positive finite shape.
pub fn trigamma_diff(a: f64, y: u32) -> f64 {
    difference(a, y, GammaFamily::Trigamma)
}

/// Returns the log-gamma difference with `y * ln(a)` removed before rounding.
pub fn centered_ln_gamma_diff(a: f64, y: u32) -> f64 {
    difference(a, y, GammaFamily::CenteredLogGamma)
}

/// Returns the integral of the reciprocal minus its discrete sum.
pub fn digamma_integral_remainder(a: f64, y: u32) -> f64 {
    difference(a, y, GammaFamily::DigammaIntegral)
}

/// Evaluates digamma integral remainders for a sequence of counts.
///
/// Ascending counts through 32 share the compensated recurrence.
/// Other requests use the scalar evaluation.
pub fn digamma_integral_remainders(
    a: f64,
    counts: impl IntoIterator<Item = u32>,
) -> impl Iterator<Item = f64> {
    integral_remainders(a, counts, digamma_integral_term, digamma_integral_remainder)
}

/// Returns the integral of the squared reciprocal minus its discrete sum.
pub fn trigamma_integral_remainder(a: f64, y: u32) -> f64 {
    difference(a, y, GammaFamily::TrigammaIntegral)
}

/// Evaluates trigamma integral remainders for a sequence of counts.
///
/// Ascending counts through 32 share the compensated recurrence.
/// Other requests use the scalar evaluation.
pub fn trigamma_integral_remainders(
    a: f64,
    counts: impl IntoIterator<Item = u32>,
) -> impl Iterator<Item = f64> {
    integral_remainders(
        a,
        counts,
        trigamma_integral_term,
        trigamma_integral_remainder,
    )
}

fn integral_remainders(
    a: f64,
    counts: impl IntoIterator<Item = u32>,
    term: impl Fn(f64) -> f64,
    scalar: impl Fn(f64, u32) -> f64,
) -> impl Iterator<Item = f64> {
    let valid_shape = a.is_finite() && a > 0.0;
    let mut previous = 0;
    let mut sum = RecurrenceSum::default();
    let mut overflow = None;
    counts.into_iter().map(move |count| {
        if !valid_shape || count < previous || count > RECURRENCE_LIMIT {
            return scalar(a, count);
        }
        if overflow.is_none() {
            for step in previous..count {
                if let Err(failure) = sum.add(term(a + f64::from(step)), 0.0) {
                    overflow = Some(failure);
                    break;
                }
            }
        }
        previous = count;
        overflow.unwrap_or_else(|| sum.value())
    })
}

fn difference(a: f64, y: u32, kind: GammaFamily) -> f64 {
    difference_with(
        a,
        y,
        kind,
        |y| recurrence(a, y, kind),
        |b, n| Stirling::new(b, kind).difference(n),
    )
}

fn difference_with(
    a: f64,
    y: u32,
    kind: GammaFamily,
    recurrence: impl FnOnce(u32) -> f64,
    stirling: impl FnOnce(f64, f64) -> f64,
) -> f64 {
    if !a.is_finite() || a <= 0.0 {
        return f64::NAN;
    }
    if y == 0 || (kind == GammaFamily::CenteredLogGamma && y == 1) {
        return 0.0;
    }
    if y <= RECURRENCE_LIMIT {
        return recurrence(y);
    }
    let shift = (STIRLING_START - a).ceil().max(0.0) as u32;
    let b = a + f64::from(shift);
    let n = f64::from(y - shift);
    let tail = stirling(b, n);
    if shift == 0 {
        return tail;
    }
    let head = recurrence(shift);
    if kind == GammaFamily::CenteredLogGamma {
        head + n.mul_add(log1p_ratio(f64::from(shift), a, b), tail)
    } else {
        head + tail
    }
}

/// The differences of this module at one shape.
///
/// The recurrence of a count starts with those of all smaller counts, so
/// counts of one shape share it. Every value has the bits of its function.
pub struct GammaDifferences {
    shape: f64,
    families: [Prefixes; 6],
    /// Stirling series of every function, once needed.
    stirling: [Option<Stirling>; 6],
    /// Log-gamma differences that need their product, or NaN.
    products: [f64; RECURRENCE_LIMIT as usize + 1],
}

/// The recurrence of one function after every number of steps.
#[derive(Clone, Copy)]
struct Prefixes {
    steps: u32,
    sum: RecurrenceSum,
    failure: Option<f64>,
    values: [f64; RECURRENCE_LIMIT as usize + 1],
}

impl GammaDifferences {
    /// Differences at `shape`, none calculated yet.
    pub fn new(shape: f64) -> Self {
        const EMPTY: Prefixes = Prefixes {
            steps: 0,
            sum: RecurrenceSum {
                sum: 0.0,
                residual: 0.0,
            },
            failure: None,
            values: [0.0; RECURRENCE_LIMIT as usize + 1],
        };
        Self {
            shape,
            families: [EMPTY; 6],
            stirling: [const { None }; 6],
            products: [f64::NAN; RECURRENCE_LIMIT as usize + 1],
        }
    }

    /// [`ln_gamma_diff`].
    pub fn ln_gamma(&mut self, y: u32) -> f64 {
        self.difference(y, GammaFamily::LogGamma)
    }

    /// [`centered_ln_gamma_diff`].
    pub fn centered_ln_gamma(&mut self, y: u32) -> f64 {
        self.difference(y, GammaFamily::CenteredLogGamma)
    }

    /// [`digamma_diff`].
    pub fn digamma(&mut self, y: u32) -> f64 {
        self.difference(y, GammaFamily::Digamma)
    }

    /// [`trigamma_diff`].
    pub fn trigamma(&mut self, y: u32) -> f64 {
        self.difference(y, GammaFamily::Trigamma)
    }

    /// [`digamma_integral_remainder`].
    pub fn digamma_integral(&mut self, y: u32) -> f64 {
        self.difference(y, GammaFamily::DigammaIntegral)
    }

    /// [`trigamma_integral_remainder`].
    pub fn trigamma_integral(&mut self, y: u32) -> f64 {
        self.difference(y, GammaFamily::TrigammaIntegral)
    }

    fn difference(&mut self, y: u32, kind: GammaFamily) -> f64 {
        let shape = self.shape;
        let prefixes = &mut self.families[kind as usize];
        let products = &mut self.products;
        let stirling = &mut self.stirling[kind as usize];
        let recurrence = |y| {
            let value = prefixes.recurrence(shape, y, kind);
            if prefixes.failure.is_some() || !needs_product(shape, y, kind, value) {
                return value;
            }
            let product = &mut products[y as usize];
            if product.is_nan() {
                *product = small_shape_log_product(shape, y);
            }
            *product
        };
        // The start of the series depends on the shape alone.
        let stirling = |b, n| {
            stirling
                .get_or_insert_with(|| Stirling::new(b, kind))
                .difference(n)
        };
        difference_with(shape, y, kind, recurrence, stirling)
    }
}

impl Prefixes {
    /// The sum of `recurrence(a, y, kind)` from the longest prefix so far.
    fn recurrence(&mut self, a: f64, y: u32, kind: GammaFamily) -> f64 {
        while self.steps < y {
            if self.failure.is_none() {
                let (term, low) = recurrence_step(a, self.steps, kind);
                self.failure = self.sum.add(term, low).err();
            }
            self.steps += 1;
            self.values[self.steps as usize] = self.failure.unwrap_or_else(|| self.sum.value());
        }
        self.values[y as usize]
    }
}

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let b_rounded = sum - a;
    (sum, (a - (sum - b_rounded)) + (b - b_rounded))
}

fn log1p_ratio(n: f64, a: f64, a_plus_n: f64) -> f64 {
    let ratio = n / a;
    if ratio.is_finite() {
        ratio.ln_1p_p()
    } else {
        a_plus_n.ln_p() - a.ln_p()
    }
}

#[inline]
fn digamma_integral_term(x: f64) -> f64 {
    let inverse = x.recip();
    if inverse.is_finite() {
        log1pmx(inverse)
    } else {
        -inverse
    }
}

#[inline]
fn trigamma_integral_term(x: f64) -> f64 {
    let inverse = x.recip();
    if inverse.is_finite() {
        -inverse * inverse * (inverse / (1.0 + inverse))
    } else {
        -inverse
    }
}

#[derive(Clone, Copy, Default)]
struct RecurrenceSum {
    sum: f64,
    residual: f64,
}

impl RecurrenceSum {
    #[inline]
    fn add(&mut self, term: f64, low: f64) -> Result<(), f64> {
        if !term.is_finite() {
            return Err(term);
        }
        let (next, remainder) = two_sum(self.sum, term);
        if !next.is_finite() {
            return Err(next);
        }
        self.sum = next;
        self.residual += remainder + low;
        Ok(())
    }

    #[inline]
    fn value(&self) -> f64 {
        self.sum + self.residual
    }
}

fn recurrence(a: f64, y: u32, kind: GammaFamily) -> f64 {
    let mut sum = RecurrenceSum::default();
    for k in 0..y {
        let (term, low) = recurrence_step(a, k, kind);
        if let Err(failure) = sum.add(term, low) {
            return failure;
        }
    }
    let value = sum.value();
    if needs_product(a, y, kind, value) {
        return small_shape_log_product(a, y);
    }
    value
}

/// Whether the logarithms of the factors cancel too much.
fn needs_product(a: f64, y: u32, kind: GammaFamily, value: f64) -> bool {
    kind == GammaFamily::LogGamma && y > 1 && a < 1.0 && value.abs() < 4.0
}

#[inline]
fn recurrence_step(a: f64, k: u32, kind: GammaFamily) -> (f64, f64) {
    let k = f64::from(k);
    let (x, x_low) = two_sum(a, k);
    match kind {
        GammaFamily::CenteredLogGamma => (log1p_ratio(k, a, x), 0.0),
        GammaFamily::DigammaIntegral => (digamma_integral_term(x), 0.0),
        GammaFamily::TrigammaIntegral => (trigamma_integral_term(x), 0.0),
        _ => recurrence_term(x, x_low, kind),
    }
}

fn recurrence_term(x: f64, x_low: f64, kind: GammaFamily) -> (f64, f64) {
    if kind == GammaFamily::LogGamma {
        return (x.ln_p(), x_low / x);
    }
    let reciprocal = x.recip();
    if !reciprocal.is_finite() {
        return (
            if kind == GammaFamily::Digamma {
                reciprocal
            } else {
                -reciprocal
            },
            0.0,
        );
    }
    let reciprocal_low = ((-reciprocal).mul_add(x, 1.0) - reciprocal * x_low) / x;
    if kind == GammaFamily::Digamma {
        return (reciprocal, reciprocal_low);
    }
    let square = reciprocal * reciprocal;
    let square_low = reciprocal.mul_add(reciprocal, -square) + (2.0 * reciprocal) * reciprocal_low;
    (-square, -square_low)
}

fn small_shape_log_product(a: f64, y: u32) -> f64 {
    let mut product = [1.0, 0.0, 0.0];
    for k in 0..y {
        let (x, x_low) = two_sum(a, f64::from(k));
        let mut next = [0.0, 0.0, 0.0];
        for component in product {
            for factor in [x, x_low] {
                let rounded = component * factor;
                add_component(&mut next, rounded);
                add_component(&mut next, component.mul_add(factor, -rounded));
            }
        }
        product = next;
    }
    if (0.75..=1.25).contains(&product[0]) {
        add_component(&mut product, -1.0);
        (product[0] + (product[1] + product[2])).ln_1p_p()
    } else {
        product[0].ln_p() + (product[1] + product[2]) / product[0]
    }
}

fn add_component(expansion: &mut [f64; 3], value: f64) {
    let (hi, error) = two_sum(expansion[0], value);
    let (mid, low) = two_sum(expansion[1], error);
    *expansion = [hi, mid, expansion[2] + low];
}

/// Stirling series of the difference over the counts from `start` on.
struct Stirling {
    kind: GammaFamily,
    start: f64,
    log_start: f64,
    inverse: f64,
    first_power: i32,
    /// Coefficient and power of `inverse` of every term.
    terms: [f64; 8],
}

impl Stirling {
    fn new(start: f64, kind: GammaFamily) -> Self {
        let inverse = start.recip();
        let first_power = match kind {
            GammaFamily::LogGamma | GammaFamily::CenteredLogGamma => 1,
            GammaFamily::Digamma | GammaFamily::DigammaIntegral => 2,
            GammaFamily::Trigamma | GammaFamily::TrigammaIntegral => 3,
        };
        let mut power = inverse.powi(first_power);
        let mut terms = BERNOULLI;
        for (index, term) in terms.iter_mut().enumerate() {
            let bernoulli = *term;
            let even = 2.0 * (index + 1) as f64;
            let coefficient = match kind {
                GammaFamily::LogGamma | GammaFamily::CenteredLogGamma => {
                    -bernoulli / (even * (even - 1.0))
                }
                GammaFamily::Digamma | GammaFamily::DigammaIntegral => bernoulli / even,
                GammaFamily::Trigamma | GammaFamily::TrigammaIntegral => -bernoulli,
            };
            *term = coefficient * power;
            power *= inverse * inverse;
        }
        Self {
            kind,
            start,
            log_start: if kind == GammaFamily::LogGamma {
                start.ln_p()
            } else {
                0.0
            },
            inverse,
            first_power,
            terms,
        }
    }

    fn difference(&self, n: f64) -> f64 {
        let (b, inverse) = (self.start, self.inverse);
        let x = n / b;
        let h = 1.0 / (1.0 + x);
        let q = n / (b + n);
        let mut geometric = 1.0;
        let mut h_power = 1.0;
        for _ in 1..self.first_power {
            h_power *= h;
            geometric += h_power;
        }
        let mut correction = 0.0;
        for term in &self.terms {
            correction += term * geometric;
            h_power *= h;
            geometric += h_power;
            h_power *= h;
            geometric += h_power;
        }
        correction *= q;
        match self.kind {
            GammaFamily::LogGamma | GammaFamily::CenteredLogGamma => {
                let centered_value = (n - 0.5).mul_add(x.ln_1p_p(), b * log1pmx(x)) + correction;
                if self.kind == GammaFamily::CenteredLogGamma {
                    centered_value
                } else {
                    n.mul_add(self.log_start, centered_value)
                }
            }
            GammaFamily::Digamma | GammaFamily::DigammaIntegral => {
                let remainder = (0.5 * inverse).mul_add(q, correction);
                if self.kind == GammaFamily::DigammaIntegral {
                    -remainder
                } else {
                    x.ln_1p_p() + remainder
                }
            }
            GammaFamily::Trigamma | GammaFamily::TrigammaIntegral => {
                let second_power = inverse * q * (inverse * (1.0 + h));
                let remainder = (-0.5_f64).mul_add(second_power, correction);
                if self.kind == GammaFamily::TrigammaIntegral {
                    remainder
                } else {
                    remainder - inverse * q
                }
            }
        }
    }
}
