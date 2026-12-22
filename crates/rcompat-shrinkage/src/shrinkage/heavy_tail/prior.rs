//! Heavy-tailed coefficient prior and empirical variance adaptation.
use crate::errors::scoped_invalid_options;
use crate::numeric::math::ProfileMath;
pub(super) const ERROR_SCOPE: &str = "heavy-tailed shrinkage";
use crate::Error;
/// Independent Cauchy priors, with selected Gaussian nuisance coefficients.
#[derive(Clone, Debug)]
pub struct CauchyCoefficientPrior {
    /// Zero-based coefficient indices with Gaussian rather than Cauchy priors.
    pub nuisance: Vec<usize>,
    /// Scale of the Cauchy prior on the shrunken coefficients.
    pub scale: f64,
    /// Standard deviation of the Gaussian nuisance priors.
    pub nuisance_scale: f64,
    /// Empirical variance, when adapted from coefficient MLEs and SEs.
    pub adapted_variance: Option<f64>,
}
impl Default for CauchyCoefficientPrior {
    fn default() -> Self {
        Self {
            nuisance: vec![0],
            scale: 1.0,
            nuisance_scale: 15.0,
            adapted_variance: None,
        }
    }
}
impl CauchyCoefficientPrior {
    pub(super) fn validate(&self, coefficients: usize) -> Result<(), Error> {
        if !self.scale.is_finite()
            || self.scale <= 0.0
            || !self.nuisance_scale.is_finite()
            || self.nuisance_scale <= 0.0
            || !(self.scale * self.scale).is_finite()
            || self.scale * self.scale == 0.0
            || !(self.nuisance_scale * self.nuisance_scale).is_finite()
            || self.nuisance_scale * self.nuisance_scale == 0.0
            || self.nuisance.iter().any(|&i| i >= coefficients)
        {
            return Err(scoped_invalid_options(
                ERROR_SCOPE,
                "finite positive prior scales and valid nuisance indices are required",
            ));
        }
        Ok(())
    }
    pub(super) fn contribution(&self, beta: &[f64], gradient: &mut [f64]) -> f64 {
        let scale2 = self.scale * self.scale;
        let nuisance2 = self.nuisance_scale * self.nuisance_scale;
        beta.iter()
            .zip(gradient)
            .enumerate()
            .map(|(j, (&b, g))| {
                if self.nuisance.contains(&j) {
                    *g += b / nuisance2;
                    b * b / (2.0 * nuisance2)
                } else {
                    *g += (2.0 * b) / (scale2 + b * b);
                    (b * b / scale2).ln_1p_p()
                }
            })
            .sum()
    }
}

/// Bracketing root search with inverse quadratic and secant interpolation
/// (Brent 1973, *Algorithms for Minimization without Derivatives*, ch. 4),
/// stopping when half the bracket is within `2 EPS |b| + tolerance / 2`.
///
/// The step rule follows the evaluation sequences of R's `uniroot`
/// (`docs/provenance/specs/uniroot_steps.md`): the size of the step just
/// taken, `b - a` at the top of each pass, both gates interpolation and
/// bounds the interpolated step, and the far end `c` moves to the previous
/// iterate after each new evaluation whose sign matches `f(c)`.
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, tolerance: f64) -> Result<f64, Error> {
    let mut fa = f(a);
    let mut fb = f(b);
    if fa == 0.0 {
        return Ok(a);
    }
    if fb == 0.0 {
        return Ok(b);
    }
    if !fa.is_finite() || !fb.is_finite() || fa.signum() == fb.signum() {
        return Err(scoped_invalid_options(
            ERROR_SCOPE,
            "prior variance root must have finite opposite endpoint signs",
        ));
    }
    let mut c = a;
    let mut fc = fa;
    for _ in 0..1000 {
        let previous_step = b - a;
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol = 2.0 * f64::EPSILON * b.abs() + 0.5 * tolerance;
        let half = 0.5 * (c - b);
        if half.abs() <= tol || fb == 0.0 {
            return Ok(b);
        }
        let mut step = half;
        if previous_step.abs() >= tol && fa.abs() > fb.abs() {
            let ratio = fb / fa;
            let (mut p, mut q) = if a == c {
                (2.0 * half * ratio, 1.0 - ratio)
            } else {
                let q = fa / fc;
                let r = fb / fc;
                (
                    ratio * (2.0 * half * q * (q - r) - (b - a) * (r - 1.0)),
                    (q - 1.0) * (r - 1.0) * (ratio - 1.0),
                )
            };
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * half * q - (tol * q).abs()).min((previous_step * q).abs()) {
                step = p / q;
            }
        }
        a = b;
        fa = fb;
        b += if step.abs() > tol {
            step
        } else {
            tol.copysign(half)
        };
        fb = f(b);
        if !fb.is_finite() {
            return Err(scoped_invalid_options(
                ERROR_SCOPE,
                "nonfinite prior variance objective",
            ));
        }
        if fb.signum() == fc.signum() {
            c = a;
            fc = fa;
        }
    }
    Err(scoped_invalid_options(
        ERROR_SCOPE,
        "prior variance root did not converge",
    ))
}
/// Empirical Gaussian variance underlying adaptive Cauchy scale selection.
/// Missing MLEs are omitted. Missing/infinite SEs of retained MLEs are errors.
/// Returns the reference lower boundary or a bracketed root on [1e-6,400].
pub fn estimate_cauchy_prior_variance(
    estimates: &[f64],
    standard_errors: &[f64],
) -> Result<f64, Error> {
    if estimates.len() != standard_errors.len() {
        return Err(scoped_invalid_options(
            ERROR_SCOPE,
            "MLEs and SEs must have matching lengths",
        ));
    }
    let mut squared = vec![];
    for (&x, &s) in estimates.iter().zip(standard_errors) {
        if x.is_nan() {
            continue;
        }
        if !x.is_finite() || !s.is_finite() || !(x * x).is_finite() || !(s * s).is_finite() {
            return Err(scoped_invalid_options(
                ERROR_SCOPE,
                "retained MLEs and SEs must be finite and squareable",
            ));
        }
        squared.push((x * x, s * s));
    }
    if squared.is_empty() {
        return Err(scoped_invalid_options(
            ERROR_SCOPE,
            "at least one nonmissing MLE is required",
        ));
    }
    let objective = |a: f64| {
        let mut numerator = 0.0;
        let mut denominator = 0.0;
        for &(s, d) in &squared {
            let weight = 1.0 / (2.0 * (a + d).powi(2));
            numerator += (s - d) * weight;
            denominator += weight;
        }
        numerator / denominator - a
    };
    let lower = 1e-6;
    if objective(lower) < 0.0 {
        Ok(lower)
    } else {
        root(objective, lower, 400.0, f64::EPSILON.sqrt().sqrt())
    }
}

#[cfg(test)]
mod root_tests {
    use super::root;
    use std::cell::RefCell;

    /// Evaluation sequences of R's `uniroot` at its default tolerance,
    /// recorded by `scripts/provenance/probe_uniroot_steps.R`
    /// (`docs/provenance/observations/uniroot_steps_r462`): polynomial
    /// `(z - r)(1 + k (z - r)^2)` or exponential `exp(k (z - r)) - 1` cases,
    /// as `(polynomial, r, k, lower, upper, root bits, bits of the points
    /// evaluated before R's closing evaluation of the root)`.
    type Case = (bool, f64, f64, f64, f64, u64, &'static [u64]);

    #[rustfmt::skip]
    const CASES: &[Case] = &[
        (true, f64::from_bits(0x3fb3170670000000), f64::from_bits(0x3fb49c9bd9d389b1), f64::from_bits(0xc043dba269a50000), f64::from_bits(0x40342bc922a20000), 0x3fb3170daddef287, &[0xc043dba269a50000, 0x40342bc922a20000, 0x402a65e0c28e7b75, 0x4024eb6c870c6d70, 0xc02d418e8fc3c948, 0x400d4c1b71dba2c6, 0x400926483b719ad7, 0xc016f7fc80e76292, 0x3ff5f1916f738078, 0x3fe7f61f93d567e0, 0xc003f9388e6cb596, 0x3fd0a0f53d26ef55, 0x3fb73d26133d8cc8, 0x3fb32a9bc8ac7d32, 0x3fb3170daddef287, 0x3fb3130daddef285]),
        (true, f64::from_bits(0x400f3eafb3300000), f64::from_bits(0x3fa01adeb0680c4c), f64::from_bits(0xc03b03c90a4a0000), f64::from_bits(0x403dcf30237e0000), 0x400f3eafb76ea968, &[0xc03b03c90a4a0000, 0x403dcf30237e0000, 0x40212dadce27bcdc, 0x402096a3fa208a09, 0xc022b8770d39bafb, 0x401bde47bfe64a46, 0xbff3254cb51a5760, 0x4012183b5b60eb1a, 0x401061116cb75721, 0x400f4f115651ac65, 0x400f3eda3eb93979, 0x400f3eafb76ea968, 0x400f3e8fb76ea964]),
        (true, f64::from_bits(0x4013c07f75f00000), f64::from_bits(0x3f7dba062f9cd3fc), f64::from_bits(0xc02ccd9da7f80000), f64::from_bits(0x4043747ee5f00000), 0x4013c07a988a70f1, &[0xc02ccd9da7f80000, 0x4043747ee5f00000, 0xc0125d01cefcf6a0, 0xbfff421e578520a4, 0x40327a6df333d6fb, 0x400579c618ee66cc, 0x40108fbbd7760eda, 0x40269e5ce9115ab2, 0x401319be4c874bb8, 0x4013bc5d65638895, 0x4013c07a988a70f1, 0x4013c08a988a70f3]),
        (true, f64::from_bits(0xbfe4bee856c00000), f64::from_bits(0x3ff1edc93be95148), f64::from_bits(0xc04b5beb6aec0000), f64::from_bits(0x40440c9896150000), 0xbfe4bedd1821f84e, &[0xc04b5beb6aec0000, 0x40440c9896150000, 0x40275a856ef59b26, 0x4025bef56a7173cb, 0xc035ec2e104fa30c, 0x4019703258b117f7, 0x40144e14537b8aa5, 0xc020d8a8fb70c062, 0x3ff30fce3d75726a, 0x3ff075769ac0486e, 0xc00d93f450316ea9, 0x3fceda3c3c0dbc6c, 0x3f6451a380fe03c0, 0xbffd8edfe7512f28, 0xbfdb9d8c22634878, 0xbfe1d8c54df4dc33, 0xbff33da14725cea0, 0xbfe41a2947f4d144, 0xbfe4b8cb28fa151f, 0xbfe4bedd1821f84e, 0xbfe4bf5d1821f851]),
        (true, f64::from_bits(0xc0128838a2d00000), f64::from_bits(0x3fe8ee06a6a5c140), f64::from_bits(0xc048cd7642b10000), f64::from_bits(0x4041b58492e00000), 0xc012884015b213d0, &[0xc048cd7642b10000, 0x4041b58492e00000, 0x3fcc116e8d11fa00, 0x3fc39f155ed1798a, 0xc038b9d72d522e87, 0xbfc90e4684c0845c, 0xc028ebf3ba5baf8f, 0xc0013c3fa5c82981, 0xc004f590a5cdbd3e, 0xc01e2957e3cf1edf, 0xc00fc9d0293e139a, 0xc0108218ecc18aff, 0xc01755b8684854ef, 0xc011d227d960c123, 0xc01258b01f0fde0c, 0xc012853e1471f2c5, 0xc012883015b213ce, 0xc012884015b213d0]),
        (true, f64::from_bits(0x3ffbb8040b400000), f64::from_bits(0x3fa14d92ae93f566), f64::from_bits(0xc02efcfe4cd00000), f64::from_bits(0x40464ac2e1000000), 0x3ffbb813f4c568df, &[0xc02efcfe4cd00000, 0x40464ac2e1000000, 0xc0271846533073b0, 0x403084b14c33e314, 0x3fdbf155ec169ec0, 0x3fe3aceb679c0e66, 0x40212218a770c387, 0x3ff1b9d149ac7870, 0x40135952d0a65295, 0x3ff9ad359a446895, 0x3ffba05cf861034b, 0x3ffbb7d3f4c568dc, 0x3ffbb813f4c568df]),
        (true, f64::from_bits(0xc00fb44042900000), f64::from_bits(0x40343e195c2ec131), f64::from_bits(0xc02b391a5f3c0000), f64::from_bits(0x403c513439a20000), 0xc00fb4407bf77583, &[0xc02b391a5f3c0000, 0x403c513439a20000, 0xc0290a7cbde0c178, 0x401f97ebb5633e88, 0xc01bc779e033564d, 0xc01acdf6cc53c2e6, 0x3fe327d3a43dee88, 0xc0159836134b83da, 0xc014ba1faac75652, 0xc0025525363f9881, 0xc011763a8ae8ad2c, 0xc0114f1ad0e67150, 0xc00a79ad6c063d90, 0xc010982936bff032, 0xc01062bf9509433f, 0xc00d9f964b0c6207, 0xc0100711f6e05911, 0xc00fd4d9a0a5df71, 0xc00eba37f5d920bc, 0xc00fbaffc7de6cea, 0xc00fb46dc48379f5, 0xc00fb4407bf77583, 0xc00fb4207bf7757f]),
        (true, f64::from_bits(0x4002bc242b500000), f64::from_bits(0x4052d444257b568b), f64::from_bits(0xc040dd660d3a0000), f64::from_bits(0x4045fb13b2600000), 0x4002bc23e54eead1, &[0xc040dd660d3a0000, 0x4045fb13b2600000, 0xc008c20a31cf8720, 0xc007eae29097a785, 0x40347c6589568587, 0xc00344ba199548cf, 0x402213ce4623dc6d, 0x3fe34dc583415210, 0x3fe834bea1ee7184, 0x4013971a3042c386, 0x3ff8e7e7c25b8afa, 0x3ffaa84ed8856a0d, 0x400a412de6641e0a, 0x4000ddaa46fe5749, 0x40010c5e0e5cb556, 0x4005a6c5fa6069b0, 0x4001e76fcd29ab52, 0x40021d842c5ed8fe, 0x4003e225135fa157, 0x400287d019d07cad, 0x4002a6d120949b5c, 0x4003447b19fa1e5a, 0x4002b77c5354a846, 0x4002bbfaf6c395eb, 0x4002bc23e54eead1, 0x4002bc43e54eead3]),
        (true, f64::from_bits(0x4013d106af880000), f64::from_bits(0x3fe9ba3e3d506a3a), f64::from_bits(0xc032704824b60000), f64::from_bits(0x4047b1fe04f70000), 0x4013d105feb95bab, &[0xc032704824b60000, 0x4047b1fe04f70000, 0xc021f65b56bd0930, 0xc01a14c33d5bf914, 0x40346f659d4b80dd, 0x3ff4d9348baf5cac, 0x3ff94f73d8e37457, 0x4026045cdad9b823, 0x4008734a8e375576, 0x400b93e826c8c874, 0x401ce956e48bea40, 0x4011d159275e46b8, 0x401272489b117fe7, 0x4017adcfbfceb514, 0x40136582f6bf79e9, 0x4013bfab6d2de33f, 0x4013d06ced79e03e, 0x4013d105feb95bab, 0x4013d115feb95bad]),
        (true, f64::from_bits(0x3ff799ab6e800000), f64::from_bits(0x3fc67f2706cadad0), f64::from_bits(0xc0307aa1a8760000), f64::from_bits(0x404a923778490000), 0x3ff799a60fd64805, &[0xc0307aa1a8760000, 0x404a923778490000, 0xc02b4472cde0eafa, 0x4033c11ac4d0c541, 0xbff864bcaedcfd30, 0xbff5f72caf8de8ad, 0x402261a7f9d7e6b6, 0xbfe371b86a0452d6, 0x40112a8c7337a188, 0x3ff1e7b788a1216d, 0x3ff4ca33e1cf44b4, 0x40065d196bab72b5, 0x3ff7034a9644dcf8, 0x3ff795939019f38b, 0x3ff799a60fd64805, 0x3ff799e60fd64808]),
        (true, f64::from_bits(0xbff6d6e69be00000), f64::from_bits(0x3fb0656e99788122), f64::from_bits(0xc03f1d85444a0000), f64::from_bits(0x404a8507b7060000), 0xbff6d6ee42e4a7bd, &[0xc03f1d85444a0000, 0x404a8507b7060000, 0xc033431b6007e5c2, 0xc02ff153614dfc79, 0x403288b2deb280e2, 0xc0187958f36fab3a, 0xc0164bdb09eedcd2, 0x4019eb78386d935a, 0xc00b3132e53d0e67, 0xc004bd32292c337d, 0x3fff19be47aef336, 0xbffc84f0719f2334, 0xbff7b592f8c6f444, 0xbff6de3664715805, 0xbff6d6ee42e4a7bd, 0xbff6d6ae42e4a7ba]),
        (true, f64::from_bits(0xbfc8e40da0000000), f64::from_bits(0x3f62c82433d1a695), f64::from_bits(0xc0482720ad700000), f64::from_bits(0x4040c3368d9f0000), 0xbfc8e40d2876a287, &[0xc0482720ad700000, 0x4040c3368d9f0000, 0x402438c00fef42be, 0x401ddc2857381d68, 0xc0346b9ba288fc53, 0x40033cd90d7dc690, 0x3fd5883c5840d980, 0xbfc5ae0f5276c260, 0xbfc8de303409a8c7, 0xbfc8e40d2876a287, 0xbfc8e60d2876a28a]),
        (true, f64::from_bits(0x3ff786ab9f800000), f64::from_bits(0x40492a39cdcaac8b), f64::from_bits(0xc03acb222cb20000), f64::from_bits(0x4033198bd2de0000), 0x3ff786b3424aacfd, &[0xc03acb222cb20000, 0x4033198bd2de0000, 0x40244655fe3168a1, 0x4021ecc886750672, 0xc021d4bde9777cc6, 0x40105462a3332d73, 0x400ef448a430b068, 0xc0042f5780d6a158, 0x4005d3db84046fe2, 0x40045213becce696, 0x3f815e1efb229f00, 0x3ffd2c87c36eb5e4, 0x3ffcb12abc7f0347, 0x3fecd3e6fa754885, 0x3ffa44c4d26bbc0c, 0x3ff9a60832e53509, 0x3ff407fdd80feca6, 0x3ff83bccb5579cc6, 0x3ff7e9decf38c427, 0x3ff5f8ee53a45866, 0x3ff7a02b9ad5b597, 0x3ff7889b8ac0a8a6, 0x3ff786b3424aacfd, 0x3ff78673424aacfa]),
        (true, f64::from_bits(0x4007aa19c3200000), f64::from_bits(0x40125927132a0bad), f64::from_bits(0xc030118bea2c0000), f64::from_bits(0x4047b17516ab0000), 0x4007aa19a3266e73, &[0xc030118bea2c0000, 0x4047b17516ab0000, 0xc026e415fc23c887, 0x4031f86f97a20dde, 0x4002ce8b3b043678, 0x4002d1e8ae1c501d, 0x402452acad6597e2, 0x4002e0fb2c894fe7, 0x40190aeb7887ebdc, 0x40032b2f4f3690e5, 0x4011504190119a27, 0x4004a175da5ea230, 0x400ba0fc7d40eb3f, 0x40073f5d4670afe5, 0x400779bee5945ecb, 0x40098d5db16aa505, 0x4007a114f984669e, 0x4007a9f10f751605, 0x4007aa19a3266e73, 0x4007aa39a3266e76]),
        (true, f64::from_bits(0x4011727b96b00000), f64::from_bits(0x4007b6b8e3407027), f64::from_bits(0xc035424718ee0000), f64::from_bits(0x4049517d0c3e0000), 0x4011727eaa0792f9, &[0xc035424718ee0000, 0x4049517d0c3e0000, 0xc025a5de3c7248e2, 0xc02057334566e113, 0x40353bb03ae447bc, 0x3fd8868acadfece0, 0x3fe55e0eb5c6d06e, 0x4025e6a0b0927e40, 0x4001d7ff5d088096, 0x4004e2c34c864afc, 0x401b1f5183b410ff, 0x400e62e5ff121e4a, 0x400eff92bb9e4a11, 0x40154f8d70c19b04, 0x4010940f79eb8f9a, 0x401102225ed3570d, 0x401328d7e7ca7908, 0x401152f4c28fb3ce, 0x40116fc33706d9ba, 0x4011726eaa0792f7, 0x4011727eaa0792f9]),
        (true, f64::from_bits(0x4012d710b6b80000), f64::from_bits(0x3fe57cb58c5ec9b1), f64::from_bits(0xc03424b217120000), f64::from_bits(0x402e7febb6380000), 0x4012d710bb54db46, &[0xc03424b217120000, 0x402e7febb6380000, 0x40296eb3a3285e7a, 0xc00db56115f74308, 0x40147831797c1c9c, 0x40146e33498fd9a1, 0x3fe64e0afa50e078, 0x401444afd24deb8f, 0x40070e713198079e, 0x4013bb650c8923ee, 0x400f429da55527bd, 0x40130c0d49e03423, 0x4012db59e8d640c0, 0x4012d720fd6d28a8, 0x4012d710bb54db46, 0x4012d700bb54db44]),
        (true, f64::from_bits(0x3fc215a088000000), f64::from_bits(0x3fa398177ae46285), f64::from_bits(0xc04b0ecea3780000), f64::from_bits(0x404c6d54c2550000), 0x3fc215d56452190e, &[0xc04b0ecea3780000, 0x404c6d54c2550000, 0xc002504cf8dfe890, 0xc0021d01f89c3a36, 0x403b4b84a2cb3c5c, 0xc0013da472eebe2b, 0x402923d0146d6496, 0xbffb25dd55e1ec4a, 0x4015bf1469b1270c, 0xbfe1ff8ba0ec4402, 0xbf3ed683f8c45000, 0x3fc1232f59b74428, 0x3fc213d56452190c, 0x3fc215d56452190e]),
        (true, f64::from_bits(0x3ffee53faf800000), f64::from_bits(0x3ff1a4c4bc393700), f64::from_bits(0xc02e46a03d2c0000), f64::from_bits(0x404a5e6891bf0000), 0x3ffee53c529d0c6a, &[0xc02e46a03d2c0000, 0x404a5e6891bf0000, 0xc0294d9f0fa3f89f, 0x40340b00cdd601d8, 0xbff6db18596c3f58, 0xbff47a94d59444be, 0x4022c357807cbd8c, 0xbfdc10dd8051dd0a, 0x4011e2d0947a2ea3, 0x3ffc86faefa82444, 0x3ffcd80f5fae95a7, 0x400918d46c65d40c, 0x3ffdb22506c8c656, 0x4003f8f377e51b9c, 0x3ffe9da28bfe08c8, 0x3ffee31e097b09a2, 0x3ffee53c529d0c6a, 0x3ffee57c529d0c6e]),
        (true, f64::from_bits(0xbffaf31d44400000), f64::from_bits(0x3fd35d2000a49620), f64::from_bits(0xc034edea104e0000), f64::from_bits(0x40272fe8ceac0000), 0xbffaf31d2891a2d1, &[0xc034edea104e0000, 0x40272fe8ceac0000, 0x400bf40ca7d8b364, 0x400783ca9539d912, 0xc021fd70bda6c4de, 0x3fd755d3f6e1b728, 0xbf966bb02dbc4080, 0xc01208a695bda2fe, 0xbff19dce21b271e5, 0xbff5f055815cfa29, 0xc00784bbf614e188, 0xbff9a83a3e6afb6f, 0xbffad9e2dbe8772f, 0xbffaf2b934ba1f2f, 0xbffaf31d2891a2d1, 0xbffaf35d2891a2d4]),
        (true, f64::from_bits(0x40017c1b0f200000), f64::from_bits(0x3fdd52a0c1b04fcc), f64::from_bits(0xc03b36df37920000), f64::from_bits(0x404d9a3e133d0000), 0x40017c19004ee759, &[0xc03b36df37920000, 0x404d9a3e133d0000, 0xc030c779ebc15136, 0xc02a237fa30536ac, 0x4037115e2a7bb256, 0xc00735a902109c0c, 0xc003e311a62c50bc, 0x402494fbf5b6283f, 0xbfd4a5c206408548, 0x3fc50cc91a6b5690, 0x4014e92f1a1fd59a, 0x3ff8411864088b24, 0x3ffb945e8d8e2937, 0x400bce46bd835fe8, 0x4000585b7cc9afb2, 0x40014be5ae7e686e, 0x40017a648129bc70, 0x40017c19004ee759, 0x40017c39004ee75b]),
        (true, f64::from_bits(0xc007c9566f900000), f64::from_bits(0x3f6be2efd9b0ecba), f64::from_bits(0xc04913b9105f0000), f64::from_bits(0x403169bbd9720000), 0xc007c9546c68d366, &[0xc04913b9105f0000, 0x403169bbd9720000, 0x40242bbda1226bba, 0xc03408c9a8166511, 0xbff4c8c4860414a8, 0xc00221889e7c1e0f, 0xc0264cfabbe5e8d3, 0xc006d0765f4059be, 0xc007c5df17484b98, 0xc007c9546c68d366, 0xc007c9746c68d369]),
        (true, f64::from_bits(0x3fd46ad191000000), f64::from_bits(0x40461a29d8d14647), f64::from_bits(0xc04a940ad17f0000), f64::from_bits(0x404d1638ed510000), 0x3fd46a8ee21af49b, &[0xc04a940ad17f0000, 0x404d1638ed510000, 0xc01021c235096ed8, 0xc010069c1e18b88a, 0x403b1565698de8ee, 0xc00f014559472f00, 0x4027353cbe65030e, 0xc008f3179b8723d8, 0x4010f876d7833a18, 0xbfc430ce9ee3e9b0, 0xbfc314843cd2de74, 0x40005fd2b59ca325, 0xbfba2e946fe80735, 0x3fef1cbc243ac5d7, 0x3fc199181887f49e, 0x3fc5a1a29a0c5cae, 0x3fe24292655eee82, 0x3fd0f2142462155e, 0x3fd26deb6b04cc71, 0x3fdb79881ae154ba, 0x3fd3e149fe3e76d4, 0x3fd45d993183a5c7, 0x3fd46a8ee21af49b, 0x3fd46b8ee21af49e]),
        (true, f64::from_bits(0xc00274ee8fa00000), f64::from_bits(0x404ea4eb76533758), f64::from_bits(0xc0424b4d29d10000), f64::from_bits(0x40430017bcfa0000), 0xc00274ef19eaafc2, &[0xc0424b4d29d10000, 0x40430017bcfa0000, 0xc0205bcd4a41af92, 0xc02012849962267e, 0x402df6ed2d42ecc2, 0xc01ce92dae2195f8, 0x400f04acac64438c, 0xc00c0eccef2cf354, 0xc00b9e3e29a9e61c, 0x3fcb337415d2eb80, 0xc0091440809be5d4, 0xbff761093f3eb71c, 0xc002992a14c469e2, 0xc0029852e97a022d, 0xbffe48d789195dbb, 0xc0029513b7d4a889, 0xc000dcbfbe30abb3, 0xc0028b0fba6f21de, 0xc001b3e7bc4fe6c8, 0xc0027c184ab11233, 0xc002752a688aa7c2, 0xc00274ef19eaafc2, 0xc00274cf19eaafc0]),
        (true, f64::from_bits(0x4013df4f96b80000), f64::from_bits(0x3fe1c26d1ec011d4), f64::from_bits(0xc02d944bcc2c0000), f64::from_bits(0x403c96a87b240000), 0x4013df4c37cfb256, &[0xc02d944bcc2c0000, 0x403c96a87b240000, 0x3ff3d2e25ca9e270, 0x3ff5c4c99dc97dea, 0x402df2f5150097de, 0x40004eb964db81b6, 0x40210351b71bbc26, 0x4011dbf04ed0ab3e, 0x401231a2853fd6cb, 0x401a1c22f9bba78c, 0x401313f1e23d12e9, 0x4016980a6dfc5d3a, 0x4013c0938696b417, 0x4013dd89f442acf3, 0x4013df4c37cfb256, 0x4013df5c37cfb258]),
        (true, f64::from_bits(0x400f1462fc900000), f64::from_bits(0x4013a67365af323d), f64::from_bits(0xc042be4ff1ac0000), f64::from_bits(0x40431add2c460000), 0x400f1465e8428b6b, &[0xc042be4ff1ac0000, 0x40431add2c460000, 0x402562b2975715ea, 0x4024f3f0b6f516ce, 0xc02b02a787dd749a, 0x4022776c4c4115f7, 0xc00116767738bd44, 0x40122d36d8acce71, 0x401220182a8194ce, 0x3ff329b9ddca6c58, 0x4011dcbbc1ebe7b4, 0x4006a72a395e82ca, 0x4010a73be809397e, 0x401045ffb74059e5, 0x400b9994d3ef9b4a, 0x400f8af57a687a8e, 0x400f2fae07098c91, 0x400f15bd694f729c, 0x400f1465e8428b6b, 0x400f1445e8428b67]),
        (true, f64::from_bits(0x4010d88b27280000), f64::from_bits(0x3f9734b7d5a80853), f64::from_bits(0xc044d30c68990000), f64::from_bits(0x403e9f747e680000), 0x4010d88b2ef23809, &[0xc044d30c68990000, 0x403e9f747e680000, 0x4032a1b617c4ed7b, 0x402ffe6efe49f262, 0xc029a6e1520d06ce, 0x402029a6f1cb370a, 0x401cb6fe12847a9c, 0xc00696c491959300, 0x401502d12dd9128d, 0x4011eef31cb50498, 0x4010e9f7fcfdbaa9, 0x4010d8bd259a1243, 0x4010d88b2ef23809, 0x4010d87b2ef23807]),
        (true, f64::from_bits(0x3fd77c5bed000000), f64::from_bits(0x3f5a144c991ac787), f64::from_bits(0xc048a43c2abe0000), f64::from_bits(0x4042214432e20000), 0x3fd77cdac61ad15a, &[0xc048a43c2abe0000, 0x4042214432e20000, 0x40239880812aa524, 0x401c22da8f637ea6, 0xc0351fe0d8d1902c, 0x400413fbd0a0cc3a, 0x3fe4ffe62d7053d2, 0x3fd80e372c85a48e, 0x3fd77cdac61ad15a, 0x3fd77bdac61ad157]),
        (true, f64::from_bits(0xbfdc524821000000), f64::from_bits(0x4038023b97ef076a), f64::from_bits(0xc04cbdd3d07c0000), f64::from_bits(0x4028606e53ac0000), 0xbfdc52409bf4328a, &[0xc04cbdd3d07c0000, 0x4028606e53ac0000, 0x4026e12c94ca2ca8, 0xc0370588ab4974d6, 0x401c38b73f9a66bb, 0x40168a83e20702f6, 0xc02162e7b2c7b419, 0x3ff8ab7294ba6704, 0x3ff65164dc460a01, 0xc00d31762e7de5b2, 0x3fe2e69b3be53f09, 0x3fdab28810bb0c7b, 0xbff9db252c668423, 0xbfc55fbfe989f596, 0xbfc91803f45d114b, 0xbfecfe25aaf2264d, 0xbfd4812806d68dbc, 0xbfd756d8d8c648ef, 0xbfe454c90baaa562, 0xbfdabda10d6f35be, 0xbfdbfc1f5da3b651, 0xbfdc4e4db3d9f66c, 0xbfdc52409bf4328a, 0xbfdc53409bf4328e]),
        (true, f64::from_bits(0x400b8a3460200000), f64::from_bits(0x4025e4e154525468), f64::from_bits(0xc044170881690000), f64::from_bits(0x403f311b15020000), 0x400b8a34a446a2f2, &[0xc044170881690000, 0x403f311b15020000, 0x40309480ce8bcf07, 0x402dc817e08d324e, 0xc0294a05128b66da, 0x401e605976bf9728, 0x401ceec0bc868b15, 0xc005a5496890429e, 0x40155c32e96bb4f2, 0x4014486b9533c993, 0x3ff2eb8dc1d75088, 0x400fffd727c2383b, 0x400f8e1e1dcbbc26, 0x400481f27f5bb235, 0x400d8333d3792ac3, 0x400cf87bf4222f1a, 0x4008bd3739bef0a8, 0x400c0202e5ce2ef8, 0x400bb4f85467018c, 0x400a3917c712f91a, 0x400b92f7f1295f88, 0x400b8a6d0f1fedbd, 0x400b8a34a446a2f2, 0x400b8a14a446a2ef]),
        (true, f64::from_bits(0xc001c4799bb00000), f64::from_bits(0x3f5653dd005c6dcd), f64::from_bits(0xc042c2b42d940000), f64::from_bits(0x4040b6c6d1af0000), 0xc001c479a04966d0, &[0xc042c2b42d940000, 0x4040b6c6d1af0000, 0xc003878787b89290, 0xc002e16160102313, 0x402f1161775bfb9d, 0xc002199e05db643d, 0xc001c49dfed15e4d, 0xc001c479a04966d0, 0xc001c459a04966ce]),
        (false, f64::from_bits(0xbfa62520e0000000), f64::from_bits(0x3fd6e2f5f84c40ed), f64::from_bits(0xc01b7d8432100000), f64::from_bits(0x402052a951d00000), 0xbfa62571c1a27312, &[0xc01b7d8432100000, 0x402052a951d00000, 0xc0188e8286a9a869, 0x3ff02da039ecaf2c, 0xbff6c789760bb266, 0xbfd37ccea36da968, 0xbf9b02a45b821790, 0xbfa68df11cd0d1c6, 0xbfa62571c1a27312, 0xbfa61d71c1a2730f]),
        (false, f64::from_bits(0x3fa77c93e4000000), f64::from_bits(0x3feab50375d61592), f64::from_bits(0xc018cff543d00000), f64::from_bits(0x4022d3f7cb800000), 0x3fa77e5236fedd3e, &[0xc018cff543d00000, 0x4022d3f7cb800000, 0xc018c98fb3c4a4ac, 0x3ff9bcbfc676b6a8, 0xc010591fbffde6d4, 0xbff3d3df9cc07254, 0x3fc7a380a6d91150, 0xbfa4249da7a7a8e8, 0x3fa4fae2cc42dbca, 0x3fa77e5236fedd3e, 0x3fa7765236fedd3b]),
        (false, f64::from_bits(0xbfebbd2171400000), f64::from_bits(0x3fba881405d3e5bd), f64::from_bits(0xc01bb82ce8200000), f64::from_bits(0x40225aeae8780000), 0xbfebbd226ae6a4e7, &[0xc01bb82ce8200000, 0x40225aeae8780000, 0xc00d48cdba6a5d81, 0x4006116ef3bad13f, 0xbff61287bb40cff8, 0xbfeb273021b344a4, 0xbfebc125ee0be597, 0xbfebbd226ae6a4e7, 0xbfebbca26ae6a4e4]),
        (false, f64::from_bits(0x3fe40efbe2800000), f64::from_bits(0x3fbe6a5ce9322b20), f64::from_bits(0xc0211c3fd6700000), f64::from_bits(0x4019319f0d100000), 0x3fe40f3208b9449d, &[0xc0211c3fd6700000, 0x4019319f0d100000, 0xc003e7b6eca05cb2, 0x3ffe7b872d7fa34c, 0x3fd880765204ebbc, 0x3fe37a5ca0de56ac, 0x3fe40f3208b9449d, 0x3fe40eb208b9449a]),
        (false, f64::from_bits(0x3ff65bb86fc00000), f64::from_bits(0x4012079cf9e10a45), f64::from_bits(0xc0237158dc100000), f64::from_bits(0x40217856b7600000), 0x3ff65bd26a38590c, &[0xc0237158dc100000, 0x40217856b7600000, 0xc0237150dc0ffffe, 0xbfdf8fa24affffe0, 0x40107bd9a5080001, 0xbfdf8ea24affffdc, 0x3ffd05df00b00007, 0xbfc1f3742655d23c, 0x3feac7707be545bf, 0x3ff534cb9f515173, 0x3ff826164acbaaba, 0x3ff614860bfce730, 0x3ff65f772e374134, 0x3ff65b926a385909, 0x3ff65bd26a38590c]),
        (false, f64::from_bits(0x4003fcf187700000), f64::from_bits(0x3fd914ca411cc04d), f64::from_bits(0xc01e217b44000000), f64::from_bits(0x401ccd68c9300000), 0x4003fcf2a662c7a9, &[0xc01e217b44000000, 0x401ccd68c9300000, 0xc014f38270e43bd0, 0x3fef6799612f10c0, 0x40105d2dfaaaf10c, 0x400054e45e9dec30, 0x4004724a69b03c72, 0x4003f229d1617706, 0x4003fcd2a662c7a7, 0x4003fcf2a662c7a9]),
        (false, f64::from_bits(0x4000405564800000), f64::from_bits(0x3fe43583313e72a7), f64::from_bits(0xc0234ec0a7d80000), f64::from_bits(0x402146f30dd00000), 0x40004054faf09e9e, &[0xc0234ec0a7d80000, 0x402146f30dd00000, 0xc022be80341b5f09, 0xbfd778d264b5f0a0, 0x40108b2c7aaa507b, 0x3fe3dbb5ebb42f16, 0x400306a33820d65e, 0x3ffdcd04d5d83701, 0x40001b3db2012aec, 0x4000409d5b54de39, 0x40004054faf09e9e, 0x40004074faf09ea0]),
        (false, f64::from_bits(0xbff9c3a005800000), f64::from_bits(0x4004f7f4266b6501), f64::from_bits(0xc0194ee4e8d00000), f64::from_bits(0x4019715de7c00000), 0xbff9c39d14df8567, &[0xc0194ee4e8d00000, 0x4019715de7c00000, 0xc0194ed4e8cffffd, 0x3f91447f78000100, 0xc018f3882c366acd, 0xc008e243acbe6acc, 0xbff8bfbaadce6aca, 0xbffca59c76510432, 0xbffa03b0b46c38f4, 0xbff9c8d6978e1289, 0xbff9c39d14df8567, 0xbff9c3dd14df856a]),
        (false, f64::from_bits(0xbff059616aa00000), f64::from_bits(0x3ffa341b7be0246a), f64::from_bits(0xc020cbdabb500000), f64::from_bits(0x401d32cff7800000), 0xbff059695ada3f22, &[0xc020cbdabb500000, 0x401d32cff7800000, 0xc020cbd2bb4ffffe, 0xbfe19355fc7ffff0, 0xc0131d0a039a2103, 0xc0054f74c32a2101, 0xbff9b44a424a20fd, 0xbff13efaa045107a, 0xbff01f7783439a63, 0xbff05c1199276c0b, 0xbff059695ada3f22, 0xbff059295ada3f20]),
        (false, f64::from_bits(0x40044203ed700000), f64::from_bits(0x3fd0a54cbb3cfcf6), f64::from_bits(0xc01b7ee2ce800000), f64::from_bits(0x4021e1a715980000), 0x400441fb51a87809, &[0xc01b7ee2ce800000, 0x4021e1a715980000, 0xc01066f407fd9bbe, 0x40035c5a23326442, 0x400500e2941bd2b5, 0x40043f3acf27c94a, 0x400441fb51a87809, 0x4004421b51a8780c]),
        (false, f64::from_bits(0xc00378eee6800000), f64::from_bits(0x4004dc764656148a), f64::from_bits(0xc02017f004100000), f64::from_bits(0x401b7c7fc5300000), 0xc00378e93b7e6b9c, &[0xc02017f004100000, 0x401b7c7fc5300000, 0xc02017e8040ffffe, 0xbfe2cd410bbffff0, 0xc01ff1e38599969c, 0xc01125c5d388cb4d, 0xc0037f6df500cb4b, 0xc0035ff6cdf5ae46, 0xc00379093b7e6b9e, 0xc00378e93b7e6b9c]),
        (false, f64::from_bits(0x40025f15b3500000), f64::from_bits(0x3fbef5ca38021023), f64::from_bits(0xc022dcc7f1c00000), f64::from_bits(0x401a044465200000), 0x40025f119aeb03ca, &[0xc022dcc7f1c00000, 0x401a044465200000, 0xbfede34019455ce0, 0x3ff80efa9533129c, 0x4002c8aa7e7f5b76, 0x400259f2b3e6d41c, 0x40025f119aeb03ca, 0x40025f319aeb03cc]),
        (false, f64::from_bits(0x3ff9069124400000), f64::from_bits(0x3ff6f7f852ce0833), f64::from_bits(0xc01c379e23100000), f64::from_bits(0x4018a8a84c400000), 0x3ff9069071990d39, &[0xc01c379e23100000, 0x4018a8a84c400000, 0xc01c254887c5856b, 0xbfdbe501dc2c2b50, 0x4006ea582e7d3d4b, 0x3fa9854b8beec1a0, 0x3ff7506d5cacf851, 0x3ffb19f6f253dc4e, 0x3ff8de15ee80f7aa, 0x3ff906f349a2a196, 0x3ff9069071990d39]),
        (false, f64::from_bits(0x3fe6007963400000), f64::from_bits(0x3fc7301d350843f1), f64::from_bits(0xc0218979adb80000), f64::from_bits(0x40222fc65e900000), 0x3fe60070c623b24a, &[0xc0218979adb80000, 0x40222fc65e900000, 0xc015c71445724698, 0x3ffd30f0ef5b72d0, 0xbf986614404b7280, 0x3fe3b15ddd33b23d, 0x3fe6059c79af56b2, 0x3fe60070c623b24a, 0x3fe600f0c623b24d]),
        (false, f64::from_bits(0x3ff0e4bd14000000), f64::from_bits(0x3ff450bcb10739c5), f64::from_bits(0xc020e9c5fdc00000), f64::from_bits(0x4020a0c19c480000), 0x3ff0e4bc7daa56f0, &[0xc020e9c5fdc00000, 0x4020a0c19c480000, 0xc020e8eb5bff3125, 0xbfb20a6fedcc4980, 0x40107cacbc6c676d, 0xbf7507fbf2e284e0, 0x4000776abd6faecc, 0x3fdd2fed5dbbacc0, 0x3ff41d6869272464, 0x3fef2bd3752c43e9, 0x3ff0bb1d810260ba, 0x3ff0e517e92b4769, 0x3ff0e4bc7daa56f0]),
        (false, f64::from_bits(0x3ff4da325c400000), f64::from_bits(0x3fe8b3067fe355e4), f64::from_bits(0xc01b69073d100000), f64::from_bits(0x4019dee7f2f00000), 0x3ff4da2adbad64f2, &[0xc01b69073d100000, 0x4019dee7f2f00000, 0xc01a6c2f0b473d6c, 0xbfb1a8e30ae7ad80, 0x4009984466c4614a, 0x3fddf795f4c8dbc2, 0x3ffd5737255d7cc2, 0x3ff21252191df8d5, 0x3ff51dafc86102e6, 0x3ff4d5943abd8f8e, 0x3ff4da2adbad64f2, 0x3ff4da6adbad64f5]),
        (false, f64::from_bits(0x4004cf1f41a00000), f64::from_bits(0x3fd01f159a474dfb), f64::from_bits(0xc01ec6f9c9000000), f64::from_bits(0x401e0b55b2800000), 0x4004cf1f6dba7b2c, &[0xc01ec6f9c9000000, 0x401e0b55b2800000, 0xc00c27ca9a609f34, 0x3fffeee0ca9f60cc, 0x4007e0fd01c50ec9, 0x400492b9d7d84b0a, 0x4004cc3f2b60d6fa, 0x4004cf1f6dba7b2c, 0x4004ceff6dba7b29]),
        (false, f64::from_bits(0xbfe1adc527000000), f64::from_bits(0x3fba6a51d89748fc), f64::from_bits(0xc01f139c7a000000), f64::from_bits(0x401bb2f51f600000), 0xbfe1adc541e996f9, &[0xc01f139c7a000000, 0x401bb2f51f600000, 0xc00996ed50379396, 0x3ffdcefcee886c6c, 0xbfec36b84c58aa58, 0xbfe16ffa4f7f5065, 0xbfe1aed352b3889f, 0xbfe1adc541e996f9, 0xbfe1ad4541e996f7]),
        (false, f64::from_bits(0xbff7a12f78600000), f64::from_bits(0x3fcef5cf85aa1876), f64::from_bits(0xc0212823f3480000), f64::from_bits(0x4018ef1cf3800000), 0xbff7a120e31d00b2, &[0xc0212823f3480000, 0x4018ef1cf3800000, 0xc01a915b5708b288, 0xbfca23e6388b2880, 0xc002ec3910e8b430, 0xbff9c5a158036102, 0xbff79553d0865b04, 0xbff7a160e31d00b5, 0xbff7a120e31d00b2]),
        (false, f64::from_bits(0xc0072f859ca00000), f64::from_bits(0x401087740b588084), f64::from_bits(0xc01e8da975500000), f64::from_bits(0x40204cac7cb80000), 0xc0072f8536e7e0e2, &[0xc01e8da975500000, 0x40204cac7cb80000, 0xc01e8d99754ffffc, 0x3fd05dfc21000020, 0xc01e8d89754ffff8, 0xc00d87a9b33ffff6, 0xbffb7bea2f1ffff2, 0xc00d6a0c3a5126b3, 0xc0059400a8f09356, 0xc00a13b6b208bfb2, 0xc007d3dbad7ca984, 0xc006df2e7d164447, 0xc0073d27f5004288, 0xc007309a10a55523, 0xc0072f8536e7e0e2, 0xc0072fa536e7e0e5]),
        (false, f64::from_bits(0x400739c6e0800000), f64::from_bits(0x3fc3f11709eaa4ff), f64::from_bits(0xc022492fe7b00000), f64::from_bits(0x402365ca4ed80000), 0x400739c7aaa321a3, &[0xc022492fe7b00000, 0x402365ca4ed80000, 0xc00a6011d1c31102, 0x40099b8bb4ce777e, 0x4005e811e1e58487, 0x400731f8e0edf803, 0x400739c7aaa321a3, 0x400739a7aaa321a0]),
        (false, f64::from_bits(0x3ff4f91c81c00000), f64::from_bits(0x3fd60dfafa9533ba), f64::from_bits(0xc021285dc0f00000), f64::from_bits(0x4020c385cd800000), 0x3ff4f91c5b5f878c, &[0xc021285dc0f00000, 0x4020c385cd800000, 0xc01c8ff950864ce6, 0x3fe3dc4929e6cc68, 0x40057c513da15fdf, 0x3ff27b99b9eaab8f, 0x3ff50fcd0a4a8b88, 0x3ff4f87f653bcbdc, 0x3ff4f91c5b5f878c, 0x3ff4f95c5b5f878f]),
        (false, f64::from_bits(0xbfeeab37c2c00000), f64::from_bits(0x3fd7ebcf36df22a4), f64::from_bits(0xc0214b98f4500000), f64::from_bits(0x402144eb4e300000), 0xbfeeab0f4a0922c6, &[0xc0214b98f4500000, 0x402144eb4e300000, 0xc02063cb8ad16414, 0x3fcc23f86bd37d80, 0xc0074ccbace4e3e8, 0xbff65c5264eb9dc7, 0xbfed0442463986a4, 0xbfeecec1e20c7565, 0xbfeeab8f4a0922ca, 0xbfeeab0f4a0922c6]),
        (false, f64::from_bits(0xc003e4cc68c00000), f64::from_bits(0x3fe8fc57db61251a), f64::from_bits(0xc0238bd56cd00000), f64::from_bits(0x4023ad2463a80000), 0xc003e4d855ecc77c, &[0xc0238bd56cd00000, 0x4023ad2463a80000, 0xc0238b2bea9c7284, 0x3fa0fc3c85c6be00, 0xc020cf65c439d506, 0xc010be6987b40e48, 0xc0009c710ea880cc, 0xc006575058e9a154, 0xc004472cfabb1cdf, 0xc003e2544a9becd5, 0xc003e4d855ecc77c, 0xc003e4b855ecc77a]),
        (false, f64::from_bits(0x40029e6003100000), f64::from_bits(0x3fe2b183ac9c6a5b), f64::from_bits(0xc01f25de5e600000), f64::from_bits(0x4022bc1850780000), 0x40029e595cdf9529, &[0xc01f25de5e600000, 0x4022bc1850780000, 0xc01e0728819c8148, 0x3fedc4207d4dfae0, 0x4014985a584cdfae, 0x3ff6cd211ca928a8, 0x400a4ba29f7729d8, 0x4000a7a4c08735e9, 0x4002d04c8de7c1c5, 0x40029ab818b0bb2c, 0x40029e595cdf9529, 0x40029e795cdf952b]),
        (false, f64::from_bits(0x3ffef5f84be00000), f64::from_bits(0x3fc5e28f1613d278), f64::from_bits(0xc022d782a8b80000), f64::from_bits(0x402000260d680000), 0x3ffef5f868e328fc, &[0xc022d782a8b80000, 0x402000260d680000, 0xc00ec7b30aa0b1fe, 0x40009c72957fa702, 0x3ffdab28ceae5ec2, 0x3ffef1fad35a00c8, 0x3ffef5f868e328fc, 0x3ffef5b868e328f8]),
        (false, f64::from_bits(0x3fcf44209a000000), f64::from_bits(0x3fe651a3d564f183), f64::from_bits(0xc01f7cd294d00000), f64::from_bits(0x4021a42d25380000), 0x3fcf4353d3bd76de, &[0xc01f7cd294d00000, 0x4021a42d25380000, 0xc01f51d261b54457, 0x3fdfb43f45d5dd50, 0xbfeb141e79c63af8, 0x3fc20223ecc34f8a, 0x3fce20511311d00d, 0x3fcf4553d3bd76e2, 0x3fcf4353d3bd76de]),
        (false, f64::from_bits(0xbfb3845d1a000000), f64::from_bits(0x3fc68de29e6e2bc3), f64::from_bits(0xc0237aa948480000), f64::from_bits(0x40184d9bab700000), 0xbfb382cd86caa63f, &[0xc0237aa948480000, 0x40184d9bab700000, 0xc0144f6e3f04acc0, 0x3fdff16b635a9a00, 0xbfd70d62085de508, 0xbfb72b30aad442f0, 0xbfb382cd86caa63f, 0xbfb386cd86caa641]),
        (false, f64::from_bits(0x400639fc9d700000), f64::from_bits(0x4012614e4d40bd90), f64::from_bits(0xc0205c6ba9e00000), f64::from_bits(0x4023d2a5a4780000), 0x400639fc22aff8cc, &[0xc0205c6ba9e00000, 0x4023d2a5a4780000, 0xc0205c63a9dffffe, 0x3febb20fd4c00010, 0x40158dc6a1c40001, 0x3febb28fd4c00013, 0x400904189c5c0004, 0x3ff5230d7b66d76a, 0x4001cacfad07b5dc, 0x4005677424b1daf0, 0x400735c66086ed7a, 0x400600b23726f1f0, 0x40063f0a123a9aca, 0x400639a7deec5030, 0x400639fc22aff8cc, 0x40063a1c22aff8cf]),
        (false, f64::from_bits(0xc0017d50a2c00000), f64::from_bits(0x3fbb91092988c1c5), f64::from_bits(0xc020cce0ba000000), f64::from_bits(0x401e06121eb00000), 0xc0017d50f0113ad1, &[0xc020cce0ba000000, 0x401e06121eb00000, 0xc01443bd000f1b83, 0x3ff384aa3d41c8fc, 0xc005a2bdefc5c9eb, 0xc001556242edb71e, 0xc0017e706f7336a1, 0xc0017d50f0113ad1, 0xc0017d30f0113acf]),
    ];

    #[test]
    fn root_search_evaluates_the_points_r_evaluates() {
        for (case, &(polynomial, r, k, lower, upper, expected_root, expected)) in
            CASES.iter().enumerate()
        {
            let seen = RefCell::new(vec![]);
            let found = root(
                |z| {
                    seen.borrow_mut().push(z.to_bits());
                    if polynomial {
                        (z - r) * (1.0 + k * ((z - r) * (z - r)))
                    } else {
                        (k * (z - r)).exp() - 1.0
                    }
                },
                lower,
                upper,
                f64::EPSILON.sqrt().sqrt(),
            )
            .unwrap();
            assert_eq!(seen.borrow().as_slice(), expected, "case {case}");
            assert_eq!(found.to_bits(), expected_root, "case {case}");
        }
    }
}
