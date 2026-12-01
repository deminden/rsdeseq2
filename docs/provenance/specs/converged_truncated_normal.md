# Converged moments on a truncated Gaussian interval

For a normal location `m`, scale `s > 0` and interval `[a,b]`, write
`c = clamp(m,a,b)` for the mode on the interval. Use a coordinate `t`
measured in a positive scale `h` away from `c). On either side available
inside the interval, the Gaussian density relative to its density at
`c` is

```text
g(t) = exp(-L t - (H t)^2 / 2)
H = h/s
L = (abs(c-m)/s) H
```

When the interval contains the location, `L = 0`. Otherwise the density
decreases away from the nearer endpoint. On that tail, choose a natural
scale `s / max(1, abs(c-m)/s)`. Use the smaller of the natural scale
and interval width for `h`. This retains a representable coordinate
for narrow intervals and keeps the density on a far-tail half-line close
to an exponential on its natural scale.

The scaled integrals of `g(t)`, `t g(t)` and `t² g(t)` give
the zeroth through second moments. On a Gaussian half-line the zeroth
integral is a scaled complementary error function, or the Mills ratio
`Q(x)/phi(x)` up to the coordinate scale. For a finite interval its
value is the difference of the two scaled tails at the endpoints.
Evaluate that difference as the integral over the interval itself.
This keeps the tail density and enclosed width in scale without
subtracting equal rounded CDFs.

Where both sides of the mode are present, integrate their shared span
once. It contributes twice to the mass and second moment and exactly
zero to the signed first moment. The excess span on one side supplies
the signed first moment. Divide by the total mass and form the variance
in the anchored coordinate before multiplying by `h²`. The two terms
of this variance stay comparable to the true variance even in a remote
tail. For an interval containing the location, a first moment over the
Gaussian part beyond the panel cutoff has the analytic density
difference. Factor the density at the nearer endpoint and evaluate
the residual with `expm1` so small asymmetries can still be resolved.

Integrate using the existing 16-point Gauss–Legendre nodes and weights
on panels of length at most four. Stop each side at 12 Gaussian scale
units or 48 exponential scale units, whichever coordinates the scaled
density uses. If a finite interval clips the scale further, its end is
within one integration unit. For the untrimmed Gaussian and exponential
scales these cutoffs put the omitted zeroth through second moment
integrals below `4e-18` relative to the retained ones. The pure normal
case and a zero-width interval can return their analytic results
directly. The arithmetic order is fixed.

Preserve the Compatible mixture moment and likelihood paths. In
Converged summarize mixture variance from within-component variances
and the squares of the component means' deviations, as required by the
law of total variance. Use the bounds of the component being summarized.
For truncated-normal prior components, evaluate the interval log
probabilities in the existing convolution as the scaled integral's
logarithm plus the log density at the mode and `log(h/s)`. The support,
weights supplied by the prior and the convolution's zero-centred
parameterization are unchanged.

Generate independent 100-digit moments from the standard normal density
and CDF identities. Evaluate normal mass with complementary tails when
both limits have the same sign. The acceptance gate is `1e-10` relative
for the mean and variance when the expected result is nonzero and
representable, with exact symmetry checked at zero. Cover both tails,
one-sided intervals, narrow intervals under `1e-8` standard errors,
and observation `-40`, standard error `0.15`. The latter includes both
the committed half-uniform reference mixture (its dominant component
has bounds `[-3,0]`) and a positive `[2,100]` interval.

Sources for the scaled error function, Gaussian tail integral and
quadrature are the NIST Digital Library of Mathematical Functions.
[DLMF 7.2](https://dlmf.nist.gov/7.2) ·
[DLMF 7.12](https://dlmf.nist.gov/7.12) ·
[DLMF 3.5](https://dlmf.nist.gov/3.5)
