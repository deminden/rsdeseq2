# Dispersion prior variance for one to three residual degrees of freedom

This spec fixes how rsdeseq2 sets the dispersion prior variance when the
design leaves one, two or three residual degrees of freedom. It rests on the
DESeq2 1.54.2 help page for `estimateDispersionsPriorVar`, the DESeq2 paper
(Love, Huber and Anders, 2014) and black-box runs of DESeq2 1.54.2 on 18 small
designs: [probe script](../../../scripts/provenance/probe_low_df_prior_variance.R),
[observations](../observations/low_df_prior_variance_deseq2_1542/).

## What DESeq2 does, as observed

With four or more residual degrees of freedom the prior variance is the robust
variance of the log dispersion residuals minus `trigamma(df / 2)`, floored at
0.25. With one to three, the residual distribution is too skewed for that, and
DESeq2 instead matches a simulated distribution to the residual histogram.
From the outside:

1. The result is the same for every caller seed: the procedure uses a fixed
   seed of its own and leaves the caller's random stream alone.
2. Every result is 0.25 or a point of `seq(0, 8, length = 1000)`.
3. Its value depends only on the histogram of the residuals over `-10..10` in
   bins of width 0.5, not on the residuals themselves.
4. Matching a simulated `log(chi2_df / df) + sqrt(v) * Z` (`Z` standard
   normal) on 200 candidate variances over `[0, 8]` by Kullback–Leibler
   divergence, smoothing the divergence with `loess(span = 0.2)` and taking
   the argmin on the fine grid reproduces the observations up to the noise of
   the simulation. The exact draws could not be recovered: no seed from 1 to
   200 reproduces more than 12 of the 18 cases.

Rerunning that simulation with other seeds moves DESeq2's own answer by a
median of 1 and up to 24 fine-grid steps on these designs.

## Rule

rsdeseq2 computes the quantity the simulation estimates, without the noise:

1. Observed density: residuals between −10 and 10 in right-closed bins of
   width 0.5, divided by the number of residuals and by 0.5.
2. For each of 200 candidate variances `v` evenly spaced on `[0, 8]`, the
   model density of each bin is the exact probability that
   `log(W / df) + sqrt(v) Z` falls in the bin, `W` chi-square with `df`
   degrees of freedom, again divided by 0.5. The probability is
   `E_Z[F(df · exp(b − sqrt(v) Z)) − F(df · exp(a − sqrt(v) Z))]` with `F`
   the chi-square distribution function, integrated over `Z` by eight-point
   Gauss–Legendre rules on 16 panels of `[−8, 8]`.
3. Divergence: the sum over bins of `p · log((p + ε) / (q + ε))`, with `p`
   the observed and `q` the model density and `ε` the smaller of the smallest
   positive observed density and `2 / 10000` (the density of one draw in
   10,000 simulated ones).
4. The 200 divergences are smoothed by a local quadratic fit with tricube
   weights over the nearest `floor(200 · 0.2)` candidates and an interpolated
   surface (below), evaluated on `seq(0, 8, length = 1000)`; the first
   minimiser is taken.
5. The result is the larger of that point and 0.25.

### The interpolated local quadratic fit

This is what R's `loess` with its defaults (degree 2, tricube weights,
`surface = "interpolate"`) returns for one predictor, read off black-box runs
and checked against R to 4e-14 on the fixture divergences:

- Vertices: the range of the candidates widened by 0.005 of its width on each
  side. A cell holding `k > floor(200 · 0.2 · 0.2)` candidates in `(a, b]` is
  split at its `ceil(k / 2)`-th candidate, recursively.
- At each vertex the local quadratic fit gives a value and a slope. The
  bandwidth is the distance to the `floor(n · span)`-th nearest candidate;
  weights are `(1 − (d / h)^3)^3` for `d < h` and 0 otherwise.
- Between vertices the surface is the cubic Hermite interpolant of those
  values and slopes.

## Evidence

[`crates/rsdeseq2/tests/data/low_df_prior_variance.tsv`](../../../crates/rsdeseq2/tests/data/low_df_prior_variance.tsv)
holds, for each observed design, the bin counts, DESeq2's value and the value
of an independent R implementation of this rule that uses R's own `pchisq`
and `loess` and a much finer quadrature (3,200 Gauss–Legendre nodes on
`[−10, 10]`)
([oracle script](../../../scripts/oracle/low_df_prior_variance.R)).
rsdeseq2 equals the oracle in all 18 cases. Against DESeq2, 11 cases are
identical and the rest are within 4 fine-grid steps (0.032), mean 0.56 steps:
inside DESeq2's own spread over seeds.
