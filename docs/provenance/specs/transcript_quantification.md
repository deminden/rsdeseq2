# Transcript overdispersion, divided counts and lengths

## Knowledge sources

- Baldoni PL, Chen Y, Hediyeh-zadeh S, et al. (2024). Dividing out
  quantification uncertainty allows efficient assessment of differential
  transcript expression with edgeR. Nucleic Acids Research 52(3), e13.
  <https://doi.org/10.1093/nar/gkad1167>. It gives the estimator, its
  moderation and the division.
- Soneson C, Love MI, Robinson MD (2015). F1000Research 4, 1521. It gives the
  abundance-weighted gene length.
- Help pages of edgeR 5.0.1 (`catchSalmon`, `catchSalmonGene`) and DESeq2 1.54.2
  (`estimateSizeFactors`), and the output format descriptions of kallisto, Salmon and
  RSEM.
- Black-box runs: `scripts/provenance/probe_edger_transcripts.R` and
  `scripts/provenance/probe_deseq2_length_factors.R`. Their results are in
  `observations/transcripts_edger_5.0.1/` and `observations/length_factors_deseq2_1542/`.

The source code of edgeR, limma, tximport and DESeq2 was not used.

## Overdispersion

Let `u[t,i,b]` be resample `b` of transcript `t` in sample `i`, with `B[i]`
resamples and mean `m[t,i]`. A sample with `m[t,i] > 0` contributes

```text
sum over b of (u[t,i,b] - m[t,i])^2 / m[t,i]    on B[i] - 1 degrees of freedom.
```

The estimate `r[t]` is the sum over samples divided by the sum `d[t]` of the
degrees of freedom. With `Q` the median, `t` running over transcripts with
`d[t] > 0`, and `d0 = 3`:

```text
prior        = max(1, Q(r) / median of F(Q(d), d0))
overdispersion[t] = max(1, (d0 prior + d[t] r[t]) / (d0 + d[t])).
```

A transcript with `d[t] = 0` gets the prior. The paper assumes the same number
of resamples and positive means everywhere. The probe shows that edgeR treats
unequal numbers and zero means as above. On four quantification programs the
formula equals edgeR's `Overdispersion` in every digit.

RSEM reports only the mean `m` and standard deviation `s` over `N` Gibbs samples.
Its contribution is `(N - 1) s^2 / m` on `N - 1` degrees of freedom. The probe
confirms it.

edgeR accepts bootstrap and Gibbs samples in one analysis, although its help
page asks for one kind. rsdeseq2 reports an error.

### Calculation

Resamples are read one at a time. Mean and centred sum of squares follow
Welford's update, so a sample needs two numbers per transcript. Samples are
summarized in parallel and added in input order. For the median of the F
distribution with 3 denominator degrees of freedom, `s^2 = 3 / (3 + d F)` has
the density `s^2 (1 - s^2)^(d/2 - 1)` in `s` up to a constant. It is
integrated with Gauss-Legendre panels, and Newton steps in a bracket find
the median.

### Compact matrix of kallistors

`kallistors quant --bootstrap-matrix` stores resamples by transcript instead of by
resample. Its [documentation](https://github.com/deminden/kallistors/blob/main/docs/bootstraps.md#compact-matrix)
defines the layout:

- `/bootstrap_matrix/est_counts`: 32-bit floats, one row per transcript and one column per
  resample, rounded to 17 binary digits.
- `/bootstrap_matrix/transcripts`: the positions of these transcripts in `/aux/ids`, from
  zero and rising. Transcripts that are not listed are zero in every resample.
- `/aux/num_bootstrap`: the number of columns.

Each row is summarized by itself, with the same updates in the same order, so the
result equals that of the same values read by resample in every bit. Gene sums need
one number per gene and resample. Rows that do not rise, positions outside `/aux/ids` and
another shape than stated are errors.

## Genes

Each resample is summed over the transcripts of a gene before the same
calculation. Resampled counts of transcripts of one gene are negatively
correlated, so transcript overdispersions do not determine it. RSEM's output
does not either, and asking for it is an error.

A gene's effective length in a sample is the mean over its transcripts weighted
by their abundance in that sample. The probe finds the same values in edgeR with
`gene.length = "tximport"`, up to the rounding of Salmon's TPM column. Where a
gene has no counts in a sample, the weights are the abundances summed over all
samples; for a gene without counts anywhere they are equal. This fallback is an
own design. edgeR's default `gene.length = "moderate"` is a different rule that no
paper or help page defines, and it is not provided.

## Divided counts

`counts[t,i] / overdispersion[t]`, rounded half to even like R's `round()`. If a count has
variance `s mu + alpha mu^2`, the divided count has mean `mu / s` and variance
`mu/s + alpha (mu/s)^2`: a negative binomial with the same dispersion. A
likelihood weight of `1/s` would also scale the quadratic term. The dispersion
and likelihood kernels take integers. The simulation in
`docs/reports/transcripts-0.13.0.md` measures what rounding costs.

## Lengths

Salmon and kallisto report the annotated length where they cannot estimate an
effective one. The probe finds that edgeR replaces an effective length less
than 0.5 below the annotated length by the smallest other effective length of
that transcript. rsdeseq2 does the same. A transcript without any estimate
keeps its lengths, which are equal and have no effect.

RSEM reports an effective length of zero for transcripts shorter than the
fragments. It is raised to 1.

With `g(x)` the geometric mean of a row, DESeq2 turns lengths `L` into normalization
factors by

```text
R = L / g(L),   s = size factors of counts / R,   F = R s / g(R s).
```

The probe reproduces its factors exactly, also with control genes. For `poscounts` the
geometric means of the size factors come from the undivided counts. Multiplying
a row of counts by a constant leaves the ratio method's size factors unchanged, so in exact
arithmetic divided and original counts give the same factors. They are defined
on the rounded divided counts.
