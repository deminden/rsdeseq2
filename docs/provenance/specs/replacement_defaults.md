# Default Cook's outlier replacement

This spec fixes when a default run replaces outlier counts and refits.
It rests on black-box runs of DESeq2 1.54.0 with simulated counts and one
planted outlier per design:
[probe script](../../../scripts/provenance/probe_replacement_defaults.R),
[observations](../observations/replacement_defaults_deseq2_1540/).

## Rule

1. Group samples by identical rows of the full model matrix. A sample is
   replaceable when its group has at least seven samples. Seven is the
   default minimum; a caller may change it.
2. When no sample is replaceable, nothing is replaced and nothing is
   refitted. The run then equals a run with replacement switched off,
   bit for bit (`below_threshold_identity.tsv`: all six result columns
   identical for 3 versus 3).
3. Otherwise the outlier cutoff is the 0.99 quantile of the F
   distribution with `p` and `m - p` degrees of freedom, where `m` is the
   number of samples and `p` the number of coefficients. A gene is
   flagged when any sample's Cook's distance exceeds the cutoff. Only the
   counts of replaceable samples change; a gene whose only outlier sits
   in a small group is flagged but keeps its counts
   (`unbalanced_7_vs_3_outlier_in_small_cell`). Replacement uses a mean
   trimmed by 0.2 on each side.
4. Replacement happens in the model-fitting step, before any result
   table. It applies equally to the Wald test and the likelihood-ratio
   test (`lrt_8_vs_8`).
5. A gene whose counts are all zero after replacement is not refitted.
   Its result row has base mean 0, fold change 0, standard error 0,
   statistic 0, p-value 1 and a missing adjusted p-value, while its
   dispersion and convergence flag stay those of the original fit: the
   dispersion is the same with replacement on and off. Observed with
   DESeq2 1.54.2 on five genes with a single nonzero count in a 7 versus 7
   design
   ([probe script](../../../scripts/provenance/probe_replacement_all_zero_rows.R),
   [observations](../observations/replacement_all_zero_rows_deseq2_1542/)).

## Designs where it does not apply

A continuous covariate gives every sample its own model-matrix row, so
no group reaches seven and the run is unchanged
(`continuous_covariate_16`, `group_plus_continuous_covariate_16`). The
same holds when a second factor splits the groups below seven
(`group_plus_binary_covariate_16`: four per cell).

## Interaction with the result options

The p-value masking cutoff of the result step is separate from
replacement:

- Switching the masking off changes neither the replaced counts nor the
  fold changes or statistics; it only stops p-values from being set to
  missing (`results_options.tsv`).
- Switching replacement off (minimum replicates infinite) changes the
  fit of the affected genes: their fold changes differ, and masking then
  sets the planted gene's p-value to missing.

In rsdeseq2 this means:

- The builder's `CooksCutoff` (`Default`, `Disabled`, `Threshold`)
  controls masking only. It does not change which counts are replaced.
- The default `Replacement` variant uses the cutoff of rule 3 for
  replacement, whatever the masking setting.
- A caller who wants the old combined behaviour selects
  `Replacement::Off` together with `CooksCutoff::Disabled`.

## Scope in rsdeseq2

The default applies to runs that reach result rows with estimated or
fixed dispersions. It resolves to no replacement where rsdeseq2 does not
support replacement: the linear-model mean (`MeanModel::LinearMu`) and
DESeq2's beta prior on a formula design. Early stages never replace.
