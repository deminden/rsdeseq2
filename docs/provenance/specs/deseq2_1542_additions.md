# Behaviour added in DESeq2 1.54.1 and 1.54.2

DESeq2 1.54.1 and 1.54.2 add diagnostics and one shrinkage option; their
release notes describe them in one line each. The rules below come from
black-box runs of the Bioconductor 1.54.2 macOS binary:
[probe script](../../../scripts/provenance/probe_deseq2_1542_additions.R),
[observations](../observations/deseq2_1542_additions/).

The numerical results of `DESeq()` and `results()` are unchanged: every
reference generator in this repository and the eleven full-cohort GTEx
captures give the same bits under 1.54.0 and 1.54.2 built the same way.

## Many outliers (`warnOutliersFraction`, default 0.01)

A row counts as an outlier row when it has a non-zero count and at least one
sample's Cook's distance exceeds `qf(.99, p, m - p)`, the same cutoff as the
replacement rule. `DESeq()` warns when the number of outlier rows divided by
the number of non-zero rows is strictly greater than `warnOutliersFraction`:
4 of 400 rows at 0.01 gives no warning, 5 of 400 does
(`deseq_conditions.tsv`). It is a warning, so `quiet = TRUE` does not hide
it. The Cook's distances are those of the fit on the original counts, so
rows that replacement later refits still count. A fraction of 0 warns as
soon as one outlier row exists.

## Few coefficients for many samples

`DESeq()` prints a note, not a warning, when the design has more than 50
samples and at most two coefficients (`many_samples_note.tsv`: 50 samples
no note, 51 samples note; three coefficients at 300 samples no note). The
note suggests modelling technical variation. `quiet = TRUE` hides it.

## Shrinkage of replaced genes (`lfcShrink(useReplaced =)`, default FALSE)

Normal and apeglm shrinkage fit the counts again. By default they use the
original counts, while the p-values in the result table come from the fit
on the replaced counts. With `useReplaced = TRUE` they use the replaced
counts instead; only the replaced genes change (`use_replaced.tsv`). ashr
uses the estimates and standard errors of the result table and has no
counts to choose.

## Sign disagreement after replacement

After normal or apeglm shrinkage on the original counts, `lfcShrink()`
warns when some genes are significant, had counts replaced, and have a
shrunken fold change of the opposite sign to the maximum-likelihood fold
change (`sign_disagreement.tsv`). Significant means an adjusted p-value
below the `alpha` of the result table (`sign_warning_alpha.tsv`: 0.05, 0.1
and 0.2 each used as given). With `useReplaced = TRUE` the signs agree and
there is no warning.

## In rsdeseq2

- `DESeq(warnOutliersFraction = 0.01)` and the many-samples note follow the
  rules above. The count of outlier rows is computed in Rust.
- `lfcShrink(useReplaced = FALSE)` for normal and apeglm shrinkage, and the
  sign-disagreement warning, follow the rules above.
- The wording of every message is rsdeseq2's own.
