# CLI

The `rsdeseq2` command runs DESeq2-compatible analyses on TSV files, with no
R installation. It takes a numeric design matrix rather than a formula.

## Quickstart

Put raw counts in `counts.tsv`: a `gene` column, then one column per sample.

```text
gene	s1	s2	s3	s4	s5	s6
gene1	10	12	20	24	22	30
gene2	0	3	5	7	1	4
```

Put the design matrix in `design.tsv`: a `sample` column, then one numeric
column per coefficient. Rows are matched to count columns by sample name.

```text
sample	Intercept	treated
s1	1	0
s2	1	0
```

Run the Wald test for the `treated` coefficient:

```sh
rsdeseq2 wald --counts counts.tsv --design design.tsv --coefficient-name treated --output results.tsv
```

`results.tsv` has one row per gene with `baseMean`, `log2FoldChange`,
`lfcSE`, `stat`, `pvalue`, `padj`, `dispersion`, `converged` and `filtered`.
As in DESeq2, `NA` marks a value that was not computed. A gene with no
counts has `baseMean` 0 and `NA` elsewhere; a gene with an outlier that
could not be replaced has `NA` for `pvalue` and `padj`; and a gene removed by
independent filtering (`filtered` is `TRUE`) has `NA` for `padj`. The run uses the defaults of
`DESeq()` and `results()`, including outlier replacement for groups of
seven or more samples.

The command uses every core. Set `RAYON_NUM_THREADS=N` to use `N` workers;
the results are bit-identical for any worker count. `--precision compatible`
is the default and follows DESeq2's stopping rules. `--precision converged`
solves the fitting equations to tighter tolerances for numerical validation
and unusual fits, at about eight times the run time
([benchmark](benchmarks.md#0120-both-precision-modes)). `--precision deseq2` is
`compatible` plus DESeq2's behaviour in designs with about 80 coefficients or
more, where [its dispersions can be wrong](deseq2-quirks.md#where-the-default-differs-from-deseq2).
[Fitting precision](compatibility.md#fitting-precision)

## Commands

Native Wald and LRT runs can write `--fit-diagnostics-summary-output` with
the number of fitted genes whose coefficient covariance contains a
non-finite value. The TSV has an `original` row and, when a replacement
refit ran, a `refit` row. It excludes genes skipped for all-zero counts
or failed observation weights. `NA` indicates unavailable covariance.
Rust callers can retrieve the count with `DeseqFit::nonfinite_covariance_rows`.

```bash
rsdeseq2 size-factors \
  --counts counts.tsv \
  --method ratio \
  --geometric-means geometric_means.tsv \
  --control-genes 0,2,4 \
  --output size_factors.tsv
rsdeseq2 base-mean \
  --counts counts.tsv \
  --size-factors size_factors.tsv \
  --output base_mean.tsv
rsdeseq2 normalized-counts \
  --counts counts.tsv \
  --size-factors size_factors.tsv \
  --output normalized_counts.tsv
rsdeseq2 vst \
  --counts counts.tsv \
  --design design.tsv \
  --blind=false \
  --fit-type mean \
  --output vst.tsv
rsdeseq2 rlog \
  --counts counts.tsv \
  --design design.tsv \
  --blind=false \
  --fit-type mean \
  --output rlog.tsv
rsdeseq2 wald \
  --counts counts.tsv \
  --design design.tsv \
  --size-factors size_factors.tsv \
  --observation-weights observation_weights.tsv \
  --fit-type parametric \
  --contrast-positive condition_B_vs_A \
  --contrast-negative Intercept \
  --lfc-threshold 0.5 \
  --alternative greater \
  --use-t \
  --t-degrees-of-freedom-file wald_t_df.tsv \
  --cooks-cutoff 10 \
  --independent-filtering-alpha 0.05 \
  --independent-filtering-theta 0,0.5,1 \
  --output results.tsv
rsdeseq2 lrt \
  --counts counts.tsv \
  --design design.tsv \
  --reduced-design reduced_design.tsv \
  --normalization-factors normalization_factors.tsv \
  --fit-type parametric \
  --coefficient 1 \
  --disable-cooks-cutoff \
  --min-replicates-for-replace inf \
  --disable-independent-filtering \
  --output lrt_results.tsv
```

`counts.tsv` has a leading `gene` column followed by samples. `design.tsv` has
a leading `sample` column followed by numeric design-matrix columns. For
commands that take both files, design rows are aligned by sample label against
the count-matrix columns:

```text
sample	Intercept	condition_B_vs_A
s1	1	0
s2	1	0
s3	1	1
```

When matching two tables by sample or gene name, the names used for the
match must be unique in both tables.

`normalization_factors.tsv` is optional for `base-mean`, `normalized-counts`,
`vst`, `rlog`, `wald`, `wald-batch`, and `lrt`. When supplied, it preempts estimated size
factors and must have the same gene x sample shape as the count matrix. Rows
and columns are aligned by gene and sample labels:

```text
gene	s1	s2	s3
gene1	1.0	0.9	1.1
gene2	1.2	1.0	0.8
```

`size_factors.tsv` is also optional for `base-mean`, `normalized-counts`, `vst`,
`rlog`, `wald`, `wald-batch`, and `lrt`. It is a sample-level table with one positive finite
factor per sample. Rows are aligned by sample label against the count-matrix
columns:

```text
sample	size_factor
s1	1.0
s2	0.8
s3	1.2
```

Supply either `--size-factors` or `--normalization-factors`, not both.

`--control-genes` is optional for `size-factors`, `base-mean`,
`normalized-counts`, `vst`, `rlog`, `wald`, `wald-batch`, and `lrt`. It accepts comma-delimited
zero-based row indices and restricts size-factor estimation to those rows.
Use it only when estimating size factors. In `wald-batch`, supplying it with
`--size-factors` or `--normalization-factors` is an error.

`geometric_means.tsv` is optional for `size-factors`, `base-mean`,
`normalized-counts`, `vst`, `rlog`, `wald`, `wald-batch`, and `lrt`. It is a two-column gene/value
table used for frozen size-factor estimation. Rows are aligned by gene label
against the count-matrix rows:

```text
gene	geo_mean
gene1	3.2
gene2	0
gene3	8.4
```

The values must be finite and non-negative. As with `--control-genes`,
`--geometric-means` only affects estimated size factors; directly supplied
sample size factors or gene/sample normalization factors preempt estimation.

`observation_weights.tsv` is optional for `base-mean`, `vst`, `rlog`, `wald`,
`wald-batch`, and `lrt`. It uses the same gene x sample shape as the count matrix and accepts
non-negative finite weights. Rows and columns are aligned by gene and sample
labels:

```text
gene	s1	s2	s3
gene1	1.0	0.8	1.0
gene2	0.5	1.0	1.0
```

The `wald` and `lrt` commands select dispersion means as DESeq2 does:
unweighted models with as many distinct design rows as coefficients use linear
means; other models and weighted fits use GLM means. The resulting native
pipeline includes MAP dispersions, Cook's cutoff, replacement/refit,
independent filtering, and result-table assembly. `wald` and `lrt` can report a design coefficient by zero-based
`--coefficient` or by `--coefficient-name`; coefficient-name selection uses
exact design names first, then R-cleaned aliases and intercept aliases. They can also report a
design-column contrast through `--contrast-name`, a positive/negative coefficient
list through `--contrast-positive` and `--contrast-negative`, a factor-level
contrast through `--contrast-factor`, `--contrast-numerator`, and
`--contrast-denominator`, or a primitive numeric contrast through
`--contrast 0,1,...` in design-column order. For LRT, contrast flags only
change the displayed effect-size columns; the statistic and p-values remain
the full-vs-reduced likelihood-ratio test. List contrasts can use
`--contrast-positive-weight` and `--contrast-negative-weight` to override the
default `1` and `-1` weights; matching DESeq2 `listValues`, the positive
weight must be greater than zero and the negative weight must be less than
zero. Factor-level contrasts resolve against existing
design coefficient names, with optional `--contrast-reference`. Named and list
contrasts resolve exact design coefficient names first, then R-cleaned aliases
and intercept aliases. Factor-level candidate names include R-style whole-name
and component-wise cleanup for non-syntactic or reserved factor/level labels.
Common non-reference comparisons can also infer a shared reference from
coefficient names such as `condition_B_vs_A` and `condition_C_vs_A`. Supplying
`--contrast-sample-levels` as a two-column sample/level TSV additionally
enables DESeq2-style factor-level all-zero contrast handling and must be paired
with a factor-level contrast request; sample rows are aligned by label against
the count-matrix columns. With sample-level TSVs, numerator, denominator, and
explicit `--contrast-reference` labels resolve exact values first, then
unambiguous R-cleaned aliases, and result metadata reports the canonical sample
levels. When `--result-table-metadata-output` is requested for a contrast run,
the sidecar also includes the resolved numeric contrast vector in design-column
order. For LRT result tables, factor-level all-zero cleanup zeroes only the
displayed log2 fold change.

The `wald` command can also run the supplied-dispersion expanded beta-prior
Wald workflow when callers provide `--beta-prior-expanded-design`,
`--beta-prior-coefficient-groups`, `--beta-prior-dispersions`,
`--beta-prior-base-mean`, and `--beta-prior-disp-fit`. The ordinary `--design`
argument is the reported standard design, while `--beta-prior-expanded-design`
is the expanded model matrix. Coefficient groups use `|` between reported
columns and `,` between expanded columns, for example `0|2` or `0|1,2`.
This beta-prior path supports selected coefficients, named coefficients,
numeric contrasts, named contrasts, and positive/negative coefficient-list
contrasts, including runs with gene/sample normalization factors and optional
Cook's replacement/refit sidecars. As a more categorical shortcut, callers can provide
`--beta-prior-factor`, `--beta-prior-reference`, and
`--beta-prior-sample-levels` instead of the expanded design and coefficient
groups; the CLI then builds the one-factor expanded and reported designs from
the aligned sample levels while preserving the same normalization-factor and
replacement-sidecar behavior.
For additive categorical designs, callers can instead provide comma-delimited
`--beta-prior-additive-factors`, matching `--beta-prior-additive-references`,
and matching `--beta-prior-additive-sample-levels` TSV paths. The CLI builds
the multi-factor expanded and reported designs internally, verifies the
reported design matches `--design`, and uses the same coefficient, contrast,
normalization-factor, and replacement-sidecar behavior.
These expanded beta-prior commands estimate prior variances from the
expanded-model MLE and average grouped coefficients for the reported effects.

Supplied beta-prior analyses use the two-sided normal Wald test with
`--lfc-threshold 0`, `--alternative greater-abs` and ordinary BH adjustment.
You can request `--log-probabilities` or explicitly disable independent
filtering. Other thresholds or alternatives, Student t options, independent
filtering parameters and independent filtering sidecars are rejected before
fitting.

For eligible Rust formula analyses, `Analysis::beta_prior(true)` implements
the standard-model MLE and expanded contrasts used by
`DESeq(betaPrior = TRUE)`. The CLI accepts explicit design matrices.

Without supplied beta-prior inputs, `wald` accepts thresholded p-values through
`--lfc-threshold` and `--alternative`, with alternatives `greater-abs`,
`greater-abs-upshot`, `greater-abs2014`, `less-abs`, `greater`, and `less`.
It supports Student t p-values with `--use-t` for residual degrees of freedom
or `--t-degrees-of-freedom` for one scalar value recycled over genes.
`--t-degrees-of-freedom-file` accepts a two-column gene/value TSV for per-gene
degrees of freedom. Rows are aligned by gene label against the count-matrix
rows.
Both commands accept `--cooks-cutoff`, `--disable-cooks-cutoff`,
`--disable-independent-filtering`, `--independent-filtering-alpha`, and
`--independent-filtering-theta` for DESeq2-style result filtering control.
The two Cook's flags set p-value masking only. Outlier replacement follows
`--min-replicates-for-replace` (default 7, as in `DESeq()`): counts in design
rows with at least that many samples are replaced and the gene refitted. Pass
`inf` to fit the counts as given. As in DESeq2 1.54.2, a warning on standard error reports
when more than `--warn-outliers-fraction` (default 0.01) of the genes with
counts have a sample with a large Cook's distance, and a note suggests
modelling technical variation for designs with more than 50 samples and at
most two coefficients.
Result metadata sidecars are available with `--result-column-metadata-output`
and `--result-table-metadata-output`. Independent-filtering sidecars are
available with `--independent-filter-metadata-output`,
`--independent-filter-num-rej-output`, and
`--independent-filter-lowess-output`; these require independent filtering to
be enabled.
They can also write optional Cook's sidecar tables: `--cooks-distance-output`
for the Cook's distance matrix, `--cooks-replacement-metadata-output` for
replacement/refit scalar metadata, `--cooks-replacement-row-metadata-output`
for row-level replacement/refit metadata, `--cooks-replaced-counts-output` for
replacement counts, `--cooks-candidate-replacement-counts-output` for
candidate replacement counts, and `--cooks-outlier-cells-output` for the
logical outlier-cell assay. Replacement sidecars require replacement to be
enabled, which it is unless `--min-replicates-for-replace inf` is given.
Formula construction, wrapper metadata preservation, and unsupported fit types
are not exposed by the CLI. The `lrt` command compares the full design
against the supplied reduced numeric design matrix.

The `rlog` command fits the implemented GLM-mu gene-wise dispersion and trend stages, estimates
the rlog sample-effect prior from normalized counts, `baseMean`, and `dispFit`,
then writes the transformed gene x sample matrix. It defaults to `--blind=true`
with an intercept-only design; use `--blind=false --design design.tsv` for a
design-aware dispersion workflow. Supplying `--frozen-intercept` with a
two-column gene/value TSV and `--rlog-prior-variance` runs the frozen-intercept
rlog transform after fitting the dispersion state, aligning intercept rows by
gene label.

## Transcripts

`transcripts` reads kallisto, kallistors, Salmon or RSEM output, estimates each transcript's
quantification overdispersion, and writes divided counts and normalization factors
for the other commands. `usage` tests differential transcript usage.
[Transcript-level guide](transcripts.md)

## Warnings about the fit

`wald`, `wald-batch` and `lrt` print a warning on standard error when results
can be wrong. The first two causes affect DESeq2 in the same way.

- **Covariates in raw units.** The design's condition number exceeds 40, and
  centring and scaling its numeric columns would at least halve it. Scale the
  named columns, or use `--precision converged`. Scaling does not change the
  tests of the other coefficients.
- **Dispersion search at its lower bound.** The final dispersion of some genes is
  more than ten times below both their own estimate and the trend, so their
  standard errors are too small. Their `dispersion` in the results is near 1e-8.
  Check them with `--precision converged`.
- **Genes that did not converge.** The count of rows with `converged` equal to
  `FALSE`.

[Measurements](reports/covariate-scaling-0.11.0.md)

## Multiple Wald contrasts from one fit

Use `wald-batch` when comparisons share the same samples, design, normalization
and fitting options. For example, a design with columns `Intercept`,
`conditionB` and `conditionC` and reference level A can report all three
pairwise differences in one run.

Save these tab-separated rows as `contrasts.tsv`.

```text
contrast	Intercept	conditionB	conditionC
B_vs_A	0	1	0
C_vs_A	0	0	1
C_vs_B	0	-1	1
```

```sh
rsdeseq2 wald-batch --counts counts.tsv --design design.tsv \
  --contrasts contrasts.tsv --output comparisons.tsv
```

The first header is `contrast`. The remaining headers must match the unique
design coefficient names exactly and in order. Provide at least one row.
Use distinct, nonempty labels with no surrounding whitespace or control
characters. Each vector must be finite and contain a nonzero weight.

The CLI validates all contrast rows before fitting. It shares the model and
any Cook's replacement fit. Outlier warnings are printed once, for the shared
fit. Each comparison has its own all-zero checks,
independent filtering and adjusted p-values. The single output TSV lists
contrasts in input order, then genes in count-table order. Each row starts
with the contrast label followed by the usual `wald` columns, including
`gene`. With independent filtering enabled, the batch always includes
`filtered`. Its values are `NA` for a contrast with only missing p-values.
The completion record covers the entire table.

Normalization, Wald test, filtering and precision options apply to all rows.
In a batch, supply normalization directly or specify size-factor estimation
controls. Combining them produces an error. Filtering alpha and theta require
independent filtering to be enabled.

Use `wald` for factor-level or named selectors, supplied beta priors,
log probabilities or diagnostic sidecars.

## Output safety

Outputs are staged in their destination directories. Before fitting, the CLI
checks all input, output and sidecar paths for collisions, including symlinks,
hard links and the destination filesystem's case/name behavior. Missing or
unwritable destination directories fail before the analysis starts. Output paths
must end in a file name. For example, `results.tsv/` and `results.tsv/.` are
rejected before the CLI can replace `results.tsv`.

After every requested file has been written successfully, the CLI publishes the
files and writes `OUTPUT.complete.json` last, next to the resolved primary output.
The record includes a generation ID, absolute file paths, byte lengths and
SHA-256 hashes. From a checkout, verify a generation with:

```sh
python scripts/validation/check_cli_completion.py results.tsv.complete.json
```

A failure during staging preserves previous outputs. A failure during publication
can leave some new files present; the previous completion record is removed before
publication begins, so that partial generation has no valid completion record.
Separate file renames are not an atomic transaction. Consumers requiring a coherent
generation must verify the record, and concurrent writers must use different output
paths. Existing readers that ignore the record retain ordinary file-read semantics.
