# Compatibility

The Rust library, CLI and R package share
one numerical engine. R translates inputs and constructs objects; it does not
calculate statistics or provide a fallback numerical implementation.

## Supported workflows

| Area | Supported behavior |
| --- | --- |
| Normalization | `ratio` and `poscounts`, supplied size factors/geometric means, control genes, normalized counts and weighted base metadata |
| Dispersion | Automatic linear/GLM mean selection, Cox–Reid adjustment, parametric/mean/local trends, prior estimation, MAP shrinkage and outlier handling |
| GLMs | Supplied-dispersion and native-dispersion negative-binomial Wald/LRT fits, observation weights, ridge/beta-prior refits and bounded optimizer fallback |
| Results | Named coefficients, supported numeric/list/factor contrasts, Wald thresholds and supplied t degrees of freedom, Cook's policies, independent filtering and BH adjustment |
| Stored fits | Input/provenance validation, gene subsets/reordering, replacement-aware later queries and bounded result batches |
| Transforms | Mean/parametric/local VST, strict fast-VST subsets, blind/design-aware rlog, frozen intercepts and supported saved dispersion curves |
| Shrinkage | Normal, ashr and apeglm methods within the [supported contract](native-supported-contract.md) |
| Transcripts | Quantification overdispersion, divided counts, effective-length factors and differential usage from kallisto, kallistors, Salmon and RSEM output. DESeq2 has no counterpart except for the length factors, which equal its own. [Guide](transcripts.md) |
| R objects | Matrix/list fits, supported `DESeqDataSet` fits, `DESeqResults` and `DESeqTransform` outputs |

The [CLI guide](cli.md) specifies its numeric file interface. The [R guide](r-wrapper.md)
describes formula, fitted-object and shrinkage options. The [contract](native-supported-contract.md)
maps every R export to its Rust owner and accuracy tests.

## Versions of DESeq2 and R

The reference is DESeq2 1.54.2, the release of Bioconductor 3.24, with R 4.6.2. Under the development
version of R 4.7 with the same DESeq2, the tests of the R package pass and the
`airway` comparison gives the same significant genes.

The development version of DESeq2, 1.55, changes the method. According to its release
notes, checked up to 1.55.19:

- `DESeq()` no longer replaces outlier counts.
- Gene-wise dispersions that stayed at their lower limit are estimated again, which moves
  the trend and with it most results.
- The parametric trend is fitted in another way, which falls back to the local trend less often.
- Cook's distances use a new dispersion estimate, and samples are checked for outliers by
  their leverage.

On the `airway` data with design `~ dex`, DESeq2 1.55.19 calls 3,690 genes significant at 0.1 where
1.54.2 calls 3,386. rsdeseq2 gives the results of 1.54.2 with either version installed. To
compare an analysis with DESeq2, use 1.54.

## Formula and state semantics

Complete formula fits preserve R term order, factor coding, polynomial groups
and supported offsets. Use `formula_design_for_fitting_from_model_frame()` for
standalone designs matching that layout. The `expanded_formula_design*`
compatibility helpers expose their own explicit expanded layout.
`Analysis::beta_prior(true)` uses the standard-design MLE and expanded
contrasts for eligible formula-based Wald fits. The legacy expanded-design
Rust and CLI APIs use an expanded-design MLE and averaged coefficients.
See the [expanded-matrix beta-prior workflow](design/beta-prior-results-request.md#expanded-matrix-fits).

Formula functions are restricted to declared built-ins. Custom functions are
rejected without execution. Restricted likelihood and frozen-dispersion
expressions have separate translation contracts; accepting those expressions
does not enable arbitrary functions in formulas.

Normalization-factor matrices take precedence over sample size factors. Formula
workflows canonicalize unused sample-factor metadata to ones; explicit matrix
workflows retain the supplied sample metadata. Formula offsets are composed
once from retained base normalization. Matching reduced-LRT offsets are accepted;
conflicting offsets fail.

Changed fitted sample inputs require a refit. Supported gene subsets preserve
their mapping to fitted rows and recompute subset-specific BH/filtering results.
Primitive result constructors package existing fits; they cannot reconstruct
missing counts, design, covariance or replacement context.

The crate, CLI and R package replace outlier counts by default, as `DESeq()`
does: samples in a design row with at least seven samples are replaceable, and
counts whose Cook's distance exceeds `qf(.99, p, m - p)` are replaced by a
trimmed mean before the gene is refitted. Designs with fewer replicates per
row, or a continuous covariate, are fitted unchanged. Switching off Cook's
p-value masking does not switch off replacement. Linear-model means and the
formula beta prior do not replace.
[Replacement spec](provenance/specs/replacement_defaults.md)

Cook's replacement requires both candidate genes and eligible replicate samples.
Raw all-zero flags and weighted failure flags retain their separate meanings
after replacement. The low-count Cook's rule requires matching formula/factor
and design context, including first-tied maximum handling.

Factor levels and string comparisons in formulas sort as R sorts them: by
bytes under the `C` collation, and with the Unicode root collation when R
reports `root`, as it does for English and most western European locales.
The R package passes the collation R reports. The root collation follows R
for every code point (ideographs in R's radical-and-stroke order, unassigned
code points last). Locales with rules of their own are supported for
Swedish, Danish, Norwegian, Finnish, Icelandic, Spanish, Galician, Polish,
Czech, Slovak, Hungarian, Croatian, Bosnian, Slovenian, Romanian,
Lithuanian, Latvian, Estonian, Turkish, Azerbaijani, Russian, Ukrainian,
Belarusian, Bulgarian, Serbian, Macedonian, Greek, Canadian French and
German phonebook order, each matching R for every code point; other
tailored locales, whose rules were not derived (Welsh, Esperanto,
Vietnamese and the rest), are rejected with an error rather than sorted
differently from R
([specification](provenance/specs/collation.md)).

## Numerical expectations

### Fitting precision

Compatible is the default in Rust, the CLI and R. It follows DESeq2
1.54.2 fitting and stopping rules, which are those of 1.54.0, and is the mode to use for routine
analyses and DESeq2 comparisons.

Converged is an opt-in mode for numerical validation and investigating
unusual fits, including sparse genes. It solves the estimating equations
to tighter tolerances. Multiprecision oracle tests check the numerical
accuracy of those solutions.
The two modes can give different standard errors and significance calls.
In the eleven-contrast GTEx replay, Converged took about eight times as long
as Compatible. [GLM precision report](reports/precision-glm-0.8.0.md)
· [Significance comparisons](reports/precision-deseq2-1.54.0.md#converged-significance-checks)
· [Paired timings](benchmarks.md#0120-both-precision-modes)

### Arithmetic and reference comparisons

Accuracy uses independent original-R/DESeq2/ashr/apeglm references and
field-specific absolute/relative bounds. Exact equality between standalone
and R-wrapped execution is checked separately. This does not imply bitwise
equality to original DESeq2 for every dataset.

The CLI and Rust library default to the portable profile. The R package
selects the host R profile. Worker-count invariance is tested.
See [platform arithmetic](platform_arithmetic.md) for platform-specific
reference arithmetic.

Portable Gaussian and Student-t uniform mixtures evaluate interval
probabilities in the outer tail and use local density integration for
narrow intervals. Gaussian moments in the far tail are computed relative
to the nearer endpoint. Independent high-precision integration checks
likelihoods, posterior probabilities and available moments. The host R
profiles follow the original ashr calculation.

Optimizer trajectories, dispersion line-search boundaries and local smoothing
can amplify small floating-point differences. Exact optimizer replay alone does
not establish whole-workflow parity. Compare
normalization, gene/trend/MAP dispersions, coefficients, SEs, Cook's decisions
and filtering before diagnosing a final p-value difference.

With one to three residual degrees of freedom DESeq2 sets the dispersion
prior variance from a fixed-seed simulation; rsdeseq2 computes the value that
simulation estimates. The two agree on most designs and otherwise sit a few
steps of DESeq2's 1000-point grid apart, which can move dispersions and, for
genes near a cutoff, significance calls. Given the same prior variance the
rest of the fit agrees as closely as elsewhere.
[Spec](provenance/specs/low_df_prior_variance.md) ·
[airway `~ cell + dex`](data/airway_cell_dex_deseq2_1.54.2_comparison.tsv)

ashr's mixture fit can land on noticeably different mixtures for inputs that
differ in the seventh digit; rsdeseq2 equals ashr on equal inputs, so a
difference in ashr-shrunken fold changes traces back to the unshrunken
estimates. [airway data](data/airway_dex_ashr_inputs.tsv)

The `poscounts` method sums positive log counts and divides by all samples,
not just the nonzero samples. Rust control-gene indices are zero-based; numeric
R indices are one-based. See [algorithms](algorithms.md) for statistical formulas.

## Unsupported scope

- Complete Bioconductor mutation/metadata semantics, arbitrary original fitted
  objects, plotting and convenience APIs outside the documented exports.
- glmGamPoi fitting and a guarantee for every weighted, unstable or local-fit
  design beyond the independently tested branches. Low-level DESeq2 ridge fits
  on rows marked `weightsFail` differ from supported high-level failure handling.
- Quasi-likelihood F tests, Oarfish input, exon and junction counting and
  equivalence classes.
- Full R formula/class syntax, custom formula functions and splines.
- Saved local-dispersion profiles outside the standard one-dimensional quadratic
  Gaussian locfit representation, or closures outside restricted expressions.
- Normal-shrinkage formula interactions and unsupported transformed/ordered
  treatment-style factor selectors. Numeric normal contrasts require supplied results.
- Public apeglm `contrast=` coefficient selection, refinement optimizers other
  than BFGS/L-BFGS-B, and random-start configurations other than Mersenne-Twister
  or L'Ecuyer-CMRG with Inversion normals.
- Prior/likelihood combinations and active controls rejected by the shared Rust
  contract. Native `mixIP` is KKT checked; it does not reproduce an unavailable
  original Mosek execution.

[Validation](testing-parity.md#ci-status) records the tested platforms,
profiles and data for this version.
