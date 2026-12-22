# DESeq2 1.54.0 compatibility measurements

These measurements also hold for DESeq2 1.54.2: under its Bioconductor
binary the eleven reference captures are byte-identical to the 1.54.0
captures listed in the manifest.

The Compatible reference is DESeq2 1.54.0 in Bioconductor 3.24.
Its documented GLM fix converts the fallback starting coefficients
to log2 when the IRLS coefficients are unusable. The Rust shared
fallback now uses the same units. The change also affects the GLM means
used by the dispersion fit.
[DESeq2 release notes](https://bioconductor.org/packages/3.24/bioc/news/DESeq2/NEWS)
· [Fallback specification](../provenance/specs/glm_fallback_start.md)

The comparison uses eleven independently captured GTEx contrasts
with R 4.6.2 and DESeq2 1.54.0. The comparison ran both the released
0.7.0 binary and the corrected Compatible implementation under
Portable on the same counts, designs and R results. Count and design
hashes agree with the frozen fixture. All result columns match
the R missingness pattern. There were zero significance flips at
adjusted p-value cutoffs of 0.05 and 0.1.
[Frozen input and reference hashes](../data/gtex_deseq2_1.54.2_reference_sha256.tsv)
· [Per-contrast errors](../data/precision_1.54.0_compatible.tsv)
· [Significance checks](../data/precision_1.54.0_significance.tsv)

Each maximum covers all eleven contrasts. The two versions can reach
their maximum on different genes and contrasts.

| Output | 0.7.0 maximum absolute error | Current maximum absolute error |
| --- | ---: | ---: |
| Base mean | 5.58794e-9 | 5.58794e-9 |
| Gene-wise dispersion | 2.96029e-4 | 6.38670e-6 |
| Fitted trend dispersion | 2.85643e-6 | 3.23340e-7 |
| MAP dispersion | 4.20364e-4 | 1.19310e-4 |
| Final dispersion | 3.17315e-4 | 1.19310e-4 |
| Log2 fold change | 1.73601e-3 | 4.96744e-6 |
| Standard error | 6.18482e-5 | 2.83414e-5 |
| Wald statistic | 1.24628e-3 | 1.95151e-4 |
| p-value | 5.27747e-4 | 2.15981e-5 |
| Adjusted p-value | 6.48398e-4 | 4.14658e-4 |

Every field passes the maximum-error gate against 0.7.0. The largest
standard-error discrepancy fell by 54.2%. The 0.7.0 maximum came from
`unblocked_random_rep02/ENSG00000167580.7` and the current maximum
comes from `condition_blocked/ENSG00000198786.2`.
[Baseline gate](../reproducibility.md#compare-compatible-with-070)

Within `condition_blocked`, the maximum standard-error discrepancy
increased by `2.10e-12` on the matched release builds. The worst gene is
`ENSG00000198786.2` in both builds. A black-box tolerance sweep places DESeq2's trial-ten
gain between `9.90e-7` and `9.91e-7`. Rust reconstructed a rounded gain of
`1.0058e-6` at the corresponding trial even with the captured DESeq2
inputs. Its integrated score gave `1.0002e-6`. A 75-digit evaluation of
the documented objective gave a gain of `1.0002049e-6`. Rounding each
endpoint to binary64 before subtraction gave `1.0021031e-6`. DESeq2
stopped at trial ten and Rust continued to trial eleven.
[DESeq2 tolerance sweep](../provenance/observations/map_tolerance_deseq2_1.54.0_r462.tsv)

The installed DESeq2 1.54.0 MAP fit was also run with the captured
Portable inputs, preserved as hexadecimal binary64 values. At the
default tolerance it took eleven trials and returned the same MAP
dispersion as Portable, `0.60765602017567277`. In the sixteen stage
swaps, using either the Portable preliminary means alone or the Portable
trend alone was sufficient to move DESeq2 from ten to eleven trials.
The maximum relative preliminary-mean difference was `5.01e-15` and the
relative trend difference was `4.31e-10` for this gene. Swapping only the
gene-wise initial value or prior variance left the trial count at ten.
[Matched-input replay](../provenance/observations/map_cutoff_matched_replay_1.54.0.tsv)
· [Replay script](../../scripts/provenance/probe_map_matched_inputs.R)

DESeq2 1.54.2 was then run on the same contrast with the samples in four
other orders, which leaves the statistical problem unchanged. In all four it
took eleven trials and returned `0.60765602…`, rsdeseq2's value to ten
significant digits; only the original order stops at ten. Across the orders
DESeq2's adjusted p-value for this gene moved by `4.146584e-4`, the same
amount as the largest Compatible difference, and 37 to 48 genes changed
their MAP dispersion by more than `1e-9` relative. The largest difference is
therefore inside DESeq2's own reproducibility under reordering, and the
decision rsdeseq2 takes is the one exact arithmetic gives. Reordering the
samples given to rsdeseq2 left its eleven-trial result for this gene in place.
[Sample-order probe](../provenance/observations/sample_order_deseq2_1542/sample_order_condition_blocked.tsv)
· [Probe script](../../scripts/provenance/probe_sample_order_sensitivity.R)

The fixed-dispersion Wald check passes on the compact 512-gene panel
and on all 56,200 genes in the frozen blocked contrast. Its largest
log2 fold-change error is `2.79e-6` on the full cohort. The compact
panel uses its original genes and recomputes adjusted p-values within
that panel. The upstream version change is reflected in 832 of the
8,032 Portable golden fields, including downstream results and fit
diagnostics.

## Fixed-dispersion fold-change outlier

The maximum comes from `ENSG00000217228.1` at dispersion `61`. The gene
has nonzero counts in seven of the 61 samples.
IRLS reaches its 100-iteration limit and the bounded GLM fallback
returns the coefficient after 44 evaluations. The next-largest absolute
error in this check is `8.64e-9`. The median and 99th percentile are
`6.66e-16` and `4.00e-15`.

| Fit for the outlier | Log2 fold change |
| --- | ---: |
| DESeq2, full cohort | -1.29458007578909 |
| rsdeseq2 Compatible, full cohort with supplied dispersions | -1.29458286139942 |
| DESeq2, one-row replay with full-precision size factors | -1.29458007578909 |
| DESeq2, one-row replay with the fixture's 15-digit size factors | -1.29458168978976 |
| 80-digit penalized GLM solution with the same inputs | -1.29527641844635 |

DESeq2's one-row replay uses the same counts, numeric model matrix,
dispersion and full-precision size factors and reproduces the full-cohort
coefficient. Rounding just the size factors to the fixture's 15 digits
moves DESeq2's coefficient by `1.61e-6`. Supplying the full-precision
size factors to Rust shrinks the gap to `2.62e-6`. The finite-difference
fallback is sensitive to inputs at that scale, and size-factor rounding
accounts for only part of the Rust–R gap. The solution of the penalized
estimating equations differs from the full-cohort DESeq2 result by about
`6.96e-4`.
[DESeq2 replay script](../../scripts/provenance/probe_fixed_wald_fallback.R)

## Cook's distance after fallback

The mixed replacement probe has one gene expressed only in sample 8.
DESeq2's bounded fit and Rust's successful finite-difference fit stop at
33 optimizer-level evaluations. The prior Rust implementation then
accepted a second fit using the analytic gradient. The resulting change
in the original mean moved the Cook's distance retained after
replacement. Rust now keeps a successful finite-difference result and
reserves the analytic retry for an unsuccessful search.

The maximum absolute error in the mixed replacement Cook's distance fell
from `0.0146393` to `0.000169989` under Portable. Both replacement
scenarios pass the existing Wald and LRT tolerances through the installed
R package. Replacement counts and decisions agree. The fixed-dispersion
GTEx fold-change maximum and all 8,032 Portable golden fields are unchanged.

Three alternating paired passes over the eleven full contrasts on an M5
Mac produced byte-identical result tables. Summed per-contrast medians
were 54.53 s before and 55.00 s after with one worker, and 21.77 s before
and 22.02 s after with four. The median individual paired ratios were
1.0002 and 0.9991, respectively. Timing varied across pairs and the
measurements show no consistent change in throughput. Peak memory was
261.59 to 260.98 MiB with one worker and 263.73 to 263.47 MiB with four
workers.
[Paired timing measurements](../data/precision_fallback_acceptance_timings.tsv)

## Compatible Armijo adjustments

Six isolated Portable builds replayed all eleven contrasts against
the frozen DESeq2 1.54.0 results. The plain search disabled the
entire MAP recheck. The other builds each disabled one adjustment
using `beca752` as the common source. Gene-wise and trend dispersion
were identical across all six variants. Disabling the whole recheck
moved 90 final dispersions farther from DESeq2 and 56 closer.
The largest gap rose from 3.173 × 10⁻⁴ to 3.192 × 10⁻⁴.

| Disabled adjustment | Example that moved farther from DESeq2 | Increase in MAP error |
| --- | --- | ---: |
| Verify rounded acceptance with the integrated score | blocked_random_rep02 / ENSG00000197747.8 | 6.36 × 10⁻⁶ |
| Recover after a rounded rejection | male_age4_vs_age3 / ENSG00000198938.2 | 4.52 × 10⁻⁵ |
| Use a shorter step when the score changes sign | sex_female_vs_male / ENSG00000198786.2 | 5.75 × 10⁻⁶ |
| Stop below an objective ULP with unchanged score sign | sex_female_vs_male / ENSG00000198886.2 | 1.37 × 10⁻⁵ |
| Continue when a rounded gain is near the cutoff | blocked_random_rep04 / ENSG00000175899.14 | 2.75 × 10⁻⁵ |

Every adjustment still reduces the error for at least one named gene.
The shorter-step ablation reduced the overall maximum final-dispersion
error to 3.148 × 10⁻⁴, which remains above the 0.7.0 baseline.
[Per-contrast ablations](../data/precision_1.54.0_armijo_ablation.tsv)
· [Changed genes](../data/precision_1.54.0_armijo_genes.tsv)

## Preliminary means and MAP stopping

The preliminary negative-binomial mean fit now honors the same bounded
optimizer option as the final fit. In `blocked_random_rep02`, the
preliminary means for `ENSG00000217228.1` produced a MAP dispersion about
`4.68e-4` from DESeq2 with the forced analytic callbacks. Using the default
finite-difference callbacks reduced that gap to about `1.85e-8`. The
dispersion outlier rule selected the gene-wise bound of `61` in both fits.
[Fallback specification](../provenance/specs/glm_fallback_start.md#preliminary-means)

For `unblocked_random_rep02` and `ENSG00000167580.7`, the Compatible fit
reproduced DESeq2's ten-trial result with DESeq2's stage inputs. Using the
Rust trend and prior moved the apparent gain across the `1e-6` stopping
cutoff and yielded a twelve-trial result. The guarded integrated-score
check recovers the ten-trial result, within `1.01e-11` in final dispersion.
When the integrated gain itself remains within the roundoff band, the
search continues. [MAP stopping specification](../provenance/specs/compatible_map_roundoff.md)

Three alternating pairs per contrast on an M5 Mac gave 43.55 s before
and 41.95 s after with one worker, and 19.78 s before and 18.50 s after
with four. Peak RSS was 257.70 and 259.47 MiB with one worker and 259.72
and 259.66 MiB with four. The comparisons use the same eleven contrasts
and both retain zero adjusted-p-value threshold crossings against DESeq2.
The two numerical changes updated 786 of the 8,032 Compatible golden
hashes. The 458 Converged hashes match the previous manifest. Both panels
matched on native Arm macOS and x86-64 macOS under Rosetta at one and
four workers.
[Per-contrast changes](../data/precision_1.54.0_dispersion_roundoff.tsv)
· [Iteration changes by gene](../data/precision_1.54.0_dispersion_roundoff_routes.tsv)
· [Paired timings](../data/precision_1.54.0_dispersion_roundoff_timings.tsv)

## Three-way panel

The 80-digit oracle uses the frozen selection of 2,000 distinct genes
and 2,037 gene–contrast cases. The reference capture supplies DESeq2 1.54.0’s
observed inputs at each stage. The scoreboard reports absolute,
relative and ULP differences among Compatible, DESeq2 and the oracle.
The route census has 14,259 rows covering all panel cases. It records
two outlier-rule differences and 21 GLM optimizer-route differences
among the available observations.
[Scoreboard](../data/precision_1.54.0_three_way.tsv)
· [Route census](../data/precision_1.54.0_routes.tsv)
· [Reference stage archive](../data/precision_reference_stages_1.54.0.tar.gz)
· [Oracle results](../data/precision_oracle_1.54.0.jsonl.gz)

The independent coefficient oracle evaluates the smooth penalized
negative-binomial likelihood. Of the 1,868 fitted cases, 764 have at
least one oracle mean below the IRLS working floor and 40 have an
oracle coefficient beyond the fallback's absolute bound of 30. These
cases are part of the Converged release gate.

To replay the comparison, use the frozen eleven-contrast fixture and
capture the Rust stages as in the original baseline procedure. Supply
the current reference archive and manifest to the comparison:

```sh
reference=results/local/precision-reference-1.54.0
mkdir -p "$reference"
tar -xzf docs/data/precision_reference_stages_1.54.0.tar.gz -C "$reference"
python3 scripts/validation/precision_three_way.py \
  --fixture-root "$fixture" --reference-stages "$reference" --portable-stages "$native" \
  --reference-hashes docs/data/gtex_deseq2_1.54.2_reference_sha256.tsv \
  --oracle docs/data/precision_oracle_1.54.0.jsonl.gz \
  --scoreboard results/local/precision_1.54.0_three_way.tsv \
  --routes results/local/precision_1.54.0_routes.tsv
```

[Stage capture procedure](../reproducibility.md#capture-precision-stages)

## Compatible p-value attribution

The stage replay recovers the Compatible–DESeq2 raw p-value difference
on all 1,868 fitted cases. Final dispersion, including MAP and outlier
selection, accounts for 98.58% of the sum of absolute contributions.
Coefficients account for 1.41%, gene-wise dispersion for 0.0123%, and
preliminary means for 0.000197%. The largest individual
contribution was 2.16 × 10⁻⁵ from final dispersion in
`condition_blocked/ENSG00000198786.2`.

The sum of absolute stage contributions increased from 1.2232 × 10⁻⁴
in the initial 1.54.0 comparison to 1.3728 × 10⁻⁴ after the preliminary
mean and MAP stopping changes. Preliminary mean contributions fell from
1.8127 × 10⁻⁶ to 2.7040 × 10⁻¹⁰. The sum takes absolute values before
combining the stages.
[Attribution table](../data/precision_1.54.0_attribution.tsv)
· [Replay method](../provenance/specs/precision_workflow.md#final-p-value-attribution)

## Converged significance checks

The eleven contrasts use the Converged covariance at the fitted means.
The stage replay used four workers on an Apple M5 under Portable at
revision `9001d9b`. The eleven result files agreed bit for bit at one
and four workers. [Precision-mode replay](../benchmarks.md#both-precision-modes)
The three-way scoreboard evaluates the oracle's covariance at its exact
means, along with the recorded DESeq2 inputs for each model fit. The
workflow gaps can include differences introduced at earlier stages.
[Converged scoreboard](../data/precision_1.54.0_converged_covariance_three_way.tsv)
· [Converged routes](../data/precision_1.54.0_converged_covariance_routes.tsv)
· [Matched-input covariance check](precision-glm-0.8.0.md#covariance-at-the-fitted-means)

Against DESeq2 1.54.0, 25 gene–contrast cases crossed the adjusted
p-value threshold at 0.05 and 49 crossed at 0.1. These crossings
cover 53 distinct gene–contrast cases.

The counterfactual adjustment reproduces 54 crossings by changing
only the tested gene's raw p-value and 17 by changing only its peers.
Either change is sufficient for one crossing. Both changes are
needed for two crossings. The per-gene report includes independent
smooth GLM probabilities at both sets of fixed inputs, along with
the original p-values, adjusted values and fitted dispersions.
[Threshold attribution](../data/precision_1.54.0_converged_covariance_flips.tsv)
· [Attribution replay](../../scripts/validation/attribute_significance_flips.py)
