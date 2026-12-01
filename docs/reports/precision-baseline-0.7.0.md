# rsdeseq2 0.7.0 precision baseline

The 0.8.0 baseline uses the 0.7.0 release at `98c8ac9`, the Portable
arithmetic profile, and the frozen DESeq2 1.52.0 contrasts. The oracle
selection contains 2,000 distinct GTEx genes across 2,037 gene–contrast
cases. There are 1,868 fitted cases and 169 cases with all counts zero.
The conditional fits used 80 and 96 decimal digits with 48 and 96
dispersion grid intervals. The two fits agreed to the 40-place audit
threshold across the panel. [Selection](../data/precision_oracle_panel.tsv)
· [Oracle results](../data/precision_oracle.jsonl.gz)
· [Frozen R stage observations](../data/precision_reference_stages.tar.gz)

## Three-way comparison

The scoreboard reports median, 99th percentile and maximum error in
absolute, relative and binary64 ULP units. Probabilities also have
base-10 log gaps. Size factors, base means and preliminary means come
from the input counts and designs. Dispersion and GLM fits use the frozen
inputs specified in the conditional oracle. The exact trend and prior use
the whole frozen R cohort. The frozen panel is enriched for extreme cases.
[Scoreboard](../data/precision_three_way.tsv)
· [Stage definitions](../provenance/specs/precision_workflow.md)

| Stage | Portable to DESeq2 median absolute | Portable to DESeq2 p99 absolute | Portable to DESeq2 maximum absolute | Portable to oracle maximum absolute |
| --- | ---: | ---: | ---: | ---: |
| Size factor | `7.77e-16` | `3.55e-15` | `7.99e-15` | `1.99e-15` |
| Preliminary mean | `2.22e-15` | `3.82e-8` | `2.14e-1` | `7.92e2` |
| Gene-wise dispersion | `3.33e-16` | `9.94e-10` | `1.24e-4` | `6.10e1` |
| Fitted trend | `4.00e-10` | `1.67e-7` | `6.71e-7` | `7.20e-3` |
| MAP dispersion | `2.55e-11` | `8.77e-6` | `1.03e-4` | `1.40e-2` |
| Coefficient | `5.73e-14` | `5.27e-9` | `9.51e-6` | `3.12e1` |
| Wald p-value | `4.52e-12` | `1.58e-7` | `2.16e-5` | `1.00` |

Two sparse cases illustrate what the oracle measures. In
`blocked_random_rep01/ENSG00000201157.1`, Portable reports gene-wise
dispersion `1e-8`. At the frozen preliminary means the exact
Cox–Reid optimum lies at the upper bound `61`, with a positive
log-dispersion score of about `3.45`. For
`condition_blocked/ENSG00000234234.1`, Portable reports a Wald p-value
of `0.9999016`. The conditional, smooth log-link oracle gives about
`6.92e-8` at the supplied final dispersion, with 58 of 61 fitted means
below the working-mean floor of 0.5. The oracle uses the floor for
information and covariance in this comparison. [Oracle equations](../provenance/specs/precision_oracle.md)
· [IRLS floor policy](../algorithms.md#fixed-dispersion-irls)

For the same probability example, a separate 80-digit solve of the
existing IRLS fixed-point equation with the 0.5 working-mean floor
gives `0.99990159545`. The largest coefficient change from Portable
is `3.01e-7` on the log2 scale. This fit converged in IRLS without
calling the fallback optimizer. The p-values near 1 and near zero
therefore correspond to different estimating equations for this case.
Tightening the existing IRLS stopping rule targets the former.

For a raw fitted mean `mu = offset * exp(X beta)` and
`u = max(mu, 0.5)`, the working-floor fixed point sets `X' r - ridge * beta`
to zero. Its per-sample term is
`r = (y-u)/(1+alpha*u) + u*log(u/mu)/(1+alpha*u)`.
The second term follows from the floored mean in the IRLS working response.
It vanishes wherever the floor is inactive.

As a sensitivity check, Benjamini–Hochberg adjustment was recomputed
within each contrast's fitted panel cases for both the frozen R p-values
and the smooth conditional oracle p-values. This changed 178 calls at
0.05 and 194 at 0.1 across the selected cases. The counts apply to the
enriched panel and the conditional GLM comparison.

The oracle uses the default ridge of `1e-6` on log2 coefficients.
The original oracle export applied `1e-6` on natural-log coefficients.
The revised export corrects that conversion and preserves the selection,
R stage hashes, and both conditional dispersion results for every case.

## Route census

The route census preserves each gene–contrast case. Dispersion bounds,
iteration or grid information, the final trend screen, outlier choice
and IRLS route have separate records. An inferred R grid or fallback gate
is labelled as inferred. A gene-wise iteration count alone can leave
the grid path ambiguous. At least one route differs for 410 fitted
gene–contrast cases. The census shows 386 gene-wise bound differences,
175 gene-wise optimizer differences, 21 GLM optimizer differences and
two outlier-route differences. A case can contribute to several counts.
[Route census](../data/precision_routes.tsv)

## Attribution of p-value differences

The replay starts with one all-oracle fit. At each subsequent boundary it
introduces an observed stage from Portable or DESeq2 and recomputes the
downstream stages in high precision. The signed contributions recover the
observed final p-value gap for all 1,868 fitted cases. The shares below
sum absolute contributions across cases, so stages with effects in
opposite directions can both contribute. The stage order and off-panel
cohort inputs are fixed by the specification. [Attribution table](../data/precision_attribution.tsv)
· [Attribution specification](../provenance/specs/precision_workflow.md#final-p-value-attribution)

| Stage | Share of absolute contribution |
| --- | ---: |
| Final dispersion, including MAP and outlier selection | 96.20% |
| Coefficients | 1.40% |
| Preliminary means | 1.39% |
| Wald statistic | 0.48% |
| Standard errors | 0.48% |
| Gene-wise dispersion | 0.05% |
| Remaining stages | Under 0.01% |

The largest individual contribution was `2.16e-5` from final dispersion
in `male_age4_vs_age3/ENSG00000198804.2`. These shares describe differences
between the two observed implementations. The smooth-oracle gap for
sparse genes addresses the choice of estimating equation separately.

## Release measurements

Across all eleven full GTEx contrasts, v0.7.0 Portable had zero
significance flips at adjusted p-value thresholds 0.05 and 0.1.
The paired single-worker benchmark used two alternating repetitions of
the blocked contrast. The manually observed environment was Apple M5
with macOS 27.2.1, Rust 1.99.0, and DESeq2 1.52.0 under the
`deseq2-r462-native` R 4.6.2 environment. The tagged release binary
had SHA-256 `2219b4df61808bb53639189c26e90100c017a83e8695ed8a0e4a294887c8ab2c`.
The runner verified results and diagnostic output hashes before timing.
[Release precision](../data/release_0.7.0_gtex_precision.tsv)
· [Individual paired runs](../data/release_0.7.0_gtex_benchmark.tsv)
· [Output hashes](../data/release_0.7.0_gtex_output_sha256.tsv)

## Reproduce the baseline

Restore the frozen eleven-contrast fixture and activate the pinned R
environment as described in the reproducibility guide. Python tooling
uses `mpmath`. The archived R observations preserve the exact stage
inputs used for this baseline. To probe a new environment into a
separate directory, use `scripts/provenance/probe_precision_stages.R`
with the contrast directory, panel TSV, and a new output directory.
[Fixture and environment instructions](../reproducibility.md#eleven-contrast-acceptance)

```sh
fixture=results/benchmarks/gtex_mode_contrasts
panel=docs/data/precision_oracle_panel.tsv
reference=results/local/precision-reference
native=results/local/precision-portable
mkdir -p "$reference" "$native"
tar -xzf docs/data/precision_reference_stages.tar.gz -C "$reference"
cargo build --locked --profile local -p rsdeseq2 --example probe_precision_stages
for contrast in "$fixture"/{condition_blocked,male_age4_vs_age3,sex_female_vs_male,random_splits/*_random_rep*}; do
  RSDESEQ2_NUMERIC_PROFILE=portable target/local/examples/probe_precision_stages \
    "$contrast" "$panel" "$native/${contrast##*/}" || exit
done
python3 scripts/validation/precision_three_way.py \
  --reference-stages "$reference" --portable-stages "$native" \
  --scoreboard results/local/precision_three_way.tsv --routes results/local/precision_routes.tsv --jobs 4
python3 scripts/validation/precision_attribution.py \
  --reference-stages "$reference" --portable-stages "$native" \
  --output results/local/precision_attribution.tsv --jobs 6
```

The deterministic selection and oracle can be audited into fresh
output files. The selection, frozen reference hashes, and exact R stage
inputs are checked before producing the artifacts.

```sh
python3 scripts/oracle/select_gtex_panel.py --output results/local/precision_oracle_panel.tsv
python3 scripts/oracle/fit_gtex_panel.py --reference-stages "$reference" \
  --panel results/local/precision_oracle_panel.tsv --output results/local/precision_oracle.jsonl.gz --jobs 6
python3 -m unittest scripts.oracle.test_negative_binomial
```
