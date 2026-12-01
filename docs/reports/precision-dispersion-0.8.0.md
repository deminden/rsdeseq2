# Dispersion precision in 0.8.0

The Converged dispersion solver passed the matched-input gate on all 1,868
fitted GTEx panel cases. Each run used the frozen preliminary means,
design, trend and prior. Maximum relative error against the 80- and
96-digit oracle was 7.40 × 10⁻¹⁴ for gene-wise dispersion and
3.84 × 10⁻¹⁴ for MAP dispersion. All bound and interior routes agreed with
the oracle. The search found no case with multiple stationary points in
this replay. Outputs were byte-identical at one and four workers on macOS.
The Portable golden panels also matched on Linux arm64, Linux x86-64
under QEMU and macOS x86-64 under Rosetta. The Windows library cross-check
passed. [Platform validation](../testing-parity.md#080-development-validation)
[Matched-input measurements](../data/precision_dispersion_root_accuracy.tsv)

## MAP starting points

A compact GTEx trial initialized the safeguarded MAP solver from the
gene-wise and trend values when either lay inside an existing bracket.
On 418 fitted genes, the total number of score evaluations fell from
30,019 to 29,261. Every bound and interior route agreed, and maximum
relative MAP error against the oracle was 3.84 × 10⁻¹⁴ before and
3.87 × 10⁻¹⁴ after. Across nine alternating Converged pairs, the
median candidate-to-baseline wall-time ratio was 1.027 with one worker
and 1.067 with four. The current solver keeps its bracket-based start.
[Trial specification](../provenance/specs/bracketed_root.md#starting-a-map-refinement)
· [Paired compact runs](../data/precision_0.8.0_map_start_timings.tsv)

The three gamma-family differences passed a two-ULP gate on 4,356
high-precision cases. For count and mean both 1 at log dispersion −25,
the score was negative and agreed with the oracle to 12 digits.
[Gamma-family specification](../provenance/specs/gamma_differences.md)
· [Root specification](../provenance/specs/bracketed_root.md)
· [Provenance ledger](../provenance/ledger.md)

## End-to-end replay

These runs use each implementation's own upstream outputs. The scoreboard's
exact conditional values use frozen upstream inputs. This exposes inherited
changes when the global trend and prior are refitted after the gene-wise
estimates change.

| Stage | 0.7.0 median absolute gap | Stable gamma differences with Armijo | Stable gamma differences with the bracketed solve |
| --- | ---: | ---: | ---: |
| Gene-wise dispersion | 2.38 × 10⁻⁴ | 2.38 × 10⁻⁴ | 3.76 × 10⁻¹⁵ |
| Fitted trend | 5.61 × 10⁻⁷ | 5.22 × 10⁻⁷ | 2.58 × 10⁻¹ |
| MAP dispersion | 1.80 × 10⁻⁵ | 1.80 × 10⁻⁵ | 3.60 × 10⁻³ |
| Wald p-value | 3.77 × 10⁻⁵ | 3.79 × 10⁻⁵ | 1.47 × 10⁻³ |

The bracketed replay uses the original 0.7.0 mean fitting, trend and
prior rules. In the full eleven contrasts it produced one adjusted p-value
threshold crossing at 0.05 and thirteen at 0.1 against DESeq2 1.52.0.
The crossings table records the gene, both adjusted p-values, and the
dispersion stages on both sides. A full numerical explanation for each
crossing remains to be checked after the remaining Converged stages.
[0.7.0 scoreboard](../data/precision_three_way.tsv)
· [Gamma differences scoreboard](../data/precision_gamma_differences_three_way.tsv)
· [Gamma differences routes](../data/precision_gamma_differences_routes.tsv)
· [Bracketed dispersion scoreboard](../data/precision_bracketed_dispersion_three_way.tsv)
· [Bracketed dispersion routes](../data/precision_bracketed_dispersion_routes.tsv)
· [Significance crossings](../data/precision_bracketed_dispersion_flips.tsv)
· [Full significance replay](../data/precision_bracketed_dispersion_significance.tsv)

## Compatible Armijo search

Disabling the entire short-step recheck in the tagged 0.7.0 build increased
MAP error against DESeq2 for 12 gene–contrast cases on the frozen panel and
decreased it for two. Disabling each part in isolation found a named case
for every part where the error increased. The Compatible implementation
retains these independently written adjustments and matches all 8,032
Portable golden fields.

| Adjustment disabled | Example contrast and gene | Increase in absolute MAP error |
| --- | --- | ---: |
| Integrated gain to check a rounded acceptance | `blocked_random_rep03/ENSG00000106976.20` | 6.95 × 10⁻⁶ |
| Recovery after a rounded rejection | `condition_blocked/ENSG00000198712.1` | 4.17 × 10⁻⁵ |
| Shorter step when the score changes sign | `blocked_random_rep03/ENSG00000210082.2` | 1.43 × 10⁻⁵ |
| Stop below one objective ULP with unchanged score sign | `sex_female_vs_male/ENSG00000198886.2` | 1.37 × 10⁻⁵ |
| Continue when a rounded gain is near the cutoff | `blocked_random_rep01/ENSG00000174827.13` | 1.06 × 10⁻⁴ |

The complete recheck ablation replayed all eleven contrasts. Component
ablations replayed the eight contrasts with changed panel cases. The
same-sign stop ablation also replayed the other three contrasts, including
the off-panel example above.
[Panel ablation](../data/precision_armijo_ablation.tsv)
· [Component ablations](../data/precision_armijo_components.tsv)
