# Dispersion trend precision in 0.8.0

The matched replay uses frozen DESeq2 1.52.0 base means and gene-wise
dispersions from all eleven GTEx contrasts. Each mode fits the parametric
trend and computes the prior from the same inputs. Its independent
high-precision reference solves the Gamma score equations and checks that
the residual screen keeps the same rows after the final update.
[Specification](../provenance/specs/converged_dispersion_trend.md)
· [Matched-input measurements](../data/precision_trend_accuracy.tsv)

| Output | Compatible maximum relative error | Converged maximum relative error |
| --- | ---: | ---: |
| Asymptotic dispersion | 1.40 × 10⁻⁵ | 2.37 × 10⁻¹⁴ |
| Extra-Poisson coefficient | 1.76 × 10⁻⁵ | 2.62 × 10⁻¹⁴ |
| Fitted dispersions | 1.75 × 10⁻⁵ | 2.63 × 10⁻¹⁴ |
| Prior variance | 7.64 × 10⁻⁵ | 7.89 × 10⁻¹⁴ |
| Log-residual variance | 7.29 × 10⁻⁵ | 7.57 × 10⁻¹⁴ |

The full workflow reached a parametric fixed point for each of the eleven
contrasts. The recorded outer-loop index ranged from three to five, with
one inner update in each final fit. Its threshold diagnostics recorded
83,282 exact-zero base mean cases across contrasts. None of the positive
dispersion screens, residual-ratio screens or prior floors was within the
specified relative margin. That workflow estimates its own gene-wise
dispersions. Against the conditional oracle with frozen inputs, the median
absolute Wald p-value gap remained about 1.46 × 10⁻³ after the trend change.
[Before the trend change](../data/precision_glm_three_way.tsv)
· [After the trend change](../data/precision_trend_three_way.tsv)
· [Workflow routes](../data/precision_trend_routes.tsv)
· [Iterations](../data/precision_trend_iterations.tsv)
· [Threshold diagnostics](../data/precision_trend_thresholds.tsv.gz)

## Local regression audit

The local model uses direct weighted polynomial fits. The scaled
three-dimensional eigensolve for quadratic fits uses Jacobi sweeps.
An instrumented build of rcompat-locfit at `ee1483b` replayed the pinned
precision example and fixture tests. It measured the maximum absolute
off-diagonal entry and the maximum entry of `A V - V diag(lambda)`,
both divided by the largest absolute input matrix entry.

| Fit geometry | Solves | Maximum sweeps | Maximum relative off-diagonal entry | Maximum relative eigensystem residual |
| --- | ---: | ---: | ---: | ---: |
| Local | 234 | 5 | 2.95 × 10⁻⁸ | 2.24 × 10⁻⁸ |
| Centered global | 32 | 5 | 2.14 × 10⁻⁸ | 1.94 × 10⁻⁸ |

No observed solve reached the 20-sweep limit or had an eigenvalue within
1e-6 relative of the rank threshold. The pinned 133 public prediction
queries passed on both input APIs. Their maximum absolute log-dispersion
gap was 9.87 × 10⁻¹² against the R reference. The audit measures local
eigensystem residuals and public prediction parity. It leaves local fitting
under its existing stopping rules.
