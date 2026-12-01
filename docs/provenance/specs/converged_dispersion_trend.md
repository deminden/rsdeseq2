# Converged dispersion trend and prior diagnostics

The parametric curve follows [Love, Huber and Anders (2014)](https://doi.org/10.1186/s13059-014-0550-8).
For positive mean `m`, fit `t = a + b/m`. The two columns of the
identity-link Gamma design are `1` and `1/m`. At each inner update the
weights are `1/t²` and the response is the gene-wise dispersion. Keep
the current scheme for selecting residual ratios and protecting the
positivity of the fitted means.

In Converged mode, require the maximum relative change of the two
coefficients to be at most `1e-13` for the inner weighted least squares
and for the outer update. The outer loop must see the same selected
rows before and after the last update, so the returned coefficients solve
the equations for the returned row set. Use the existing iteration
budgets and local fallback policy. Keep the Compatible stopping rule
and iteration counts.

For Converged fits, expose the inner and outer iteration counts along with
the final membership and near-threshold rows. A finite, positive threshold
is close when `abs(value - threshold) / abs(threshold) <= 1e-6`.
Report the original gene index, the value and threshold, and the inclusion
decision. The relevant thresholds are the minimum dispersion screens,
the final lower and upper residual-ratio screens for the parametric fit,
and the prior's minimum dispersion screen. When applicable, report
the low-degree-of-freedom prior's observed log residuals near the
histogram bounds and the prior's variance floor as a run-level diagnostic.
Exact zero base means have their own route and are reported separately
from the positive dispersion screens.

For fixed input, compare the fitted trend to the independent Gamma
fixed point computed from the same robust row rule. Compare the prior
variance with the frozen row mask, dispersion residuals, and analytic
sampling variance. The median absolute deviation and the low-degree-of-freedom
finite histogram search have no coefficient iteration to tighten.

## Local regression

The local model uses direct weighted polynomial fits, with discrete
bandwidth and evaluation-grid decisions. The specialized three-dimensional
solve uses scaled Jacobi sweeps. Measure its final off-diagonal residual
and sweep budget separately from the statistical fit. Include local
rank decisions and observations close to the `10 * min_disp` filter.
Compare the public fitted predictions with the pinned black-box fixtures.
Preserve the local mean, interpolation and weighting rules in both modes.
