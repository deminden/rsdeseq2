# Mixture simplex convergence in 0.8.0

The Converged fitter applies the full Karush–Kuhn–Tucker criterion to
the normalized weights it returns. A residual above `1e-10` leaves
the convergence flag false. The resolved convex objective retains
the caller's likelihood offset and Dirichlet pseudo-counts.
[Numerical specification](../provenance/specs/converged_mixture_kkt.md)

For two independent components with effective counts `3` and `3.5`,
a third absent component, and offset `0.05`, the first weight has
closed-form solution `(1 + 2 * 0.05) * 3 / 6.5 - 0.05`. The table
reports measurements from the Rust test using that exact objective.

| Mode | First weight | Simplex residual |
| --- | ---: | ---: |
| Compatible | 0.46153846153846156 | 1.28e-2 |
| Converged | 0.45769230769230751 | 7.22e-16 |
| Analytic | 0.4576923076923077 | 0 |

Converged puts zero weight on the absent component. Separate tests
cover a weighted EM interior solution and a singular face with two
identical columns. Compatible retains its existing measurements and
the Portable golden manifest still matches all 8,032 fields.
