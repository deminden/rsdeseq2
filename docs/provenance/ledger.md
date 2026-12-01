# Provenance ledger

This ledger records how each part of the workspace crates and the R bridge
came to be. It is checked by `scripts/validation/check_provenance.py`: every
tracked source file must match a row, and every provenance statement in a
source file (phrases such as "adapted from", names of upstream projects,
licence file names) must fall under a row whose status is resolved.

Rows are matched by path pattern (`*` within a path segment, `**` across
segments). When several rows match a file, the row with the longest pattern
wins.

Knowledge sources: `paper`, `manual` (help pages and reference manuals, for
behaviour only), `black-box` (outputs of running R or a host library on chosen
inputs), `public-domain code`, `MIT code`, `upstream source`, `own design`,
`unknown`.

Statuses: `clean`, `notice kept`, `to replace`, `to remove`,
`owner to confirm`. Only `clean` and `notice kept` are resolved.

"Owner statement" means the owner states that the module was written from
published papers, reference manuals and help pages, and black-box runs of R,
without upstream source code open.

## Rows

| Path | Computes | Knowledge source | Evidence | Status |
|---|---|---|---|---|
| `crates/**` | Workspace crates not listed more specifically below: statistical core, formula and model-matrix code, shrinkage engines, I/O and CLI | paper, manual, black-box | Owner statement (2026-11-25); R reference fixtures under `crates/rsdeseq2/tests/data` and `scripts/references` | clean |
| `crates/rsdeseq2/src/dispersion/gene_est/implementation/compatible.rs` | Armijo line search on log dispersion | manual, black-box | Written independently from documentation and black-box observations. The MAP cutoff screen in `specs/compatible_map_roundoff.md` uses the DESeq2 1.54.0 stage replays in `docs/reports/precision-deseq2-1.54.0.md`. | clean |
| `scripts/provenance/probe_map_log_gamma.R`, `scripts/provenance/probe_map_matched_inputs.R` | Black-box observation of log gamma and MAP stopping at matched inputs | black-box, own design | `specs/compatible_map_roundoff.md` and the matched-input replays in `observations/` | clean |
| `crates/rsdeseq2/src/dispersion/gene_est/implementation/grid.rs` | Two-pass log-dispersion grid | manual, black-box | Grid behavior measured by the dispersion fixtures and described in `docs/algorithms.md`. | clean |
| `crates/rsdeseq2/src/glm/irls/fallback.rs` | Optimizer starting units and acceptance of a successful finite-difference fit | manual, black-box | DESeq2 1.54.0 release notes and `specs/glm_fallback_start.md`; comparison of optimizer results and Cook's diagnostics through a black-box run of the public fit | clean |
| `crates/rsdeseq2/src/dispersion/gene_est/implementation/converged_likelihood.rs` | Converged negative-binomial kernel and derivatives on the log-dispersion scale | paper, own design | Derived in `specs/gamma_differences.md` from the exact gamma recurrences and the negative-binomial likelihood | clean |
| `crates/rsdeseq2/src/dispersion/gene_est/implementation/count_cache.rs` | Per-solve reuse of gamma-family terms for repeated counts | own design | Count and inverse-dispersion cache in `specs/gamma_differences.md`, checked against uncached GTEx results | clean |
| `crates/rsdeseq2/src/glm/irls/means.rs` | Fitted mean reuse for repeated design rows and sample offsets | own design | `specs/irls_mean_groups.md` specifies bitwise equivalence and preserved sample order | clean |
| `crates/rsdeseq2/src/dispersion/gene_est/implementation/root.rs` | Bounded maximization of the Converged dispersion objective | own design | Score scanning and root selection in `specs/bracketed_root.md` | clean |
| `crates/rsdeseq2/src/glm/irls/{iteration,newton}.rs` | Smooth-score stopping after IRLS and Newton fallback | paper, own design | IRLS fixed point, smooth derivatives and safeguarded objective differences in `specs/converged_glm.md` | clean |
| `crates/rsdeseq2/src/core/implementation/builder/workflows/replacement.rs` | Previous coefficients as the initial full-model iterate for Converged replacement refits | own design | `specs/converged_glm.md` and the matched-input Cook's replacement replay in `docs/reports/0.8.0-fit-reuse-and-result-export.md` | clean |
| `crates/rsdeseq2/src/glm/irls/converged_covariance.rs` | Covariance at the fitted means for sparse Converged GLMs | paper, own design | Augmented Householder QR and observation-space covariance identity in `specs/converged_glm.md` | clean |
| `crates/rsdeseq2/src/glm/irls/refine_coefficients.rs` | Two-word residual refinement of small GLM coefficients | own design | Error-free binary64 transforms and smooth score in `specs/converged_glm.md` | clean |
| `crates/rsdeseq2/src/dispersion/trend/parametric.rs` | Parametric Gamma identity-link fit and Converged stopping | paper, own design | Trend in Love, Huber and Anders (2014) and fixed-point policy in `specs/converged_dispersion_trend.md` | clean |
| `crates/rcompat-numeric/src/probability/student_t.rs` | Student t survival tails and log probabilities | paper, own design | Incomplete-beta formulas and scaled tails in `specs/log_test_probabilities.md` | clean |
| `crates/rcompat-numeric/src/probability/{normal_log,student_t}.rs` | Two-sided log tails with direct central mass | paper, own design | Normal rational evaluation, incomplete-beta identities and integrated t density series in `specs/log_test_probabilities.md` | clean |
| `crates/rsdeseq2/src/glm/wald.rs` | Wald statistics and probability composition | paper, manual, own design | Normal and t tail composition and integrated normal tail in `specs/log_test_probabilities.md` | clean |
| `crates/rsdeseq2/src/multiple_testing.rs` | Benjamini–Hochberg adjustment | paper, own design | Benjamini and Hochberg (1995) with log-scale derivation in `specs/log_test_probabilities.md` | clean |
| `scripts/oracle/**` | Arbitrary-precision negative-binomial dispersion and GLM fits for validation | paper, own design | `specs/precision_oracle.md` derives the equations from Love, Huber and Anders (2014) and Cox and Reid (1987) | clean |
| `scripts/oracle/workflow.py` | Independent normalization, preliminary means, parametric trend and dispersion prior | paper, own design | Equations and stage conditioning in `specs/precision_workflow.md` | clean |
| `scripts/provenance/probe_precision_stages.R` | Captures preliminary means, normalization, dispersion prior and MAP tolerance sweeps | manual, black-box | Uses public stage functions as described in `specs/precision_oracle.md`. The observed MAP tolerances are in `observations/map_tolerance_deseq2_1.54.0_r462.tsv`. | clean |
| `crates/rsdeseq2/tools/validation/probe_precision_stages.rs` | Exports precision panel diagnostics from the public Rust analysis entry point | own design | Comparison data collection described in `specs/precision_oracle.md` | clean |
| `crates/rsdeseq2/tools/validation/probe_dispersion_roots.rs` | Evaluates dispersion at frozen oracle inputs | own design | Matched-input check in `specs/bracketed_root.md` | clean |
| `crates/rsdeseq2/tools/validation/probe_glm_precision.rs` | Evaluates the GLM modes at frozen oracle inputs | own design | Matched-input check in `specs/converged_glm.md` | clean |
| `crates/rsdeseq2/tools/validation/probe_trend_precision.rs` | Evaluates both trend stopping policies at frozen inputs | own design | Matched-input check in `specs/converged_dispersion_trend.md` | clean |
| `scripts/validation/parity_metrics.py` | Precision error measures and significance-aware comparison metrics | own design | Descriptive comparison rules in `specs/precision_metrics.md` | clean |
| `scripts/validation/precision_attribution.py` | Replays observed stage boundaries to attribute the final p-value difference | own design | Stage conditioning and attribution in `specs/precision_workflow.md` | clean |
| `scripts/validation/precision_three_way.py` | Precision scoreboard and optimizer route census | own design | Stage definitions in `specs/precision_workflow.md` and error summaries in `specs/precision_metrics.md` | clean |
| `crates/rsdeseq2/tests/support/mod.rs` | Shared numerical assertions and error summaries | own design | Descriptive comparison rules in `specs/precision_metrics.md` | clean |
| `r-pkg/rsdeseq2/**` | R bridge, R wrapper functions and their tests | manual, black-box | Owner statement (2026-11-25) | clean |
| `crates/rcompat-numeric/src/math/rank.rs` | Elimination rank checks; `matrix_rank_r_qr` delegates to the Householder QR below | own design, manual, black-box | `matrix_rank_r_qr` rewritten in 0.7.0 from `specs/householder_qr.md` | clean |
| `crates/rcompat-numeric/src/math/householder.rs` | Householder QR with limited column pivoting, Q application and basis visiting | paper, manual, black-box | `specs/householder_qr.md` (R `?qr`, LINPACK Users' Guide ch. 9, Golub and Van Loan 5.4.2); `probe_qr_rules.R` observations; written in a context that had not seen the earlier code | clean |
| `crates/rcompat-numeric/src/math/reduction.rs` | Dot product, scaled norm and axpy in the evaluation order of the reference BLAS | black-box, paper | `specs/reductions.md`; `probe_reduction_order.R` observations (FPRev method, Xie et al. 2024); Blue (1978) | clean |
| `crates/rcompat-numeric/src/math/dense/{inverse,lu}.rs` | Reuse the owned matrix for the LU determinant | own design, book | Golub and Van Loan (2013, §3.4) and `specs/reductions.md` | clean |
| `crates/rsdeseq2/src/dispersion/gene_est/implementation/cox_reid.rs` | Cox–Reid adjustment traces, reduction order and weighted design subset reuse | own design, paper | Cox and Reid (1987) and the dense-product order and weighted selection in `specs/reductions.md` | clean |
| `crates/rcompat-numeric/src/math/root.rs` | Generic bracketed scalar root refinement | paper, own design | DLMF 3.8 and the safeguard in `specs/bracketed_root.md` | clean |
| `crates/rcompat-formula/src/design/implementation/basics.rs` | Calls the R-style rank rule; doc comment names LINPACK `dqrdc2` | paper, manual, black-box | Owner statement; the rank rule itself is the `rank.rs` row | clean |
| `crates/rcompat-collate/**` | String comparison in R's order: byte order for `C`, the rule-based root collation, tailorings as rule lists, locale names; tests against R's recorded orders; examples that dump decompositions, verify against R's orders and time comparisons | black-box, manual | `specs/collation.md`; `probe_collation*.R` observations in `observations/collation_r462_macos` (oracle checksums in `oracle_summary.tsv`); written without any collation implementation, table or locale data; decompositions through the public API of `unicode-normalization` | clean |
| `crates/rcompat-collate/src/tailoring/rules.rs` | Rules and options of the 29 tailorings | black-box | Read off R's order per locale (`probe_collation_tailorings.R`, `probe_collation_full.R` with a locale, interactive `probe_collation_oracle.R` runs); verified against those orders and `probe_collation_supported.R` (every code point and the expansions per locale), 0 differences | clean |
| `crates/rcompat-collate/src/tables.rs` | Data of the root collation the rules cannot produce: atom order as code point runs, ideograph order, marks, ignorables, stored characters, compatibility tertiary weights (about 62 kB, the ideograph order as a byte stream) | black-box | Generated by `scripts/provenance/build_collation_table.py` from the `probe_collation_full.R` and `probe_collation_expansions.R` observations and answers of `probe_collation_oracle.R` (root, and fr_CA and da where only they tell two root representations apart) | clean |
| `crates/rcompat-formula/src/design/numeric_transform/polynomial_qr.rs` | Column allocation and basis visiting for `poly()` and `contr.poly()` on top of the Householder QR | own design | Rewritten in 0.7.0 from `specs/householder_qr.md` | clean |
| `crates/rcompat-numeric/src/numeric/profile.rs` | Numeric profile selection: portable, macOS R and generic binary64 R | own design | The Linux R profiles, whose kernels followed OpenBLAS schedules, were removed in 0.7.0 | clean |
| `crates/rcompat-numeric/src/probability/f_quantile.rs` | 0.99 F quantile for the Cook's cutoff: beta-logistic tail inversion, and chi-square limits beyond 400,000 degrees of freedom | paper, black-box | The branch that cited R's `qf.c` was removed; the limits were rewritten from `specs/f_quantile_large_df.md` and `probe_qf_large_df.R`; `f_quantile_r462.tsv` and `f_quantile_large_df_r462.tsv` from `qf()` | clean |
| `crates/rcompat-numeric/src/numeric/special.rs` | Log-gamma, gamma, digamma, incomplete gamma, beta, normal density and quantile, gamma distribution | paper, black-box | Rewritten in 0.7.0 from `specs/special_functions.md` (DLMF 5, 8; Temme 1979; Wichura 1988 AS 241; Wilson-Hilferty 1931; Dekker 1971); `special_functions_r462.tsv` from R; written without the earlier port | clean |
| `crates/rcompat-numeric/{src/{numeric/special.rs,probability/gamma.rs},examples/probe_special_functions.rs}` | Extreme normal density, Portable gamma range limits and direct lower chi-square inversion | paper, own design | Tail and rounding bounds in `specs/special_function_accuracy.md`; independent integrals and special-function definitions evaluated by `scripts/oracle/special_function_accuracy.py` | clean |
| `crates/rcompat-numeric/src/numeric/gamma_difference.rs` | Integer-offset differences of log-gamma, digamma, and trigamma | paper, own design | Derived from DLMF 5.5, 5.11, and 5.15 in `specs/gamma_differences.md` | clean |
| `crates/rcompat-numeric/tests/gamma_differences.rs` | Gamma-family accuracy across the recurrence and Stirling ranges | own design | Binary64 results rounded from independent mpmath evaluations generated by `scripts/oracle/gamma_differences.py` | clean |
| `crates/rcompat-shrinkage/src/shrinkage/heavy_tail/unbounded_lbfgs.rs` | Unbounded L-BFGS with a strong-Wolfe line search | paper, black-box | Rewritten in 0.7.0 from `specs/unbounded_lbfgs.md` (Nocedal and Wright 2006; Liu and Nocedal 1989); details fixed by `probe_unbounded_lbfgs.R`; written without the earlier adaptation | clean |
| `crates/rcompat-shrinkage/src/shrinkage/heavy_tail/posterior_newton.rs` | Converged negative-binomial posterior score, analytic Hessian and Newton refinement | paper, own design | Derived from Zhu, Ibrahim and Love (2019) and the formulas in `specs/converged_nb_posterior.md`; `scripts/oracle/negative_binomial_posterior.py` checks the mode independently | clean |
| `crates/rcompat-shrinkage/src/shrinkage/mixture_fit/sqp/compatibility.rs` | Hessian, floored EM step and active-set QP of the ashr-compatible mixture SQP | paper, manual, black-box | Rewritten in 0.7.0 from `specs/mixture_sqp_compatibility.md` (Kim et al. 2020; Nocedal and Wright ch. 16; Higham 1988); EM floor fixed by `probe_mixsqp_em_floor.R` | clean |
| `crates/rcompat-shrinkage/src/shrinkage/mixture_fit/converged.rs` | Full-simplex KKT diagnostic and safeguarded Newton refinement of mixture weights | paper, own design | Kim et al. (2020), Boyd and Vandenberghe (2004), and the feasible-face equations in `specs/converged_mixture_kkt.md` | clean |
| `crates/rcompat-shrinkage/src/shrinkage/truncated_standard.rs` | Converged truncated Gaussian moments and interval masses on an endpoint-scaled coordinate | paper, own design | DLMF 3.5, 7.2 and 7.12 and the centered formulas in `specs/converged_truncated_normal.md`; independent fixtures from `scripts/oracle/truncated_normal_moments.py` | clean |
| `crates/rcompat-shrinkage/src/shrinkage/gamma_normalization.rs` | Gamma function series for the R profiles | public-domain code | Fullerton's SLATEC `dgamma.f` tables, cited; SLATEC guide section 4 | clean |
| `crates/rcompat-numeric/src/probability/normal_log.rs` | Log normal tail probabilities | paper | Cody (1969), Math. Comp. | clean |
| `crates/rcompat-numeric/src/probability/digamma.rs` | Digamma for positive arguments | paper | DLMF 5.5 and 5.11 | clean |
| `crates/rcompat-shrinkage/src/shrinkage/heavy_tail/random.rs` | MT19937 and CMRG random starts | paper | Matsumoto and Nishimura (1998); L'Ecuyer (1999) | clean |
| `crates/rcompat-shrinkage/src/shrinkage/mixture_fit/squarem.rs` | SQUAREM extrapolation | paper | Varadhan and Roland (2008) | clean |
| `crates/rcompat-shrinkage/src/shrinkage/log_f_quadrature.rs` | 15-point Gauss-Kronrod integration on infinite intervals | public-domain code | QUADPACK `dqk15i.f` (netlib) nodes and weights, cited | clean |
| `crates/rcompat-shrinkage/src/shrinkage/location_fit.rs` | Location preprocessing; reproduces the mixture solver's warning text | black-box | Warning text as emitted by R; owner statement | clean |
| `scripts/provenance/probe_cooks_replacement_versions.R` | Cross-version comparison of Cook's distances and replacement on the R wrapper fixture | black-box | DESeq2 1.52.0 and 1.54.0 via public APIs; results in `observations/cooks_versions_r462_macos.tsv` | clean |
| `r-pkg/rsdeseq2/tests/testthat/test-size-factors.R` | Size-factor tests of the R wrapper against DESeq2 outputs and documented argument checks | manual, black-box | The block ported from an upstream DESeq2 test file was removed in 0.7.0; replacement checks are written from the `estimateSizeFactorsForMatrix` help page | clean |
| `THIRD_PARTY_NOTICES.md` | Third-party notices of the workspace, generated from the crate notices | own design | Only published-coefficient and public-domain sections, each naming its files | clean |
| `crates/*/THIRD_PARTY_NOTICES.md` | Per-crate third-party notices | own design | Only published-coefficient and public-domain sections, each naming its files | clean |
| `r-pkg/rsdeseq2/inst/COPYRIGHTS` | Third-party notices of the R package (copy of the workspace notices) | own design | Generated by `scripts/release/sync_r_vendor.sh` | clean |
| `rcompat-locfit 0.2.0` (crates.io) | Local likelihood dispersion trend | paper, black-box | The sibling repository records R 4.6.2 reference captures and independent implementation. Its tracked sources passed this checker against the ledger at local revision `ee1483b`. | clean |
| `rcompat-lbfgsb 0.3.0` (crates.io) | Bounded L-BFGS-B with R `optim` behaviour | paper, black-box | Byrd, Lu, Nocedal and Zhu (1995), Zhu et al. (1997), Moré and Thuente (1994), public interfaces and black-box observations. Its tracked sources passed this checker against the ledger at local revision `596fdb3`. | clean |

## Removed

Files removed because their origin could not be made MIT-clean. They are
listed so that the record stays complete; the check ignores this section.

| Path | Computes | Knowledge source | Evidence | Removed in |
|---|---|---|---|---|
| `crates/rcompat-formula/src/design/numeric_transform/extended.rs` | x87 extended reductions and norm for `RLinuxX86` | upstream source | OpenBLAS 0.3.26 Haswell schedules (BSD); notice dropped in 0.6.2 while the code stayed | 0.7.0 |
| `crates/rcompat-formula/src/design/numeric_transform/extended_unavailable.rs` | Binary64 stand-in for the x87 kernels | own design | Served only `extended.rs` | 0.7.0 |
| `crates/rcompat-formula/src/design/numeric_transform/binary128.rs` | Binary128 reductions for `RLinuxArm64` | upstream source | OpenBLAS ARMV8 schedules (BSD); notice dropped in 0.6.2 while the code stayed | 0.7.0 |
| `crates/rcompat-formula/src/design/numeric_transform/binary128/wide.rs` | Binary128 round-to-nearest arithmetic | unknown | Written for 0.6.2 to replace `rustc_apfloat`; how it was written was not recorded | 0.7.0 |
| Linux formula references and golden manifests | Exact R 4.6.2 outputs on Linux | black-box | Data, not code; removed with the profiles | 0.7.0 |
| `crates/rcompat-formula/src/design/numeric_transform/reduction.rs` | Dot product, norm and axpy order for polynomial QR | upstream source | 0.6.1 header: "Arithmetic schedules adapted from OpenBLAS 0.3.26"; reshaped in 0.6.2 | 0.7.0 |
| `crates/rcompat-shrinkage/src/shrinkage/heavy_tail/LBFGSPP-LICENSE` | Licence notice of the LBFGSpp adaptation | MIT code | Removed with the code it covered | 0.7.0 |
| `crates/rcompat-shrinkage/src/shrinkage/mixture_fit/sqp/MIXSQP-LICENSE` | Licence notice of the mixsqp algorithm | MIT code | Removed with the code it covered | 0.7.0 |
