# Rust API proposed for 1.0

Construct a request with `Analysis` and run it with `DeseqBuilder::run`.
`RunOutput` carries the results or the requested intermediate stage.
`DeseqFit` can answer a new `ResultRequest` without rerunning the fit.
The prelude contains `Analysis`, `DeseqBuilder`, `DesignMatrix` and
`ResultColumn`, as used in the standard example. [Standard example](../../README.md#rust)

| Area | Proposed public interface |
| --- | --- |
| Workflows | `Analysis`, `DeseqBuilder::run`, `DesignInput`, `TestRequest`, `DispersionRequest`, `Replacement`, `Stage` and `RunOutput` |
| Data and results | Count and design matrices, model frames, offsets, fitted objects, result requests and result tables |
| Named options and errors | `Precision`, `FitType`, size-factor options, test options, result and filtering controls, and structured errors |
| I/O | Documented readers and writers for counts, designs, normalization, diagnostics and result tables |
| Statistical stages | Documented normalization, dispersion, GLM, Wald and LRT entry points, transformations and shrinkage |

Within each stage, expose one input type for each distinct operation and
keep shared orchestration and arithmetic helpers internal where the crate
owns every caller. The formula, numeric and shrinkage crates own the API
of their independently reusable primitives. Shared protocol probes and
fixture assertions import stages by their module paths.

Run `python3 scripts/validation/hardening_metrics.py --public-api` to list
the production `pub fn` declarations with their file and line. The source
inventory includes declarations in private modules, so it can also identify
places where an internal helper declares broader visibility than it needs.
