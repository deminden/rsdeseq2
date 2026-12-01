# Analysis pipeline for 0.8.0

The pipeline uses the existing `Analysis`, `DeseqBuilder::run` and
`RunOutput` entry points. Resolve the design, offsets, observation weights and
result target once. Then pass each stage's typed output to the next stage.
The numerical kernels and Compatible golden manifest are the acceptance
baseline for the migration.

## Stages

| Stage | Receives | Produces |
| --- | --- | --- |
| `Normalized` | Validated counts, design and normalization options | Per-sample or per-cell offsets, normalized moments, all-zero mask and weights |
| `MeanFit` | Normalized data and mean-model options | Preliminary means and initialization for estimated dispersion |
| `Dispersions` | Normalized data and optional mean fit | Gene-wise, trend and MAP estimates, or supplied final dispersions, with their diagnostics |
| `ModelFit` | Final dispersions, resolved models and test options | Full model fit, reduced fit for LRT, and optional expanded fit and prior for beta-prior Wald |
| `Tested` | Model fit and resolved target | Raw statistical results, Cook's distances and the data needed for an optional refit |
| `Replaced` | Tested results and the Cook's replacement options | Original and refit states with the existing affected-row mapping and diagnostics |
| `Results` | Selected test rows and result options | Filtered and adjusted results plus the fit payload required by the caller |

Use the existing typed normalization inputs and `Offsets` view. Share
normalized values across downstream stages. When offsets are supplied per
sample, keep them in that representation throughout fitting and in the
returned fit. Formula offsets on per-sample factors use one effective
factor per sample. Borrow either representation through `DeseqFit::offsets()`.

The `SizeFactors` stop returns after Normalized. `GeneWise`, `Trend` and
`Map` stop at the corresponding checkpoint within Dispersions and keep
the current fit state. With supplied final dispersions, normalization still
provides offsets and moments. The model stage receives the supplied
dispersions directly.

## Request resolution

Resolve formula and matrix designs before fitting, with the current
validation order and error context. Preserve the metadata used by
formula offsets, model frames and contrasts. Resolve the reported target
into one numeric contrast and retain metadata about coefficient selection,
its display name, and sample groups for the all-zero contrast rule. If
Compatible requires a direct coefficient lookup to preserve its arithmetic
order, run that lookup inside the test stage. LRT uses the same resolved
reporting target and computes its significance from the full and reduced
likelihoods. For beta-prior Wald, resolve the standard target and its
projection into the expanded basis together.

Each stage receives the relevant options, including the shared precision
mode. Validate unsupported combinations at the request boundary. Keep
shape and finite-value validation in the kernels that consume the data.
Borrow designs, offsets and weights where their owners already outlive the
stage. Move fit matrices and diagnostics into the final output.

## Cook's replacement

After the original fit, use its Cook's distances and the existing replicate
rule to select rows. Keep original results and diagnostics for untouched rows.
For each selected row, replace counts, recompute its normalized moments with
the original normalization factors, and re-enter at MeanFit. Use the same
dispersion, full or reduced model, and testing kernels. Carry the original trend
and prior into the refit where the current replacement path requires them.
For supplied dispersions, retain the current row-specific refit inputs.
Merge by the existing original-row indices, then apply filtering and
adjustment in the same order as the current workflow.

## Migration and checks

1. Establish one request resolution path and route normalization and stage stops
   through it. Keep the existing kernels.
2. Move estimated and supplied dispersions, model fitting, and target testing
   across the stage boundaries. Verify the default target, named and numeric
   targets, factor-level all-zero handling, Student t, thresholded Wald,
   LRT and expanded beta-prior results.
3. Use the same fit stages for original and replaced rows. Compare original
   and refit diagnostics, counts replacement and result ordering.
4. Remove the dispatch and unused leaf methods after their callers have moved.
   Run the workspace, provenance, documentation, R vendor and Portable
   golden gates. The Compatible golden manifest must remain byte-identical.
