# Repeated IRLS fitted means

For a fixed coefficient vector, the fitted mean depends on the design row
and the sample offset. If both inputs have the same binary64 bits, the
linear predictor, bounded exponential and mean floor give identical bits.
Use the first sample in each group as the representative. Evaluate its
mean with the ordinary row function and copy that result to the later
samples. Keep all samples in their original order for the working weights,
weighted regression and likelihood. Observation weights and counts affect
those operations individually.

Build the groups once per IRLS fit when the offsets are shared across
genes. Key the groups by the bits of every design value and the offset.
View column-major and row-major design storage as the same ordered design
row when computing or looking up a mean. For per-cell offsets, rescaled
offsets, and designs without repeated pairs, use the ordinary sample loop.
The first sample in each group is the same sample that would first report
an invalid mean in the ordinary loop. Copying a mean does not change any
arithmetic, reduction order or stopping rule.

The grouped and ordinary paths must agree bit for bit in both precision
modes. Check the existing Portable manifests at one and four workers.
Use a repeated-pair categorical panel to time the grouped path and an
ordinary GTEx panel to check the cost of detecting groups when offsets
vary by sample.
