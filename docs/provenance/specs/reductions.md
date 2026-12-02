# Specification: BLAS-order reductions for Householder QR

Status: written from black-box observation only. No BLAS, LAPACK, LINPACK
or R source was consulted.

## Purpose

R's `qr()` reduces columns with the BLAS routines `ddot`, `dnrm2` and
`daxpy` of the BLAS that R is linked against. To reproduce R's `poly()` and
`contr.poly()` bases bit for bit, the Rust code must perform these three
operations in the same order and with the same rounding as that BLAS.

## Observation

`scripts/provenance/probe_reduction_order.R` compiles a small C shim against
the BLAS of the running R (`$(BLAS_LIBS)`, as an R package would) and calls
the three routines on chosen inputs. Its output for R 4.6.2 on macOS arm64
with the conda-forge OpenBLAS is in
`crates/rcompat-numeric/tests/data/reductions_r462_macos/`.

- `environment.tsv`: R version, platform and BLAS library.
- `ddot_tree.tsv`: the summation tree of `ddot(x, 1)` for n = 1..80, found
  with the method of Xie et al. (2024), "FPRev: Revealing the order of
  floating-point summation" (x[i] = 2^60, x[j] = -2^60, other terms 1; the
  result is n minus the size of the subtree joining i and j).
- `ddot_fma.tsv`, `ddot_fma_pairs.tsv`: whether a product is rounded before
  it is added (a = 1 + 2^-30, b = 1 - 2^-30, so a*b = 1 - 2^-60 rounds to 1;
  a fused update leaves -2^-60 after a -1 in the same accumulator).
- `daxpy_fma.tsv`: the same test for `y + alpha*x`.
- `dnrm2.tsv`: norms of chosen vectors, including 1e-200 and 1e200 entries.
- `qr_norm_crosscheck.tsv`: `qr(cbind(x))$qr[1,1]` equals
  `-sign(x[1]) * dnrm2(x)` bit for bit, so `qr()` uses this `dnrm2`.
- `ddot_random.tsv`, `dnrm2_random.tsv`: 300 random cases each (lengths
  1..100, 200, 257 and, for `ddot`, 1000) with the BLAS result, as acceptance
  data. Values are hexadecimal big-endian binary64 bit patterns separated by
  commas.

## Required behaviour

All arithmetic is IEEE binary64 with round-to-nearest-even. "fma(a, b, c)"
is a fused multiply-add (one rounding), `f64::mul_add` in Rust.

### dot(x, y), equal lengths n

Observed in `ddot_tree.tsv` and the FMA files:

1. Let m = 32 * floor(n / 32) (the largest multiple of 32 not above n).
2. Sixteen accumulators a_1..a_16 start at 0. For each position p = 1..m
   in increasing order, accumulator k = ((p - 1) mod 16) + 1 is updated as
   a_k = fma(x_p, y_p, a_k). So a_1 receives terms 1, 17, 33, 49, ...;
   a_16 receives terms 16, 32, 48, ...
3. The accumulators are combined by plain additions in this exact tree:
   odd = ((a_1 + a_3) + (a_5 + a_7)) + ((a_9 + a_11) + (a_13 + a_15));
   even = ((a_2 + a_4) + (a_6 + a_8)) + ((a_10 + a_12) + (a_14 + a_16));
   s = odd + even.
   When m = 0 the accumulators are all 0 and s = 0.
4. The remaining positions p = m+1..n are added in increasing order with
   s = fma(x_p, y_p, s).
5. The result is s.

For n < 32 this is a left-to-right fused accumulation from 0.

### axpy(alpha, x, y)

Observed in `daxpy_fma.tsv`: every element becomes y_i = fma(alpha, x_i, y_i).

### norm(x)

Observed in `dnrm2.tsv` and `dnrm2_random.tsv`:

- Vectors of 1e-200 and of 1e200 return the correct norm without underflow
  or overflow, so the routine scales.
- The result depends on the order of the entries (`1:10` and `10:1` differ
  in the last bit), so it is a sequential scan.
- Zero entries do not change the result (`c(0, 0, 5, 0)` gives exactly 5).

The published one-pass scaled sum-of-squares method fits these facts (Blue,
J. L., 1978, "A portable Fortran program to find the Euclidean norm of a
vector", ACM TOMS 4(1):15-23; Higham, N. J., 2002, Accuracy and Stability of
Numerical Algorithms, 2nd ed., SIAM, discussion of computing the 2-norm
without overflow): keep `scale`, the largest magnitude seen so far, and
`ssq`, the sum of squares in units of `scale`, starting from scale = 0 and
ssq = 1; for each nonzero entry v, if |v| > scale set
ssq = 1 + ssq * (scale/|v|)^2 and scale = |v|, otherwise add (|v|/scale)^2
to ssq; return scale * sqrt(ssq). The facts above do not fix whether each
update rounds once (fused multiply-add) or more than once, nor the exact
grouping of the update. The implementation must choose the variant that
reproduces every row of `dnrm2.tsv` and `dnrm2_random.tsv` bit for bit, and
document the choice. If no variant reproduces all rows, report the
mismatching rows rather than consulting any source.

## Acceptance

- `dot` reproduces every row of `ddot_random.tsv` bit for bit.
- `norm` reproduces every row of `dnrm2.tsv` and `dnrm2_random.tsv`.
- `axpy` reproduces `daxpy_fma.tsv`.
- These are unit tests that read the observation files.

## Scope

These kernels describe one host BLAS. They are used for every numeric
profile, so that `poly()` and `contr.poly()` give the same basis everywhere;
the exact formula references were recorded on this host.

## Cox–Reid curvature products

Keep the full matrix multiplication kernel, including its shape-specific
arithmetic. Compute `B D` once and keep its trace. Use two temporary
matrices for `B D` and `(B D) B`. Overwrite the first with `((B D) B) D`,
then overwrite the second with `B E`. Read the diagonals with the same
checked reduction. Report trace failures in their existing order, first
`((B D) B) D`, then `B E`, then `B D`.

Verify exact curvature traces for small and blocked product shapes.
Count the temporary matrix allocations and check both Portable
manifests. Compare timings on the compact fixture in both modes.

## Converged dispersion likelihood sums

The likelihood, score and curvature retain the original sample order
and compensated weighted sum. The normal pass validates each mean
and applies the binary64 arithmetic directly. It checks the completed
sum for finiteness. A nonfinite product or partial sum propagates to
the completed sum, including through the compensation terms.

On failure, replay in sample order with the original checked
multiplication and addition, and report the first failing operation or
mean. Keep the score's magnitude sum and its nonfinite behavior. Check
weighted-term overflow, sum overflow and an invalid mean following an
earlier overflow. Both Portable manifests, oracle routes and compact
result exports must match.

## Weighted Cox–Reid sample and column selection

During a gene-wise or MAP dispersion search, Cox–Reid uses the same design,
observation weights and weight threshold at every proposal. Prepare the
retained sample indices once in sample order using the strict comparison
`weight > threshold`. Prepare the retained column indices once in design
order, keeping a column when the existing checked sum of absolute entries
over those samples is positive. Reuse an active-column buffer sized for that
subset when assembling the adjustment and its two derivatives.

The ordered matrix products, weight terms and reductions are unchanged. If
subset preparation fails, defer to the normal validation and construction
path so the original evaluation reports the error in context. Keep that
path for standalone adjustment calls as well. Check exact Portable output
and compare paired timings on a compact weighted fit before adopting reuse.

When the weighted subset retains every design column, the original column
indices still apply. The solve can share the design's cached products and
assemble them over just its retained samples. Use the same sample order
as the checked weighted assembler. If the cache is unavailable or any
column was dropped, reuse the active-column buffer for that subset.
Verify that skipped samples remain excluded from mean validation and
that the full-column path needs no active-column allocation.

For weighted designs with at most 64 samples, the retained sample set
fits in one bit mask. Iterate set bits from least to most significant
to preserve ascending sample order. Larger designs retain the index
vector. Check column sums in their existing order and materialize an
index vector only after the first dropped column, preserving the
preceding indices. A full-column solve with shared products therefore
allocates neither selector. Standalone and streaming paths can
materialize the full column range when needed.

For weighted fits above 64 samples, the parallel gene loop supplies a
subset workspace local to each Rayon work unit. Clear and refill indices
and clear the active-column buffer when preparing a gene. Keep the
workspace capacity for subsequent genes, including when a full-column
gene follows one with dropped columns. Release the previous cached
products reference before selecting the new subset. Use the existing
checked construction path on preparation failure. Smaller weighted
designs keep the packed mask. Unweighted fits use cached products when
available without selecting a subset. Check both fallbacks and verify that
changing the retained samples and columns needs no allocation once the
workspace has sufficient capacity.

## Finiteness of prepared Cox–Reid crossproducts

The prepared assembler sums the same cached design products in retained
sample order. In each upper-triangle cell, keep the separate
binary64 multiplication by the weight and addition to the accumulator.
After accumulation, confirm that all cells of each requested matrix
are finite before mirroring the upper triangle.

A nonfinite product contributes a nonfinite term even with zero
weight. A nonfinite term or partial sum cannot become finite in a later
addition. If a matrix contains a nonfinite entry or the evaluation
fails at a mean or weight, zero the accumulators and replay the checked
loop in its original order. This reports the first failing operation
with its sample and matrix context, even when a later sample has an
invalid mean. Dispersions below `1e-100` retain the checked path.

Compare all three matrices bit for bit with the checked path on finite
designs. Exercise overflow in the cached product, the weighted term
and the partial sum. Check the original error order, both Portable
manifests and the paired compact timings.

## In-place determinant for the Cox–Reid objective

The objective owns its Cox–Reid crossproduct, so the determinant may use
that matrix as elimination storage. For orders up to three, retain the
existing closed forms. At larger orders, share the LU column step from
Golub and Van Loan (2013, §3.4), including the use of the first largest
pivot, the reciprocal scaling and the column order of elimination.

Once step `k` finishes, subsequent steps cannot change the diagonal entry
at `k`. Multiply this entry into the determinant in ascending order and
negate the running product after each row interchange, as the existing
LU determinant does. Preserve the existing zero-pivot handling. The
determinant needs only the current row interchange, so it need not store
an interchange vector or copy the matrix. Check bits on matrices with
pivot permutations and singularities, then check both Portable manifests
and paired weighted and unweighted compact fits.

## Reuse of LU storage in Cox–Reid derivatives

For crossproducts of order greater than four, factor the owned crossproduct
in place while applying each row interchange to the identity right-hand side.
The interchanges precede forward and backward substitution. They affect
different storage from the factorization, so applying them as they are chosen
preserves the permutation and both triangular solves. Report a zero pivot
through the existing singular-crossproduct error.

The right-hand side becomes the inverse. Reuse the factored crossproduct
as the output of the first matrix multiplication, using the same product
kernel and checked trace reduction. The score uses this product directly.
Curvature uses it as the first of its two product buffers. Orders up to
four still use the closed-form inverse on the crossproduct itself.

## Cox–Reid matrix workspace

Keep the crossproduct, its two derivatives and two product buffers in
the dispersion workspace. Each parallel work unit owns its storage.
Only prepare the matrices used by the current evaluation. Clear them to
positive zero and reuse their capacity when the coefficient order changes.
Keep allocation errors fallible, with the original context and dimensions.
The standalone scalar calls can use a workspace local to the call.

Use the existing checked trace and matrix product kernels. Above order
four use the first product buffer for the identity right-hand side and
the crossproduct for the multiplication output, while up to order four
invert the crossproduct directly. Use the second product buffer for the
other curvature products. Accumulate and mirror matrix entries in the
same order. On nonfinite assembly, clear the active buffers before checked
replay. Test cold and warm allocations on both sides of the LU threshold,
including changing retained-column shapes, and require exact output and
no measurable regression on compact weighted and unweighted fits.

## IRLS working response validation

IRLS uses precomputed log offsets. Form each response as the sum of
`log(mu) + (-log(offset))` and `(count + (-mu)) / mu`, in the existing
binary64 order. Track whether all means and offsets are strictly positive
and finite. Given that domain, a nonfinite intermediate remains nonfinite
through the final addition. Check the completed response vector for
finiteness. On a domain or response failure, replay the checked operations
in sample order to preserve the first failing field, sample, and value.

Select the logarithm implementation once per response fill under the active
numeric profile. Check the input domain and the response finiteness in one
pass over the completed vector.

Test positive subnormal and very large means and offsets, nonfinite log
offsets, and an overflowing scaled residual followed by a later invalid
input. Compare bitwise outputs and paired compact timings in both
precision modes.

## Gene-wise fitted mean storage

The active gene indices are ascending and unique. Split the output
mean matrix into disjoint mutable rows for those indices before
dispatching the fits. Leave inactive rows and their previous values
intact. Each fit writes the existing pointwise mean floor into its
assigned row and lends that row to the dispersion optimizer. Rejoin
only the fit diagnostics in active gene order. A failure still
reports the first failing active gene and discards the partial fit.

Check sparse rows across successive selections and count heap
allocations for the row-selection and fill path. Require exact outputs
and no measurable slowdown in paired compact runs.
