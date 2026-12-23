# Cox-Reid determinants outside the double range

This spec covers the Cox-Reid adjustment `-0.5 * log(det(X' W X))` when the
determinant overflows or underflows. It rests on black-box runs of DESeq2
1.54.2: [probe script](../../../scripts/provenance/probe_cox_reid_determinant_range.R),
[observations](../observations/cox_reid_determinant_range_deseq2_1542/).

## When it happens

The working weights are `1 / (1 / mu + alpha)`, so the determinant of a design
with `p` coefficients scales roughly as the `p`-th power of a typical weight.
The dispersion search may try values up to `exp(10)`, about 22,000. With 80
or more coefficients the determinant then falls below the smallest double.
With hundreds of samples and large counts it can also exceed the largest one.
The logarithm stays an ordinary number, between about -2,000 and 2,000.

The limit depends on the counts and on the dispersions the search tries, not
only on the number of coefficients. Paired designs reach it first, because
every pair adds a coefficient.

## Default rule

1. Factor the crossproduct with partial pivoting and multiply the pivots, as
   before. If the product and every partial product are normal numbers, take
   its logarithm. Results in this range do not change by a bit.
2. Otherwise sum the logarithms of the absolute pivots. The partial products
   matter because one that passes through the subnormal range loses digits
   even if the final product is normal.
3. The sign comes from the product, which keeps it as a signed infinity or
   zero. A zero pivot, a negative determinant and a NaN are errors that name
   the problem, the dispersion and the gene.

The derivatives use the inverse of the crossproduct, solved pivot by pivot, and
never form the determinant.

## What DESeq2 does

DESeq2 reports no error. Its results equal, to a relative 4e-8 in every
gene-wise dispersion of seven simulated paired designs with 80 to 200 pairs,
those of the same search with the logarithm of the overflowed or underflowed
product in IEEE arithmetic:

- After an underflow the adjustment is plus infinity, so the search accepts
  the point, never leaves it and falls back to the grid. A grid value whose
  determinant underflows also beats every finite one.
- After an overflow the adjustment is minus infinity and the point loses to
  every finite one.

`CoxReidDeterminant::Deseq2`, `--precision deseq2` and R's
`precision = "deseq2"` reproduce this.

## Size of the effect

All designs were simulated with a true dispersion of 0.1. The recorded cases,
median and range of the final dispersions:

| Pairs | Mean count | Genes | Default | DESeq2 1.54.2 |
| ---: | ---: | ---: | --- | --- |
| 60 | 500 | 10 | 0.101 (0.078 to 0.147) | equal to 3e-14 |
| 80 | 500 | 10 | 0.095 (0.081 to 0.122) | within 2e-4 |
| 90 | 5 | 10 | 0.115 (0.080 to 0.209) | within 7e-3 |
| 150 | 500 | 6 | 0.092 (0.078 to 0.114) | 0.132 (0.114 to 300) |

At 80 to 120 pairs the grid fallback moves some gene-wise dispersions by up to
7%, and no gene changed significance in six simulated designs of 100 to 300
genes. At 150 to 300 pairs DESeq2 can return dispersions of 27 to 300, which
hides true changes.

The many gene-wise dispersions at the lower bound of 1e-8 for 90 pairs with a
mean of 5 are unrelated: the default finds the same ones.
