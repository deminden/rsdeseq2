# Covariates in raw units

How the units of a covariate change a `compatible` fit, why rsdeseq2 warns
above a condition number of 40, and what scaling inside the fit would change.

## Data

2,239 genes of 683 GTEx thyroid samples, fitted with 15 coefficients: an
intercept, eleven indicator columns, RNA integrity number (`c12`), ischemic time
in minutes (`c13`) and sex (`label`), which is tested. In raw units the condition
number of the design is 11,263; with `c12` and `c13` centred and scaled it is
20. The two designs span the same space, so the test of `label` is the same
problem.

The 45 genes in `crates/rsdeseq2/tests/data/covariate_scaling/` come from this
set and reproduce every effect below.

## Raw against scaled

Genes whose Wald statistic moves by more than 1:

| Comparison | Genes | Largest change |
| --- | ---: | ---: |
| `converged`, raw against scaled | 0 | 0.01 |
| `compatible`, raw against scaled | 189 | 20 |
| `compatible` against `converged`, raw | 187 | 20 |
| `compatible` against `converged`, scaled | 5 | 12.8 |
| `compatible` against DESeq2 1.54.2, raw | 0 | 0.00007 |
| `compatible` against DESeq2 1.54.2, scaled | 0 | 0.006 |

rsdeseq2 reproduces DESeq2 on both designs, including DESeq2's failures: the
same 203 genes on the raw design leave the main coefficient loop unfinished in
both programs. An earlier comparison found 29 genes that differed on the raw
design. Its reference was DESeq2 1.46.0, and versions 1.46.0 and 1.54.2 differ from
each other on those 29 genes, by up to 66 in the statistic.

## Threshold

The covariates were centred, then multiplied or shifted, and each design was
fitted with `compatible` and compared with `converged`.

| Condition number | Genes off by more than 1 | Genes not converged |
| ---: | ---: | ---: |
| 20 | 5 | 2 |
| 32 | 5 | 3 |
| 36 | 10 | 83 |
| 47 | 13 | 81 |
| 53 | 17 | 75 |
| 78 | 102 | 146 |
| 100 | 116 | 139 |
| 156 | 156 | 169 |
| 494 | 158 | 171 |
| 11,263 (raw) | 187 | 203 |

Damage starts between 32 and 53 and is nearly complete by 100. The condition
number alone is not enough, because factors raise it too: a design of 40 pairs
has 47 and one of 150 pairs has 173, and no change of units helps there. So
rsdeseq2 warns when the condition number exceeds 40 and centring and scaling the
numeric columns at least halves it. A column is numeric when it has more than
two distinct values. Below the limit, the separate warning about genes that did
not converge still covers designs such as the one at 36.

Typical covariates in raw units, in an otherwise simple design: RNA integrity
number about 45, age in years about 180, calendar year above 1,000,000.

Dividing by the standard deviation without centring is not enough: the condition
number stays at 158 and 176 genes are still off.

## Scaling inside the fit

`compatible` could centre and scale the numeric columns itself, fit, and
transform the coefficients back.

- It would act only where the warning now fires. All other designs would keep
  their results bit for bit.
- Where it acts, results would equal those of the scaled design: 5 genes off
  instead of 187 here.
- It would then differ from DESeq2 on the raw design, in 189 genes here. In
  those genes DESeq2's result is the wrong one.
- A beta prior depends on the units of the coefficient, so such fits would have
  to be excluded. The default ridge penalty (0.000001) also depends on the
  units, but is too small to matter.

0.11.0 warns and does not scale. `--precision converged` gives the right answer
on the raw design today.

## Genes at the lower dispersion bound

On the scaled design, seven genes end with the smallest dispersion allowed,
1e-8, although their own estimates are between 0.08 and 0.14. Their trend values
are between 2 and 4, over ten times higher, so the final search starts from the
trend. With 683 samples its first step passes the lower bound, and it stops
there. DESeq2 1.54.2 does the same for all seven.

Standard errors are then too small. For ENSG00000232671 the adjusted p-value is
0.0101, against 0.12 with `converged`; for ENSG00000201302 the statistic is 4.40
against 2.72.

rsdeseq2 now counts genes whose final dispersion is more than ten times below
both their own estimate and the trend. A final estimate lies between those two,
so such a value marks a failed search. The rule finds:

- all 7 genes here, and none with `converged`;
- 35 of the 36 genes at the bound in a TCGA lung data set (26,074 genes, 998
  samples);
- none on the raw design or in the full GTEx table (24,682 genes).

## The remaining differences on the scaled design

Five genes still move by more than 1 between `compatible` and `converged`.
Three have a bounded dispersion, as above. The other two, ENSG00000288049 and
ENSG00000289707, are almost absent in one sex: the first has 63 reads in 224
samples there, a mean of 0.28. DESeq2 raises fitted means below 0.5 to 0.5
while it fits. That understates both the fold change and its standard error:
the statistic is -60.1, against -47.3 with `converged`. Both results are
overwhelming evidence, but the difference is real for genes this rare in one
group.
