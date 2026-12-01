# Specification for precision comparison metrics

Report differences between each candidate and its named reference. Given
two finite values `a` and `r`, use absolute error `abs(a-r)` and relative
error `abs(a-r)/abs(r)`. A zero reference gives zero relative error for an
exact match and infinity otherwise. The existing assertion tolerances are
independent of these descriptive metrics.

The binary64 ULP distance is the number of representable steps between two
values rounded to binary64. Put the bit patterns in numerical order by
subtracting the unsigned magnitude from the rank of zero for negative
values and adding it for positive values. Both signs of zero share one
rank. Report ULP distance only when both values round to finite binary64.

Compare positive probabilities by the absolute difference of their
base-10 logarithms. Two zeros have gap zero. A zero against a positive
probability has infinite gap. Where the source provides a log probability,
convert it directly to base 10 without exponentiating it in binary64.
Keep missingness and nonfinite counts alongside the numeric summaries.

For each populated metric use the empirical nearest-rank percentiles. The
median and 99th percentile select ranks `ceil(0.50 n)` and `ceil(0.99 n)`
in a one-based ascending sort. Report the maximum and the identity of
the case that attains it. Use decimal arithmetic for absolute and relative
difference when a high-precision reference is supplied.
