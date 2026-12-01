# Portable special-function sweep for 0.8.0

The sweep treats its arguments as exact binary64 values and uses
400- and 440-digit references. It checks ordered binary64 distances
and records category errors separately. The initial grid includes
3,281 elementary, gamma-family, tail and quantile inputs.
[Specification](../provenance/specs/special_function_accuracy.md)

| Function or case | Before | Current |
| --- | ---: | ---: |
| Normal density, finite arguments with an overflowing square | NaN in ten cases | Correct zero in all ten |
| Lower chi-square quantile at p = 1e-300, df = 64 | 9.11528 | 1.0787240536179753e-8, 11 ULP from the oracle |
| Lower chi-square quantile at p = 1e-300, df = 1000 | 672.983 | 103.2656981758432, correctly rounded |
| All inputs exceeding their ULP target or expected category | 218 | 203 |

Computing the small lower chi-square probability directly removes the
loss from subtracting an upper probability rounded to one. The normal
density checks whether its result rounds to zero before squaring its
argument. Compatible retains all 8,032 Portable golden fields.

The longer trigamma expansion fixed the observed truncation error and
changed 164 Portable golden fields through the dispersion-prior fit.
It requires a fresh eleven-contrast parity comparison. The production
sweep still reports its original trigamma accuracy and overflow errors.

The shared root-centered digamma trial reduced the maximum error of
the positive-only function from 8.76 × 10¹⁸ ULP to 1 ULP on 50 inputs.
It also reversed the order of two nearly equal beta-binomial posterior
tail probabilities, moving four s-values in the fixed apeglm reference
check. That trial was reverted.

Generate and run the reduced audit from the repository root with mpmath
available. Use `--full` on the generator for denser exponent sampling
and more incomplete gamma shapes. The checker returns failure for
every unexplained input above its target. The full audit evaluated
32,349 inputs and recorded 410 open cases, including all 203 from the
reduced grid. Each row records the exact arguments and observed error.
[Open accuracy cases](../data/special_function_accuracy_open.tsv)

```sh
out=results/local/special-function-audit
mkdir -p "$out"
python3 scripts/oracle/special_function_accuracy.py "$out/inputs.tsv"
cargo build --locked --profile local -p rcompat-numeric --example probe_special_functions
RSDESEQ2_NUMERIC_PROFILE=portable target/local/examples/probe_special_functions \
  < "$out/inputs.tsv" > "$out/outputs.tsv"
python3 scripts/validation/check_special_function_accuracy.py \
  "$out/outputs.tsv" "$out/results.tsv"
```
