# Platform arithmetic

The standalone engine and R wrapper use the same Rust arithmetic. Independent
references reflect the original R environment they were recorded in; R is
never a production numerical backend. `r-host` selects the R arithmetic for
the executing host: `r-macos` on macOS and `r-binary64` everywhere else,
which uses binary64 reductions and the system maths library. The portable
profile uses the same Rust maths library on every target.
See the [validation record](testing-parity.md#ci-status) for checked revisions.

## Formula references

Exact formula references (`formula_expression`, `model_matrix`,
`native_formula`, `native_factor`, `numeric_transform`, `formula_fitting` and
the uniform posterior panel) were recorded with R 4.6.2 on macOS arm64. Tests
compare them under the `r-macos` and `portable` profiles. Other hosts have no
recorded reference, and those tests return early there.

Linux uses `r-binary64`, with comparisons at the tolerances of the
reference tests. Formal precision comparisons use Portable.

## Bounded posterior density

The far-tail normal log-density uses one fused multiply-add on every profile.
A one-ulp log-density difference can grow when posterior variance subtracts
close moments, so the rounding is fixed rather than left to the compiler.

## Windows toolchains

The Windows CLI release uses `x86_64-pc-windows-msvc`. The R source
package builds the Rust bridge for `x86_64-pc-windows-gnullvm` with
LLVM-MinGW and the Universal C Runtime. The UCRT build matches both
Portable manifests in x86-64 Windows PE under QEMU.
[Platform validation](testing-parity.md#080-validation) ·
[Rust target documentation](https://doc.rust-lang.org/rustc/platform-support/windows-gnullvm.html)

The legacy GNU/MSVCRT build differs on the Portable manifests. For
`(1 + 2⁻²⁷) × (1 + 2⁻²⁶) + 2⁻⁶⁵`, it returns
`0x3ff0000006000000`. The once-rounded result is
`0x3ff0000006000001`, which the UCRT build returns. Redirecting
fused multiply-add calls to the Rust math library in a diagnostic
GNU build recovered both manifests.

## Windows and Intel macOS CDFs

Ultra-narrow uniform intervals can differ across original R arithmetic schedules.
For one nearly coincident normal-probability case, original Windows R returns
component CDF `0.5`, while original ARM R returns `0.50113895216400917` with the
same mixture weights. A single platform's saved expectation cannot represent
both results at the existing `2e-8` bound.

`generate_uniform_cdf_reference.R` independently evaluates the model using only
base R. It never loads rsdeseq2 or selects expected values from candidate output.
Windows and Intel macOS CI regenerate all 6,500 CDFs under R 4.6.2. Rust validates
every input/value and coverage at the unchanged `2e-8` bound; all other posterior
fields retain their original fixtures. On ARM the independent values match the
frozen original-ashr CDF panel within `1.12e-16`.

```sh
Rscript --vanilla scripts/references/generate_uniform_cdf_reference.R \
  "$PWD/results/uniform-cdf.tsv"
RSDESEQ2_UNIFORM_CDF_REFERENCE="$PWD/results/uniform-cdf.tsv" \
  cargo test --locked -p rsdeseq2 --test integration bounded_posterior::
```

Use an absolute reference path because Cargo executes tests from the crate.
CI saves independently generated inputs, outputs and environment provenance.
