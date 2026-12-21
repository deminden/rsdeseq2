# Reproducibility

## Reference environment

Use R 4.6.2, DESeq2 1.54.2, apeglm 1.34.0 and ashr
2.2-63. The [environment lock](../config/r-reference/r-reference-environment-2026-12-21.json)
records compiler/BLAS settings; the [source lock](../config/r-reference/r-reference-sources-2026-12-21.tsv)
pins all 82 non-base R packages by version, URL and SHA-256.

```sh
conda activate deseq2-r462-native
export R_LIBS_USER="$PWD/results/r-reference-library"
python3 scripts/environment/install_r_reference.py --rscript "$CONDA_PREFIX/bin/Rscript"
python3 scripts/environment/install_r_reference.py --check-installed \
  --library "$R_LIBS_USER" --rscript "$CONDA_PREFIX/bin/Rscript"
# macOS arm64: replace the source build of DESeq2 with the pinned binary
python3 scripts/environment/install_reference_binary.py --library "$R_LIBS_USER"
```

The macOS references come from Bioconductor's DESeq2 binary. A source build
of the same version gives the same results except in the last bits of a few
knife-edge genes, where the dispersion line search amplifies round-off. The
full GTEx capture behind `gtex_v8_real_wald` and the hard SE/covariance
fixtures predate that choice: they are kept from a DESeq2 1.54.0 source
build, and the binary differs from them by at most 4 × 10⁻⁸ relative.

DESeq2 1.54.2 gives the same bits as 1.54.0 for every other reference
generator and for the eleven contrast captures; the 1.54.1 and 1.54.2
releases add diagnostics and an `lfcShrink()` option without changing
default results. [Additions spec](provenance/specs/deseq2_1542_additions.md)

Use the selected environment's Rscript explicitly. Installation verifies source
hashes and dependency order without changing the locks. Record compiler, BLAS,
platform and thread settings for measurements on another machine. Fixtures with
an R 4.6.1 generation requirement retain that requirement; do not regenerate
those expectations under another R version and call them equivalent.

## Generate biological and random GTEx contrasts

The committed [Python generator](../scripts/references/generate_gtex_mode_contrasts.py)
uses the full GTEx v8 Kidney Cortex fixture: 56,200 genes and 61 samples.
It produces eleven designs:

- The original blocked condition contrast.
- Male versus female and male age-bin 4 versus 3. The directory
  `sex_female_vs_male` encodes male versus female despite its name.
- Five random splits preserving condition-group sizes within the existing blocks.
- Three unblocked random splits preserving the overall condition-group sizes.

The random seed is `20261014`. Design rows and count columns retain the same
sample order. Full-cohort designs reuse all gene rows; the age comparison selects
male samples. The [R helper](../scripts/references/generate_gtex_mode_contrast_references.R)
independently fits original DESeq2; it never imports candidate results.

Generate into a fresh output directory:

```sh
python3 scripts/references/generate_gtex_mode_contrasts.py \
  --rscript "$CONDA_PREFIX/bin/Rscript" \
  --output-dir results/benchmarks/reproduced-gtex
cargo build --release --locked -p rsdeseq2 --bin rsdeseq2
python3 scripts/benchmarks/benchmark_gtex_native_wald.py --exploration --repeats 1 \
  --rscript "$CONDA_PREFIX/bin/Rscript" \
  --fixture-root results/benchmarks/reproduced-gtex \
  --output-dir results/benchmarks/reproduced-comparison
```

`--counts-only` on the Python generator reproduces inputs/designs without fitting
new R references. Fresh references can differ in their final bits across recorded
environments. Exploration mode reports those differences; it does not silently
replace the accepted frozen reference set.

## Eleven-contrast acceptance

For the current Compatible release, validate the Portable profile with
the eleven DESeq2 1.54.2 reference captures. The reference manifest pins
the result and diagnostic tables together with their count and design
inputs. Use the paired Rust timing runner with the same manifest when
checking performance.
[Current precision report](reports/precision-deseq2-1.54.0.md)
· [Current reference manifest](data/gtex_deseq2_1.54.2_reference_sha256.tsv)

### Compare Compatible with 0.7.0

Export both binaries under Portable with `wald --disable-cooks-cutoff
--disable-independent-filtering`, adding `--min-replicates-for-replace inf`
for 0.9.0 and later. Save `results.tsv` and the
`--fit-diagnostics-output` table `diagnostics.tsv` in a directory
named for each contrast. Use the same frozen inputs for both builds.

```sh
python3 scripts/validation/check_compatible_baseline.py \
  --fixture-root "$fixture" --baseline-root "$baseline" --candidate-root "$native" \
  --output results/checks/compatible.tsv
```

Set `fixture` to the frozen contrast bundle and `baseline` and `native`
to the roots of the two exports. The check verifies the input and reference
hashes, requires matching gene coverage and missingness, and compares each
field's maximum absolute error across all eleven contrasts. The TSV
retains the per-contrast results.

### Capture precision stages

Set `fixture` to the verified eleven-contrast directory. Capture the
standard panel inputs and stage outputs in a fresh directory.

```sh
fixture=results/benchmarks/gtex_mode_contrasts
panel=docs/data/precision_oracle_panel.tsv
native=results/local/precision-portable
mkdir -p "$native"
cargo build --locked --profile local -p rsdeseq2 --example probe_precision_stages
for contrast in "$fixture"/{condition_blocked,male_age4_vs_age3,sex_female_vs_male,random_splits/*_random_rep*}; do
  RSDESEQ2_NUMERIC_PROFILE=portable target/local/examples/probe_precision_stages \
    "$contrast" "$panel" "$native/${contrast##*/}" || exit
done
```

The [precision report](reports/precision-deseq2-1.54.0.md#three-way-panel)
gives the frozen stage archive and comparison command. The reference
probe can capture a different R environment into generated files in
a separate directory. [Reference probe](../scripts/provenance/probe_precision_stages.R)

## Compact and full-gene replay

The sample metadata, fixed dispersions and compact 512-gene panel live under
[`tests/data/gtex_v8_real_wald/`](../crates/rsdeseq2/tests/data/gtex_v8_real_wald/README.md).
To replay all 56,200 genes, restore the count and result tables by SHA-256
from the pinned Git revision. Once restored, the replay runs without R.

```sh
python3 scripts/references/stage_gtex_full_fixture.py --fetch
cargo test --locked -p rsdeseq2 --test integration gtex_real_wald_parity::
cargo test --locked -p rsdeseq2 --test integration gtex_real_wald_parity::full_gtex_wald \
  -- --ignored --nocapture
```

The fixture README records the source data, independent R generation version,
selection policy and regeneration commands.

The 3,745-gene kidney-cortex panel exercises the full Wald pipeline with
estimated size factors and dispersions, Cook's replacement, and default
independent filtering. It compares labeled results, size factors and the
replacement flags to `DESeq()` and `results()` from DESeq2 1.54.2.

```sh
RSDESEQ2_NUMERIC_PROFILE=portable cargo test --locked -p rsdeseq2 --test integration gtex_end_to_end::
RSDESEQ2_NUMERIC_PROFILE=r-host cargo test --locked -p rsdeseq2 --test integration gtex_end_to_end::
```

The independent Pasilla holdout uses separately downloadable counts and a
design, with Wald and LRT references generated by DESeq2 1.54.2.
Reproduce its checks with
`scripts/validation/check_pasilla_holdout.py` and its [fixture guide](../crates/rsdeseq2/tests/data/pasilla_holdout/README.md).

## Independent stage references

The DESeq2 entry script and its modules live together under
`scripts/references/` and `scripts/references/deseq2/`. Use fresh explicit output
paths to avoid replacing committed expectations:

```sh
Rscript --vanilla scripts/references/generate_deseq2_references.R \
  --output-dir results/reproduced-deseq2-reference \
  --parity-output-dir results/reproduced-deseq2-parity
```

The panels cover normalization/base metadata, supplied-dispersion weighted and
unweighted GLMs, beta priors, dispersion means/trends/MAP, Wald/LRT results,
fitted means/hats and Cook's replacement. Supplied-dispersion references isolate
GLM behavior; they do not establish accuracy for dispersion estimation by themselves.

Committed references are required: absent, empty or malformed files fail tests.
Reference generation is a reviewed maintenance task. Preserve original R/package
versions and platform metadata; never derive expected values from the candidate.
Additional formula, likelihood, posterior, mathematical truth and optimizer
reference generators are grouped in `scripts/references/`.

## Platform references and records

[Platform arithmetic](platform_arithmetic.md) describes the numeric profiles,
where exact formula references apply and the independent Windows/Intel-macOS
CDFs.
The [testing guide](testing-parity.md) lists actual interface and safety checks.

For every new observation, record source commit, executable/package hashes,
R/DESeq2/ashr/apeglm/compiler versions, platform/BLAS, thread counts, input hashes,
settings, raw timings/RSS and result hashes. Keep normalization, gene/trend/MAP
dispersions, coefficients/SEs, Cook's and filtering intermediates so drift can be
localized before examining final p-values.
