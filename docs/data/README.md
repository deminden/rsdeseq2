# Numerical evidence and validation inputs

| What to inspect | File or records |
| --- | --- |
| Frozen eleven-contrast fixture hashes | [DESeq2 1.54.2 input and reference manifest, identical to 1.54.0](gtex_deseq2_1.54.2_reference_sha256.tsv) |
| Measured differences and decision routes | [Compatible report](../reports/precision-deseq2-1.54.0.md) |
| Frozen panel and high-precision solutions | [Panel selection](precision_oracle_panel.tsv), [Frozen extreme genes](precision_oracle_extreme_genes.tsv), [Oracle JSON lines](precision_oracle_1.54.0.jsonl.gz) |
| Reference stage outputs | [DESeq2 1.54.0 capture archive](precision_reference_stages_1.54.0.tar.gz) |
| Error attribution and significance thresholds | [Attribution](precision_1.54.0_attribution.tsv), [Compatible significance](precision_1.54.0_significance.tsv), [Converged significance](precision_1.54.0_converged_covariance_flips.tsv) |
| Time and memory | [Benchmark measurements and procedures](../benchmarks.md) |

The panel captures identify the programs, settings and inputs that
produced each measurement. The independent [R environment locks](../../config/r-reference/)
pin installation inputs. [Reproduction procedure](../reproducibility.md)
