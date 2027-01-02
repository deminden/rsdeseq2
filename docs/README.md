# Documentation

These guides describe the workflows and validation of rsdeseq2 0.14.4.

| Task | Guide |
| --- | --- |
| Run file-based analysis | [CLI](cli.md) |
| Use R fits, results, transforms and shrinkage | [R wrapper](r-wrapper.md) |
| Analyse transcript expression and usage | [Transcripts](transcripts.md) |
| Move an R script from DESeq2 | [Moving from DESeq2](from-deseq2.md) |
| Check supported methods and limits | [Compatibility](compatibility.md), [numerical ownership contract](native-supported-contract.md) |
| Choose fitting precision | [Fitting precision](compatibility.md#fitting-precision) |
| Understand statistical implementation | [Algorithms](algorithms.md), [platform arithmetic](platform_arithmetic.md), [summation rules](summation-rules.md), [DESeq2 quirks](deseq2-quirks.md) |
| Review precision, speed and memory | [Current validation](testing-parity.md#ci-status), [DESeq2 precision measurements](reports/precision-deseq2-1.54.0.md), [benchmark procedure](benchmarks.md) |
| Reproduce data and independent references | [Reproducibility](reproducibility.md) |
| Run tests or review validation | [Testing and parity](testing-parity.md) |
| Find implementation and validation references | [Project overview](current-state.md) |
| Change or package the code | [Development](development.md), [release procedure](release.md), [0.14.4 notes](releases/0.14.4.md) |

`data/` contains the raw evidence used by these guides and active validation
tools. Operational R environment locks live in [`config/r-reference/`](../config/r-reference/).
Reference metadata and measurement source hashes identify the exact environments
and binaries that produced their values.
