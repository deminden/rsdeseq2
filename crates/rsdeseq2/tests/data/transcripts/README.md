# Transcript quantification fixture

Simulated reads of 292 transcripts in 124 genes, six samples in two groups. In
16 genes two or more transcripts exchange their shares; `truth.tsv` lists them. The
files were made with:

```sh
python3 scripts/references/simulate_transcriptome.py sim
KALLISTORS=kallistors scripts/references/quantify_transcriptome.sh sim quant 20
Rscript scripts/references/generate_transcript_reference.R crates/rsdeseq2/tests/data/transcripts
```

| Directory | Program | Samples | Resamples |
| --- | --- | ---: | --- |
| `kallisto` | kallisto 0.52.0 | 2 | 20 bootstraps |
| `kallistors` | kallistors 0.9.0 | 2 | 20 bootstraps |
| `kallistors_0.11` | kallistors 0.11.1 | 2 | 20 bootstraps, drawn and started differently than in 0.9.0 |
| `kallistors_matrix` | kallistors 0.11.1 with `--bootstrap-matrix` | 2 | The same 20 bootstraps in one matrix |
| `salmon_bootstrap` | Salmon 2.14.0 | 2 | 20 bootstraps |
| `salmon_gibbs` | Salmon 2.14.0 | 6 | 20 Gibbs samples |
| `rsem` | RSEM 1.3.1 | 2 | mean and deviation of 200 Gibbs samples |

The two directories of kallistors 0.11.1 were added later, from the same reads with `-b 20 --seed 42 -t 1`.
Files that no reader uses, such as logs, were left out. `reference/` holds the results of edgeR and DESeq2;
`reference/versions.txt` names their versions.
