# Transcript-level analysis

rsdeseq2 tests differential transcript expression (does a transcript change?) and
differential transcript usage (do the transcripts of a gene change differently?).

Transcript counts are estimates. Reads that match several transcripts are
assigned by a model, which adds variance that DESeq2's model does not know
about. Bootstrap or Gibbs samples measure it. Following Baldoni et al. (2024),
rsdeseq2 estimates one overdispersion per transcript from them, divides the counts by
it, and analyses the rounded result like gene counts. edgeR's `catchSalmon()`
and `catchKallisto()` report the same overdispersions.

## Command line

Quantify each sample with resamples: `kallisto quant -b 50`, `salmon quant
--numGibbsSamples 50`, or `rsem-calculate-expression --calc-pme`. About 200
resamples over all samples together are enough.

```sh
rsdeseq2 transcripts --salmon quant/s1 quant/s2 quant/s3 quant/s4 quant/s5 quant/s6 \
  --counts-output counts.tsv --normalization-factors-output factors.tsv \
  --overdispersion-output overdispersion.tsv

# Differential transcript expression
rsdeseq2 wald --counts counts.tsv --normalization-factors factors.tsv \
  --design design.tsv --coefficient-name treated --output expression.tsv

# Differential transcript usage
rsdeseq2 usage --counts counts.tsv --normalization-factors factors.tsv \
  --design design.tsv --coefficient-name treated --tx2gene tx2gene.tsv \
  --transcript-output usage_transcripts.tsv --gene-output usage_genes.tsv
```

- `--kallisto` takes output directories of kallisto or kallistors, with `abundance.h5` or
  with the text files of `--plaintext`. The smaller `abundance.h5` that kallistors writes with
  `--bootstrap-matrix` works too. Class files (`classes.kec`) have no abundances yet: run
  `kallistors quant --from-classes` first. `--rsem` takes `isoforms.results` files; give the number of Gibbs
  samples with `--rsem-gibbs-samples` if it was not RSEM's default of 1,000.
- The factors correct for effective transcript length and library size. Every
  command that takes `--normalization-factors` accepts them.
- `tx2gene.tsv` has a header, transcripts in its first and genes in its second
  column. With GENCODE FASTA names it is not needed: `transcripts` shortens the names and
  writes the table with `--tx2gene-output`.
- `--level gene` sums counts and resamples to genes and estimates the
  overdispersion of the sums. RSEM output does not allow this.
- Samples without resamples are left out of the overdispersion. If none has any, the command stops.

Remove transcripts with hardly any reads before testing. They cannot reach
significance and add to the multiple-testing burden of the usage tests, which have no
independent filtering.

## R

```r
txi <- tximport::tximport(files, type = "salmon", txOut = TRUE, dropInfReps = FALSE)
dds <- DESeqDataSetFromTranscriptsRust(txi, samples, ~ condition)
mcols(dds)$gene <- tx2gene$gene[match(rownames(dds), tx2gene$transcript)]

dds <- DESeq(dds)
results(dds)                                  # expression
usage <- differentialUsageRust(dds, "gene")   # usage
usage$genes
usage$transcripts
```

tximport does not find the bootstrap samples in files of `kallistors quant --bootstrap-matrix`. Use the
command line for them, or quantify without that option.

Without DESeq2, `rtaOverdispersionRust()`, `dividedCountsRust()` and
`lengthFactorsRust()` do the same steps on matrices.

## Reading the usage tables

Start from the gene table. `pvalue` tests whether all transcripts of the gene share one
fold change; `simesPvalue` and `bonferroniPvalue` combine the transcript tests and can be more
sensitive when a single transcript changes.

In the transcript table, `log2FoldChange` is a transcript's fold change minus the shared
fold change of the gene's other transcripts. If two transcripts switch, the rest can
differ from these others too, so read transcript tests within genes that pass the gene test.

`method` is `exact`, `approximate` for genes with more than `--exact-limit` transcripts, or `pair`
for genes with two, where both transcript tests equal the gene test. `status` says why a row was not
tested: `noGene`, `notFitted` (no counts or no dispersion), `singleTranscript` or `notConverged`.

## Differences from edgeR

| | rsdeseq2 | edgeR 5.0.1 |
| --- | --- | --- |
| Overdispersion | Equal | |
| Divided counts | Rounded to integers | Not rounded |
| Dispersions | DESeq2's shrunken dispersions | Quasi-likelihood dispersions |
| Expression test | DESeq2's Wald or likelihood-ratio test | Quasi-F test |
| Usage test | Likelihood ratio, chi-square distribution | The same models, quasi-F distribution |
| Bonferroni factor for `n` transcripts | `n`, or 1 for a pair | `n - 1` |
| Bootstrap and Gibbs samples together | Error | Accepted |
| Default gene length | Abundance-weighted, as `gene.length = "tximport"` | `"moderate"` |

P-values therefore differ. In simulations both hold their error rates; with three samples per group rsdeseq2 is
slightly more conservative. [Comparison](reports/transcripts-0.14.0.md)

The usage test has no outlier masking or replacement. If `DESeq()` replaced outlier counts, the R
function refits the original counts first; the command always uses them. Check a
surprising gene for a single extreme sample.

## References

- Baldoni PL, Chen Y, Hediyeh-zadeh S, et al. (2024). Nucleic Acids Research 52(3), e13.
  <https://doi.org/10.1093/nar/gkad1167>
- Baldoni PL, Chen L, Smyth GK (2024). NAR Genomics and Bioinformatics 6(4), lqae151.
  <https://doi.org/10.1093/nargab/lqae151>
- Baldoni PL, Chen L, Li M, Chen Y, Smyth GK (2025). Nucleic Acids Research 53(22),
  gkaf1305. <https://doi.org/10.1093/nar/gkaf1305>
- Soneson C, Love MI, Robinson MD (2015). F1000Research 4, 1521.
  <https://doi.org/10.12688/f1000research.7563.2>

[Overdispersion and lengths](provenance/specs/transcript_quantification.md)
· [Usage tests](provenance/specs/transcript_usage.md)
