# rnaseq-flow Output Guide

How to find and interpret every file the pipeline produces. All paths are
relative to `--outdir` (default `results/`).

See [README.md](README.md) for an overview and [USAGE.md](USAGE.md) for run
instructions. [rnaseq-flow_Example_Analysis.md](rnaseq-flow_Example_Analysis.md)
takes a real public dataset through to these outputs, if you would rather read
them with a worked result in front of you, and
[rnaseq-flow_User_Guide.docx](rnaseq-flow_User_Guide.docx) carries this guide
and the run instructions together as one formatted Word document.

When you come to write the results up,
[CITATIONS.md](CITATIONS.md) has the publication to cite for every tool and a
methods paragraph to adapt; the exact versions your run used are in
`pipeline_info/software_versions_mqc.yml` (§17).

---

## Output directory layout

```
results/
├── fastqc/             Raw-read QC (FastQC)
├── fastp/              Trimmed reads + trimming reports
├── umitools/           UMI extraction and deduplication logs, deduplicated BAM (--umi)
├── sortmerna/          How much of each library was rRNA (--remove_rrna)
├── star/   | hisat2/   Aligned BAMs, indices, alignment logs
├── salmon/ | kallisto/ Transcript-level quantification
├── dupradar/           Is the duplication PCR or high expression? (genome aligners)
│   └── reproduce/      Scripts and the per-gene matrix that redraw the figures (§18)
├── rseqc/              Strandedness, read distribution, gene-body coverage
├── bam_to_bigwig/      CPM-normalised coverage tracks (.bw)
├── featurecounts/      Per-sample gene count tables (STAR/HISAT2)
├── featurecounts_exon/ Per-exon count tables for diffSplice (STAR/HISAT2)
├── tximport/           Salmon/Kallisto counts summarised to gene level
├── deseq2_output/      Differential expression (DESeq2)
│   └── reproduce/      Scripts, data and objects that redraw every figure (§18)
├── edger_output/       Differential expression (edgeR)
│   └── reproduce/
├── gsea_output/        Gene-set enrichment (fgsea)
│   └── reproduce/
├── gprofiler_output/   GO / pathway over-representation (gprofiler2)
│   └── reproduce/
├── rmats_output/       Alternative splicing events, one subdirectory per contrast
├── star_fusion/        Gene-fusion predictions
├── isoform_switch_output/  Isoform switching, one subdirectory per contrast
│   └── reproduce/
├── dtu_output/         Differential transcript usage (DEXSeq)
│   └── reproduce/
├── diffsplice_output/  Differential splicing (edgeR diffSpliceDGE)
│   └── reproduce/
├── multiqc/            Aggregated MultiQC report (rnaseq-flow_multiqc_report.html)
├── quarto_report/      Interactive Quarto analysis report
├── pipeline_info/      Run manifest, software versions, run summary, Nextflow trace
├── .crate/             The pipeline as it ran: main.nf, nextflow.config,
│                       README.md, nextflow_schema.json. Hidden, and part
│                       of the RO-Crate rather than a result
└── ro-crate-metadata.json   The RO-Crate (§17), unless --ro_crate false
```

Which directories appear depends on the aligner and options you chose. The two
helper modes write none of them: `--build_indices` writes index directories
(§19), and `--download_refs` writes a reference set beside its
`reference_metadata.json`
([USAGE.md §2](USAGE.md#2-mode-1-download-references)).

`.crate/` and `ro-crate-metadata.json` exist because a Workflow Run RO-Crate
is meant to be self-contained.
[Workflow RO-Crate 1.0](https://about.workflowhub.eu/Workflow-RO-Crate/1.0/)
says "The _Crate_ MUST contain a data entity of type `["File",
"SoftwareSourceCode", "ComputationalWorkflow"]` as the _Main Workflow_", which
is `.crate/main.nf`, the crate's `mainEntity`. Deleting it leaves the crate
pointing at a file that is not there.

nf-prov drops those four at the top of `--outdir`; the pipeline moves them into
`.crate/` afterwards, which the profile allows because a subfolder is still
inside the crate. The folder is hidden because it is crate machinery rather
than a result, and being hidden costs nothing: `cp -r`, `rsync` and `tar` all
carry it, and `ro-crate-metadata.json` at the root is the entry point. `ro-crate-metadata.json` cannot join them: RO-Crate 1.1
requires that exact name at the crate root, and the root has to stay `--outdir`
or every result file would fall outside the crate.

Your **input files are not copied in**. nf-prov copies every file-valued
parameter into the crate by default, which would duplicate the GTF, the GMT and
the samplesheet into every results directory, tens of megabytes for a human
reference. No specification asks for that: RO-Crate 1.1 allows a data entity to
be an external reference, and the Workflow Run Crate profile requires nothing
about inputs being present. So the pipeline rewrites those entities to absolute
`file:` references, exactly as nf-prov already does for directory-valued inputs
such as the aligner index, and removes the copies. The console says how much
was reclaimed.

> **Count-matrix runs (`--counts`).** Starting from a pre-computed count matrix
> skips read QC, alignment and quantification, so those directories
> (`fastqc/`, `fastp/`, `umitools/`, `sortmerna/`, `dupradar/`,
> `star/`|`hisat2/`|`salmon/`|`kallisto/`, `rseqc/`,
> `bam_to_bigwig/`, `featurecounts/`, `tximport/`) and the MultiQC report are
> **not** produced. You get the differential-expression outputs onward
> (`deseq2_output/`, `edger_output/`, and any enrichment), plus a Quarto report
> whose QC section is omitted. See [USAGE.md §4.8](USAGE.md#48-starting-from-a-count-matrix---counts).

---

## Recommended reading order

1. **`quarto_report/analysis_report.html`, Run overview**: what was run, on
   what, against which reference and baseline. Read this first if the results
   directory is not your own.
2. **`multiqc/rnaseq-flow_multiqc_report.html`**: one page for whole-run QC.
3. **Alignment logs**: confirm mapping rates are acceptable.
4. **`rseqc/`**: confirm strandedness and library quality.
5. **`deseq2_output/pca_plot.svg`**: do samples group by condition?
6. **DE tables**: the differentially expressed genes.
7. **Enrichment / splicing / fusions**: biological interpretation.

---

## 1. Read QC: `fastqc/`, `fastp/`, and with `--umi` / `--remove_rrna`, `umitools/` and `sortmerna/`

**`fastqc/`**: `*_fastqc.html` per sample. Check per-base quality (should stay
in the green), adapter content, and duplication. Raw RNA-seq normally shows
some duplication and a biased first ~12 bp. That is expected.

**`fastp/`**: trimmed FASTQ files plus `*.fastp.html` / `*.fastp.json`. The
report shows reads before/after filtering and adapter removal. A large drop in
read count means aggressive filtering: inspect the input quality.

**`umitools/`**, only with `--umi`:

| File | Description |
|---|---|
| `*.umi_extract.log` | `umi_tools extract`: reads in, reads output, and reads dropped for a UMI that failed the pattern |
| `*.dedup.log` | `umi_tools dedup`: input reads, output reads, and the duplicate rate per position. Genome aligners only |
| `*.dedup.bam`, `*.dedup.bam.bai` | The deduplicated alignments. This is the BAM every later step reads: RSeQC, the coverage tracks, rMATS and featureCounts all take it rather than the aligner's own BAM |

The extracted and deduplicated FASTQ files are not published. `fastp/` already
holds a full set of trimmed reads, and a second copy of every read file would
roughly double a run's FASTQ storage for an intermediate that is reproducible
from the fastp output and the pattern, which `pipeline_info/run_manifest.json`
records under `analysis.read_processing`.

On `--aligner salmon` or `kallisto` you get `*.umi_extract.log` and nothing
else: deduplication needs a coordinate-sorted BAM and neither produces one, so
the UMI reaches the read name and is then unused. The run says so on the
console, in the Quarto report's run overview, and in the manifest as
`dedup_applied: false`.

**`sortmerna/`**, only with `--remove_rrna`: `*.sortmerna.log` per sample, with
the percentage of reads that matched the rRNA reference. A poly(A) library
usually comes in under 1%, a successful rRNA-depletion kit at a few percent, and
a total-RNA library without depletion at anything from 20% upward. Only the
non-rRNA reads go to the aligner, so this percentage is the share of the library
that the rest of the results do not see. The filtered FASTQ files are not
published, for the same reason as above.

> All QC metrics are also aggregated in `multiqc/`, which is usually easier to compare
> across samples there.

---

## 2. Alignment: `star/` or `hisat2/`

| File | Description |
|---|---|
| `*.Aligned.sortedByCoord.out.bam` / `*.bam` | Coordinate-sorted alignments |
| `*.bai` | BAM index (for IGV and downstream tools) |
| `*.Log.final.out` (STAR) | Alignment summary statistics |
| `*.hisat2.summary.log` (HISAT2) | Alignment summary statistics |
| `*.ReadsPerGene.out.tab` (STAR) | STAR's own gene counts (not used downstream) |

With `--umi` this directory still holds the aligner's own BAM, before
deduplication. The one everything downstream reads is `umitools/*.dedup.bam`
(§1).

### Duplication: `dupradar/`

Runs by default on this route when `--gtf` is given, and `--skip_dupradar`
turns it off. Not produced by Salmon or kallisto, which make no BAM to measure.

| File | Description |
|---|---|
| `*_duprate_exp_dens.{png,svg}` | The main plot: every gene's duplication rate against its expression. Read the left-hand side, where expression is low |
| `*_duprate_exp_boxplot.{png,svg}` | The same data in 20 expression bins of 5% each, which is easier to compare across samples |
| `*_expression_hist.{png,svg}` | How expression is distributed, so you can see how much of the fit rests on how many genes |
| `*_dup_intercept.csv` | `sample,intercept,slope`: the two fitted numbers, unrounded. The density plot prints them to two decimals, so a clean library reads `Int: 0` there. `intercept` is the odds of a read being a duplicate at 1 read per kilobase, so a value `x` is a rate of `x / (1 + x)`: 0.05 is about 5%, 1 is one half. `slope` is how many times those odds multiply for each tenfold rise in expression |
| `*.markdup.metrics.txt` | Picard's global duplication rate per sample, which MultiQC also shows |
| `reproduce/` | The per-gene matrix and three scripts that redraw any of the figures (§18) |

**What the plot means.** A highly expressed gene produces reads at the same
coordinates for honest reasons, so a single duplication percentage cannot tell
a PCR problem from a deep library. dupRadar plots the two against each other:
duplication rising at the right of the plot, where expression is high, is
expected. Duplication that is already high at the left, where expression is
low, is the artefact signature, and that is what the intercept measures.

**Nothing here removes reads.** Picard marks duplicates with the 0x400 flag
purely so dupRadar can count them, and the marked BAM is used by dupRadar and
nothing else. featureCounts, rMATS, RSeQC and the coverage tracks all read the
aligner's own alignments, and there is no option to drop duplicate reads from a
count. Parekh et al. found that removing them computationally can worsen the
power and false discovery rate of differential expression, because most
positional duplicates in RNA-seq are not PCR artefacts
([10.1038/srep25533](https://doi.org/10.1038/srep25533)).

With `--umi`, this measures the BAM from **before** deduplication. Measuring
after it would return near zero by construction, since umi_tools has already
collapsed the duplicates. Reading the intercept here against the UMI-aware
count in `umitools/<sample>.dedup.log` is what says whether the UMIs earned
their place in the library prep.

**When to act on it.** dupRadar sets no cutoff. The analysis report compares
each sample with the two ENCODE libraries that ship with it, a good one at 0.04
and a failed one at 0.49 (§16). Deep sequencing does not explain a high value.
It raises the overall duplication rate, but at 1 read per kilobase two reads
rarely share a position by chance: simulated libraries with no PCR duplicates
stayed at 0.0004 or below from 1 million to 200 million reads. Depth does change
how many of a library's PCR duplicates get sequenced, so compare samples of
similar depth, and treat an outlier as a library to drop, re-prep or re-sequence
rather than a file to filter. The console summary prints the range and names the
highest sample at the end of every run.

**Reading the STAR `Log.final.out`**: the key line is *Uniquely mapped reads
%*:

| Uniquely mapped % | Interpretation |
|---|---|
| > 85% | Excellent |
| 70–85% | Acceptable |
| < 70% | Investigate: contamination, wrong genome, or poor quality |

Also watch *% of reads mapped to multiple loci* (high values suggest rRNA or
repetitive contamination) and *% of reads unmapped: too short* (often adapter
or quality problems).

---

## 3. Transcript quantification: `salmon/`, `kallisto/`

One sub-directory per sample.

**Salmon**: `<sample>/quant.sf`, columns:

| Column | Meaning |
|---|---|
| `Name` | Transcript ID |
| `Length` / `EffectiveLength` | Transcript length / length corrected for fragment bias |
| `TPM` | Transcripts Per Million: normalised abundance, comparable across samples |
| `NumReads` | Estimated reads assigned to the transcript |

**Kallisto**: `<sample>/abundance.tsv` with `target_id`, `length`,
`eff_length`, `est_counts`, `tpm`.

Use `TPM` to compare expression directly. The estimated counts
(`NumReads`/`est_counts`) are summarised to gene level by the pipeline's
tximport step (see §6) and fed straight into DESeq2/edgeR.

---

## 4. Alignment QC: `rseqc/`

| File | What it tells you |
|---|---|
| `*.infer_experiment.txt` | **Library strandedness**, measured empirically |
| `*.strandedness.txt` | The one-word verdict (`forward`/`reverse`/`unstranded`) derived from the above |
| `*.read_distribution.txt` | Fraction of reads in CDS / UTR / intron / intergenic |
| `*.geneBodyCoverage.txt` + `.curves.pdf` | 5'–3' coverage evenness, from a fixed 5,000 transcripts when the annotation has more than 10,000 |

The curve is the only file here that uses a subset. On human Ensembl 116 the
script would take 11 hours or more over all 646,577 transcripts for one library
of 30 million pairs, so the pipeline takes one transcript from each
protein-coding gene and keeps 5,000 of them. Every sample uses the same 5,000, so curves can be compared with each
other, but not closely with one drawn from a full annotation.

**`infer_experiment.txt`** reports two fractions. Roughly:

- Both near **0.5** → `unstranded`
- `"++,--"` fraction near **1.0** → `forward`
- `"+-,-+"` fraction near **1.0** → `reverse`

**Automatic feedback.** With `--strandedness auto` (the default), this
inference is not just reported: `*.strandedness.txt` records the per-sample
verdict and it is fed directly into that sample's featureCounts run, so the
correct `-s` flag is used without you having to know the library type. Setting
`--strandedness` explicitly overrides the inference; if you do, check it
against `*.strandedness.txt`, since a wrong strand setting roughly halves your
gene counts.

**`read_distribution.txt`**: most tags should fall in exonic regions (CDS +
UTRs). A high intronic/intergenic fraction suggests DNA contamination or
incomplete annotation.

**Gene-body coverage**: should be a flat plateau. A strong 3' skew indicates
RNA degradation; a 5' skew can indicate library-prep bias.

---

## 5. Coverage tracks: `bam_to_bigwig/`

`<sample>.bw`: CPM-normalised coverage in BigWig format. Load into IGV or the
UCSC Genome Browser to inspect coverage at specific loci. CPM normalisation
makes tracks comparable across samples of different depth.

---

## 6. Gene counts: `featurecounts/` and `tximport/`

Gene-level counts are the input to DESeq2 and edgeR. How they are produced
depends on the aligner.

**`featurecounts/` (STAR / HISAT2).** `<sample>.featureCounts.txt` holds
gene-level counts: columns `Geneid`, `Chr`, `Start`, `End`, `Strand`,
`Length`, and a final column of raw read counts.
`<sample>.featureCounts.txt.summary` breaks down assigned vs unassigned reads
(and *why* reads were unassigned).

**`tximport/` (Salmon / Kallisto).** `tximport_gene_counts.csv` is the
gene-by-sample count matrix obtained by summarising transcript-level
quantification to gene level (genes × samples). `txi.rds` is the full tximport
object (counts, abundances and a transcript-length matrix), which DESeq2
imports with `DESeqDataSetFromTximport` and edgeR imports as a length offset,
giving more accurate normalisation than counts alone.

Either way these counts are **not** normalised for library size: do not
compare them directly between samples; that is what DESeq2/edgeR do.

---

## 7. Differential expression: `deseq2_output/`

DESeq2 and edgeR (§8) both run, **in parallel**, on the *same* gene counts
(featureCounts for STAR/HISAT2, tximport for Salmon/Kallisto) as two independent
callers: neither is downstream of the other. This section covers DESeq2.

One results CSV per pairwise contrast, named
`deseq2_results_<A>_vs_<B>.csv`, where B is the baseline
([USAGE.md §4.5](USAGE.md#45-which-condition-results-are-measured-against---reference_level))
and the fold change is A relative to B.

| Column | Meaning |
|---|---|
| `gene_id` | The stable gene identifier from the GTF. Symbols are neither unique nor stable across annotation releases, so join on this |
| `gene_name` | Gene symbol, parsed from the GTF |
| `gene_biotype` | Gene biotype (e.g. protein_coding, lncRNA) |
| `baseMean` | Mean normalised count across all samples |
| `log2FoldChange` | Effect size, log2(A / B), **apeglm-shrunken** (see note) |
| `log2FoldChange_MLE` | The unshrunken maximum-likelihood fold change, kept beside the shrunken one so the size of the shrinkage can be seen rather than inferred |
| `lfcSE` | Posterior SD of the shrunken log2 fold change (apeglm) |
| `stat` | Wald test statistic (from the unshrunken fit) |
| `pvalue` | Raw p-value |
| `padj` | **Benjamini–Hochberg adjusted p-value (FDR)**: use this |

**LFC shrinkage.** The `log2FoldChange` is shrunk with the apeglm estimator
(DESeq2 `lfcShrink`): low-count, high-variance genes are pulled toward zero,
giving more reliable effect sizes and cleaner MA / volcano plots. Shrinkage
changes only the effect-size estimate: the `stat`, `pvalue` and `padj` come
from the unshrunken Wald test, so significance calling is unaffected.

**Calling a gene significant**: `padj < 0.05` and `|log2FoldChange| > 1` (a
2-fold change), which are the `--padj_cutoff` and `--lfc_cutoff` defaults.
Change either and the volcano figures, the shrinkage diagnostic, the gene lists
sent to gProfiler and the report all move together; the run records the pair it
used in `pipeline_info/run_manifest.json` under `analysis`, so a results
directory states its own rule. `padj` may be `NA` when DESeq2 filters a gene
for low counts or flags it as an outlier. That is normal.

`--lfc_cutoff` is applied to the apeglm-shrunken `log2FoldChange`, not to
`log2FoldChange_MLE`. Shrinkage pulls estimates toward zero, so a cutoff of 1
on the shrunken value removes more genes than the same cutoff on the raw Wald
estimate, and the ones it removes are those whose apparent effect was poorly
supported by the data. Both columns are in every results CSV if you want to
threshold the other way.

Plots. Every figure is written twice, as `.svg` and as a 300 dpi `.png`: the
vector copy for publication and figure assembly, the raster for slides and
email. Each can be redrawn and adapted from `reproduce/` (§18).

| File | Use |
|---|---|
| `pca_plot` | Sample clustering: replicates of a condition should group together; if not, suspect batch effects or mislabelling |
| `maplot_<A>_vs_<B>` | Fold change vs mean expression; significant genes highlighted. The y axis is taken from the contrast's own fold changes, never narrower than ±2, so nothing is clipped onto the boundary. Two contrasts in one run can therefore carry different y axes: read the numbers, not the shape, when comparing them |
| `volcano_<A>_vs_<B>` | Volcano plot: log2 fold change vs −log10 p-value; genes past `--padj_cutoff` and `--lfc_cutoff` are coloured (up red, down blue), with the cutoffs drawn as dashed lines |
| `shrinkage_ma_<A>_vs_<B>` | The same contrast before and after apeglm, so you can see how far shrinkage moved the fold changes rather than take it on faith |
| `heatmap_top_var` | The 20 most variable genes across samples, variance-stabilised |

---

## 8. Differential expression: `edger_output/`

edgeR runs in parallel with DESeq2 on the same gene-count input: neither is
downstream of the other. It is an independent cross-check; its results are
**not** consumed by any later step (GSEA and gProfiler use the DESeq2 results
only). Results CSVs are `edger_results_<A>_vs_<B>.csv`.

| Column | Meaning |
|---|---|
| `gene_id` | The stable gene identifier from the GTF |
| `gene_name` | Gene symbol, parsed from the GTF |
| `gene_biotype` | Gene biotype (e.g. protein_coding, lncRNA) |
| `logFC` | log2 fold change |
| `logCPM` | Average log2 counts per million |
| `F` | Quasi-likelihood F-test statistic |
| `PValue` | Raw p-value |
| `FDR` | **Adjusted p-value**: use this |

`mds_plot` is edgeR's sample-similarity plot (analogous to the PCA);
`smear_<A>_vs_<B>` plots logFC vs logCPM with significant genes marked;
`volcano_<A>_vs_<B>` plots logFC vs −log10 p-value, colouring genes past
`--padj_cutoff` and `--lfc_cutoff` (up red, down blue). The same pair applies
here as to DESeq2, though edgeR's `logFC` is not shrunk the way apeglm shrinks
DESeq2's, so the effect-size cutoff bites a little less hard. Each is written as `.svg`
and `.png`, and each can be redrawn from `reproduce/` (§18).

> Genes called significant by **both** DESeq2 and edgeR are the most robust
> hits. Modest disagreement near the significance threshold is expected.

The two also test different gene sets, which is worth knowing before reading
their counts side by side. DESeq2 keeps genes with `rowSums(counts) >= 10`,
edgeR uses `filterByExpr()`, which accounts for group sizes and library sizes.
Each is its own package's recommendation and neither is being overridden, but it
means the denominators differ: on the yeast example edgeR tests roughly 800
fewer genes than DESeq2 on the same data. A gene present in one table and absent
from the other has usually been filtered, not found non-significant.

---

## 9. Gene-set enrichment: `gsea_output/`

fgsea is run on the **ranked** DESeq2 gene list for each contrast (genes ranked
by the `stat` column), so it captures coordinated, subtle shifts a hard cutoff
would miss.

`gsea_stats_<contrast>.csv` columns:

| Column | Meaning |
|---|---|
| `pathway` | Gene-set name |
| `pval` / `padj` | Enrichment p-value / FDR |
| `ES` | Enrichment score |
| `NES` | **Normalised enrichment score**: sign gives direction |
| `size` | Number of genes from the set found in the data |

Interpretation: `padj < 0.05` is significant; positive `NES` = the pathway is
up in condition A, negative `NES` = up in B.

| File | Contents |
|---|---|
| `gsea_stats_<contrast>.csv` | The table above |
| `gsea_ranks_<contrast>.csv` | The ranked gene list the test was run on |
| `gsea_plot_<contrast>` | Enrichment-table plot of the top up and down pathways (`.svg` and `.png`) |
| `gsea_dotplot_<contrast>` | The most significant gene sets by NES and padj (`.svg` and `.png`) |
| `reproduce/` | Redraws both figures (§18). GSEA is the case that most needs it: `plotGseaTable` requires gene-set membership from the GMT, a pipeline input that is never published with the results, so the plot object is saved here |

---

## 10. GO / pathway over-representation: `gprofiler_output/`

gprofiler2 tests the **significant gene lists from the DESeq2 results** for
enriched GO terms and pathways, separately for up- and down-regulated genes.

| File | Contents |
|---|---|
| `gprofiler_UP_<contrast>.csv` | Terms enriched among up-regulated genes |
| `gprofiler_DOWN_<contrast>.csv` | Terms enriched among down-regulated genes |
| `gostplot_UP/DOWN_<contrast>` | Manhattan-style enrichment plot (`.svg` and `.png`) |
| `reproduce/` | Redraws the plots (§18). `gostplot` needs the full gost result object, not just the table, so that is saved as `.rds` beside the gzipped CSVs |

Key columns: `term_name`, `source` (GO:BP/MF/CC, KEGG, REACTOME…),
`p_value` (already multiple-testing corrected by g:SCS), `intersection_size`
(your genes in the term).

> GSEA (§9) uses the *whole ranked list*; gProfiler uses a *thresholded list*.
> They answer slightly different questions. Agreement between them strengthens
> a conclusion.

---

## 11. Alternative splicing: `rmats_output/`

One sub-directory per condition pair, named `<condition>_vs_REF` to match the
differential-expression tables, with `REF` as the denominator.

> **Changed after v1.5.1.** Directories were previously named `REF_vs_<condition>`
> and `IncLevelDifference` carried the opposite sign, so a positive value meant
> higher inclusion in `REF`, the reverse of what a positive `log2FoldChange`
> means in the DE tables beside it. **Splicing results produced before this change
> point the other way**, and the files give no indication of which convention they
> follow beyond the directory name. Do not compare results across that boundary
> without checking.

rMATS reports five event types:

| Code | Event |
|---|---|
| `SE` | Skipped exon |
| `MXE` | Mutually exclusive exons |
| `A3SS` | Alternative 3' splice site |
| `A5SS` | Alternative 5' splice site |
| `RI` | Retained intron |

For each type there are two files:

- `*.MATS.JC.txt`: junction counts only (reads spanning the splice junction).
- `*.MATS.JCEC.txt`: junction counts **plus** reads on the exon body.

Key columns:

| Column | Meaning |
|---|---|
| `GeneID`, `geneSymbol` | Gene |
| `IncLevel1`, `IncLevel2` | Inclusion levels (PSI) in condition 1 and 2 |
| `IncLevelDifference` | PSI difference (1 − 2), the effect size |
| `PValue`, `FDR` | Significance of the difference |

**Reading the sign.** Condition 1 is the first name in the directory, condition 2
the second. In `NaCl_vs_REF`, `IncLevelDifference` is PSI(NaCl) − PSI(REF), so a
**positive value means higher inclusion in NaCl**: the same direction a positive
`log2FoldChange` means in `deseq2_output/deseq2_results_NaCl_vs_REF.csv`.

PSI is a proportion, so the difference is bounded at ±1. A value of 0.2 means
twenty percentage points of the transcript pool shifted. It is not a fold change
and should not be compared to one.

A common cutoff: `FDR < 0.05` and `|IncLevelDifference| > 0.1`.

> **`summary.txt` uses different criteria.** rMATS builds it with an
> `|IncLevelDifference|` cutoff of **0**, so its `SignificantEvents*` columns
> count every FDR-significant event regardless of effect size. Those numbers will
> be larger, often much larger, than the cutoff above produces. Recompute from
> the `*.MATS.JC.txt` files rather than quoting `summary.txt`.

---

## 12. Gene fusions: `star_fusion/`

`<sample>.star-fusion.fusion_predictions.tsv` (full) and
`.abridged.tsv` (summary). Key columns:

| Column | Meaning |
|---|---|
| `#FusionName` | The two partner genes, e.g. `GENE1--GENE2` |
| `JunctionReadCount` | Reads spanning the fusion breakpoint |
| `SpanningFragCount` | Read pairs flanking the breakpoint |
| `LeftBreakpoint` / `RightBreakpoint` | Genomic coordinates |
| `LargeAnchorSupport` | Whether reads have long anchors (more reliable) |
| `FFPM` | Fusion fragments per million, normalised support |

Higher junction + spanning support and `YES` large-anchor support indicate
more confident calls. Always validate fusion candidates against known biology
and, ideally, orthogonal evidence.

---

## 13. Isoform switching: `isoform_switch_output/`

Produced when `--isoform_switch` is set (Salmon only, and it needs
`--transcript_fasta`). A switch is a gene where the *dominant* transcript
isoform changes between conditions even if total gene expression does not:
biologically important and invisible to gene-level DE.

| File | Contents |
|---|---|
| `isoform_switches.csv` | The top 50 switching genes: `gene_ref`, `gene_id`, `gene_name`, `condition_1`, `condition_2`, `gene_switch_q_value`, `Rank` |
| `<condition>_vs_REF/` | One subdirectory per condition pair, holding that pair's figures |
| `<condition>_vs_REF/<rank>_switch_plot_<gene_id>_aka_<gene_name>.png` and `.svg` | Isoform usage, isoform expression, gene expression and transcript structure for one gene, e.g. `01_switch_plot_ENSG00000168710_aka_AHCYL1.svg`. The ten lowest q-values in that pair, ranked from 1 and zero-padded so the folder sorts by significance. `_aka_<gene_name>` is dropped where the annotation gives no symbol |
| `switchList_analyzed.rds` | The whole `switchAnalyzeRlist`, for consequence prediction, ORF analysis or plotting other genes |
| `reproduce/` | Redraws any published figure (§18) |

Sort `isoform_switches.csv` by `gene_switch_q_value`. A gene appears once per
condition pair it switched in, so with three or more conditions the same
`gene_id` can appear several times with different `condition_1`/`condition_2`.

> **`isoform_switches.csv` carries versioned gene IDs** (`ENSG00000168710.20`),
> because IsoformSwitchAnalyzeR keeps the Ensembl version on `gene_id` while
> `dtu_output/` and `diffsplice_output/` read it bare from the GTF. Joining the
> three tables on `gene_id` therefore matches nothing. The figure names and
> `reproduce/switch_plot_genes.csv.gz` use the bare form for exactly that
> reason, and that table carries both: `gene_id` bare, `gene_id_versioned` as
> the analysis holds it.

**Reading the direction.** The effect size is `dIF`, the change in isoform
fraction, and IsoformSwitchAnalyzeR computes it as IF(`condition_2`) −
IF(`condition_1`). The pipeline puts the baseline in `condition_1`, so in
`TGFb_vs_REF` a positive `dIF` means that isoform takes a **larger share of its
gene's expression in TGFb** than in REF: the same direction a positive
`log2FoldChange` means in `deseq2_output/deseq2_results_TGFb_vs_REF.csv`, and
the same direction as a positive `IncLevelDifference` in
`rmats_output/TGFb_vs_REF/`. `dIF` is a difference of proportions, bounded at
±1, and is not a fold change.

The baseline is `--reference_level` (default `REF`). Pairs that do not involve
it are oriented the same way `rmats_output/` orients them, so `A_vs_B` means
the same thing in both directories.

> **New in v1.8.0, and one caveat.** No version up to and including v1.7.0 ever
> wrote a switch plot: the plotting call named an argument `switchPlot()` does
> not take, so it threw on every gene and left the directory empty. If you have
> figures in `REF_vs_<condition>` folders, they came from a development build
> between that fix and this release, which let IsoformSwitchAnalyzeR name the
> folders and so put `condition_1` first. `dIF` was correct there too. Only the
> folder name was backwards, which is the awkward case: it read as though a
> positive `dIF` meant higher usage in `REF`, when it never did. File names
> inside the folder are unchanged, so renaming the folder is the whole fix.

A gene that fails to draw is named in the task log and leaves no file behind,
so every figure present is complete.

---

## 14. Differential transcript usage: `dtu_output/`

Produced when `--dtu` is set (Salmon/Kallisto). DEXSeq tests whether the
*proportions* of a gene's transcript isoforms shift between conditions. A gene
can be significant here even when its total expression (gene-level DE) is flat.

> **Both files can legitimately come back empty.** DTU is only defined for genes
> annotated with two or more transcripts, and some annotations have none at all:
> the Ensembl R64-1-1 yeast GTF used by the `examples/yeast/` dataset has 7127 genes and
> 7127 transcripts, one each, so nothing is testable and the step writes empty
> files and exits cleanly. The process log says "No multi-transcript genes passed
> filtering". Check the transcripts-per-gene distribution of your annotation
> before reading an empty result as a failure.

| File | Contents |
|---|---|
| `dtu_transcript_results.csv` | Per-transcript test: `groupID` (gene), `gene_name`, `gene_biotype`, `featureID` (transcript), `exonBaseMean`, `dispersion`, `stat`, `pvalue`, `padj` |
| `dtu_gene_qvalues.csv` | Per-gene q-value: `gene`, `gene_name`, `gene_biotype`, `gene_qvalue` (`perGeneQValue`, aggregating the gene's transcripts) |
| `<rank>_dtu_plot_<gene>_aka_<gene_name>.png` and `.svg` | Isoform usage for one gene: a bar per condition per transcript at that condition's mean isoform fraction, every sample drawn as a point on top, and transcripts at `padj < 0.05` starred in red. The ten lowest `gene_qvalue` |
| `reproduce/` | Redraws any published figure (§18) |

Use `dtu_gene_qvalues.csv` (`gene_qvalue < 0.05`) to call genes with significant
usage changes, then `dtu_transcript_results.csv` to see which transcripts of
that gene drive the switch, or read the same thing off that gene's figure. Only
multi-transcript, expressed genes are tested.

**Reading the figure.** The y-axis is isoform fraction, each transcript's share
of its own gene within one sample, which is the quantity this test is about: a
gene can hold its total expression flat while these proportions move. Bars are
condition means and the points are individual samples, so replicate spread is
visible rather than implied. Transcripts are ordered by usage, baseline
condition on the left of each group. A gene with more than twelve expressed
transcripts shows the twelve largest plus every significant one, and sums the
remainder into a single `other (n)` bar, so the bars still add to one.

> **The figures are not drawn by `plotDEXSeq`.** DEXSeq's own plot is built for
> exon bins laid out on genomic coordinates and draws a gene model keyed to
> them. This test re-purposes DEXSeq by treating each whole transcript as a
> feature, and transcript spans overlap into a single block with no left-to-
> right order, so that panel carries no information here. It also plots fitted
> counts on a log axis rather than proportions. The figure above shows the
> proportions directly instead.

> Complementary to §13: IsoformSwitchAnalyzeR highlights *which* switch and its
> functional consequence; DEXSeq DTU is the formal statistical test of
> transcript-usage change.

---

## 15. Differential splicing: `diffsplice_output/`

Produced when `--diffsplice` is set. edgeR's `diffSpliceDGE` tests, for each
feature, whether its log-fold-change between conditions departs from the
gene's overall log-fold-change, i.e. differential *usage*. The feature is an
**exon** for STAR/HISAT2 and a **transcript** for Salmon/Kallisto.

| File | Contents |
|---|---|
| `diffsplice_exon_results.csv` *or* `diffsplice_transcript_results.csv` | Per-feature test: `GeneID`, `gene_name`, `gene_biotype`, `FeatureID`, `logFC`, an exon-level statistic, `P.Value`, `FDR`, `comparison` |
| `diffsplice_gene_results.csv` | Per-gene test (Simes' method across a gene's features): `GeneID`, `gene_name`, `gene_biotype`, `NExons`, `P.Value`, `FDR`, `comparison` |
| `<condition>_vs_REF/<rank>_splice_plot_<GeneID>_aka_<gene_name>.png` and `.svg` | `plotSpliceDGE` for one gene: every feature's log-fold-change against the gene's own, features at `FDR < 0.05` marked in red and sized by how far below. The ten lowest gene-level FDRs in that contrast |
| `reproduce/` | Redraws any published figure (§18) |

Use `diffsplice_gene_results.csv` (`FDR < 0.05`) to find genes with a splicing
change, then the per-feature table to see which exon/transcript drives it, or
read the same thing off that gene's figure. The `comparison` column holds the
condition name, and the contrast is always that condition against the baseline,
which is the figure folder's full name. Only multi-feature genes are tested.
For STAR/HISAT2, the per-exon counts feeding this test are also kept in
`featurecounts_exon/<sample>.exon.featureCounts.txt` (`featureCounts -f`).

**Reading the figure.** The y-axis is each feature's log-fold-change *relative
to its gene's overall log-fold-change*, so a flat line at zero means the gene
changed as a whole and nothing within it shifted. A feature pulled away from
zero is one whose usage moved, which is what the test calls differential
splicing. Features are plotted in gene order along the x-axis, labelled by
`FeatureID`: exon coordinates for STAR/HISAT2, transcript IDs for
Salmon/Kallisto.

> Complementary to §11 (rMATS) and §14 (DEXSeq DTU): rMATS classifies splicing
> *events*, DEXSeq DTU tests transcript proportions, and edgeR diffSplice tests
> each feature's fold change against its gene: three independent views of
> alternative splicing.

---

## 16. Aggregated reports: `multiqc/`, `quarto_report/`

- **`multiqc/rnaseq-flow_multiqc_report.html`**: single interactive page
  combining FastQC, fastp, alignment, RSeQC and featureCounts metrics for every
  sample. The best starting point for a run-wide quality overview, and for
  spotting outlier samples. Samples are shown by samplesheet id, with a Source
  FASTQ column mapping each back to the file it came from, and a Software
  Versions section lists every tool that ran. The filename carries the
  `rnaseq-flow_` prefix because MultiQC prefixes its output with the `title:`
  from `assets/multiqc_config.yml`.
- **`quarto_report/analysis_report.html`**: an interactive analysis report
  that brings the run together in one document. It opens with a **Run
  overview** (what ran it, what went in, the library layout, the aligner, the
  baseline, the reference set with its source and release, and an
  **Attribution** group giving the licence, the DOI to cite, the pipeline's
  authors with their ORCIDs and who ran the analysis, all read from
  `pipeline_info/run_manifest.json`), a **Sample design** table, and a
  **Requested but not performed** notice that renders only when an analysis was
  asked for and skipped. Then the results: a MultiQC general-statistics summary,
  a **Library duplication** section (§2), per-contrast significant-gene counts,
  a shrinkage before/after view,
  interactive (plotly) volcano and MA plots for DESeq2 and edgeR, PCA, MDS and
  the top-variable-gene heatmap with dendrograms, a DESeq2-vs-edgeR agreement
  table, searchable (DT) result tables, a GSEA dot plot and a gProfiler
  Manhattan plot. It closes with **Files and locations**, an index of where the
  run wrote everything. Sections for stages that did not run are omitted.

  **Library duplication** says in words what the Picard and dupRadar numbers
  mean for this run. It gives the range across samples, then sorts the samples
  by intercept against the two ENCODE libraries dupRadar ships as a good and a
  failed example (0.04 and 0.49), and names any that sit above the good one. Those
  two values are reference points and not published cutoffs, which the section
  states. Both numbers come from the MultiQC table, so it is omitted whenever
  Picard and dupRadar did not run.

  Its **Alternative splicing** section reads `rmats_output/` directly and covers
  the ground described in §11: an events-per-type count recomputed from the
  `MATS.JC.txt` files rather than taken from `summary.txt`, a JC-against-JCEC
  agreement table, a PSI-difference volcano coloured by event type, a stacked
  bar of significant events, per-replicate PSI for the top 16 events, a
  JC-against-JCEC concordance scatter, and a searchable results table. It ends
  by counting the genes whose splicing changed while their total expression did
  not, which the DE tables miss by construction. One thing the result files do
  not show is stated above the results: a design with fewer than three
  replicates per group is flagged, because rMATS estimates the among-replicate
  variance from those counts and with one or two observations the FDR is a
  weakly-informed estimate rather than a calibrated error rate.

  A second notice used to sit beside it, reporting that rMATS ran without
  `--libType` and so analysed every library as unstranded whatever
  `--strandedness` said. That is fixed: rMATS is now given the library type,
  mapped from `--strandedness` or from the RSeQC verdicts, and a cohort whose
  samples disagree stops the run rather than being averaged. The notice went
  with the defect.

  Three more sections follow it, one per optional isoform-level analysis, each
  reading its own result directory the same way. **Differential splicing** (§15)
  gives genes and features tested per contrast, a feature-level volcano of every
  tested feature's log-fold-change relative to its gene, a searchable gene-level
  table, and the `plotSpliceDGE` figures. **Differential transcript usage** (§14)
  gives the gene and transcript counts, an interactive isoform-usage panel drawn
  from `dtu_output/reproduce/dtu_plot_data.csv.gz` with every sample as a point,
  both result tables, the usage figures, and a count of the genes whose isoform
  proportions moved while their total expression did not. **Isoform switching**
  (§13) gives switching genes per comparison, the switch table, the switch
  plots, and how far the switches agree with the DEXSeq usage test on the same
  run. Each gallery embeds at most six figures, spread across the contrasts
  rather than taken off the front of one, and names the directory holding the
  rest: `embed-resources` inlines every image, so a full gallery of all three
  would add tens of MB.

  All three can run, succeed and produce nothing, and the report says which
  happened rather than showing an empty table. On the `examples/yeast/` dataset
  DTU and isoform switching legitimately write empty files, for the reason given
  in §14: Ensembl R64-1-1 has 7127 genes and 7127 transcripts, so no gene has
  the two or more isoforms either test needs. The same applies to diffSplice on
  a pseudo-aligner route, where the feature is the transcript.

---

## 17. Execution metadata: `pipeline_info/`

| File | Contents |
|---|---|
| `run_manifest.json` | How the run was configured, machine-readable: pipeline version and commit, the command line, the aligner, the baseline (`--reference_level`), the design, the samples per condition, the notices, and the reference set with its release where known. Written before any process runs, so it records what was asked for; the report derives what was produced from the result directories that exist. Also carries the attribution block described below, and `analysis.read_processing` when `--umi` or `--remove_rrna` was used |
| `software_versions_mqc.yml` | Every tool and version collected at run time, the same table MultiQC shows. Use it for methods sections |
| `run_summary.html` | See below. The console version also prints the dupRadar duplication intercept range and names the highest sample, when dupRadar ran |
| `execution_report_*.html`, `execution_timeline_*.html`, `execution_trace_*.txt` | Nextflow's own per-run resource report, timeline and trace, timestamped per launch. Use them to see which processes ran, how long they took, peak memory, and if a run failed, exactly which task and why |

- **Read processing** (`analysis.read_processing` in `run_manifest.json`):
  present only when `--umi` or `--remove_rrna` was used, absent otherwise. It
  records `bc_pattern` and `bc_pattern2`, `dedup_method`, `rrna_reference`, and
  `dedup_applied`, which is `false` on a pseudo-aligner route where the UMI was
  extracted and then could not be used.

  The pattern is here because it is the one setting in this step that can be
  wrong without anything failing: `umi_tools dedup` collapses reads on whatever
  bases it was told to take, and no later step can tell a correct pattern from
  an incorrect one. Checking it against the kit's datasheet is the only check
  there is, and this is where a reader holding the results can do it.

- **Attribution** (`attribution` in `run_manifest.json`): the licence as an SPDX
  identifier, the Zenodo concept DOI, the pipeline's authors with their ORCIDs,
  and `contributors`, the people who did this analysis. The first three come
  from the `manifest` scope in `nextflow.config` and are the same for every run.

  Each entry in `contributors` carries a `name`, an `orcid` in URL form,
  `role_tokens` and `roles` (the same CRediT roles as short tokens and as
  resolvable `https://credit.niso.org/contributor-roles/` URIs), an
  `affiliation`, a `facility` and `facility_id`, and two fields worth reading
  before trusting the rest. `roles_declared` is `false` when the role was
  inferred from the fact that someone ran the pipeline rather than stated by
  them. `source` is `declared` when a person identified themselves and
  `system_user` when nothing was set and the launching account's user name was
  recorded instead, in which case no roles are assigned at all. See
  [USAGE.md §4.9](USAGE.md#49-credit-for-the-people-who-did-the-analysis) for
  how to set them once rather than per run.

  `pipeline.config_files` lists the configuration files the run loaded. Nextflow
  exposes no per-parameter provenance, so this is as close as the manifest gets
  to saying where an attribution came from.

- **Project** (`project` in `run_manifest.json`): the research activity the run
  belongs to, when one was declared with `params.project`, and absent entirely
  when it was not. Holds the project `name`, a `raid` (a
  [RAiD](https://raid.org) research activity identifier, stored as its
  `https://raid.org/` URL), a `rights_holder` naming who owns the data, a
  `funder`, and the `grant` reference. `rights_holder` and `funder` are each an
  object holding a display `name` beside the identifier, `orcid` or `ror` for
  the first and `ror` for the second, so the report can print the name and link
  the identifier behind it rather than showing bare characters.
  Every identifier is validated at launch, so a value that reached the manifest
  is at least well formed. Ownership is recorded here rather than as a CRediT
  role because CRediT describes contributions to a work, not control over it.

  All of it exists so a results directory that has been emailed on still states
  its terms, its analyst and what they did.

- **`ro-crate-metadata.json`** (at the top of `--outdir`, written on every run unless
  `--ro_crate false`): a
  [Workflow Run RO-Crate](https://www.researchobject.org/workflow-run-crate/),
  the same provenance as standard JSON-LD that other tools can read. The
  nf-prov plugin writes the execution graph, one `CreateAction` per task with
  its inputs, outputs and timings. `lib/CrateEnricher.groovy` then adds `sha256`,
  `contentSize` and `dateModified` for every published file, `hasPart` for the
  directory outputs, every contributor as a `Person` behind `Role` entities
  carrying CRediT URIs, and the project with its RAiD, funder and rights
  holder. No separate step: it is finished before the pipeline exits. See
  [USAGE.md §4.9](USAGE.md#49-credit-for-the-people-who-did-the-analysis).
  Because `sha256` has no term in the RO-Crate 1.1 context, the crate's
  `@context` is extended with one pointing at SPDX.

  **The crate references its inputs rather than enclosing them.** nf-prov copies
  each input named by a parameter into the results directory;
  `lib/CrateEnricher.groovy` replaces that copy with a `file:///absolute/path`
  pointing at the original and deletes the copy, reporting how many and how much
  on the console (`2 input copies removed (582 kB)`). Without it a run carrying
  a 3 GB GTF and a transcriptome ships a second copy of both inside the results.

  The cost is that those references resolve only on the machine that produced
  the crate. A crate sent by email names input paths the recipient does not
  have. What travels intact is the `sha256` of every one, which is retained, so
  a recipient who obtains the same reference files separately can prove they are
  the same files. Treat the input entities as identifiers, not as enclosures,
  and send the references alongside if the recipient needs them.

  Only genuine inputs are externalised, and only when the parameter resolves to
  a file that still exists outside `--outdir`. Published results are never
  touched, and anything that does not match is left exactly as nf-prov wrote it.

The reference set's own provenance is not here: `--download_refs` writes
`reference_metadata.json` beside the reference files
([USAGE.md §2](USAGE.md#2-mode-1-download-references)), and the manifest
reads it at launch to fill in the annotation source and release. Keep it with
the references.

- **`run_summary.html`**: an end-of-run summary written automatically when the
  pipeline finishes (whether it succeeded or failed). It shows the run status,
  duration and command line; links the MultiQC report and every key result
  directory that was produced; and tabulates, for each process, the number of
  tasks, total job time, peak memory and mean CPU usage (aggregated from the
  execution trace). A concise version is also printed to the console at the end
  of the run. This is the quickest place to confirm a run finished cleanly and
  to jump to its outputs.

---

## 18. Redrawing and adapting figures: `reproduce/`

Every figure the pipeline publishes can be redrawn, and adapted, from the
results directory alone: no rerunning, no access to the original compute, no
digging through `work/`. Each of `deseq2_output/`, `edger_output/`,
`gsea_output/`, `gprofiler_output/`, `isoform_switch_output/`, `dtu_output/`,
`diffsplice_output/` and `dupradar/` carries a `reproduce/` subfolder holding a
standalone R script per figure type, gzipped copies of the tables behind each
figure, and the R objects a plot genuinely needs, always the smallest that will
do.

The split is that the parent folder is for reading and `reproduce/` is for
running. Parent CSVs stay uncompressed so they open by double-click; the
`reproduce/` copies are gzipped, which R reads transparently.

```
deseq2_output/reproduce/
├── pca_plot.R                              redraws pca_plot from pca_data.csv.gz
├── volcano.R                               redraws volcano_<A>_vs_<B> from the results CSV
├── maplot.R                                redraws maplot_<A>_vs_<B> from the .rds
├── shrinkage_ma.R                          redraws shrinkage_ma_<A>_vs_<B> from the results CSV, which carries both fold changes
├── heatmap_top_var.R                       redraws heatmap_top_var from the two heatmap CSVs
├── pca_data.csv.gz                         PCA coordinates and variance explained
├── heatmap_top_var.csv.gz                  variance-stabilised matrix, top 20 genes
├── heatmap_top_var_annotation.csv.gz       sample-to-condition map for the colour bar
├── deseq2_results_<A>_vs_<B>.csv.gz        the results table, gzipped
└── deseq2_results_<A>_vs_<B>.rds           the DESeq2 results object the MA plot needs, with $res_mle, the unshrunken fit

edger_output/reproduce/
├── mds_plot.R                              redraws mds_plot from mds_plot.rds
├── smear.R                                 redraws smear_<A>_vs_<B> from the .rds and the results CSV
├── volcano.R                               redraws volcano_<A>_vs_<B> from the results CSV
├── mds_data.csv.gz                         MDS coordinates
├── mds_plot.rds                            the small MDS object, not the whole DGEList
├── edger_results_<A>_vs_<B>.csv.gz         the results table, gzipped
└── edger_results_<A>_vs_<B>.rds            the test result object the smear plot needs

gsea_output/reproduce/
├── gsea_plot.R                             redraws gsea_plot_<A>_vs_<B> from the .rds
├── gsea_dotplot.R                          redraws gsea_dotplot_<A>_vs_<B> from the stats CSV
├── gsea_plot_<A>_vs_<B>.rds                the plotGseaTable object; gene-set membership lives only here
├── gsea_stats_<A>_vs_<B>.csv.gz            the results table, gzipped
└── gsea_ranks_<A>_vs_<B>.csv.gz            the ranked gene list the test was run on

gprofiler_output/reproduce/
├── gostplot.R                              redraws gostplot_UP and gostplot_DOWN from the .rds files
├── gprofiler_UP_<A>_vs_<B>.csv.gz          the results tables, gzipped
├── gprofiler_DOWN_<A>_vs_<B>.csv.gz
├── gprofiler_UP_<A>_vs_<B>.rds             the full gost result objects, which gostplot needs
└── gprofiler_DOWN_<A>_vs_<B>.rds

isoform_switch_output/reproduce/
├── switch_plot.R                           redraws one gene's switch plot from the .rds
├── switch_plots.rds                        the plotted genes, cut to the slots switchPlot reads
├── switch_plot_genes.csv.gz                one row per published figure: gene (bare and versioned), comparison, rank, file name
└── isoform_switches.csv.gz                 the results table, gzipped

diffsplice_output/reproduce/
├── splice_plot.R                           redraws one gene's splice plot from the .rds
├── diffsplice_<A>_vs_<B>.rds               the diffSpliceDGE result, which plotSpliceDGE walks
├── splice_plot_genes.csv.gz                one row per published figure: gene, comparison, rank, file name
├── diffsplice_<exon|transcript>_results.csv.gz   the two results tables, gzipped
└── diffsplice_gene_results.csv.gz

dtu_output/reproduce/
├── dtu_plot.R                              redraws one gene's usage plot; needs no package at all
├── dtu_plot_data.csv.gz                    per-transcript, per-sample counts and padj, plotted genes only
├── dtu_plot_genes.csv.gz                   one row per published figure: gene, rank, q-value, file name
├── dtu_transcript_results.csv.gz           the two results tables, gzipped
└── dtu_gene_qvalues.csv.gz

dupradar/reproduce/
├── duprate_exp_dens.R                      redraws <sample>_duprate_exp_dens from the matrix
├── duprate_exp_boxplot.R                   redraws <sample>_duprate_exp_boxplot from the same matrix
├── expression_hist.R                       redraws <sample>_expression_hist from the same matrix
└── <sample>_dup_matrix.csv.gz              one row per gene: counts with and without duplicates, RPK, RPKM
```

`dtu_output/reproduce/` and `dupradar/reproduce/` are the two with no `.rds`.
Everything behind a DTU figure is a count or a p-value, so the gzipped tables
carry all of it: ten genes of a few transcripts across a handful of samples is a
few hundred rows. `dtu_plot.R` attaches no library either, because the figure is
base graphics. All three dupRadar figures are drawn from the single data frame
`analyzeDuprates` returns, so there is no plot object to serialise at all.

dupRadar is also the only one indexed by sample rather than by contrast, because
it measures one library at a time. Its three scripts take a sample id as their
first argument and default to one of the matrices in the folder, so
`Rscript duprate_exp_dens.R treat_rep2` redraws that sample.

One script per figure type, one gzipped CSV per published table, and an
`.rds` only where a plot cannot be rebuilt from a CSV: the MDS object rather
than the whole `DGEList`, which is 28 times larger even at 2,000 genes; the
fgsea plot object, because `plotGseaTable` needs gene-set membership from the
GMT, a pipeline input never published with the results; the gost result,
because `gostplot` takes the object rather than the table; a cut-down
`switchAnalyzeRlist`, because `switchPlot` draws exon structures and the
per-condition values together and no table carries both; and the
`diffSpliceDGE` result, which `plotSpliceDGE` walks feature by feature in gene
order, an order the published tables sort away. That last one is kept whole,
because `diffSpliceDGE` returns coefficients and p-values and keeps no count
matrix, so it is small to begin with.

`switch_plots.rds` is cut twice over: to the plotted genes, and then to the
slots `switchPlot` actually reads. The sequence slots, the replicate matrices
and the per-isoform test detail are dropped, which is the difference between a
file of tens of megabytes and one of a few hundred kilobytes. Anything beyond
redrawing these figures, including consequence or ORF analysis, wants
`switchList_analyzed.rds` in the parent directory, which is the whole object
and is correspondingly large.

`switch_plot.R`, `splice_plot.R` and `dtu_plot.R` are selected by gene rather
than by contrast, since their figures are per gene. `GENE` takes the gene ID or
the symbol, with or without a version suffix. `COMPARISON` picks the condition
pair for the first two, and only does any work on a design with more than two
conditions; `dtu_plot.R` has no `COMPARISON`, because DEXSeq tests one
interaction across every condition at once. All four of these find the same
figure:

```r
GENE       <- "ENSG00000168710.20"
GENE       <- "ENSG00000168710"
GENE       <- "AHCYL1"
COMPARISON <- "TGFb_vs_REF"
```

It lists the genes available in the folder in its own header, and again in the
error if you ask for one that is not there.

The scripts are written to be changed, not merely run. Contrast, cutoffs,
colours and figure dimensions are named constants in the first lines, so
adjusting a legend does not mean reading a `ggplot` chain:

```r
CONTRAST      <- "NaCl_vs_REF"
PADJ_CUT      <- 0.05
LFC_CUT       <- 1
WIDTH         <- 8
HEIGHT        <- 6.5
FIG_RES       <- 300
OUTPUT_PREFIX <- "repro_"
```

Run one from a terminal:

```bash
cd results/deseq2_output/reproduce
Rscript volcano.R
```

or in RStudio: open the file, then Session > Set Working Directory > To Source
File Location, and Source. Regenerated figures are prefixed `repro_` and get a
matching `.info.txt` recording the settings used, the environment that produced
them and where they came from, so a regenerated figure is never mistaken for
the pipeline's own once it leaves the folder.

> Every analysis directory the pipeline publishes now carries a `reproduce/`
> folder. `rmats_output/` and `star_fusion/` do not, because neither step
> produces a figure: rMATS and STAR-Fusion emit tables only.

---

## 19. Index builds: `star_index/`, `hisat2_index/`, `salmon_index/`, `kallisto_index`

`--build_indices` produces no analysis, so none of the directories above
appears. It writes the index for one aligner, or all four with `--aligner all`,
straight into `--outdir`. Later runs take the result with the matching
`--star_index`, `--hisat2_index`, `--salmon_index` or `--kallisto_index`. See
[USAGE.md §3](USAGE.md#3-mode-2-build-indices) for the commands and the memory
each build needs.

| Path | Built by | What it is |
|---|---|---|
| `star_index/` | `--aligner star` | STAR genome directory (`SA`, `SAindex`, `Genome`, `sjdbList.out.tab` and the rest), plus `build_info.yml`. Built with `--sjdbGTFfile`, so the annotation's junctions are in it |
| `hisat2_index/` | `--aligner hisat2` | `genome.1.ht2` to `genome.8.ht2`, plus `build_info.yml` |
| `salmon_index/` | `--aligner salmon` | Decoy-aware index: the transcriptome indexed with the genome's sequence names as decoys |
| `kallisto_index` | `--aligner kallisto` | A single file, not a directory. `--kallisto_index` takes the file path |
| `transcripts.fa.gz` | `--aligner salmon`, `kallisto` or `all` | The transcriptome `gffread` cut from `--genome_fasta` and `--gtf`, written beside the index it fed. Keep it. `--isoform_switch` needs a transcript FASTA at run time and it has to be this one, since the index was built from it |

**`build_info.yml`** records what kind of index you got. Both genome indexes
carry one, and a run copies it into `pipeline_info/run_manifest.json` as
`references.index_build`.

`y_shared_regions` is in both, and says what was done to the regions Y shares
with X: `masked`, `already masked in the genome supplied`, `no Y chromosome`,
or a reason it was left alone. It matters because an unmasked human Y makes
featureCounts count CD99, SLC25A6 and the other genes there as zero, which
looks exactly like a gene that is not expressed. A human run whose index does
not carry the field at all is warned, since it predates the fix.

`hisat2_index/build_info.yml` has four more fields: `splice_aware`, `true` or
`false`; `annotation`, the GTF file name, or `not used`; and
`memory_granted_gb` beside `memory_estimated_gb`, the two numbers that decided
it.

`hisat2-build --ss --exon` needs memory in proportion to the splice graph, of
the order of 200 GB for human. Given less, `HISAT2_BUILD` drops those two flags
rather than being OOM-killed. The reduced index still aligns across junctions
using HISAT2's own model; it is less sensitive to novel ones. The distinction is
invisible on disk and the warning scrolls away, which is why it is written here:
an index built once and reused for a year through `--hisat2_index` otherwise
carries no record of which kind it is. Every run that uses the index copies
these fields into `pipeline_info/run_manifest.json` as `references.index_build`,
and the Quarto report prints them as "Index build" in its run overview.

Raise the ceiling with `--max_memory`, on a node that large, to get the
splice-aware index. Set `--hisat2_build_memory` to accept the reduced one and
silence the warning.

---

## Quick interpretation checklist

- [ ] MultiQC: no outlier samples, adapter content low after trimming
- [ ] Alignment: uniquely-mapped rate acceptable for your organism
- [ ] RSeQC: measured strandedness matches `--strandedness`
- [ ] PCA/MDS: replicates cluster by condition
- [ ] DE: genes significant in **both** DESeq2 and edgeR are the high-confidence set
- [ ] Enrichment: GSEA and gProfiler tell a consistent biological story
