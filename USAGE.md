# rnaseq-flow Usage Guide

This guide walks through installing the pipeline, preparing references, and
running each of the three workflows. For output interpretation see
[OUTPUTS.md](OUTPUTS.md); for an overview see [README.md](README.md).

**New to the pipeline?**
[rnaseq-flow_Example_Analysis.md](rnaseq-flow_Example_Analysis.md) runs a real
public dataset end to end, from FASTQ download to results, and finishes with an
expected biological signature you can check your setup against. It is the
quickest way to confirm an install works before pointing the pipeline at your
own data. The same material is available as a formatted Word document,
[rnaseq-flow_User_Guide.docx](rnaseq-flow_User_Guide.docx), for printing or for
circulating where the repository is not to hand.

---

## 1. Installation

```bash
# Install Nextflow (needs Java 17-26)
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/      # or add it to your PATH

nextflow -version                     # confirm it runs
```

You also need **Docker**, **Singularity/Apptainer** or **Conda**. You do not
need to install any bioinformatics tools yourself: each process pulls its own
container.

Get the pipeline:

```bash
git clone <your-repo-url> rnaseq-flow
cd rnaseq-flow
```

### Say who you are, once, before the first run

Every run writes a record of how it was configured, and that record is where
your contribution to the analysis is captured. Left unset, it falls back to
whatever account launched the job, credits nobody, and says so. Five minutes now
saves reconstructing it from memory later.

Nothing in the cloned repository needs editing. Create or open
`$HOME/.nextflow/config`, which Nextflow reads on every run from any directory,
and add yourself:

```groovy
params.run_contributors = [[
    name        : 'Jane Doe',
    orcid       : '0000-0002-1825-0097',
    roles       : ['formal-analysis', 'data-curation'],
    affiliation : 'https://ror.org/02jx3x895',
    facility    : 'UCL Genomics',
    facility_id : 'RRID:SCR_000000'
]]
```

Only `name` is required. `roles` are CRediT contributor roles and are checked
against the standard's fourteen values at launch, so a typo stops the run rather
than producing a bad record. `affiliation` takes a [ROR](https://ror.org)
identifier for your institution and `facility_id` an
[RRID](https://scicrunch.org/resources) for a core facility, where one exists.

Working under a shared service account, or want the attribution to belong to the
project rather than to your login? Put the same block in a `nextflow.config` in
the directory you launch from instead. [Section 4.8](#48-credit-for-the-people-who-did-the-analysis)
covers both, several contributors at once, and what each field does.

### Validate the install without real data

Every process ships a `stub` block, so you can dry-run the whole DAG in seconds
without containers or data:

```bash
nextflow run main.nf --input samplesheet_test.csv --aligner star \
    --star_index fake --gtf fake.gtf -stub-run
```

`-stub-run` executes the lightweight stub of each process (it just creates
placeholder output files), which confirms the channel wiring is sound.

### Check a samplesheet before running (`--validate_only`)

A samplesheet problem is cheap to fix and expensive to discover late. Add
`--validate_only` to any normal run command to validate the inputs and stop
before a single process is scheduled:

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index /path/to/star_index --gtf /path/to/genes.gtf \
    --validate_only
```

```
Samplesheet OK: 6 sample(s), 2 condition(s) [REF:3, NaCl:3]
--validate_only: inputs are valid. No processes were run.
```

It runs exactly the validation a real run performs (there is no second set of
rules to drift out of step) and reports **every** problem at once rather than
stopping at the first:

- required columns (`sample`, `R1`, `condition`; `R2` when paired-end)
- empty or duplicated sample ids, empty condition values
- R1 and R2 paths that do not resolve on disk
- at least two conditions, and at least two replicates per condition
- `--design` variables that are not samplesheet columns
- a `--reference_level` that is not one of the conditions
- condition, batch and covariate values that are not valid R names (below)

```
Samplesheet validation failed (2 problem(s)):
  - row 3: duplicate sample id 'ctrl_1'
  - row 4 (sample 't1'): R1 file not found: reads/MISSING_1.fq.gz
```

It **exits non-zero when validation fails**, so it works as a gate in a script:

```bash
nextflow run main.nf --input samplesheet.csv ... --validate_only && sbatch run_real.sh
```

Two things it does not do. A **file glob** input has no sample or condition
column, so there is nothing to validate beyond matching read pairs, and the flag
says so rather than implying otherwise. And it has **no effect with
`--download_refs` or `--build_indices`**, which take no samplesheet: it warns
instead of passing silently, so nobody believes a reference download was checked
over when it was not.

> This is the check worth running before submitting to a cluster or copying into
> a secure environment, where the round trip to discover a typo'd path is
> measured in hours rather than seconds.

### Discovering parameters

```bash
nextflow run main.nf --help
```

prints every parameter, grouped, with defaults, from `nextflow_schema.json`.
Parameters are also validated on every run: an unrecognised `--option` (a typo)
aborts immediately with a clear message, instead of being silently ignored.

---

## 2. Mode 1: Download references

Fetches the genome FASTA, the GTF annotation and the cDNA transcriptome for any
Ensembl species, and (optionally) MSigDB gene sets for GSEA. All three reference
files are guaranteed to describe the same assembly: the download fails rather
than mixing them.

```bash
nextflow run main.nf \
    --download_refs \
    --download_species homo_sapiens \
    --download_source ensembl \
    --download_release 102 \
    --download_gmt \
    --organism hsapiens \
    --outdir references/human \
    -profile docker
```

| Parameter | Description |
|---|---|
| `--download_species` | Ensembl species, lower-case with underscores (`homo_sapiens`, `mus_musculus`) |
| `--download_release` | Ensembl release to pin, e.g. `102` (a leading `v` is accepted). Omit it for the rolling `current` release. **Pin a release for reproducible references.** |
| `--download_gmt` | Also download Hallmark / C2 / C5 gene sets |
| `--organism` | gProfiler-style organism ID; mapped to a scientific name for MSigDB |

> **`--download_gmt` needs network access on the machine that runs it.** From
> msigdbr 24 the gene sets are fetched over HTTPS on first use rather than being
> bundled in the package, so this step will fail on a compute node with no
> outbound route. Run the download workflow somewhere with internet access, then
> pass the resulting file with `--gmt` on later runs.

**Reproducibility: the versioned subfolder.** When `--download_release` is
set, the reference files are written to a `v<release>` subfolder *under*
`--outdir`, so each Ensembl build is kept separate. With
`--outdir references/human --download_release 102` you get:

```
references/human/
├── v102/                                             # pinned Ensembl release 102
│   ├── Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz   # genome FASTA
│   ├── Homo_sapiens.GRCh38.102.gtf.gz                   # annotation (note the .102.)
│   ├── Homo_sapiens.GRCh38.cdna.all.fa.gz               # Ensembl transcriptome, not what the indexes are built from
│   ├── download_log.txt                                 # provenance log (human-readable)
│   └── reference_metadata.json                          # provenance record (machine-readable)
└── gmt/                                              # if --download_gmt
    ├── hallmark.gmt
    ├── c2_curated.gmt   c2_kegg.gmt   c2_reactome.gmt
    └── c5_go.gmt        c5_go_bp.gmt
```

Without `--download_release`, the latest release is resolved and downloaded
straight into `--outdir` (no `v<release>` subfolder). `download_log.txt` always
records the resolved release, the assembly name, all three filenames and the
exact `--download_release` value that reproduces the set, so a `current`
download stays interpretable after Ensembl moves on.

`reference_metadata.json` carries the same provenance in machine-readable form:
source, requested and resolved release, assembly, annotation version, and each
file's URL, size and SHA-256. It travels with the reference files, which is the
point: **the download is the only moment some of this can be known.** An
Ensembl GTF's own header gives the assembly, the assembly accession and the
genebuild date, but never the release it was published in, and the trailing
number in its filename is an annotation version rather than the release
(release-116 ships `Saccharomyces_cerevisiae.R64-1-1.63.gtf.gz`). Keep the file
alongside the references and a later run can still say exactly where they came
from; delete it and that is unrecoverable.

> **Which GTF?** Ensembl publishes several annotations per species (`abinitio`,
> `chr`, `chr_patch_hapl_scaff`, and the canonical one). Only the canonical GTF
> describes the `dna.primary_assembly` genome; the others add patch scaffolds and
> alternative haplotypes with no matching sequence. The pipeline selects the GTF
> and the transcriptome by the assembly named in the genome FASTA, and fails
> loudly rather than guessing. Reference sets downloaded with rnaseq-flow before
> **v1.2.0** used the patch/haplotype GTF and should be re-downloaded.

> **Total-RNA libraries.** Only the cDNA transcriptome is fetched, and since
> v1.8.0 it is not what the indexes are built from: `--build_indices` cuts the
> transcriptome from the genome and the GTF, so every transcript the annotation
> carries is quantified, lncRNA included (§3). The old advice, to index Ensembl's
> `ncrna.fa.gz` alongside it for an rRNA-depleted library, applies only if you
> override that with `--transcript_fasta cdna.all.fa.gz`, which is cDNA only.

---

## 3. Mode 2: Build indices

Builds the index for one aligner, or all four at once with `--aligner all`.

> **Human STAR and HISAT2 indexes mask the regions Y shares with X.** The ends
> of the two chromosomes carry the same sequence, so without masking a read
> from there fits both, featureCounts drops it as a multimapper, and the genes
> there, CD99 and SLC25A6 among them, come out as zero. Ensembl did this itself
> until release 109 and stopped at 110. The pipeline now does it, so those reads
> count towards the X copy; the Y copies, which have gene IDs of their own,
> always show 0. Positions do not move, so the same `--gtf` applies. Rebuild any
> human index made before v1.11.0 from release 110 or later. Salmon and kallisto
> are unaffected, because Salmon drops identical transcripts and keeps one copy.

```bash
# STAR (needs genome FASTA + GTF)
nextflow run main.nf --build_indices --aligner star \
    --genome_fasta references/human/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz \
    --gtf         references/human/Homo_sapiens.GRCh38.110.gtf.gz \
    --outdir indices/human -profile docker

# HISAT2 (genome FASTA + GTF; splice sites and exons are extracted from the GTF)
nextflow run main.nf --build_indices --aligner hisat2 \
    --genome_fasta references/human/genome.fa.gz \
    --gtf         references/human/annotation.gtf.gz \
    --outdir indices/human -profile docker

# Salmon (decoy-aware: the genome supplies the decoys)
nextflow run main.nf --build_indices --aligner salmon \
    --genome_fasta references/human/genome.fa.gz \
    --gtf          references/human/genes.gtf.gz \
    --outdir indices/human -profile docker

# Kallisto
nextflow run main.nf --build_indices --aligner kallisto \
    --genome_fasta references/human/genome.fa.gz \
    --gtf          references/human/genes.gtf.gz \
    --outdir indices/human -profile docker
```

| Aligner | Requires | Produces |
|---|---|---|
| `star` | `--genome_fasta`, `--gtf` | `star_index/` |
| `hisat2` | `--genome_fasta`, `--gtf` | `hisat2_index/`, including `build_info.yml` |
| `salmon` | `--genome_fasta`, `--gtf` | `salmon_index/`, `transcripts.fa.gz` |
| `kallisto` | `--genome_fasta`, `--gtf` | `kallisto_index`, `transcripts.fa.gz` |
| `all` | all of the above | all four |

Indices are written under `--outdir`. FASTA/GTF inputs may be gzipped. See
[OUTPUTS.md §19](OUTPUTS.md#19-index-builds-star_index-hisat2_index-salmon_index-kallisto_index)
for what each index directory holds, and `hisat2_index/build_info.yml` for
whether the HISAT2 index was built splice-aware.

#### The transcriptome is cut from the genome, not downloaded

The pseudo-aligners need a transcript FASTA, and the pipeline derives it from
`--genome_fasta` and `--gtf` with `gffread` rather than taking a downloaded
one. The FASTA headers are then the GTF's own `transcript_id` values, so the
transcriptome and the annotation describe the same transcripts by construction.

That matters because Ensembl's own files disagree with the GTF in both
directions.

They carry transcripts the GTF does not. `cdna.all.fa.gz` includes patch and
haplotype scaffolds the primary-assembly GTF omits, 14,212 of them on GRCh38
release 116. Those copies take reads from their primary counterparts, and every
transcript-level analysis has to reconcile the two sets before it can run.

They also omit far more than they add, which is the larger effect.
`cdna.all.fa.gz` is cDNA only: 465,769 transcripts against the GTF's 646,577.
The roughly 198,000 missing are almost all lncRNA, which Ensembl ships
separately in `ncrna.fa`. Most lncRNAs are Pol II products, capped and
poly-adenylated, so a poly-A library captures them, and excluding them from the
index pushes their reads onto whichever mRNA shares sequence with them.

> **Results are not comparable across this change.** A GTF-derived
> transcriptome quantifies roughly 40% more features than `cdna.all` did.
> Gene-level counts shift where a gene overlaps an lncRNA, and transcript-level
> tests carry a larger multiple-testing burden. Rebuild your Salmon and
> Kallisto indexes, and do not compare transcript-level results produced either
> side of it. The biotypes that a poly-A library genuinely will not capture,
> miRNA, snoRNA and snRNA, come to about 4,800 of the 646,577.

The derived FASTA is published as `transcripts.fa.gz` next to the index.
**Pass that file to `--transcript_fasta` on runs using `--isoform_switch`**,
not the downloaded cDNA, because the index was built from it and anything else
reintroduces the mismatch.

`--transcript_fasta` still overrides the derivation at build time, for a
curated or non-Ensembl transcriptome. It warns when you do, because nothing can
check that a supplied FASTA matches the GTF and a mismatch stays silent until a
downstream tool refuses the pairing.

### HISAT2 index memory, and when it silently degrades

A **splice-aware** HISAT2 index (`hisat2-build --ss --exon`) is built from the
splice sites and exons extracted from the GTF, and peak memory is driven by that
graph, not by the genome. For a mammalian annotation it is very large. The
pipeline estimates the requirement from the GTF rather than assuming a flat
figure:

```
memory = 8 GB + 45 GB per GB of uncompressed GTF
```

| Species (Ensembl 116) | GTF (gz) | Estimated requirement |
|---|---|---|
| Human GRCh38 | 135 MB | **~204 GB** |
| Mouse GRCm39 | 103 MB | ~158 GB |
| Zebrafish GRCz11 | 17 MB | ~34 GB |
| *C. elegans* / fly | 7–8 MB | ~15–16 GB |
| Yeast R64 | 0.6 MB | ~9 GB |

The estimate is then capped by `--max_memory`. **If the cap is below the
estimate, `HISAT2_BUILD` does not fail: it drops `--ss`/`--exon` and builds a
non-splice-aware index instead**, logging:

```
WARN  [HISAT2_BUILD] Only 128 GB available but ~204 GB is needed to build a
  splice-aware index from Homo_sapiens.GRCh38.116.gtf.gz.
  Building WITHOUT --ss/--exon. HISAT2 still aligns across junctions using its
  own model, but sensitivity to novel junctions is reduced.
```

This is deliberate: an under-provisioned run produces a usable index rather
than being killed by the OOM reaper. But it is easy to miss in a long log, and
the resulting index is **not** equivalent. Check for that warning whenever you
build a HISAT2 index for a mammalian genome.

To force the splice-aware build, raise the ceiling *and* make sure a node that
large exists:

```bash
nextflow run main.nf --build_indices --aligner hisat2 \
    --genome_fasta genome.fa.gz --gtf annotation.gtf.gz \
    --max_memory 204.GB --outdir indices/human -profile docker
```

`--hisat2_build_memory` overrides the estimate directly (e.g. `200.GB`) if you
would rather set the figure yourself. Note this affects **index building only**:
alignment with `--aligner hisat2` is unaffected, and building once on a
high-memory machine then reusing the index with `--hisat2_index` avoids the
problem entirely.

---

## 4. Mode 3: Run the analysis

### 4.1 Prepare the samplesheet

```csv
sample,R1,R2,condition
ctrl_1,/data/ctrl_1_R1.fastq.gz,/data/ctrl_1_R2.fastq.gz,REF
ctrl_2,/data/ctrl_2_R1.fastq.gz,/data/ctrl_2_R2.fastq.gz,REF
treat_1,/data/treat_1_R1.fastq.gz,/data/treat_1_R2.fastq.gz,treatment
treat_2,/data/treat_2_R1.fastq.gz,/data/treat_2_R2.fastq.gz,treatment
```

- Name the control/baseline group **`REF`**, or pass `--reference_level <name>`
  if you called it something else, so fold changes and PSI differences are
  oriented as "treatment vs control". It reaches DESeq2, edgeR, rMATS, DEXSeq,
  diffSplice and IsoformSwitchAnalyzeR alike, and a level you name must exist in
  the samplesheet or the run stops at launch (see README → Samplesheet format).
- Leave `R2` empty for single-end reads.
- Provide **at least 2 conditions and at least 2 replicates per condition**:
  this is enforced (DESeq2/edgeR cannot estimate dispersion otherwise).
- Optionally add a **`batch`** column (or other covariate columns) to model
  confounders in the differential-expression design. See §4.6.

The samplesheet is validated before the run starts: if a required column is
missing, a sample id is duplicated, a FASTQ path does not exist, or the
condition/replicate minimums are not met, the run aborts immediately with a
list of every problem found. (When `--stop_at preQC`/`postQC` skips
differential expression, the condition/replicate rules become warnings.)

> **Condition names have to be valid R names.** So do `batch` and `--design`
> covariate values. DESeq2 builds its coefficient names from
> `make.names()`-sanitised levels and the analysis scripts reconstruct that name
> to look a contrast up, so `TGF-beta`, `6h` and `Ctrl 1` each produce a name
> DESeq2 does not have, and the lookup failed after alignment and quantification
> had already run. Use letters, digits, `.` and `_` only, starting with a letter:
> `TGF-beta` becomes `TGFbeta` or `TGF_beta`, and `6h` becomes `h6` or `T6h`. The
> validator refuses the value at launch and names the replacement. Covariate
> values matter less, since nothing rebuilds their coefficient names by hand, but
> a `timepoint` of `6h` still reaches `resultsNames()` as `timepointX6h`.

### 4.2 Worked scenarios

**Scenario A: comprehensive STAR run** (fusions + splicing + DE + enrichment):

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --aligner star \
    --star_index indices/human/star_index \
    --gtf references/human/Homo_sapiens.GRCh38.110.gtf.gz \
    --strandedness reverse \
    --ctat_lib /refs/GRCh38_gencode_v37_CTAT_lib/ctat_genome_lib_build_dir \
    --read_length 150 \
    --diffsplice \
    --gmt references/human/gmt/c2_kegg.gmt \
    --organism hsapiens \
    --outdir results \
    -profile docker
```

**Scenario B: Salmon transcript-level analysis (isoform switching + DTU + diffSplice):**

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --aligner salmon \
    --salmon_index indices/human/salmon_index \
    --gtf references/human/Homo_sapiens.GRCh38.110.gtf.gz \
    --transcript_fasta indices/human/transcripts.fa.gz \
    --isoform_switch \
    --dtu \
    --diffsplice \
    --outdir results \
    -profile docker
```

> When `--gtf` is supplied, Salmon/Kallisto transcript quantification is
> summarised to gene level by **tximport** and run through DESeq2/edgeR and the
> enrichment stages: the same downstream analysis as the genome aligners.
> Salmon additionally supports isoform-switch analysis. `--dtu` adds a DEXSeq
> **differential transcript usage** test (Salmon or Kallisto) that flags genes
> whose isoform proportions shift between conditions. It is opt-in because
> DEXSeq is compute-heavy. `--diffsplice` adds edgeR's `diffSpliceDGE` test:
> transcript-level usage on the Salmon/Kallisto route, exon-level usage on the
> STAR/HISAT2 route (it also needs `--gtf`). Without `--gtf`, DE, DTU and
> diffSplice are skipped (no transcript-to-gene map can be built). Every
> DE / DTU / diffSplice result table carries `gene_name` and `gene_biotype`
> columns parsed from the GTF, so the outputs are readable at a glance.
>
> All three get their own section in `quarto_report/analysis_report.html`, with
> the counts, a searchable table, the per-gene figures and a cross-reference
> against the gene-level DE calls, so nothing here is findable only by opening
> the CSVs. Each test needs a gene with two or more
> features of the kind the run quantified, and where the annotation has none
> they write empty files: the report says so rather than showing a blank table.
> See [OUTPUTS.md §16](OUTPUTS.md) for what each section holds.

**Scenario C: standard HISAT2 run:**

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --aligner hisat2 \
    --hisat2_index indices/human/hisat2_index \
    --gtf references/human/Homo_sapiens.GRCh38.110.gtf.gz \
    --strandedness reverse \
    --outdir results \
    -profile docker
```

### 4.3 Strandedness

`--strandedness` sets the library strand setting for featureCounts (the genome
aligners) and for kallisto.

| Setting | Behaviour |
|---|---|
| `auto` *(default)* | STAR/HISAT2: RSeQC `infer_experiment` measures the strandedness of every sample and feeds the verdict straight into featureCounts. Kallisto: no BAM exists to inspect, so kallisto runs library-type-agnostic (see below). |
| `unstranded` | Force unstranded (`featureCounts -s 0`; no kallisto strand flag). |
| `reverse` | Force reverse-stranded (`featureCounts -s 2`; `kallisto --rf-stranded`): Illumina TruSeq Stranded mRNA and most dUTP kits. |
| `forward` | Force forward-stranded (`featureCounts -s 1`; `kallisto --fr-stranded`): ligation-based / some older kits. |

With the default `auto`, the pipeline detects strandedness per sample for the
genome aligners (STAR/HISAT2): each sample's verdict is written to
`results/rseqc/<sample>.strandedness.txt` and applied to its featureCounts run.
Set `--strandedness` explicitly only to override the inference.

> **An unstranded library costs you overlapping genes.** featureCounts discards
> a read that fits two annotated genes, and without a strand to separate them an
> antisense neighbour counts as a second gene. Measured on two unstranded human
> samples: 6.7% of reads dropped as ambiguous and another 23 to 30% as
> multi-mapping, 1,719 genes (11.9% of those expressed) at under half of
> Salmon's count, and 247 reading zero where Salmon had 20 or more. MALAT1 is
> the clearest case, 2 against 24,546, with the antisense TALAM1 across it. The
> reverse-stranded yeast cohort dropped 0.38% by the same measure.
>
> Nothing in `--strandedness` fixes this: `auto` reports what the library is. If
> the reads are unstranded and overlapping loci matter to the result, quantify
> with Salmon or Kallisto, which apportion such reads instead of dropping them.
> The cost runs the other way on genes under about 500 bp, where Salmon divides
> by an effective length near the fragment length.

**Salmon** auto-detects library type internally (`--libType A`), so it needs no
setting and `--strandedness` reaches nothing on that route. Setting one anyway
is not an error, but the pipeline warns and records a notice, because a flag
that is accepted and discarded in silence is worse than one that is refused.
Salmon writes what it detected to `results/salmon/<sample>/lib_format_counts.json`,
where `expected_format` and `strand_mapping_bias` give the verdict and how
clear-cut it was. **Kallisto** has no equivalent and produces no BAM for RSeQC, so it
*cannot* auto-detect: with `auto` (or `unstranded`) it runs without a strand
flag. If your library is stranded and you use kallisto, pass `--strandedness
forward` or `reverse` explicitly so the `--fr-stranded` / `--rf-stranded` flag
is applied (the pipeline logs a warning when kallisto runs with `auto`).

Two further options act on the reads before they reach the aligner: `--umi` for
UMI deduplication and `--remove_rrna` for rRNA filtering. Both are in
[4.10](#410-umi-handling-and-rrna-removal---umi---remove_rrna).

### 4.4 Staging with `--stop_at`

| Value | Pipeline stops after |
|---|---|
| `preQC` | FastQC + fastp trimming, plus UMI extraction and rRNA filtering when asked for |
| `postQC` | Alignment, BAM indexing, UMI deduplication, RSeQC, BigWig, dupRadar |
| `DE` | featureCounts + DESeq2 + edgeR, and the transcript-usage analyses: `--dtu`, `--diffsplice`, `--isoform_switch` |
| `GSEA` *(or unset)* | Everything, incl. enrichment, fusions, splicing |

`--isoform_switch` moved into the `DE` stage in 1.9.0. It needed full depth
before that, which put a transcript-usage analysis after gene-set enrichment. A
`--stop_at DE` command that asks for it now produces `isoform_switch_output/`
where it produced nothing. Fusion calling (`--ctat_lib`) still needs full depth,
and rMATS with it: one reads STAR's chimeric junctions and the other the BAMs,
neither the quantification.

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index indices/human/star_index \
    --gtf references/human/annotation.gtf --stop_at postQC -profile docker
```

**`postQC` is the checkpoint worth using on a cohort you have not seen before.**
It runs everything that tells you whether the libraries are usable, dupRadar
included, and stops before the expensive half: rMATS, DESeq2, edgeR, the
transcript-usage tests and enrichment. Read `multiqc/` and
`dupradar/`, then continue with the same command minus `--stop_at` and with
`-resume`:

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index indices/human/star_index \
    --gtf references/human/annotation.gtf -profile docker -resume
```

Nextflow serves the alignments from its cache, so nothing is realigned. Dropping
a bad library at this point costs one QC run rather than a whole analysis, which
is the entire reason dupRadar is gated here rather than later.

### 4.5 Which condition results are measured against (`--reference_level`)

One condition is the **baseline**: the denominator of every contrast. It decides
which way results point, so it is worth being deliberate about.

It defaults to a condition literally named `REF`. If your control group is called
something else, name it:

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index /path/to/star_index --gtf /path/to/genes.gtf \
    --reference_level Untreated \
    --outdir results -profile docker
```

With `--reference_level Untreated` and a `Treated` group, you get
`Treated_vs_Untreated`, and:

| Result | Positive value means |
|---|---|
| `log2FoldChange` (DESeq2), `logFC` (edgeR) | Higher expression in `Treated` |
| `IncLevelDifference` (rMATS) | Higher inclusion in `Treated` |

The setting reaches **DESeq2, edgeR, rMATS, DEXSeq and edgeR diffSplice**, so
every contrast in the run is oriented the same way. It is recorded in
`pipeline_info/run_manifest.json` and shown as **Baseline** in the analysis
report, so a reader of the report alone can tell what the numbers are relative
to.

**A level you name must exist in the samplesheet.** The run stops at launch if it
does not, listing the conditions that were found: a mistyped baseline would
otherwise produce a complete, plausible set of results oriented against the wrong
condition.

> If you name nothing and no group is called `REF`, conditions are ordered
> alphabetically, the direction is arbitrary, and each tool says so in the log.

### 4.6 What counts as significant (`--padj_cutoff`, `--lfc_cutoff`)

One pair of numbers decides it, and everything downstream uses the same pair:
the volcano figures for both tools, the shrinkage diagnostic, the gene lists
sent to gProfiler, and every count in the report.

| Parameter | Default | Applies to |
|---|---|---|
| `--padj_cutoff` | `0.05` | DESeq2 `padj`, edgeR `FDR` |
| `--lfc_cutoff` | `1` | DESeq2 `log2FoldChange`, edgeR `logFC`. 1 is a two-fold change; `0` selects on the adjusted p-value alone |

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index /path/to/star_index --gtf /path/to/genes.gtf \
    --padj_cutoff 0.01 --lfc_cutoff 1.5 \
    --outdir results -profile docker
```

The run records the pair it used in `pipeline_info/run_manifest.json` under
`analysis`, and the report reads them back from there, so a results directory
states the rule its own numbers were produced under.

Two things worth knowing before changing them.

`--lfc_cutoff` is applied to DESeq2's apeglm-shrunken `log2FoldChange`, which is
DESeq2's own recommendation for thresholding. Shrinkage pulls estimates toward
zero, so `1` on the shrunken value is a stricter filter than `1` on the raw Wald
estimate, and the genes it removes are those whose apparent effect was weakly
supported. Both columns are in every results CSV, so you can threshold the
unshrunken `log2FoldChange_MLE` yourself if you prefer. edgeR's `logFC` is not
shrunk that way, which is one reason the two tools differ at the margin.

Neither parameter touches gProfiler's own significance threshold on the
enrichment p-value, which is a different test on a different quantity and is
left at gProfiler's `g_SCS` correction at 0.05.

### 4.7 Batch effects & covariates

The gene-level differential-expression model (DESeq2 and edgeR) defaults to
`~ condition`. To adjust for a confounder there are two ways:

- **Quick way: a `batch` column.** Add a `batch` column to the samplesheet;
  the pipeline detects it and the model automatically becomes
  `~ batch + condition` for both DESeq2 and edgeR.
- **Full control: `--design`.** Pass an explicit model formula, e.g.
  `--design "~ sex + batch + condition"`. Every variable in the formula must be
  a samplesheet column, and `condition` must be included: it stays the
  variable contrasted, so the result tables and the downstream GSEA / gProfiler
  steps are unchanged. An explicit `--design` overrides the automatic `batch`
  behaviour.

```csv
sample,R1,R2,condition,batch
ctrl_1,/data/ctrl_1_R1.fastq.gz,/data/ctrl_1_R2.fastq.gz,REF,b1
ctrl_2,/data/ctrl_2_R1.fastq.gz,/data/ctrl_2_R2.fastq.gz,REF,b2
treat_1,/data/treat_1_R1.fastq.gz,/data/treat_1_R2.fastq.gz,treatment,b1
treat_2,/data/treat_2_R1.fastq.gz,/data/treat_2_R2.fastq.gz,treatment,b2
```

Covariates are modelled as categorical factors. Avoid a covariate that is
fully confounded with `condition` (e.g. every `REF` sample in one batch and
every treated sample in another): the model would be rank-deficient and
DESeq2/edgeR would abort. `--design` covers the gene-level DE tests; rMATS, DTU
and diffSplice keep their own designs.

### 4.8 Starting from a count matrix (`--counts`)

If you already have a gene count matrix, from a previous run, a collaborator,
or a public dataset (e.g. a GEO supplementary file), you can skip QC and
alignment and enter the pipeline directly at differential expression. DESeq2,
edgeR, GSEA, gProfiler and the analysis report all run as normal.

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --counts counts.tsv \
    --gtf references/human/annotation.gtf \
    -profile docker
```

- **`--input` is still required**: the samplesheet supplies `condition` (and any
  `batch` / `--design` covariates). With `--counts` the `R1`/`R2` columns are
  optional and ignored, so a minimal samplesheet is just:

  ```csv
  sample,condition
  ctrl_1,REF
  ctrl_2,REF
  treat_1,treatment
  treat_2,treatment
  ```

- **`--gtf` is required**: results are annotated with gene symbols and biotypes,
  never bare gene IDs. The GTF should match the annotation the counts were
  generated against; the run reports the fraction of matrix genes it could
  annotate and aborts if that fraction is implausibly low (a sign the matrix and
  GTF are different genome builds).

**Two matrix layouts are accepted, auto-detected:**

1. **featureCounts wide output**: the pipeline's own `featurecounts/*.txt`, or
   any multi-sample featureCounts table. The `Geneid, Chr, Start, End, Strand,
   Length` annotation columns are dropped; the remaining columns are samples.
   Count columns named after BAM paths are matched back to the samplesheet by
   file/path name.
2. **Plain matrix**: first column gene IDs, every other column a sample; tab- or
   comma-delimited.

   ```
   gene_id   ctrl_1  ctrl_2  treat_1  treat_2
   ENSG0001  142     156     87       91
   ```

Every samplesheet sample must map to exactly one count column (matched by exact
name or path token, so a numeric id like `100` will not accidentally match
`1100`); the run aborts and lists any sample it cannot place. Column order in the
matrix does not matter: columns are reordered to the samplesheet.

**Reading is tolerant of common GEO quirks.** The matrix may be gzipped
(`.tsv.gz` / `.csv.gz`, the usual form of GEO supplementary files) and is read
directly. The delimiter (tab or comma) is auto-detected, and a gene-ID column
with no header (a leading tab/comma before the sample names, as many GEO
matrices have) is handled correctly. Extra annotation columns (a gene-symbol or
length column) are ignored as long as every samplesheet sample still maps to a
column.

**Not accepted** (each rejected up front with a clear message):

- **Normalised values**: TPM, FPKM/RPKM, or DESeq2-/CPM-normalised matrices.
  DESeq2 and edgeR require raw integer counts, so any non-integer matrix is
  rejected; obtain the raw counts instead.
- **Salmon/Kallisto *estimated* gene counts as a flat matrix**: non-integer, and
  they lose the transcript-length offsets that length-aware DE needs. Re-run
  those datasets through the pseudo-aligner (`--aligner salmon|kallisto`), which
  imports them correctly via tximport.
- **Matrices keyed by Entrez or RefSeq IDs** (e.g. `7157`, `NM_000546`). A GTF is
  keyed by Ensembl/GENCODE gene IDs and symbols, so these cannot be annotated and
  fail the annotation-match check. Map the IDs to Ensembl gene IDs or symbols
  first.

Splicing, DTU, isoform-switch and fusion analyses also need reads/BAMs and
cannot run from a count matrix.

---

### 4.9 Credit for the people who did the analysis

Results outlive the machine that made them. Once a results directory has been
copied to a share or emailed to a collaborator, nothing in it says who produced
it, which is the question that comes up months later when a figure needs
explaining. For anyone running analyses as a service, in a core facility or
otherwise, it is also the record that credit is claimed from.

The quick way, for one person:

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index /path/to/star_index --gtf /path/to/genes.gtf \
    --run_by "Jane Doe" --run_by_orcid 0000-0002-1825-0097
```

#### Set it once instead of typing it

Nobody retypes a sixteen-digit identifier per run, so put it in
`$HOME/.nextflow/config`, which Nextflow reads on every run. This is also how
you state CRediT roles, a facility and an affiliation:

```groovy
params.run_contributors = [[
    name        : 'Jane Doe',
    orcid       : '0000-0002-1825-0097',
    roles       : ['formal-analysis', 'data-curation'],
    affiliation : 'https://ror.org/02jx3x895',
    facility    : 'UCL Genomics',
    facility_id : 'RRID:SCR_000000'
]]
```

Put the same block in a `nextflow.config` in the launch directory instead when
several people work under one shared account, so the identity belongs to the
project rather than to the login.

`run_contributors` is a list, so a run can credit more than one person with
different roles:

```groovy
params.run_contributors = [
    [ name: 'Jane Doe',      orcid: '0000-0002-1825-0097',
      roles: ['formal-analysis', 'software'] ],
    [ name: 'A Supervisor',  orcid: '0000-0001-5598-6274',
      roles: ['supervision', 'funding-acquisition'] ]
]
```

#### Roles are CRediT, and they are checked

`roles` takes CRediT contributor roles (ANSI/NISO Z39.104-2022) as lowercase
hyphenated tokens. The fourteen valid values:

```
conceptualization        funding-acquisition      resources
data-curation            investigation            software
formal-analysis          methodology              supervision
project-administration   validation               visualization
writing-original-draft   writing-review-editing
```

A token that is not one of those stops the run before any process is scheduled,
listing every problem at once and printing the valid set. This is deliberate: a
misspelled role would otherwise produce metadata claiming conformance to a
standard for a role that does not exist, and nothing downstream would catch it.
Each role is stored in the manifest as its resolvable URI, for example
`https://credit.niso.org/contributor-roles/formal-analysis/`.

Give a name and ORCID with no `roles` and you are credited with
`formal-analysis`, since running the pipeline is what that role describes. The
manifest marks it `roles_declared: false` so a reader can tell an inferred role
from a claimed one.

#### What gets credited, and what does not

Three different claims end up in the same record, and they are not
interchangeable:

| Claim | Where it comes from | Changes between runs? |
|---|---|---|
| Who wrote the pipeline | `manifest.contributors` in `nextflow.config` | No |
| What licence the results carry | `manifest.license` | No |
| Who did this analysis | `run_contributors`, or `--run_by` | Yes |

Editing the `manifest` scope is only appropriate if you have forked the pipeline
and are changing it. Running it does not make you its author, and claiming
authorship of the software in a record that also claims your analysis roles
muddies both. Your contribution as an analyst belongs in `run_contributors`,
which is exactly what it is for.

Credit is recorded, never inferred from activity. The pipeline will not decide
you deserve a role because a process ran under your login. The only inference it
makes is the narrow one above: give a name and an ORCID and it concludes you did
`formal-analysis`, flagged as inferred. Everything else has to be stated.

That matters because CRediT roles are claims about people. A record naming the
wrong analyst, or crediting someone who merely had a shell open, is worse than
no record: it is a false attribution that outlives the run and cannot afterwards
be told apart from a true one. Hence the fields a reader should check before
trusting an attribution, `source` and `roles_declared`, both described in
[OUTPUTS.md §17](OUTPUTS.md#17-execution-metadata-pipeline_info).

#### The project the run belongs to (`params.project`)

Contributors answer who did the work. A project record answers what the work was
part of, and it is the level at which a funder, a data owner and a project
identifier make sense. It changes rarely, so it belongs in a `nextflow.config`
beside the data rather than in your home config:

```groovy
params.project = [
    name              : 'Yeast osmotic stress response',
    raid              : '10.12345/abc123',
    rights_holder     : '0000-0001-5598-6274',
    rights_holder_name: 'Nicholas Owen',
    funder            : 'https://ror.org/03x94j517',
    funder_name       : 'Medical Research Council',
    grant             : 'MR/X000000/1'
]
```

| Field | What it takes |
|---|---|
| `raid` | A [RAiD](https://raid.org) (ISO 23527:2022), the persistent identifier for a research activity. RAiDs are DataCite DOIs, so `10.12345/abc123` and `https://raid.org/10.12345/abc123` are the same thing and either resolves through doi.org as well. Stored as the raid.org URL |
| `funder` | A [ROR](https://ror.org) identifier. RAiD is explicitly not for organisations or for grants, so the funder and the grant number are recorded separately |
| `rights_holder` | Who owns the data. An ORCID for a person, a ROR for an organisation, or a plain name if neither applies |
| `grant` | The grant reference as the funder writes it |
| `funder_name`, `rights_holder_name` | Display names. An identifier resolves but reads as nine characters of hex, so the report shows the name and links the identifier behind it: "Medical Research Council 03x94j517" rather than the bare id. Both optional, and either can be given without its identifier |

Every identifier is checked at launch and the run stops on a malformed one. An
identifier that does not resolve is worse than an absent one: it reads as
provenance while pointing nowhere, and a reader cannot tell it from a good one
without trying it.

Note that `rights_holder` is not a CRediT role, deliberately. CRediT describes
contributions to a piece of work; owning the data is a rights relation over it.
Someone who owns the data and also contributed gets both, their ownership here
and their roles in `run_contributors`.

RAiD registration is not yet uniform worldwide. The ARDC is the registration
authority for Australia and New Zealand, SURF covers Europe, and elsewhere is
arranged with the ARDC directly, so check whether your institution can mint one
before planning around it. Everything else in the block works without it.

#### A Workflow Run RO-Crate beside the results

Everything above is recorded in `run_manifest.json`, which only this pipeline's
readers understand. Every run also writes `ro-crate-metadata.json`, a
[Workflow Run RO-Crate](https://www.researchobject.org/workflow-run-crate/):
standard JSON-LD that WorkflowHub, repositories and other tools can read. It is
on by default, because provenance that has to be remembered is not provenance.
`--ro_crate false` turns it off.

Nothing to run afterwards. The crate is finished before the pipeline exits, and
the console says what went into it:

```
 RO-Crate: 867 entities, 145 files hashed, 6 result folders expanded (175 files), 1 contributor(s), project
```

Two pieces produce it. The [nf-prov](https://github.com/nextflow-io/nf-prov)
plugin writes the execution graph: one `CreateAction` per task with its inputs,
outputs and timings, and conformance to the three Workflow Run RO-Crate
profiles. `lib/CrateEnricher.groovy` then adds what the plugin has no slot for,
reading it from `run_manifest.json` so there is one source and nothing to drift:

| | |
|---|---|
| Integrity | `sha256`, `contentSize` and `dateModified` on every published file. The plugin records none, which leaves a crate naming files that a reader cannot verify |
| Result contents | `hasPart` on the directory outputs. The plugin leaves `deseq2_output` and the rest as bare folder names, so the result tables are undescribed |
| Credit | Every contributor as a `Person` behind `Role` entities carrying CRediT URIs. The plugin's config holds exactly one agent and no roles |
| Project | The `ResearchProject` with its RAiD, the funder, the grant and the rights holder |

It runs in a JVM shutdown hook rather than in the pipeline, because nf-prov
writes the crate about 1.6 seconds after the last Nextflow hook returns, so
nothing inside the run can see the file.

Launching as `nextflow run main.nf` leaves the crate without a repository URL,
which it warns about; launching by canonical name,
`nextflow run nicholas-owen/rnaseq-flow`, records it, and is worth doing for a
crate meant to travel.

#### When nobody says who they are

None of this is required. With nothing set, the pipeline records the launching
account's user name, assigns **no** roles, and sets `source` to `system_user`.
A login that happened to be in use is not a claim anyone made, so it earns no
credit, and the report says as much next to the name.

Everything lands in `attribution.contributors` in
[`pipeline_info/run_manifest.json`](OUTPUTS.md#17-execution-metadata-pipeline_info)
and in the Attribution group of the analysis report, alongside the pipeline's
own licence, DOI and authorship, which come from the `manifest` scope in
`nextflow.config` and do not change between runs.

### 4.10 UMI handling and rRNA removal (`--umi`, `--remove_rrna`)

Two optional steps between read QC and alignment. Both are off by default,
because both cost run time and neither is right for every library.

#### `--umi`: deduplicate on the unique molecular identifier

A UMI is a random barcode ligated to each molecule before amplification, so two
reads at the same position with the same UMI came from one original molecule and
two with different UMIs did not. Without it, PCR duplicates are
indistinguishable from genuinely abundant transcripts, and the usual advice for
bulk RNA-seq is to leave duplicates alone rather than guess. A UMI turns the
guess into a measurement.

It runs as two steps around the aligner:

| Step | When | What it does |
|---|---|---|
| `umi_tools extract` | Before fastp | Moves the UMI out of the read sequence and into the read name. Before trimming, because the UMI is the first few bases and quality trimming would take part of it |
| `umi_tools dedup` | After alignment and indexing | Collapses reads that share a position and a UMI, and writes `results/umitools/<sample>.dedup.bam` |

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index indices/human/star_index \
    --gtf references/human/annotation.gtf \
    --umi --umitools_bc_pattern NNNNNNNN \
    -profile docker
```

`--umitools_bc_pattern` is required and describes the layout of read 1: `N` is a
UMI base, `X` a base to keep, `C` a cell barcode. `NNNNNNNN` is an 8 bp UMI at
the very start of the read, which covers most bulk kits. `--umitools_bc_pattern2`
does the same for read 2, for the chemistries that carry a UMI on both mates;
leave it unset and read 2 keeps its full sequence while the read-1 UMI is
written into both read names.

Get the pattern from your kit's datasheet, and then check it. This is the one
setting here that can be wrong without anything failing: `umi_tools` collapses
reads on whatever bases it was told to take, and no later step can tell a
correct pattern from an incorrect one. The run records what it used in
`pipeline_info/run_manifest.json` under `analysis.read_processing`, and the
Quarto report shows it in the run overview, so the value is checkable after the
fact rather than only visible in a shell history.

**Deduplication only happens on `--aligner star` and `hisat2`.** `umi_tools
dedup` reads a coordinate-sorted BAM, and Salmon and kallisto produce none. A
`--umi` run on either still extracts the UMI, and then nothing uses it: the
quantification counts PCR duplicates exactly as it would without the flag. The
run says so on the console, in the report, and in the manifest as
`dedup_applied: false`. If your library has UMIs and you want them used, pick a
genome aligner.

With `--umi` the deduplicated BAM is what everything downstream reads: RSeQC,
the coverage tracks, rMATS and featureCounts all take
`results/umitools/<sample>.dedup.bam` rather than the aligner's own BAM, which
stays in `results/star/` or `results/hisat2/` for comparison.
`umi_tools dedup` is single-threaded and its memory scales with the number of
reads at the busiest position, so a deep library over a small transcriptome is
the expensive case.

#### `--remove_rrna`: filter rRNA out before alignment

Worth doing when the library was made without poly(A) selection. Total-RNA and
rRNA-depletion kits leave anywhere from a few percent to tens of percent rRNA
behind, and those reads consume depth and inflate the TPM denominator. A poly(A)
library is usually under 1% rRNA, where SortMeRNA costs more run time than it
returns.

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index indices/human/star_index \
    --gtf references/human/annotation.gtf \
    --remove_rrna --rrna_fasta references/rrna/smr_v4.3_default_db.fasta \
    -profile docker
```

`--rrna_fasta` is required and is the rRNA sequences to match against. The usual
choice is the default database SortMeRNA ships with,
`data/rRNA_databases/smr_v4.3_default_db.fasta` in its release tarball
([4.3.7 on GitHub](https://github.com/sortmerna/sortmerna/releases)), which
covers the SILVA bacterial, archaeal and eukaryotic SSU and LSU sets plus the
Rfam 5S and 5.8S families. It is about 15 MB. A glob works too, if you would
rather point at several FASTA files:

```bash
--remove_rrna --rrna_fasta 'references/rrna/*.fasta'
```

Quote the glob so the shell passes it through rather than expanding it; the
pipeline resolves it and SortMeRNA gets one `--ref` per file. Do not point this
at a genome: SortMeRNA builds an index into the task directory on every sample,
which is seconds for the default database and hours for a genome.

Only the non-rRNA reads go to the aligner, so the percentage in
`results/sortmerna/<sample>.sortmerna.log` is the share of the library that the
rest of the results never see. Both percentages also appear in the MultiQC
report, next to the UMI duplicate rate when `--umi` was used.

### 4.11 Duplication QC (`--skip_dupradar`)

Runs by default on `--aligner star` and `hisat2` when `--gtf` is given. Picard
MarkDuplicates flags duplicates and dupRadar measures them, producing
`dupradar/` ([OUTPUTS.md §2](OUTPUTS.md#2-alignment-star-or-hisat2)). Neither
step removes a read, and there is no option to.

The question it answers is one a single duplication percentage cannot. A highly
expressed gene produces reads at the same coordinates honestly, so a library at
60% duplication might be deeply sequenced or might be a failed prep, and the
number alone does not say which. dupRadar plots each gene's duplication rate
against its expression: duplication at the right of that plot, where expression
is high, is expected, and duplication at the left is the artefact signature.
The fitted intercept is that left-hand value, and it is in the MultiQC general
statistics table as `dupInt`. It is an odds rather than a percentage: the odds
of a read being a duplicate at 1 read per kilobase, so 0.05 is a rate of about
5% and 1 is a rate of one half.

```bash
nextflow run main.nf --input samplesheet.csv --aligner star \
    --star_index indices/human/star_index \
    --gtf references/human/annotation.gtf \
    --skip_dupradar \
    -profile docker
```

Pass `--skip_dupradar` on its own to turn both steps off. Do not pass it a
value: `--skip_dupradar false` is a double negative, and omitting the flag is
how you ask for the step.

Reasons to skip it: Picard adds a pass over every BAM and dupRadar counts each
one twice, which is real time on a large human cohort, and neither runs at all
on Salmon or kallisto, which produce no BAM. Otherwise leave it on. It is the
only thing in the pipeline that can tell you a library is not worth analysing
before you analyse it, which is what makes `--stop_at postQC`
([4.4](#44-staging-with---stop_at)) worth running first on a new cohort.

There is no pass or fail. Compare samples of similar depth within a run, and
treat an outlier as a library to drop, re-prep or re-sequence. Deep sequencing
does not explain a high intercept: it raises the overall duplication rate, not
this value.
The console prints the range and names the highest sample at the end of every
run that computed it.

With `--umi`, dupRadar measures the BAM from before deduplication, which is the
only point where there is still duplication to measure. Reading its intercept
against the UMI-aware count in `umitools/<sample>.dedup.log` is what tells you
whether the UMIs were worth including in the prep.

---

## 5. Profiles & execution

| Profile | Effect |
|---|---|
| `-profile docker` | Run every process in its Docker container |
| `-profile singularity` | Use Singularity/Apptainer (HPC-friendly) |
| `-profile conda` | Create per-process Conda environments |
| `-profile sge` | Submit to an SGE cluster (UCL Myriad/Kathleen/Young), with Singularity |
| `-profile slurm` | Submit to a Slurm cluster, any site, with Singularity ([below](#running-on-a-slurm-cluster--profile-slurm)) |
| `-profile tre` | Air-gapped running: takes every image from the offline bundle ([below](#running-without-internet-access-tre--air-gapped)) |

Add `-resume` to continue from cached results after an interruption or a
parameter tweak:

```bash
nextflow run main.nf --input samplesheet.csv ... -profile docker -resume
```

> **Reusing one `--outdir` across settings.** Nextflow's own default is not to
> replace a published file on a resumed run, so a step taken from the cache
> would leave the previous run's output in place: change `--padj_cutoff`, run
> again, then go back with `-resume`, and the run is right while the folder
> holds the other run's tables. The pipeline sets `overwrite` on every
> published file so this cannot happen, at the cost of copying them again on
> each resume. `--publish_overwrite false` takes that cost back if you resume
> often on large BAMs and accept the risk.
>
> What no setting can fix is a file the new run does not produce. Change
> `--reference_level` and the contrast is in the filename, so
> `deseq2_results_TGFb_vs_REF.csv` stays beside the new
> `deseq2_results_TGFb_vs_Untreated.csv`. The run warns when the folder already
> holds different settings, and the answer is a fresh `--outdir` per setting if
> the results are to be read as a set.

### Running on an SGE cluster (`-profile sge`)

`conf/sge.config` targets the UCL Research Computing clusters. Use it alone: it
already enables Singularity, so do **not** combine it with `-profile singularity`:

```bash
nextflow run main.nf -profile sge \
    --input samplesheet.csv --aligner star \
    --star_index /path/to/star_index --gtf /path/to/genes.gtf \
    --outdir results
```

Run it from a login node inside `screen`/`tmux` (or as a small submitted job) so
the Nextflow head process survives your session: it stays alive orchestrating
jobs while the work runs on compute nodes.

What the profile does: requests memory **per core** in the form SGE expects
(`-l mem=<X>M`, multiplied by the slots in `-pe smp N`), requests node-local
scratch (`-l tmpfs=`) and runs each task there, routes any job needing more than
a standard node's 4.4 GB/core to the high-memory nodes (`-ac allow=IB`), and
points the Apptainer cache and temp directory at `$HOME/Scratch`.

**Check these before a large run:**

- **`max_time`** is set to `48.h`, and `max_memory`/`max_cpus` to a Myriad
  standard (D) node: 160 GB usable, 36 cores. Verify against the
  [Myriad docs](https://www.rc.ucl.ac.uk/docs/Clusters/Myriad/) and your
  entitlement; a request above the queue limit or a node's usable RAM is
  *rejected at submission*, not queued.
- **The generated `qsub` line.** On the first run, check the scheduler
  directives Nextflow produced: `grep '^#\$' work/<hash>/.command.run`. Depending
  on the Nextflow version and the site's configured complexes, Nextflow may emit
  its own memory resource (`h_vmem`/`virtual_free`) alongside `-l mem=`. If the
  cluster rejects that as an unknown resource, set
  `executor.perJobMemLimit = true` or drop the extra directive.
- **Outbound HTTPS from the submit host** is needed once per image, to pull it.
  Apptainer writes each into the cache directory the profile sets and reuses it
  after that.

#### Building a HISAT2 index under `-profile sge`

SGE allocates memory **per slot**, so what decides where a job can run is not
the total but the memory-per-core ratio. Myriad's node classes:

| Node | Cores | Usable RAM | Per core | tmpfs | Count |
|---|---|---|---|---|---|
| **D** (standard) | 36 | 160 GB | 4.4 GB | 1500 G | 342 |
| **I, B** (high memory) | 36 | 1483 GB | 41.1 GB | 1500 G | 17 |
| **T** | 64 | 755 GB | 11.7 GB | 420 G | 6 |

Every process in this pipeline requests **≤ 4 GB/core** (`process_high` is 48 GB
over 12 cores), so the whole workflow fits the 342 standard nodes comfortably.
The one exception is mammalian HISAT2 index building:

| Index build | Total | Cores | Per core | Can run on |
|---|---|---|---|---|
| STAR, any genome | 38 GB | 12 | 3.2 GB | D, T, I/B |
| HISAT2 zebrafish | 34 GB | 12 | 2.8 GB | D, T, I/B |
| **HISAT2 mouse** | 158 GB | 12 | 13.2 GB | **I/B only** |
| **HISAT2 human** | 204 GB | 12 | 17.0 GB | **I/B only** |

So a mammalian splice-aware index cannot run on a standard node *at any total*:
it needs a high-memory (I/B) node.

**The profile handles this for you; there is nothing to configure.** Two rules
do the work:

1. `HISAT2_BUILD` is exempted from the standard-node memory ceiling (its own
   `resourceLimits` allows up to the I/B usable maximum), so the GTF-derived
   estimate passes through instead of being clamped down to 160 GB.
2. Any job needing more than a D node's 4.4 GB/core gets Myriad's node-type
   selector appended automatically, so it queues against the high-memory nodes
   rather than matching nothing:

```
-l mem=17408M -l tmpfs=50G -ac allow=IB
```

The result, verified for all four genomes, with no extra flags:

| Genome | Estimate | Per core | Node | Index built |
|---|---|---|---|---|
| Human | 204 GB | 17.0 GB | I/B | **splice-aware** |
| Mouse | 158 GB | 13.2 GB | I/B | **splice-aware** |
| Zebrafish | 34 GB | 2.8 GB | D | splice-aware |
| Yeast | 9 GB | 0.8 GB | D | splice-aware |

Expect a longer queue wait for a mammalian build, since it is competing for 17
nodes rather than 342. Everything else in the pipeline stays on the standard
nodes under the normal 160 GB ceiling.

If you would rather not wait, the alternatives are to build the index once and
reuse it with `--hisat2_index` on every later run, or to use `--aligner star`
(3.2 GB/core, so it runs on any standard node).

> **Other sites:** the exemption assumes you can land on high-memory nodes. If
> your account cannot, lower the `withName:HISAT2_BUILD` `resourceLimits` in
> `conf/sge.config` to your largest node's usable RAM: the build will then
> degrade to a non-splice-aware index (with a `WARN`) rather than queueing
> against nothing.

### Running on a Slurm cluster (`-profile slurm`)

`conf/slurm.config` is written for any Slurm site rather than one named cluster.
Like the SGE profile it enables Singularity itself, so do **not** combine it with
`-profile singularity`:

```bash
nextflow run main.nf -profile slurm \
    --slurm_partition compute \
    --slurm_account my-project \
    --input samplesheet.csv --aligner star \
    --star_index /path/to/star_index --gtf /path/to/genes.gtf \
    --outdir results
```

Run it from a login node inside `screen`/`tmux`, or as a small submitted job, so
the Nextflow head process survives your session while the work runs on compute
nodes.

> **Not yet run against a live scheduler** (checked 2026-11-17). The profile
> parses, resolves and accepts its parameters, but no job has been through
> `sbatch` with it. Before a long run on a new cluster, submit a stub and read
> what was actually asked for:
>
> ```bash
> nextflow run main.nf -profile slurm,test -stub-run --slurm_partition <partition> --input samplesheet.csv --aligner star --star_index <dir> --gtf <gtf> --outdir /tmp/slurm_check
> grep -h '^#SBATCH' work/*/*/.command.run | sort -u
> ```

Four settings point it at your site. Each is optional, and an unset one is not
emitted at all, so the cluster's own default applies:

| Parameter | Becomes | Set it when |
|---|---|---|
| `--slurm_partition` | `--partition` on every job | The cluster has more than one partition, which is nearly always |
| `--slurm_account` | `--account` | The site bills by project |
| `--slurm_qos` | `--qos` | The site uses QoS levels |
| `--slurm_bigmem_partition` | `--partition` for `HISAT2_BUILD` only | You have a large-memory partition (see below) |

Everything else comes from `conf/base.config` and is capped by `--max_cpus`,
`--max_memory` and `--max_time`, as with any other profile.

**Check these before a large run:**

- **The ceilings.** The profile sets `max_cpus 16`, `max_memory 128.GB` and
  `max_time 24.h`, which are deliberately modest so a first run submits
  successfully somewhere. Raise them to your node size once you know it. The
  pipeline's largest ordinary request is `process_high`: 12 cores, 48 GB, 16 h,
  doubling to 32 h on its one retry, so a partition whose `MaxTime` is under
  24 h needs `--max_time` lowered to match or that retry is rejected at
  submission.
- **`--time` is set on purpose.** The pipeline's own default is 240 h, which
  becomes `--time=240:00:00` and is above almost every partition's limit.
- **The generated `sbatch` line.** On the first run, read the directives
  Nextflow produced: `grep '^#SBATCH' work/<hash>/.command.run`. That is the
  fastest way to see whether the partition, account and memory arrived in the
  form your site expects.
- **`MaxMemPerCPU`.** Where a site enforces it, Slurm rejects or quietly raises
  a request whose memory-per-core ratio is above the limit. The fix is more
  cores or less memory in `conf/base.config`. Do not switch to `--mem-per-cpu`:
  Slurm refuses it alongside `--mem`, which Nextflow always emits for a process
  that declares memory.
- **Outbound HTTPS from the submit host** is needed once per image, to pull it.
  Without it, use `-profile tre,slurm` and the offline bundle.

#### Building a HISAT2 index under `-profile slurm`

Same constraint as under SGE, handled differently. A splice-aware index
(`hisat2-build --ss --exon`) needs roughly 204 GB for human and 158 GB for
mouse, and given less the module drops `--ss`/`--exon` and builds a
*non*-splice-aware index with only a `WARN`. So `HISAT2_BUILD` is exempt from
`--max_memory` and takes its own ceiling, `--slurm_bigmem_memory`, which
defaults to `256.GB`.

Where SGE routes that job with a node-class selector, Slurm uses a partition:

```bash
nextflow run main.nf -profile slurm --build_indices --aligner hisat2 \
    --slurm_partition compute --slurm_bigmem_partition highmem \
    --genome_fasta genome.fa.gz --gtf genes.gtf.gz --outdir indices/human
```

If you have no large-memory partition, leave `--slurm_bigmem_partition` unset
and lower `--slurm_bigmem_memory` to your largest node. The build then clamps
and warns, which is better than queueing against a partition that cannot
satisfy it. `hisat2_index/build_info.yml` records which kind of index you got,
so the outcome is never a guess ([OUTPUTS.md §19](OUTPUTS.md#19-index-builds-star_index-hisat2_index-salmon_index-kallisto_index)).

### Adapting either profile to another scheduler

`conf/slurm.config` is the better starting point for a new site, since it is
already written to be parameterised rather than tuned to one cluster. For a
scheduler neither profile covers (LSF, PBS Pro, AWS Batch), the minimum is an
executor and a queue, which can be passed with `-c` rather than a new profile:

```groovy
process.executor = 'lsf'
process.queue    = 'normal'
```

### Running without internet access (TRE / air-gapped)

Trusted Research Environments, secure enclaves and air-gapped HPC block outbound
network access, so every image has to be supplied locally: a run pulls 31 of
them from quay.io and Seqera's public registry, and a blocked pull stops the
step that needed it.

> **The nf-prov plugin is a second thing to stage.** The RO-Crate is written on
> every run (§4.8), so Nextflow resolves `nf-prov@1.7.0` on every run and
> downloads it on first use. `--ro_crate false` does not avoid this: the plugin
> is declared whether or not the crate is enabled.
>
> Put the plugin directory in place and set `NXF_OFFLINE`:
>
> ```bash
> cp -r singularity-1.10.0/plugins/nf-prov-1.7.0 ~/.nextflow/plugins/
> export NXF_OFFLINE=true
> ```
>
> It has to go in `$NXF_HOME/plugins`, which defaults to `~/.nextflow/plugins`.
> Pointing `NXF_PLUGINS_DIR` at the bundle instead does not work: Nextflow
> reports "No plugins" and carries on without it, so the crate is silently
> missing rather than the run failing. `NXF_OFFLINE=true` stops Nextflow
> checking the registry, which it needs for the pinned version to resolve
> locally.

A prepared bundle of every container the pipeline uses is published on Zenodo:

> **rnaseq-flow offline Singularity container bundle**
> <https://doi.org/10.5281/zenodo.21880328>
>
> A concept DOI: it resolves to the most recent bundle.

The v1.10.0 bundle holds 31 Singularity images, the `nf-prov` plugin, a
`tre.config` profile, and a README.

**Four of the images are new**: dupRadar, Picard, SortMeRNA and UMI-tools. The
v1.8.0 bundle holds the other 27. If that is the one you have, v1.10.0 still runs
with it as long as you pass `--skip_dupradar` on `--aligner star` and `hisat2`,
and leave `--umi` and `--remove_rrna` off. Salmon and kallisto runs need no extra
flag.

**Match the bundle to your checkout by commit, not by release number.** The
container set moves between releases, and the bundle's filename is a label
rather than a guarantee. `README.txt` inside it records the commit, the `git
describe` output and the branch it was built from. Compare that against your
own checkout:

```bash
git rev-parse --short HEAD
```

If the README's `git describe` does not name a plain release tag, the bundle
was built from code ahead of that tag and will not satisfy a checkout of it. A
mismatch surfaces as a process failing to find its image, not as a version
error, which is why it is worth checking rather than discovering.
Download it outside the TRE, transfer it in by whatever route your environment
allows, then:

```bash
tar -xf rnaseq-flow-1.10.0-singularity.tar
export NXF_SINGULARITY_CACHEDIR=$PWD/singularity-1.10.0
```

```bash
nextflow run main.nf -c $NXF_SINGULARITY_CACHEDIR/tre.config \
    -profile tre,sge \
    --input samplesheet.csv --aligner star \
    --star_index /path/to/star_index --gtf /path/to/genes.gtf \
    --outdir results
```

The `tre` profile turns Singularity on and Wave off. Each image in the bundle
carries the name Nextflow looks for in `NXF_SINGULARITY_CACHEDIR`, so a run
finds all 31 without being told about any of them. Combine it with whichever
executor profile you need: `tre,sge` above, `tre,slurm` on a
Slurm cluster, or `tre` alone for a local run.

Verify the download before transferring it, since a truncated file this size
fails in confusing ways much later:

```bash
sha256sum -c rnaseq-flow-1.10.0-singularity.tar.sha256
```

**Points worth knowing:**

- **The bundle is pinned to a release.** Container references are resolved per
  release, so the bundle has to match the pipeline. A mismatch surfaces as a
  process failing to find its image, not as a clear version error. The v1.8.0
  bundle is complete for v1.8.0, v1.9.0 and v1.9.1, and covers v1.10.0 apart
  from the four images named above. Each bundle's `README.txt` records the exact
  commit it was built from if you need to check. Bundles before v1.8.0 do not
  work with this release: v1.8.0 derives the transcriptome from the GTF and added `gffread`,
  and v1.7.0 before it moved every Bioconductor package to release 3.22, so the
  container references and the Conda specs have both changed twice.
- **The `tre` profile only works with the bundle.** The eight Conda-built images
  are named locally to it and resolve nowhere online, so the profile is not
  usable on its own.
- **References and gene sets are separate.** The bundle carries software, not
  data. Run `--download_refs` and `--download_gmt` outside the TRE and transfer
  the reference directory in alongside it, and keep
  `reference_metadata.json` with those files, since it is what lets a run
  report which reference set it used.
- **Do not use `-profile conda` in a TRE.** It resolves and installs
  environments at run time, which needs both Conda and reachable channels. The
  containers exist precisely to avoid that.
- **Every process names a fixed image, so a release stays re-runnable without
  the bundle.** Of the 31 images, 23 are biocontainer tags. The eight processes
  with no biocontainer to name (DESeq2, edgeR/tximport, DEXSeq, IsoformSwitchAnalyzeR, GSEA, gProfiler,
  `--download_gmt` and the Quarto report) name an image built from their Conda
  spec and frozen in Seqera's public registry, which does not expire and cannot
  change underneath. Until 1 January 2027 those eight were built at run time
  instead, under a URL that was per-run and could not be pulled again, so the
  bundle was the only way back to a release's software. `versions.yml` still
  records the version each tool reported. The bundle is now for running without
  a network rather than for reproducing a release.

- **Salmon does not reproduce its own numbers exactly.** Two runs of one command
  on the same index and reads assigned the same 744,483 reads in the yeast
  cohort, while effective lengths moved on 6,832 of 6,843 transcripts by up to
  0.168 bases, and 171 of 6,844 gene counts by a read or two. The differential
  expression tables inherit that, so they are not byte-identical between runs.
  Salmon 1.10.1 has no seed for this: the online phase updates its fragment
  length and bias models from whichever thread reaches a fragment first, and
  `--threads 1` is the only way to pin it. Salmon 2.6.0 made deterministic
  quantification the default, which is where this goes when the pipeline takes
  that version.

If your environment has an internal container registry (Harbor, Artifactory,
Nexus) rather than a shared filesystem, push the bundle's images there and
override the registry prefix instead of using `NXF_SINGULARITY_CACHEDIR`.

---

## 6. Resource tuning

Per-process CPU/memory/time come from `conf/base.config`, keyed off process
labels (`process_low/medium/high`). They are automatically capped by:

```bash
--max_cpus 32 --max_memory 256.GB --max_time 120.h
```

A failed task is retried **once** with doubled memory/time. STAR genome
indexing of a mammalian genome needs ~38 GB RAM. Make sure `--max_memory`
allows it.

---

## 7. Troubleshooting

| Symptom | Likely cause / fix |
|---|---|
| `Please specify an input samplesheet ... with --input` | No `--input`, `--download_refs` or `--build_indices` given |
| `STAR index not provided via --star_index` | Pass the matching `--<aligner>_index` for your `--aligner` |
| `Cannot find any reads matching` | FASTQ paths in the samplesheet are wrong or relative to the wrong directory |
| STAR-Fusion produced nothing | `--ctat_lib` not set, or not pointing at the extracted `ctat_genome_lib_build_dir` |
| No `deseq2_output/` | Needs a CSV samplesheet; for Salmon/Kallisto also needs `--gtf` (the tximport transcript-to-gene map) |
| `--counts requires --gtf` | A count-matrix run must supply `--gtf` so results are annotated with gene symbols |
| `could not map samplesheet samples to count columns` | A `sample` in the samplesheet has no (or an ambiguous) column in the `--counts` matrix. Check the sample names against the column headers |
| `count matrix has non-integer values` | The matrix holds normalised values (TPM, FPKM/RPKM, DESeq2-/CPM-normalised) or Salmon/Kallisto estimates: `--counts` needs raw integer counts. Get the raw counts, or for pseudo-aligner data re-run via `--aligner salmon\|kallisto` |
| `only N% of matrix gene IDs match the --gtf` | The `--counts` matrix and the `--gtf` are different annotation builds, or the matrix is keyed by Entrez/RefSeq IDs. Map the IDs to Ensembl gene IDs or symbols first |
| No `diffsplice_output/` | `--diffsplice` not set, or `--gtf` missing (needed for exon counting and the transcript-to-gene map) |
| No `rmats_output/` or `star_fusion/` | Both run only at full depth. Don't combine them with `--stop_at DE`, which now reaches `--dtu`, `--diffsplice` and `--isoform_switch` but not these two |
| Out-of-memory kills | Raise `--max_memory`, or lower concurrency |
| Container pull failures | Check internet access / Docker daemon; on HPC prefer `-profile singularity` |

Execution reports are written to `<outdir>/pipeline_info/` (timeline, trace,
resource report). Inspect these to find which process failed and why.

To validate pipeline structure after editing it, re-run with `-stub-run`
(see §1). To check a samplesheet without running anything, add
`--validate_only`: it reports every problem at once and schedules no work.
