# Changelog

All notable changes to **rnaseq-flow** are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- **The docs say what a featureCounts gene matrix does with an overlapping
  gene.** README.md presented the genome and pseudo-aligner routes as
  interchangeable producers of a gene matrix. Measured on two unstranded human
  samples against Salmon on the same annotation: featureCounts dropped 6.7% of
  reads as ambiguous and 23 to 30% as multi-mapping, 1,719 genes (11.9% of
  those expressed) came out under half of Salmon's count, and 247 read zero
  while Salmon had 20 or more, WDR83OS, CDC42 and PFDN5 among them. Three
  quarters of the affected genes sit under a same-strand annotation, against
  42% of expressed genes generally.

  Strandedness decides most of the cost, so the note sits in the
  `--strandedness` section too: the reverse-stranded yeast cohort dropped 0.38%
  by the same measure, where this unstranded one dropped 6.7%. The disagreement
  reverses on genes under about 500 bp, where Salmon's effective-length divisor
  dominates, and Salmon apportions residual rRNA onto repeat annotations that
  featureCounts discards. No flags changed: `-O` inflates and `--fraction`
  yields counts DESeq2 refuses.

### Fixed

- **DESeq2 stopped on shallow data, after it had done the work.** `vst()` fits
  its dispersion trend on a subsample of 1000 genes and errors with "less than
  'nsub' rows with mean normalized count > 5" when there are not that many to
  draw from. The call sits after `DESeq()`, so a run that had finished its
  differential testing lost the lot to a missing PCA. Reached in scrnaseq-flow
  on a cell type with about 600 such genes, and within reach of any shallow
  library, small test set or gene-poor organism.

  `assets/deseq2.R` now counts the genes first and falls back to
  `varianceStabilizingTransformation()`, which uses every gene and is what
  DESeq2's own error recommends, with a note in the task log naming the count.
  The test matches DESeq2's, so `vst()` still runs wherever it can and an
  ordinary run is unchanged. Verified in the DESeq2 image on a 1,100-gene set
  with 900 above the threshold, where `vst()` errors and the fallback returns a
  finite `DESeqTransform`, and on a 1,700-gene set that takes `vst()` as
  before. The report's "vst" labelling stays accurate either way: `vst()` is
  DESeq2's own fast wrapper around the same transformation.

  `tests/check_report.py` now parses every `assets/*.R`, not only the report's
  chunks. A syntax error in one of those scripts used to reach a run.

- **The RO-Crate listed some files twice.** RO-Crate allows one entity per
  `@id`. A file that is both a parameter and an input of a step was listed
  twice by nf-prov, once carrying its `name` and once carrying "Input file
  specified by params.<name>", and referenced twice from the root's `hasPart`
  and from the run's `CreateAction`. On the yeast cohort that was the
  samplesheet, the GTF and the transcript FASTA: 552 entities where 549 were
  meant, and nine repeated listings in all. A strict reader may refuse such a
  crate or drop one of each pair.

  `CrateEnricher` now merges entities that share an `@id`, keeping the first
  one's place and taking the union of their properties, and drops repeated
  references from every list. Where both entries carry one property with
  different values the first wins and the run summary says how many such
  conflicts there were, rather than passing over them. The merge runs before
  the enricher indexes the graph, which mattered more than the duplicate
  listing did: that index keeps one entry per `@id`, so every pass after it
  edited one of the pair and left the other with no checksum and no
  externalisation. It runs again at the end, because rewriting an `@id` can
  make two entities collide.

  A CI step fails the build if any entity or reference is listed twice.

- **`--validate_only` destroyed the record of a finished run in the same
  `--outdir`.** The flag answers "is my samplesheet right?" and runs nothing,
  but the launch still completes, so everything written on completion under a
  fixed name landed on top of what was there. Measured on a finished yeast run:
  the RO-Crate went from 552 entities to 92, describing 5 files against that
  run's 126, and `pipeline_info/run_summary.html` became a summary of nothing.
  The results themselves were untouched, which is what made it quiet.

  `prov.enabled` is now false under `--validate_only`, the run summary is not
  written, and the crate-enricher shutdown hook does not run. That last one
  turned up after the first two were in place: with no new crate to complete,
  the hook enriched the finished run's crate instead, re-copying the workflow
  into `.crate/` from the checkout doing the validating. Validate an old
  results folder from a newer checkout and the crate would have held that code
  beside results it never produced.

  Those files are the whole exposure: the execution trace, timeline and report
  carry a timestamp in their names, so they accumulate rather than overwrite. A
  CI step runs a stub, validates against the same `--outdir`, and compares the
  crate and the summary byte for byte.

### Changed

- **Wave is off, and every process names a fixed image.** The eight with no
  biocontainer to name (DESeq2, edgeR/tximport, DEXSeq, IsoformSwitchAnalyzeR,
  GSEA, gProfiler, `--download_gmt` and the Quarto report) now name an image
  that Wave built from their `conda` line once and froze in Seqera's public
  registry, which needs no account. `scripts/freeze_images.sh` mints those
  addresses from the specs the modules declare, so the two cannot drift apart
  unnoticed. The `conda` lines stay for `-profile conda`.

  This replaces the decision of 2026-10-30, which took freezing to need a
  registry of our own plus credentials. It does not. With Wave on, every image
  got a new address at each launch, fixed biocontainers included: one machine's
  Docker store held 167 Wave tags over 32 distinct images, the Quarto image
  under 12 addresses. Docker shares the content; Singularity writes one `.sif`
  per address, which is what `conf/sge.config` and `conf/slurm.config` point at.

  Two things this fixes beyond disk. A Wave address stops resolving soon after
  its run, so the image a released run recorded could not be pulled again, and
  an unfrozen build can change: the same package list, rebuilt, gave
  scrnaseq-flow newer versions of about 35 supporting packages. Until now the
  offline bundle was the only way back to a release's exact software.

  Three of the frozen addresses came back identical to the ones scrnaseq-flow
  froze from the same specs in December, so the spec determines the image.

- **dart-sass is pinned to 1.105.2 in the Quarto spec.** Nothing pinned it
  before, and rebuilding the image picked up 2.3.0, which removed the
  `color.red()` that Quarto's own theme SCSS calls. Every render then failed at
  theme compilation, after all 259 chunks had run. It is not a matter of the
  Quarto version: quarto-cli issue 15536 is open with no released fix, and
  1.11.9 fails the same way, which is why Quarto's own installers bundle Dart
  Sass 1.x. Found because freezing the images rebuilt this one; any machine
  building it fresh would have hit it.

- **The offline bundle is built from the container lines alone.**
  `scripts/build_tre_bundle.sh` no longer needs a completed run that exercised
  all eight Conda steps, nor Docker, nor the tag-matching workaround for dead
  Wave URLs. `tre.config` carries no per-process container overrides: each
  image is named the way Nextflow looks for it in `NXF_SINGULARITY_CACHEDIR`.
  Both bundle scripts, and `tests/validate_topology.py`, now fail if a module
  declares `conda` without naming a container.

### Fixed

- **A resumed run could leave the previous run's results in `--outdir`.**
  Nextflow's `publishDir` `overwrite` defaults to true on an ordinary run and
  false on a resumed one, so a step taken from the cache does not replace what
  is already published. Run with one `--padj_cutoff`, run again with another,
  then return to the first with `-resume`: the run is correct and the results
  folder still holds the second run's tables, with nothing to say so.
  Reproduced on Nextflow 26.04.6, where the third run logs
  `Cached process` and the published file keeps the middle run's content.

  Every `publishDir` in `conf/modules.config` now sets
  `overwrite: params.publish_overwrite`, default true, and a resumed run
  republishes what it produced. The cost is copying those files again on each
  resume, several GB on a human run, and `--publish_overwrite false` takes that
  back for anyone who would rather have the speed.

  No setting covers a file the new run does not produce: change
  `--reference_level` and the old contrast's tables stay behind under their own
  names. A run whose `--outdir` already holds a manifest with different
  settings now says which settings changed and what that leaves behind.

  `tests/validate_topology.py` fails if a `publishDir` block is added without
  the setting, and a CI step resumes a stub run and asserts that a cached
  step's published file was replaced.

**Human STAR and HISAT2 counts change, for the genes shared by X and Y.**
Rebuild the index with `--build_indices` and run the samples again to get them.
Other genomes are unaffected, and so are Salmon and kallisto runs.

### Fixed

- **Genes shared by X and Y were counted as zero.** The ends of X and Y carry
  the same sequence, so a read from there fits both chromosomes, featureCounts
  drops it as a multimapper, and the gene is counted as zero with nothing in the
  output to say so. Ensembl masked the Y copy itself up to release 109 and
  stopped at 110, so human STAR indexes built from 110 or later gave 0 for the
  protein-coding genes there, CD99 (`ENSG00000002586`) and SLC25A6
  (`ENSG00000169100`) among them, in featureCounts and in STAR's own
  `ReadsPerGene.out.tab`.

  Measured on two GRCh38 release 116 samples, before and after: CD99 goes from
  0 to 8,584 and 6,508, SLC25A6 from 0 to 10,344 and 7,687, and 30 features in
  all come off zero, among them VAMP7, AKAP17A, ZBED1, ASMTL, GTPBP6, DHRSX,
  PLCXD1, PPP2R3B, IL3RA and IL9R. The Y copies stay at 0. Nothing else moves
  by more than four reads, the largest being COL1A1 at 610,624 to 610,622.

  `--build_indices` now masks those regions on a GRCh38 Y before a STAR or
  HISAT2 index is built, so their reads count towards the X gene. Positions do
  not move, so the same `--gtf` still applies and BAMs and bigWigs line up as
  before. The Y copies, which Ensembl lists under IDs of their own, stay at 0.
  Other genomes are copied unchanged: Y is recognised by its name and its
  GRCh38 length, and a genome that is already masked is left alone.

- **A Salmon index built from an uncompressed genome lost its decoys.**
  `SALMON_INDEX` joined the transcriptome and the genome with `cat` and named
  the result `.fa.gz`, which is only valid when both are gzipped or both are
  plain. `GFFREAD` always gzips its transcriptome, so a plain `--genome_fasta`
  produced a gzip member followed by text: a gzip reader takes the member and
  discards the rest as trailing garbage, leaving a gentrome with no genome in
  it while `decoys.txt` still named every sequence of it. Each file now gets
  the reader its own name calls for and the gentrome is written uncompressed,
  which costs about 2.5 GB more scratch on a human build. The step also checks
  that every decoy reached the gentrome and fails if any did not, because a
  decoy-free index looks healthy while mapping genomic reads onto transcripts.
  Ensembl's downloads are gzipped, so a build that used them was unaffected.

### Added

- **STAR indexes now carry a `build_info.yml`, as HISAT2 indexes already did.**
  In both, `y_shared_regions` records what was done to the regions Y shares
  with X, and `resolveIndexBuild()` copies it into `run_manifest.json`. A human
  run given an index that does not say is warned, and the warning names the
  Ensembl release from `reference_metadata.json` when it can, since an index
  from release 109 or earlier is not affected.
- A CI stub step builds an index and asserts the marker, which nothing covered
  before.

## [1.10.0] - 2026-12-20

Adds duplication QC, UMI deduplication and rRNA removal. The alignment, counting
and statistics steps are unchanged, so counts and test results are those of
1.9.1.

Two things to know before upgrading:

- **STAR and HISAT2 runs with a `--gtf` now do more work by default.** Picard
  and dupRadar run on every sample and write `dupradar/`. `--skip_dupradar`
  restores the 1.9.1 set of steps.
- **The v1.8.0 offline bundle no longer covers everything.** Four images are
  new: `bioconductor-dupradar:1.40.0--r45hdfd78af_0`,
  `picard:3.5.0--hdfd78af_1`, `sortmerna:4.3.7--hdbdd923_1` and
  `umi_tools:1.1.6--py312h0fa9677_0`. The v1.10.0 bundle holds all 31. With
  `-profile tre` and the v1.8.0 one, a STAR or HISAT2 run needs
  `--skip_dupradar`, and `--umi` and `--remove_rrna` cannot run. Salmon and
  kallisto runs are unaffected.

### Fixed

- **Two links were missing from every `run_summary.html`.** Each output is
  listed only if its path exists, and two paths were wrong: the MultiQC report
  is `multiqc/rnaseq-flow_multiqc_report.html`, not
  `multiqc/multiqc_report.html`, and isoform switching publishes to
  `isoform_switch_output/`, not `isoform_switch/`.

- **The Salmon and kallisto rows of the yeast example were out of date.** Their
  indices predated the move to a transcriptome cut from the GTF. Rebuilt, Salmon
  tests 5588 genes with 780 significant and kallisto 5663 with 856; 738 genes
  are called by all four aligners, where the table said 735. The STAR and HISAT2
  rows reproduce exactly. `examples/yeast/compare_routes.py` now produces the
  table.

- **`--build_indices` and `--download_refs` now publish a complete RO-Crate.**
  `CrateEnricher.enrich()` returns early when `pipeline_info/run_manifest.json`
  is absent, and only the analysis workflow wrote one, so a helper run
  published nf-prov's raw crate: `main.nf`, `nextflow.config`, `README.md` and
  `nextflow_schema.json` loose at the top of the index directory instead of in
  `.crate/`, no `sha256` on any file, no contributors, no project, and no
  message saying any of it had been skipped. Both modes now write a manifest of
  their own, recording the mode, the pipeline version and commit, the command
  line, the inputs the build was given, and the same attribution and project
  blocks an analysis run carries.

  The enricher also degrades rather than giving up when a manifest is missing:
  the checksums, the `.crate/` relocation and the input references need only
  the crate and the parameters, so they still happen.

  An index directory outlives the memory of how it was built, which is the case
  the crate exists for, so this was the wrong place to have a gap.

- **STAR and HISAT2 runs on a human annotation could not get past RSeQC.**
  `geneBody_coverage.py` was given every transcript and walks them one at a
  time. Over the 646,577 in human Ensembl 116 that is 11 hours or more per
  sample, projected from the first 33,700 on a 30 million pair library on a
  12-core workstation, against an 8 hour limit on the step. It now gets a fixed
  5,000, one transcript from each of 5,000 protein-coding genes, when the
  annotation has more than 10,000. The gene body coverage curve changes on those
  runs and nothing else does: strandedness and read distribution still use every
  transcript, and yeast, with 7,127, is unchanged.

### Added

- **`overview.html` is now an interactive workflow map** rather than a static
  DAG and metro map. Choose an entry point, an aligner, a stop depth and the
  flags you mean to use, and it lights the steps that will run, dims the rest,
  writes the matching `nextflow run` command, lists the `results/`
  subdirectories you will get, and warns about the combinations that quietly do
  nothing: `--umi` on a pseudo-aligner, `--dtu` on a genome aligner, a file glob
  at analysis level 3, and the rest of the pre-flight notices.

  The four `--stop_at` levels are background columns, so the depth you picked is
  a vertical cut across the diagram. Clicking a station explains what it does
  and where its output goes.

  Three lineages were corrected against `workflows/rnaseq.nf` before it shipped.
  `FEATURECOUNTS_EXON` reads `ch_fc_input`, the same BAM and strand verdict
  featureCounts gets, so it is drawn as a sibling rather than downstream of it.
  RSeQC's strandedness verdict is drawn feeding featureCounts and rMATS, which
  it does through `rmatsLibType()`.

  Below the map, the two helper workflows and a table of what every gate does.
  The reference-download and index-building diagrams came back as tables: they
  state which inputs produce which output, which a table says completely and
  cannot misdraw, and it removed the last CDN request from the page. The
  index-building one was also wrong, missing `GFFREAD`, which has derived the
  transcript FASTA from the genome and the GTF since v1.8.0.

- **A generated workflow map**, `workflow_map.svg` and `workflow_map.png`,
  embedded in the README and in the Word guide. `docs/build_map.js` lifts the
  model out of `overview.html` and renders every station and every route, so
  the static image and the interactive page cannot disagree about what the
  pipeline does or where a line runs. `node docs/build_map.js` regenerates the
  SVG and needs nothing installed.

  The hand-drawn `metro_map.svg` and `metro_map_3d.png` are removed. Nothing
  referenced either of them: the metro map was only ever visible because it was
  embedded in `overview.html`.

  Two CI steps keep it honest. `tests/check_overview.py` fails if the model
  drifts from `modules/local/`, which is how the old map came to be missing
  Picard without anyone noticing. A second step regenerates the SVG and fails
  if the committed one differs. The PNG is excluded from that diff because
  rasterisers pick different fonts on a runner than on a workstation, so its
  bytes vary legitimately.

- **Duplication QC, on by default on the genome routes.** Picard
  MarkDuplicates 3.5.0 flags duplicates and dupRadar 1.40.0 plots each gene's
  duplication rate against its expression, so a library at 60% duplication can
  be told apart from a failed prep: duplication at high expression is
  over-sequencing, duplication at low expression is PCR artefact. The fitted
  intercept is that low-expression value, as the odds of a read being a
  duplicate at 1 read per kilobase, and lands in the MultiQC general statistics
  table as `dupInt`. Runs on `--aligner star` and `hisat2` with a `--gtf`;
  `--skip_dupradar` turns both steps off.

  Picard reads a temporary copy of each BAM with a read group added. Neither
  aligner writes one, and MarkDuplicates 3.5.0 stops with a
  `NullPointerException` on paired-end reads without it. The published BAMs are
  unchanged.

  **No read is removed, and there is no option to remove one.** Picard sets the
  0x400 flag purely so dupRadar can count it, the marked BAM goes nowhere else,
  and featureCounts, rMATS, RSeQC and the coverage tracks all keep reading the
  aligner's own alignments. Parekh et al. found that computational removal of
  duplicates can worsen the power and false discovery rate of differential
  expression, because most positional duplicates in RNA-seq are not PCR
  artefacts ([10.1038/srep25533](https://doi.org/10.1038/srep25533)).

  It measures the BAM from before UMI deduplication. Measuring after would
  return near zero by construction, and reading it against the UMI-aware count
  in `umitools/<sample>.dedup.log` is what says whether the UMIs earned their
  place in the prep.

  `dupradar/` carries a `reproduce/` folder like every other figure directory,
  and is the second after `dtu_output/` with no `.rds` in it, since all three
  figures come from one data frame. The console summary at the end of every run
  prints the intercept range and names the highest sample, because a figure in
  a MultiQC section nobody opens is no use on the run that went green.

  The Quarto report has a **Library duplication** section that puts the numbers
  into words. It sorts the samples by intercept against the good and the failed
  ENCODE library that ship with dupRadar, at 0.04 and 0.49, and names any sample
  above the good one. The overall rate cannot do this: it is 65% in the good
  library and 67% in the failed one.

  `--stop_at postQC` now reaches dupRadar, which makes it the checkpoint worth
  running first on a new cohort: read the QC, then `-resume` to continue from
  the cached alignments.

  `--skip_dupradar` is the first `skip_*` parameter here and sets the spelling
  for later ones. It is a negated flag rather than `--dupradar false` because a
  bare flag sets a real boolean, where `--x false` arrives as the String
  "false", which is truthy in Groovy and has to be string-compared at every
  read site, as `params.ro_crate` already is.

- **UMI deduplication, with `--umi`.** `umi_tools extract` moves the UMI out of
  the read sequence and into the read name before fastp, so trimming cannot eat
  it, and `umi_tools dedup` collapses PCR duplicates on the aligned BAM.
  `--umitools_bc_pattern` is required and describes read 1 (`NNNNNNNN` for an
  8 bp UMI at the start); `--umitools_bc_pattern2` covers a UMI on read 2, and
  `--umi_dedup_method` takes any of umi_tools' five methods, default
  `directional`. UMI-tools 1.1.6.

  Deduplication runs on `--aligner star` and `hisat2` only: `umi_tools dedup`
  needs a coordinate-sorted BAM and the pseudo-aligners produce none. A `--umi`
  run on Salmon or kallisto extracts the UMI and then cannot use it, so the
  quantification still counts PCR duplicates. The run says so on the console, in
  the report, and in the manifest as `dedup_applied: false`, rather than
  reporting UMI handling and quietly doing half of it.

  Everything after deduplication reads the deduplicated BAM: RSeQC, the coverage
  tracks, rMATS and featureCounts all take `umitools/<sample>.dedup.bam`, which
  is reindexed because dedup writes a new file. The aligner's own BAM stays in
  `star/` or `hisat2/`.

- **rRNA removal, with `--remove_rrna`.** SortMeRNA 4.3.7 filters rRNA out after
  trimming and before alignment, against the reference given by `--rrna_fasta`
  (one FASTA, or a quoted glob over several). Only the non-rRNA reads are
  aligned, so every count and every TPM downstream is measured on the depleted
  library. For total-RNA and rRNA-depletion libraries; a poly(A) library is
  usually under 1% rRNA, where this costs more run time than it returns.

  Both steps publish logs rather than FASTQs. `fastp/` already holds a full set
  of trimmed reads, and a second and third copy of every read file would roughly
  triple a run's FASTQ storage. The deduplicated BAM is published, since that is
  what the results are measured on.

  `pipeline_info/run_manifest.json` gains `analysis.read_processing` when either
  option was used, carrying the UMI pattern, the deduplication method and
  whether it was applied, and the rRNA reference. The pattern is recorded
  because it is the one setting here that can be wrong without anything
  failing: umi_tools collapses reads on whatever bases it was told to take, and
  nothing downstream can tell. The Quarto report shows the same in its run
  overview.

  Both steps hand their reads over through the single `ch_analysis_reads`
  channel the four aligners now take, rather than through four call sites that
  all have to agree.

- **`-profile slurm`**, for Slurm clusters. `conf/slurm.config` is written for
  any Slurm site rather than one named cluster: `--slurm_partition`,
  `--slurm_account`, `--slurm_qos` and `--slurm_bigmem_partition` point it at
  yours, and an unset one is not emitted, so the cluster's own default applies.
  It enables Singularity itself, like `-profile sge`, and combines with `tre`
  for an air-gapped cluster.

  Memory is requested as a job total (`--mem`), which is Slurm's own semantics,
  so the per-core division and rounding that `conf/sge.config` does by hand do
  not arise. `HISAT2_BUILD` keeps its exemption from `--max_memory`, since a
  splice-aware human index needs about 204 GB and the module silently drops
  `--ss`/`--exon` when given less; it takes `--slurm_bigmem_memory`, default
  `256.GB`, and `--slurm_bigmem_partition` where the site has one.

  The ceilings default to 16 cores, 128 GB and 24 h, which are modest on
  purpose so a first run submits somewhere. `--max_time` has to be set at all
  because the pipeline's own 240 h default is above almost every partition's
  limit and would have every job rejected at submission.

  The profile has not been run against a live scheduler.
  [USAGE.md](USAGE.md#5-profiles--execution) has a stub submission to try
  first.

### Changed

- **The introductory talk is built from `scripts/slides/deck/`.**
  `scripts/slides/build_deck.js` writes `rnaseq-flow_slide_deck.html` and two
  PowerPoint copies. `rnaseq-flow.html` and `scripts/slides/build_slides.js` are
  removed, so a link to either is now dead. The deck is a dated talk and still
  describes 1.9.1.

## [1.9.1] - 2026-11-05

Corrects the version labelling of 1.9.0. The pipeline code is the same, so
results do not change.

The `1.9.0` tag and its Zenodo record were published before the version updates
were committed. They hold the 1.9.0 code, but `nextflow.config`, `CITATION.cff`,
this changelog and the guides still say 1.8.0, so a run of that tag reports
1.8.0 in its manifest and RO-Crate. Use 1.9.1 instead.

### Changed

- **The version, changelog and documentation** now describe this release,
  including the 1.9.0 changes below.

- **The pipeline has its own Zenodo DOI**,
  [10.5281/zenodo.23990832](https://doi.org/10.5281/zenodo.23990832), a concept
  DOI that resolves to all versions. It is in `CITATION.cff`, the README and
  `manifest.doi`, so it reaches `run_manifest.json`. The DOI previously used there,
  `10.5281/zenodo.21880328`, is the offline container bundle's.

## [1.9.0] - 2026-11-05

Results change for rMATS on stranded libraries, and some runs that launched
before are now refused at launch. The containers are unchanged, so the v1.8.0
offline bundle works with this release.

### Added

- **`--padj_cutoff` and `--lfc_cutoff`**, defaulting to 0.05 and 1. They replace
  separate copies of the thresholds and are shared by DESeq2, edgeR, the
  gProfiler input lists, the volcano colouring, the `reproduce/` scripts and the
  report.

- **A stub-run CI job** exercises the channel graph on empty inputs, and the
  topology validator now runs in CI.

- **The HISAT2 index build mode is recorded** in
  `hisat2_index/build_info.yml`, and reaches `run_manifest.json` and the report.
  A splice-aware index and a reduced one otherwise look the same on disk.

- **The introduction deck builds to PDF and PowerPoint from one source.**
  `scripts/slides/build_slides.js` reads `rnaseq-flow.html`, the authored deck,
  and writes `rnaseq-flow_Slides.pdf` (Chrome print-to-PDF, one landscape slide
  per page, SVG intact) and `rnaseq-flow_Slides_screens.pptx` (the same slides
  as full-bleed renders, pixel-identical to the deck, speaker notes included,
  nothing editable). Neither holds slide content of its own, so neither can go
  stale on its own: `rnaseq-flow-screens.pptx`, built in May 2026, was still
  saying version 1.1.0 on its title slide in October.

  The deck itself no longer depends on `deck-stage.js`, which was in no clone,
  so it opened at 1920px wide whatever the window; the stage sizing is inline
  now and the page carries print rules. Its title slide said 1.6.0.

  `rnaseq-flow-editable.pptx` stays hand-maintained and is the copy to change
  when the deck needs design work.

### Changed

- **`--isoform_switch` runs at the `DE` stage rather than at full depth.** It
  was gated with fusion calling at analysis level 4, which put a
  transcript-usage analysis after gene-set enrichment. It now sits at level 3
  beside `--dtu` and `--diffsplice`, which test the same quantification. A
  `--stop_at DE` run passing `--isoform_switch` and `--transcript_fasta`
  produces `isoform_switch_output/` where it produced nothing before. rMATS and
  STAR-Fusion still need full depth: they read the BAMs and the chimeric
  junctions, not the quantification.

- **`--design` covariate values are checked for R-safety at launch.** The
  samplesheet validator checked `condition` and `batch` values. A covariate
  introduced through `--design '~ timepoint + condition'` had its column checked
  for existence and its values checked for nothing, so a timepoint of `6h`
  reached `resultsNames()` as `timepointX6h`, a name that is in no input file.
  Such a samplesheet is now refused before any process is scheduled, naming the
  value and a replacement. A samplesheet that validated before this can fail
  now: rename the values (`T6h`, `h6`) rather than working around it.

- **A run with no execution engine is refused.** Without `-profile docker`,
  `singularity` or `conda`, container directives were ignored and every tool was
  taken from `PATH`.

- **Condition and batch values must be valid R names.** `TGF-beta`, `6h` and
  `Ctrl 1` failed in DESeq2 after alignment and quantification had run. They are
  now refused at launch, with a suggested replacement.

- **`--organism` must match the reference.** A mismatch with
  `reference_metadata.json` beside `--gtf` is refused, because enrichment would
  otherwise use the wrong organism's gene sets.

- **`--fasta` is no longer accepted.** It was declared but never read, so it gave
  no warning and no genome. The parameter is `--genome_fasta`.

- **MA plot limits come from the data.** Clipping at plus or minus 2 hid the
  genes with the largest changes.

### Fixed

- **rMATS always ran unstranded.** No `--libType` was passed, so a stranded
  library produced plausible but wrong PSI values. Per-sample strandedness is now
  collapsed to the one library type rMATS takes, and a cohort that disagrees
  fails. Re-run rMATS on stranded data. rMATS also uses the CPUs it's allocated
  rather than a fixed four.

- **`--reference_level` was invisible to `-resume`.** Re-running with a different
  baseline could reuse cached results and relabel them. It's now a process input.

- **Requested analyses that cannot run now say so.** They were skipped silently
  and the run still went green.

- **A paired-end glob was read as single-end.** `/data/*_R{1,2}.fastq.gz` aligned
  each mate as a separate sample. Read layout now comes from the files found.

- **HISAT2 index memory is estimated correctly for a globbed `--gtf`.**

- **MultiQC can resume.** Its inputs are now hashed by content.

## [1.8.0] - 2026-10-24

Two optional analyses that had never produced usable output now do, and the
transcriptome the pseudo-aligners quantify against is derived from the GTF
rather than downloaded. Both change results: rebuild every Salmon and Kallisto
index, and do not compare transcript-level results across this release.

### Changed

- **The Salmon and Kallisto transcriptome is cut from the genome, not
  downloaded.** `--build_indices` runs `gffread` over `--genome_fasta` and
  `--gtf`, so the FASTA headers are the GTF's own `transcript_id` values and
  the index and the annotation describe the same transcripts by construction.
  The derived transcriptome is published as `transcripts.fa.gz` beside the
  index, and that is the file to pass to `--transcript_fasta` for
  `--isoform_switch`, not the downloaded cDNA.

  Ensembl's files disagree with the GTF both ways. `cdna.all.fa.gz` carries
  14,212 patch and haplotype transcripts the primary-assembly GTF omits, whose
  copies take reads from their primary counterparts. More importantly it omits
  far more than it adds, being cDNA only: 465,769 transcripts against the GTF's
  646,577 on GRCh38 release 116. The roughly 198,000 missing are almost all
  lncRNA, which Ensembl ships separately in `ncrna.fa`. Most lncRNAs are Pol II
  products, capped and poly-adenylated, so a poly-A library captures them, and
  leaving them out of the index pushes their reads onto whichever mRNA shares
  sequence with them.

  **Transcript-level results are not comparable across this change.** The index
  now covers roughly 40% more features. Gene-level counts shift where a gene
  overlaps an lncRNA, DTU and transcript-level diffSplice carry a larger
  multiple-testing burden, and the GSE151251 figures in
  `examples/human/README.md` were produced before it. Rebuild every Salmon and
  Kallisto index. The biotypes a poly-A library genuinely will not capture,
  miRNA, snoRNA and snRNA, come to about 4,800 of the 646,577.

  This also closes a documented gap rather than only fixing a mismatch: a
  total-RNA or rRNA-depleted library previously needed Ensembl's `ncrna.fa`
  indexed separately or its lncRNAs went unquantified. Deriving from the GTF
  covers every biotype.

  `--build_indices --aligner salmon` and `--aligner kallisto` now take
  `--genome_fasta` and `--gtf` rather than `--transcript_fasta`. Supplying
  `--transcript_fasta` still overrides the derivation, for a curated or
  non-Ensembl transcriptome, but warns: nothing can check that it matches the
  GTF, and a mismatch stays silent until a transcript-level analysis refuses
  the pairing. **Existing Salmon and Kallisto indexes should be rebuilt**, and
  results from before this change are not comparable at transcript level.

  `--download_refs` still fetches `cdna.all.fa.gz`. It is small, it completes
  the reference record, and comparing against Ensembl's own transcriptome is
  reasonable; it is simply no longer what the indexes are built from.
- **The offline bundle gains `gffread` and loses the IsoformSwitchAnalyzeR
  biocontainer**, which became a Wave-built environment when `MASS` was added,
  taking it from 26 images to 27. `scripts/build_tre_bundle.sh` found the Wave
  images from a hardcoded list of seven processes, so `ISOFORM_SWITCH` would
  have been omitted with nothing reported: a process absent from that list is
  never looked for, so it cannot be missing. Registry containers were already
  discovered by grepping the modules, so `gffread` needed no change.
- **`example/` is now `examples/`, with one folder per organism.**
  `examples/README.md` is a one-screen index, the yeast walkthrough and its
  fetch script moved to `examples/yeast/`, and a new `examples/human/` holds
  the human isoform-level example and its fetch script. Anything scripted
  against `example/fetch_yeast_test_data.sh` breaks and should use
  `examples/yeast/fetch_yeast_test_data.sh`. The `test_yeast` profile is
  unchanged, as are the commands inside the walkthrough itself.

  `rnaseq-flow_Example_Analysis.md` stays at the repository root, where the
  guide and the README already point at it, so the two human examples are in
  different places. They are two documents rather than one because they prepare
  the data differently: the expression example subsamples the reads, while
  splicing and transcript usage need full depth, since junction and isoform
  evidence is a small fraction of gene-level counts.

  This is the second time these files have moved, after `assets/test/` to
  `example/` in 1.7.0. The singular folder never fitted more than one example,
  and adding the human one was the point at which that showed.
- **Isoform switch directories are named `<condition>_vs_REF`.** Letting
  IsoformSwitchAnalyzeR name them gave `REF_vs_<condition>`, the convention the
  pipeline dropped after v1.5.1 and renamed out of `rmats_output/`. `dIF` was
  already correct: it is IF2 − IF1 with the baseline as condition 1, so a
  positive value has always meant higher isoform usage in the test condition,
  the same direction as a positive `log2FoldChange`. Only the directory name
  said otherwise. No released version wrote these figures at all, so this
  affects only results from a development build; file names inside a directory
  are unchanged, and renaming the folder is the whole fix. Condition pairs that
  do not involve the baseline are now oriented the way `rmats_output/` orients
  them, so `A_vs_B` means the same thing in both.
- **Isoform switch figures are written as SVG and PNG**, at the 300 dpi the
  rest of the pipeline uses, instead of the PNG that IsoformSwitchAnalyzeR
  wrote for itself. A gene that fails to draw is reported in the task log and
  leaves no half-written image.
- **Isoform switch figures are named with the bare gene ID.**
  IsoformSwitchAnalyzeR keeps the Ensembl version on `gene_id`, so the figures
  read `ENSG00000168710.20` while `dtu_output/` and `diffsplice_output/` named
  the same gene `ENSG00000168710`. They now agree.
  `isoform_switches.csv` still carries the versioned ID, since that is the
  package's own output, and `reproduce/switch_plot_genes.csv.gz` carries both.

### Fixed

- **`--dtu` no longer forks more DEXSeq workers than memory allows.**
  `MulticoreParam` took its worker count from `task.cpus` alone, and
  `estimateDispersions` gives each fork a working copy, so peak memory scaled
  with cores rather than being shared. Ten workers in 22 GB on GRCh38.116,
  112,752 transcripts across 12,892 genes, killed one of its own and failed
  with `wrong args for environment subassignment` after `1 parallel job did not
  deliver a result`, naming neither memory nor the process that died. The
  worker count is now the lower of the cores and the memory divided by 5 GB,
  and the run says when memory is the binding constraint. Force it lower with
  `process { withName: DTU { cpus = N } }`.

  Latent before now: the GTF-derived transcriptome made this dataset large
  enough to hit it, but any sufficiently large annotation would have.

### Added

- **A run with no analyst credit declared now says so.** The warning names the
  login the run will be attributed to, and points at USAGE.md section 4.8. It
  is recorded in `pipeline_info/run_manifest.json` alongside the other notices,
  so the report carries it too. Credit is still never inferred: the fallback
  behaviour is unchanged, and nothing is claimed on anyone's behalf. The gap was
  that it happened in silence, and attribution is the one piece of provenance
  that cannot be corrected afterwards without re-running, because it is written
  as the run happens.
- **`isoform_switch_output/reproduce/`.** It carries `switch_plot.R`, a
  `switchAnalyzeRlist` cut to the plotted genes and then to the slots
  `switchPlot` reads, and gzipped copies of the tables. Unlike the earlier four
  it is selected by `GENE` rather than by contrast, because the figures are per
  gene, and `GENE` accepts a gene ID or a symbol. See
  [OUTPUTS.md section 18](OUTPUTS.md).
- **diffSplice now publishes figures**, in
  `diffsplice_output/<condition>_vs_REF/`. edgeR's `plotSpliceDGE` draws the
  ten genes with the lowest Simes FDR in each contrast: every feature's
  log-fold-change against its gene's own, with the features below `FDR < 0.05`
  marked. SVG and PNG, with a `reproduce/` folder alongside holding the
  `diffSpliceDGE` object and `splice_plot.R`.
- **DTU now publishes figures too**, flat in `dtu_output/`, for the ten genes
  with the lowest `gene_qvalue`. Each shows every transcript's share of its
  gene, a bar per condition at the mean isoform fraction with the individual
  samples as points, and transcripts at `padj < 0.05` starred. A gene with more
  than twelve expressed transcripts sums the remainder into one `other (n)` bar
  so the bars still add to one. Its `reproduce/` folder is the only one with no
  `.rds` and no library call: everything behind the figure is a count or a
  p-value, so the gzipped tables carry all of it and `dtu_plot.R` is base
  graphics. DEXSeq's own `plotDEXSeq` is deliberately not used, and
  [OUTPUTS.md section 14](OUTPUTS.md) says why.
- **The analysis report now renders DTU, diffSplice and isoform switching.**
  All three wrote their results under `--outdir` and reached the report in no
  form at all: the workflow mixed each process's `versions` into the version
  channel and dropped its `results`, so there was no channel to pass to
  `QUARTO_REPORT`. `dtu_output/`, `diffsplice_output/` and
  `isoform_switch_output/` are now staged into the rendering task and get a
  section each, with the counts, a volcano or usage panel, a searchable table,
  the per-gene figures and a cross-reference against the gene-level DE calls.
  Each gallery embeds at most six figures, spread across the contrasts rather
  than taken off the front of one, and names the directory holding the rest. An
  analysis that ran and produced no rows is described in a sentence rather than
  rendered as a blank table, which is the normal outcome for DTU and isoform
  switching on the `example/` yeast dataset.
- **The report's Analysis line and its Files and locations table now report
  these three from the staged directories** rather than from the optional
  analyses recorded in `run_manifest.json`. The manifest records what was asked
  for, so a run that passed `--dtu` with `--aligner star` previously listed DTU
  as though it had happened. Fusion calling is still read from the manifest,
  because `star_fusion/` is not staged into the report.

## [1.7.0] - 2026-10-18

Provenance, credit and a Bioconductor upgrade. Three bug fixes in code paths
that had never been run.

### Breaking

- **Earlier offline bundles no longer work.** Every Bioconductor package moved
  to release 3.22, changing both the container references and the Conda specs,
  so the seven Wave-built images and three biocontainers in the v1.5.1 and
  v1.6.0 bundles are stale. Use the v1.7.0 bundle.
- **edgeR results change.** edgeR crosses 3.42.4 to 4.8.2, a major version that
  altered the default quasi-likelihood pipeline. On the yeast example it calls
  more genes significant on every route (871 to 924 for STAR, and similarly for
  the other three), with the same direction of effect and a minimum pairwise
  overlap of 84%. DESeq2 is essentially unchanged.

### Added

- **Every run records who did the analysis, with CRediT roles.**
  `pipeline_info/run_manifest.json` gains an `attribution` block holding the
  licence, the Zenodo DOI, the pipeline's authors and a `contributors` list.
  Set `params.run_contributors` once in `$HOME/.nextflow/config`, or pass
  `--run_by` and `--run_by_orcid`. Role tokens are validated against the
  fourteen CRediT roles (ANSI/NISO Z39.104-2022) at launch and stored as
  resolvable URIs. See [USAGE.md section 4.8](USAGE.md).
- **A `project` block for the research activity**, via `params.project`: a RAiD,
  the funder as a ROR, the grant, the rights holder and display names for both.
  Every identifier is validated and normalised at launch.
- **A Workflow Run RO-Crate beside the results**, written on every run unless
  `--ro_crate false`. The nf-prov plugin writes the execution graph and
  `lib/CrateEnricher.groovy` completes it with SHA-256, size and modification
  time for every published file, the contents of the result folders, the
  contributors with their CRediT roles, and the project. No separate step.
- **`CITATION.cff` and `.zenodo.json`**, so the repository is machine-readable
  to GitHub's citation panel and to reference managers.
- The analysis report's Run overview gains Project and Attribution groups, and
  the command line moves to the top of that table.

### Changed

- **Bioconductor 3.22 throughout.** DESeq2 1.38.0 to 1.50.2, apeglm 1.20.0 to
  1.32.0, fgsea 1.28.0 to 1.36.2, edgeR 3.42.4 to 4.8.2, tximport 1.28.0 to
  1.38.2, IsoformSwitchAnalyzeR 2.0.1 to 2.10.0. DEXSeq 1.56.0 was already
  current. R moves 4.3 to 4.5.
- **Every package in the seven Conda specs is pinned**, 21 of 28 previously
  floated, R itself included. Two runs a year apart now resolve the same
  environment.
- **The yeast example moved from `assets/test/` to `example/`.** It is the
  first thing to run, and `assets/` holds files the pipeline stages into
  tasks, so nobody looked there. `example/README.md` and
  `example/fetch_yeast_test_data.sh` are the same files at the new path, and
  the README quick start now points at them. `check_report.py`, a developer
  guard rather than part of the example, moved to `tests/` with its own
  README. Anything scripted against `assets/test/fetch_yeast_test_data.sh` or
  `assets/test/check_report.py` breaks; the `test_yeast` profile is unchanged.
- The documentation now cites the Zenodo concept DOI, which resolves to every
  version, rather than the version DOI of one container bundle.

### Fixed

- **`--diffsplice` never worked on Salmon or Kallisto.** tximport imports
  inferential replicates by default, which needs `jsonlite` for Salmon and
  `rhdf5` for Kallisto, and neither was present. Neither script uses those
  replicates, so both now pass `dropInfReps = TRUE`.
- **`--dtu` never worked on Salmon or Kallisto.** The script built a
  transcript-to-gene map and never passed it to tximport, which
  `countsFromAbundance = "dtuScaledTPM"` requires.
- Both of the above shipped broken because `--dtu` and `--diffsplice` had only
  ever been exercised with a genome aligner, where the exon-level path does not
  go through tximport.
- An em dash in a MultiQC section name reached the report heading as raw bytes.
  `tests/check_report.py` now checks the report's prose and
  `assets/multiqc_config.yml`, not just the code it emits.
- The recorded command line in the report rendered `--input` as an en dash,
  because Pandoc's smart punctuation reaches `asis` chunk output, so it could
  not be copied and run.
- `manifest.author` was a placeholder and appeared in every execution report.

### Known

- DTU cannot be validated on the yeast example: the Ensembl R64-1-1 annotation
  has 7127 genes and 7127 transcripts, so no gene is testable and the step
  writes empty files by design.

## [1.6.0] - 2026-09-02

Three new capabilities and the first breaking change in the project's history.

**Breaking: rMATS splicing results change sign and directory name.** Output
directories are now `<condition>_vs_REF` rather than `REF_vs_<condition>`, and
`IncLevelDifference` is PSI(condition) minus PSI(REF). Splicing results produced
before this release point the other way, and nothing in the files says which
convention is in force beyond the directory name, so do not compare results
across the boundary without checking. Anything scripted against
`rmats_output/REF_vs_*/` breaks outright, which is the good case. Details under
Changed below, and in OUTPUTS.md section 11.

Containers are unchanged from 1.5.1, so the offline Singularity bundle published
for 1.5.1 covers this release as well.

### Added

- **An alternative-splicing section in the analysis report.** rMATS results were
  written to `rmats_output/` and appeared nowhere in the document that gets
  emailed around. The report now stages that directory and reads the
  `MATS.JC.txt` and `MATS.JCEC.txt` files for every contrast.

  It shows events per type and contrast, a JC-against-JCEC agreement table, a
  PSI-difference volcano coloured by event type, a stacked bar of significant
  events, per-replicate PSI for the top 16 events, a JC-against-JCEC concordance
  scatter, and a searchable results table. The last panel counts genes whose
  splicing changed while their total expression did not: those are regulated at
  isoform level and appear nowhere else in the report, because the DE tables miss
  them by construction and the enrichment sections read from the DESeq2 ranked
  list.

  Counts are recomputed from the result files rather than read from
  `summary.txt`, which rMATS builds with an effect-size cutoff of 0 and which
  therefore reports larger numbers than the `FDR < 0.05`, `|dPSI| > 0.1`
  criteria in OUTPUTS.md section 11. Two facts the result files cannot show are printed
  above the results: rMATS is invoked without `--libType`, so a run configured as
  stranded is flagged as having been analysed unstranded, and a design with fewer
  than three replicates in any group is flagged because rMATS estimates its
  among-replicate variance from those observations.

  The per-replicate figure is the reason the section is worth reading at n=3. It
  shows whether a PSI difference of 0.3 is three replicates tightly grouped or
  one outlier dragging a mean, which the volcano cannot.

- **`--reference_level`** names the baseline condition, replacing a `REF` string
  hardcoded twenty times across five scripts. It reaches DESeq2, edgeR, rMATS,
  DEXSeq and diffSplice, so every contrast in a run is oriented the same way, and
  it is recorded in the run manifest and shown in the report's Run overview.

  The substance is not configurability but the failure mode. The baseline is the
  denominator of every contrast, so it decides which way every fold change and
  PSI difference points. A name that was not in the samplesheet used to fall
  back to alphabetical order silently, producing a complete and plausible set of
  results oriented against the wrong condition. **A level named explicitly now
  stops the run at launch if it is not present**, listing the conditions that
  are. Leaving the default with no `REF` condition keeps the previous behaviour,
  since that has always been allowed, but every tool now warns identically rather
  than some warning and others staying silent.

  It travels to the scripts as an environment variable set from the param, not as
  an argument: three of the five take a variadic list of count files last, so a
  positional parameter would have shifted every index.

- **`--validate_only`** validates the samplesheet and inputs, then exits before
  any process is scheduled. It calls the validation a normal run already
  performs, so there is no second set of rules to drift out of step: required
  columns, empty or duplicated sample ids, R1/R2 paths that resolve, at least
  two conditions with at least two replicates each, and `--design` variables
  that exist as columns. Every problem is reported at once, and it exits
  non-zero on failure so it can gate a script.

  A samplesheet problem is cheap to fix and expensive to find late, and the
  equivalent check previously existed only as `-stub-run`, which nobody finds
  without reading the docs closely. It warns rather than passing silently when
  given a file glob (no columns to check) or `--download_refs` /
  `--build_indices` (no samplesheet at all).

- **A machine-readable provenance record for downloaded reference sets.**
  `--download_refs` now writes `reference_metadata.json` beside the reference
  files, alongside the existing human-readable `download_log.txt`: source,
  requested and resolved Ensembl release, assembly, annotation version, and each
  file's URL, byte count and SHA-256. The checksums are accumulated from the
  download stream, so they cost no extra pass over the data.

  The download is the only moment some of this can be known. An Ensembl GTF's
  header carries the assembly, the assembly accession and the genebuild date,
  but not the release it was published in, and the trailing number in the
  filename is an annotation version, not the release (release-116 ships
  `Saccharomyces_cerevisiae.R64-1-1.63.gtf.gz`). Recorded at download time and
  kept with the files, a later run can report exactly which reference set it
  used instead of falling back to "user-supplied, release not recorded".

  Groundwork for surfacing run provenance in the analysis report, where a reader
  of the HTML alone currently cannot tell what was aligned or against what.

### Changed

- **rMATS contrasts are now oriented like every other contrast in the pipeline.**
  Output directories are named `<condition>_vs_REF` rather than
  `REF_vs_<condition>`, and `IncLevelDifference` is PSI(condition) minus PSI(REF), so
  a positive value means higher inclusion in the treatment, matching what a
  positive `log2FoldChange` means in the DESeq2 and edgeR tables beside it.

  **This inverts the sign of every splicing result relative to earlier
  releases.** Previously `--b1` was `REF`, so a positive `IncLevelDifference`
  meant higher inclusion in the control: a reader comparing a positive fold
  change with a positive PSI difference in the same results directory concluded
  they agreed when they pointed opposite ways. Nothing in the files marked which
  convention was in force beyond the directory name.

  Two consequences worth planning for. Anything scripted against
  `rmats_output/REF_vs_*/` breaks, which is the loud failure and the good case.
  And splicing results generated before this change cannot be compared with
  results generated after it without accounting for the flip. The file formats
  are identical and only the sign differs.

  Also aligned: rMATS now warns when no condition is named `REF`, where it
  previously fell back to alphabetical order silently. `deseq2.R` already warned
  in that case; the two now behave the same way.

### Documentation

- **Running without internet access.** `USAGE.md` gains a TRE / air-gapped
  section: Wave provisions several containers by contacting an external service
  at run time, so the pipeline does not run as configured in a secure
  environment. An offline bundle of all 27 Singularity images is published on
  Zenodo ([10.5281/zenodo.21880329](https://doi.org/10.5281/zenodo.21880329))
  and used with `-profile tre`, which disables Wave and pins the seven
  Conda-declared processes to the bundled images. Covers verification, the
  release pinning, and the point that references and gene sets travel
  separately. The bundle carries software, not data.


Roadmap items are tracked in
[working_docs/future_improvements.md](working_docs/future_improvements.md); current candidates include
contamination / rRNA screening, a `--contrasts` parameter, an Arriba fusion
caller and a bundled CI test profile.

## [1.5.1] - 2026-08-09

A fix release. The Salmon and Kallisto paths do not run in 1.5.0. Anyone using
`--aligner salmon` or `--aligner kallisto` should upgrade.

### Fixed

- **`tximport` no longer tries to read inferential replicates.** `TXIMPORT`
  failed on the Salmon path with `there is no package called 'jsonlite'`, and
  would have failed identically on the Kallisto path for `rhdf5`. tximport reads
  bootstrap / Gibbs samples by default, which pulls in a parser dependency that
  neither container carries, while nothing downstream consumes them and neither
  quantifier is asked to produce them in the first place (no `--numBootstraps`,
  no `-b`). `assets/tximport.R` now passes `dropInfReps = TRUE`, which costs
  nothing here and keeps both images minimal. If bootstraps are ever enabled for
  uncertainty-aware methods such as fishpond/swish, this has to be revisited
  along with those two packages.

  This was a latent bug from the day the pseudo-aligner path was written: it had
  never been run end to end.

### Verified

- **All four aligner paths now run end to end** on the yeast test dataset
  (STAR, HISAT2, Salmon and Kallisto) through index building, quantification,
  DESeq2 and edgeR, GSEA, gProfiler, MultiQC, the Quarto report and the
  `reproduce/` folders. HISAT2, Salmon and Kallisto had never been exercised
  before; running them is what surfaced the bug above.

  The four agree on the biology: 667 genes called significant by all four, every
  pairwise overlap at or above 83% of the smaller set, and the same strong
  down-regulation bias in each. Notably the concordance does not split along the
  genome-aligner / pseudo-aligner line: STAR agreed more closely with Salmon
  than with HISAT2 on this data.

### Documentation

- **`assets/test/README.md` rewritten around all four aligners**: a table
  mapping each `--aligner` to its index inputs, index parameter and count route;
  full build-and-run commands for each; why three of the four pass
  `--strandedness unstranded` (RSeQC needs a BAM, so `auto` cannot work without
  one) while STAR is left on `auto` so the inference path stays exercised; and
  an aligner-aware "what to check" including the cross-aligner concordance
  table. The concordance figures are qualified with the subsampling that
  produced them (1 M read pairs drawn by `seqtk sample -s42`) since the
  head-of-file fallback or a different depth will move the absolute counts
  without anything being wrong.

- **The GSEA gene-set path in that README is the corrected one.** References
  downloaded before 1.5.0 published the GMTs one level too deep, at
  `refs/<name>/gmt/gmt/`. A re-download writes the un-nested copy alongside the
  old directory rather than replacing it, so both exist and both are readable,
  which makes pointing at the wrong one quiet. Now called out explicitly.

- **`to-fix.md`: M18 added.** No test dataset exercises alternative splicing,
  DTU or isoform switching. The HISAT2 run's rMATS task completed and found one
  exon-skipping event and zero of every other class, so rMATS's plumbing is
  verified while its configuration (H7) is not: on this data a misconfigured
  rMATS and a correct one both find nothing. The same wall applies to H11, M17
  and `--diffsplice`. Fixing it needs a second small test dataset from a
  splicing-capable organism. Two now-stale claims corrected alongside it: M17
  and the suggested work order both still described the Salmon, Kallisto and
  HISAT2 paths as never executed.

## [1.5.0] - 2026-08-08

A reproducibility release. Every figure the pipeline publishes can now be
redrawn (and adapted) from the results directory alone, without rerunning
anything, and the analysis report is largely interactive.

### Added

- **`reproduce/` folders.** Each analysis output directory now carries a
  `reproduce/` subfolder holding everything needed to redraw any of its figures:
  the R objects the plot calls consume, gzipped copies of the tables behind
  them, and a standalone, commented R script per figure type. The scripts run
  from a terminal or from RStudio, need only the files beside them, and expose
  the settings worth changing (contrast, cutoffs, colours, dimensions) as
  named constants at the top.

  The guiding split is that the parent folder is for *reading* and `reproduce/`
  is for *running*: parent CSVs stay uncompressed so they open by double-click,
  while the `reproduce/` copies are gzipped, which R reads transparently.

  Objects are saved only where a plot genuinely needs one, and always the
  smallest that will do: the small `MDS` object rather than the whole
  `DGEList`, for instance, which is ~28x larger at 2,000 genes and grows with
  gene count. GSEA is the case that most needs it: `plotGseaTable` requires
  gene-set *membership*, which lives in the GMT (a pipeline input, never
  published with the results), so its figure cannot be rebuilt from the CSVs at
  any price.

  Figures are written with a `repro_` prefix and a matching `.info.txt`
  recording the settings used, the environment that regenerated them and where
  they came from, so a regenerated figure is never mistaken for the pipeline's
  own once it leaves the folder.

- **SVG alongside PNG for every figure**, at 300 dpi for the raster copy. SVG is
  written with `grDevices::svg()` rather than `ggsave(..., ".svg")`, which
  delegates to the `svglite` package that none of the pipeline containers carry.
  The report embeds the SVG; the PNG remains for slides, email and anything that
  cannot consume vector graphics.

- **An interactive analysis report.** PCA, MDS, the top-variable-gene heatmap,
  volcano, MA and enrichment plots are now plotly widgets with hover detail,
  replacing static images where the underlying data is available; the static
  copies are still published and are used as a fallback. The heatmap uses
  heatmaply for dendrograms on both axes and a condition colour bar.

  New panels: a **shrinkage diagnostic** showing the same contrast before and
  after apeglm, a **fold change vs abundance** plot for edgeR, a **GSEA dot
  plot** of the most significant gene sets, and a **gProfiler Manhattan plot**
  of enriched terms, the last two being the enrichment results that previously
  appeared in the report only as tables.

- **`log2FoldChange_MLE`** in the DESeq2 result tables: the unshrunken
  maximum-likelihood fold change, kept beside the apeglm-shrunken one so the
  size of the shrinkage can be seen rather than inferred.

- **`gene_id` as an explicit column** in every differential-expression and
  enrichment table. The IDs were previously written as row names, which
  `write.csv()` emits as a leading column with an *empty header*, so the
  authoritative identifier was the one field without a label, `read.csv()`
  renamed it to `X`, and a reader skimming the sheet saw `gene_name` first. Gene
  symbols are neither unique nor stable across annotation releases, so the
  stable identifier now carries a name.

- **Aggregated software versions in the MultiQC report**, and published to
  `pipeline_info/`. Every process's `versions.yml` was already being collected
  into `software_versions.yml`, but MultiQC has no parser for a bare
  `"PROCESS": {tool: version}` mapping, so it was silently ignored: the report
  listed only FastQC and fastp, the two tools whose own output embeds a version.
  All 17 tools now appear, and the file is published rather than existing only
  inside the work directory.

- **A Source FASTQ column** in MultiQC's General Statistics, mapping each
  displayed sample back to the file it came from.

### Changed

- **MultiQC sample names are reconciled at display time.** FastQC names samples
  after the FASTQ filename, fastp after the `--in1` path recorded in its JSON,
  and STAR and featureCounts after the sample id, so General Statistics could
  not merge them, and six samples appeared as 24 mostly-empty rows. MultiQC is
  now given a mapping built from the samplesheet (`--replace-names`).

  This is deliberately done in the reporting layer rather than by renaming the
  reads: the published `fastqc/<accession>_fastqc.html` files and the paths in
  `multiqc_sources.txt` are the run's provenance, and for public data the
  accession is what ties results back to the archive.

- **Figure data now lives in `reproduce/`** rather than beside the figures:
  `pca_data.csv`, `mds_data.csv` and the heatmap matrix moved there and are
  gzipped. The analysis tables stay where they were.

- **A mistyped file path now fails at launch.** Nextflow stages a missing input
  as a dangling symlink rather than refusing to start, so a wrong `--gmt`
  surfaced at the GSEA step after alignment and differential expression had
  already run. Eleven file and directory parameters are checked up front and all
  bad paths reported at once.

### Fixed

- **gProfiler results were structurally corrupt whenever a direction had exactly
  one enriched term.** The table was flattened with
  `apply(result, 2, as.character)`, which returns a matrix for a multi-row
  result but drops to a *named vector* at one row, so `write.csv()` wrote a
  single column named `"x"` holding one value per field. Real data, unreadable
  shape, no error. Only the list-columns are flattened now, which also keeps the
  numeric columns numeric.

- **`--download_gmt` published one directory too deep**, producing
  `<outdir>/gmt/gmt/*.gmt`: so the path given in the documentation did not
  exist.

- **General Statistics rendered blank.** MultiQC paints data-cell contents at
  negative z-index, which only works while every ancestor of the table is
  transparent; the report theme gave `.mqc-section` an opaque background, which
  painted over every value and every coloured bar. MultiQC applies the same
  reset itself in its print stylesheet.

- **The QC table in the analysis report** was built from `multiqc_data.json`,
  whose nested per-module structure produced a frame of nested data-frame
  columns that DT cannot render: every reader got a "Requested unknown
  parameter" popup and a table of meaningless values. It now reads MultiQC's
  flat `multiqc_general_stats.txt`, which is stable across MultiQC versions.

- **The top-variable-gene heatmap had never rendered.** `r-pheatmap` was not
  declared in the DESeq2 environment, and the plotting call is guarded by
  `requireNamespace()`, so the figure was skipped with only a log message while
  the report described it.

- **A dangling `else` in the report** aborted rendering at the DESeq2 results
  table. At top level R terminates the statement at the newline after the `if`
  body, so the `else` never parsed.

- **`versions.yml` from MULTIQC was malformed**, indented and containing a
  literal `END_VERSIONS` line.

### Notes

- The interactive heatmap adds **heatmaply** to the report environment, which
  pulls in `seriation`, `vegan`, `dendextend` and `viridis`. Verified against
  the ggplot2 4.x the environment resolves to. That pairing has broken in the
  past. The report falls back to a plain tile heatmap when the package is
  absent, so an older image still renders.

- Published figures draw every gene, with no downsampling: a published figure
  must be identical every time it is made. The report's interactive equivalents
  thin the non-significant cloud, where widget size matters and exact
  reproducibility does not.

- `isoform_switch.R` is **not** covered by the `reproduce/` conventions. Its
  figures are written by the package itself, so they bypass the shared figure
  writer and are PNG-only. It requires `--aligner salmon` and a transcript
  FASTA, which no current test exercises, so the work would ship unverified.

## [1.4.3] - 2026-08-04

A gene-set release. `--download_gmt` could not run at all: it requested a
package from a channel that has never carried it, and the fix is paired with an
upgrade to the current MSigDB gene sets.

### Changed

- **msigdbr upgraded from 7.5.1 to 26.1.0**, so `--download_gmt` now produces
  current MSigDB gene sets (release 2026.1) rather than the 2022 vintage that
  7.5.1 shipped. This required migrating `assets/download_gmt.R` to the API
  introduced in msigdbr 10.0.0: the `msigdbr()` argument `category` became
  `collection`, and the output column `gs_subcat` became `gs_subcollection`
  (the values, e.g. `"GO:BP"`, are unchanged). The script now asserts
  `msigdbr >= 10` up front and fails with an explicit message, rather than
  erroring deep inside a `tryCatch` and writing empty gene sets.

  Gene sets are still taken from the human MSigDB and mapped to other species by
  orthology (msigdbr's `db_species = "HS"` default), preserving previous
  behaviour. MSigDB's native mouse collections are left as a deliberate future
  choice rather than a silent change of results.

  **Note:** from msigdbr 24 the gene sets are fetched over HTTPS on first use
  instead of being bundled in the package, so `--download_gmt` now needs outbound
  network access on whichever machine runs it.

### Removed

- **Runtime package installation in `download_gmt.R`.** The script tried
  `BiocManager::install("msigdbr")` if the package was missing, which could
  never have worked, since msigdbr is a CRAN package, not a Bioconductor one. A
  process that installs its own dependencies at run time is neither reproducible
  nor guaranteed a network or a writable library path; the environment is now
  the process definition's responsibility, and a missing package fails with a
  clear message.

### Fixed

- **`--download_gmt` could not run at all.** `DOWNLOAD_GMT` requested
  `bioconda::r-msigdbr`, but msigdbr is a CRAN package and has never existed in
  the bioconda channel, so the environment could not be solved. It is now
  `conda-forge::r-msigdbr`. (Both this and the `BiocManager` call above stem from
  the same mistaken assumption that msigdbr is a Bioconductor package.)

- **A scientific name passed to `--organism` was always rejected.** The organism
  resolver lower-cased its input to compare against its alias table, then
  returned that lower-cased string when no alias matched, so `"Danio rerio"`
  became `"danio rerio"` and failed the lookup against msigdbr's `species_name`,
  even though the species is available. Only the gProfiler-style codes and
  common names ever worked, despite the scientific name being documented.
  Matching is now case-insensitive against both msigdbr's scientific and common
  name columns, and always resolves to msigdbr's own capitalisation.

- **`download_gmt.R` reported success when it had downloaded nothing.** Each
  collection was wrapped in a `tryCatch` that logged the error and continued, and
  the script then printed "Download complete." and exited 0 regardless. It now
  tracks what was actually written, still tolerates one collection being
  unavailable, and exits non-zero with the underlying failures if no gene sets
  were retrieved at all.

## [1.4.2] - 2026-08-04

An HPC-execution release: rnaseq-flow can now be submitted to an SGE cluster
with `-profile sge`, tuned for the UCL Research Computing clusters. No change to
any analysis step: this release only affects how and where jobs are run.

### Added

- **SGE / UCL Myriad execution profile: `-profile sge`.** A new
  `conf/sge.config` submits every process to an SGE cluster with Singularity,
  registered as a profile in `nextflow.config`. Derived from the nf-core
  institutional config for UCL Myriad (Chris Wyatt, Fernando Duarte; MIT) and
  adapted to rnaseq-flow's resource profile:
  - Memory is requested **per core** in the form SGE expects (`-l mem=<X>M`,
    multiplied by the slots in `-pe smp N`) and **rounded up**. Groovy's `/` on
    integral types returns a BigDecimal, so a request that does not divide
    evenly (`STAR_GENOME_GENERATE` at 38 GB / 12 cpus, most `HISAT2_BUILD`
    sizes) would otherwise emit a fractional value such as
    `-l mem=3242.6666666667M`, which the scheduler rejects.
  - `params.max_time` is set to `48.h`. The pipeline default of `240.h` becomes
    `-l h_rt=240:00:00`, above the queue limit, so every job would be rejected
    at submission.
  - Node-local scratch is both requested (`-l tmpfs=`, sized per process label)
    and used (`scratch = '$TMPDIR'`), keeping the heavy RNA-seq I/O off the
    shared filesystem.
  - Jobs are routed to the right **node class** automatically. Because SGE
    allocates memory per slot, what decides where a job can run is the
    memory-per-core ratio, not the total: a Myriad standard (D) node offers
    4.4 GB/core, so anything above that matches no D node whatever its total.
    Every process here sits at ≤ 4 GB/core except mammalian HISAT2 index
    building (17.0 GB/core for human, 13.2 for mouse), which now has
    `-ac allow=IB` appended and queues against the high-memory nodes instead.
  - **A mammalian HISAT2 index is splice-aware by default.** `HISAT2_BUILD` is
    given its own `resourceLimits` so it is exempt from the standard-node memory
    ceiling; its GTF-derived estimate (~204 GB for human) passes through
    unclamped rather than being reduced to 160 GB, which would have silently
    dropped `--ss`/`--exon`. The exemption is scoped to that one process, so no
    other job can request high-memory-node resources. Sites without high-memory
    access should lower it. See the note in `conf/sge.config`.
  - The Apptainer cache and temp directories are pointed at `$HOME/Scratch`.

- **Institutional-config parameters are declared in the schema.**
  `config_profile_description` / `_contact` / `_url` are the nf-core convention
  for site configs, and `conf/sge.config` sets them, but the unknown-parameter
  check rejected any parameter absent from `nextflow_schema.json`, so
  `-profile sge` failed immediately with "Unknown parameter(s)". They are now
  declared in a hidden `institutional_config_options` group, which also lets any
  other institutional config be layered on with `-c`. `--help` learned to honour
  the schema's `hidden` flag, so these stay out of the printed parameter list.

### Fixed

- **GSEA results are now reproducible.** `fgsea()` dispatches to the multilevel
  algorithm, which estimates its p-values by Monte Carlo sampling, and nothing
  seeded it, so the same ranked list gave different p-values, and a different
  pathway order, on every run (including on `-resume`). `gsea.R` now seeds the
  generator once per contrast, so each contrast is reproducible on its own
  regardless of how many contrasts a run has or the order they are processed in.

- **GSEA no longer discards the leading edge.** The `leadingEdge` column, the
  genes driving each enrichment, and the part of a GSEA result that actually
  gets followed up, was deleted before the results were written. It is now
  collapsed to a `/`-delimited string and kept. This also removes a latent trap
  in the column-dropping idiom: `-which(names(x) %in% "leadingEdge")` evaluates
  to `-integer(0)` if the column is ever absent, which selects *zero* columns
  and writes an empty table.

- **gProfiler over-representation now tests against the right background.**
  `gprofiler.R` queried with `domain_scope = "annotated"` and no custom
  background, so a contrast's significant genes were tested against every gene
  g:Profiler holds an annotation for, rather than against the genes that were
  actually measured. That inflates enrichment significance across the board and
  most severely for tissue-specific categories, the ones an RNA-seq experiment
  is usually looking for. The background is now the tested gene universe (the
  rows of the DESeq2 result table, i.e. everything surviving expression
  filtering), passed as `custom_bg` with `domain_scope = "custom_annotated"`.
  **Enrichment results from earlier versions will differ, and should be
  regarded as over-optimistic.**

## [1.4.0] - 2026-07-17

### Added

- **Count-matrix entry point (`--counts`).** The pipeline can now start from a
  pre-computed gene count matrix, skipping QC and alignment and entering directly
  at differential expression (DESeq2, edgeR, GSEA, gProfiler, Quarto report). This
  supports re-analysing published or collaborator count tables (e.g. GEO
  supplementary files). Two layouts are auto-detected: featureCounts wide output
  and a plain gene-id + samples matrix (tab or comma delimited), including
  gzipped and header-less matrices. Requires `--input` (for the design) and
  `--gtf` (for gene annotation); the `R1`/`R2` samplesheet columns become
  optional. Non-integer input (normalised / TPM / FPKM or Salmon/Kallisto
  estimates) and Entrez/RefSeq-keyed matrices are rejected with clear guidance.
  See [USAGE.md §4.8](USAGE.md#48-starting-from-a-count-matrix---counts).

### Fixed

- **GSEA now ranks genes by the identifier the gene sets actually use.** `gsea.R`
  ranked genes by their Ensembl gene IDs, but MSigDB `--gmt` files (and the
  pipeline's own downloaded gene sets) are keyed by gene *symbol*, so the ranked
  list and the pathways overlapped at essentially zero genes: fgsea returned an
  empty table and the report's GSEA section silently showed "no data". Ranking
  now uses whichever identifier overlaps the gene sets (the annotated gene
  symbol, falling back to the Ensembl ID for an Ensembl-keyed GMT), collapses
  duplicate symbols to their most-extreme statistic, and warns (rather than
  failing silently) when the overlap is too low to trust.

## [1.3.0] - 2026-07-08

Nextflow 26 support. Nextflow's strict language parser, the default from
Nextflow 25.10 and used by `nextflow lint`, rejected several constructs the
pipeline relied on, so it would not run on current Nextflow. The config and
scripts are migrated to the strict language and now pass `nextflow lint` with
zero errors and zero warnings; the full workflow was verified end-to-end on
Nextflow 26.04 (STAR, Salmon and reference-download paths).

**Minimum Nextflow is now 25.10** (`nextflowVersion = '!>=25.10.0'`, was
`22.10.1`). The strict-language constructs used here (`process.resourceLimits`,
the entry-workflow `onComplete:` section, and no top-level script statements)
require the new parser, which is the default from 25.10.

### Changed

- **Resource ceilings now use `process.resourceLimits`** (native, Nextflow
  24.04+) instead of the `check_max()` helper. The strict config parser forbids
  function definitions in a config file, so `check_max()` (and the
  `hisat2_build_mem()` helper added in 1.2.0) could not be defined there.
  `--max_cpus` / `--max_memory` / `--max_time` still cap every request exactly as
  before; the HISAT2 index-build memory estimate is now an inline `ext`
  closure in `conf/base.config`. No change to the resources any process requests.

- **Entry-workflow `onComplete:` section.** The run-completion summary
  (`pipeline_info/run_summary.html`) was written by a top-level
  `workflow.onComplete { }` handler, which the strict parser does not allow. It
  is now the entry workflow's `onComplete:` section; behaviour is unchanged
  (verified: the summary is written on both success and failure).

- **Trace-file timestamps are inlined.** The shared `def trace_timestamp`
  variable is gone (the strict parser forbids config variable declarations); each
  of the timeline / report / trace filenames computes the timestamp inline.

### Fixed

- **Top-level script statements moved into the workflow.** The schema-driven
  `--help`, parameter typo-detection and required-input checks ran as top-level
  statements in `main.nf`, which the strict parser rejects. They are now a
  `checkParameters()` function called from the entry workflow's `main:` section.
  `--help` and typo-detection behave exactly as before.

- **Strict-syntax script cleanups.** Removed a `while` loop (no longer supported,
  replaced with a range iterator), C-style multi-variable declarations, and
  `;`-joined statements in the run-summary code; converted the run-summary
  formatting closures to top-level functions (the strict parser does not resolve
  a closure variable called from inside another closure).

- **Deprecation warnings cleared.** `Channel.*` factory access → `channel.*`;
  implicit closure parameters (`it`) → explicit parameters; unused closure
  parameters prefixed with `_`; single workflow emit given as an unnamed
  expression. `nextflow lint .` now reports no warnings.

## [1.2.0] - 2026-07-08

A reference-download and index-building release. `--download_refs` selected the
wrong GTF and its "current release" path had stopped working against Ensembl;
both are fixed, the workflow now fetches the transcriptome it was always missing,
and the HISAT2 index build no longer runs out of memory on mammalian genomes.

**Re-download your reference set.** Any run whose references came from
`--download_refs` before this version used a patch/haplotype annotation
(`*.chr_patch_hapl_scaff.gtf.gz`) against a primary-assembly genome, and should
be regarded as provisional. See *Fixed* below for what that did and did not
affect.

### Fixed

- **`--download_refs` downloaded the wrong GTF.** `assets/download_refs.py`
  chose the annotation by *excluding* known variants. Ensembl lists them
  alphabetically: `abinitio`, `chr`, `chr_patch_hapl_scaff`, then the canonical
  file, so the first surviving candidate was always
  `*.chr_patch_hapl_scaff.gtf.gz`, a patch/haplotype annotation that does not
  describe the `dna.primary_assembly` genome downloaded alongside it. On Ensembl
  release-116 human that GTF spans 528 contigs against the FASTA's 70 (458 with
  no sequence at all), carries 86,411 gene records instead of 78,941, and raises
  duplicated gene symbols from 484 to 3,384 (`HLA-A` appears 8× instead of
  once). Gene `gene_id`s stay unique and the surplus genes receive no reads, so
  gene-level counts were not themselves corrupted, but STAR's index disagreed
  with its annotation, every annotation-derived table carried phantom genes, and
  symbol-keyed steps saw colliding names.

  The GTF and the transcriptome are now selected by **the assembly named in the
  genome FASTA**, and anything that does not match exactly one file is a hard
  error rather than a guess. Two simpler rules were tried and rejected: the
  trailing number in a GTF filename is not always the Ensembl release
  (release-116 ships `Saccharomyces_cerevisiae.R64-1-1.63.gtf.gz`), and a single
  release directory can hold GTFs for more than one assembly (release-110 has
  both `Drosophila_melanogaster.BDGP6.32.110.gtf.gz` and `...BDGP6.46.110.gtf.gz`
  while the genome is `BDGP6.46`).

- **`--download_refs` no longer works against `pub/current_gtf/`.** Ensembl has
  removed that alias: it now returns 404 over both HTTP and HTTPS, although
  `pub/current_fasta/` still resolves. A `current` download therefore failed to
  find any annotation at all. `current` is now resolved to a concrete release
  number up front (Ensembl REST `/info/data`, falling back to scraping `pub/`),
  and the genome, GTF and transcriptome are all fetched from that same
  `release-<N>/` directory.

- **Partial reference sets were reported as success.** A failed or missing
  download left `references/` holding whatever had arrived, and the process
  exited 0. `download_refs.py` now exits non-zero unless all three files are
  found, downloaded and verified, and `DOWNLOAD_REFS` declares `fasta` and `gtf`
  as required rather than `optional` outputs.

- **`--download_source ncbi` was a silent no-op**, producing a directory that
  contained only a log file. It is now a hard error naming the supported
  alternatives.

- **`HISAT2_BUILD` ran out of memory on mammalian genomes.** A splice-aware
  HISAT2 index (`hisat2-build --ss --exon`) needs on the order of 200 GB for
  human, but the process only requested the 48 GB of the `process_high` label,
  so the build was OOM-killed, retried once, and failed. It now requests memory
  estimated from the GTF size, roughly `8.GB + 45.GB` per GB of uncompressed
  annotation (about 204 GB for human, 158 GB for mouse, 9 GB for yeast), still
  capped by `--max_memory`. When the granted memory is below what a splice-aware
  build needs, `HISAT2_BUILD` now drops `--ss`/`--exon` and builds a
  non-splice-aware index (with a clear warning) instead of being killed. A new
  `--hisat2_build_memory` parameter overrides the estimate.

### Added

- **`--hisat2_build_memory` parameter.** Sets the memory a splice-aware HISAT2
  index build is assumed to need (e.g. `200.GB`); default is estimated from the
  GTF size. Doubles as the threshold below which the build degrades to a
  non-splice-aware index.

- **The reference download now fetches the transcriptome** (`*.cdna.all.fa.gz`,

- **The reference download now fetches the transcriptome** (`*.cdna.all.fa.gz`,
  matched to the genome's assembly, never the `cdna.abinitio` prediction set).
  `--download_refs` previously produced no transcript FASTA at all, while
  `--build_indices` hard-requires one for Salmon and Kallisto: the two helper
  workflows could not feed each other. `DOWNLOAD_REFS` gained a matching
  `transcript_fasta` output.

  This is cDNA only. A total-RNA / rRNA-depleted library should also index the
  Ensembl ncRNA FASTA, or lncRNAs go unquantified.

- **Download integrity checking.** Every file is fetched over HTTPS with retries
  and backoff, checked against the advertised `Content-Length`, and streamed
  through a full gzip decode to catch truncation before the pipeline uses it.

- **Reference provenance.** `references/download_log.txt` now records the
  resolved Ensembl release, the assembly name, all three filenames, and the
  exact `--download_release <N>` needed to reproduce the set, so a `current`
  download stays interpretable after Ensembl moves on.

### Changed

- **`DOWNLOAD_REFS` output contract.** The `fasta` output glob is now anchored
  on `.dna.` so the soft-masked (`dna_sm`) and repeat-masked (`dna_rm`) genome
  variants can never be emitted in its place; `gtf` and `fasta` are no longer
  `optional`; and the `stub` block uses realistic Ensembl filenames so the
  output globs are actually exercised by `-stub-run`.

- **Genome FASTA selection** prefers a whole-genome `dna.primary_assembly` file
  and falls back to `dna.toplevel` only when the species publishes none, which
  correctly handles Drosophila, whose `primary_assembly` files are per-chromosome
  (`...dna.primary_assembly.2L.fa.gz`) rather than whole-genome.

## [1.1.0] - 2026-05-25

### Added

- **Differential splicing: `--diffsplice`.** An edgeR `diffSpliceDGE` test of
  differential feature usage: exon-level on the STAR/HISAT2 route (via a new
  `featureCounts -f` per-exon count run) and transcript-level on the
  Salmon/Kallisto route. Adds the `DIFFSPLICE` and `FEATURECOUNTS_EXON`
  processes and a `diffsplice_output/` results directory.
- **Batch / covariate modelling.** The DESeq2/edgeR design is no longer fixed
  to `~ condition`: an optional `batch` samplesheet column is auto-detected and
  makes the model `~ batch + condition`, and a `--design` parameter accepts any
  formula (e.g. `~ sex + batch + condition`). Samplesheet validation checks that
  every design covariate is a real samplesheet column.
- **Gene-symbol annotation.** A new `GTF2GENEINFO` step parses the GTF into a
  gene_id/gene_name/gene_biotype table; the DESeq2, edgeR, DTU and diffSplice
  result tables now carry `gene_name` and `gene_biotype` columns, so they are
  readable without a separate ID-mapping step.
- **Per-contrast volcano plots.** DESeq2 and edgeR now write a
  `volcano_<A>_vs_<B>.png` for every contrast: log2 fold change vs
  −log10 p-value, with genes passing `padj`/`FDR < 0.05` and `|log2FC| > 1`
  coloured (up red, down blue), alongside the existing MA / smear plots.
- **apeglm LFC shrinkage (DESeq2).** DESeq2 log2 fold changes are now shrunk
  with the apeglm estimator (`lfcShrink`), pulling low-count / high-variance
  estimates toward zero for better gene ranking and cleaner MA / volcano
  plots; the Wald `stat` / p-value / FDR are kept from the unshrunken fit so
  significance calling is unchanged. For non-reference contrasts the condition
  factor is releveled and the GLM refitted so the effect is a single
  coefficient apeglm can shrink. `DESEQ2` is now Conda/Wave-provisioned, as
  apeglm is not carried by the deseq2-only biocontainer.
- **Custom MultiQC report.** `assets/multiqc_config.yml` sets the report title,
  orders the modules in pipeline order and cleans sample names; a custom CSS
  theme and logo restyle the report in the rnaseq-flow identity.
- **Expanded Quarto analysis report.** The Quarto report
  (`quarto_report/analysis_report.html`, formerly QC-only `qc_report.html`)
  grew into a full analysis report: per-contrast significant-gene counts,
  interactive plotly volcano plots for DESeq2 and edgeR, the PCA / MDS /
  heatmap panels, a DESeq2-vs-edgeR agreement table, and searchable (DT)
  DESeq2 / edgeR / GSEA / gProfiler result tables, each section rendered only
  when its data is present. `QUARTO_REPORT` now takes the DE/enrichment result
  directories as inputs and is Conda/Wave-provisioned (it needs plotly + DT,
  which the previous `rocker/verse` image lacked).
- **Run-completion summary.** A `workflow.onComplete` handler now writes
  `pipeline_info/run_summary.html` at the end of every run (success or
  failure): run status, duration and command line, links to the MultiQC
  report and every key result directory that was produced, and a per-process
  table of task count, total job time, peak memory and mean CPU usage
  aggregated from the execution trace (`trace.raw = true` keeps that trace
  machine-readable). A concise version is also printed to the console.
- **`CITATIONS.md`.** Every tool with its publication (verified against PubMed),
  grouped by pipeline stage, plus a ready-to-paste methods-paragraph template.
- **rnaseq-flow logo.** A vector logo (`assets/rnaseq-flow_logo.svg`, with a
  PNG companion) now appears on the MultiQC report, the `overview.html`
  workflow diagram and the Word user guide.

### Changed

- **edgeR contrasts now use the quasi-likelihood GLM throughout.** Every
  pairwise contrast is tested with `glmQLFTest`; the previous `exactTest` path
  for non-reference pairs has been removed. `exactTest` ignores the design
  matrix, so the GLM path is what makes the new covariate modelling correct and
  keeps all contrasts mutually consistent.
- **Kallisto now honours `--strandedness`.** `forward` / `reverse` are mapped
  to kallisto's `--fr-stranded` / `--rf-stranded`. Kallisto produces no BAM for
  RSeQC, so strandedness cannot be auto-inferred: `auto` runs
  library-type-agnostic and logs a warning.
- **`overview.html`** gained the diffSplice node and metro-map stations, and
  the metro map was reworked with compact, evenly-paired interchanges.

## [1.0.0] - 2026-05-23

First release of the modular bulk RNA-seq pipeline.

### Added

#### Core workflow

- Three run modes from a single entry point: `--download_refs` (fetch genome
  FASTA + GTF from Ensembl), `--build_indices` (STAR / HISAT2 / Salmon /
  Kallisto), and the full `RNASEQ` analysis workflow.
- Read QC and trimming with FastQC and fastp.
- Four interchangeable aligners selected with `--aligner`: STAR and HISAT2
  (genome alignment) and Salmon and Kallisto (pseudo-alignment).
- Post-alignment QC with RSeQC, CPM-normalised BigWig coverage tracks
  (deepTools) and gene-level quantification with featureCounts.
- Differential expression with DESeq2 and edgeR, run in parallel as two
  independent callers on the same gene counts.
- Alternative splicing (rMATS), gene-fusion detection (STAR-Fusion) and
  functional enrichment (fgsea GSEA and gprofiler2).
- Aggregated reporting with MultiQC and a Quarto QC report.
- `--stop_at` staging (`preQC`, `postQC`, `DE`, `GSEA`).

#### Transcript-level analysis

- `tximport` step that summarises Salmon/Kallisto transcript quantification to
  gene level, so the pseudo-aligners feed DESeq2/edgeR with length-aware
  normalisation.
- IsoformSwitchAnalyzeR for transcript isoform-switch detection (Salmon).
- DEXSeq differential transcript usage (DTU) test, opt-in via `--dtu`
  (Salmon/Kallisto), flagging genes whose isoform proportions shift between
  conditions.

#### Reproducibility & robustness

- Per-process resource configuration (`conf/base.config`) with `check_max`
  ceilings and a one-retry-with-doubled-resources policy.
- `conf/modules.config` `publishDir` rules and a `stub` block in every process
  for fast `-stub-run` dry-runs.
- Ensembl release pinning (`--download_release`), writing references into a
  versioned `v<release>` subfolder.
- Per-sample strandedness auto-detection (`--strandedness auto`): RSeQC
  `infer_experiment` results are fed straight into featureCounts.
- Fail-fast samplesheet validation (required columns, unique sample ids, FASTQ
  existence, >= 2 conditions and >= 2 replicates per condition).
- `nextflow_schema.json` enabling `--help` and parameter typo-detection.
- Wave on-the-fly container provisioning for Conda-declared processes.

#### Documentation

- `README.md`, `USAGE.md` and `OUTPUTS.md`.
- `overview.html`: an interactive workflow diagram (DAG and metro-map views).
- `rnaseq-flow_User_Guide.docx`: a formatted user guide.
