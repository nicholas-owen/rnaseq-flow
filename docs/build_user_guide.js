// =============================================================================
// rnaseq-flow User Guide generator
// -----------------------------------------------------------------------------
// Builds ../rnaseq-flow_User_Guide.docx from the content defined in this file.
// The Word document is generated, not hand-edited: edit the `children` array
// below and re-run to regenerate.
//
//   cd docs
//   npm install          # one-time, installs the docx dependency
//   npm run build        # or: node build_user_guide.js
//
// The pipeline logo is read from ../assets/multiqc_logo.png; the .docx is
// written to the repository root.
// =============================================================================

const fs = require('fs');
const path = require('path');
const {
  Document, Packer, Paragraph, TextRun, ImageRun, Table, TableRow, TableCell,
  Header, Footer, AlignmentType, LevelFormat, TableOfContents, HeadingLevel,
  BorderStyle, WidthType, ShadingType, PageNumber, PageBreak, TabStopType,
  TabStopPosition, PageOrientation
} = require('docx');

// The workflow map is pushed into `children` between these two markers, and
// splitAtMap() below cuts the document there so it can have a landscape page.
// Markers rather than an index, so inserting content earlier cannot silently
// move the cut.
const MAP_START = Symbol('map-start');
const MAP_END = Symbol('map-end');

function splitAtMap(all) {
  const a = all.indexOf(MAP_START), b = all.indexOf(MAP_END);
  if (a < 0 || b < 0) throw new Error("the workflow map markers are missing from the document body");
  return [
    { landscape: false, children: all.slice(0, a) },
    { landscape: true,  children: all.slice(a + 1, b) },
    { landscape: false, children: all.slice(b + 1) },
  ];
}

const REPO_ROOT  = path.join(__dirname, '..');
const logoBuffer = fs.readFileSync(path.join(REPO_ROOT, 'assets', 'multiqc_logo.png'));

// Written by build_map.js, which npm run build calls first. Failing loudly
// here beats shipping a guide whose map is from an older model.
const MAP_PNG = path.join(REPO_ROOT, 'workflow_map.png');
if (!fs.existsSync(MAP_PNG)) {
  throw new Error("workflow_map.png is missing: run `node build_map.js --png` first, or `npm run build`");
}
const mapBuffer = fs.readFileSync(MAP_PNG);
// Read from the SVG the same generator wrote, so the aspect ratio cannot drift.
const MAP_VB = fs.readFileSync(path.join(REPO_ROOT, 'workflow_map.svg'), 'utf8')
  .match(/viewBox="0 0 (\d+) (\d+)"/);
const MAP_RATIO = MAP_VB ? Number(MAP_VB[2]) / Number(MAP_VB[1]) : 0.62;
const OUTPUT_DOCX = path.join(REPO_ROOT, 'rnaseq-flow_User_Guide.docx');

// The version is read from nextflow.config, the one place it is authoritative,
// so the title page cannot drift from the pipeline the way a typed string did.
const VERSION = (fs.readFileSync(path.join(REPO_ROOT, 'nextflow.config'), 'utf8')
  .match(/^\s*version\s*=\s*'([^']+)'/m) || [])[1];
if (!VERSION) throw new Error("could not read manifest.version from nextflow.config");

const CONTENT_W = 9360;
const BLUE = "1F4E79", LBLUE = "D6E4F0", GREY = "F2F2F2", ACCENT = "2E75B6";

// ---- helpers --------------------------------------------------------------
const H1 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(t)] });
const H2 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun(t)] });
const H3 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_3, children: [new TextRun(t)] });

function P(text, opts = {}) {
  const runs = Array.isArray(text)
    ? text
    : [new TextRun({ text, bold: !!opts.bold, italics: !!opts.italics })];
  return new Paragraph({ children: runs, spacing: { after: 120 }, ...opts.p });
}
const BOLD = (t) => new TextRun({ text: t, bold: true });
const PLAIN = (t) => new TextRun({ text: t });
const CODEINLINE = (t) => new TextRun({ text: t, font: "Consolas", size: 20 });

function bullet(text) {
  const runs = Array.isArray(text) ? text : [new TextRun(text)];
  return new Paragraph({ numbering: { reference: "bullets", level: 0 },
    children: runs, spacing: { after: 60 } });
}

function codeBlock(lines) {
  return lines.map((ln, i) =>
    new Paragraph({
      shading: { type: ShadingType.CLEAR, fill: "F4F4F4" },
      spacing: { before: i === 0 ? 60 : 0, after: i === lines.length - 1 ? 140 : 0 },
      indent: { left: 120 },
      children: [new TextRun({ text: ln || " ", font: "Consolas", size: 19 })],
    }));
}

function note(text) {
  return new Paragraph({
    shading: { type: ShadingType.CLEAR, fill: "FFF4CE" },
    border: { left: { style: BorderStyle.SINGLE, size: 18, color: "E0A800", space: 6 } },
    indent: { left: 160 }, spacing: { before: 80, after: 140 },
    children: [BOLD("Note  "), new TextRun(text)],
  });
}

const border = { style: BorderStyle.SINGLE, size: 2, color: "BFBFBF" };
const borders = { top: border, bottom: border, left: border, right: border,
  insideHorizontal: border, insideVertical: border };

function cell(text, w, { head = false, bold = false } = {}) {
  const runs = (Array.isArray(text) ? text : [text]).map(seg =>
    typeof seg === "string"
      ? new TextRun({ text: seg, bold: head || bold, color: head ? "FFFFFF" : "000000", size: 19 })
      : seg);
  return new TableCell({
    width: { size: w, type: WidthType.DXA },
    shading: { type: ShadingType.CLEAR, fill: head ? BLUE : "FFFFFF" },
    margins: { top: 60, bottom: 60, left: 110, right: 110 },
    children: [new Paragraph({ children: runs })],
  });
}

function table(widths, rows) {
  return new Table({
    width: { size: CONTENT_W, type: WidthType.DXA },
    columnWidths: widths,
    rows: rows.map((r, ri) => new TableRow({
      children: r.map((c, ci) => cell(c, widths[ci], { head: ri === 0 })),
      tableHeader: ri === 0,
    })),
  });
}
const spacer = () => new Paragraph({ spacing: { after: 80 }, children: [] });

// ---------------------------------------------------------------------------
const children = [];

// Title page
children.push(
  new Paragraph({ spacing: { before: 2300, after: 0 }, alignment: AlignmentType.CENTER,
    children: [new ImageRun({ type: "png", data: logoBuffer,
      transformation: { width: 384, height: 82 } })] }),
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 120, after: 0 },
    children: [new TextRun({ text: "Modular Bulk RNA-seq Analysis Pipeline", size: 32, color: ACCENT })] }),
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 480, after: 0 },
    children: [new TextRun({ text: "User Guide & Output Interpretation", size: 30, bold: true })] }),
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 200, after: 0 },
    children: [new TextRun({ text: "Version " + VERSION, size: 24, color: "595959" })] }),
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 2200, after: 0 },
    children: [new TextRun({ text: "Built with Nextflow DSL2", italics: true, size: 24, color: "595959" })] }),
  new Paragraph({ children: [new PageBreak()] }),
);

// TOC
children.push(
  new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun("Contents")] }),
  new TableOfContents("Table of Contents", { hyperlink: true, headingStyleRange: "1-2" }),
  new Paragraph({ children: [new PageBreak()] }),
);

// 1. About
children.push(H1("1. About this pipeline"));
children.push(P("rnaseq-flow is a modular bulk RNA-seq analysis pipeline implemented in Nextflow DSL2. It processes raw FASTQ files through quality control, read alignment or pseudo-alignment, gene quantification, differential expression, alternative splicing, gene-fusion detection and functional enrichment, and aggregates everything into interactive HTML reports."));
children.push(P("The pipeline is modular in three senses: you choose the aligner, you choose which analysis stages run, and you can supply references directly or generate them with built-in helper workflows."));
children.push(P([BOLD("If you would rather follow a worked example than read a reference, "), PLAIN("rnaseq-flow_Example_Analysis.md in the repository takes a real public dataset from download to results in under an hour and ends with a biological signature you can check your setup against. Section 11 lists the other documents.")]));
// The workflow map, generated by build_map.js from the model in overview.html.
// On its own landscape page: at portrait width the station labels are too
// small to read. 920px against a 960px content width (15840 twips less two
// 720 margins, at 96dpi) leaves the heading and caption room on the page.
children.push(MAP_START);
children.push(H2("The workflow at a glance"));
children.push(
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 40, after: 60 },
    children: [new ImageRun({ type: "png", data: mapBuffer,
      transformation: { width: 920, height: Math.round(920 * MAP_RATIO) } })] }),
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 0 },
    children: [new TextRun({
      text: "Every station and every route. Exactly one aligner runs per execution, and which of the rest run depends on the flags "
          + "and on --stop_at, shown as the four bands. overview.html traces a single configuration interactively.",
      size: 17, color: "595959", italics: true })] })
);
children.push(MAP_END);

children.push(H2("Analysis stages"));
children.push(table([2400, 2400, 4560], [
  ["Stage", "Tools", "Purpose"],
  ["Read QC & trimming", "FastQC, fastp", "Raw-read QC and adapter/quality trimming"],
  ["UMI handling", "UMI-tools", "Extract the UMI before trimming, deduplicate the BAM after alignment (--umi, genome aligners only)"],
  ["rRNA removal", "SortMeRNA", "Filter rRNA out before alignment (--remove_rrna)"],
  ["Genome alignment", "STAR, HISAT2", "Sorted, indexed BAM alignments"],
  ["Pseudo-alignment", "Salmon, Kallisto", "Fast transcript-level quantification"],
  ["Alignment QC", "RSeQC", "Strandedness (auto-fed to featureCounts), read distribution, gene-body coverage"],
  ["Duplication QC", "Picard, dupRadar", "Is the duplication PCR artefact or high expression? On by default for the genome aligners; marks duplicates and removes none (--skip_dupradar)"],
  ["Coverage tracks", "deepTools", "CPM-normalised BigWig files for IGV/UCSC"],
  ["Gene quantification", "featureCounts", "Gene-level count matrix (STAR/HISAT2)"],
  ["Transcript-to-gene counts", "tximport", "Summarises Salmon/Kallisto to gene level for DE"],
  ["Differential expression", "DESeq2, edgeR", "Two methods run in parallel as a cross-check"],
  ["Alternative splicing", "rMATS", "SE, MXE, A3SS, A5SS, RI splicing events"],
  ["Fusion detection", "STAR-Fusion", "Gene fusions (requires a CTAT library)"],
  ["Isoform switching", "IsoformSwitchAnalyzeR", "Transcript-usage switches (Salmon)"],
  ["Transcript usage (DTU)", "DEXSeq", "Isoform-proportion shifts between conditions (Salmon/Kallisto, opt-in)"],
  ["Differential splicing", "edgeR diffSpliceDGE", "Exon-usage (STAR/HISAT2) and transcript-usage (Salmon/Kallisto) shifts (opt-in)"],
  ["Functional enrichment", "fgsea, gprofiler2", "GSEA and GO/pathway over-representation"],
  ["Reporting", "MultiQC, Quarto", "Aggregated HTML reports"],
]));
children.push(spacer());

// 2. Requirements
children.push(H1("2. Requirements & installation"));
children.push(bullet([BOLD("Nextflow "), PLAIN("version 25.10.0 or newer (the pipeline uses the strict language, default from 25.10; verified on 26.04).")]));
children.push(bullet([BOLD("Java "), PLAIN("17 to 26 (required by Nextflow; Java 11 has not been supported since Nextflow 24).")]));
children.push(bullet([BOLD("A container engine "), PLAIN("- Docker or Singularity/Apptainer - or Conda. Every process declares its own container, so no bioinformatics tools need to be installed manually.")]));
children.push(P([BOLD("Install Nextflow:")]));
children.push(...codeBlock([
  "curl -s https://get.nextflow.io | bash",
  "sudo mv nextflow /usr/local/bin/",
  "nextflow -version",
]));
children.push(P([BOLD("Validate the pipeline without data. "), PLAIN("Every process ships a stub block, so the full workflow graph can be dry-run in seconds:")]));
children.push(...codeBlock([
  "nextflow run main.nf --input samplesheet_test.csv --aligner star \\",
  "    --star_index fake --gtf fake.gtf -stub-run",
]));
children.push(P([BOLD("Check a samplesheet before running. "), PLAIN("Add --validate_only to any normal run command to validate the inputs and stop before a single process is scheduled. It runs exactly the validation a real run performs, so there is no second rule set to drift out of step, and it reports every problem at once rather than stopping at the first:")]));
children.push(...codeBlock([
  "nextflow run main.nf --input samplesheet.csv --aligner star \\",
  "    --star_index /path/to/star_index --gtf /path/to/genes.gtf \\",
  "    --validate_only",
  "",
  "Samplesheet OK: 6 sample(s), 2 condition(s) [REF:3, NaCl:3]",
  "--validate_only: inputs are valid. No processes were run.",
]));
children.push(P("It checks the required columns, empty or duplicated sample ids, R1/R2 paths that resolve on disk, at least two conditions with at least two replicates each, and that every --design variable is a samplesheet column. It exits non-zero on failure, so it works as a gate in a script. This is the check worth running before submitting to a cluster or copying into a secure environment, where the round trip to discover a mistyped path is measured in hours."));
children.push(P([BOLD("Discover parameters. "), PLAIN("Run 'nextflow run main.nf --help' to print every parameter, grouped with its default. Parameters are also validated on every run from nextflow_schema.json: an unrecognised --option (a typo) aborts the run immediately instead of being silently ignored.")]));
children.push(P("Run the real pipeline with one of the bundled profiles: -profile docker, -profile singularity or -profile conda. Section 6.8 covers the cluster and offline profiles."));

// 3. Run modes
children.push(H1("3. The three run modes"));
children.push(P("main.nf has a single entry point that dispatches to one of three workflows based on the flags you pass. Only one mode runs per invocation."));
children.push(table([2400, 2200, 4760], [
  ["Flag", "Workflow", "Purpose"],
  ["--download_refs", "DOWNLOAD", "Fetch genome FASTA + GTF (and optional GMT gene sets) from Ensembl"],
  ["--build_indices", "BUILD_INDICES", "Build STAR / HISAT2 / Salmon / Kallisto indices"],
  ["(neither flag; --input given)", "RNASEQ", "The full analysis pipeline"],
]));
children.push(spacer());

// 4. Mode 1
children.push(H1("4. Mode 1 - Download references"));
children.push(P("Fetches the genome FASTA and GTF annotation for an Ensembl species, and optionally MSigDB gene sets for GSEA."));
children.push(...codeBlock([
  "nextflow run main.nf \\",
  "    --download_refs \\",
  "    --download_species homo_sapiens \\",
  "    --download_source ensembl \\",
  "    --download_release 102 \\",
  "    --download_gmt \\",
  "    --organism hsapiens \\",
  "    --outdir references/human \\",
  "    -profile docker",
]));
children.push(P([BOLD("Reproducibility. "), PLAIN("--download_release pins a specific Ensembl release (e.g. 102; a leading 'v' is accepted). The reference files are then written to a versioned subfolder under --outdir - the example above produces references/human/v102/. Omit --download_release to resolve and fetch the latest release straight into --outdir. The download_log.txt always records the resolved release, the assembly name, all three filenames, and the exact --download_release value that reproduces the set.")]));
children.push(P([BOLD("Outputs "), PLAIN("(under the versioned subfolder): the genome FASTA (.dna.primary_assembly.fa.gz, or .dna.toplevel.fa.gz for species that publish no primary assembly), the annotation (.gtf.gz), the cDNA transcriptome (.cdna.all.fa.gz, which is what --transcript_fasta expects), a human-readable download_log.txt, and a machine-readable reference_metadata.json. With --download_gmt, a gmt/ folder of Hallmark, C2 (KEGG/Reactome) and C5 (GO) gene sets is written under --outdir.")]));
children.push(P([BOLD("reference_metadata.json "), PLAIN("records the source, the requested and resolved Ensembl release, the assembly, the annotation version, and each file's URL, byte count and SHA-256. The download is the only moment some of this can be known: an Ensembl GTF's header carries the assembly and the genebuild date but not the release, and the trailing number in the filename is an annotation version, not the release. Keep the file with the references. A later run reads it and reports exactly which reference set it used, in the analysis report's Run overview; without it the report can only say the annotation was user-supplied and the release not recorded.")]));
children.push(note("Which GTF? Ensembl publishes several annotations per species (abinitio, chr, chr_patch_hapl_scaff, and the canonical one). Only the canonical GTF describes the primary-assembly genome; the others add patch scaffolds and alternative haplotypes that have no matching sequence. The pipeline selects the GTF and the transcriptome by the assembly named in the genome FASTA, and fails loudly rather than guessing. Reference sets downloaded with rnaseq-flow before v1.2.0 used the patch/haplotype GTF and should be re-downloaded."));
children.push(note("Only the cDNA transcriptome is fetched. If your library is rRNA-depleted rather than poly-A selected, also index Ensembl's ncrna.fa.gz for that species, or lncRNAs go unquantified."));

// 5. Mode 2
children.push(H1("5. Mode 2 - Build indices"));
children.push(P("Builds the index for one aligner, or all four at once with --aligner all. FASTA/GTF inputs may be gzipped or uncompressed."));
children.push(...codeBlock([
  "nextflow run main.nf --build_indices --aligner star \\",
  "    --genome_fasta references/human/genome.fa.gz \\",
  "    --gtf         references/human/annotation.gtf.gz \\",
  "    --outdir indices/human -profile docker",
]));
children.push(table([1700, 3500, 4160], [
  ["Aligner", "Requires", "Produces"],
  ["star", "--genome_fasta, --gtf", "star_index/"],
  ["hisat2", "--genome_fasta (--gtf optional)", "hisat2_index/"],
  ["salmon", "--transcript_fasta, --genome_fasta", "salmon_index/"],
  ["kallisto", "--transcript_fasta", "kallisto_index"],
  ["all", "all of the above", "all four indices"],
]));
children.push(spacer());

// 6. Mode 3
children.push(H1("6. Mode 3 - Running the analysis"));
children.push(H2("6.1 The samplesheet"));
children.push(P("--input takes a CSV file with exactly these columns:"));
children.push(...codeBlock([
  "sample,R1,R2,condition",
  "ctrl_1,/data/ctrl_1_R1.fastq.gz,/data/ctrl_1_R2.fastq.gz,REF",
  "ctrl_2,/data/ctrl_2_R1.fastq.gz,/data/ctrl_2_R2.fastq.gz,REF",
  "treat_1,/data/treat_1_R1.fastq.gz,/data/treat_1_R2.fastq.gz,treatment",
  "treat_2,/data/treat_2_R1.fastq.gz,/data/treat_2_R2.fastq.gz,treatment",
]));
children.push(table([1500, 7860], [
  ["Column", "Description"],
  ["sample", "Unique sample identifier; used to name all outputs"],
  ["R1", "Path to the R1 (or single-end) FASTQ file"],
  ["R2", "Path to the R2 FASTQ file; leave empty for single-end data"],
  ["condition", "Experimental group; drives the differential-expression design"],
  ["batch (optional)", "Batch / covariate label; if present, the DESeq2/edgeR model becomes ~ batch + condition automatically"],
]));
children.push(spacer());
children.push(note("The baseline. One condition is the denominator of every contrast, so it decides which way every result points. It defaults to a condition literally named REF; if your control group is called something else, name it with --reference_level (section 6.7). If you name nothing and no group is called REF, conditions are ordered alphabetically, the direction is arbitrary, and each tool says so in the log."));
children.push(P("Single-end versus paired-end is detected automatically from whether R2 is present."));
children.push(note("Validation. The samplesheet is checked before any work starts; the run aborts immediately, listing every problem found, if a required column is missing, a sample id is empty or duplicated, an R1/R2 FASTQ path does not exist, or there are fewer than 2 conditions or fewer than 2 replicates in any condition. DESeq2 and edgeR need at least 2 conditions and 2 replicates per condition. When --stop_at preQC/postQC skips differential expression, the condition/replicate rules are reported as warnings instead of errors."));
children.push(note("Batch effects & covariates. Extra samplesheet columns are kept and may be used as model covariates. A batch column is auto-detected and turns the gene-level DESeq2/edgeR model into ~ batch + condition; for other confounders, add the column(s) and pass an explicit formula with --design (for example --design \"~ sex + batch + condition\"). condition must always be included, as it is the term being contrasted."));

children.push(H2("6.2 Worked scenarios"));
children.push(P([BOLD("Scenario A - comprehensive STAR run "), PLAIN("(fusions, splicing, DE and enrichment):")]));
children.push(...codeBlock([
  "nextflow run main.nf \\",
  "    --input samplesheet.csv \\",
  "    --aligner star \\",
  "    --star_index indices/human/star_index \\",
  "    --gtf references/human/annotation.gtf.gz \\",
  "    --strandedness reverse \\",
  "    --ctat_lib /refs/CTAT_lib/ctat_genome_lib_build_dir \\",
  "    --read_length 150 \\",
  "    --diffsplice \\",
  "    --gmt references/human/gmt/c2_kegg.gmt \\",
  "    --organism hsapiens \\",
  "    --outdir results -profile docker",
]));
children.push(P([BOLD("Scenario B - Salmon transcript-level analysis (isoform switching + DTU + diffSplice):")]));
children.push(...codeBlock([
  "nextflow run main.nf \\",
  "    --input samplesheet.csv \\",
  "    --aligner salmon \\",
  "    --salmon_index indices/human/salmon_index \\",
  "    --gtf references/human/annotation.gtf.gz \\",
  "    --transcript_fasta references/human/transcripts.cdna.all.fa.gz \\",
  "    --isoform_switch \\",
  "    --dtu \\",
  "    --diffsplice \\",
  "    --outdir results -profile docker",
]));
children.push(P([BOLD("Scenario C - standard HISAT2 run:")]));
children.push(...codeBlock([
  "nextflow run main.nf \\",
  "    --input samplesheet.csv \\",
  "    --aligner hisat2 \\",
  "    --hisat2_index indices/human/hisat2_index \\",
  "    --gtf references/human/annotation.gtf.gz \\",
  "    --strandedness reverse \\",
  "    --outdir results -profile docker",
]));
children.push(note("Differential expression runs with every aligner. STAR/HISAT2 feed DESeq2/edgeR from the featureCounts gene matrix; Salmon/Kallisto feed them via tximport, which summarises transcript-level quantification to gene level (it needs --gtf for the transcript-to-gene map). Salmon additionally supports isoform-switch analysis. The --dtu flag adds a DEXSeq differential transcript usage test on the Salmon/Kallisto route, flagging genes whose isoform proportions shift between conditions; it is opt-in because DEXSeq is compute-heavy. The --diffsplice flag adds an edgeR diffSpliceDGE test: exon-level usage for STAR/HISAT2 and transcript-level usage for Salmon/Kallisto, each against the gene-level fold change (it also needs --gtf)."));

children.push(H2("6.3 Strandedness"));
children.push(P("--strandedness defaults to 'auto'. For the genome aligners, RSeQC infer_experiment measures the strandedness of every sample and the verdict is fed straight into that sample's featureCounts run - you do not need to know the library type in advance; each verdict is also written to results/rseqc/<sample>.strandedness.txt. Set --strandedness explicitly (unstranded, forward, or reverse) only to override the inference; a wrong setting roughly halves your gene counts. Salmon detects library type itself via --libType A, so it needs no strandedness setting. Kallisto produces no BAM for RSeQC to inspect and cannot auto-detect: with auto it runs library-type-agnostic, so for a stranded kallisto library pass --strandedness forward or reverse explicitly - the value maps to kallisto's --fr-stranded / --rf-stranded flag."));

children.push(H2("6.4 UMI handling and rRNA removal (--umi, --remove_rrna)"));
children.push(P("Two optional steps between read QC and alignment, both off by default, because both cost run time and neither is right for every library."));
children.push(P([BOLD("--umi: deduplicate on the unique molecular identifier. "), PLAIN("A UMI is a random barcode ligated to each molecule before amplification, so two reads at the same position with the same UMI came from one original molecule and two with different UMIs did not. Without one, PCR duplicates cannot be told apart from genuinely abundant transcripts, which is why the usual advice for bulk RNA-seq is to leave duplicates alone. A UMI turns that guess into a measurement. It runs as two steps around the aligner: umi_tools extract moves the UMI out of the read sequence and into the read name before fastp, because the UMI sits at the start of the read and quality trimming would otherwise take part of it; after alignment and indexing, umi_tools dedup collapses reads that share a position and a UMI and writes results/umitools/<sample>.dedup.bam.")]));
children.push(...codeBlock([
  "nextflow run main.nf \\",
  "    --input samplesheet.csv \\",
  "    --aligner star \\",
  "    --star_index indices/human/star_index \\",
  "    --gtf references/human/annotation.gtf \\",
  "    --umi --umitools_bc_pattern NNNNNNNN \\",
  "    -profile docker",
]));
children.push(P("--umitools_bc_pattern is required and describes read 1: N is a UMI base, X a base to keep, C a cell barcode. NNNNNNNN is an 8 bp UMI at the very start of the read, which covers most bulk kits. --umitools_bc_pattern2 does the same for read 2, for the chemistries that carry a UMI on both mates. --umi_dedup_method takes any of umi_tools' five methods and defaults to directional, which builds a network of UMIs within one edit distance and keeps the most abundant node, tolerating sequencing error in the UMI itself."));
children.push(note("Get the pattern from the kit's datasheet, then check it. This is the one setting here that can be wrong without anything failing: umi_tools collapses reads on whatever bases it was told to take, and no later step can tell a correct pattern from an incorrect one. The run records what it used in pipeline_info/run_manifest.json under analysis.read_processing, and the Quarto report shows it in the run overview, so the value stays checkable after the fact."));
children.push(note("Deduplication needs a coordinate-sorted BAM, so it runs on --aligner star and hisat2 only. A --umi run on Salmon or Kallisto still extracts the UMI, and then nothing uses it: the quantification counts PCR duplicates exactly as it would without the flag. The run says so on the console, in the report, and in the manifest as dedup_applied: false. If your library has UMIs and you want them used, pick a genome aligner."));
children.push(P("With --umi the deduplicated BAM is what everything downstream reads: RSeQC, the coverage tracks, rMATS and featureCounts all take results/umitools/<sample>.dedup.bam rather than the aligner's own BAM, which stays in results/star/ or results/hisat2/ for comparison. umi_tools dedup is single-threaded and its memory scales with the number of reads at the busiest position rather than with the file size, so a deep library over a small transcriptome is the expensive case."));
children.push(P([BOLD("--remove_rrna: filter rRNA out before alignment. "), PLAIN("Worth doing when the library was made without poly(A) selection. Total-RNA and rRNA-depletion kits leave anywhere from a few percent to tens of percent rRNA behind, and those reads consume sequencing depth and inflate the TPM denominator. A poly(A) library is usually under 1% rRNA, where SortMeRNA costs more run time than it returns.")]));
children.push(...codeBlock([
  "nextflow run main.nf \\",
  "    --input samplesheet.csv \\",
  "    --aligner star \\",
  "    --star_index indices/human/star_index \\",
  "    --gtf references/human/annotation.gtf \\",
  "    --remove_rrna \\",
  "    --rrna_fasta references/rrna/smr_v4.3_default_db.fasta \\",
  "    -profile docker",
]));
children.push(P("--rrna_fasta is required. The usual choice is the default database SortMeRNA ships with, data/rRNA_databases/smr_v4.3_default_db.fasta in its release tarball, which covers the SILVA bacterial, archaeal and eukaryotic SSU and LSU sets plus the Rfam 5S and 5.8S families, in about 15 MB. A quoted glob such as 'references/rrna/*.fasta' works too, and SortMeRNA gets one --ref per file. Do not point this at a genome: SortMeRNA builds an index into the task directory for every sample, which is seconds for the default database and hours for a genome. Only the non-rRNA reads go to the aligner, so the percentage in results/sortmerna/<sample>.sortmerna.log is the share of the library the rest of the results never see."));

children.push(H2("6.5 Staging with --stop_at"));
children.push(table([1700, 7660], [
  ["Value", "Pipeline stops after"],
  ["preQC", "FastQC and fastp trimming, plus UMI extraction and rRNA filtering when asked for"],
  ["postQC", "Alignment, BAM indexing, UMI deduplication, RSeQC, BigWig tracks, dupRadar"],
  ["DE", "featureCounts, DESeq2, edgeR"],
  ["GSEA (or unset)", "Everything, including enrichment, fusions and splicing"],
]));
children.push(spacer());
children.push(note("postQC is the checkpoint worth using on a cohort you have not seen before. It runs everything that says whether the libraries are usable, dupRadar included, and stops before rMATS, DESeq2, edgeR, the transcript-usage tests and enrichment. Read multiqc/ and dupradar/, then rerun the same command without --stop_at and with -resume: Nextflow serves the alignments from its cache, so nothing is realigned. Dropping a bad library here costs one QC run rather than a whole analysis."));

children.push(H2("6.6 Starting from a count matrix (--counts)"));
children.push(P("If you already have a gene count matrix - from a previous run, a collaborator, or a public dataset such as a GEO supplementary file - pass it with --counts to skip read QC, alignment and quantification and enter directly at differential expression. DESeq2, edgeR, GSEA, gProfiler and the analysis report all run as normal."));
// codeBlock() returns an array of paragraphs and must be spread. Pushed as one
// element, the docx serialiser writes it as a literal <0/> tag: invalid XML,
// so Word refuses the file, and the example itself vanishes from the document.
children.push(...codeBlock([
  "nextflow run main.nf \\",
  "    --input samplesheet.csv \\",
  "    --counts counts.tsv \\",
  "    --gtf references/human/annotation.gtf \\",
  "    -profile docker",
]));
children.push(P("--input is still required: the samplesheet supplies condition (and any batch / --design covariates), but with --counts the R1/R2 columns are optional and ignored, so a minimal samplesheet is just the sample and condition columns. --gtf is required: results are annotated with gene symbols and biotypes rather than bare gene IDs, and the run reports the fraction of matrix genes it could annotate, aborting if that fraction is implausibly low (a sign the matrix and the GTF are different genome builds)."));
children.push(P("Two matrix layouts are accepted and auto-detected: a featureCounts wide table (the Geneid, Chr, Start, End, Strand and Length annotation columns are dropped and the rest are samples) or a plain matrix (first column gene IDs, every other column a sample; tab- or comma-delimited). Every samplesheet sample must map to exactly one column - matched by name or path token, so a numeric id like 100 will not accidentally match 1100 - and columns are reordered to the samplesheet, so their order in the matrix does not matter."));
children.push(P("Reading tolerates common GEO quirks: the matrix may be gzipped (.tsv.gz / .csv.gz) and is read directly; the delimiter is auto-detected; a gene-ID column with no header (a leading tab or comma before the sample names) is handled correctly; and extra annotation columns such as a gene-symbol or length column are ignored as long as every samplesheet sample still maps to a column."));
children.push(note("Three kinds of input are rejected up front, each with a clear message. (1) Normalised values - TPM, FPKM/RPKM, or DESeq2-/CPM-normalised matrices: DESeq2 and edgeR need raw integer counts, so any non-integer matrix is rejected; obtain the raw counts instead. (2) Salmon/Kallisto estimated counts as a flat matrix: also non-integer, and they lose the transcript-length offsets that length-aware DE needs - re-run those datasets through the pseudo-aligner (--aligner salmon or kallisto), which imports them correctly via tximport. (3) Matrices keyed by Entrez or RefSeq IDs (e.g. 7157, NM_000546): a GTF is keyed by Ensembl/GENCODE gene IDs and symbols, so these cannot be annotated and fail the annotation-match check - map the IDs to Ensembl gene IDs or symbols first. Splicing, DTU, isoform-switch and fusion analyses also need reads or BAMs and cannot run from a count matrix."));
children.push(spacer());

children.push(H2("6.7 Which condition results are measured against (--reference_level)"));
children.push(P("One condition is the baseline: the denominator of every contrast. It decides which way results point, so it is worth being deliberate about. It defaults to a condition literally named REF. If your control group is called something else, name it:"));
children.push(...codeBlock([
  "nextflow run main.nf --input samplesheet.csv --aligner star \\",
  "    --star_index /path/to/star_index --gtf /path/to/genes.gtf \\",
  "    --reference_level Untreated \\",
  "    --outdir results -profile docker",
]));
children.push(P("With --reference_level Untreated and a Treated group, every result is named Treated_vs_Untreated, and a positive value means:"));
children.push(table([4200, 5160], [
  ["Result", "Positive value means"],
  ["log2FoldChange (DESeq2), logFC (edgeR)", "Higher expression in Treated"],
  ["IncLevelDifference (rMATS)", "Higher inclusion in Treated"],
]));
children.push(spacer());
children.push(P("The setting reaches DESeq2, edgeR, rMATS, DEXSeq and edgeR diffSplice, so every contrast in the run is oriented the same way. It is recorded in pipeline_info/run_manifest.json and shown as Baseline in the analysis report's Run overview, so a reader of the report alone can tell what the numbers are relative to."));
children.push(note("A level you name must exist in the samplesheet. The run stops at launch if it does not, listing the conditions that were found. A mistyped baseline would otherwise produce a complete, plausible set of results oriented against the wrong condition, with nothing to say so."));

children.push(H2("6.8 Profiles, clusters and running offline"));
children.push(table([2200, 7160], [
  ["Profile", "Effect"],
  ["-profile docker", "Run every process in its Docker container"],
  ["-profile singularity", "Use Singularity/Apptainer (HPC-friendly)"],
  ["-profile conda", "Create per-process Conda environments"],
  ["-profile sge", "Submit to an SGE cluster, with Singularity"],
  ["-profile tre", "Air-gapped running: disables Wave and pins every image to the offline bundle (below)"],
]));
children.push(spacer());
children.push(P("Add -resume to continue from cached results after an interruption or a parameter change. Profiles combine with a comma, so -profile tre,sge is the offline profile on a cluster."));
children.push(P([BOLD("Running without internet access. "), PLAIN("Trusted Research Environments, secure enclaves and air-gapped HPC block outbound network access, and the pipeline will not run there as configured: Wave provisions several containers on the fly by contacting an external service at run time. It has to be switched off and every image supplied locally. A prepared bundle, with a tre.config profile and a README, is published on Zenodo at https://doi.org/10.5281/zenodo.21880328, a concept DOI that resolves to the most recent bundle. The v1.10.0 bundle holds 31 Singularity images. Four of them are new: dupRadar, Picard, SortMeRNA and UMI-tools. With the v1.8.0 bundle, which holds the other 27, pass --skip_dupradar on --aligner star and hisat2, and leave --umi and --remove_rrna off. Download it outside the TRE, verify it with sha256sum -c against the published checksum, transfer it in, then:")]));
children.push(...codeBlock([
  "tar -xf rnaseq-flow-1.10.0-singularity.tar",
  "export NXF_SINGULARITY_CACHEDIR=$PWD/singularity-1.10.0",
  "",
  "nextflow run main.nf -c $NXF_SINGULARITY_CACHEDIR/tre.config \\",
  "    -profile tre,sge \\",
  "    --input samplesheet.csv --aligner star \\",
  "    --star_index /path/to/star_index --gtf /path/to/genes.gtf \\",
  "    --outdir results",
]));
children.push(P("The tre profile disables Wave and pins the eight Conda-declared processes (DESeq2, edgeR/tximport, DEXSeq, IsoformSwitchAnalyzeR, GSEA, gProfiler, --download_gmt and the Quarto report) to the images in the bundle. It only works with the bundle: those eight images resolve nowhere online."));
children.push(note("The bundle is pinned to a release. The v1.8.0 one is complete for v1.8.0, v1.9.0 and v1.9.1, and covers v1.10.0 apart from the four images named above; each bundle's README.txt records the exact commit it was built from if you need to check. Bundles before v1.8.0 do not work with this release: 1.8.0 derives the transcriptome from the GTF and added gffread, and 1.7.0 before it moved every Bioconductor package to release 3.22, so both the container references and the Conda specs have changed twice. A mismatch surfaces as a process failing to find its image, not as a version error. The bundle also carries the nf-prov plugin: copy it into ~/.nextflow/plugins and set NXF_OFFLINE=true, or the run fails with no network to fetch it. The bundle carries software, not data: run --download_refs and --download_gmt outside the TRE and transfer the reference directory in alongside it, keeping reference_metadata.json with the files. Do not use -profile conda in a TRE; it resolves environments at run time and needs reachable channels."));

// 7. Parameter reference
children.push(H1("7. Parameter reference"));
children.push(P([PLAIN("Every parameter is declared in nextflow_schema.json. Run "), BOLD("nextflow run main.nf --help"), PLAIN(" to print the full list, grouped with defaults. The schema also powers parameter typo-detection (an unrecognised --option aborts the run) and is read by nf-core tooling.")]));
children.push(H2("Input / output"));
children.push(table([2200, 1100, 6060], [
  ["Parameter", "Default", "Description"],
  ["--input", "-", "Path to the CSV samplesheet (RNASEQ mode)"],
  ["--counts", "-", "Pre-computed gene count matrix; enters at differential expression, skipping QC/alignment. Requires --input and --gtf"],
  ["--outdir", "results", "Output directory"],
  ["--publish_dir_mode", "copy", "How results are published: copy, symlink or link"],
  ["--stop_at", "-", "Stop after a stage: preQC, postQC, DE, GSEA"],
  ["--validate_only", "false", "Validate the samplesheet and inputs, then exit before any process runs (section 2)"],
]));
children.push(spacer());
children.push(H2("Alignment & references"));
children.push(table([2200, 1100, 6060], [
  ["Parameter", "Default", "Description"],
  ["--aligner", "star", "star, hisat2, salmon or kallisto"],
  ["--strandedness", "auto", "auto (RSeQC infers it for STAR/HISAT2), unstranded, forward or reverse; forward/reverse also set kallisto --fr/--rf-stranded"],
  ["--gtf", "-", "Gene annotation GTF (may be gzipped)"],
  ["--star_index", "-", "STAR index directory"],
  ["--hisat2_index", "-", "HISAT2 index directory"],
  ["--salmon_index", "-", "Salmon index directory"],
  ["--kallisto_index", "-", "Kallisto index file"],
  ["--transcript_fasta", "-", "Transcript FASTA (isoform switching / pseudo-aligner build)"],
]));
children.push(spacer());
children.push(H2("Read processing"));
children.push(P("Both off by default; section 6.4 has the detail."));
children.push(table([2200, 1100, 6060], [
  ["Parameter", "Default", "Description"],
  ["--umi", "false", "Extract the UMI into the read name before trimming, then deduplicate the aligned BAM on it. Deduplication needs a BAM, so it happens on star/hisat2 only"],
  ["--umitools_bc_pattern", "-", "UMI layout for read 1: N a UMI base, X a base to keep, C a cell barcode. An 8 bp UMI at the start is NNNNNNNN. Required with --umi"],
  ["--umitools_bc_pattern2", "-", "UMI layout for read 2, for chemistries that carry one there too"],
  ["--umi_dedup_method", "directional", "unique, percentile, cluster, adjacency or directional"],
  ["--remove_rrna", "false", "Filter rRNA out with SortMeRNA after trimming and before alignment"],
  ["--rrna_fasta", "-", "rRNA reference FASTA, or a quoted glob over several. Required with --remove_rrna"],
]));
children.push(spacer());
children.push(H2("Quality control"));
children.push(table([2200, 1100, 6060], [
  ["Parameter", "Default", "Description"],
  ["--skip_dupradar", "false", "Skip Picard MarkDuplicates and dupRadar, which otherwise run on star/hisat2 with a --gtf. Neither removes reads: duplicates are marked so dupRadar can measure them against expression. Pass the flag on its own, never --skip_dupradar false"],
]));
children.push(spacer());
children.push(H2("Analysis options"));
children.push(table([2200, 1100, 6060], [
  ["Parameter", "Default", "Description"],
  ["--read_length", "100", "Read length passed to rMATS"],
  ["--ctat_lib", "-", "CTAT genome library directory; enables STAR-Fusion"],
  ["--isoform_switch", "false", "Enable IsoformSwitchAnalyzeR (needs --aligner salmon)"],
  ["--dtu", "false", "Enable DEXSeq differential transcript usage (--aligner salmon or kallisto)"],
  ["--diffsplice", "false", "Enable edgeR diffSpliceDGE differential splicing (exon level: STAR/HISAT2; transcript level: Salmon/Kallisto)"],
  ["--design", "auto", "DESeq2/edgeR model formula, e.g. ~ batch + condition (default: ~ batch + condition if the samplesheet has a batch column, else ~ condition)"],
  ["--reference_level", "REF", "The baseline condition, the denominator of every contrast in DESeq2, edgeR, rMATS, DEXSeq and diffSplice (section 6.7). Must exist in the samplesheet"],
  ["--gmt", "-", "GMT gene-set file; enables GSEA"],
  ["--organism", "hsapiens", "Organism ID for gProfiler / GMT download"],
]));
children.push(spacer());
children.push(H2("Resources"));
children.push(table([2200, 1100, 6060], [
  ["Parameter", "Default", "Description"],
  ["--max_cpus", "16", "Per-process CPU ceiling"],
  ["--max_memory", "128.GB", "Per-process memory ceiling"],
  ["--max_time", "240.h", "Per-process wall-time ceiling"],
]));
children.push(spacer());
children.push(P("Per-process CPU/memory/time defaults live in conf/base.config and are automatically capped by the --max_* values. A failed task is retried once with doubled memory and time."));

// 8. Outputs
children.push(new Paragraph({ children: [new PageBreak()] }));
children.push(H1("8. Interpreting the outputs"));
children.push(P("All paths below are relative to --outdir (default results/). Which directories appear depends on the aligner and options chosen. A good reading order: start with the MultiQC report, confirm alignment rates and strandedness, check the PCA plot, then move to the differential-expression tables and downstream analyses."));

children.push(H2("8.1 Read QC - fastqc/, fastp/, and with --umi or --remove_rrna, umitools/ and sortmerna/"));
children.push(P("fastqc/ holds a *_fastqc.html report per sample - check per-base quality, adapter content and duplication. fastp/ holds the trimmed FASTQ files plus *.fastp.html / .json trimming reports. A large drop in read count means aggressive filtering. All of these metrics are also aggregated in the MultiQC report, which is usually easier for cross-sample comparison."));
children.push(P("umitools/ appears with --umi. *.umi_extract.log gives reads in, reads out and reads dropped for a UMI that failed the pattern; *.dedup.log gives the duplicate rate; and *.dedup.bam with its .bai beside it is the BAM that RSeQC, the coverage tracks, rMATS and featureCounts all read. On a Salmon or Kallisto run you get the extraction log and nothing else, because deduplication needs a BAM neither produces."));
children.push(P("sortmerna/ appears with --remove_rrna. *.sortmerna.log gives the percentage of each library that matched the rRNA reference and so never reached the aligner: under 1 percent is usual for a poly(A) library, a few percent for a successful depletion kit, and 20 percent upward for total RNA with no depletion."));
children.push(P("Neither step publishes its FASTQ files. fastp/ already holds a full set of trimmed reads, and a second and third copy of every read file would roughly triple a run's FASTQ storage for intermediates that are reproducible from it plus the pattern or the rRNA reference, both recorded in run_manifest.json under analysis.read_processing."));

children.push(H2("8.2 Alignment - star/ or hisat2/"));
children.push(P("Contains coordinate-sorted BAM files, their .bai indices, and an alignment log per sample (STAR Log.final.out or the HISAT2 summary). The key metric is the uniquely-mapped read percentage:"));
children.push(table([3000, 6360], [
  ["Uniquely mapped %", "Interpretation"],
  ["Above 85%", "Excellent"],
  ["70-85%", "Acceptable"],
  ["Below 70%", "Investigate - contamination, wrong genome, or poor read quality"],
]));
children.push(spacer());
children.push(P([BOLD("Duplication, in dupradar/. "), PLAIN("Produced on this route by default when --gtf is given, and absent with --skip_dupradar or on a pseudo-aligner, which makes no BAM to measure. A single duplication percentage cannot tell a deeply sequenced library from a failed prep, because a highly expressed gene produces reads at the same coordinates honestly. dupRadar plots each gene's duplication rate against its expression: duplication at the right of that plot is expected, duplication at the left is the PCR artefact signature. The fitted low-expression value is the intercept, written to *_dup_intercept.csv and shown in the MultiQC general statistics table as dupInt. It is the odds of a read being a duplicate at 1 read per kilobase, not a percentage: 0.05 is a rate of about 5%, and 1 is a rate of one half. The folder also holds the three figures as PNG and SVG, Picard's per-sample metrics, and a reproduce/ subfolder (section 8.16).")]));
children.push(P("Nothing here removes a read. Picard sets the duplicate flag only so dupRadar can count it, the marked BAM is read by dupRadar and nothing else, and featureCounts, rMATS, RSeQC and the coverage tracks all use the aligner's own alignments. Parekh et al. (2016) found that removing duplicates computationally can worsen the power and false discovery rate of differential expression, because most positional duplicates in RNA-seq are not PCR artefacts. dupRadar sets no cutoff, so compare samples of similar depth within a run and treat an outlier as a library to drop or re-prep. Deep sequencing does not explain a high intercept: it raises the overall duplication rate, not this value. The console prints the range and names the highest sample at the end of every run that computed it."));
children.push(spacer());

children.push(H2("8.3 Transcript quantification - salmon/ or kallisto/"));
children.push(P("One sub-directory per sample. Salmon writes quant.sf; Kallisto writes abundance.tsv. Both report a TPM column (Transcripts Per Million - a normalised abundance comparable across samples) and an estimated read-count column (NumReads / est_counts). The pipeline's tximport step summarises these counts to gene level and feeds them straight into DESeq2/edgeR (see section 8.6)."));

children.push(H2("8.4 Alignment QC - rseqc/"));
children.push(table([3000, 6360], [
  ["File", "What it tells you"],
  ["*.infer_experiment.txt", "Library strandedness, measured empirically"],
  ["*.strandedness.txt", "One-word verdict (forward/reverse/unstranded) derived from the above"],
  ["*.read_distribution.txt", "Fraction of reads in CDS / UTR / intron / intergenic regions"],
  ["*.geneBodyCoverage.txt + .pdf", "5'-3' coverage evenness (flat is good; 3' skew = degradation)"],
]));
children.push(spacer());
children.push(P("With --strandedness auto (the default) this inference is fed straight into featureCounts: each sample's verdict in strandedness.txt sets that sample's featureCounts -s flag, so the correct strand setting is used automatically. Setting --strandedness explicitly overrides it; check any explicit value against strandedness.txt, since a wrong strand setting roughly halves your gene counts."));

children.push(H2("8.5 Coverage tracks - bam_to_bigwig/"));
children.push(P("CPM-normalised .bw coverage files. Load them into IGV or the UCSC Genome Browser to inspect coverage at specific loci; CPM normalisation makes tracks comparable across samples of different sequencing depth."));

children.push(H2("8.6 Gene counts - featurecounts/ and tximport/"));
children.push(P("Gene-level counts are the input to DESeq2 and edgeR. With STAR/HISAT2 they come from featureCounts: a per-sample table (Geneid plus a raw read-count column) and a .summary file breaking down assigned versus unassigned reads. With Salmon/Kallisto they come from tximport, which summarises transcript quantification to gene level - tximport_gene_counts.csv is the gene-by-sample matrix and txi.rds is the full object (counts, abundances and transcript lengths) that DESeq2/edgeR import with proper length-aware normalisation. Either way the counts are not library-size normalised and should not be compared directly between samples. When --diffsplice is set on a genome aligner, a parallel exon-level run (featureCounts -f) writes per-exon tables to featurecounts_exon/."));

children.push(H2("8.7 Differential expression - deseq2_output/"));
children.push(P("One results CSV per pairwise contrast, named deseq2_results_<A>_vs_<B>.csv, where B is the baseline (section 6.7) and the fold change is A relative to B. Each table is annotated with gene_name and gene_biotype columns parsed from the GTF."));
children.push(table([2300, 7060], [
  ["Column", "Meaning"],
  ["gene_id", "The stable gene identifier from the GTF. Symbols are neither unique nor stable across annotation releases, so this is the column to join on"],
  ["gene_name", "Gene symbol, parsed from the GTF"],
  ["gene_biotype", "Gene biotype (e.g. protein_coding, lncRNA)"],
  ["baseMean", "Mean normalised count across all samples"],
  ["log2FoldChange", "Effect size - log2(A / B), apeglm-shrunken"],
  ["log2FoldChange_MLE", "The unshrunken maximum-likelihood fold change, kept beside the shrunken one so the size of the shrinkage can be seen rather than inferred"],
  ["lfcSE", "Posterior SD of the shrunken log2 fold change (apeglm)"],
  ["stat", "Wald test statistic (from the unshrunken fit)"],
  ["pvalue", "Raw p-value"],
  ["padj", "Benjamini-Hochberg adjusted p-value (FDR) - use this for significance"],
]));
children.push(spacer());
children.push(P("The log2FoldChange is shrunk with the apeglm estimator (DESeq2 lfcShrink): low-count, high-variance genes are pulled toward zero, giving more reliable effect sizes and cleaner MA / volcano plots. Shrinkage changes only the effect-size estimate - stat, pvalue and padj come from the unshrunken Wald test, so significance calling is unaffected."));
children.push(P("A common significance threshold is padj < 0.05 with |log2FoldChange| > 1 (a 2-fold change). A padj of NA is normal - DESeq2 assigns it to genes filtered for low counts or flagged as outliers."));
children.push(P("Every figure is written twice, as a 300 dpi PNG and as an SVG: the vector copy for publication and figure assembly, the raster for slides and email. The folder holds pca_plot (sample clustering - replicates should group together), maplot_<A>_vs_<B> and volcano_<A>_vs_<B> per contrast, heatmap_top_var (the 20 most variable genes), and shrinkage_ma_<A>_vs_<B>, which shows the same contrast before and after apeglm so you can see how far shrinkage moved the fold changes rather than take it on faith. The volcano colours genes that pass padj < 0.05 and |log2FC| > 1. Every one of these can be redrawn and adapted from the reproduce/ subfolder (section 8.16)."));

children.push(H2("8.8 Differential expression - edger_output/"));
children.push(P("edgeR runs alongside DESeq2 as an independent cross-check, on the same gene counts. Results CSVs (edger_results_<A>_vs_<B>.csv) carry gene_id, gene_name and gene_biotype columns and use logFC, logCPM, the F statistic, PValue and FDR (the adjusted p-value). Genes called significant by both DESeq2 and edgeR are the most robust hits, and the analysis report tabulates that overlap per contrast. The folder also has an MDS plot and per-contrast smear and volcano plots as PNG and SVG (the volcano colouring genes with FDR < 0.05 and |logFC| > 1), plus a reproduce/ subfolder (section 8.16)."));

children.push(H2("8.9 Functional enrichment - gsea_output/ and gprofiler_output/"));
children.push(P("GSEA (fgsea) runs on the whole ranked DESeq2 gene list. gsea_stats_<contrast>.csv reports pathway, pval/padj, ES, NES (normalised enrichment score - its sign gives direction) and size, and gsea_ranks_<contrast>.csv is the ranked list it was run on. A positive NES means the pathway is up in condition A. Two figures per contrast, as PNG and SVG: gsea_plot (the enrichment table plot) and gsea_dotplot (the most significant gene sets by NES and padj)."));
children.push(P("gProfiler tests the thresholded significant gene lists for enriched GO terms and pathways, separately for up- and down-regulated genes (gprofiler_UP/DOWN_<contrast>.csv plus gostplot images). GSEA uses the whole ranked list and gProfiler a thresholded list - agreement between them strengthens a conclusion. Both folders carry a reproduce/ subfolder (section 8.16); GSEA's is the one that most needs it, since plotGseaTable requires gene-set membership from the GMT, a pipeline input that is never published with the results."));

children.push(H2("8.10 Alternative splicing - rmats_output/"));
children.push(P("One sub-directory per condition pair, named <condition>_vs_REF to match the differential-expression tables, with the baseline (section 6.7) as the second name. rMATS reports five event types: SE (skipped exon), MXE (mutually exclusive exons), A3SS / A5SS (alternative 3' / 5' splice sites) and RI (retained intron). For each there is a JC file (junction counts only) and a JCEC file (junction plus exon-body counts). The key columns are IncLevelDifference (the change in inclusion level, PSI) and FDR. A common cutoff is FDR < 0.05 with |IncLevelDifference| > 0.1."));
children.push(P([BOLD("Reading the sign. "), PLAIN("IncLevelDifference is PSI in the first-named condition minus PSI in the second. In NaCl_vs_REF it is PSI(NaCl) minus PSI(REF), so a positive value means higher inclusion in NaCl: the same direction a positive log2FoldChange means in deseq2_results_NaCl_vs_REF.csv. PSI is a proportion, so the difference is bounded at plus or minus 1, and a value of 0.2 means twenty percentage points of the transcript pool shifted. It is not a fold change and should not be compared to one.")]));
children.push(note("Changed in 1.6.0. Directories were previously named REF_vs_<condition> and IncLevelDifference carried the opposite sign, so a positive value meant higher inclusion in REF. Splicing results produced before 1.6.0 point the other way, and the files give no indication of which convention they follow beyond the directory name. Do not compare results across that boundary without checking."));
children.push(note("summary.txt uses different criteria. rMATS builds it with an |IncLevelDifference| cutoff of 0, so its SignificantEvents columns count every FDR-significant event regardless of effect size. Those numbers will be larger, often much larger, than the cutoff above produces. Recompute from the MATS.JC.txt files rather than quoting summary.txt; the analysis report's splicing section does exactly that."));

children.push(H2("8.11 Gene fusions - star_fusion/"));
children.push(P("Per-sample fusion_predictions.tsv (full) and .abridged.tsv (summary). Each row is a candidate fusion (GENE1--GENE2) with JunctionReadCount and SpanningFragCount support, breakpoint coordinates, large-anchor support and an FFPM normalised support value. Higher read support plus YES large-anchor support indicates a more confident call; always validate candidates against known biology."));

children.push(H2("8.12 Isoform switching - isoform_switch_output/"));
children.push(P("isoform_switches.csv lists the top 50 genes whose dominant transcript isoform changes between conditions even when total gene expression does not - biologically important and invisible to gene-level DE. Columns are gene_ref, gene_id, gene_name, condition_1, condition_2, gene_switch_q_value and Rank. switchList_analyzed.rds holds the whole switchAnalyzeRlist, for consequence prediction, ORF analysis or plotting other genes."));
children.push(P("Figures go in one subdirectory per condition pair, named <condition>_vs_REF to match rmats_output/ and the DE tables. Each holds the ten lowest q-values in that pair as PNG and SVG, ranked from 1 and zero-padded so the folder sorts by significance: 01_switch_plot_ENSG00000168710_aka_AHCYL1.svg and so on, with _aka_<gene_name> dropped where the annotation gives no symbol. A reproduce/ subfolder redraws any of them (section 8.16)."));
children.push(note("isoform_switches.csv carries versioned gene IDs (ENSG00000168710.20), because IsoformSwitchAnalyzeR keeps the Ensembl version on gene_id while dtu_output/ and diffsplice_output/ read it bare from the GTF. Joining the three tables on gene_id matches nothing. The figure names and reproduce/switch_plot_genes.csv.gz use the bare form, and that table carries both."));
children.push(P("The effect size is dIF, the change in isoform fraction, computed as IF(condition_2) minus IF(condition_1). The baseline goes in condition_1, so in TGFb_vs_REF a positive dIF means that isoform takes a larger share of its gene's expression in TGFb: the same direction a positive log2FoldChange means in the DE tables beside it."));

children.push(H2("8.13 Differential transcript usage - dtu_output/"));
children.push(P("Written only when --dtu is set (Salmon or Kallisto route). DEXSeq tests whether the relative usage of a gene's transcript isoforms shifts between conditions, independent of any change in total gene expression."));
children.push(table([3000, 6360], [
  ["File", "Contents"],
  ["dtu_transcript_results.csv", "Per-transcript test: groupID (gene), gene_name, gene_biotype, featureID (transcript), exonBaseMean, dispersion, stat, pvalue, padj"],
  ["dtu_gene_qvalues.csv", "Per-gene q-value: columns gene, gene_name, gene_biotype, gene_qvalue (one value per gene, aggregating its transcripts)"],
]));
children.push(spacer());
children.push(P("Use dtu_gene_qvalues.csv (gene_qvalue < 0.05) to call genes with a significant usage change, then dtu_transcript_results.csv to see which transcripts of that gene drive the switch, or read the same thing off that gene's figure. Only multi-transcript, expressed genes are tested. DTU complements isoform switching and gene-level DE - a gene can show significant DTU while its total expression is unchanged."));
children.push(P("The ten lowest gene_qvalue genes are drawn as PNG and SVG: <rank>_dtu_plot_<gene>_aka_<gene_name>, a bar per condition per transcript at that condition's mean isoform fraction, every sample drawn as a point on top, and transcripts at padj < 0.05 starred in red. A reproduce/ subfolder redraws them (section 8.16). DEXSeq's own plotDEXSeq is not used: it is written for exon bins on genomic coordinates and cannot render a transcript-level object."));

children.push(H2("8.14 Differential splicing - diffsplice_output/"));
children.push(P("Written only when --diffsplice is set. edgeR's diffSpliceDGE tests, for each feature, whether its log fold change between conditions departs from the gene's overall log fold change - i.e. differential usage. The feature is an exon for STAR/HISAT2 and a transcript for Salmon/Kallisto."));
children.push(table([3400, 5960], [
  ["File", "Contents"],
  ["diffsplice_exon_results.csv  or  diffsplice_transcript_results.csv", "Per-feature test: GeneID, gene_name, gene_biotype, FeatureID, logFC, an exon-level statistic, P.Value, FDR, comparison"],
  ["diffsplice_gene_results.csv", "Per-gene test (Simes' method across a gene's features): GeneID, gene_name, gene_biotype, NExons, P.Value, FDR, comparison"],
]));
children.push(spacer());
children.push(P("Use diffsplice_gene_results.csv (FDR < 0.05) to find genes with a splicing change, then the per-feature table to see which exon or transcript drives it, or read the same thing off that gene's figure. The comparison column names the condition contrast; only multi-feature genes are tested. It complements rMATS (event-based) and DEXSeq DTU (transcript proportions) as a third, independent view of alternative splicing."));
children.push(P("Figures go in one subdirectory per contrast, named <condition>_vs_REF like rmats_output/. Each holds the ten lowest gene-level FDRs as PNG and SVG: <rank>_splice_plot_<GeneID>_aka_<gene_name>, which is plotSpliceDGE for that gene, every feature's log-fold-change against the gene's own, with features at FDR < 0.05 marked in red and sized by how far below. A reproduce/ subfolder redraws them (section 8.16)."));

children.push(H2("8.15 Reports - multiqc/ and quarto_report/"));
children.push(P("multiqc/rnaseq-flow_multiqc_report.html is a single interactive page combining FastQC, fastp, alignment, RSeQC and featureCounts metrics for every sample - the best starting point for run-wide QC and for spotting outlier samples. Samples are shown by their samplesheet id, with a Source FASTQ column mapping each back to the file it came from, and a Software Versions section lists every tool that ran."));
children.push(P("quarto_report/analysis_report.html is an interactive Quarto report that brings the run together in one document, in this order:"));
children.push(table([2600, 6760], [
  ["Section", "What it holds"],
  ["Run overview", "What ran it, what went in, the library layout, the baseline, the aligner, and the reference set with its source and release. A run started from references the pipeline downloaded reports the release exactly; a user-supplied GTF is reported as release not recorded rather than guessed"],
  ["Sample design", "Who was compared with whom: conditions, replicate counts and sample ids, with a note if the design is unbalanced or has a batch column the model does not use"],
  ["Requested but not performed", "Rendered only when an analysis was asked for and skipped, with the reason"],
  ["Quality control", "The MultiQC general statistics, with a link to the full report"],
  ["Differential expression", "Per-contrast significant-gene counts, the shrinkage before/after view, interactive volcano and MA plots, PCA, MDS and the top-variable-gene heatmap with dendrograms, a DESeq2-vs-edgeR agreement table, and searchable result tables"],
  ["Alternative splicing", "Events per type and contrast, JC against JCEC agreement, a PSI-difference volcano, per-replicate PSI for the top events, a concordance scatter, a results table, and the genes whose splicing changed while their expression did not"],
  ["Differential transcript usage", "Rendered when --dtu ran: genes with a significant usage shift, a searchable table, and the per-gene isoform-usage figures"],
  ["Differential splicing", "Rendered when --diffsplice ran: per-gene results at exon level on the genome aligners or transcript level on the pseudo-aligners, with the per-gene plotSpliceDGE figures"],
  ["Isoform switching", "Rendered when --isoform_switch ran: the switching genes, their q-values, and the per-gene switch plots"],
  ["Functional enrichment", "A GSEA dot plot and a gProfiler Manhattan plot, each with a searchable table"],
  ["Files and locations", "Where this run wrote everything, relative to the results directory, as links"],
]));
children.push(spacer());
children.push(P("Sections for stages that did not run are omitted. The splicing section prints two things above its results that the result files cannot show: rMATS is invoked without strand information, so a run configured as stranded is flagged as having been analysed unstranded, and a design with fewer than three replicates in any group is flagged because rMATS estimates variability from those replicates."));

children.push(H2("8.16 Redrawing and adapting figures - reproduce/"));
children.push(P("Every figure the pipeline publishes can be redrawn, and adapted, from the results directory alone: no rerunning, no access to the original compute, no digging through work/. Each of deseq2_output/, edger_output/, gsea_output/, gprofiler_output/, isoform_switch_output/, dtu_output/ and diffsplice_output/ carries a reproduce/ subfolder holding a standalone R script per figure type, gzipped copies of the tables behind each figure, and the R objects a plot genuinely needs, always the smallest that will do. The parent folder is for reading and reproduce/ is for running: parent CSVs stay uncompressed so they open by double-click, while the reproduce/ copies are gzipped, which R reads transparently."));
children.push(table([3400, 5960], [
  ["In deseq2_output/reproduce/", "Redraws"],
  ["pca_plot.R  +  pca_data.csv.gz", "The PCA"],
  ["volcano.R, shrinkage_ma.R  +  deseq2_results_<A>_vs_<B>.csv.gz", "The per-contrast volcano and shrinkage plots; the CSV carries both the shrunken and MLE fold changes"],
  ["maplot.R  +  deseq2_results_<A>_vs_<B>.rds", "The per-contrast MA plot, from the saved DESeq2 results object"],
  ["heatmap_top_var.R  +  heatmap_top_var.csv.gz, heatmap_top_var_annotation.csv.gz", "The top-variable-gene heatmap"],
]));
children.push(spacer());
children.push(P("The scripts are written to be changed, not merely run. Contrast, cutoffs, colours and figure dimensions are named constants in the first lines, so adjusting a legend does not mean reading a ggplot chain. Run one from a terminal with Rscript, or in RStudio via Session > Set Working Directory > To Source File Location, then Source. Regenerated figures are prefixed repro_ and get a matching .info.txt recording the settings used and the environment that produced them, so a regenerated figure is never mistaken for the pipeline's own once it leaves the folder."));
children.push(note("rmats_output/ and star_fusion/ have no reproduce/ folder, because neither step produces a figure: rMATS and STAR-Fusion emit tables only."));

children.push(H2("8.17 Execution metadata and provenance - pipeline_info/"));
children.push(table([3000, 6360], [
  ["File", "Contents"],
  ["run_manifest.json", "How this run was configured, machine-readable: pipeline version and commit, the command line, the aligner, the baseline, the design, the samples per condition, and the reference set with its release where known. It is the source of the report's Run overview"],
  ["run_summary.html", "Written on completion or failure: status, duration, links to the reports and result directories, and a per-process table of job time, peak memory and CPU usage. A concise version is also printed to the console"],
  ["software_versions_mqc.yml", "Every tool and version collected at run time, the same table MultiQC shows"],
  ["execution_report_*.html, execution_timeline_*.html, execution_trace_*.txt", "Nextflow's own per-run resource report, timeline and trace, timestamped per launch"],
]));
children.push(spacer());
children.push(P("A results directory can outlive the memory of how it was made. run_manifest.json and reference_metadata.json (section 4) between them let a reader of the results alone say what was aligned, against which annotation release, with which baseline, and by which version of the pipeline."));

// 9. Choosing aligner & troubleshooting
children.push(H1("9. Choosing an aligner"));
children.push(table([1500, 1400, 6460], [
  ["Aligner", "Type", "Best for / downstream stages"],
  ["STAR", "Genome", "Default. Full analysis: QC, featureCounts, DESeq2/edgeR, rMATS, STAR-Fusion, diffSplice, enrichment"],
  ["HISAT2", "Genome", "Lighter-weight genome alignment: QC, featureCounts, DESeq2/edgeR, rMATS, diffSplice, enrichment"],
  ["Salmon", "Pseudo", "Transcript quant; DESeq2/edgeR + enrichment via tximport; isoform switching, DTU and diffSplice"],
  ["Kallisto", "Pseudo", "Transcript quant; DESeq2/edgeR + enrichment via tximport; DTU and diffSplice"],
]));
children.push(spacer());

children.push(H1("10. Troubleshooting"));
children.push(table([3600, 5760], [
  ["Symptom", "Likely cause / fix"],
  ["\"Please specify an input samplesheet\"", "No --input, --download_refs or --build_indices given"],
  ["\"STAR index not provided\"", "Pass the --<aligner>_index matching your --aligner"],
  ["\"Cannot find any reads matching\"", "FASTQ paths in the samplesheet are wrong or relative to the wrong directory"],
  ["STAR-Fusion produced nothing", "--ctat_lib not set, or not pointing at the extracted ctat_genome_lib_build_dir"],
  ["No deseq2_output/", "Needs a CSV samplesheet; for Salmon/Kallisto also needs --gtf for the tximport map"],
  ["No dtu_output/", "--dtu needs --aligner salmon or kallisto and --gtf; it is skipped on STAR/HISAT2"],
  ["No diffsplice_output/", "--diffsplice needs --gtf (for exon counting and the transcript-to-gene map)"],
  ["Out-of-memory kills", "Raise --max_memory; STAR genome indexing needs ~38 GB"],
  ["Container pull failures", "Check internet / Docker; on HPC prefer -profile singularity"],
  ["\"--reference_level 'X' is not a condition in the samplesheet\"", "The named baseline does not match a condition value exactly (case matters); the message lists the conditions found"],
  ["Wave build or pull fails in a secure environment", "The environment has no outbound network. Use the offline bundle with -profile tre (section 6.8); nothing about Wave can be tuned around it"],
  ["Splicing results disagree with an older run", "Runs before 1.6.0 oriented rMATS contrasts the other way (section 8.10); the sign of IncLevelDifference is inverted across that boundary"],
]));
children.push(spacer());
children.push(P("Execution reports in <outdir>/pipeline_info/ show which process failed and why. After editing the pipeline, re-validate its structure with nextflow run ... -stub-run."));

// 11. Further reading
// This document circulates on its own, detached from the repository, so the
// other documents are named with their purpose rather than linked. Without
// this section a reader of the .docx alone has no route back to the rest.
children.push(H1("11. Further reading"));
children.push(P("This guide is generated from the pipeline repository and travels well on its own. The documents below live at the top level of that repository, and each is the authoritative version of what is summarised here."));
children.push(table([3400, 5960], [
  ["Document", "What it adds"],
  ["rnaseq-flow_Example_Analysis.md", "A complete worked example on a public dataset (GSE151251), from FASTQ download through to results, ending in an expected biological signature you can check your own setup against. The best way to confirm an installation works"],
  ["README.md", "Overview, quick start and the full parameter reference"],
  ["USAGE.md", "The long-form version of sections 4 to 7 here, including cluster execution, resource tuning and troubleshooting"],
  ["OUTPUTS.md", "The long-form version of section 8, file by file"],
  ["CITATIONS.md", "The publication to cite for every tool, and a methods paragraph to adapt for a manuscript"],
  ["CHANGELOG.md", "What changed in each release, and what breaks"],
  ["overview.html", "The workflow as an interactive map: choose an entry point, aligner, stop depth and flags, and it shows which steps run, which are skipped and why, with the matching command line"],
]));
children.push(spacer());
children.push(P([BOLD("This document is generated. "), PLAIN("It is built from docs/build_user_guide.js in the repository, so edits made in Word are lost the next time it is rebuilt. Change the generator instead. The version on the title page is read from the pipeline manifest, so it always matches the release it documents.")]));

// ---- assemble -------------------------------------------------------------
const doc = new Document({
  creator: "rnaseq-flow",
  title: "rnaseq-flow User Guide",
  styles: {
    default: { document: { run: { font: "Calibri", size: 22 } } },
    paragraphStyles: [
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 32, bold: true, font: "Calibri", color: BLUE },
        paragraph: { spacing: { before: 320, after: 160 }, outlineLevel: 0,
          border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: ACCENT, space: 3 } } } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 26, bold: true, font: "Calibri", color: "2E5496" },
        paragraph: { spacing: { before: 220, after: 110 }, outlineLevel: 1 } },
      { id: "Heading3", name: "Heading 3", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 23, bold: true, font: "Calibri", color: "404040" },
        paragraph: { spacing: { before: 160, after: 90 }, outlineLevel: 2 } },
    ],
  },
  numbering: {
    config: [
      { reference: "bullets",
        levels: [{ level: 0, format: LevelFormat.BULLET, text: "•", alignment: AlignmentType.LEFT,
          style: { paragraph: { indent: { left: 460, hanging: 280 } } } }] },
    ],
  },
  features: { updateFields: true },
  // Three sections, because page orientation in docx is a section property and
  // the workflow map is unreadable at portrait width. The map gets a landscape
  // page of its own, with narrower margins, and the guide returns to portrait
  // after it. Headers and footers are identical throughout, so they are built
  // fresh per section rather than repeated by hand: a docx Header cannot be
  // shared between sections.
  sections: splitAtMap(children).map(part => ({
    properties: {
      page: part.landscape
        // Portrait dimensions with the landscape flag: docx does the swap
        // itself, so pre-swapping here cancels out and leaves a portrait page
        // wearing a landscape label.
        ? { size: { width: 12240, height: 15840, orientation: PageOrientation.LANDSCAPE },
            margin: { top: 1080, right: 720, bottom: 1080, left: 720 } }
        : { size: { width: 12240, height: 15840 },
            margin: { top: 1440, right: 1440, bottom: 1440, left: 1440 } },
    },
    headers: { default: new Header({ children: [new Paragraph({
      tabStops: [{ type: TabStopType.RIGHT, position: TabStopPosition.MAX }],
      children: [new TextRun({ text: "rnaseq-flow", color: "808080", size: 18 }),
        new TextRun({ text: "\tUser Guide & Output Interpretation", color: "808080", size: 18 })] })] }) },
    footers: { default: new Footer({ children: [new Paragraph({
      alignment: AlignmentType.CENTER,
      children: [new TextRun({ text: "Page ", color: "808080", size: 18 }),
        new TextRun({ children: [PageNumber.CURRENT], color: "808080", size: 18 })] })] }) },
    children: part.children,
  })),
});

Packer.toBuffer(doc).then(buf => {
  fs.writeFileSync(OUTPUT_DOCX, buf);
  console.log("written", OUTPUT_DOCX, buf.length, "bytes");
});
