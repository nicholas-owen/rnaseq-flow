/*
 * dupRadar: separate PCR duplication from natural over-sequencing.
 *
 * A global duplication rate cannot tell the two apart, because a highly
 * expressed gene produces reads at the same coordinates for honest reasons.
 * dupRadar plots the duplication rate of every gene against its expression and
 * fits a curve through it, so an artefact (duplication that is high even at low
 * expression, giving a high intercept) is distinguishable from the expected
 * rise at the top of the expression range.
 *
 * It reads the BAM from PICARD_MARKDUPLICATES, because analyzeDuprates counts
 * every gene twice, once over all reads and once through Rsubread's ignoreDup,
 * which keys on the 0x400 flag. An unmarked BAM reads as zero duplication at
 * every expression level, which looks like a perfect library.
 *
 * It reads the BAM from before UMI deduplication on purpose. On a --umi run,
 * umi_tools has already collapsed the duplicates, so measuring there returns
 * near zero by construction. The pre-dedup measurement is what says whether the
 * UMIs earned their place in the library prep, and it can be read against the
 * UMI-aware count in umitools/<sample>.dedup.log.
 */
process DUPRADAR {
    tag "$meta.id"
    label 'process_medium'

    container 'quay.io/biocontainers/bioconductor-dupradar:1.40.0--r45hdfd78af_0'

    input:
    tuple val(meta), path(bam), path(annotation), val(strandedness)
    path r_script

    output:
    tuple val(meta), path("*_duprate_exp_dens.{png,svg}")    , emit: density
    tuple val(meta), path("*_duprate_exp_boxplot.{png,svg}") , emit: boxplot
    tuple val(meta), path("*_expression_hist.{png,svg}")     , emit: hist
    tuple val(meta), path("*_dup_intercept.csv")             , emit: intercept
    tuple val(meta), path("*_mqc.txt")                       , emit: multiqc
    // The files, not the folder. Every sample publishes into the same
    // dupradar/reproduce/, and Nextflow replaces a published directory whole:
    // PublishDir.processFile deletes the existing target before copying, so
    // `path "reproduce"` would leave only the last sample's matrix.
    path "reproduce/*"                                       , emit: reproduce
    path "versions.yml"                                      , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def paired = meta.single_end ? 'single' : 'paired'

    // dupRadar's `stranded` argument takes the same 0/1/2 that featureCounts
    // does, and for the same reason: it calls featureCounts internally through
    // Rsubread. The value is the per-sample one resolved upstream, either the
    // RSeQC inference under --strandedness auto or the --strandedness value.
    def strand_flag = '0'
    if (strandedness == 'forward') {
        strand_flag = '1'
    } else if (strandedness == 'reverse') {
        strand_flag = '2'
    }

    // Rsubread cannot read a gzipped GTF, so decompress it first if needed.
    def gtf_gz  = annotation.name.endsWith('.gz')
    def gtf_use = gtf_gz ? annotation.baseName : "${annotation}"
    """
    ${ gtf_gz ? "gunzip -c ${annotation} > ${gtf_use}" : "" }
    Rscript ${r_script} ${bam} ${gtf_use} ${strand_flag} ${paired} ${task.cpus} ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-dupradar: \$(Rscript -e "library(dupRadar); cat(as.character(packageVersion('dupRadar')))")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p reproduce
    touch ${prefix}_duprate_exp_dens.png     ${prefix}_duprate_exp_dens.svg
    touch ${prefix}_duprate_exp_boxplot.png  ${prefix}_duprate_exp_boxplot.svg
    touch ${prefix}_expression_hist.png      ${prefix}_expression_hist.svg
    touch ${prefix}_dup_intercept.csv
    touch ${prefix}_dup_intercept_mqc.txt
    touch ${prefix}_duprate_exp_dens_curve_mqc.txt
    touch reproduce/duprate_exp_dens.R
    touch reproduce/duprate_exp_boxplot.R
    touch reproduce/expression_hist.R
    touch reproduce/${prefix}_dup_matrix.csv.gz
    touch versions.yml
    """
}
