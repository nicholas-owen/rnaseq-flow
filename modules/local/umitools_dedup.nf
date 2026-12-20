/*
 * umi_tools dedup: collapse PCR duplicates using the UMI in the read name.
 *
 * Runs on the coordinate-sorted, indexed BAM, after the aligner and before any
 * post-alignment step. Two reads are duplicates when they share a mapping
 * position and their UMIs are close enough under --method; the default,
 * directional, builds a network of UMIs within one edit distance and keeps the
 * most abundant node, which tolerates sequencing error in the UMI itself.
 *
 * The UMI is read from the part of the read name after the last underscore,
 * which is where `umi_tools extract` puts it. Keep --umi-separator in step with
 * the extract step if you override either through task.ext.args.
 *
 * --output-stats is deliberately not set: it needs matplotlib and numpy, which
 * this container does not carry, and it roughly triples the run time.
 *
 * Single-threaded and memory-hungry. Peak memory scales with the number of
 * reads at the busiest position, not with the file size, so a deep library over
 * a small transcriptome is the worst case. process_medium (6 cores, 24 GB in
 * conf/base.config) has the memory; the cores go unused.
 */
process UMITOOLS_DEDUP {
    tag "$meta.id"
    label 'process_medium'

    container 'quay.io/biocontainers/umi_tools:1.1.6--py312h0fa9677_0'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.dedup.bam") , emit: bam
    tuple val(meta), path("*.dedup.log") , emit: log
    path "versions.yml"                  , emit: versions

    script:
    // The version line uses sed -n ... p so that only the version is printed.
    // umi_tools loads matplotlib, which warns when it cannot write its cache
    // directory, and that text in versions.yml is invalid YAML that stops MULTIQC.
    def args   = task.ext.args ?: ''
    def paired = meta.single_end ? '' : '--paired'
    """
    umi_tools dedup \\
        -I ${bam} \\
        -S ${meta.id}.dedup.bam \\
        -L ${meta.id}.dedup.log \\
        --method=${params.umi_dedup_method} \\
        --random-seed=100 \\
        ${paired} \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        umitools: \$(umi_tools --version 2>&1 | sed -n 's/^.*UMI-tools version: //p')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.dedup.bam
    touch ${meta.id}.dedup.log
    touch versions.yml
    """
}
