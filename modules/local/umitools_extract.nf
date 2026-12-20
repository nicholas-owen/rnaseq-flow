/*
 * umi_tools extract: move the UMI out of the read sequence and into the read name.
 *
 * Runs before fastp, because the UMI sits at the start of the read and quality
 * trimming would otherwise eat part of it. Every later step carries the UMI in
 * the read name, which is where UMITOOLS_DEDUP looks for it.
 *
 * --bc-pattern comes from --umitools_bc_pattern and is required: N marks a UMI
 * base, X a base to keep, C a cell barcode. An 8 bp UMI at the start of read 1
 * is 'NNNNNNNN'. A wrong pattern fails silently, it just deduplicates on the
 * wrong bases, so the value is recorded in pipeline_info/run_manifest.json as
 * well as in the command line.
 */
process UMITOOLS_EXTRACT {
    tag "$meta.id"
    label 'process_medium'

    container 'quay.io/biocontainers/umi_tools:1.1.6--py312h0fa9677_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.umi.fastq.gz")    , emit: reads
    tuple val(meta), path("*.umi_extract.log") , emit: log
    path "versions.yml"                        , emit: versions

    script:
    // The version line uses sed -n ... p so that only the version is printed.
    // umi_tools loads matplotlib, which warns when it cannot write its cache
    // directory, and that text in versions.yml is invalid YAML that stops MULTIQC.
    def args     = task.ext.args ?: ''
    def pattern  = "--bc-pattern='${params.umitools_bc_pattern}'"
    def pattern2 = params.umitools_bc_pattern2 ? "--bc-pattern2='${params.umitools_bc_pattern2}'" : ''
    /*
     * The paired-end branch extracts from both mates in one call, so the two
     * files stay in step. Read 2 only gets a pattern of its own when
     * --umitools_bc_pattern2 is set; without it read 2 keeps its full sequence
     * and the UMI from read 1 is written into both read names, which is what a
     * single-ended UMI chemistry wants.
     */
    if (meta.single_end) {
        """
        umi_tools extract \\
            -I ${reads[0]} \\
            -S ${meta.id}.umi.fastq.gz \\
            ${pattern} \\
            $args \\
            > ${meta.id}.umi_extract.log

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            umitools: \$(umi_tools --version 2>&1 | sed -n 's/^.*UMI-tools version: //p')
        END_VERSIONS
        """
    } else {
        """
        umi_tools extract \\
            -I ${reads[0]} \\
            --read2-in=${reads[1]} \\
            -S ${meta.id}_1.umi.fastq.gz \\
            --read2-out=${meta.id}_2.umi.fastq.gz \\
            ${pattern} \\
            ${pattern2} \\
            $args \\
            > ${meta.id}.umi_extract.log

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            umitools: \$(umi_tools --version 2>&1 | sed -n 's/^.*UMI-tools version: //p')
        END_VERSIONS
        """
    }

    stub:
    if (meta.single_end) {
        """
        touch ${meta.id}.umi.fastq.gz
        touch ${meta.id}.umi_extract.log
        touch versions.yml
        """
    } else {
        """
        touch ${meta.id}_1.umi.fastq.gz
        touch ${meta.id}_2.umi.fastq.gz
        touch ${meta.id}.umi_extract.log
        touch versions.yml
        """
    }
}
