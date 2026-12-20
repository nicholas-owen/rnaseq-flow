/*
 * Picard MarkDuplicates: flag PCR and optical duplicates, remove nothing.
 *
 * This exists to feed DUPRADAR and for no other reason. The marked BAM goes to
 * that one process and is not published; featureCounts, rMATS, RSeQC and the
 * coverage tracks all keep reading the channel the aligner produced, so no read
 * is dropped from any count because this ran.
 *
 * --REMOVE_DUPLICATES is deliberately absent, and there is no parameter to turn
 * it on. Parekh et al. (Sci Rep 2016, doi:10.1038/srep25533) found that most
 * positionally identified duplicates in RNA-seq are natural over-sequencing of
 * highly expressed genes rather than PCR artefacts, and that removing them
 * "does improve neither accuracy nor precision and can actually worsen the
 * power and the False Discovery Rate (FDR) for differential gene expression".
 * The 0x400 flag is a measurement, not an intervention.
 *
 * Two Picard calls, because neither STAR nor HISAT2 is asked for a read group
 * here and MarkDuplicates needs one. Its 3.5.0 source calls
 * rec.getReadGroup().getReadGroupId() on every mapped pair with no null check
 * (MarkDuplicates.java:565), so a paired-end BAM with no @RG line dies on a
 * NullPointerException. Single-end reads never reach that line. The group is
 * added to a temporary copy rather than in the aligners, which would change
 * every published BAM for the sake of one QC step.
 *
 * The temporary copy is called <sample>.markdup.rg.bam because MultiQC takes
 * the Picard sample name from the --INPUT in the metrics header, not from the
 * metrics filename, and extra_fn_clean_exts cuts at ".markdup".
 */
process PICARD_MARKDUPLICATES {
    tag "$meta.id"
    label 'process_medium'

    container 'quay.io/biocontainers/picard:3.5.0--hdfd78af_1'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.markdup.bam")          , emit: bam
    tuple val(meta), path("*.markdup.metrics.txt")  , emit: metrics
    path "versions.yml"                             , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Picard is a JVM tool and will size its heap to the container's view of the
    // machine, not to what Nextflow granted the task, so a cgroup-limited task
    // gets OOM-killed rather than told to use less. 80% leaves room for the JVM
    // itself on top of the heap.
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    // LENIENT on both, as nf-core/rnaseq runs MarkDuplicates: the default, STRICT, aborts on
    // a record whose optional fields break the SAM specification, and a QC step
    // should not stop a run over one.
    """
    picard -Xmx${avail_mem}M AddOrReplaceReadGroups \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.markdup.rg.bam \\
        --RGID ${prefix} \\
        --RGSM ${prefix} \\
        --RGLB ${prefix} \\
        --RGPU ${prefix} \\
        --RGPL ILLUMINA \\
        --COMPRESSION_LEVEL 1 \\
        --VALIDATION_STRINGENCY LENIENT \\
        --TMP_DIR .

    picard -Xmx${avail_mem}M MarkDuplicates \\
        --INPUT ${prefix}.markdup.rg.bam \\
        --OUTPUT ${prefix}.markdup.bam \\
        --METRICS_FILE ${prefix}.markdup.metrics.txt \\
        --ASSUME_SORT_ORDER coordinate \\
        --VALIDATION_STRINGENCY LENIENT \\
        --TMP_DIR . \\
        $args

    rm ${prefix}.markdup.rg.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        picard: \$(picard MarkDuplicates --version 2>&1 | grep -o 'Version:.*' | cut -d: -f2 | tr -d ' ')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.markdup.bam
    touch ${prefix}.markdup.metrics.txt
    touch versions.yml
    """
}
