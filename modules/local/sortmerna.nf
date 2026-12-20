/*
 * SortMeRNA: split rRNA reads out of the library and keep the rest.
 *
 * Runs after fastp and before the aligner, on trimmed reads. Only the
 * non-rRNA reads go forward, so every count, every TPM and every splicing
 * event downstream is measured on a library with the rRNA removed.
 *
 * Worth doing when the library was made without poly(A) selection: total RNA
 * and rRNA-depletion kits leave a few percent to tens of percent rRNA behind,
 * and those reads otherwise take up library depth and distort the TPM
 * denominator. A poly(A) library is usually under 1% rRNA, where this step
 * costs more in run time than it returns.
 *
 * --ref takes one FASTA of rRNA sequences and is repeated per file. The usual
 * choice is the default database that ships with SortMeRNA itself
 * (data/rRNA_databases/smr_v4.3_default_db.fasta in the release tarball),
 * which covers the SILVA bacterial, archaeal and eukaryotic SSU and LSU sets
 * plus the Rfam 5S and 5.8S families. Point --rrna_fasta at it, or at a glob
 * matching several FASTA files.
 *
 * SortMeRNA builds its index into --workdir on every task, so a large
 * reference is paid for once per sample. The default database is 15 MB and
 * takes under a minute; do not point this at a genome.
 */
process SORTMERNA {
    tag "$meta.id"
    label 'process_high'

    container 'quay.io/biocontainers/sortmerna:4.3.7--hdbdd923_1'

    input:
    tuple val(meta), path(reads)
    path fastas

    output:
    tuple val(meta), path("*.non_rRNA.fastq.gz"), emit: reads
    tuple val(meta), path("*.sortmerna.log")    , emit: log
    path "versions.yml"                         , emit: versions

    script:
    def args = task.ext.args ?: ''
    // Wrapped, because a single staged file arrives as a Path rather than a
    // list, and a Path is itself Iterable over its name elements: joining it
    // directly would expand /refs/rrna.fasta into three --ref arguments.
    def ref_list = fastas instanceof List ? fastas : [fastas]
    def refs     = '--ref ' + ref_list.join(' --ref ')
    /*
     * --paired_in keeps a pair together when either mate hits the reference, so
     * the two output files stay in step and the aligner still sees proper
     * pairs. The alternative, --paired_out, keeps the pair in the non-rRNA set
     * unless both mates hit, which leaves rRNA behind on purpose.
     *
     * The renames exist because SortMeRNA names its outputs after the --other
     * prefix, not after the sample, so without them every sample would publish
     * the same filename.
     */
    if (meta.single_end) {
        """
        sortmerna \\
            ${refs} \\
            --reads ${reads[0]} \\
            --threads $task.cpus \\
            --workdir . \\
            --aligned rRNA_reads \\
            --fastx \\
            --other non_rRNA_reads \\
            $args

        mv non_rRNA_reads.f*q.gz ${meta.id}.non_rRNA.fastq.gz
        mv rRNA_reads.log ${meta.id}.sortmerna.log

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sortmerna: \$(sortmerna --version 2>&1 | grep 'SortMeRNA version' | sed 's/.*SortMeRNA version //')
        END_VERSIONS
        """
    } else {
        """
        sortmerna \\
            ${refs} \\
            --reads ${reads[0]} \\
            --reads ${reads[1]} \\
            --threads $task.cpus \\
            --workdir . \\
            --aligned rRNA_reads \\
            --fastx \\
            --other non_rRNA_reads \\
            --paired_in \\
            --out2 \\
            $args

        mv non_rRNA_reads_fwd.f*q.gz ${meta.id}_1.non_rRNA.fastq.gz
        mv non_rRNA_reads_rev.f*q.gz ${meta.id}_2.non_rRNA.fastq.gz
        mv rRNA_reads.log ${meta.id}.sortmerna.log

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sortmerna: \$(sortmerna --version 2>&1 | grep 'SortMeRNA version' | sed 's/.*SortMeRNA version //')
        END_VERSIONS
        """
    }

    stub:
    if (meta.single_end) {
        """
        touch ${meta.id}.non_rRNA.fastq.gz
        touch ${meta.id}.sortmerna.log
        touch versions.yml
        """
    } else {
        """
        touch ${meta.id}_1.non_rRNA.fastq.gz
        touch ${meta.id}_2.non_rRNA.fastq.gz
        touch ${meta.id}.sortmerna.log
        touch versions.yml
        """
    }
}
