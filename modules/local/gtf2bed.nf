process GTF2BED {
    label 'process_low'
    // Not python:*-slim: those images omit procps, and Nextflow needs `ps` to
    // collect task metrics -- without it the task fails with "Command 'ps'
    // required by nextflow to collect task metrics cannot be found". The
    // biocontainers image ships it and matches the registry used elsewhere here.
    container 'quay.io/biocontainers/python:3.9--1'

    input:
    path gtf
    path script

    output:
    path "${gtf.baseName}.bed"         , emit: bed
    // The same annotation, or a fixed 5,000 transcripts of it when it is large.
    // Read by geneBody_coverage.py only; see genebody_subset() in the script.
    path "${gtf.baseName}.genebody.bed", emit: genebody_bed
    path "versions.yml", emit: versions

    script:
    """
    python3 ${script} ${gtf} ${gtf.baseName}.genebody.bed > ${gtf.baseName}.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    touch ${gtf.baseName}.bed
    touch ${gtf.baseName}.genebody.bed
    touch versions.yml
    """
}
