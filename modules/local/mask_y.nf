/*
 * Mask the regions of a human Y that are shared with X, before a STAR or HISAT2
 * index is built. assets/mask_y.py says why, and the short version is that
 * Ensembl stopped masking them at release 110, so a read from CD99 or SLC25A6
 * fits both chromosomes, featureCounts drops it as a multimapper, and the gene
 * is counted as zero with nothing in the output to say so.
 *
 * The container is the one gtf2bed and gtf2geneinfo already use, so the offline
 * bundle does not change.
 */
process MASK_Y {
    label 'process_single'
    container 'quay.io/biocontainers/python:3.9--1'

    input:
    path fasta
    path script

    output:
    // In a folder of its own, so it can keep the name of the genome it came from
    // without writing through the link to the user's file.
    path "masked/*"     , emit: fasta
    path "y_regions.yml", emit: record
    path "versions.yml" , emit: versions

    script:
    def name = fasta.name.endsWith('.gz') ? fasta.baseName : fasta.name
    """
    mkdir masked
    python3 ${script} ${fasta} masked/${name} y_regions.yml

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    mkdir masked
    touch masked/genome.fa versions.yml
    echo "y_shared_regions: stub" > y_regions.yml
    """
}
