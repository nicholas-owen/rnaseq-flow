process DIFFSPLICE {
    label 'process_high'
    // edgeR, plus tximport for the transcript level. No biocontainer carries
    // both, so the image is built from the conda packages below.
    // Frozen image, built by Wave from the conda line under it. Frozen means it
    // stays pullable and its contents cannot change. Edit the spec and this
    // address is stale: scripts/freeze_images.sh mints the new one. The conda
    // line is what -profile conda resolves. See the wave block in nextflow.config.
    container 'community.wave.seqera.io/library/r-base_bioconductor-edger_bioconductor-tximport:0212840f0514c76a'
    conda 'conda-forge::r-base=4.5.3 bioconda::bioconductor-edger=4.8.2 bioconda::bioconductor-tximport=1.38.2'

    input:
    path samplesheet
    path count_input   // exon featureCounts files OR per-sample quant directories
    path gtf           // transcript-to-gene map (used by the transcript level)
    val  level         // 'exon' or 'transcript'
    val  aligner       // star | hisat2 | salmon | kallisto
    path r_script      // assets/diffsplice_edger.R
    val  ref_level     // baseline condition; see nextflow.config

    output:
    path "diffsplice_output", emit: results
    path "versions.yml"     , emit: versions

    script:
    // Baseline exported from a process input so it reaches the task hash. See
    // modules/local/deseq2.nf and the note in nextflow.config.
    """
    export RNASEQ_FLOW_REFERENCE_LEVEL='${ref_level}'
    Rscript ${r_script} ${samplesheet} ${level} ${gtf} ${aligner} . ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioconductor-edger: \$(Rscript -e "cat(as.character(packageVersion('edgeR')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir diffsplice_output
    touch diffsplice_output/diffsplice_${level}_results.csv
    touch diffsplice_output/diffsplice_gene_results.csv
    touch versions.yml
    """
}
