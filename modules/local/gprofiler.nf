process GPROFILER {
    label 'process_medium'
    // There is no biocontainer for gprofiler2 -- the quay.io/biocontainers
    // repository does not exist (zero tags), so the image previously named here
    // could never be pulled and this process could never run. gprofiler2 is a
    // CRAN package, hence conda-forge.
    // Frozen image, built by Wave from the conda line under it. Frozen means it
    // stays pullable and its contents cannot change. Edit the spec and this
    // address is stale: scripts/freeze_images.sh mints the new one. The conda
    // line is what -profile conda resolves. See the wave block in nextflow.config.
    container 'community.wave.seqera.io/library/r-base_r-gprofiler2_r-ggplot2:43735b3d49bedc40'
    conda 'conda-forge::r-base=4.5.3 conda-forge::r-gprofiler2=0.2.3 conda-forge::r-ggplot2=4.0.3'

    input:
    val organism
    path deseq2_dir
    path r_script
    val  padj_cutoff   // what counts as significant; see nextflow.config
    val  lfc_cutoff

    output:
    path "gprofiler_output", emit: results
    path "versions.yml"    , emit: versions

    script:
    // Exported rather than passed as arguments, matching how the baseline
    // reaches the other analysis scripts, and as inputs so they reach the task
    // hash: changing a threshold is a different result and should not resume.
    """
    export RNASEQ_FLOW_PADJ_CUTOFF='${padj_cutoff}'
    export RNASEQ_FLOW_LFC_CUTOFF='${lfc_cutoff}'
    Rscript ${r_script} ${organism} ${deseq2_dir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gprofiler2: \$(Rscript -e "library(gprofiler2); cat(as.character(packageVersion('gprofiler2')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir gprofiler_output
    touch versions.yml
    """
}
