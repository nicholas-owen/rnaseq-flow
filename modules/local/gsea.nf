process GSEA {
    label 'process_medium'
    // The biocontainer for fgsea has neither dplyr nor tibble, so the image is
    // built from the conda packages below.
    //
    // That replaced a hand-written mulled-v2 hash that could not be resolved
    // from quay.io, so GSEA could never actually run. Declaring the four
    // packages assets/gsea.R loads is both verifiable and self-documenting:
    // fgsea is Bioconductor (bioconda), the rest are CRAN (conda-forge).
    // Frozen image, built by Wave from the conda line under it. Frozen means it
    // stays pullable and its contents cannot change. Edit the spec and this
    // address is stale: scripts/freeze_images.sh mints the new one. The conda
    // line is what -profile conda resolves. See the wave block in nextflow.config.
    container 'community.wave.seqera.io/library/r-base_bioconductor-fgsea_r-ggplot2_r-dplyr_r-tibble:e8083e5df7c6644a'
    conda 'conda-forge::r-base=4.5.3 bioconda::bioconductor-fgsea=1.36.2 conda-forge::r-ggplot2=3.5.2 conda-forge::r-dplyr=1.1.4 conda-forge::r-tibble=3.3.0'

    input:
    path gmt
    path deseq2_dir
    path r_script

    output:
    path "gsea_output" , emit: results
    path "versions.yml", emit: versions

    script:
    """
    Rscript ${r_script} ${gmt} ${deseq2_dir}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fgsea: \$(Rscript -e "library(fgsea); cat(as.character(packageVersion('fgsea')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir gsea_output
    touch versions.yml
    """
}
