process ISOFORM_SWITCH {
    label 'process_high'
    // The image is built from the conda packages below, as for DESEQ2, DTU,
    // DIFFSPLICE and the other R processes.
    //
    // It used to pin quay.io/biocontainers/bioconductor-isoformswitchanalyzer
    // 2.10.0--r45h01b2380_0. That image has no MASS: bioconda's r-base omits
    // R's recommended packages, and importRdata needs MASS to batch-correct
    // once it detects a covariate, so --isoform_switch died at step 6 of 10
    // with "MASS package required but is not installed".
    //
    // Adding the conda spec beside that biocontainer would not have fixed it:
    // with Wave on, its default strategy resolves 'container' before 'conda',
    // so the spec was ignored and the image used unchanged. The container named
    // here is a different thing, an image built from the spec, so MASS is in it.
    //
    // The solve returns the same IsoformSwitchAnalyzeR build the biocontainer
    // carried, r45h01b2380_0, so this changes how the environment is assembled
    // rather than which software runs.
    //
    // Frozen image, built by Wave from the conda line under it. Frozen means it
    // stays pullable and its contents cannot change. Edit the spec and this
    // address is stale: scripts/freeze_images.sh mints the new one. The conda
    // line is what -profile conda resolves. See the wave block in nextflow.config.
    container 'community.wave.seqera.io/library/r-base_bioconductor-isoformswitchanalyzer_r-mass:f83de5769e69d990'
    conda 'conda-forge::r-base=4.5.3 bioconda::bioconductor-isoformswitchanalyzer=2.10.0 conda-forge::r-mass=7.3_66'

    input:
    path samplesheet
    path transcript_fasta
    path gtf
    path salmon_results // Per-sample Salmon output directories (named after each sample)
    path r_script       // assets/isoform_switch.R, staged so it is visible inside the container
    val  ref_level      // baseline condition; see nextflow.config

    output:
    path "isoform_switch_output", emit: results
    path "versions.yml"         , emit: versions

    script:
    // assets/isoform_switch.R hands the GTF straight to importRdata() and does
    // no gzip handling of its own, so decompress here -- the same pattern as
    // STAR, featureCounts, HISAT2_BUILD and RMATS. The reference-download
    // workflow always produces .gz.
    def gtf_gz  = gtf.name.endsWith('.gz')
    def gtf_use = gtf_gz ? gtf.baseName : "${gtf}"
    //
    // Baseline exported from a process input so it reaches the task hash. See
    // modules/local/deseq2.nf and the note in nextflow.config. isoform_switch.R
    // builds comparisonsToMake from it, which is the only thing fixing the
    // comparison direction IsoformSwitchAnalyzeR would otherwise pick itself.
    """
    export RNASEQ_FLOW_REFERENCE_LEVEL='${ref_level}'
    ${ gtf_gz ? "gunzip -c ${gtf} > ${gtf_use}" : "" }
    Rscript ${r_script} \\
        ${samplesheet} \\
        ${transcript_fasta} \\
        ${gtf_use} \\
        .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-isoformswitchanalyzer: \$(Rscript -e "library(IsoformSwitchAnalyzeR); cat(as.character(packageVersion('IsoformSwitchAnalyzeR')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir isoform_switch_output
    touch versions.yml
    """
}
