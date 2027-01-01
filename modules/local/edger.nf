process EDGER {
    label 'process_medium'
    // Biocontainer with edgeR 4.8.2, taken with the rest of Bioconductor 3.22
    // in v1.7.0. edgeR 4 changed the glmQLFit default to legacy=FALSE, and
    // assets/edger.R calls glmQLFit(y, design) without naming it, so the new
    // quasi-likelihood pipeline is what runs. That shifts results: on the yeast
    // example it called 924 genes significant against 3.42.4's 871 on the STAR
    // route, same direction of effect, minimum pairwise overlap 84% across the
    // four routes. CHANGELOG v1.7.0 has the numbers. Pass legacy=TRUE in
    // assets/edger.R to compare against a pre-4 run.
    container 'quay.io/biocontainers/bioconductor-edger:4.8.2--r45h262fe30_1'

    input:
    path samplesheet
    val  design
    path gene_info
    path counts_files
    path r_script
    val  ref_level
    val  padj_cutoff   // what counts as significant; see nextflow.config
    val  lfc_cutoff

    output:
    path "edger_output", emit: results
    path "versions.yml", emit: versions

    script:
    // task.ext.args carries '--matrix' when the run started from a pre-computed
    // count matrix (--counts), and is empty otherwise. It is appended with its
    // own trailing space (not a separate ${} slot) so that when the flag is
    // absent the rendered command is byte-identical to the pre-feature version.
    // That keeps the task hash stable, so a normal run still resumes (-resume)
    // across this change. edger.R strips the flag out wherever it appears.
    def args = task.ext.args ? "${task.ext.args} " : ''
    // Baseline exported from a process input so it reaches the task hash. See
    // modules/local/deseq2.nf and the note in nextflow.config.
    """
    export RNASEQ_FLOW_REFERENCE_LEVEL='${ref_level}'
    export RNASEQ_FLOW_PADJ_CUTOFF='${padj_cutoff}'
    export RNASEQ_FLOW_LFC_CUTOFF='${lfc_cutoff}'
    Rscript ${r_script} ${samplesheet} '${design}' ${gene_info} ${args}${counts_files}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        edger: \$(Rscript -e "library(edgeR); cat(as.character(packageVersion('edgeR')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir edger_output
    touch versions.yml
    """
}
