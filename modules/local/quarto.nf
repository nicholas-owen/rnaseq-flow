process QUARTO_REPORT {
    label 'process_single'
    // The rendering environment is built from the conda packages below. The
    // report needs the Quarto CLI plus R with
    // ggplot2/dplyr/tidyr/jsonlite and the interactive plotly + DT packages;
    // rocker/verse does not carry plotly/DT, so a Conda-built image is used.
    //
    // Quarto is pinned for reproducibility. The R packages are deliberately
    // left unpinned: they resolve correctly (plotly, DT and the rest are all
    // present and working) and over-constraining the environment only risks
    // solver conflicts. Pinning the whole environment belongs with publishing
    // a frozen image, which is what nf-core does: build once, push to a
    // registry, and reference it by digest rather than rebuilding per run.
    // r-heatmaply draws the interactive top-variable-gene heatmap with
    // dendrograms on both axes, which plotly alone cannot do. It pulls in
    // seriation/vegan/dendextend, so it is the largest single addition here.
    // Verified that heatmaply 1.6.0 works against the ggplot2 4.x this spec
    // resolves to -- that pairing has broken in the past, so if the report ever
    // starts failing in the heatmap chunk, check it first. The report falls back
    // to a plain geom_tile heatmap when the package is absent, so an older image
    // still renders.
    //
    // dart-sass is pinned below 2 because quarto does not pin it and the two
    // broke apart on 1 January 2027. Quarto's own theme SCSS calls
    // color.red(), which Dart Sass 2.0 removed, so a build that picked up
    // dart-sass 2.3.0 failed every render with "color.red() is no longer
    // supported" at theme compilation, after all 259 chunks had run.
    //
    // A later dart-sass is not an option, and this is not a matter of the
    // quarto version. quarto-cli issue 15536 is open with no released fix, and
    // 1.11.9, the newest there is, fails the same way. Quarto's own installers
    // bundle Dart Sass 1.x for this reason; a Conda install is exposed because
    // it uses the system one. The error is also not the whole of it: under
    // Dart Sass 2 the global red(), lighten() and darken() that Bootstrap and
    // the Bootswatch themes call are passed through into the CSS as literal
    // text with no error at all.
    //
    // 1.105.2 is the version the image carried while it worked. Sass deprecated
    // the per-channel functions in 1.79.0 and removed them in 2.0.0: with
    // colours now carrying a space (rgb, hsl, lab, oklch), "the red channel" no
    // longer names one thing, so color.channel($color, "red", $space: rgb)
    // replaced it.
    //
    // When that issue closes, move the pin to the 2.x the fix was tested
    // against rather than dropping it, take the quarto release carrying the
    // fix, re-freeze, and open a rendered report to look at. Chunk parsing
    // would not have caught this. working_docs/future_improvements.md has the
    // longer note.
    // Frozen image, built by Wave from the conda line under it. Frozen means it
    // stays pullable and its contents cannot change. Edit the spec and this
    // address is stale: scripts/freeze_images.sh mints the new one. The conda
    // line is what -profile conda resolves. See the wave block in nextflow.config.
    container 'community.wave.seqera.io/library/quarto_dart-sass_r-base_r-rmarkdown_pruned:0352a2fe9301b847'
    conda 'conda-forge::quarto=1.7.31 conda-forge::dart-sass=1.105.2 conda-forge::r-base=4.5.3 conda-forge::r-rmarkdown=2.31 conda-forge::r-knitr=1.51 conda-forge::r-ggplot2=4.0.3 conda-forge::r-dplyr=1.2.1 conda-forge::r-tidyr=1.3.2 conda-forge::r-jsonlite=2.0.0 conda-forge::r-plotly=4.12.1 conda-forge::r-dt=0.34.0 conda-forge::r-heatmaply=1.6.0'

    input:
    // Staged under its incoming name rather than a fixed one. MultiQC prefixes
    // its output with the `title:` from assets/multiqc_config.yml, so the
    // directory arrives as e.g. rnaseq-flow_multiqc_report_data -- and the .qmd
    // derives the report's filename from it to build the link. Pinning the
    // stage name to a literal threw that away and produced a dead link. The
    // .qmd finds the files inside it with a recursive search, so it never
    // depended on the name being fixed.
    path multiqc_data_dir
    path qmd_template
    // Staged under a fixed name so the .qmd can find it regardless of what the
    // incoming file is called. Records how the run was configured -- aligner,
    // references, gene sets -- none of which the report can otherwise know.
    path "run_manifest.json"
    // Inlined into the title block. Staged rather than referenced by path so
    // the report stays a single self-contained file.
    path "rnaseq-flow_logo.svg"
    path deseq2_dir       // deseq2_output/  (or [] when DE did not run)
    path edger_dir        // edger_output/   (or [] when DE did not run)
    path gsea_dir         // gsea_output/    (or [] when GSEA did not run)
    path gprofiler_dir    // gprofiler_output/ (or [] when gProfiler did not run)
    // rmats_output/ (or [] when rMATS did not run). One subdirectory per
    // contrast, each holding the ten *.MATS.{JC,JCEC}.txt result files the
    // splicing section reads. Staged whole rather than filtered to those files:
    // a `path` input takes the directory as it stands, and the .qmd selects
    // what it needs by name.
    path rmats_dir
    // The three optional isoform-level analyses, each [] when it did not run.
    // Staged whole like rmats_output/: each holds result CSVs, per-gene figures
    // and a reproduce/ folder, and the .qmd reads what it needs by name.
    //
    // All three can run and legitimately produce nothing. DTU needs a gene with
    // two or more annotated isoforms, and an annotation that has none at all
    // (Ensembl R64-1-1 yeast: 7127 genes, 7127 transcripts) makes the scripts
    // write header-only CSVs and exit 0. So an empty directory here is a
    // result, not a failure, and the report says so rather than showing a blank
    // table.
    path dtu_dir          // dtu_output/
    path diffsplice_dir   // diffsplice_output/
    path isoform_dir      // isoform_switch_output/

    output:
    path "analysis_report.html", emit: html
    path "versions.yml"        , emit: versions

    script:
    """
    # The Quarto CLI is a shell wrapper that execs a bundled Deno runtime and
    # calls out to pandoc, dart-sass, esbuild and typst. It expects the upstream
    # tarball layout (a tools/x86_64/ tree beside the binary), which the Conda
    # package does not use -- it installs those tools flat into bin/ and wires
    # the paths up in an activation script instead. Nextflow runs containers
    # without activating the Conda environment, so none of that is applied and
    # the wrapper dies looking for a bundled runtime that was never there:
    #   /opt/conda/bin/quarto: line 196: .../tools/x86_64/deno: No such file
    # Sourcing the package's own activation script sets QUARTO_DENO,
    # QUARTO_PANDOC, QUARTO_DART_SASS, QUARTO_SHARE_PATH and the rest to the
    # Conda locations. Only quarto.sh is sourced: the compiler activation
    # scripts alongside it reference CONDA_PREFIX unguarded, which trips the
    # `set -u` this pipeline runs its shells with.
    _quarto_activate="\$(dirname "\$(dirname "\$(command -v quarto)")")/etc/conda/activate.d/quarto.sh"
    if [ -r "\$_quarto_activate" ]; then
        . "\$_quarto_activate"
    fi

    # Keep Deno's and Quarto's caches inside the task directory: the container
    # runs as the invoking user, whose home is not writable in the image.
    export HOME="\$PWD"
    export XDG_CACHE_HOME="\$PWD/.cache"

    # Render the analysis report. The .qmd discovers multiqc_data.json and the
    # deseq2/edger/gsea/gprofiler/rmats/dtu/diffsplice/isoform_switch result
    # directories staged alongside it, and renders whichever sections it finds
    # data for.
    quarto render ${qmd_template} --output analysis_report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        r-base: \$(R --version | grep "R version" | sed 's/R version //;s/ (.*//')
    END_VERSIONS
    """

    stub:
    """
    touch analysis_report.html
    touch versions.yml
    """
}
