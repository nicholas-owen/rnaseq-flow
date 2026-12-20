#!/usr/bin/env Rscript

# Usage: Rscript dupradar.R <marked_bam> <gtf> <stranded> <paired> <threads> <prefix>
#
#   stranded  0 unstranded, 1 forward, 2 reverse (the featureCounts convention,
#             because dupRadar calls featureCounts through Rsubread)
#   paired    "paired" or "single"
#
# Separates PCR duplication from natural over-sequencing. A global duplication
# rate cannot: a highly expressed gene produces reads at the same coordinates
# for honest reasons. analyzeDuprates counts every gene twice, once over all
# reads and once ignoring those carrying the 0x400 flag, and the result is the
# duplication rate of each gene against its expression.
#
# The BAM must have had its duplicates MARKED (PICARD_MARKDUPLICATES), not
# removed. Without the flag every gene reads as zero duplication, which looks
# like a flawless library.

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 6) {
  stop("Usage: dupradar.R <marked_bam> <gtf> <stranded> <paired> <threads> <prefix>")
}

bam_file   <- args[1]
gtf_file   <- args[2]
stranded   <- as.integer(args[3])
paired_end <- identical(args[4], "paired")
threads    <- as.integer(args[5])
prefix     <- args[6]

library(dupRadar)

# Write one figure as both PNG and SVG.
#
# `draw` is a function of no arguments that renders the plot. It is called once
# per device, because a plot can only be written while its device is open: a
# ggplot object must be print()ed inside it, base and grid (pheatmap) plots are
# simply drawn.
#
# SVG is written with grDevices::svg() rather than ggsave(..., ".svg"):
# ggsave() delegates SVG to the svglite package, which none of the pipeline
# containers carry (verified on the DESeq2, edgeR and gProfiler images), while
# svg() needs only cairo, which all of them have. Both devices are given the
# same inch dimensions so the raster and vector copies are identical in layout.
#
# The SVG is what the Quarto report embeds: it is vector, so it stays sharp at
# any zoom. Note that cairo renders text as glyph outlines, not <text> elements
# -- so the labels are not selectable, searchable, or editable in Illustrator or
# Inkscape. That makes the file font-independent (it renders identically
# everywhere, with no substitution risk) at the cost of post-editing. Producing
# editable text would need the svglite package, which none of the pipeline
# containers carry; a user who wants it can swap the device in the reproduce
# script. The PNG is kept for pasting into email, slides and documents, and for
# anything that cannot consume SVG.
#
# NOTE: kept identical in deseq2.R and edger.R (as annotate_genes and
# draw_volcano already are). Edit both together.
# ---------------------------------------------------------------------------
FIG_RES <- 300   # px per inch for the raster copy. 300 is the usual journal minimum for halftone / combination figures. Affects the PNG only -- the SVG is vector, so resolution is meaningless there.

save_figure <- function(dir, name, draw, width = 7, height = 7) {
    png(file.path(dir, paste0(name, ".png")),
        width = width, height = height, units = "in", res = FIG_RES)
    draw()
    dev.off()
    svg(file.path(dir, paste0(name, ".svg")), width = width, height = height)
    draw()
    dev.off()
}

# ---------------------------------------------------------------------------
# reproduce/ : everything needed to redraw any figure here without rerunning
# the pipeline. This is the only reproduce/ folder in the pipeline with no .rds
# in it, because every dupRadar figure is drawn from one data frame -- the
# duplication matrix analyzeDuprates returns -- and there is no plot object to
# serialise.
#
# The parent/reproduce split follows the other result directories: the parent
# holds the intercept and slope as plain text so it opens by double-click, and
# the per-gene matrix is gzipped in here, which read.csv() handles
# transparently.
#
# dupRadar is per-sample where DESeq2 and edgeR are per-contrast, so each task
# writes its own reproduce/ and the module emits the files inside it, so they
# land side by side in one published folder. The three scripts are
# identical apart from the SAMPLE default, so the collision is benign, and
# SAMPLE is overridable by argument for any matrix in the folder.
# ---------------------------------------------------------------------------
REPRO_DIR <- "reproduce"
dir.create(REPRO_DIR, showWarnings = FALSE, recursive = TRUE)

# Write a data frame into reproduce/ as a gzipped CSV.
write_repro_csv <- function(df, name) {
    con <- gzfile(file.path(REPRO_DIR, paste0(name, ".csv.gz")), "w")
    on.exit(close(con))
    write.csv(df, con, row.names = FALSE)
}

# Deparse a value into source text: handles quoting, escaping and vectors.
emit_value <- function(x) paste(deparse(x), collapse = "\n")

# Deparse a live function into `name <- function(...) {...}`.
emit_function <- function(name, fn) {
    src    <- deparse(fn)
    src[1] <- paste0(name, " <- ", src[1])
    src
}

# file        path of the script to write
# description one-line summary for the header
# libraries   packages to attach (also reported as versions in the header)
# selectors   named list of the values that pick which figure to draw, e.g.
#             list(CONTRAST = c("A_vs_REF", "B_vs_REF")) or, where a figure is
#             indexed by more than one thing, list(CONTRAST = ..., DIRECTION =
#             c("UP", "DOWN")). Each becomes a constant defaulting to its first
#             value, overridable by positional command-line arguments in the
#             order given. NULL for a figure that is produced once per run.
# constants   named list emitted as the editable settings block, in order
# functions   named list of live functions to inline
# inputs      R expressions (as strings) evaluating to the files it reads
# body        the plotting code
write_repro_script <- function(file, description, libraries = character(0),
                               selectors = NULL, constants = list(),
                               functions = list(), inputs = character(0),
                               body = character(0)) {
    rule <- paste0("# ", strrep("-", 74))
    # Selector constants lead the settings block: they are what a reader changes
    # most often, so they should be the first thing under the heading.
    #
    # Every generated figure is prefixed, so a regenerated one is never mistaken
    # for the pipeline's own output. This matters because the settings above it
    # are editable: change a cutoff and the result is a different figure that
    # would otherwise carry the published figure's exact filename. Exposed as a
    # constant so anyone deliberately replacing a published figure can clear it.
    constants <- c(lapply(selectors, function(v) v[1]), constants,
                   list(OUTPUT_PREFIX = "repro_"))
    # Tolerant version lookup: an optional package (pheatmap) may be absent, and
    # failing to record a version must never abort the analysis task.
    vers <- c(paste0("R ", getRversion()),
              vapply(libraries, function(p)
                  paste0(p, " ", tryCatch(as.character(packageVersion(p)),
                                          error = function(e) "not installed")),
                  character(1)))

    out <- c(
        "#!/usr/bin/env Rscript",
        "#",
        paste0("# ", description),
        "#",
        "# Redraws this figure from the files in this folder. It does not rerun",
        "# the pipeline -- everything needed is here, so the folder can be copied",
        "# anywhere and still work.",
        "#",
        "# It reads its inputs from the working directory, so that must be the",
        "# folder this file is in.",
        "#",
        "#   From a terminal:",
        "#",
        "#     cd <the folder containing this script>",
        paste0("#     Rscript ", basename(file)),
        "#",
        "#   In RStudio: open this file, then",
        "#",
        "#     Session > Set Working Directory > To Source File Location",
        "#",
        "#   and click Source.")

    if (length(selectors)) {
        out <- c(out,
            "#",
            paste0("# To draw a different ",
                   paste(tolower(names(selectors)), collapse = " or "),
                   ", edit the settings below. From a terminal you can instead"),
            "# pass them as arguments, in this order (this does not apply when",
            "# sourcing the file in RStudio):",
            "#",
            paste0("#     Rscript ", basename(file), " ",
                   paste(vapply(selectors, function(v) v[1], character(1)),
                         collapse = " ")),
            "#",
            "# Values available in this folder. Copy a line over the matching",
            "# setting below:",
            "#")
        for (nm in names(selectors))
            out <- c(out, paste0("#     ", nm, " <- ",
                                 vapply(selectors[[nm]], emit_value, character(1))))
    }

    out <- c(out,
        "#",
        paste0("# Generated ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
               " by the rnaseq-flow pipeline."),
        paste0("# The published figure was drawn with: ", paste(vers, collapse = "; ")),
        "",
        rule,
        "# Settings -- edit these to adapt the figure.",
        rule)

    if (length(constants)) {
        pad <- max(nchar(names(constants)))
        out <- c(out, vapply(names(constants), function(n)
            paste0(formatC(n, width = -pad), " <- ", emit_value(constants[[n]])),
            character(1)))
    }

    out <- c(out, "", rule, "# No need to edit below here.", rule)

    if (length(libraries))
        out <- c(out, paste0("suppressMessages(library(", libraries, "))"))

    if (length(selectors)) {
        out <- c(out, "",
            "# Optional arguments override the settings above, in this order, so",
            "# the pipeline can drive this same script without editing it.",
            ".args <- commandArgs(trailingOnly = TRUE)")
        for (i in seq_along(selectors))
            out <- c(out, sprintf(
                "if (length(.args) >= %dL && nzchar(.args[%d])) %s <- .args[%d]",
                i, i, names(selectors)[i], i))
        out <- c(out, paste0(".SELECTORS <- ", emit_value(selectors)))
    }

    if (length(inputs)) {
        out <- c(out, "",
            "# Fail with something actionable rather than R's \"cannot open file\".",
            paste0(".inputs  <- c(", paste(inputs, collapse = ",\n              "), ")"),
            ".missing <- .inputs[!file.exists(.inputs)]",
            "if (length(.missing)) {",
            "    .msg <- paste0(\"cannot find: \", paste(.missing, collapse = \", \"),",
            "                   \"\\n  Run this script with the working directory set\",",
            "                   \" to its own folder.\")")
        if (length(selectors))
            out <- c(out,
            "    .msg <- paste0(.msg, \"\\n  Values available here:\")",
            "    for (.n in names(.SELECTORS))",
            "        .msg <- paste0(.msg, \"\\n    \", .n, \" : \",",
            "                       paste(.SELECTORS[[.n]], collapse = \", \"))")
        out <- c(out,
            "    stop(.msg, call. = FALSE)",
            "}")
    }

    # Provenance, fixed at generation time, plus the settings to record.
    out <- c(out, "",
        paste0(".SETTINGS  <- ", emit_value(names(constants))),
        paste0(".LIBS      <- ", emit_value(unname(libraries))),
        paste0(".PIPELINE  <- ", emit_value("rnaseq-flow")),
        paste0(".URL       <- ",
               emit_value("https://github.com/nicholas-owen/rnaseq-flow")),
        paste0(".GENERATED <- ",
               emit_value(format(Sys.time(), "%Y-%m-%d %H:%M:%S"))),
        paste0(".ORIGINAL  <- ", emit_value(paste(vers, collapse = "; "))))

    out <- c(out, "",
        "# Alongside each figure, record what was written, with which settings,",
        "# and where it came from -- so a figure that leaves this folder can",
        "# still be traced back and its settings checked.",
        "write_info <- function(base) {",
        "    .pad <- max(nchar(.SETTINGS))",
        "    vals <- vapply(.SETTINGS, function(n)",
        "        paste0(\"  \", formatC(n, width = -.pad), \" = \",",
        "               paste(deparse(get(n)), collapse = \"\")), character(1))",
        "    libs <- if (length(.LIBS))",
        "        vapply(.LIBS, function(p) paste0(\"  \", p, \" \",",
        "            tryCatch(as.character(packageVersion(p)),",
        "                     error = function(e) \"not installed\")), character(1))",
        "        else character(0)",
        "    writeLines(c(",
        "        paste0(\"Figure written : \", base, \".png\"),",
        "        paste0(\"                 \", base, \".svg\"),",
        "        paste0(\"Date           : \", format(Sys.time(), \"%Y-%m-%d %H:%M:%S\")),",
        "        \"\",",
        "        \"Settings used\",",
        "        vals,",
        "        \"\",",
        "        \"Regenerated with\",",
        "        paste0(\"  R \", getRversion()),",
        "        libs,",
        "        \"\",",
        "        \"Provenance\",",
        "        paste0(\"  Pipeline         : \", .PIPELINE),",
        "        paste0(\"  Repository       : \", .URL),",
        "        paste0(\"  Script generated : \", .GENERATED),",
        "        paste0(\"  Published figure drawn with : \", .ORIGINAL),",
        "        \"\",",
        "        \"This figure was regenerated from the published data by a\",",
        "        \"reproduce/ script. It is not the pipeline's own output: if the\",",
        "        \"settings above have been edited, it will differ from the\",",
        "        \"published figure of the same name in the parent folder.\"),",
        "        paste0(base, \".info.txt\"))",
        "}",
        "",
        "# Prefix the name, draw both formats, then write the .info.txt beside it.",
        "save_and_document <- function(name, draw, width = 7, height = 7) {",
        "    base <- paste0(OUTPUT_PREFIX, name)",
        "    save_figure(\".\", base, draw, width = width, height = height)",
        "    write_info(base)",
        "    message(\"wrote \", base, \".png, \", base, \".svg and \", base, \".info.txt\")",
        "    invisible(base)",
        "}")

    for (nm in names(functions))
        out <- c(out, "", emit_function(nm, functions[[nm]]))

    out <- c(out, "", body, "")
    writeLines(out, file)
    invisible(file)
}

# ---------------------------------------------------------------------------
# The measurement.
# ---------------------------------------------------------------------------
# One row per gene: counts with and without duplicates, the duplication rate,
# and expression as reads per kilobase. Everything below is drawn from this.
dm <- analyzeDuprates(bam_file, gtf_file, stranded, paired_end, threads)

# Only into reproduce/, gzipped. The parent folder is for reading and a matrix
# of one row per gene is not something anyone reads; the intercept below is.
write_repro_csv(dm, paste0(prefix, "_dup_matrix"))

# ---------------------------------------------------------------------------
# Figures.
# ---------------------------------------------------------------------------
save_figure(".", paste0(prefix, "_duprate_exp_dens"),
            function() duprateExpDensPlot(DupMat = dm))

save_figure(".", paste0(prefix, "_duprate_exp_boxplot"),
            function() duprateExpBoxplot(DupMat = dm))

save_figure(".", paste0(prefix, "_expression_hist"),
            function() expressionHist(DupMat = dm))

# ---------------------------------------------------------------------------
# The one number worth scanning across samples.
# ---------------------------------------------------------------------------
# duprateExpFit fits a logistic curve of duplication against log10 expression
# and returns exp() of its two coefficients. The intercept is therefore the odds
# of a read being a duplicate at 1 read per kilobase, not a percentage: 0.05 is
# a rate of 0.05 / 1.05, about 5%, and 1 is a rate of one half. It is published
# as dupRadar returns it, so it matches the "Int:" printed on the density plot.
#
# That is the artefact signal: duplication at the top of the expression range is
# expected, and duplication at the bottom of it is not.
#
# A tolerant fit, because it is a model over the per-gene matrix and a library
# with too few expressed genes cannot support one. A failed fit must not lose
# the figures and the matrix, which are the actual measurement.
#
# duprateExpFit wraps its glm() in try() and hands back the "try-error" object
# instead of raising, so tryCatch() alone never sees the failure and the first
# `$` on the result is what stops the task. Turn it back into an error here.
fit <- tryCatch({
                    f <- duprateExpFit(DupMat = dm)
                    if (inherits(f, "try-error")) stop(as.character(f))
                    f
                },
                error = function(e) {
                    message("duprateExpFit failed: ", conditionMessage(e))
                    list(intercept = NA_real_, slope = NA_real_)
                })

write.csv(data.frame(sample    = prefix,
                     intercept = fit$intercept,
                     slope     = fit$slope),
          paste0(prefix, "_dup_intercept.csv"), row.names = FALSE)

# MultiQC custom content. There is no native dupRadar module (MultiQC's module
# list has none), so the header below is what makes MultiQC pick this up, and
# generalstats puts it in the top table beside the alignment rate.
#
# The intercept only. The density curve is published as a figure rather than
# reconstructed here as a MultiQC line graph: drawing the curve outside
# dupRadar means re-implementing its fitted link function by hand, and a plot
# of the model that disagrees with the package's own is worse than no plot.
writeLines(c(
    "#id: dupradar",
    "#section_name: 'dupRadar'",
    "#description: \"Odds of a read being a duplicate at 1 read per kilobase, from",
    "#    the dupRadar fit. High values mean duplication that expression does not",
    "#    explain, which is the PCR artefact signature. Duplication at high",
    "#    expression is expected.\"",
    "#plot_type: 'generalstats'",
    "#pconfig:",
    "#    dupradar_intercept:",
    "#        title: 'dupInt'",
    "#        namespace: 'dupRadar'",
    "#        description: 'dupRadar intercept: odds of duplication at 1 read per kb'",
    "#        min: 0",
    "#        scale: 'RdYlGn-rev'",
    "#        format: '{:.3f}'",
    "Sample\tdupradar_intercept",
    paste0(prefix, "\t", ifelse(is.na(fit$intercept), "", fit$intercept))),
    paste0(prefix, "_dup_intercept_mqc.txt"))

# ---------------------------------------------------------------------------
# reproduce/ scripts, one per figure type.
# ---------------------------------------------------------------------------
for (fig in list(
        list(name = "duprate_exp_dens",
             desc = "dupRadar duplication rate against expression, as a density.",
             call = "duprateExpDensPlot(DupMat = dm)"),
        list(name = "duprate_exp_boxplot",
             desc = "dupRadar duplication rate binned by expression, as boxes.",
             call = "duprateExpBoxplot(DupMat = dm)"),
        list(name = "expression_hist",
             desc = "Distribution of per-gene expression behind the dupRadar fit.",
             call = "expressionHist(DupMat = dm)"))) {

    write_repro_script(
        file        = file.path(REPRO_DIR, paste0(fig$name, ".R")),
        description = fig$desc,
        libraries   = "dupRadar",
        selectors   = list(SAMPLE = prefix),
        constants   = list(WIDTH = 7, HEIGHT = 7, FIG_RES = FIG_RES),
        functions   = list(save_figure = save_figure),
        inputs      = 'paste0(SAMPLE, "_dup_matrix.csv.gz")',
        body        = c(
            '# The duplication matrix is the whole input: one row per gene, with',
            '# the counts and the expression the plot reads. read.csv() handles',
            '# the gzip transparently.',
            'dm <- read.csv(paste0(SAMPLE, "_dup_matrix.csv.gz"))',
            '',
            paste0('save_and_document(paste0(SAMPLE, "_', fig$name, '"),'),
            paste0('                  function() ', fig$call, ','),
            '                  width = WIDTH, height = HEIGHT)'))
}

message("reproduce/ written: ", paste(list.files(REPRO_DIR), collapse = ", "))
