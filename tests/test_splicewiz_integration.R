#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(
    sub("^--file=", "", script_arg[[1L]]),
    mustWork = TRUE
)))
workflow <- file.path(base, "scripts", "run_chek2_splicewiz.R")
builder <- file.path(base, "scripts", "build_splicewiz_reference.R")
invisible(parse(workflow))
invisible(parse(builder))
stopifnot(
    as.character(utils::packageVersion("SpliceWiz")) == "1.12.0",
    is.function(SpliceWiz::buildRef)
)
source(workflow)
stopifnot(parse_args(c("--plots-only", "--output-dir", "unused", "--variant-pos", "150"))$variant_pos == 150)
invalid_position <- tryCatch(parse_args(c("--plots-only", "--output-dir", "unused", "--variant-pos", "1.5")),
                             error = identity)
stopifnot(inherits(invalid_position, "error"))
plot_fixture <- function(label) ggplot2::ggplot(data.frame(x = c(1, 200), y = c(1, 2)),
    ggplot2::aes(x, y)) + ggplot2::geom_point() + ggplot2::labs(title = label)
combined <- combine_coverage_tracks(plot_fixture("coverage"), plot_fixture("exons"),
                                    plot_fixture("gene model"), plot_fixture("comparison"), 150)
stopifnot(identical(vapply(1:4, function(i) combined[[i]]$labels$title, character(1)),
                    c("coverage", "exons", "gene model", "comparison")))
for (i in 1:4) {
    data <- ggplot2::ggplot_build(combined[[i]])$data
    stopifnot(any(vapply(data, function(layer) "xintercept" %in% names(layer) &&
                             all(layer$xintercept == 150), logical(1))))
}
unmarked <- combine_coverage_tracks(plot_fixture("coverage"), plot_fixture("exons"),
                                     plot_fixture("gene model"), plot_fixture("comparison"))
stopifnot(!any(vapply(ggplot2::ggplot_build(unmarked[[1]])$data,
                      function(layer) "xintercept" %in% names(layer), logical(1))))
plot_file <- tempfile(fileext = ".png")
ggplot2::ggsave(plot_file, combined, width = 8, height = 8)
stopifnot(file.exists(plot_file), file.info(plot_file)$size > 0)
unlink(plot_file)

rscript <- file.path(R.home("bin"), "Rscript")
for (script in c(workflow, builder)) {
    output <- suppressWarnings(system2(
        rscript,
        c(shQuote(script), "--invalid-option"),
        stdout = TRUE,
        stderr = TRUE
    ))
    status <- attr(output, "status")
    stopifnot(!is.null(status), status != 0L)
}

source(file.path(base, "scripts", "clinical_core.R"))
scratch <- tempfile("splicewiz_process_test_")
dir.create(scratch)
child_error <- tryCatch(
    run_checked(
        rscript,
        c("-e", "quit(status=134)"),
        file.path(scratch, "child.out"),
        file.path(scratch, "child.err")
    ),
    error = identity
)
stopifnot(
    inherits(child_error, "error"),
    grepl("Command failed (134)", conditionMessage(child_error), fixed = TRUE),
    file.exists(file.path(scratch, "child.err"))
)
unlink(scratch, recursive = TRUE)

scratch <- tempfile("splicewiz_reference_test_")
dir.create(scratch)
fasta <- file.path(scratch, "genome.fa")
gtf <- file.path(scratch, "annotation.gtf")
output_dir <- file.path(scratch, "reference")
dir.create(output_dir)
writeLines(">chr1\nA", fasta)
writeLines("fixture", gtf)
sentinel <- file.path(output_dir, "keep.txt")
writeLines("do not overwrite", sentinel)
output <- suppressWarnings(system2(
    rscript,
    c(
        shQuote(builder),
        "--fasta", shQuote(fasta),
        "--gtf", shQuote(gtf),
        "--output-dir", shQuote(output_dir)
    ),
    stdout = TRUE,
    stderr = TRUE
))
stopifnot(
    !is.null(attr(output, "status")),
    attr(output, "status") != 0L,
    file.exists(sentinel),
    any(grepl("must be empty", output, fixed = TRUE))
)
unlink(scratch, recursive = TRUE)

cat("SpliceWiz integration checks passed.\n")
