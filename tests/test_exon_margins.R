#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
worker <- parse(file.path(base, "scripts", "exon_counts_worker.R"))
definition <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                         identical(x[[2L]], as.name("adjust_exon_plot_margins")), worker)
stopifnot(length(definition) == 1L)
eval(definition[[1L]])
original <- function() {
    par(mar = c(2, 4, 4, 2))
    par(mar = c(0, 4, 0, 2))
    par(mar = c(1.5, 4, 0, 2))
}
adjusted <- adjust_exon_plot_margins(original)
calls <- as.list(body(adjusted))[-1L]
stopifnot(all(vapply(calls, function(x) identical(x[["mar"]][[3L]], 7), logical(1))))
error <- tryCatch(adjust_exon_plot_margins(function() par(mar = c(2, 4, 4, 2))), error = identity)
stopifnot(inherits(error, "error"), grepl("Unsupported DEXSeq margins", conditionMessage(error)))
cat("Exon margin tests passed\n")
