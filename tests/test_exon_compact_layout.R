#!/usr/bin/env Rscript
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg[1L]), mustWork = TRUE)))
worker <- parse(file.path(base, "scripts", "exon_counts_worker.R"))
definition <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                         identical(x[[2L]], as.name("compact_dexseq_plot")), worker)
stopifnot(length(definition) == 1L)
eval(definition[[1L]])
tmp <- tempfile("compact_layout_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
original <- function(additionalAnnotation) {
    invisible(list(NULL, value = NULL))
    numberOfTrans <- length(additionalAnnotation)
    if (numberOfTrans > 0) {
        mat <- seq_len(3 + min(numberOfTrans, 40))
        hei <- c(8, 1, 1.5, rep(1.5, min(numberOfTrans, 40)))
    } else {
        mat <- 1:3
        hei <- c(5, 1, 1.5)
    }
    hei <- c(hei, 0.2)
    mat <- c(mat, length(mat) + 1)
    layout(matrix(mat), heights = hei)
    par(mar = c(0, 4, 0, 2))
    for (i in seq_len(3)) { plot.new(); plot.window(c(0, 10), c(0, 1)) }
    par(mar = c(1.5, 4, 0, 2))
    heights <- numeric()
    centers <- numeric()
    if (numberOfTrans > 0) {
        for (j in seq_along(additionalAnnotation)) {
            plot.new()
            plot.window(c(0, 10), c(0, 1))
            heights <- c(heights, par("pin")[2])
            centers <- c(centers, grconvertY(0.5, "user", "inches"))
            rect(1, 0, 9, 1, col = "darkred")
            mtext(additionalAnnotation[j], side = 2, line = 1, las = 2, cex = 0.8)
            if (j == 40) break
        }
        axis(1)
    }
    list(heights = heights, centers = centers, margins = par("mar"))
}
compact <- compact_dexseq_plot(original)
render <- function(fun, count, filename) {
    svg(filename, width = 13, height = 8 + count * 0.3)
    on.exit(dev.off())
    fun(if (count) paste0("J", seq_len(count)) else character())
}
old <- render(original, 8, file.path(tmp, "old.svg"))
new <- render(compact, 8, file.path(tmp, "new.svg"))
stopifnot(length(new$centers) == 8L,
          max(abs(diff(new$centers[1:7]))) < 0.35,
          mean(abs(diff(new$centers[1:7]))) < mean(abs(diff(old$centers[1:7]))) * 0.4,
          all(new$heights > 0), new$margins[1L] == 1.5,
          length(render(compact, 1, file.path(tmp, "one.svg"))$centers) == 1L,
          length(render(compact, 40, file.path(tmp, "forty.svg"))$centers) == 40L,
          length(render(compact, 0, file.path(tmp, "zero.svg"))$centers) == 0L)
bad <- function() { hei <- c(8, 1, 1.5, rep(1.6, min(numberOfTrans, 40))) }
error <- tryCatch(compact_dexseq_plot(bad), error = identity)
stopifnot(inherits(error, "error"), grepl("Unsupported DEXSeq layout", conditionMessage(error), fixed = TRUE))
cat("Compact DEXSeq layout tests passed\n")
