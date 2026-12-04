#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
worker <- parse(file.path(base, "scripts", "exon_counts_worker.R"))
definition <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                         identical(x[[2L]], as.name("selected_exon_metadata")), worker)
stopifnot(length(definition) == 1L)
eval(definition[[1L]])
gtf <- tempfile(fileext = ".gtf")
on.exit(unlink(gtf))
make_gtf <- function(strand, transcript = "NM_1.1") {
    writeLines(paste("chr1", "test", "exon", c(10, 30), c(20, 40), ".", strand, ".",
                     paste0('gene_id "G"; transcript_id "', transcript, '";'), sep = "\t"), gtf)
}
metadata <- data.frame(bin_id = c("G:E001", "G:E002"), seqnames = "chr1",
                       start = c(10L, 30L), end = c(20L, 40L),
                       strand = "+", transcripts = "NM_1.1")
make_gtf("+")
plus <- selected_exon_metadata(metadata, gtf, "NM_1.1", "G")
stopifnot(identical(plus$exon_number, 1:2), identical(plus$bin_id, c("G:E001", "G:E002")))
make_gtf("-")
metadata$strand <- "-"
minus <- selected_exon_metadata(metadata, gtf, "NM_1.1", "G")
stopifnot(identical(minus$exon_number, 2:1), identical(minus$bin_id, c("G:E002", "G:E001")))
bad <- metadata
bad$end[1L] <- 19L
error <- tryCatch(selected_exon_metadata(bad, gtf, "NM_1.1", "G"), error = identity)
stopifnot(inherits(error, "error"), grepl("complete selected transcript exons", conditionMessage(error)))
error <- tryCatch(selected_exon_metadata(metadata, gtf, "NM_other", "G"), error = identity)
stopifnot(inherits(error, "error"), grepl("only the selected transcript", conditionMessage(error)))
cat("Selected transcript exon tests passed\n")
