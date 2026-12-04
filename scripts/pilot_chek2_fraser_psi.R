#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
    stop("Usage: Rscript pilot_chek2_fraser_psi.R PROJECT_DIR OUTPUT_DIR", call. = FALSE)
project <- normalizePath(args[[1L]], mustWork = TRUE)
output <- args[[2L]]
if (file.exists(output) || !dir.create(output))
    stop("Output directory must be new and writable: ", output, call. = FALSE)

if (as.character(utils::packageVersion("FRASER")) != "2.6.1")
    stop("Expected FRASER 2.6.1", call. = FALSE)
suppressPackageStartupMessages(library(FRASER))
suppressPackageStartupMessages(library(BiocParallel))

sample_ids <- c("patient_nt", "patient_puro", "pool_nt", "pool_puro")
manifest <- read.delim(file.path(project, "samples.tsv"), stringsAsFactors = FALSE)
conditions <- c("nt", "puro", "control_nt", "control_puro")
if (!all(c("condition", "region_bam") %in% names(manifest)) ||
    any(vapply(conditions, function(x) sum(manifest$condition == x, na.rm = TRUE) != 1L, logical(1))))
    stop("Expected exactly one region BAM per patient and pool condition", call. = FALSE)
files <- file.path(project, "BAM", basename(manifest$region_bam[match(conditions, manifest$condition)]))
if (any(!file.exists(files)) || any(!file.exists(paste0(files, ".bai"))))
    stop("A required BAM or BAM index is missing", call. = FALSE)
samples <- S4Vectors::DataFrame(
    sampleID = sample_ids, bamFile = files, strand = rep(2L, length(files)),
    pairedEnd = rep(TRUE, length(files)), row.names = sample_ids)

writeLines(c(
    "INCOMPLETE",
    "Exploratory region-BAM pilot; not a clinical result.",
    "Pools are read-weighted, not independent samples or an individual reference distribution.",
    "psi5 and psi3 describe splice-site usage, not exon-event PSI.",
    "Zero denominator is exported as NA. No outlier model or significance test was fitted."
), file.path(output, "STATUS.txt"))
fds <- FraserDataSet(colData = samples, workingDir = file.path(output, "cache"))
fds <- countRNAData(fds, filter = FALSE, BPPARAM = SerialParam())
fds <- calculatePSIValues(fds, types = c("psi5", "psi3"), BPPARAM = SerialParam())

for (type in c("psi5", "psi3")) {
    counts <- as.matrix(K(fds, type))
    totals <- as.matrix(N(fds, type))
    values <- as.matrix(assay(fds, type = "j", type))
    ranges <- rowRanges(fds, type = type)
    if (!identical(dim(counts), dim(totals)) ||
        !identical(dim(counts), dim(values)) || length(ranges) != nrow(counts) ||
        !identical(colnames(counts), sample_ids))
        stop("Unexpected FRASER count or sample dimensions", call. = FALSE)
    available <- is.finite(totals) & totals > 0
    if (any(counts[available] < 0 | counts[available] > totals[available]) ||
        any(!is.finite(values[available])) ||
        any(abs(values[available] - counts[available] / totals[available]) > 1e-8))
        stop("Invalid FRASER PSI/count relationship for ", type, call. = FALSE)
    values[!available] <- NA_real_
    table <- do.call(rbind, lapply(seq_along(sample_ids), function(i) {
        data.frame(sample = sample_ids[[i]], chrom = as.character(seqnames(ranges)),
            start_1based = start(ranges), end_1based = end(ranges),
            strand = as.character(strand(ranges)), numerator = counts[, i],
            denominator = totals[, i], psi = values[, i])
    }))
    write.table(table, file.path(output, paste0(type, ".tsv")), sep = "\t",
                row.names = FALSE, quote = FALSE, na = "NA")
}
writeLines(c(
    "COMPLETE - exploratory region-BAM pilot; not clinically validated.",
    "Pools are read-weighted and are not an individual reference distribution.",
    "psi5/psi3 are junction splice-site metrics, not exon-event PSI.",
    "Zero denominator is NA; no outlier model or significance test was fitted."
), file.path(output, "STATUS.txt"))
cat("FRASER pilot complete: ", output, "\n", sep = "")
