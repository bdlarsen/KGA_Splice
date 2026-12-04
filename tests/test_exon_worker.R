#!/usr/bin/env Rscript
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg[1L]), mustWork = TRUE)))
worker <- file.path(base, "scripts", "exon_counts_worker.R")
for (pkg in c("DEXSeq", "DESeq2", "GenomicRanges", "IRanges"))
    if (!requireNamespace(pkg, quietly = TRUE)) stop(paste("Required package missing:", pkg))
tmp <- tempfile("kga_dexseq_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
bams <- file.path(tmp, c("patient.bam", "reference.bam"))
stopifnot(all(file.create(bams)))
manifest <- file.path(tmp, "manifest.tsv")

run_worker <- function(strand, marked, counts = matrix(c(10L, 3L, 5L, 7L), nrow = 2L),
                       sample_names = c("patient", "reference")) {
    write.table(data.frame(sample = sample_names, bam = bams),
                manifest, sep = "\t", quote = FALSE, row.names = FALSE)
    metadata <- data.frame(bin_id = c("GENE:E002", "GENE:E001"),
        seqnames = "chr17", start = c(201L, 101L), end = c(250L, 150L),
        strand = strand, transcripts = "NM_1.1")
    marked_path <- file.path(tmp, "marked.rds")
    saveRDS(marked, marked_path)
    figure <- file.path(tmp, "plot.svg")
    result <- file.path(tmp, "counts.rds")
    gtf <- file.path(tmp, "selected.gtf")
    writeLines(paste("chr17", "test", "exon", c(101, 201), c(150, 250), ".", strand, ".",
                     'gene_id "GENE"; transcript_id "NM_1.1";', sep = "\t"), gtf)
    env <- new.env(parent = globalenv())
    env$commandArgs <- function(trailingOnly = FALSE) {
        stopifnot(trailingOnly)
        c("mock_exon.R", gtf, "GENE", manifest, result, figure, marked_path, "NM_1.1")
    }
    env$source <- function(file, local, ...) {
        stopifnot(identical(file, "mock_exon.R"), isTRUE(local))
        assign("standardized_exon_counts", function(...) list(counts = counts, metadata = metadata),
               envir = env)
    }
    base::source(worker, local = env)
    saved <- readRDS(result)
    stopifnot(file.info(figure)$size > 1000L,
              identical(saved$metadata$bin_id, if (strand == "+") c("GENE:E001", "GENE:E002") else c("GENE:E002", "GENE:E001")),
              identical(saved$metadata$exon_number, if (strand == "+") 1:2 else 2:1),
              identical(colnames(saved$counts), sample_names),
              identical(unname(saved$counts), unname(counts[2:1, , drop = FALSE])))
    svg <- xml2::read_xml(figure)
    bars <- xml2::xml_find_all(svg, paste0(
        ".//*[local-name()='path' and (translate(@fill,' ','')='rgb(54.509804%,0%,0%)' or ",
        "contains(concat(';',translate(@style,' ',''),';'),';fill:rgb(54.509804%,0%,0%);'))]"))
    stopifnot(length(bars) == 0L)
}
empty <- data.frame(chrom = character(), intron_start_0 = integer(),
    intron_end_0 = integer(), junction_id = character(), highlight = character())
marked <- data.frame(chrom = c("chr17", "chr17"), intron_start_0 = c(150L, 160L),
    intron_end_0 = c(200L, 190L), junction_id = c("J23", "J24"),
    highlight = c("candidate", "near_variant"))
run_worker("+", empty)
run_worker("-", marked)
run_worker("-", marked, sample_names = c("Patient nt", "Ctl 1"))
cat("DEXSeq exon worker tests passed\n")
