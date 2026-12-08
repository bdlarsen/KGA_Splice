#!/usr/bin/env Rscript

script_dir <- if (sys.nframe() == 0L) {
    script <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(script) != 1L) stop("Run with Rscript.")
    dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
} else dirname(normalizePath(sys.frame(1L)$ofile, mustWork = TRUE))
source(file.path(script_dir, "reference_bank.R"))
source(file.path(script_dir, "migrate_pool_metadata.R"))

check_consolidation <- function(args) {
    options <- c("--original-bank", "--subsample-bank", "--subsample-provenance",
                 "--expression", "--pool-dir", "--pool-counts")
    opt <- reference_options(args, options, options)
    original <- normalizePath(opt[["--original-bank"]], mustWork = TRUE)
    subsampled <- normalizePath(opt[["--subsample-bank"]], mustWork = TRUE)
    provenance <- normalizePath(opt[["--subsample-provenance"]], mustWork = TRUE)
    expression <- normalizePath(opt[["--expression"]], mustWork = TRUE)
    pools <- normalizePath(opt[["--pool-dir"]], mustWork = TRUE)
    counts <- normalizePath(opt[["--pool-counts"]], mustWork = TRUE)

    if (!identical(readLines(file.path(expression, "STATUS.txt"), warn = FALSE), "COMPLETE"))
        stop_reference("Expression reference is not complete.")
    status <- readLines(file.path(provenance, "STATUS.txt"), warn = FALSE)
    if (!length(status) || !startsWith(status[1L], "COMPLETE"))
        stop_reference("Copied subsample provenance is not complete.")
    original_samples <- bank_samples(original)
    subsample_samples <- bank_samples(subsampled)
    for (x in list(original_samples, subsample_samples)) {
        if (!nrow(x) || anyNA(x[c("sample_id", "person_id", "condition", "bam")]) ||
            anyDuplicated(x$sample_id) || anyDuplicated(x[c("person_id", "condition")]))
            stop_reference("Invalid or duplicate bank sample identity.")
        invisible(lapply(x$sample_id, reference_id, "sample_id"))
        invisible(lapply(x$person_id, reference_id, "person_id"))
    }
    if (!identical(readRDS(file.path(original, "sequence_dictionary.rds")),
                   readRDS(file.path(subsampled, "sequence_dictionary.rds"))))
        stop_reference("Individual bank sequence dictionaries differ.")
    original_manifest <- read_bank_manifest(file.path(provenance, "original_bank_manifest.tsv"))
    copied_manifest <- read_bank_manifest(file.path(provenance, "pool_manifest.tsv"))
    results <- read.delim(file.path(provenance, "results.tsv"), colClasses = "character",
                          quote = "", comment.char = "", check.names = FALSE,
                          na.strings = character())
    if (!identical(names(results), c("status", "input_bam", "output_bam")) ||
        !nrow(results) || anyNA(results) || any(!nzchar(as.matrix(results))) ||
        anyDuplicated(results$input_bam) || anyDuplicated(results$output_bam))
        stop_reference("Invalid subsampling results provenance.")
    expr <- read.delim(file.path(expression, "manifest.tsv"), colClasses = "character",
                       check.names = FALSE, quote = "", comment.char = "", na.strings = character())
    fields <- c("sample_id", "condition", "pool_bam", "quant_sf", "quant_md5", "original_bam")
    if (!identical(names(expr), fields) || !nrow(expr) || anyNA(expr) ||
        any(!nzchar(as.matrix(expr))) || anyDuplicated(expr$sample_id) ||
        anyDuplicated(expr$pool_bam) || anyDuplicated(expr$original_bam) ||
        any(!grepl("^[0-9a-f]{32}$", expr$quant_md5)))
        stop_reference("Invalid expression manifest or missing original BAM provenance.")
    invisible(lapply(expr$sample_id, reference_id, "sample_id"))
    expr$condition <- reference_condition(expr$condition)
    cohort <- expr$sample_id
    for (x in list(original_samples, subsample_samples, original_manifest, copied_manifest))
        if (!setequal(cohort, x$sample_id))
            stop_reference("Cohort sample IDs differ between inputs.")
    a <- original_samples[match(cohort, original_samples$sample_id), , drop = FALSE]
    b <- subsample_samples[match(cohort, subsample_samples$sample_id), , drop = FALSE]
    m <- original_manifest[match(cohort, original_manifest$sample_id), , drop = FALSE]
    c <- copied_manifest[match(cohort, copied_manifest$sample_id), , drop = FALSE]
    if (any(a$person_id != b$person_id | a$person_id != m$person_id | a$person_id != c$person_id) ||
        any(a$condition != b$condition | a$condition != m$condition | a$condition != c$condition |
            a$condition != expr$condition) ||
        any(a$bam != expr$original_bam) || any(b$bam != m$bam))
        stop_reference("Sample identity, condition or original BAM provenance disagrees.")
    for (i in seq_along(cohort)) {
        expected_bam <- file.path(provenance, "samples", basename(dirname(c$bam[i])), "subsample.bam")
        result_row <- match(m$bam[i], results$output_bam)
        if (is.na(result_row) || results$status[result_row] != "COMPLETE" ||
            results$input_bam[result_row] != expr$original_bam[i])
            stop_reference("Subsample results do not match original BAM provenance for sample: ", cohort[i])
        if (!file.exists(expected_bam) ||
            normalizePath(expected_bam, mustWork = TRUE) != normalizePath(expr$pool_bam[i], mustWork = TRUE) ||
            basename(dirname(m$bam[i])) != basename(dirname(c$bam[i])))
            stop_reference("Copied subsample does not match pool provenance for sample: ", cohort[i])
        input <- read.delim(file.path(dirname(expected_bam), "input.tsv"), colClasses = "character",
                            quote = "", comment.char = "", check.names = FALSE)
        if (!identical(readLines(file.path(dirname(expected_bam), "STATUS.txt"), warn = FALSE), "COMPLETE") ||
            nrow(input) != 1L || !all(c("bam", "target", "seed", "filters") %in% names(input)) ||
            anyNA(input[c("bam", "target", "seed", "filters")]) ||
            input$bam != expr$original_bam[i] || input$target != "20000000" ||
            input$seed != "100" || input$filters != "-F 0x904 -q 20" ||
            !file.exists(paste0(expected_bam, ".bai")))
            stop_reference("Subsample metadata or index is incomplete for sample: ", cohort[i])
        quant <- file.path(expression, "samples", paste0(cohort[i], ".quant.sf"))
        md5 <- unname(tools::md5sum(quant))
        if (is.na(md5) || md5 != expr$quant_md5[i])
            stop_reference("Copied quantification checksum differs for sample: ", cohort[i])
    }
    for (condition in c("nt", "puro")) {
        pool <- validate_migrated_pool(pools, counts, condition)
        if (!setequal(readLines(pool$input_list, warn = FALSE), expr$pool_bam[expr$condition == condition]))
            stop_reference("Expression cohort differs from pool inputs: ", condition)
    }
    bank_sample_metrics(original, a)
    bank_sample_metrics(subsampled, b)
    if (!file.exists(file.path(expression, "transcript_expression.tsv")))
        stop_reference("Expression summary is missing.")
    cat("Read-only checks passed for", length(cohort), "samples:",
        sum(expr$condition == "nt"), "nt and", sum(expr$condition == "puro"), "puro.\n")
    cat("Both junction banks, pool count inventories and copied quantification checksums were checked.\n")
    cat("Use full-input junctions for individual comparisons; subsamples and pools support visualization and exploratory pooled analyses.\n")
    cat("This is not a migration, BAM checksum comparison, biological QC or clinical validation.\n")
    invisible(TRUE)
}

if (sys.nframe() == 0L) check_consolidation(commandArgs(trailingOnly = TRUE))
