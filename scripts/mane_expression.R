#!/usr/bin/env Rscript
if (sys.nframe() == 0L) {
    script <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(script) != 1L) stop("Run with Rscript.")
    script_dir <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
} else {
    source_files <- Filter(function(x) is.character(x) && length(x) == 1L,
                           lapply(sys.frames(), function(frame) frame$ofile))
    if (!length(source_files)) stop("Cannot locate sourced mane_expression.R.")
    script_dir <- dirname(normalizePath(tail(source_files, 1L)[[1L]], mustWork = TRUE))
}
source(file.path(script_dir, "reference_core.R"))

read_mane_select <- function(gtf) {
    con <- file(gtf, "r")
    on.exit(close(con))
    records <- list()
    repeat {
        lines <- readLines(con, n = 50000L, warn = FALSE)
        if (!length(lines)) break
        lines <- lines[grepl('tag "MANE Select"', lines, fixed = TRUE)]
        if (!length(lines)) next
        fields <- strsplit(lines, "\t", fixed = TRUE)
        if (any(lengths(fields) != 9L)) stop_reference("Invalid MANE GTF record.")
        fields <- fields[vapply(fields, function(x) x[3L] == "transcript", logical(1))]
        if (!length(fields)) next
        attrs <- vapply(fields, `[[`, character(1), 9L)
        attribute <- function(name) {
            hits <- regmatches(attrs, regexec(paste0('(?:^|;[[:space:]]*)', name,
                                                       ' "([^"]+)"'), attrs, perl = TRUE))
            vapply(hits, function(x) if (length(x) == 2L) x[2L] else "", character(1))
        }
        records[[length(records) + 1L]] <- data.frame(
            transcript = attribute("transcript_id"), gene_id = attribute("gene_id"),
            gene_name = attribute("gene_name"), stringsAsFactors = FALSE)
    }
    if (!length(records)) stop_reference("No MANE Select transcript records found in GTF.")
    result <- unique(do.call(rbind, records))
    if (any(!grepl("^(NM|NR|XM|XR)_[0-9]+\\.[0-9]+$", result$transcript)) ||
        any(!nzchar(result$gene_id)) || anyDuplicated(result$transcript))
        stop_reference("Invalid or ambiguous MANE Select transcript records in GTF.")
    result$gene_name[!nzchar(result$gene_name)] <- result$gene_id[!nzchar(result$gene_name)]
    result
}

make_mane_expression <- function(args) {
    opt <- reference_options(args, c("--expression-dir", "--gtf", "--output-dir"),
                             c("--expression-dir", "--gtf", "--output-dir"))
    dir <- normalizePath(opt[["--expression-dir"]], mustWork = TRUE)
    status <- readLines(file.path(dir, "STATUS.txt"), warn = FALSE)
    if (!identical(status, "COMPLETE")) stop_reference("Expression reference is not complete.")
    provenance <- readLines(file.path(dir, "PROVENANCE.txt"), warn = FALSE)
    hash_line <- grep("^GTF MD5: [0-9a-f]{32}$", provenance, value = TRUE)
    gtf <- normalizePath(opt[["--gtf"]], mustWork = TRUE)
    gtf_hash <- unname(tools::md5sum(gtf))
    if (length(hash_line) != 1L || is.na(gtf_hash) ||
        sub("^GTF MD5: ", "", hash_line) != gtf_hash)
        stop_reference("GTF checksum does not match expression provenance.")
    expression_path <- file.path(dir, "transcript_expression.tsv")
    expression_hash <- unname(tools::md5sum(expression_path))
    if (is.na(expression_hash)) stop_reference("Cannot checksum expression table.")
    columns <- c("transcript", "gene_id", "gene_name", "nt_tx_n", "nt_tx_mean",
                 "nt_tx_median", "nt_tx_sd", "nt_tx_q25", "nt_tx_q75",
                 "nt_gene_mean", "nt_gene_fraction_ge_1_tpm", "nt_expression_indicator",
                 "puro_tx_n", "puro_tx_mean", "puro_tx_median", "puro_tx_sd",
                 "puro_tx_q25", "puro_tx_q75", "puro_gene_mean",
                 "puro_gene_fraction_ge_1_tpm", "puro_expression_indicator")
    expression <- read.delim(expression_path, check.names = FALSE, colClasses = "character",
                             quote = "", comment.char = "", na.strings = character())
    if (!all(columns %in% names(expression)) || anyDuplicated(names(expression)) ||
        !nrow(expression) || any(!nzchar(expression$transcript)) ||
        anyDuplicated(expression$transcript))
        stop_reference("Invalid expression table or missing required columns.")
    mane <- read_mane_select(gtf)
    idx <- match(mane$transcript, expression$transcript)
    matched <- !is.na(idx)
    if (any(expression$gene_id[idx[matched]] != mane$gene_id[matched]))
        stop_reference("MANE transcript gene IDs do not match expression table.")
    if (!any(matched)) stop_reference("No MANE Select transcripts match the expression table.")
    result <- data.frame(gene_id = mane$gene_id, gene_name = mane$gene_name,
                         transcript = mane$transcript,
                         expression_status = ifelse(matched, "matched", "not_in_expression"),
                         stringsAsFactors = FALSE)
    result <- cbind(result, expression[idx, columns[-(1:3)], drop = FALSE])
    result <- result[order(result$gene_name, result$transcript), , drop = FALSE]
    if (!identical(gtf_hash, unname(tools::md5sum(gtf))) ||
        !identical(expression_hash, unname(tools::md5sum(expression_path))))
        stop_reference("Input changed during MANE filtering.")
    out <- opt[["--output-dir"]]
    if (file.exists(out)) stop_reference("Output directory already exists: ", out)
    if (!dir.create(out, mode = "0700")) stop_reference("Cannot create output directory: ", out)
    writeLines("INCOMPLETE", file.path(out, "STATUS.txt"))
    write.table(result, file.path(out, "mane_select_expression.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    writeLines(c(paste("GTF MD5:", gtf_hash), paste("Expression table MD5:", expression_hash),
                 paste("MANE Select transcripts:", nrow(result)),
                 paste("Exact versioned transcript matches:", sum(matched)),
                 paste("Not in expression table:", sum(!matched)),
                 "MANE Select is defined by the GTF used for the expression reference, not necessarily the latest MANE release.",
                 "Unmatched transcripts have NA expression; no transcript-version substitution was performed.",
                 "Gene expression indicator is exploratory and does not establish splice-analysis suitability.",
                 "nt and puro from the same person are not independent biological replicates."),
               file.path(out, "PROVENANCE.txt"))
    writeLines("COMPLETE", file.path(out, "STATUS.txt"))
    cat("MANE Select: ", nrow(result), "; matched: ", sum(matched),
        "; not in expression: ", sum(!matched), "\n", sep = "")
}

if (sys.nframe() == 0L) make_mane_expression(commandArgs(trailingOnly = TRUE))
