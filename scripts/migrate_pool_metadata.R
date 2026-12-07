#!/usr/bin/env Rscript

script_dir <- if (sys.nframe() == 0L) {
    dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]),
                          mustWork = TRUE))
} else dirname(normalizePath(sys.frame(1L)$ofile, mustWork = TRUE))
source(file.path(script_dir, "clinical_core.R"))
source(file.path(script_dir, "pool_counts_core.R"))

validate_migrated_pool <- function(pool_dir, counts_dir, condition) {
    pool <- inspect_matched_pool(file.path(pool_dir, condition), condition, character())
    counts <- file.path(counts_dir, condition)
    inv <- readRDS(file.path(counts, "inventory.rds"))
    if (!is.data.frame(inv) || !nrow(inv) || !"chrom" %in% names(inv))
        stop("Invalid pool count inventory.", call. = FALSE)
    for (chrom in inv$chrom)
        read_pool_counts_region(counts, pool, chrom, 1, 1)
    pool
}

relocate_staged_pool <- function(source_pools, source_counts, destination, manifest, condition) {
    old_pool <- validate_migrated_pool(source_pools, source_counts, condition)
    new_dir <- file.path(destination, "pools", "reads", condition)
    count_dir <- file.path(destination, "pools", "junction_counts", condition)
    new_pool <- inspect_matched_pool(new_dir, condition, character())
    old_paths <- readLines(old_pool$input_list, warn = FALSE)
    if (!identical(old_paths, readLines(new_pool$input_list, warn = FALSE)) ||
        !identical(old_pool$input_list_md5, new_pool$input_list_md5))
        stop("Copied pool input list differs from source.", call. = FALSE)
    merge_file <- file.path(new_dir, "merge_inputs.txt")
    if (!file.exists(merge_file) ||
        !identical(old_paths, readLines(merge_file, warn = FALSE)))
        stop("Pool merge input list differs from its input provenance.", call. = FALSE)
    if (!all(c("sample_id", "condition", "pool_bam") %in% names(manifest)) ||
        anyNA(manifest[c("sample_id", "condition", "pool_bam")]) ||
        anyDuplicated(manifest$sample_id) || anyDuplicated(manifest$pool_bam) ||
        any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", manifest$sample_id)))
        stop("Invalid staged sample manifest.", call. = FALSE)
    records <- manifest[manifest$condition == condition, , drop = FALSE]
    index <- match(old_paths, records$pool_bam)
    if (anyNA(index) || anyDuplicated(index) || nrow(records) != length(old_paths))
        stop("Pool inputs do not match the staged cohort.", call. = FALSE)
    new_inputs <- vapply(records$sample_id[index], function(id) {
        path <- file.path(destination, "samples", id, "visualization", "subsample", "subsample.bam")
        if (!file.exists(path) || !file.exists(paste0(path, ".bai")))
            stop("Staged sample BAM or index missing.", call. = FALSE)
        normalizePath(path, mustWork = TRUE)
    }, character(1), USE.NAMES = FALSE)
    if (anyDuplicated(new_inputs)) stop("Duplicated staged pool inputs.", call. = FALSE)
    check_equal <- function(left, right) {
        before <- file.info(left)[, c("size", "mtime"), drop = FALSE]
        hashes <- unname(tools::md5sum(c(left, right)))
        after <- file.info(left)[, c("size", "mtime"), drop = FALSE]
        if (anyNA(before) || anyNA(hashes) || hashes[1L] != hashes[2L] ||
            !identical(before, after))
            stop("Copied BAM differs from source or source changed.", call. = FALSE)
    }
    check_equal(old_pool$bam, new_pool$bam)
    for (i in seq_along(old_paths)) {
        check_equal(old_paths[i], new_inputs[i])
        check_equal(paste0(old_paths[i], ".bai"), paste0(new_inputs[i], ".bai"))
    }
    metadata <- file.path(count_dir, "metadata.rds")
    old_metadata <- file.path(source_counts, condition, "metadata.rds")
    if (!identical(unname(tools::md5sum(metadata)), unname(tools::md5sum(old_metadata))))
        stop("Copied pool counts metadata differs from source.", call. = FALSE)
    inv <- readRDS(file.path(count_dir, "inventory.rds"))
    if (!is.data.frame(inv) || !nrow(inv) || !"chrom" %in% names(inv))
        stop("Invalid copied pool count inventory.", call. = FALSE)
    for (chrom in inv$chrom) read_pool_counts_region(count_dir, old_pool, chrom, 1, 1)
    provenance <- file.path(destination, "provenance", "pool_relocation", condition)
    if (!dir.create(provenance, recursive = TRUE, showWarnings = FALSE))
        stop("Cannot create unique pool relocation provenance.", call. = FALSE)
    originals <- c(file.path(new_dir, "input_bams.txt"), file.path(new_dir, "inputs.tsv"),
                   merge_file, metadata)
    if (!all(file.copy(originals, provenance, overwrite = FALSE)) ||
        !identical(unname(tools::md5sum(originals)),
                   unname(tools::md5sum(file.path(provenance, basename(originals))))))
        stop("Cannot preserve original pool provenance.", call. = FALSE)
    inputs <- read.delim(file.path(new_dir, "inputs.tsv"), colClasses = "character",
                         check.names = FALSE, quote = "", comment.char = "", na.strings = character())
    inputs$input_bam <- new_inputs
    writeLines(new_inputs, file.path(new_dir, "input_bams.txt"))
    writeLines(new_inputs, merge_file)
    write.table(inputs, file.path(new_dir, "inputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    updated <- inspect_matched_pool(new_dir, condition, character())
    info <- file.info(updated$bam)
    meta <- readRDS(metadata)
    meta$pool_bam <- updated$bam
    meta$input_list_md5 <- updated$input_list_md5
    meta$size <- info$size
    meta$modified <- as.numeric(info$mtime)
    saveRDS(meta, metadata)
    write.table(data.frame(sample_id = records$sample_id[index], old_input = old_paths,
                           new_input = new_inputs, stringsAsFactors = FALSE),
                file.path(provenance, "input_mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    validate_migrated_pool(file.path(destination, "pools", "reads"),
                           file.path(destination, "pools", "junction_counts"), condition)
    validate_migrated_pool(source_pools, source_counts, condition)
    invisible(updated)
}

run_pool_metadata_migration <- function(args) {
    if (length(args) != 4L || !args[1L] %in% c("check", "relocate", "rebind"))
        stop("Usage: migrate_pool_metadata.R check|relocate|rebind SOURCE_POOL SOURCE_COUNTS DESTINATION",
             call. = FALSE)
    for (condition in c("nt", "puro")) {
        if (args[1L] == "rebind") {
            pool <- inspect_matched_pool(file.path(args[2L], condition), condition, character())
            counts <- file.path(args[3L], condition)
            metadata_path <- file.path(counts, "metadata.rds")
            original_path <- file.path(counts, "metadata.original.rds")
            meta <- readRDS(metadata_path)
            original <- if (file.exists(original_path)) readRDS(original_path) else meta
            bam_info <- file.info(pool$bam)
            if (!is.list(original) || !identical(original$condition, pool$condition) ||
                !identical(original$input_list_md5, pool$input_list_md5) ||
                length(original$size) != 1L || is.na(bam_info$size) ||
                !identical(as.numeric(original$size), as.numeric(bam_info$size)))
                stop("Pool counts cannot be rebound: BAM size or input provenance differs: ", condition,
                     call. = FALSE)
            if (!file.exists(original_path) && !file.copy(metadata_path, original_path))
                stop("Cannot preserve original pool metadata: ", original_path, call. = FALSE)
            meta$pool_bam <- pool$bam
            meta$condition <- pool$condition
            meta$input_list_md5 <- pool$input_list_md5
            meta$size <- bam_info$size
            meta$modified <- as.numeric(bam_info$mtime)
            saveRDS(meta, metadata_path)
            validate_migrated_pool(args[2L], args[3L], condition)
            next
        }
        old_pool <- validate_migrated_pool(args[2L], args[3L], condition)
        if (args[1L] != "relocate") next
        new_pools <- file.path(args[4L], "pools", "reads")
        new_counts <- file.path(args[4L], "pools", "junction_counts")
        new_pool <- inspect_matched_pool(file.path(new_pools, condition), condition, character())
        old_info <- file.info(old_pool$bam)
        new_info <- file.info(new_pool$bam)
        if (is.na(old_info$size) || is.na(old_info$mtime) ||
            is.na(new_info$size) || is.na(new_info$mtime) ||
            old_info$size != new_info$size ||
            !identical(old_pool$input_list_md5, new_pool$input_list_md5))
            stop("Copied pool size or input provenance differs.", call. = FALSE)
        metadata_path <- file.path(new_counts, condition, "metadata.rds")
        original_path <- file.path(new_counts, condition, "metadata.original.rds")
        if (file.exists(original_path) || !file.copy(metadata_path, original_path))
            stop("Cannot preserve original pool metadata.", call. = FALSE)
        meta <- readRDS(metadata_path)
        meta$pool_bam <- new_pool$bam
        meta$size <- new_info$size
        meta$modified <- as.numeric(new_info$mtime)
        saveRDS(meta, metadata_path)
        validate_migrated_pool(new_pools, new_counts, condition)
    }
    cat("Pool metadata checks passed:", args[1L], "\n")
}

if (sys.nframe() == 0L) run_pool_metadata_migration(commandArgs(trailingOnly = TRUE))
