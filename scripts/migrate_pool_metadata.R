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
