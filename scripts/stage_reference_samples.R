#!/usr/bin/env Rscript

script_dir <- if (sys.nframe() == 0L) {
    script <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(script) != 1L) stop("Run with Rscript.")
    dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
} else dirname(normalizePath(sys.frame(1L)$ofile, mustWork = TRUE))
source(file.path(script_dir, "check_reference_consolidation.R"))

stage_reference_samples <- function(args) {
    old_umask <- Sys.umask("0077")
    on.exit(Sys.umask(old_umask), add = TRUE)
    inputs <- c("--original-bank", "--subsample-bank", "--subsample-provenance",
                "--expression", "--pool-dir", "--pool-counts")
    opt <- reference_options(args, c(inputs, "--output-dir", "--legacy-root", "--gtf"),
                             c(inputs, "--output-dir"))
    complete_mode <- !is.null(opt[["--legacy-root"]]) && !is.null(opt[["--gtf"]])
    if (xor(is.null(opt[["--legacy-root"]]), is.null(opt[["--gtf"]])))
        stop_reference("--legacy-root and --gtf must be provided together.")
    paths <- lapply(opt[inputs], normalizePath, winslash = "/", mustWork = TRUE)
    if (complete_mode) {
        paths[["--legacy-root"]] <- normalizePath(opt[["--legacy-root"]], winslash = "/", mustWork = TRUE)
        paths[["--gtf"]] <- normalizePath(opt[["--gtf"]], winslash = "/", mustWork = TRUE)
        if (!dir.exists(paths[["--legacy-root"]]) || dir.exists(paths[["--gtf"]]))
            stop_reference("Invalid legacy root or GTF.")
    }
    out_arg <- opt[["--output-dir"]]
    if (file.exists(out_arg) || dir.exists(out_arg))
        stop_reference("Output directory already exists: ", out_arg)
    parent <- normalizePath(dirname(out_arg), winslash = "/", mustWork = TRUE)
    output_name <- basename(out_arg)
    if (!grepl("^bank_v1\\.[A-Za-z0-9_-]+$", output_name))
        stop_reference("Output directory name must be bank_v1 followed by a unique suffix.")
    out <- file.path(parent, output_name)
    overlaps <- function(a, b) a == b || startsWith(a, paste0(b, "/")) ||
        startsWith(b, paste0(a, "/"))
    if (any(vapply(paths, function(path) overlaps(out, path), logical(1))))
        stop_reference("Output and input directories must not overlap.")

    check_consolidation(unlist(Map(function(name, value) c(name, value), inputs, paths[inputs]),
                               use.names = FALSE))
    for (bank in paths[c("--original-bank", "--subsample-bank")]) {
        settings <- file.path(bank, "settings.rds")
        if (!file.exists(settings) || dir.exists(settings))
            stop_reference("Missing bank settings: ", settings)
        readRDS(settings)
    }
    if (complete_mode) {
        provenance <- readLines(file.path(paths[["--expression"]], "PROVENANCE.txt"), warn = FALSE)
        hash_line <- grep("^GTF MD5: [0-9a-f]{32}$", provenance, value = TRUE)
        gtf_md5 <- unname(tools::md5sum(paths[["--gtf"]]))
        if (length(hash_line) != 1L || is.na(gtf_md5) ||
            sub("^GTF MD5: ", "", hash_line) != gtf_md5)
            stop_reference("GTF checksum does not match expression provenance.")
    }
    expr <- read.delim(file.path(paths[["--expression"]], "manifest.tsv"),
                       colClasses = "character", check.names = FALSE,
                       quote = "", comment.char = "", na.strings = character())
    original <- bank_samples(paths[["--original-bank"]])
    original <- original[match(expr$sample_id, original$sample_id), , drop = FALSE]
    if (!dir.create(out, mode = "0700")) stop_reference("Cannot create new output directory: ", out)
    writeLines("INCOMPLETE - sample staging did not finish.", file.path(out, "STATUS.txt"))
    if (complete_mode) writeLines("Consolidated full-input junction bank; immutable.",
                                  file.path(out, "CONSOLIDATED_BANK.txt"))
    inventory <- list()
    make_dir <- function(path) {
        if (!dir.create(path, recursive = TRUE, showWarnings = FALSE, mode = "0700") &&
            !dir.exists(path)) stop_reference("Cannot create output directory: ", path)
    }
    copy_file <- function(source, target) {
        link <- Sys.readlink(source)
        if (is.na(link) || nzchar(link) || !file.exists(source) || dir.exists(source))
            stop_reference("Missing or unsupported source file: ", source)
        make_dir(dirname(target))
        if (file.exists(target) || dir.exists(target))
            stop_reference("Destination already exists: ", target)
        before <- file.info(source)[, c("size", "mtime"), drop = FALSE]
        source_hash <- unname(tools::md5sum(source))
        if (anyNA(before) || is.na(source_hash) ||
            !file.copy(source, target, overwrite = FALSE, copy.mode = FALSE, copy.date = TRUE))
            stop_reference("Cannot checksum or copy source file: ", source)
        copied_hash <- unname(tools::md5sum(target))
        after_hash <- unname(tools::md5sum(source))
        after <- file.info(source)[, c("size", "mtime"), drop = FALSE]
        if (is.na(copied_hash) || is.na(after_hash) ||
            !identical(source_hash, copied_hash) || !identical(source_hash, after_hash) ||
            !identical(before, after))
            stop_reference("Source changed or copied checksum differs: ", source)
        inventory[[length(inventory) + 1L]] <<- data.frame(
            source = source, destination = substring(target, nchar(out) + 2L),
            size = before$size, md5 = source_hash, stringsAsFactors = FALSE)
    }
    copy_tree <- function(source, target, exclude = character()) {
        canonical <- normalizePath(source, winslash = "/", mustWork = TRUE)
        if (canonical %in% exclude) return(invisible(NULL))
        link <- Sys.readlink(source)
        if (is.na(link) || nzchar(link) || !dir.exists(source))
            stop_reference("Missing or unsupported source directory: ", source)
        make_dir(target)
        entries <- list.files(source, all.files = TRUE, no.. = TRUE, full.names = TRUE)
        for (entry in entries) {
            entry_link <- Sys.readlink(entry)
            if (is.na(entry_link) || nzchar(entry_link))
                stop_reference("Symbolic links are not supported: ", entry)
            dest <- file.path(target, basename(entry))
            if (dir.exists(entry)) copy_tree(entry, dest, exclude) else copy_file(entry, dest)
        }
    }
    for (i in seq_len(nrow(expr))) {
        id <- expr$sample_id[i]
        sample <- file.path(out, "samples", id)
        copy_tree(file.path(paths[["--original-bank"]], "samples", id),
                  file.path(sample, "junctions", "full"))
        copy_tree(file.path(paths[["--subsample-bank"]], "samples", id),
                  file.path(sample, "junctions", "subsampled"))
        copy_tree(dirname(expr$pool_bam[i]), file.path(sample, "visualization", "subsample"))
        copy_file(file.path(paths[["--expression"]], "samples", paste0(id, ".quant.sf")),
                  file.path(sample, "expression", "quant.sf"))
        if (!identical(unname(tools::md5sum(file.path(sample, "expression", "quant.sf"))),
                       expr$quant_md5[i]))
            stop_reference("Staged quantification no longer matches expression manifest: ", id)
        source_record <- file.path(paths[["--expression"]], "samples", "by_sample", id, "source_paths.tsv")
        if (file.exists(source_record)) {
            copy_file(source_record, file.path(sample, "provenance", "expression_source_paths.tsv"))
        }
        source_paths <- data.frame(sample_id = id, condition = expr$condition[i],
                                   pool_bam = expr$pool_bam[i], original_bam = expr$original_bam[i],
                                   original_bam_directory = dirname(expr$original_bam[i]),
                                   quant_sf = expr$quant_sf[i], quant_directory = dirname(expr$quant_sf[i]))
        write.table(source_paths, file.path(sample, "source_paths.tsv"), sep = "\t",
                    quote = FALSE, row.names = FALSE)
        write.table(original[i, , drop = FALSE], file.path(sample, "sample.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        cat("Staged sample", i, "of", nrow(expr), "\n")
    }
    for (kind in c("original", "subsampled")) {
        bank <- paths[[if (kind == "original") "--original-bank" else "--subsample-bank"]]
        for (name in c("settings.rds", "sequence_dictionary.rds"))
            copy_file(file.path(bank, name), file.path(out, "provenance", "banks", kind, name))
    }
    if (complete_mode) for (name in c("settings.rds", "sequence_dictionary.rds"))
        copy_file(file.path(paths[["--original-bank"]], name), file.path(out, name))
    for (name in c("manifest.tsv", "PROVENANCE.txt", "STATUS.txt", "transcript_expression.tsv",
                   "discovery.tsv", "discovery_provenance.tsv")) {
        source <- file.path(paths[["--expression"]], name)
        if (file.exists(source)) copy_file(source, file.path(out, "expression", name))
    }
    for (condition in c("nt", "puro")) {
        copy_tree(file.path(paths[["--pool-dir"]], condition),
                  file.path(out, "pools", "reads", condition))
        copy_tree(file.path(paths[["--pool-counts"]], condition),
                  file.path(out, "pools", "junction_counts", condition))
        relocate_staged_pool(paths[["--pool-dir"]], paths[["--pool-counts"]], out, expr, condition)
        cat("Staged visualization pool:", condition, "\n")
    }
    reuse_manifest <- expr
    reuse_manifest$pool_bam <- vapply(expr$sample_id, function(id)
        normalizePath(file.path(out, "samples", id, "visualization", "subsample", "subsample.bam"),
                      mustWork = TRUE), character(1))
    reuse_manifest$quant_sf <- vapply(expr$sample_id, function(id)
        normalizePath(file.path(out, "samples", id, "expression", "quant.sf"),
                      mustWork = TRUE), character(1))
    write.table(reuse_manifest, file.path(out, "expression", "reuse_manifest.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    if (complete_mode) {
        excluded <- c(file.path(paths[["--original-bank"]], "samples"),
                      file.path(paths[["--subsample-bank"]], "samples"),
                      file.path(paths[["--pool-dir"]], c("nt", "puro")),
                      file.path(paths[["--pool-counts"]], c("nt", "puro")),
                      dirname(expr$pool_bam))
        excluded <- vapply(excluded[file.exists(excluded)], normalizePath, character(1),
                           winslash = "/", mustWork = TRUE)
        copy_tree(paths[["--legacy-root"]], file.path(out, "archive", "legacy"), excluded)
        mane_api <- new.env(parent = globalenv())
        source(file.path(script_dir, "mane_expression.R"), local = mane_api)
        mane_api$make_mane_expression(c("--expression-dir", file.path(out, "expression"),
                                         "--gtf", paths[["--gtf"]],
                                         "--output-dir", file.path(out, "expression", "mane")))
    }
    make_dir(file.path(out, "summaries"))
    sample_summary <- original
    sample_summary$qc_recorded <- "pass"
    sample_summary$qc_independently_verified <- FALSE
    sample_summary$full_junctions <- TRUE
    sample_summary$subsample_junctions <- TRUE
    sample_summary$subsample_bam <- TRUE
    sample_summary$quantification <- TRUE
    write.table(sample_summary, file.path(out, "summaries", "samples.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE)
    people <- unique(original$person_id)
    pairs <- data.frame(person_id = people, stringsAsFactors = FALSE)
    pairs$nt_sample <- original$sample_id[which(original$condition == "nt")[
        match(people, original$person_id[original$condition == "nt"])]]
    pairs$puro_sample <- original$sample_id[which(original$condition == "puro")[
        match(people, original$person_id[original$condition == "puro"])]]
    write.table(pairs, file.path(out, "summaries", "sample_pairs.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE, na = "NA")
    metrics <- bank_sample_metrics(out, original, function(id)
        file.path(out, "samples", id, "junctions", "full"))
    bank_sample_metrics(out, original, function(id)
        file.path(out, "samples", id, "junctions", "subsampled"))
    write.table(metrics, file.path(out, "summaries", "full_junctions.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE)
    write.table(do.call(rbind, inventory), file.path(out, "summaries", "copy_inventory.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    if (complete_mode) {
        q <- function(path) shQuote(normalizePath(path, winslash = "/", mustWork = TRUE), type = "sh")
        writeLines(c("# Review and merge manually into config/local.env after validation.",
                     paste0("KGA_BANK_DIR=", q(out)),
                     paste0("KGA_POOL_DIR=", q(file.path(out, "pools", "reads"))),
                     paste0("KGA_POOL_COUNTS=", q(file.path(out, "pools", "junction_counts")))),
                   file.path(out, "local.env.example"))
    }
    writeLines(c(if (complete_mode) "COMPLETE - consolidated reference bank; research/validation only." else
                     "STAGED - samples and visualization pools only; not a complete or usable migrated bank.",
                 if (!complete_mode) "Archive, MANE summary and reader integration are not included.",
                 "Original input junctions are intended for individual comparisons.",
                 "Subsamples and pools support visualization and exploratory pooled analyses, not individual-control comparisons.",
                 "Research/validation only; not clinically validated."), file.path(out, "STATUS.txt"))
    if (complete_mode) cat("Migration completed; review provenance and validate before manual cutover.\n") else
        cat("Sample staging finished. This output is NOT ready for pipeline cutover.\n")
    invisible(out)
}

if (sys.nframe() == 0L) stage_reference_samples(commandArgs(trailingOnly = TRUE))
