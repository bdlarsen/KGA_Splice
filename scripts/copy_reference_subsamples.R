#!/usr/bin/env Rscript
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
source(file.path(script_dir, "clinical_core.R"))
source(file.path(script_dir, "reference_core.R"))

copy_reference_subsamples <- function(args) {
    opt <- reference_options(args, c("--source", "--manifest", "--bank", "--output-dir", "--workers"),
                             c("--source", "--manifest", "--bank", "--output-dir", "--workers"))
    workers <- suppressWarnings(as.integer(opt[["--workers"]]))
    if (length(workers) != 1L || is.na(workers) || workers < 1L ||
        !grepl("^[0-9]+$", opt[["--workers"]])) stop_reference("Invalid --workers.")
    if (.Platform$OS.type != "unix") stop_reference("Parallel copy requires Linux.")
    source_dir <- normalizePath(opt[["--source"]], mustWork = TRUE)
    bank <- normalizePath(opt[["--bank"]], mustWork = TRUE)
    if (file.exists(file.path(bank, "CONSOLIDATED_BANK.txt")))
        stop_reference("This legacy workflow requires a subsampled legacy bank, not a consolidated full-input bank.")
    out <- opt[["--output-dir"]]
    if (file.exists(out)) stop_reference("Output directory already exists: ", out)
    if (!identical(readLines(file.path(source_dir, "STATUS.txt"), warn = FALSE), "COMPLETE"))
        stop_reference("Source subsample run is not complete.")
    results <- read.delim(file.path(source_dir, "results.tsv"), colClasses = "character",
                          quote = "", comment.char = "", check.names = FALSE)
    if (!identical(names(results), c("status", "input_bam", "output_bam")) || !nrow(results) ||
        anyNA(results) || any(results$status != "COMPLETE") ||
        anyDuplicated(results$input_bam) || anyDuplicated(results$output_bam))
        stop_reference("Invalid or incomplete source results.")
    manifest <- read_bank_manifest(opt[["--manifest"]])
    samples_root <- normalizePath(file.path(source_dir, "samples"), mustWork = TRUE)
    source_bams <- vapply(results$output_bam, normalizePath, "", mustWork = TRUE)
    sample_dirs <- dirname(source_bams)
    if (anyDuplicated(sample_dirs) || any(basename(source_bams) != "subsample.bam") ||
        any(dirname(sample_dirs) != samples_root))
        stop_reference("Subsample paths do not uniquely identify direct sample directories.")
    found_dirs <- normalizePath(list.dirs(samples_root, recursive = FALSE, full.names = TRUE), mustWork = TRUE)
    if (!setequal(sample_dirs, found_dirs)) stop_reference("Source sample directories differ from results.tsv.")
    selected <- match(vapply(manifest$bam, normalizePath, "", mustWork = TRUE), source_bams)
    if (anyNA(selected) || anyDuplicated(selected))
        stop_reference("Bank manifest BAMs do not uniquely match completed subsamples.")
    bank_dirs <- basename(list.dirs(file.path(bank, "samples"), recursive = FALSE, full.names = TRUE))
    if (!setequal(bank_dirs, manifest$sample_id)) stop_reference("Manifest and bank sample IDs differ.")
    for (i in seq_len(nrow(manifest))) {
        meta <- readRDS(file.path(bank, "samples", manifest$sample_id[i], "metadata.rds"))
        if (nrow(meta) != 1L || !identical(as.character(meta$sample_id), manifest$sample_id[i]) ||
            !identical(as.character(meta$person_id), manifest$person_id[i]) ||
            !identical(reference_condition(as.character(meta$condition)), manifest$condition[i]) ||
            normalizePath(meta$bam, mustWork = TRUE) != source_bams[selected[i]])
            stop_reference("Bank metadata does not match manifest for sample: ", manifest$sample_id[i])
    }
    for (i in seq_along(sample_dirs)) {
        d <- sample_dirs[i]
        if (!identical(readLines(file.path(d, "STATUS.txt"), warn = FALSE), "COMPLETE") ||
            !file.exists(paste0(source_bams[i], ".bai")))
            stop_reference("Missing complete status or index: ", d)
        input <- read.delim(file.path(d, "input.tsv"), colClasses = "character", quote = "",
                            comment.char = "", check.names = FALSE)
        if (nrow(input) != 1L || !all(c("bam", "target", "seed", "filters") %in% names(input)) ||
            anyNA(input[c("bam", "target", "seed", "filters")]) ||
            input$bam != results$input_bam[i] || input$target != "20000000" ||
            input$seed != "100" || input$filters != "-F 0x904 -q 20")
            stop_reference("Unexpected subsampling metadata: ", d)
        files <- list.files(d, full.names = TRUE, all.files = TRUE, no.. = TRUE)
        if (!length(files) || any(dir.exists(files)) || any(nzchar(Sys.readlink(files))))
            stop_reference("Sample directory contains unsupported entries: ", d)
    }
    if (!dir.create(out, recursive = FALSE, mode = "0700")) stop_reference("Cannot create output directory: ", out)
    out <- normalizePath(out, mustWork = TRUE)
    writeLines("INCOMPLETE", file.path(out, "STATUS.txt"))
    for (d in c("samples", "Logs")) if (!dir.create(file.path(out, d), mode = "0700"))
        stop_reference("Cannot create directory: ", d)
    for (item in c("jobs", "input_counts.tsv", "results.tsv", "samtools_version.txt", "STATUS.txt")) {
        src <- file.path(source_dir, item)
        if (!file.exists(src)) stop_reference("Missing source provenance: ", src)
        dest <- file.path(out, if (item == "STATUS.txt") "source_STATUS.txt" else item)
        reference_run("cp", c("-a", "--", src, dest), file.path(out, "Logs", paste0(item, ".out")),
                      file.path(out, "Logs", paste0(item, ".err")))
    }
    if (!file.copy(opt[["--manifest"]], file.path(out, "original_bank_manifest.tsv")))
        stop_reference("Could not copy original bank manifest.")
    copy_one <- function(i) {
        log <- file.path(out, "Logs", sprintf("sample_%04d", i))
        tryCatch({
            src <- sample_dirs[i]
            dst <- file.path(out, "samples", basename(src))
            files <- list.files(src, full.names = TRUE, all.files = TRUE, no.. = TRUE)
            before <- file.info(files)[, c("size", "mtime"), drop = FALSE]
            reference_run("cp", c("-a", "--", src, dst), paste0(log, ".copy.out"), paste0(log, ".copy.err"))
            after <- file.info(files)[, c("size", "mtime"), drop = FALSE]
            if (!identical(before, after)) stop_reference("Source metadata changed during copy: ", src)
            hashes <- vapply(files, function(f) {
                target <- file.path(dst, basename(f))
                hash <- function(path) {
                    value <- system2("sha256sum", c("--", shQuote(path)), stdout = TRUE, stderr = paste0(log, ".sha.err"))
                    if (!is.null(attr(value, "status")) || length(value) != 1L ||
                        !grepl("^[0-9a-f]{64}  ", value)) stop_reference("sha256sum failed: ", path)
                    substr(value, 1L, 64L)
                }
                a <- hash(f)
                b <- hash(target)
                if (!identical(a, b)) stop_reference("Checksum mismatch: ", f)
                a
            }, "")
            if (!identical(after, file.info(files)[, c("size", "mtime"), drop = FALSE]))
                stop_reference("Source metadata changed during checksum: ", src)
            write.table(data.frame(file = basename(files), sha256 = unname(hashes)),
                        paste0(log, ".sha256.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
            bam <- file.path(dst, "subsample.bam")
            reference_run("samtools", c("quickcheck", bam), paste0(log, ".quickcheck.out"), paste0(log, ".quickcheck.err"))
            reference_run("samtools", c("idxstats", bam), paste0(log, ".idxstats.out"), paste0(log, ".idxstats.err"))
            reference_run("samtools", c("view", "-c", bam), paste0(log, ".count.out"), paste0(log, ".count.err"))
            observed <- readLines(file.path(dst, "observed_alignments.txt"), warn = FALSE)
            actual <- readLines(paste0(log, ".count.out"), warn = FALSE)
            if (length(actual) != 1L || !grepl("^[0-9]+$", actual) || !identical(actual, observed))
                stop_reference("Copied BAM alignment count differs from recorded count: ", bam)
            "OK"
        }, error = function(e) {
            writeLines(conditionMessage(e), paste0(log, ".failure.txt"))
            conditionMessage(e)
        })
    }
    done <- parallel::mclapply(seq_along(sample_dirs), copy_one,
                               mc.cores = min(workers, length(sample_dirs)), mc.preschedule = FALSE)
    failed <- which(vapply(done, function(x) !identical(x, "OK"), logical(1)))
    if (length(failed)) stop_reference("Copy/check failed for ", length(failed),
                                       " sample(s); see Logs/sample_*.failure.txt and other logs.")
    migrated <- manifest
    migrated$bam <- file.path(out, "samples", basename(sample_dirs[selected]), "subsample.bam")
    write.table(migrated, file.path(out, "pool_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    for (condition in c("nt", "puro")) {
        selected_bams <- migrated$bam[migrated$condition == condition]
        if (!length(selected_bams)) stop_reference("No approved samples for condition: ", condition)
        writeLines(selected_bams, file.path(out, paste0("pool_", condition, "_bams.txt")))
    }
    writeLines(c("COMPLETE - copies verified against source; existing bank paths are unchanged.",
                 "Approval, treatment, identity and suitability remain the operator's responsibility."),
               file.path(out, "STATUS.txt"))
    cat("Verified subsample copies and pool manifests: ", out, "\n", sep = "")
}

if (sys.nframe() == 0L) copy_reference_subsamples(commandArgs(trailingOnly = TRUE))
