#!/usr/bin/env Rscript
# Individual junction bank: init, add and compare.
if (sys.nframe() == 0L) {
    script <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(script) != 1L) stop("Run with Rscript.")
    script_dir <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
} else {
    source_files <- Filter(function(x) is.character(x) && length(x) == 1L,
                           lapply(sys.frames(), function(frame) frame$ofile))
    if (!length(source_files)) stop("Cannot locate sourced reference_bank.R.")
    script_dir <- dirname(normalizePath(tail(source_files, 1L)[[1L]], mustWork = TRUE))
}
source(file.path(script_dir, "clinical_core.R"), local = TRUE)
source(file.path(script_dir, "reference_core.R"), local = TRUE)

bank_regtools <- function() Sys.which("regtools")

prepare_bank_patient_junctions <- function(bam, region_bam, label, output_dir, logs,
                                           run = run_checked, input_info = file.info(bam)) {
    unchanged <- function() {
        current <- file.info(bam)
        nrow(input_info) == 1L && !is.na(input_info$size) && !is.na(input_info$mtime) &&
            !is.na(current$size) && !is.na(current$mtime) &&
            input_info$size == current$size && as.numeric(input_info$mtime) == as.numeric(current$mtime)
    }
    if (!unchanged()) stop_reference("Patient BAM changed since region extraction: ", label)
    count_file <- file.path(logs, paste0(label, "_bank_eligible_alignments.txt"))
    run("samtools", c("view", "-c", "-F", "0x904", "-q", "20", bam), count_file,
        file.path(logs, paste0(label, "_bank_eligible_alignments.err")))
    if (!unchanged()) stop_reference("Patient BAM changed during bank alignment count: ", label)
    count <- readLines(count_file, warn = FALSE)
    if (length(count) != 1L || !grepl("^[0-9]+$", count))
        stop_reference("Invalid eligible alignment count for bank comparison: ", label)
    eligible <- as.numeric(count)
    if (!is.finite(eligible) || eligible < 20000000)
        stop_reference("Bank comparison requires at least 20000000 eligible alignments after filtering: ", label)
    fraction <- sprintf("%.10f", 20000000 / eligible)
    if (as.numeric(fraction) <= 0) stop_reference("Invalid bank subsampling fraction: ", label)
    subsampled <- file.path(output_dir, paste0(label, ".bank_subsample.bam"))
    args <- c("view", "-b", "-F", "0x904", "-q", "20",
              if (eligible > 20000000) c("--subsample-seed", "100", "--subsample", fraction),
              region_bam)
    run("samtools", args, subsampled, file.path(logs, paste0(label, "_bank_subsample.err")))
    run("samtools", c("quickcheck", subsampled), file.path(logs, paste0(label, "_bank_quickcheck.out")),
        file.path(logs, paste0(label, "_bank_quickcheck.err")))
    run("samtools", c("index", subsampled), file.path(logs, paste0(label, "_bank_index.out")),
        file.path(logs, paste0(label, "_bank_index.err")))
    bed <- file.path(output_dir, paste0(label, ".bank_junctions.bed"))
    run("regtools", c("junctions", "extract", "-s", "XS", "-a", "8", "-m", "50",
                      "-M", "500000", subsampled),
        bed, file.path(logs, paste0(label, "_bank_regtools.err")))
    write.table(data.frame(sample = label, eligible_alignments = eligible, target_alignments = 20000000,
                           fraction = fraction, seed = 100, filters = "-F 0x904 -q 20"),
                file.path(output_dir, paste0(label, ".bank_preprocessing.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    bed
}

is_consolidated_bank <- function(bank) file.exists(file.path(bank, "CONSOLIDATED_BANK.txt"))

bank_sample_directory <- function(bank, id) {
    reference_id(id, "sample_id")
    root <- file.path(bank, "samples", id)
    if (is_consolidated_bank(bank)) {
        status <- readLines(file.path(bank, "STATUS.txt"), warn = FALSE)
        if (!length(status) || !startsWith(status[1L], "COMPLETE - consolidated reference bank"))
            stop_reference("Consolidated bank is not complete.")
        file.path(root, "junctions", "full")
    } else root
}

bank_samples <- function(bank) {
    if (is_consolidated_bank(bank)) {
        status <- readLines(file.path(bank, "STATUS.txt"), warn = FALSE)
        if (!length(status) || !startsWith(status[1L], "COMPLETE - consolidated reference bank"))
            stop_reference("Consolidated bank is not complete.")
    }
    dirs <- list.dirs(file.path(bank, "samples"), full.names = TRUE, recursive = FALSE)
    if (!length(dirs)) return(data.frame(sample_id = character(), person_id = character(), condition = character(),
                                         bam = character(), size = numeric(), modified = numeric()))
    rows <- lapply(dirs, function(d) {
        path <- file.path(bank_sample_directory(bank, basename(d)), "metadata.rds")
        if (!file.exists(path)) stop_reference("Incomplete published sample: ", d)
        readRDS(path)
    })
    samples <- do.call(rbind, rows)
    samples$condition <- reference_condition(samples$condition)
    samples
}

# Create the bank and freeze regtools settings.
init_bank <- function(opt) {
    out <- opt[["--bank"]]
    if (file.exists(out)) stop_reference("Bank already exists: ", out)
    ref <- reference_id(opt[["--reference-id"]], "reference-id")
    tool <- bank_regtools()
    if (!nzchar(tool)) stop_reference("regtools not found on PATH.")
    if (!dir.create(out)) stop_reference("Cannot create bank: ", out)
    if (!dir.create(file.path(out, "samples"))) stop_reference("Cannot create samples directory.")
    if (!dir.create(file.path(out, "staging"))) stop_reference("Cannot create staging directory.")
    settings <- list(schema = 1L, reference_id = ref, regtools_md5 = unname(tools::md5sum(tool)),
                     regtools_path = normalizePath(tool), regtools_args = c("-s", "XS", "-a", "8", "-m", "50", "-M", "500000"))
    saveRDS(settings, file.path(out, "settings.rds"))
    writeLines(c("KGA Splice individual junction bank; research/validation only.",
                 paste("Reference identifier:", ref),
                 paste("Regtools binary MD5:", settings$regtools_md5),
                 "Samples are append-only. A missing junction does not prove biological absence."),
               file.path(out, "README.txt"))
    cat("Created bank: ", out, "\n", sep = "")
}

# Add approved samples individually; existing data are not overwritten.
add_samples <- function(opt) {
    bank <- normalizePath(opt[["--bank"]], mustWork = TRUE)
    if (is_consolidated_bank(bank))
        stop_reference("Consolidated banks are immutable; create a new bank for additional samples.")
    workers_text <- if (is.null(opt[["--workers"]])) "1" else opt[["--workers"]]
    workers <- suppressWarnings(as.integer(workers_text))
    if (!grepl("^[0-9]+$", workers_text) || is.na(workers) || workers < 1L)
        stop_reference("--workers must be a positive integer.")
    if (workers > 1L && .Platform$OS.type == "windows")
        stop_reference("--workers greater than 1 requires Linux or another Unix-like system.")
    settings <- readRDS(file.path(bank, "settings.rds"))
    tool <- bank_regtools()
    if (!nzchar(tool) || unname(tools::md5sum(tool)) != settings$regtools_md5) stop_reference("regtools differs from the bank's frozen binary.")
    manifest <- read_bank_manifest(opt[["--manifest"]])
    manifest$bam <- vapply(manifest$bam, reference_bam, character(1))
    if (anyDuplicated(manifest$bam)) stop_reference("Duplicate BAM in manifest.")
    lock <- file.path(bank, ".add.lock")
    if (!dir.create(lock, showWarnings = FALSE)) stop_reference("Bank is locked: ", lock, ". Verify no writer is active before removing a stale lock.")
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
    existing <- bank_samples(bank)
    pending <- integer()
    for (i in seq_len(nrow(manifest))) {
        x <- manifest[i, ]
        info <- file.info(x$bam)
        found <- existing[existing$sample_id == x$sample_id, , drop = FALSE]
        if (nrow(found)) {
            if (found$person_id != x$person_id || found$condition != x$condition || found$bam != x$bam ||
                found$size != info$size || found$modified != as.numeric(info$mtime)) {
                stop_reference("Existing sample has changed: ", x$sample_id, ". Create a new bank after review.")
            }
            cat("Already present: ", x$sample_id, "\n", sep = "")
            next
        }
        if (any(existing$person_id == x$person_id & existing$condition == x$condition)) stop_reference("Person/condition already exists: ", x$person_id)
        if (x$bam %in% existing$bam) stop_reference("BAM already belongs to another sample: ", x$bam)
        pending <- c(pending, i)
    }
    dict_path <- file.path(bank, "sequence_dictionary.rds")
    dictionary <- if (file.exists(dict_path)) readRDS(dict_path) else NULL
    process_one <- function(i, dictionary) {
        x <- manifest[i, ]
        info <- file.info(x$bam)
        stage <- tempfile(pattern = ".stage_", tmpdir = file.path(bank, "staging"))
        if (!dir.create(stage)) stop_reference("Cannot create staging directory.")
        tryCatch({
            prefix <- file.path(stage, "input")
            sq <- reference_header(x$bam, prefix)
            if (!is.null(dictionary) && !identical(dictionary, sq)) stop_reference("BAM sequence dictionary differs from bank: ", x$bam)
            bed <- file.path(stage, "junctions.bed")
            reference_run("regtools", c("junctions", "extract", settings$regtools_args, x$bam),
                          bed, file.path(stage, "regtools.err"))
            after <- file.info(x$bam)
            if (is.na(after$size) || after$size != info$size || as.numeric(after$mtime) != as.numeric(info$mtime)) {
                stop_reference("BAM changed while processing: ", x$bam)
            }
            junctions <- read_reference_bed(bed)
            contigs <- sub("^SN:([^\t]+)\t.*$", "\\1", sq)
            if (any(!junctions$chrom %in% contigs)) stop_reference("Junction contig missing from BAM header.")
            inventory <- data.frame(chrom = character(), filename = character(), md5 = character())
            for (chrom in unique(junctions$chrom)) {
                index <- match(chrom, contigs)
                filename <- sprintf("chrom_%05d.rds", index)
                saveRDS(junctions[junctions$chrom == chrom, , drop = FALSE],
                        file.path(stage, filename), compress = TRUE)
                inventory <- rbind(inventory, data.frame(chrom = chrom, filename = filename,
                    md5 = unname(tools::md5sum(file.path(stage, filename)))))
            }
            saveRDS(inventory, file.path(stage, "inventory.rds"))
            metadata <- data.frame(sample_id = x$sample_id, person_id = x$person_id, condition = x$condition,
                                   bam = x$bam, size = info$size, modified = as.numeric(info$mtime), stringsAsFactors = FALSE)
            saveRDS(metadata, file.path(stage, "metadata.rds"))
            write.table(metadata, file.path(stage, "metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
            list(ok = TRUE, stage = stage, metadata = metadata, dictionary = sq, n = nrow(junctions))
        }, error = function(e) {
            list(ok = FALSE, stage = stage, sample_id = x$sample_id, message = conditionMessage(e))
        })
    }
    while (length(pending)) {
        batch_size <- if (is.null(dictionary)) 1L else min(workers, length(pending))
        batch <- head(pending, batch_size)
        results <- if (length(batch) == 1L) lapply(batch, process_one, dictionary = dictionary) else
            parallel::mclapply(batch, process_one, dictionary = dictionary,
                               mc.cores = length(batch), mc.preschedule = FALSE)
        failures <- character()
        for (j in seq_along(results)) {
            result <- results[[j]]
            if (!is.list(result) || !isTRUE(result$ok)) {
                if (is.list(result) && identical(result$ok, FALSE)) {
                    failures <- c(failures, paste0(result$sample_id, ": ", result$message,
                                                   "; staging retained: ", result$stage))
                } else {
                    failures <- c(failures, paste0(manifest$sample_id[batch[j]],
                                                   ": worker failed; inspect bank staging."))
                }
                next
            }
            if (is.null(dictionary)) {
                dictionary <- result$dictionary
                saveRDS(dictionary, dict_path)
            }
            target <- file.path(bank, "samples", result$metadata$sample_id)
            if (file.exists(target) || !file.rename(result$stage, target)) {
                failures <- c(failures, paste0("Cannot publish sample: ", target,
                                               "; staging retained: ", result$stage))
                next
            }
            cat("Added ", result$metadata$sample_id, " (", result$n, " junctions)\n", sep = "")
        }
        if (length(failures)) stop_reference("Sample processing failed: ", paste(failures, collapse = "; "))
        pending <- pending[-seq_along(batch)]
    }
}

select_bank_controls <- function(bank, condition, person, controls) {
    condition <- reference_condition(condition)
    person <- reference_id(person, "patient")
    samples <- bank_samples(bank)
    selected <- trimws(readLines(controls, warn = FALSE))
    selected <- selected[nzchar(selected) & !startsWith(selected, "#")]
    if (!length(selected) || anyDuplicated(selected)) stop_reference("Control list must contain distinct sample IDs.")
    if (any(!selected %in% samples$sample_id)) stop_reference("Control list contains unknown sample ID.")
    samples <- samples[match(selected, samples$sample_id), , drop = FALSE]
    if (any(samples$condition != condition)) stop_reference("Control condition does not match patient condition.")
    if (any(samples$person_id == person)) stop_reference("Patient cannot be their own control.")
    if (anyDuplicated(samples$person_id)) stop_reference("Controls must be independent persons.")
    samples
}

select_automatic_bank_controls <- function(bank, patient_ids, person = NULL) {
    if (!length(patient_ids) || anyNA(patient_ids))
        stop_reference("Patient sample IDs are required for automatic bank selection.")
    invisible(lapply(patient_ids, reference_id, "patient sample"))
    if (!is.null(person)) person <- reference_id(person, "patient")
    samples <- bank_samples(bank)
    if (!nrow(samples)) stop_reference("Bank contains no samples.")
    if (anyDuplicated(samples$sample_id)) stop_reference("Bank contains duplicate sample IDs.")
    sample_ids <- unique(c(patient_ids, paste0(patient_ids, "-A"), paste0(patient_ids, "-B")))
    direct <- samples$sample_id %in% sample_ids | samples$person_id %in% c(patient_ids, person)
    excluded_persons <- unique(samples$person_id[direct])
    exclude <- samples$person_id %in% excluded_persons
    excluded <- samples[exclude, , drop = FALSE]
    excluded$reason <- ifelse(direct[exclude], "patient_id_match", "same_bank_person_as_match")
    list(selected = samples[!exclude, , drop = FALSE], excluded = excluded)
}

bank_sample_metrics <- function(bank, samples, sample_directory = function(id) bank_sample_directory(bank, id)) {
    rows <- lapply(seq_len(nrow(samples)), function(i) {
        sample <- samples[i, , drop = FALSE]
        dir <- sample_directory(sample$sample_id)
        inventory_file <- file.path(dir, "inventory.rds")
        if (!file.exists(inventory_file)) stop_reference("Missing sample inventory: ", sample$sample_id)
        inv <- readRDS(inventory_file)
        if (!is.data.frame(inv) || !all(c("chrom", "filename", "md5") %in% names(inv)) ||
            anyNA(inv[c("chrom", "filename", "md5")]) || anyDuplicated(inv$chrom) ||
            anyDuplicated(inv$filename) || any(!grepl("^chrom_[0-9]+\\.rds$", inv$filename)))
            stop_reference("Invalid sample inventory: ", sample$sample_id)
        n <- 0
        reads <- 0
        for (j in seq_len(nrow(inv))) {
            path <- file.path(dir, inv$filename[j])
            if (!file.exists(path))
                stop_reference("Missing or damaged chromosome file for sample: ", sample$sample_id)
            checksum <- unname(tools::md5sum(path))
            if (is.na(checksum) || checksum != inv$md5[j])
                stop_reference("Missing or damaged chromosome file for sample: ", sample$sample_id)
            data <- readRDS(path)
            if (!is.data.frame(data) || !all(c("chrom", "start", "end", "strand", "reads") %in% names(data)) ||
                anyNA(data[c("chrom", "start", "end", "strand", "reads")]) ||
                any(data$chrom != inv$chrom[j]) || !is.numeric(data$reads) ||
                any(!is.finite(data$reads) | data$reads < 0))
                stop_reference("Invalid chromosome junction data for sample: ", sample$sample_id)
            n <- n + nrow(data)
            reads <- reads + sum(data$reads)
        }
        data.frame(sample_id = sample$sample_id, person_id = sample$person_id,
                   condition = sample$condition, total_junctions = n, total_junction_reads = reads)
    })
    do.call(rbind, rows)
}

# Compare one patient region with explicitly selected treatment-matched samples.
compare_samples <- function(opt, selected_controls = NULL) {
    bank <- normalizePath(opt[["--bank"]], mustWork = TRUE)
    condition <- reference_condition(opt[["--condition"]])
    person <- if (is.null(opt[["--patient"]])) NULL else reference_id(opt[["--patient"]], "patient")
    if (is.null(selected_controls)) {
        if (is.null(person)) stop_reference("Patient person ID is required for manual bank selection.")
        samples <- select_bank_controls(bank, condition, person, opt[["--controls"]])
    } else {
        samples <- selected_controls
        if (!nrow(samples) || any(samples$condition != condition) || anyDuplicated(samples$person_id) ||
            (!is.null(person) && any(samples$person_id == person)))
            stop_reference("Invalid automatic control selection for condition: ", condition)
    }
    region <- regexec("^([^:]+):([0-9]+)-([0-9]+)$", opt[["--region"]])
    fields <- regmatches(opt[["--region"]], region)[[1L]]
    if (length(fields) != 4L) stop_reference("Region must be chromosome:start-end, 1-based inclusive.")
    chrom <- fields[2L]
    bounds <- suppressWarnings(as.integer(fields[3:4]))
    if (anyNA(bounds) || bounds[1L] < 1L || bounds[2L] < bounds[1L]) stop_reference("Invalid region bounds.")
    target <- read_reference_bed(opt[["--junctions"]])
    dict <- readRDS(file.path(bank, "sequence_dictionary.rds"))
    contigs <- sub("^SN:([^\t]+)\t.*$", "\\1", dict)
    if (!chrom %in% contigs || any(!target$chrom %in% contigs)) stop_reference("Contig is absent from bank reference.")
    within <- function(x) x[x$chrom == chrom & x$start < bounds[2L] & x$end > bounds[1L] - 1L, , drop = FALSE]
    target <- within(target)
    control_data <- lapply(samples$sample_id, function(id) {
        sample_dir <- bank_sample_directory(bank, id)
        inventory_file <- file.path(sample_dir, "inventory.rds")
        if (!file.exists(inventory_file)) stop_reference("Missing sample inventory: ", id)
        inventory <- readRDS(inventory_file)
        entry <- inventory[inventory$chrom == chrom, , drop = FALSE]
        if (nrow(entry) > 1L) stop_reference("Duplicate chromosome inventory: ", id)
        if (nrow(entry) == 0L) return(target[FALSE, , drop = FALSE])
        rds <- file.path(sample_dir, entry$filename)
        if (!file.exists(rds) || is.na(tools::md5sum(rds)) || unname(tools::md5sum(rds)) != entry$md5) {
            stop_reference("Missing or damaged chromosome file for sample: ", id)
        }
        within(readRDS(rds))
    })
    keys <- c("chrom", "start", "end", "strand")
    all_keys <- unique(do.call(rbind, c(list(target[keys]), lapply(control_data, function(x) x[keys]))))
    patient <- target
    names(patient)[names(patient) == "reads"] <- "patient_reads"
    patient <- merge(all_keys, patient, by = keys, all.x = TRUE, sort = FALSE)
    out <- opt[["--output-dir"]]
    if (file.exists(out)) stop_reference("Output directory exists: ", out)
    if (!dir.create(out)) stop_reference("Cannot create output directory: ", out)
    writeLines("INCOMPLETE", file.path(out, "STATUS.txt"))
    write.table(samples, file.path(out, "controls_used.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(target, file.path(out, "patient_junctions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    audit <- lapply(samples$sample_id, function(id) {
        inv <- readRDS(file.path(bank_sample_directory(bank, id), "inventory.rds"))
        row <- inv[inv$chrom == chrom, , drop = FALSE]
        if (!nrow(row)) row <- data.frame(chrom = chrom, filename = "", md5 = "")
        data.frame(sample_id = id, row, stringsAsFactors = FALSE)
    })
    write.table(do.call(rbind, audit), file.path(out, "control_inventory.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    output <- file(file.path(out, "comparison.tsv"), open = "wt")
    on.exit(close(output), add = TRUE)
    writeLines("chrom\tintron_start_0\tintron_end_0\tstrand\tpatient_reads\tpatient_status\tcontrol_sample\tcontrol_person\tcontrol_reads\tcontrol_status", output)
    for (i in seq_len(nrow(samples))) {
        control <- samples[i, ]
        ref <- control_data[[i]]
        names(ref)[names(ref) == "reads"] <- "control_reads"
        matched <- merge(patient, ref, by = keys, all.x = TRUE, sort = FALSE)
        matched$control_sample <- rep(control$sample_id, nrow(matched))
        matched$control_person <- rep(control$person_id, nrow(matched))
        matched$patient_status <- ifelse(is.na(matched$patient_reads), "not_observed_coverage_unassessed", "observed")
        matched$control_status <- ifelse(is.na(matched$control_reads), "not_observed_coverage_unassessed", "observed")
        result <- matched[c(keys, "patient_reads", "patient_status", "control_sample", "control_person", "control_reads", "control_status")]
        write.table(result, output, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, na = "NA")
    }
    close(output)
    on.exit(NULL, add = FALSE)
    writeLines(c("COMPLETE - descriptive research/validation output, not a clinical classification.",
                 paste("Bank:", bank), paste("Reference identifier:", readRDS(file.path(bank, "settings.rds"))$reference_id),
                 paste("regtools executable MD5:", readRDS(file.path(bank, "settings.rds"))$regtools_md5),
                 paste("Patient BED MD5:", unname(tools::md5sum(opt[["--junctions"]]))),
                 paste("Patient person ID:", if (is.null(person)) "unverified" else person), paste("Condition:", condition),
                 paste("Region:", opt[["--region"]]),
                 "Junctions overlapping the region from patient or selected controls are included.",
                 "Not observed means unknown coverage, not an assessed biological zero.",
                 "No normalized splice usage, retention, statistical test, or RNA effect classification is calculated.",
                 "Controls were explicitly selected by the operator; gene relevance and QC are not verified by software."),
               file.path(out, "STATUS.txt"))
    cat("Comparison ready: ", out, "\n", sep = "")
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args)) stop_reference("Use init, add, or compare; see README.md.")
    action <- args[1L]
    if (action == "init") {
        init_bank(reference_options(args[-1L], c("--bank", "--reference-id"), c("--bank", "--reference-id")))
    } else if (action == "add") {
        add_samples(reference_options(args[-1L], c("--bank", "--manifest", "--workers"), c("--bank", "--manifest")))
    } else if (action == "compare") {
        compare_samples(reference_options(args[-1L],
            c("--bank", "--condition", "--patient", "--junctions", "--controls", "--region", "--output-dir"),
            c("--bank", "--condition", "--patient", "--junctions", "--controls", "--region", "--output-dir")))
    } else stop_reference("Unknown action: ", action)
}
