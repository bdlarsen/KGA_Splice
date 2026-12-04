# Exploratory intron-body versus flanking-exon depth, not a retention fraction.
select_exploratory_introns <- function(reference, tx, variant, max_n = 5L) {
    records <- strsplit(reference$lines, "\t", fixed = TRUE)
    exon_rows <- Filter(function(x) length(x) >= 9L && x[3L] == "exon" &&
        grepl(paste0('transcript_id "', tx, '"'), x[9L], fixed = TRUE), records)
    if (length(exon_rows) < 2L) stop_input("At least two selected-transcript exons are required for intron analysis.")
    exons <- unique(data.frame(start = as.integer(vapply(exon_rows, `[`, "", 4L)),
                               end = as.integer(vapply(exon_rows, `[`, "", 5L))))
    exons <- exons[order(exons$start, exons$end), , drop = FALSE]
    if (anyNA(exons) || any(exons$start > exons$end) ||
        any(exons$end[-nrow(exons)] >= exons$start[-1L]))
        stop_input("Invalid or overlapping selected-transcript exons.")
    n <- nrow(exons) - 1L
    result <- data.frame(chrom = reference$chrom, strand = reference$strand,
        start = exons$end[seq_len(n)] + 1L, end = exons$start[seq_len(n) + 1L] - 1L,
        left_exon_length = exons$end[seq_len(n)] - exons$start[seq_len(n)] + 1L,
        right_exon_length = exons$end[seq_len(n) + 1L] - exons$start[seq_len(n) + 1L] + 1L)
    variant_end <- variant$pos + nchar(variant$ref) - 1L
    result$distance <- pmin(pmax(variant$pos - result$start, result$start - variant_end, 0),
                            pmax(variant$pos - result$end, result$end - variant_end, 0))
    result <- head(result[order(result$distance, result$start), , drop = FALSE], max_n)
    other <- Filter(function(x) length(x) >= 9L && x[3L] == "exon" &&
        !grepl(paste0('transcript_id "', tx, '"'), x[9L], fixed = TRUE), records)
    result$other_transcript_exon_overlap <- vapply(seq_len(nrow(result)), function(i) {
        any(vapply(other, function(x) as.integer(x[4L]) <= result$end[i] &&
                                      as.integer(x[5L]) >= result$start[i], logical(1)))
    }, logical(1))
    result$status <- ifelse(result$end - result$start + 1L <= 20L, "intron_too_short",
        ifelse(result$left_exon_length < 25L | result$right_exon_length < 25L, "flanking_exon_too_short",
        ifelse(result$end - result$start + 1L > 1000000L, "intron_over_1Mb", "eligible")))
    result
}

run_exploratory_introns <- function(reference, tx, variant, patients, bank_report, root, output) {
    if (!dir.exists(root)) stop_input("Control BAM root not found: ", root)
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    introns <- select_exploratory_introns(reference, tx, variant)
    if (!dir.create(output)) stop_input("Cannot create intron output directory.")
    logdir <- file.path(output, "logs")
    if (!dir.create(logdir)) stop_input("Cannot create intron logs.")
    writeLines("INCOMPLETE", file.path(output, "STATUS.txt"))
    write.table(introns, file.path(output, "introns.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    run_checked("samtools", "--version", file.path(output, "samtools_version.txt"), file.path(logdir, "version.err"))
    control_inputs <- do.call(rbind, lapply(seq_along(bank_report), function(i) {
        x <- bank_report[[i]]$controls
        data.frame(condition = bank_report[[i]]$condition, role = "control", sample_id = x$sample_id,
                   person_id = x$person_id, bam = x$bam, size = as.numeric(x$size),
                   modified = as.numeric(x$modified), stringsAsFactors = FALSE)
    }))
    patient_inputs <- data.frame(condition = vapply(bank_report, `[[`, "", "condition"),
        role = "patient", sample_id = vapply(bank_report, `[[`, "", "patient_sample"),
        person_id = NA_character_, bam = unname(patients), size = NA_real_, modified = NA_real_)
    inputs <- rbind(patient_inputs, control_inputs)
    if (anyDuplicated(inputs$bam)) stop_input("Duplicate patient/control BAM in intron analysis.")
    for (i in seq_len(nrow(control_inputs))) {
        x <- control_inputs[i, ]
        bam <- normalizePath(x$bam, winslash = "/", mustWork = TRUE)
        if (!startsWith(bam, paste0(root, "/"))) stop_input("Control BAM outside approved root: ", bam)
        info <- file.info(bam)
        if (is.na(info$size) || info$size != x$size || as.numeric(info$mtime) != x$modified)
            stop_input("Control BAM size or modification time changed since bank registration: ", bam)
        check_bam_index(bam)
    }
    write.table(inputs, file.path(output, "inputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    rows <- list()
    for (i in seq_len(nrow(inputs))) for (j in seq_len(nrow(introns))) {
        x <- introns[j, ]
        values <- c(body_mean = NA_real_, body_median = NA_real_, body_fraction_covered = NA_real_,
                    left_exon_mean = NA_real_, right_exon_mean = NA_real_, ratio = NA_real_)
        status <- x$status
        if (status == "eligible") {
            region_start <- x$start - 25L
            region_end <- x$end + 25L
            prefix <- file.path(logdir, sprintf("sample_%03d_intron_%02d", i, j))
            depth_file <- paste0(prefix, ".tsv")
            run_checked("samtools", c("depth", "-aa", "-Q", "20", "-G", "0xF04", "-r",
                        paste0(x$chrom, ":", region_start, "-", region_end), inputs$bam[i]),
                        depth_file, paste0(prefix, ".err"))
            depth <- read.delim(depth_file, header = FALSE, col.names = c("chrom", "position", "depth"),
                                colClasses = c("character", "integer", "numeric"))
            if (nrow(depth) != region_end - region_start + 1L || any(depth$chrom != x$chrom) ||
                !identical(depth$position, seq.int(region_start, region_end)) ||
                anyNA(depth$depth) || any(depth$depth < 0))
                stop_input("Invalid intron depth output: ", depth_file)
            body <- depth$depth[depth$position >= x$start + 10L & depth$position <= x$end - 10L]
            left <- depth$depth[depth$position < x$start]
            right <- depth$depth[depth$position > x$end]
            flank <- mean(c(left, right))
            values <- c(body_mean = mean(body), body_median = median(body), body_fraction_covered = mean(body > 0),
                        left_exon_mean = mean(left), right_exon_mean = mean(right),
                        ratio = if (flank > 0) mean(body) / flank else NA_real_)
            status <- if (flank > 0) "exploratory" else "no_flanking_depth"
            if (!file.remove(depth_file)) stop_input("Could not remove temporary depth file: ", depth_file)
        }
        rows[[length(rows) + 1L]] <- data.frame(inputs[i, c("condition", "role", "sample_id", "person_id")],
            chrom = x$chrom, intron_start_1 = x$start, intron_end_1 = x$end, strand = x$strand,
            other_transcript_exon_overlap = x$other_transcript_exon_overlap,
            body_mean = values["body_mean"], body_median = values["body_median"],
            body_fraction_covered = values["body_fraction_covered"], left_exon_mean = values["left_exon_mean"],
            right_exon_mean = values["right_exon_mean"], ratio = values["ratio"], status = status, row.names = NULL)
    }
    data <- do.call(rbind, rows)
    write.table(data, file.path(output, "sample_depth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    group_key <- paste(data$condition, data$intron_start_1, data$intron_end_1, sep = "\t")
    summary <- do.call(rbind, lapply(split(data, group_key), function(x) {
        p <- x[x$role == "patient", , drop = FALSE]
        c <- x$ratio[x$role == "control" & !is.na(x$ratio)]
        data.frame(condition = p$condition, patient_sample = p$sample_id, chrom = p$chrom,
            intron_start_1 = p$intron_start_1, intron_end_1 = p$intron_end_1,
            strand = p$strand, other_transcript_exon_overlap = p$other_transcript_exon_overlap,
            patient_ratio = p$ratio, patient_status = p$status,
            controls_available = length(c), controls_total = sum(x$role == "control"),
            control_median = if (length(c)) median(c) else NA_real_,
            control_min = if (length(c)) min(c) else NA_real_,
            control_max = if (length(c)) max(c) else NA_real_)
    }))
    write.table(summary, file.path(output, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    writeLines(c("COMPLETE - exploratory depth comparison, not validated retention.",
        "samtools depth -aa -Q 20 -G 0xF04; no strand or pair-overlap correction.",
        "Intron body excludes 10 bp per end; 25 bp per flanking exon; ratio is not a retention fraction.",
        "No statistical test or clinical classification; review alternative exons and boundary reads."), file.path(output, "STATUS.txt"))
    list(summary = summary, details = data)
}
