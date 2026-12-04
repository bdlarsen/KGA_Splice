screen_gene_models <- function(bed, mapping, junctions, sample, gene,
                               variant_start = NULL, variant_end = variant_start,
                               variant_window = 250L, near_min_reads = 10L) {
    variant_enabled <- !is.null(variant_start) || !is.null(variant_end)
    if (variant_enabled && (length(variant_start) != 1L || length(variant_end) != 1L ||
        length(variant_window) != 1L || length(near_min_reads) != 1L ||
        anyNA(c(variant_start, variant_end, variant_window, near_min_reads)) ||
        any(!is.finite(c(variant_start, variant_end, variant_window, near_min_reads))) ||
        any(c(variant_start, variant_end, variant_window, near_min_reads) !=
            floor(c(variant_start, variant_end, variant_window, near_min_reads))) ||
        variant_start < 1L || variant_end < variant_start || variant_window < 0L ||
        near_min_reads < 1L || near_min_reads > 20L))
        stop("Invalid variant-aware screening parameters.")
    if (ncol(bed) != 12L || anyNA(bed) || anyDuplicated(bed[[4L]]) ||
        !all(c("qry_id", "ref_gene_id", "class_code") %in% names(mapping)) ||
        anyNA(mapping[c("qry_id", "ref_gene_id", "class_code")]) ||
        anyDuplicated(mapping$qry_id) || !setequal(bed[[4L]], mapping$qry_id))
        stop("BED12 and gffcompare transcript IDs do not match uniquely.")
    required <- c("chrom", "intron_start_0", "intron_end_0", "strand", "junction_id",
                  "reference_status", sample)
    if (!all(required %in% names(junctions))) stop("Junction table is incomplete.")
    key <- function(chr, start, end, strand) paste(chr, start, end, strand, sep = "\t")
    keys <- key(junctions$chrom, junctions$intron_start_0, junctions$intron_end_0, junctions$strand)
    if (anyDuplicated(keys)) stop("Duplicate junction coordinates.")
    reads <- junctions[[sample]]
    if (!is.numeric(reads) || anyNA(reads) || any(!is.finite(reads)) ||
        any(reads < 0) || any(reads != floor(reads))) stop("Invalid junction counts.")
    rows <- lapply(seq_len(nrow(bed)), function(i) {
        b <- bed[i, ]
        start <- suppressWarnings(as.numeric(b[[2L]]))
        end <- suppressWarnings(as.numeric(b[[3L]]))
        blocks <- suppressWarnings(as.numeric(b[[10L]]))
        parse_list <- function(x) suppressWarnings(as.numeric(strsplit(sub(",$", "", x), ",", fixed = TRUE)[[1L]]))
        sizes <- parse_list(b[[11L]])
        offsets <- parse_list(b[[12L]])
        if (anyNA(c(start, end, blocks, sizes, offsets)) ||
            any(!is.finite(c(start, end, blocks, sizes, offsets))) ||
            any(c(start, end, blocks, sizes, offsets) != floor(c(start, end, blocks, sizes, offsets))) || blocks < 1L ||
            blocks != floor(blocks) || length(sizes) != blocks || length(offsets) != blocks ||
            start < 0 || end <= start || any(sizes <= 0) || any(offsets < 0) ||
            offsets[1L] != 0 || tail(offsets + sizes, 1L) != end - start ||
            (blocks > 1L && any(head(offsets + sizes, -1L) >= tail(offsets, -1L))) ||
            !b[[6L]] %in% c("+", "-"))
            stop("Invalid BED12 transcript: ", b[[4L]])
        left <- if (blocks > 1L) start + head(offsets + sizes, -1L) else numeric()
        right <- if (blocks > 1L) start + tail(offsets, -1L) else numeric()
        hits <- if (length(left)) match(key(b[[1L]], left, right, b[[6L]]), keys) else integer()
        m <- mapping[match(b[[4L]], mapping$qry_id), , drop = FALSE]
        novel <- !is.na(hits) & junctions$reference_status[hits] == "not_in_gene_annotation"
        distance <- rep(NA_real_, length(hits))
        if (variant_enabled && length(hits)) {
            # Introns are BED coordinates; compare 1-based intronic boundary bases.
            boundary1 <- left + 1
            boundary2 <- right
            base_distance <- function(x) pmax(variant_start - x, 0, x - variant_end)
            distance <- pmin(base_distance(boundary1), base_distance(boundary2))
        }
        min_reads <- ifelse(!is.na(distance) & distance <= variant_window, near_min_reads, 20L)
        pass <- !is.na(hits) & reads[hits] >= min_reads
        reasons <- c(if (!m$ref_gene_id %in% gene) "other_or_unassigned_gene",
                     if (m$class_code != "j") "not_novel_shared_junction_model",
                     if (blocks < 2L) "single_exon",
                     if (!length(hits) || any(!pass)) "junction_missing_or_below_threshold",
                     if (!any(novel & pass)) "no_supported_unannotated_junction")
        data.frame(model_id = b[[4L]], reference_gene = m$ref_gene_id,
                   class_code = m$class_code, junction_ids = paste(ifelse(is.na(hits), "unmatched",
                       junctions$junction_id[hits]), collapse = ","),
                   patient_reads = paste(ifelse(is.na(hits), "NA", reads[hits]), collapse = ","),
                   junction_min_reads = paste(min_reads, collapse = ","),
                   variant_distance_bp = paste(ifelse(is.na(distance), "NA", distance), collapse = ","),
                   status = if (length(reasons)) "rejected" else "candidate_unvalidated",
                   reason = if (length(reasons)) paste(reasons, collapse = ";") else "passed_pilot_rules",
                   stringsAsFactors = FALSE)
    })
    if (!length(rows)) return(data.frame(model_id = character(), reference_gene = character(),
        class_code = character(), junction_ids = character(), patient_reads = character(),
        junction_min_reads = character(), variant_distance_bp = character(),
        status = character(), reason = character()))
    do.call(rbind, rows)
}

run_pilot_model_screen <- function(args) {
    if (length(args) != 4L) stop("Usage: pilot_gene_model_screen.R RUN_DIR ASSEMBLY_DIR EMPTY_OUTPUT_DIR SAMPLE_LABEL")
    run <- args[1L]
    assembly <- args[2L]
    output <- args[3L]
    sample <- args[4L]
    if (!dir.exists(output) || length(list.files(output, all.files = TRUE, no.. = TRUE)))
        stop("Output directory must already exist and be empty.")
    status <- readLines(file.path(assembly, "STATUS.txt"), warn = FALSE)
    if (length(status) != 1L || !startsWith(status, "COMPLETE:")) stop("Assembly pilot is not complete.")
    bed <- read.delim(file.path(assembly, "patient.raw_unvalidated.bed"), header = FALSE,
                      colClasses = "character", check.names = FALSE)
    mapping <- read.delim(file.path(assembly, "patient.compare.patient.assembly.gtf.tmap"),
                          colClasses = "character", check.names = FALSE)
    junctions <- read.delim(file.path(run, "Junctions", "junction_counts.tsv"), check.names = FALSE)
    result <- screen_gene_models(bed, mapping, junctions, sample, "FLCN")
    write.table(result, file.path(output, "model_screen.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    accepted <- bed[match(result$model_id[result$status == "candidate_unvalidated"], bed[[4L]]), , drop = FALSE]
    write.table(accepted, file.path(output, "candidate_models_unvalidated.bed"), sep = "\t",
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    writeLines(c("Exploratory FLCN pilot; rules are heuristic and not clinically validated.",
        "Only gffcompare class j assigned to FLCN; every intron must match a patient junction with >=20 reads.",
        "At least one matching junction must be unannotated in this gene and have >=20 patient reads.",
        "No retention models are accepted: intron coverage and boundary reads have not been independently evaluated.",
        "Full transcript connectivity, strand, mapping quality, controls and biological replication are not validated.",
        "An empty BED means no model passed these narrow rules, not that no alternative transcript exists.",
        paste("Models:", nrow(result)),
        paste("Unvalidated candidates:", nrow(accepted))), file.path(output, "README.txt"))
    cat("Screened", nrow(result), "models;", nrow(accepted), "unvalidated candidates.\n")
}
if (sys.nframe() == 0L) run_pilot_model_screen(commandArgs(trailingOnly = TRUE))
