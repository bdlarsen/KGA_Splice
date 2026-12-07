#!/usr/bin/env Rscript
if (sys.nframe() == 0L) {
    script <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(script) != 1L) stop("Run with Rscript.")
    script_dir <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
} else {
    source_files <- Filter(function(x) is.character(x) && length(x) == 1L,
                           lapply(sys.frames(), function(frame) frame$ofile))
    if (!length(source_files)) stop("Cannot locate sourced reference_expression.R.")
    script_dir <- dirname(normalizePath(tail(source_files, 1L)[[1L]], mustWork = TRUE))
}
source(file.path(script_dir, "clinical_core.R"))
source(file.path(script_dir, "reference_core.R"))

read_expression_pool <- function(pool_root, condition) {
    pool <- inspect_matched_pool(file.path(pool_root, condition), condition, character())
    readLines(pool$input_list, warn = FALSE)
}

read_expression_manifest <- function(path, pool_root) {
    x <- read.delim(path, colClasses = "character", check.names = FALSE,
                    quote = "", comment.char = "", na.strings = character())
    columns <- c("sample_id", "condition", "pool_bam", "quant_sf")
    valid_columns <- list(columns, c(columns, "quant_md5"),
                          c(columns, "quant_md5", "original_bam"))
    if (!any(vapply(valid_columns, function(y) identical(names(x), y), logical(1))) ||
        !nrow(x) || anyNA(x) || any(!nzchar(as.matrix(x[columns]))))
        stop_reference("Expression manifest must contain sample_id, condition, pool_bam, quant_sf.")
    if ("original_bam" %in% names(x) &&
        any(nzchar(x$original_bam) &
            (!grepl("^(/|[A-Za-z]:[/\\\\])", x$original_bam) |
             !grepl("\\.bam$", x$original_bam, ignore.case = TRUE))))
        stop_reference("Invalid recorded original BAM path in expression manifest.")
    invisible(lapply(x$sample_id, reference_id, "sample_id"))
    x$condition <- reference_condition(x$condition)
    if (anyDuplicated(x$sample_id) || anyDuplicated(x$quant_sf))
        stop_reference("Duplicate sample ID or quantification file in expression manifest.")
    for (condition in c("nt", "puro")) {
        expected <- read_expression_pool(pool_root, condition)
        observed <- x$pool_bam[x$condition == condition]
        if (anyDuplicated(observed) || !setequal(expected, observed))
            stop_reference("Manifest must match every ", condition, " pool input exactly.")
    }
    if (any(!grepl("^(/|[A-Za-z]:[/\\\\])", x$quant_sf)) ||
        any(!grepl("(^|[./\\\\])quant\\.sf$", x$quant_sf, ignore.case = TRUE)))
        stop_reference("quant_sf must be an absolute path to a transcript .quant.sf file.")
    x$quant_sf <- vapply(x$quant_sf, normalizePath, character(1), mustWork = TRUE)
    if (anyDuplicated(x$quant_sf)) stop_reference("Quantification paths resolve to the same file.")
    if ("quant_md5" %in% names(x) &&
        (!all(grepl("^[0-9a-f]{32}$", x$quant_md5)) ||
         !identical(x$quant_md5, unname(tools::md5sum(x$quant_sf)))))
        stop_reference("Manifest quantification checksum mismatch.")
    x[, c(columns, if ("original_bam" %in% names(x)) "original_bam"), drop = FALSE]
}

discover_expression_manifest <- function(pool_root) {
    rows <- list()
    evidence <- character()
    for (condition in c("nt", "puro")) {
        bams <- read_expression_pool(pool_root, condition)
        for (pool_bam in bams) {
            sample_dir <- dirname(pool_bam)
            samples_dir <- dirname(sample_dir)
            if (basename(pool_bam) != "subsample.bam" || basename(samples_dir) != "samples")
                stop_reference("Pool input is not a recorded individual subsample: ", pool_bam)
            source <- dirname(samples_dir)
            paths <- file.path(source, c("STATUS.txt", "pool_manifest.tsv",
                                         "original_bank_manifest.tsv", "results.tsv"))
            paths <- c(paths, file.path(sample_dir, c("input.tsv", "STATUS.txt")))
            if (any(!file.exists(paths)) || !file.exists(pool_bam))
                stop_reference("Missing subsample provenance or BAM: ", pool_bam)
            status <- readLines(paths[1L], warn = FALSE)
            sample_status <- readLines(paths[6L], warn = FALSE)
            if (!length(status) || !startsWith(status[1L], "COMPLETE") ||
                !identical(sample_status, "COMPLETE"))
                stop_reference("Incomplete subsample provenance: ", pool_bam)
            read_tsv <- function(path) read.delim(path, colClasses = "character",
                check.names = FALSE, quote = "", comment.char = "", na.strings = character())
            copied <- read_tsv(paths[2L])
            original <- read_tsv(paths[3L])
            results <- read_tsv(paths[4L])
            input <- read_tsv(paths[5L])
            columns <- c("sample_id", "person_id", "condition", "bam", "qc")
            if (!identical(names(copied), columns) || !identical(names(original), columns) ||
                !identical(names(results), c("status", "input_bam", "output_bam")) ||
                nrow(input) != 1L || !all(c("bam", "target", "seed", "filters") %in% names(input)))
                stop_reference("Invalid subsample provenance schema: ", source)
            # Copied pool manifests retain a historical source prefix after relocation.
            found <- which(basename(dirname(copied$bam)) == basename(sample_dir) &
                           copied$condition == condition)
            if (length(found) != 1L) stop_reference("Pool sample is ambiguous in provenance: ", pool_bam)
            selected <- copied[found, , drop = FALSE]
            reference_id(selected$sample_id, "sample_id")
            if (selected$qc != "pass") stop_reference("Pool sample is not QC-approved: ", selected$sample_id)
            found <- which(original$sample_id == selected$sample_id &
                           original$person_id == selected$person_id &
                           original$condition == condition & original$qc == "pass")
            if (length(found) != 1L) stop_reference("Original sample provenance is ambiguous: ", selected$sample_id)
            found <- which(results$status == "COMPLETE" & results$output_bam == original$bam[found])
            if (length(found) != 1L || input$bam != results$input_bam[found] ||
                input$target != "20000000" || input$seed != "100" ||
                input$filters != "-F 0x904 -q 20")
                stop_reference("Subsample input does not match recorded provenance: ", selected$sample_id)
            bam <- results$input_bam[found]
            if (!grepl("^(/|[A-Za-z]:[/\\\\])", bam) || !grepl("\\.bam$", bam, ignore.case = TRUE))
                stop_reference("Invalid original BAM path: ", selected$sample_id)
            quant <- sub("\\.bam$", ".quant.sf", bam, ignore.case = TRUE)
            if (!file.exists(quant) || dir.exists(quant))
                stop_reference("Original DRAGEN quantification not found for ", selected$sample_id, ": ", quant)
            rows[[length(rows) + 1L]] <- data.frame(
                sample_id = selected$sample_id, condition = condition, pool_bam = pool_bam,
                quant_sf = quant, original_bam = bam, stringsAsFactors = FALSE)
            evidence <- c(evidence, paths)
        }
    }
    discovered <- do.call(rbind, rows)
    if (anyDuplicated(discovered$sample_id) || anyDuplicated(discovered$quant_sf) ||
        anyDuplicated(discovered$original_bam))
        stop_reference("A sample, original BAM or quantification was matched more than once.")
    evidence <- unique(evidence)
    hashes <- unname(tools::md5sum(evidence))
    if (anyNA(hashes)) stop_reference("Cannot checksum subsample provenance.")
    list(rows = discovered, files = evidence, hashes = hashes)
}

read_expression_quant <- function(path) {
    x <- read.delim(path, check.names = FALSE, colClasses = "character",
                    quote = "", comment.char = "", na.strings = character())
    if (!identical(names(x), c("Name", "Length", "EffectiveLength", "TPM", "NumReads")) ||
        !nrow(x) || anyNA(x) || any(!nzchar(as.matrix(x))) ||
        anyDuplicated(x$Name))
        stop_reference("Invalid DRAGEN transcript quantification: ", path)
    for (name in c("Length", "EffectiveLength", "TPM", "NumReads")) {
        x[[name]] <- suppressWarnings(as.numeric(x[[name]]))
        if (any(!is.finite(x[[name]]) | x[[name]] < 0))
            stop_reference("Invalid ", name, " in quantification: ", path)
    }
    if (any(x$Length <= 0)) stop_reference("Invalid transcript length: ", path)
    x
}

read_expression_gtf <- function(path) {
    con <- file(path, open = "r")
    on.exit(close(con))
    entries <- list()
    repeat {
        lines <- readLines(con, n = 50000L, warn = FALSE)
        if (!length(lines)) break
        lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
        if (!length(lines)) next
        fields <- strsplit(lines, "\t", fixed = TRUE)
        if (any(lengths(fields) != 9L)) stop_reference("Invalid GTF record.")
        fields <- fields[vapply(fields, function(x) x[3L] %in% c("transcript", "exon"), logical(1))]
        if (!length(fields)) next
        attrs <- vapply(fields, `[[`, character(1), 9L)
        get_attr <- function(key) {
            pattern <- paste0('(?:^|;[[:space:]]*)', key, ' "([^"]+)"')
            m <- regexec(pattern, attrs, perl = TRUE)
            vapply(regmatches(attrs, m), function(x) if (length(x) >= 2L) x[2L] else "", character(1))
        }
        tx <- get_attr("transcript_id")
        gene <- get_attr("gene_id")
        symbol <- get_attr("gene_name")
        keep <- nzchar(tx)
        if (any(keep & !nzchar(gene))) stop_reference("GTF transcript record has no gene_id.")
        if (any(keep)) entries[[length(entries) + 1L]] <-
            data.frame(transcript = tx[keep], gene_id = gene[keep], gene_name = symbol[keep],
                       stringsAsFactors = FALSE)
    }
    if (!length(entries)) stop_reference("No transcript-to-gene mappings in GTF.")
    x <- unique(do.call(rbind, entries))
    # GTFs can omit gene_name on some records for the same transcript.
    x <- x[order(x$transcript, x$gene_id, x$gene_name), , drop = FALSE]
    grouped <- split(seq_len(nrow(x)), x$transcript)
    result <- lapply(grouped, function(i) {
        genes <- unique(x$gene_id[i])
        names <- unique(x$gene_name[i][nzchar(x$gene_name[i])])
        if (length(genes) != 1L || length(names) > 1L)
            stop_reference("Ambiguous transcript-to-gene mapping: ", x$transcript[i[1L]])
        data.frame(transcript = x$transcript[i[1L]], gene_id = genes,
                   gene_name = if (length(names)) names else "", stringsAsFactors = FALSE)
    })
    result <- do.call(rbind, result)
    for (i in split(seq_len(nrow(result)), result$gene_id)) {
        names <- unique(result$gene_name[i][nzchar(result$gene_name[i])])
        if (length(names) > 1L) stop_reference("Inconsistent gene names for: ", result$gene_id[i[1L]])
        result$gene_name[i] <- if (length(names)) names else result$gene_id[i[1L]]
    }
    result
}

expression_stats <- function(values, prefix) {
    if (!ncol(values)) stop_reference("Both conditions must have at least one sample.")
    sd_value <- if (ncol(values) > 1L) apply(values, 1L, sd) else rep(NA_real_, nrow(values))
    q <- t(apply(values, 1L, quantile, probs = c(0.25, 0.5, 0.75), names = FALSE))
    result <- data.frame(n = ncol(values), mean = rowMeans(values), sd = sd_value,
                         q25 = q[, 1L], median = q[, 2L], q75 = q[, 3L],
                         min = apply(values, 1L, min), max = apply(values, 1L, max),
                         fraction_ge_1_tpm = rowMeans(values >= 1))
    names(result) <- paste0(prefix, names(result))
    result
}

build_reference_expression <- function(args) {
    opt <- reference_options(args, c("--pool-dir", "--manifest", "--discover", "--gtf", "--output-dir"),
                             c("--pool-dir", "--gtf", "--output-dir"))
    if (is.null(opt[["--manifest"]]) == is.null(opt[["--discover"]]) ||
        (!is.null(opt[["--discover"]]) && opt[["--discover"]] != "yes"))
        stop_reference("Specify exactly one of --manifest PATH or --discover yes.")
    root <- normalizePath(opt[["--pool-dir"]], mustWork = TRUE)
    pool_files <- unlist(lapply(c("nt", "puro"), function(condition)
        file.path(root, condition, c("STATUS.txt", "condition.txt", "input_bams.txt", "inputs.tsv"))),
        use.names = FALSE)
    pool_hashes <- unname(tools::md5sum(pool_files))
    if (anyNA(pool_hashes)) stop_reference("Cannot checksum pool provenance.")
    discovery <- if (!is.null(opt[["--discover"]])) discover_expression_manifest(root) else NULL
    if (is.null(discovery)) {
        manifest <- read_expression_manifest(opt[["--manifest"]], root)
    } else {
        manifest <- discovery$rows[, c("sample_id", "condition", "pool_bam", "quant_sf", "original_bam")]
        manifest$quant_sf <- vapply(manifest$quant_sf, normalizePath, character(1), mustWork = TRUE)
        if (anyDuplicated(manifest$quant_sf)) stop_reference("Quantification paths resolve to the same file.")
    }
    if (!"original_bam" %in% names(manifest)) manifest$original_bam <- ""
    gtf <- normalizePath(opt[["--gtf"]], mustWork = TRUE)
    mapping <- read_expression_gtf(gtf)
    input_hashes <- unname(tools::md5sum(manifest$quant_sf))
    gtf_hash <- unname(tools::md5sum(gtf))
    if (anyNA(input_hashes) || is.na(gtf_hash)) stop_reference("Cannot checksum input files.")
    quants <- lapply(manifest$quant_sf, read_expression_quant)
    first <- quants[[1L]]
    for (i in seq_along(quants)) {
        index <- match(first$Name, quants[[i]]$Name)
        if (nrow(quants[[i]]) != nrow(first) || anyNA(index) ||
            !identical(first$Length, quants[[i]]$Length[index]))
            stop_reference("Quantifications have different transcript IDs or lengths: ", manifest$sample_id[i])
        quants[[i]] <- quants[[i]][index, , drop = FALSE]
    }
    index <- match(first$Name, mapping$transcript)
    if (anyNA(index)) stop_reference("Quantification transcripts missing from GTF: ",
                                     paste(head(first$Name[is.na(index)], 5L), collapse = ", "))
    mapping <- mapping[index, , drop = FALSE]
    refseq <- grepl("^(NM|NR|XM|XR)_[0-9]+\\.[0-9]+$", first$Name)
    if (!any(refseq)) stop_reference("No versioned RefSeq transcripts found.")
    values <- do.call(cbind, lapply(quants, `[[`, "TPM"))
    gene_values <- rowsum(values, mapping$gene_id, reorder = TRUE)
    gene_ids <- rownames(gene_values)
    gene_index <- match(mapping$gene_id, gene_ids)
    result <- data.frame(transcript = first$Name[refseq], gene_id = mapping$gene_id[refseq],
                         gene_name = mapping$gene_name[refseq], stringsAsFactors = FALSE)
    result <- cbind(result, expression_stats(values[refseq, , drop = FALSE], "all_tx_"))
    for (condition in c("nt", "puro")) {
        selected <- manifest$condition == condition
        tx_stats <- expression_stats(values[refseq, selected, drop = FALSE], paste0(condition, "_tx_"))
        gene_stats <- expression_stats(gene_values[, selected, drop = FALSE], paste0(condition, "_gene_"))
        gene_stats <- gene_stats[gene_index[refseq], , drop = FALSE]
        indicator <- ifelse(gene_stats[[paste0(condition, "_gene_fraction_ge_1_tpm")]] >= 0.5,
                            "expression_signal", "low_expression_signal")
        result <- cbind(result, tx_stats, gene_stats)
        result[[paste0(condition, "_expression_indicator")]] <- indicator
    }
    result <- result[order(result$gene_id, result$transcript), , drop = FALSE]
    out <- opt[["--output-dir"]]
    if (file.exists(out)) stop_reference("Output directory already exists: ", out)
    if (!dir.create(out, mode = "0700")) stop_reference("Cannot create output directory: ", out)
    writeLines("INCOMPLETE", file.path(out, "STATUS.txt"))
    if (!dir.create(file.path(out, "samples"), mode = "0700")) stop_reference("Cannot create samples directory.")
    if (!dir.create(file.path(out, "samples", "by_sample"), mode = "0700"))
        stop_reference("Cannot create sample path directory.")
    for (i in seq_len(nrow(manifest))) {
        target <- file.path(out, "samples", paste0(manifest$sample_id[i], ".quant.sf"))
        if (!file.copy(manifest$quant_sf[i], target, overwrite = FALSE) ||
            unname(tools::md5sum(target)) != input_hashes[i])
            stop_reference("Could not copy and verify quantification: ", manifest$sample_id[i])
        sample_dir <- file.path(out, "samples", "by_sample", manifest$sample_id[i])
        if (!dir.create(sample_dir, mode = "0700"))
            stop_reference("Cannot create sample path directory: ", manifest$sample_id[i])
        source_paths <- data.frame(
            sample_id = manifest$sample_id[i], condition = manifest$condition[i],
            pool_bam = manifest$pool_bam[i],
            original_bam = manifest$original_bam[i],
            original_bam_directory = if (nzchar(manifest$original_bam[i])) dirname(manifest$original_bam[i]) else "",
            quant_sf = manifest$quant_sf[i], quant_directory = dirname(manifest$quant_sf[i]),
            stringsAsFactors = FALSE)
        write.table(source_paths, file.path(sample_dir, "source_paths.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
    }
    if (!identical(input_hashes, unname(tools::md5sum(manifest$quant_sf))) ||
        !identical(gtf_hash, unname(tools::md5sum(gtf))) ||
        !identical(pool_hashes, unname(tools::md5sum(pool_files))) ||
        (!is.null(discovery) && !identical(discovery$hashes, unname(tools::md5sum(discovery$files)))))
        stop_reference("Input changed during processing.")
    manifest$quant_md5 <- input_hashes
    manifest <- manifest[, c("sample_id", "condition", "pool_bam", "quant_sf", "quant_md5", "original_bam")]
    write.table(manifest, file.path(out, "manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    if (!is.null(discovery)) {
        write.table(discovery$rows, file.path(out, "discovery.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        write.table(data.frame(path = discovery$files, md5 = discovery$hashes),
                    file.path(out, "discovery_provenance.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
    }
    write.table(result, file.path(out, "transcript_expression.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    writeLines(c(paste("GTF:", gtf), paste("GTF MD5:", gtf_hash),
                 paste("Pool provenance MD5:", pool_files, pool_hashes),
                 "Gene TPM is the sum of all quantified transcripts assigned to that gene.",
                 "Indicator: gene TPM >= 1 in at least 50% of samples within each condition.",
                 "Exploratory heuristic only; not evidence of splice-analysis suitability.",
                 "All-sample summaries mix nt and puro and can contain paired samples; not independent replicates.",
                 "Original quantifications are used; no variant filtering or recounting.",
                 "Verify sample identity, treatment, tissue, protocol and reference compatibility."),
               file.path(out, "PROVENANCE.txt"))
    writeLines("COMPLETE", file.path(out, "STATUS.txt"))
    cat("Expression reference written: ", out, "\n", sep = "")
}

if (sys.nframe() == 0L) build_reference_expression(commandArgs(trailingOnly = TRUE))
