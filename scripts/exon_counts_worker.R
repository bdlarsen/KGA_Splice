#!/usr/bin/env Rscript
compact_dexseq_plot <- function(plot_fun) {
    if (!is.function(plot_fun)) stop("Expected DEXSeq plot function.")
    height_matches <- 0L
    loop_matches <- 0L
    rewrite <- function(expr) {
        if (!is.call(expr)) return(expr)
        if (identical(expr[[1L]], as.name("<-")) && length(expr) == 3L &&
            identical(expr[[2L]], as.name("hei")) &&
            identical(expr[[3L]], quote(c(8, 1, 1.5, rep(1.5, min(numberOfTrans, 40)))))) {
            height_matches <<- height_matches + 1L
            expr[[3L]] <- quote(c(8, 1, 1.5, rep(0.35, max(0, min(numberOfTrans, 40) - 1)), 1.5))
            return(expr)
        }
        if (identical(expr[[1L]], as.name("for")) && length(expr) == 4L &&
            identical(expr[[2L]], as.name("j")) &&
            identical(expr[[3L]], quote(seq_along(additionalAnnotation)))) {
            if (!is.call(expr[[4L]]) || !identical(expr[[4L]][[1L]], as.name("{")))
                stop("Unexpected DEXSeq annotation loop; cannot compact layout safely.")
            loop_matches <<- loop_matches + 1L
            margin <- quote(graphics::par(mar = c(if (j == min(length(additionalAnnotation), 40L)) 1.5 else 0, 4, 0, 2)))
            expr[[4L]] <- as.call(c(as.list(expr[[4L]])[1L], list(margin), as.list(expr[[4L]])[-1L]))
            return(expr)
        }
        for (i in seq_along(expr)[-1L]) expr[i] <- list(rewrite(expr[[i]]))
        expr
    }
    body(plot_fun) <- rewrite(body(plot_fun))
    if (height_matches != 1L || loop_matches != 1L)
        stop("Unsupported DEXSeq layout; cannot compact annotation rows safely.")
    plot_fun
}

compact_junction_bars <- function(path, expected, fraction = 0.2) {
    if (expected == 0L) return(invisible(NULL))
    if (!requireNamespace("xml2", quietly = TRUE)) stop("xml2 is required to compact junction bars.")
    svg <- xml2::read_xml(path)
    paths <- xml2::xml_find_all(svg, paste0(
        ".//*[local-name()='path' and (translate(@fill,' ','')='rgb(54.509804%,0%,0%)' or ",
        "contains(concat(';',translate(@style,' ',''),';'),';fill:rgb(54.509804%,0%,0%);'))]"))
    if (length(paths) != expected) stop("Unexpected DEXSeq junction bar count; cannot compact SVG safely.")
    number <- "[-+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][-+]?[0-9]+)?"
    pair <- paste0("(", number, ")\\s+(", number, ")")
    pattern <- paste0("^M\\s+", pair, "\\s+L\\s+", pair, "\\s+L\\s+", pair,
                      "\\s+L\\s+", pair, "\\s+Z\\s+M\\s+", pair, "\\s*$")
    for (node in paths) {
        d <- xml2::xml_attr(node, "d")
        match <- regmatches(d, regexec(pattern, d, perl = TRUE))[[1L]]
        if (length(match) != 11L || !is.na(xml2::xml_attr(node, "transform")))
            stop("Unexpected DEXSeq junction bar geometry; cannot compact SVG safely.")
        values <- as.numeric(match[-1L])
        x <- values[seq.int(1L, 9L, 2L)]
        y <- values[seq.int(2L, 10L, 2L)]
        if (any(!is.finite(values)) || x[1L] != x[4L] || x[1L] != x[5L] ||
            x[2L] != x[3L] || y[1L] != y[2L] || y[1L] != y[5L] || y[3L] != y[4L] ||
            x[1L] == x[2L] || y[1L] == y[3L])
            stop("Unexpected DEXSeq junction bar rectangle; cannot compact SVG safely.")
        center <- (y[1L] + y[3L]) / 2
        xml2::xml_set_attr(node, "transform", sprintf("translate(0 %.8f) scale(1 %.8f) translate(0 %.8f)",
                                                      center, fraction, -center))
    }
    xml2::write_xml(svg, path)
    invisible(NULL)
}

adjust_exon_plot_margins <- function(plot_fun) {
    matches <- 0L
    rewrite <- function(expr) {
        if (!is.call(expr)) return(expr)
        if (identical(expr[[1L]], as.name("par")) && "mar" %in% names(as.list(expr))) {
            margin <- expr[["mar"]]
            if (is.call(margin) && identical(margin[[1L]], as.name("c")) &&
                length(margin) == 5L && identical(margin[[3L]], 4)) {
                margin[[3L]] <- 7
                expr[["mar"]] <- margin
                matches <<- matches + 1L
            }
        }
        for (i in seq_along(expr)[-1L]) expr[i] <- list(rewrite(expr[[i]]))
        expr
    }
    body(plot_fun) <- rewrite(body(plot_fun))
    if (matches != 3L) stop("Unsupported DEXSeq margins; cannot adjust exon plot safely.")
    plot_fun
}

selected_exon_metadata <- function(metadata, gtf_path, transcript, gene) {
    gtf <- strsplit(readLines(gtf_path, warn = FALSE), "\t", fixed = TRUE)
    if (!length(gtf) || any(lengths(gtf) < 9L)) stop("Invalid selected transcript exon GTF.")
    tx <- vapply(gtf, function(x) {
        m <- regmatches(x[9L], regexec('(?:^|;[[:space:]]*)transcript_id "([^"]+)"', x[9L], perl = TRUE))[[1L]]
        if (length(m) != 2L) stop("Missing transcript_id in exon GTF.")
        m[2L]
    }, character(1))
    if (any(tx != transcript) || any(vapply(gtf, `[`, "", 3L) != "exon"))
        stop("Exon GTF must contain only the selected transcript.")
    expected <- unique(data.frame(seqnames = vapply(gtf, `[`, "", 1L),
        start = as.integer(vapply(gtf, `[`, "", 4L)), end = as.integer(vapply(gtf, `[`, "", 5L)),
        strand = vapply(gtf, `[`, "", 7L)))
    expected <- expected[order(expected$start, expected$end), , drop = FALSE]
    if (nrow(expected) != nrow(metadata) || anyNA(expected) ||
        !identical(unname(as.matrix(expected)), unname(as.matrix(metadata[, c("seqnames", "start", "end", "strand")]))))
        stop("Counted features do not match complete selected transcript exons; overlapping exons cannot be used.")
    numbers <- if (metadata$strand[1L] == "+") seq_len(nrow(metadata)) else rev(seq_len(nrow(metadata)))
    metadata$bin_id <- paste0(gene, ":E", sprintf("%03d", numbers))
    metadata$exon_number <- numbers
    metadata
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8L) stop("Usage: exon_counts_worker.R EXON_SCRIPT GTF GENE MANIFEST OUTPUT FIGURE MARKED_JUNCTIONS TRANSCRIPT")
manifest <- read.delim(args[4L], colClasses = "character", check.names = FALSE)
if (!identical(names(manifest), c("sample", "bam")) || !nrow(manifest) ||
    anyNA(manifest) || anyDuplicated(manifest$sample) || any(!file.exists(manifest$bam)))
    stop("Invalid exon-count sample manifest.")
source(args[1L], local = TRUE)
result <- standardized_exon_counts(manifest$bam, args[2L], args[3L], paired = TRUE, stranded = "reverse")
counts <- result$counts
if (ncol(counts) != nrow(manifest) || nrow(counts) != nrow(result$metadata))
    stop("Exon counts do not match samples or bins.")
colnames(counts) <- manifest$sample
metadata <- as.data.frame(result$metadata)
required <- c("bin_id", "seqnames", "start", "end", "strand", "transcripts")
if (!all(required %in% names(metadata))) stop("Exon bin metadata is incomplete.")
metadata <- metadata[required]
if (!is.matrix(counts) || !is.numeric(counts) || nrow(counts) < 2L || ncol(counts) < 2L ||
    anyNA(counts) || any(!is.finite(counts)) || any(counts < 0) ||
    any(counts != floor(counts)) || sum(counts) == 0 ||
    anyNA(metadata) || length(unique(metadata$seqnames)) != 1L ||
    length(unique(metadata$strand)) != 1L || !metadata$strand[1L] %in% c("+", "-") ||
    any(metadata$start < 1L | metadata$end < metadata$start))
    stop("Invalid or all-zero exon counts or coordinates; DEXSeq figure requires at least two exons and two samples.")
ord <- order(metadata$start, metadata$end)
metadata <- metadata[ord, , drop = FALSE]
counts <- counts[ord, , drop = FALSE]
metadata <- selected_exon_metadata(metadata, args[2L], args[8L], args[3L])
prefix <- paste0(args[3L], ":")
feature_ids <- ifelse(startsWith(metadata$bin_id, prefix),
                      substring(metadata$bin_id, nchar(prefix) + 1L), metadata$bin_id)
if (any(!nzchar(feature_ids)) || anyDuplicated(feature_ids) ||
    any(grepl("[ :]", feature_ids)) || grepl("[ :]", args[3L]))
    stop("Exon bin or gene identifiers are incompatible with DEXSeq.")
ranges <- GenomicRanges::GRanges(metadata$seqnames,
    IRanges::IRanges(start = metadata$start, end = metadata$end), strand = metadata$strand)
sample_data <- data.frame(condition = factor(manifest$sample), row.names = manifest$sample)
dxd <- DEXSeq::DEXSeqDataSet(counts, sample_data, design = ~ exon,
    featureID = feature_ids, groupID = rep(args[3L], nrow(metadata)),
    featureRanges = ranges, transcripts = strsplit(metadata$transcripts, ",", fixed = TRUE))
DESeq2::sizeFactors(dxd) <- rep(1, ncol(dxd))
if (!isTRUE(all.equal(unname(DEXSeq::featureCounts(dxd, normalized = TRUE)),
                      unname(counts), check.attributes = FALSE)))
    stop("DEXSeq counts do not match raw exon counts.")

palette <- rep(c("#c62525", "#2369b2", "#00805f", "#9d6a00"), length.out = nrow(manifest))
color_by_sample <- setNames(palette, manifest$sample)
grDevices::svg(args[6L], width = max(13, nrow(metadata) * 0.45),
               height = 8)
plot_dexseq <- adjust_exon_plot_margins(DEXSeq::plotDEXSeq)
plot_dexseq(dxd, args[3L], norCounts = TRUE, expression = FALSE,
    splicing = FALSE, displayTranscripts = FALSE, names = TRUE, legend = FALSE,
    color = unname(color_by_sample[sort(manifest$sample)]),
    color.samples = unname(color_by_sample[manifest$sample]),
    cex = 0.7)
grDevices::dev.off()
if (!file.exists(args[6L]) || file.info(args[6L])$size == 0) stop("DEXSeq figure was not created.")
saveRDS(list(metadata = metadata, counts = counts), args[5L])
