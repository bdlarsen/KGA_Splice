#!/usr/bin/env Rscript

escape_html <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
}

read_fraser <- function(directory, metric) {
    path <- file.path(directory, paste0(metric, ".tsv"))
    x <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    required <- c("sample", "chrom", "start_1based", "end_1based", "strand",
                  "numerator", "denominator", "psi")
    if (!all(required %in% names(x))) stop("Invalid FRASER columns: ", path)
    expected <- c("patient_nt", "patient_puro", "pool_nt", "pool_puro")
    if (anyNA(x$sample) || !setequal(unique(x$sample), expected))
        stop("Unexpected FRASER sample names: ", path)
    if (any(!is.finite(x$numerator)) || any(!is.finite(x$denominator)) ||
        any(x$numerator < 0 | x$denominator < x$numerator) ||
        any(x$denominator == 0 & !is.na(x$psi)) ||
        any(x$denominator > 0 & (!is.finite(x$psi) |
            abs(x$psi - x$numerator / pmax(x$denominator, 1)) > 1e-8)))
        stop("Invalid FRASER counts or PSI: ", path)
    x$metric <- metric
    x
}

read_rmats <- function(directory) {
    expected <- c("nt", "puro", "control_nt", "control_puro")
    if (!identical(readLines(file.path(directory, "sample_order.txt"), warn = FALSE), expected))
        stop("Unexpected rMATS sample order")
    samples <- c("patient_nt", "patient_puro", "pool_nt", "pool_puro")
    events <- c("SE", "A5SS", "A3SS", "MXE", "RI")
    required <- c("ID", "chr", "strand", "IJC_SAMPLE_1", "SJC_SAMPLE_1",
                  "IncFormLen", "SkipFormLen", "IncLevel1")
    result <- list()
    for (event in events) {
        path <- file.path(directory, "results", paste0(event, ".MATS.JC.txt"))
        x <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
        if (!all(required %in% names(x))) stop("Invalid rMATS columns: ", path)
        if (!nrow(x)) next
        coordinates <- intersect(c("exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
            "downstreamES", "downstreamEE", "longExonStart_0base", "longExonEnd",
            "shortES", "shortEE", "flankingES", "flankingEE", "1stExonStart_0base",
            "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd", "riExonStart_0base",
            "riExonEnd"), names(x))
        parse_vector <- function(value, field) {
            v <- strsplit(as.character(value), ",", fixed = TRUE)[[1L]]
            if (length(v) != 4L) stop("Expected four rMATS values in ", field, ": ", path)
            numbers <- suppressWarnings(as.numeric(v))
            if (any(is.na(numbers) & !v %in% c("NA", "NaN")))
                stop("Invalid rMATS value in ", field, ": ", path)
            numbers
        }
        for (i in seq_len(nrow(x))) {
            inc <- parse_vector(x$IJC_SAMPLE_1[i], "IJC_SAMPLE_1")
            skip <- parse_vector(x$SJC_SAMPLE_1[i], "SJC_SAMPLE_1")
            psi <- parse_vector(x$IncLevel1[i], "IncLevel1")
            ilen <- as.numeric(x$IncFormLen[i])
            slen <- as.numeric(x$SkipFormLen[i])
            if (any(!is.finite(inc)) || any(!is.finite(skip)) || any(inc < 0 | skip < 0) ||
                !is.finite(ilen) || !is.finite(slen) || ilen <= 0 || slen <= 0)
                stop("Invalid rMATS counts or effective lengths: ", path)
            expected_psi <- (inc / ilen) / (inc / ilen + skip / slen)
            if (any(is.na(expected_psi) != is.na(psi)) ||
                any(abs(expected_psi[!is.na(psi)] - psi[!is.na(psi)]) > 0.0011))
                stop("rMATS PSI does not match normalized counts: ", path)
            psi <- expected_psi
            coords <- paste(paste0(coordinates, "=", unlist(x[i, coordinates, drop = FALSE])),
                            collapse = "; ")
            result[[length(result) + 1L]] <- data.frame(
                event = event, event_id = as.character(x[["ID"]][i]), chrom = x$chr[i],
                strand = x$strand[i], coordinates = coords, sample = samples,
                inclusion = inc, skipping = skip, inclusion_length = ilen,
                skipping_length = slen, psi = psi, stringsAsFactors = FALSE)
        }
    }
    if (!length(result)) return(data.frame())
    do.call(rbind, result)
}

read_variant <- function(path) {
    records <- read.delim(path, comment.char = "#", header = FALSE,
                          stringsAsFactors = FALSE, quote = "")
    if (nrow(records) != 1L || ncol(records) < 5L ||
        !grepl("^[0-9]+$", as.character(records[[2L]][1L])) ||
        !grepl("^[ACGTNacgtn]+$", records[[4L]][1L]) ||
        !grepl("^[ACGTNacgtn]+$", records[[5L]][1L]))
        stop("Expected one sequence-resolved variant in VCF: ", path)
    pos <- as.numeric(records[[2L]][1L])
    if (pos < 1 || !nzchar(records[[1L]][1L])) stop("Invalid VCF variant")
    list(chrom = records[[1L]][1L], start = pos,
         end = pos + nchar(records[[4L]][1L]) - 1L,
         ref = records[[4L]][1L], alt = records[[5L]][1L])
}

read_gene_reference <- function(path, variant) {
    gtf <- read.delim(path, header = FALSE, comment.char = "#", quote = "",
                      stringsAsFactors = FALSE)
    if (ncol(gtf) != 9L || !nrow(gtf)) stop("Invalid gene GTF: ", path)
    gene <- regmatches(gtf[[9L]], regexec('(?:^|;[[:space:]]*)gene_id "([^"]+)"',
                                          gtf[[9L]], perl = TRUE))
    ids <- vapply(gene, function(x) if (length(x) == 2L) x[2L] else NA_character_, character(1))
    chrom <- unique(gtf[[1L]])
    strand <- unique(gtf[[7L]])
    if (anyNA(ids) || length(unique(ids)) != 1L || length(chrom) != 1L ||
        length(strand) != 1L || !strand %in% c("+", "-") || chrom != variant$chrom)
        stop("Expected one gene, chromosome and strand matching the variant in GTF: ", path)
    list(gene = ids[1L], chrom = chrom, strand = strand)
}

variant_location <- function(chrom, boundaries, intervals, variant, flank = 100L) {
    if (chrom != variant$chrom)
        return(c(relation = "different chromosome", distance_bp = NA_character_))
    if (!length(boundaries) || any(!is.finite(boundaries))) stop("Invalid event boundaries")
    distance <- min(pmax(variant$start - boundaries, 0, boundaries - variant$end))
    overlap <- nrow(intervals) &&
        any(intervals[, 1L] <= variant$end & intervals[, 2L] >= variant$start)
    relation <- if (overlap) "overlaps reported interval" else
        if (distance <= flank) "near reported boundary" else "outside reported intervals"
    c(relation = relation, distance_bp = as.character(distance))
}

rmats_intervals <- function(coordinates) {
    fields <- strsplit(coordinates, "; ", fixed = TRUE)[[1L]]
    parts <- strsplit(fields, "=", fixed = TRUE)
    if (any(lengths(parts) != 2L)) stop("Invalid rMATS event coordinates")
    names <- vapply(parts, `[[`, character(1), 1L)
    values <- suppressWarnings(as.numeric(vapply(parts, `[[`, character(1), 2L)))
    if (anyDuplicated(names) || any(!is.finite(values))) stop("Invalid rMATS coordinates")
    values <- setNames(values, names)
    pairs <- list(c("exonStart_0base", "exonEnd"), c("upstreamES", "upstreamEE"),
        c("downstreamES", "downstreamEE"), c("longExonStart_0base", "longExonEnd"),
        c("shortES", "shortEE"), c("flankingES", "flankingEE"),
        c("1stExonStart_0base", "1stExonEnd"), c("2ndExonStart_0base", "2ndExonEnd"),
        c("riExonStart_0base", "riExonEnd"))
    present <- vapply(pairs, function(pair) all(pair %in% names(values)), logical(1))
    if (!any(present) || any(vapply(pairs, function(pair)
        sum(pair %in% names(values)) == 1L, logical(1))))
        stop("Incomplete rMATS event intervals")
    result <- do.call(rbind, lapply(pairs[present], function(pair)
        c(values[[pair[1L]]] + 1, values[[pair[2L]]])))
    rownames(result) <- vapply(pairs[present], `[[`, character(1), 1L)
    if (any(result[, 1L] > result[, 2L])) stop("Invalid rMATS interval")
    result
}

read_transcript_exons <- function(path, transcript, gene) {
    gtf <- read.delim(path, header = FALSE, comment.char = "#", quote = "",
                      stringsAsFactors = FALSE)
    exon <- gtf[gtf[[3L]] == "exon", , drop = FALSE]
    attr <- function(x, key) {
        m <- regmatches(x, regexec(paste0('(?:^|;[[:space:]]*)', key, ' "([^"]+)"'),
                                   x, perl = TRUE))[[1L]]
        if (length(m) == 2L) m[2L] else NA_character_
    }
    ids <- vapply(exon[[9L]], attr, character(1), key = "transcript_id")
    exon <- exon[!is.na(ids) & ids == transcript, , drop = FALSE]
    if (!nrow(exon)) stop("Selected transcript has no GTF exons: ", transcript)
    if (any(exon[[1L]] != gene$chrom) || any(exon[[7L]] != gene$strand))
        stop("Selected transcript chromosome or strand mismatch")
    starts <- suppressWarnings(as.numeric(exon[[4L]]))
    ends <- suppressWarnings(as.numeric(exon[[5L]]))
    if (any(!is.finite(starts)) || any(!is.finite(ends)) ||
        any(starts < 1 | starts > ends)) stop("Invalid transcript exon coordinates")
    ordering <- if (gene$strand == "+") order(starts, ends) else order(-ends, -starts)
    starts <- starts[ordering]; ends <- ends[ordering]
    sorted <- order(starts)
    if (length(starts) > 1L && any(starts[sorted][-1L] <= ends[sorted][-length(ends)]))
        stop("Overlapping selected transcript exons")
    numbers <- vapply(exon[[9L]][ordering], attr, character(1), key = "exon_number")
    expected <- as.character(seq_along(starts))
    if (any(!is.na(numbers)) && (anyNA(numbers) || !identical(unname(numbers), expected)))
        stop("GTF exon numbers do not match transcript 5-prime to 3-prime order")
    data.frame(start = starts, end = ends, label = paste0("E", expected),
               stringsAsFactors = FALSE)
}

exon_interval_label <- function(start, end, exons) {
    hit <- which(exons$start <= end & exons$end >= start)
    if (!length(hit)) return("no overlapping selected-transcript exon")
    exact <- exons$start[hit] == start & exons$end[hit] == end
    paste(paste0(exons$label[hit], ifelse(exact, " (exact)", " (overlap only)")), collapse = ", ")
}

feature_structure <- function(row, metric, exons) {
    if (metric %in% c("psi5", "psi3")) {
        value <- sub("^junction_1based=", "", row$coordinates)
        bounds <- suppressWarnings(as.numeric(strsplit(value, "-", fixed = TRUE)[[1L]]))
        if (length(bounds) != 2L || any(!is.finite(bounds)) || bounds[1L] > bounds[2L])
            stop("Invalid FRASER junction coordinates")
        left <- which(exons$end == bounds[1L] - 1)
        right <- which(exons$start == bounds[2L] + 1)
        label <- function(i) if (length(i)) paste(exons$label[i], collapse = ", ") else "unmatched"
        detail <- paste0("genomic left junction boundary: ", label(left),
                         "; right boundary: ", label(right), " (exact adjacent exon boundary)")
        return(list(bounds = bounds, intervals = NULL, detail = detail))
    }
    intervals <- rmats_intervals(row$coordinates)
    detail <- paste(vapply(seq_len(nrow(intervals)), function(i)
        paste0(rownames(intervals)[i], ": ",
               exon_interval_label(intervals[i, 1L], intervals[i, 2L], exons)),
        character(1)), collapse = "; ")
    list(bounds = range(intervals), intervals = intervals, detail = detail)
}

prediction_sites <- function(evidence, exons, strand) {
    columns <- c("source", "event", "delta_score", "site_position_1based")
    if (!all(columns %in% names(evidence))) stop("Prediction evidence is missing required columns")
    evidence <- unique(evidence[, columns, drop = FALSE])
    rows <- list()
    for (i in seq_len(nrow(evidence))) {
        row <- evidence[i, , drop = FALSE]
        score <- suppressWarnings(as.numeric(row$delta_score))
        position <- suppressWarnings(as.numeric(row$site_position_1based))
        if (is.na(row$event) || !row$event %in% c("AG", "AL", "DG", "DL") ||
            !is.finite(score) || !is.finite(position) || score <= 0) next
        if (score > 1 || position < 1 || position != floor(position))
            stop("Invalid prediction score or splice-site position")
        donor <- startsWith(row$event, "D")
        boundaries <- if (donor == (strand == "+")) exons$end[-nrow(exons)] else exons$start[-1L]
        if (strand == "-") {
            boundaries <- if (donor) exons$start[-nrow(exons)] else exons$end[-1L]
        }
        annotated <- position %in% boundaries
        threshold <- if (annotated) .5 else .3
        rows[[length(rows) + 1L]] <- data.frame(
            source = row$source, event = row$event, score = score, position = position,
            site_class = if (annotated) "annotated selected-transcript site" else "unannotated site candidate",
            threshold = threshold, eligible = score >= threshold, stringsAsFactors = FALSE)
    }
    if (!length(rows)) return(data.frame(source = character(), event = character(), score = numeric(),
        position = numeric(), site_class = character(), threshold = numeric(), eligible = logical()))
    unique(do.call(rbind, rows))
}

prediction_matches <- function(structure, sites, strand, window = NULL) {
    sites <- sites[sites$eligible, , drop = FALSE]
    sites$distance <- numeric(nrow(sites))
    sites$boundary <- numeric(nrow(sites))
    if (!nrow(sites)) return(sites)
    if (is.null(structure$intervals)) {
        boundaries <- c(structure$bounds[1L] - 1, structure$bounds[2L] + 1)
        donor <- if (strand == "+") boundaries[1L] else boundaries[2L]
        acceptor <- if (strand == "+") boundaries[2L] else boundaries[1L]
    } else {
        intervals <- structure$intervals
        if ("riExonStart_0base" %in% rownames(intervals))
            intervals <- intervals[rownames(intervals) != "riExonStart_0base", , drop = FALSE]
        donor <- if (strand == "+") intervals[, 2L] else intervals[, 1L]
        acceptor <- if (strand == "+") intervals[, 1L] else intervals[, 2L]
    }
    for (i in seq_len(nrow(sites))) {
        row <- sites[i, , drop = FALSE]
        positions <- if (startsWith(row$event, "D")) donor else acceptor
        if (!is.null(window)) positions <- positions[positions >= window[1L] & positions <= window[2L]]
        if (!length(positions) && !is.null(window)) {
            sites$distance[i] <- Inf
            sites$boundary[i] <- NA_real_
            next
        }
        if (!length(positions)) stop("Event has no relevant splice boundaries")
        nearest <- which.min(abs(positions - row$position))
        sites$boundary[i] <- positions[nearest]
        sites$distance[i] <- abs(positions[nearest] - row$position)
    }
    sites[sites$distance <= 100, , drop = FALSE]
}

prediction_match <- function(structure, sites, strand) {
    eligible <- any(sites$eligible)
    matches <- prediction_matches(structure, sites, strand)
    if (!eligible) return("No eligible prediction")
    descriptions <- vapply(seq_len(nrow(matches)), function(i) {
        row <- matches[i, , drop = FALSE]
        paste0(row$source, " ", row$event, " DS=", row$score, " site=", row$position,
               " (", row$site_class, "; ", row$distance, " bp)")
    }, character(1))
    if (length(descriptions)) paste(descriptions, collapse = "; ") else "No eligible prediction within 100 bp"
}

variant_exon_description <- function(variant, exons) {
    hits <- which(exons$start <= variant$end & exons$end >= variant$start)
    if (length(hits)) return(paste0("VCF reference span overlaps ", paste(exons$label[hits], collapse = ", ")))
    distances <- pmax(exons$start - variant$end, variant$start - exons$end, 0)
    nearest <- which(distances == min(distances))
    paste0("VCF reference span outside exons; nearest ", paste(exons$label[nearest], collapse = ", "),
           " (", min(distances), " bp to exon)")
}

draw_gene_track <- function(exons, y, xlim, label = TRUE) {
    graphics::segments(max(min(exons$start), xlim[1L]), y,
                       min(max(exons$end), xlim[2L]), y, col = "#52738d")
    visible <- exons$end >= xlim[1L] & exons$start <= xlim[2L]
    last <- rep(-Inf, 4L)
    for (i in which(visible)[order(exons$start[visible])]) {
        graphics::rect(exons$start[i], y - .11, exons$end[i], y + .11,
                       col = "#377ca8", border = "#20536f")
        if (label) {
            center <- (exons$start[i] + exons$end[i]) / 2
            available <- which(center - last > diff(xlim) * .027)
            level <- if (length(available)) available[1L] else which.min(last)
            last[level] <- center
            graphics::text(center, y + .25 + (level - 1L) * .18,
                           exons$label[i], cex = .7, xpd = NA)
        }
    }
}

event_patterns <- function(feature, intervals) {
    event <- strsplit(feature, " ", fixed = TRUE)[[1L]][1L]
    alternatives <- switch(event,
        SE = list(inclusion = c("upstreamES", "exonStart_0base", "downstreamES"),
                  skipping = c("upstreamES", "downstreamES")),
        A5SS = list(long = c("longExonStart_0base", "flankingES"),
                    short = c("shortES", "flankingES")),
        A3SS = list(long = c("longExonStart_0base", "flankingES"),
                    short = c("shortES", "flankingES")),
        MXE = list(first = c("upstreamES", "1stExonStart_0base", "downstreamES"),
                   second = c("upstreamES", "2ndExonStart_0base", "downstreamES")),
        RI = list(retained = "riExonStart_0base",
                  spliced = c("upstreamES", "downstreamES")),
        stop("Unsupported rMATS event type: ", event))
    if (!all(unlist(alternatives) %in% rownames(intervals)))
        stop("Incomplete rMATS event structure: ", feature)
    alternatives
}

draw_event_pattern <- function(intervals, names, y) {
    part <- intervals[names, , drop = FALSE]
    part <- part[order(part[, 1L]), , drop = FALSE]
    if (nrow(part) > 1L)
        for (i in seq_len(nrow(part) - 1L))
            graphics::segments(part[i, 2L], y, part[i + 1L, 1L], y,
                               col = "#a74b37", lty = 2)
    for (i in seq_len(nrow(part)))
        graphics::rect(part[i, 1L], y - .1, part[i, 2L], y + .1,
                       col = "#e28266", border = "#9c3d27")
}

plot_gene_overview <- function(exons, gene, transcript, variant, path) {
    limits <- range(c(exons$start, exons$end, variant$start, variant$end))
    pad <- max(100, diff(limits) * .03)
    limits <- limits + c(-pad, pad)
    grDevices::svg(path, width = 15, height = 3.8)
    on.exit(grDevices::dev.off())
    graphics::par(mar = c(5, 4, 4, 2))
    graphics::plot(NA, xlim = limits, ylim = c(0, 2), yaxt = "n", xlab = paste(gene$chrom, "genomisk position (1-baseret)"),
                   ylab = "", main = paste(gene$gene, transcript, "referencetranskript"))
    draw_gene_track(exons, 1, limits)
    graphics::abline(v = variant$start, col = "#bc2b27", lwd = 2, lty = 2)
    graphics::text(variant$start, .4, "VCF REF-start", col = "#bc2b27", pos = 4, cex = .8)
    graphics::mtext(paste("Genomiske koordinater stiger mod højre; transkription:",
                          if (gene$strand == "-") "mod venstre (minusstreng)" else "mod højre (plusstreng)"),
                    side = 3, line = .3, cex = .8)
}

plot_feature_model <- function(row, metric, structure, exons, gene, transcript, variant, path) {
    limits <- range(structure$bounds)
    pad <- max(100, diff(limits) * .12)
    limits <- limits + c(-pad, pad)
    grDevices::svg(path, width = 14, height = 4.5)
    on.exit(grDevices::dev.off())
    graphics::par(mar = c(5, 10, 4, 2))
    graphics::plot(NA, xlim = limits, ylim = c(0, 3), yaxt = "n",
                   xlab = paste(gene$chrom, "genomisk position (1-baseret)"), ylab = "",
                   main = paste(row$feature, "—", transcript))
    draw_gene_track(exons, 2.2, limits)
    graphics::text(limits[1L], 2.2, "Reference", pos = 2, xpd = NA, cex = .8)
    if (is.null(structure$intervals)) {
        b <- structure$bounds
        graphics::text(limits[1L], .85, "Junction", pos = 2, xpd = NA, cex = .8)
        graphics::segments(b[1L], .85, b[2L], .85, col = "#b93838", lwd = 2)
        graphics::points(b, c(.85, .85), pch = 16, col = "#b93838")
        graphics::text(mean(b), 1.25, "observeret junctioninterval", col = "#b93838", cex = .8)
    } else {
        patterns <- event_patterns(row$feature, structure$intervals)
        for (i in seq_along(patterns)) {
            yy <- 1.35 - (i - 1L) * .7
            draw_event_pattern(structure$intervals, patterns[[i]], yy)
            label <- c(inclusion = "inklusion", skipping = "overspring", long = "lang",
                       short = "kort", first = "første", second = "anden",
                       retained = "tilbageholdt", spliced = "splejset")
            graphics::text(limits[1L], yy, label[names(patterns)[i]], pos = 2, xpd = NA, cex = .8)
        }
    }
    if (variant$end >= limits[1L] && variant$start <= limits[2L]) {
        graphics::abline(v = variant$start, col = "#bc2b27", lty = 2, lwd = 2)
        graphics::mtext("Rød stiplet linje: VCF-referenceallelens start (anker medregnet)", side = 3, line = .2, cex = .75)
    } else {
        direction <- if (variant$end < limits[1L]) "venstre" else "højre"
        distance <- min(abs(c(variant$start, variant$end) - if (direction == "venstre") limits[1L] else limits[2L]))
        graphics::mtext(paste("VCF-referenceinterval uden for figuren:", direction, "mindst", round(distance), "bp"),
                        side = 3, line = .2, cex = .75, col = "#bc2b27")
    }
}

select_comparisons <- function(x, method, variant, min_support = 20, min_delta = 0.2) {
    empty <- data.frame(feature = character(), condition = character(), chrom = character(),
        strand = character(), coordinates = character(), patient_psi = numeric(), pool_psi = numeric(),
        delta_psi = numeric(), patient_counts = character(), pool_counts = character(),
        patient_support = numeric(), pool_support = numeric(), inclusion_length = numeric(),
        skipping_length = numeric(), variant_relation = character(), boundary_distance_bp = numeric())
    if (!nrow(x)) return(empty)
    if (method == "FRASER") {
        x$key <- paste(x$metric, x$chrom, x$start_1based, x$end_1based, x$strand, sep = "|")
        x$support <- x$denominator
    } else {
        x$key <- paste(x$event, x$event_id, sep = "|")
        x$support <- x$inclusion + x$skipping
    }
    if (anyDuplicated(x[c("key", "sample")])) stop("Duplicate feature/sample in ", method)
    result <- list()
    for (condition in c("nt", "puro")) {
        patient <- x[x$sample == paste0("patient_", condition), , drop = FALSE]
        pool <- x[x$sample == paste0("pool_", condition), , drop = FALSE]
        indices <- match(patient$key, pool$key)
        if (anyNA(indices) || nrow(patient) != nrow(pool))
            stop("Unmatched patient/pool features in ", method, " ", condition)
        pool <- pool[indices, , drop = FALSE]
        keep <- is.finite(patient$psi) & is.finite(pool$psi) &
            patient$support >= min_support & pool$support >= min_support &
            abs(patient$psi - pool$psi) >= min_delta - 1e-12
        for (i in which(keep)) {
            p <- patient[i, , drop = FALSE]
            q <- pool[i, , drop = FALSE]
            if (method == "FRASER") {
                if (!identical(unname(unlist(p[c("chrom", "start_1based", "end_1based", "strand")])),
                               unname(unlist(q[c("chrom", "start_1based", "end_1based", "strand")]))))
                    stop("FRASER event coordinates differ between samples")
                intervals <- matrix(c(p$start_1based, p$end_1based), nrow = 1L)
                location <- variant_location(p$chrom, as.numeric(intervals), intervals, variant)
                if (location[["relation"]] == "overlaps reported interval")
                    location[["relation"]] <- "within junction span"
                feature <- paste(p$metric, p$chrom, p$start_1based, p$end_1based, p$strand, sep = ":")
                patient_counts <- paste0(p$numerator, "/", p$denominator)
                pool_counts <- paste0(q$numerator, "/", q$denominator)
                coords <- paste0("junction_1based=", p$start_1based, "-", p$end_1based)
            } else {
                if (!identical(unname(unlist(p[c("chrom", "strand", "coordinates", "inclusion_length", "skipping_length")])),
                               unname(unlist(q[c("chrom", "strand", "coordinates", "inclusion_length", "skipping_length")]))))
                    stop("rMATS event metadata differs between samples")
                intervals <- rmats_intervals(p$coordinates)
                location <- variant_location(p$chrom, as.numeric(intervals), intervals, variant)
                feature <- paste(p$event, p$event_id, sep = " #")
                patient_counts <- paste0(p$inclusion, "/", p$skipping)
                pool_counts <- paste0(q$inclusion, "/", q$skipping)
                coords <- p$coordinates
            }
            result[[length(result) + 1L]] <- data.frame(
                feature = feature, condition = condition, chrom = p$chrom, strand = p$strand,
                coordinates = coords, patient_psi = p$psi, pool_psi = q$psi,
                delta_psi = p$psi - q$psi, patient_counts = patient_counts,
                pool_counts = pool_counts, patient_support = p$support, pool_support = q$support,
                inclusion_length = if (method == "rMATS") p$inclusion_length else NA_real_,
                skipping_length = if (method == "rMATS") p$skipping_length else NA_real_,
                variant_relation = location[["relation"]],
                boundary_distance_bp = as.numeric(location[["distance_bp"]]),
                stringsAsFactors = FALSE)
        }
    }
    if (!length(result)) return(empty)
    result <- do.call(rbind, result)
    result[order(-abs(result$delta_psi), result$feature, result$condition), , drop = FALSE]
}

plot_comparisons <- function(x, title, path) {
    if (!nrow(x)) return(FALSE)
    x <- head(x, 20L)
    y <- rev(seq_len(nrow(x)))
    grDevices::svg(path, width = 12, height = max(4, 2 + nrow(x) * 0.4))
    on.exit(grDevices::dev.off())
    graphics::par(mar = c(5, 19, 4, 2))
    graphics::plot(NA, xlim = c(0, 1), ylim = c(.5, nrow(x) + .5),
        xlab = "PSI (0–1)", ylab = "", yaxt = "n", main = title)
    graphics::axis(2, at = y, labels = paste(x$feature, x$condition), las = 1, cex.axis = .65)
    graphics::segments(x$patient_psi, y, x$pool_psi, y, col = "#777777")
    graphics::points(x$patient_psi, y, pch = 16, col = "#b32323")
    graphics::points(x$pool_psi, y, pch = 1, col = "#235caf")
    graphics::legend("bottomright", c("Patient", "Matchende pool"), pch = c(16, 1),
                     col = c("#b32323", "#235caf"), bty = "n")
    TRUE
}

danish_text <- function(x) {
    replacements <- c("No eligible prediction within 100 bp" = "Ingen kvalificeret prædiktion inden for 100 bp",
        "No eligible prediction" = "Ingen kvalificeret prædiktion",
        "annotated selected-transcript site" = "annoteret sted i valgt transkript",
        "unannotated site candidate" = "uannoteret sted, mulig kryptisk kandidat",
        "within junction span" = "inden for junctioninterval",
        "overlaps reported interval" = "overlapper rapporteret interval",
        "near reported boundary" = "nær rapporteret grænse",
        "outside reported intervals" = "uden for rapporterede intervaller",
        "different chromosome" = "andet kromosom",
        "no overlapping selected-transcript exon" = "intet overlappende exon i valgt transkript",
        "genomic left junction boundary" = "venstre genomiske junctiongrænse",
        "right boundary" = "højre grænse", "exact adjacent exon boundary" = "eksakt tilstødende exongrænse",
        "overlap only" = "kun overlap", "exact" = "eksakt", "unmatched" = "intet match",
        "VCF reference span overlaps" = "VCF-referenceinterval overlapper",
        "VCF reference span outside exons; nearest" = "VCF-referenceinterval uden for exoner; nærmeste",
        "bp to exon" = "bp til exon", "site=" = "position=")
    for (key in names(replacements)) x <- gsub(key, replacements[[key]], x, fixed = TRUE)
    x
}

html_table <- function(x) {
    if (!nrow(x)) return("<p>Ingen sammenligninger i denne sektion.</p>")
    columns <- c(feature="Event", condition="Behandling", chrom="Kromosom", strand="Streng",
        coordinates="Koordinater", patient_psi="Patient-PSI", pool_psi="Pool-PSI", delta_psi="Delta-PSI",
        patient_counts="Patienttællinger", pool_counts="Pooltællinger", patient_support="Patientunderstøttelse",
        pool_support="Poolunderstøttelse", inclusion_length="Inklusionslængde", skipping_length="Overspringlængde",
        variant_relation="Variantplacering", boundary_distance_bp="Afstand til grænse (bp)",
        model_id="Model", reference_exon_mapping="Exontilknytning", prediction_match="Prædiktionsnærhed",
        source="Kilde", event="Type", score="DS", position="Position", site_class="Stedtype",
        threshold="Tærskel", eligible="Opfylder tærskel")
    names(x) <- ifelse(names(x) %in% names(columns), unname(columns[names(x)]), names(x))
    cell <- function(y) {
        y <- as.character(y)
        y[y == "TRUE" & !is.na(y)] <- "Ja"
        y[y == "FALSE" & !is.na(y)] <- "Nej"
        ifelse(is.na(y), "NA", escape_html(danish_text(y)))
    }
    header <- paste0("<th>", escape_html(names(x)), "</th>", collapse = "")
    rows <- apply(x, 1L, function(row) paste0("<tr><td>",
        paste(cell(row), collapse = "</td><td>"), "</td></tr>"))
    paste0('<div class="scroll"><table><thead><tr>', header, "</tr></thead><tbody>",
           paste(rows, collapse = "\n"), "</tbody></table></div>")
}

render_psi_pilot <- function(fraser, rmats, variant_vcf, gene_gtf, transcript, output, evidence_path = NULL) {
    for (dir in c(fraser, rmats)) {
        status <- readLines(file.path(dir, "STATUS.txt"), warn = FALSE, n = 1L)
        if (length(status) != 1L || !startsWith(status, "COMPLETE"))
            stop("Pilot is not complete: ", dir)
    }
    f5 <- read_fraser(fraser, "psi5")
    f3 <- read_fraser(fraser, "psi3")
    r <- read_rmats(rmats)
    variant <- read_variant(variant_vcf)
    gene <- read_gene_reference(gene_gtf, variant)
    if (length(transcript) != 1L || is.na(transcript) || !nzchar(transcript))
        stop("Selected transcript must be specified")
    exons <- read_transcript_exons(gene_gtf, transcript, gene)
    evidence <- if (is.null(evidence_path)) {
        data.frame(source = character(), event = character(), delta_score = numeric(),
                   site_position_1based = numeric())
    } else read.delim(evidence_path, stringsAsFactors = FALSE, check.names = FALSE)
    sites <- prediction_sites(evidence, exons, gene$strand)
    if (!variant$chrom %in% unique(c(f5$chrom, f3$chrom, r$chrom)))
        stop("Variant chromosome does not match pilot data; check reference assembly and chromosome names")
    f5 <- f5[f5$chrom == gene$chrom & f5$strand == gene$strand, , drop = FALSE]
    f3 <- f3[f3$chrom == gene$chrom & f3$strand == gene$strand, , drop = FALSE]
    if (nrow(r)) r <- r[r$chrom == gene$chrom & r$strand == gene$strand, , drop = FALSE]
    selected <- list(psi5 = select_comparisons(f5, "FRASER", variant),
                     psi3 = select_comparisons(f3, "FRASER", variant),
                     rmats = select_comparisons(r, "rMATS", variant))
    status_text <- readLines(file.path(rmats, "STATUS.txt"), warn = FALSE)
    log_path <- file.path(rmats, "rmats.log")
    outcomes <- "Read outcomes not available; inspect the original rMATS log."
    if (file.exists(log_path)) {
        log <- readLines(log_path, warn = FALSE)
        first <- grep("^read outcome totals across all BAMs$", log)
        if (length(first) == 1L) {
            end <- grep("^total: [0-9]+$", log)
            end <- end[end > first]
            if (length(end)) outcomes <- log[first:end[1L]]
        }
    }
    if (file.exists(output) || !dir.create(output))
        stop("Output directory must be new: ", output)
    writeLines("INCOMPLETE - exploratory report", file.path(output, "STATUS.txt"))
    plot_gene_overview(exons, gene, transcript, variant, file.path(output, "gene_overview.svg"))
    write.table(exons, file.path(output, "transcript_exons.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE)
    models <- list()
    for (metric in names(selected)) {
        x <- selected[[metric]]
        x$model_id <- character(nrow(x))
        x$reference_exon_mapping <- character(nrow(x))
        x$prediction_match <- character(nrow(x))
        for (feature in unique(x$feature)) {
            indices <- which(x$feature == feature)
            id <- paste0(metric, "-", sprintf("%03d", length(models) + 1L))
            structure <- feature_structure(x[indices[1L], , drop = FALSE], metric, exons)
            x$model_id[indices] <- id
            x$reference_exon_mapping[indices] <- structure$detail
            x$prediction_match[indices] <- prediction_match(structure, sites, gene$strand)
            plot_feature_model(x[indices[1L], , drop = FALSE], metric, structure, exons,
                               gene, transcript, variant, file.path(output, paste0(id, ".svg")))
            models[[length(models) + 1L]] <- list(id = id, feature = feature, metric = metric,
                                                  detail = structure$detail,
                                                  prediction = x$prediction_match[indices[1L]])
        }
        selected[[metric]] <- x
    }
    for (metric in names(selected)) {
        plot_comparisons(selected[[metric]], paste(metric, "— matchede sammenligninger"),
                         file.path(output, paste0(metric, ".svg")))
        write.table(selected[[metric]], file.path(output, paste0(metric, "_filtered.tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    }
    selected_rows <- do.call(rbind, selected)
    priority <- selected_rows[!startsWith(selected_rows$prediction_match, "No eligible prediction"), , drop = FALSE]
    other <- selected_rows[startsWith(selected_rows$prediction_match, "No eligible prediction"), , drop = FALSE]
    model_html <- function(matches) {
        matching_models <- Filter(function(m) m$id %in% matches$model_id, models)
        if (!length(matching_models)) return('<p>Ingen events i denne sektion.</p>')
        unlist(lapply(matching_models, function(m) c(
            paste0('<h3 id="', escape_html(m$id), '">', escape_html(m$id), ': ', escape_html(m$feature), '</h3>'),
            paste0('<p>', escape_html(danish_text(m$detail)), '</p>'),
            paste0('<p>Prædiktionsnærhed: ', escape_html(danish_text(m$prediction)), '</p>'),
            paste0('<img src="', escape_html(m$id), '.svg" alt="Event og referencetranskript">'))))
    }
    outcome_lines <- grep("^(USED|NOT_PAIRED|NOT_NH_1|NOT_EXPECTED_CIGAR|NOT_EXPECTED_READ_LENGTH|NOT_EXPECTED_STRAND|EXON_NOT_MATCHED_TO_ANNOTATION|JUNCTION_NOT_MATCHED_TO_ANNOTATION|CLIPPED|total):", outcomes, value = TRUE)
    html <- c('<!doctype html><html lang="da"><head><meta charset="utf-8"><title>Eksplorativ PSI-rapport</title>',
        '<style>body{font:15px sans-serif;max-width:1800px;margin:2em auto;padding:0 1em}img{max-width:100%}.warning{background:#fff1d2;padding:1em}.scroll{overflow:auto;max-height:36em}table{border-collapse:collapse}th,td{border:1px solid #bbb;padding:.3em;white-space:nowrap}th{position:sticky;top:0;background:#eee}</style></head><body>',
        '<h1>Eksplorativ PSI-rapport</h1>',
        '<p class="warning">Kun til forskning og validering; ikke klinisk valideret. Regions-BAM kan mangle konkurrerende junctions. Pools er readvægtede og er ikke individuelle kontroller eller biologiske replikater. Der er ikke udført statistisk test eller outlier-test. FRASERs splice-site-PSI og rMATS event-PSI er forskellige mål.</p>',
        '<h2>rMATS: read-kategorier</h2><p>Kategorierne nedenfor er værktøjets egne koder. USED er anvendte alignments, CLIPPED er udeladte clipped alignments, og total er samlet antal. Se den fulde log for øvrige kategorier.</p><pre>',
        if (length(outcome_lines)) paste(escape_html(outcome_lines), collapse = "\n") else "Read-kategorier mangler; undersøg rMATS-loggen.", '</pre>',
        paste0('<p>Variant: ', escape_html(variant$chrom), ':', variant$start, '-', variant$end,
               ' (VCF-REF-interval; ', escape_html(variant$ref), ' &gt; ', escape_html(variant$alt),
               '). Intervallet omfatter eventuel ankerbase. Kontrollér referenceversion og normalisering.</p>'),
        '<h2>Referencetranskript og eventmodeller</h2>',
        paste0('<p>Valgt transkript: ', escape_html(transcript), '; ',
               escape_html(danish_text(variant_exon_description(variant, exons))),
               '. Exoner nummereres fra 5′ mod 3′; genomiske koordinater stiger mod højre. Overlap med en VCF-ankerbase viser ikke i sig selv, at en ændret base overlapper et exon.</p>'),
        '<img src="gene_overview.svg" alt="Referencetranskriptets exoner og variant"><p>Blå: exoner i valgt transkript. Rød stiplet linje: VCF REF-start. Modellerne viser filtrerede events; referenceannotation er ikke bevis for ekspression.</p>',
        '<p>FRASER viser junctionintervallet, ikke en klassifikation af exonoverspring. Exontilknytning kræver eksakt grænse. rMATS viser skematiske alternative forløb inklusive flankerende exoner; de er ikke rekonstruerede fuldlængde-isoformer og kan stamme fra andre transkripter.</p>',
        '<p>Prioritering: relevant donor- eller acceptorgrænse højst 100 bp fra et prædikteret sted. Annoterede steder i valgt transkript kræver DS ≥0,50; uannoterede steder kræver DS ≥0,30 og er kun mulige kryptiske kandidater. Kilderne er ikke uafhængige. Nærhed beviser hverken korrekt gain/loss-retning eller årsagssammenhæng.</p>',
        if (!nrow(sites)) '<p class="warning">Ingen informative prædiktioner; alle filtrerede events vises nedenfor.</p>' else
            if (!any(sites$eligible)) '<p>Ingen prædiktioner opfylder tærsklerne; alle filtrerede events bevares nedenfor.</p>',
        '<details><summary>Prædiktioner og tærskler</summary>', html_table(sites), '</details>',
        '<p>Patient nt sammenlignes med pool nt, og patient puro med pool puro. Begge kræver understøttelse ≥20 og |patient-PSI − pool-PSI| ≥0,20. FRASER bruger nævneren; rMATS bruger inklusions- plus overspringtællinger. Tærsklerne er eksplorative, ikke et valideret konfidensniveau. Manglende værdier er ikke nul.</p>',
        paste0('<p>Kun events på genets kromosom og streng vises: ', escape_html(gene$gene),
               ' (', escape_html(gene$strand), '). Dette beviser ikke, at en FRASER-junction tilhører genet.</p>'),
        '<p>Figurerne viser højst 20 sammenligninger efter absolut ΔPSI. FRASER-tællinger er tæller/nævner; rMATS-tællinger er inklusion/overspring. FRASER-koordinater er 1-baserede; rMATS-start er 0-baseret og slut eksklusiv. Ufiltrerede data bevares separat.</p>',
        '<p>Variantafstand måles til nærmeste rapporterede grænse. Et FRASER-junctioninterval er ikke nødvendigvis et splice-site. rMATS-overlap kan gælde flankerende exoner. Nærhed beviser ikke, at varianten forårsager eventet.</p>',
        '<h2>Prædiktionsprioriterede sammenligninger</h2>', html_table(priority), model_html(priority),
        if (!nrow(sites) || !any(sites$eligible)) '<details open><summary>Øvrige filtrerede sammenligninger og modeller</summary>' else
            '<details><summary>Øvrige filtrerede sammenligninger og modeller</summary>',
        html_table(other), model_html(other),
        '<h3>FRASER psi5</h3>', if (nrow(selected$psi5)) '<img src="psi5.svg" alt="FRASER psi5">' else NULL,
        '<h3>FRASER psi3</h3>', if (nrow(selected$psi3)) '<img src="psi3.svg" alt="FRASER psi3">' else NULL,
        '<h3>rMATS: junctionbaserede events (JC)</h3>',
        '<p>PSI beregnes ud fra tællinger og effektive formlængder. Kontrollér parametre og udelukkede reads i rMATS-loggen. JCEC og råfiler bevares separat. Paired-end, fr-firststrand og 151 bp antages; clipped alignments udelades. Disse antagelser skal verificeres for hver prøve.</p>',
        if (nrow(selected$rmats)) '<img src="rmats.svg" alt="rMATS JC event PSI">' else NULL,
        '</details></body></html>')
    writeLines(html, file.path(output, "index.html"), useBytes = TRUE)
    writeLines("COMPLETE - exploratory report, not clinically validated", file.path(output, "STATUS.txt"))
    cat("PSI pilot report created: ", output, "\n", sep = "")
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args) %in% c(6L, 7L))
        stop("Usage: Rscript render_psi_pilot.R FRASER_DIR RMATS_DIR VARIANT_VCF GENE_GTF TRANSCRIPT NEW_OUTPUT_DIR [EVIDENCE_TSV]", call. = FALSE)
    render_psi_pilot(args[[1L]], args[[2L]], args[[3L]], args[[4L]], args[[5L]], args[[6L]],
                     if (length(args) == 7L) args[[7L]] else NULL)
}
