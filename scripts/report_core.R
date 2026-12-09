# Read annotations and allele counts for the report.
html_escape <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
}

report_value <- function(x) {
    if (length(x) != 1L || is.na(x)) return("NA")
    if (is.numeric(x) && is.finite(x)) {
        if (x != 0 && abs(x) < 0.00005) return(if (x > 0) "<0.0001" else ">-0.0001")
        return(format(round(x, 4L), scientific = FALSE, trim = TRUE, digits = 15L))
    }
    as.character(x)
}

plot_bank_comparison <- function(path, summary, details, candidate_ids) {
    marked <- summary[summary$near_variant | summary$junction_id %in% candidate_ids, , drop = FALSE]
    if (!nrow(marked)) return(FALSE)
    if (file.exists(path)) stop_input("Bank plot already exists: ", path)
    grDevices::svg(path, width = 11, height = max(4, 2.5 + nrow(marked) * 0.45))
    on.exit(grDevices::dev.off())
    values <- c(marked$patient_reads, details$control_reads[details$junction_id %in% marked$junction_id])
    values <- values[is.finite(values)]
    xmax <- max(c(1, values))
    graphics::par(mar = c(5, 6, 3, 2))
    graphics::plot(NA, xlim = c(0, xmax), ylim = c(0.5, nrow(marked) + 0.5),
                   xlab = "Observerede junctionreads (rå tællinger)", ylab = "",
                   yaxt = "n", main = "Patient og individuelle bankkontroller")
    for (i in seq_len(nrow(marked))) {
        y <- nrow(marked) - i + 1L
        is_candidate <- marked$junction_id[i] %in% candidate_ids
        color <- if (is_candidate) "#b31b1b" else "#a66b00"
        graphics::axis(2, at = y, labels = marked$junction_id[i], las = 1, col.axis = color)
        controls <- details$control_reads[details$junction_id == marked$junction_id[i]]
        controls <- controls[is.finite(controls)]
        if (length(controls)) {
            offsets <- if (length(controls) == 1L) 0 else seq(-0.2, 0.2, length.out = length(controls))
            graphics::points(controls, y + offsets, pch = 16, col = "#2369b2")
        }
        if (is.finite(marked$patient_reads[i]))
            graphics::points(marked$patient_reads[i], y, pch = 18, col = "black", cex = 1.3)
    }
    graphics::legend("topright", legend = c("Patient", "Observeret kontrol"),
                     pch = c(18, 16), col = c("black", "#2369b2"), bty = "n")
    TRUE
}

parse_vep <- function(path, gene, tx) {
    lines <- readLines(path, warn = FALSE)
    header <- lines[startsWith(lines, "##INFO=<ID=CSQ,")]
    if (length(header) == 0L) return(data.frame(status = "VEP CSQ header missing"))
    if (length(header) != 1L || !grepl("Format: ", header, fixed = TRUE)) stop_input("Invalid VEP CSQ header: ", path)
    fieldtext <- sub('".*$', "", sub("^.*Format: ", "", header))
    fields <- strsplit(fieldtext, "|", fixed = TRUE)[[1L]]
    if (!all(c("SYMBOL", "Feature", "Consequence") %in% fields) || anyDuplicated(fields)) stop_input("VEP CSQ field schema incomplete.")
    row <- lines[!startsWith(lines, "#") & nzchar(lines)]
    if (length(row) != 1L) stop_input("Invalid VEP data rows.")
    info <- strsplit(strsplit(row, "\t", fixed = TRUE)[[1L]][8L], ";", fixed = TRUE)[[1L]]
    csq <- info[startsWith(info, "CSQ=")]
    if (length(csq) == 0L) return(data.frame(status = "VEP CSQ not present"))
    if (length(csq) != 1L) stop_input("Multiple CSQ entries in VEP INFO.")
    annotations <- strsplit(sub("^CSQ=", "", csq), ",", fixed = TRUE)[[1L]]
    records <- lapply(annotations, function(a) {
        v <- strsplit(paste0(a, "|END"), "|", fixed = TRUE)[[1L]]
        v <- v[-length(v)]
        if (length(v) > length(fields)) stop_input("VEP CSQ has more fields than header.")
        length(v) <- length(fields)
        setNames(as.list(v), fields)
    })
    records <- Filter(function(x) identical(x$SYMBOL, gene) && identical(x$Feature, tx), records)
    if (!length(records)) return(data.frame(status = "Selected transcript not annotated by VEP"))
    show <- intersect(c("Feature", "Consequence", "IMPACT", "HGVSc", "HGVSp", "EXON", "INTRON", "CLIN_SIG"), fields)
    result <- do.call(rbind, lapply(records, function(x) as.data.frame(x[show], stringsAsFactors = FALSE)))
    result[is.na(result) | result == ""] <- "not provided"
    result
}

parse_online_vep <- function(path, gene, tx) {
    required <- c("status", "Feature", "Consequence", "IMPACT", "HGVSc", "HGVSp",
                  "EXON", "INTRON", "gene_symbol", "gene_id", "biotype", "canonical",
                  "strand", "protein_start", "protein_end", "amino_acids", "codons",
                  "existing_variation", "clinical_significance", "most_severe_consequence")
    files <- file.path(path, c("annotations.tsv", "response.json", "provenance.json"))
    if (!dir.exists(path) || any(!file.exists(files)) ||
        any(file.info(files)$size == 0)) stop_input("Online VEP result is incomplete: ", path)
    result <- read.delim(files[1L], check.names = FALSE, colClasses = "character",
                         quote = "", comment.char = "")
    if (!identical(names(result), required) || !nrow(result) ||
        anyNA(result$status) || any(!result$status %in%
            c("annotation_present", "selected_transcript_not_annotated")) ||
        anyDuplicated(result)) stop_input("Invalid online VEP annotations: ", files[1L])
    selected <- result$status == "annotation_present"
    if (any(selected) && (any(result$gene_symbol[selected] != gene) ||
                          any(result$Feature[selected] != tx)))
        stop_input("Online VEP annotations do not match requested gene or transcript.")
    if (any(!selected) && (sum(!selected) != 1L || nrow(result) != 1L))
        stop_input("Online VEP not-annotated status must be a single record.")
    result
}

clinvar_search_url <- function(chrom, pos, ref) {
    if (length(chrom) != 1L || is.na(chrom) ||
        !grepl("^(chr)?([0-9]+|X|Y|M|MT)$", chrom, ignore.case = TRUE) ||
        length(pos) != 1L || !is.numeric(pos) || !is.finite(pos) || pos < 1 || pos != floor(pos) ||
        length(ref) != 1L || is.na(ref) || !grepl("^[ACGT]+$", ref))
        stop_input("Invalid variant coordinates for ClinVar search.")
    chromosome <- sub("^chr", "", chrom, ignore.case = TRUE)
    if (toupper(chromosome) %in% c("M", "MT")) chromosome <- "MT"
    term <- paste0(chromosome, "[chr] AND ", pos, ":", pos + nchar(ref) - 1, "[chrpos38]")
    paste0("https://www.ncbi.nlm.nih.gov/clinvar/?term=", utils::URLencode(term, reserved = TRUE))
}

parse_spliceai <- function(info, gene) {
    tag <- strsplit(info, ";", fixed = TRUE)[[1L]]
    tag <- tag[startsWith(tag, "SpliceAI=")]
    if (!length(tag) || tag[1L] %in% c("SpliceAI=", "SpliceAI=.")) return(data.frame(status = "SpliceAI annotation unavailable"))
    if (length(tag) != 1L) stop_input("Multiple SpliceAI INFO entries.")
    entries <- strsplit(sub("^SpliceAI=", "", tag), ",", fixed = TRUE)[[1L]]
    vals <- lapply(entries, function(x) strsplit(x, "|", fixed = TRUE)[[1L]])
    if (any(lengths(vals) != 10L)) stop_input("Invalid SpliceAI annotation format.")
    vals <- Filter(function(x) x[2L] == gene, vals)
    if (!length(vals)) return(data.frame(status = "SpliceAI annotation unavailable for selected gene"))
    names <- c("ALLELE", "SYMBOL", "DS_AG", "DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL")
    result <- as.data.frame(do.call(rbind, vals), stringsAsFactors = FALSE)
    colnames(result) <- names
    result
}

splice_site_evidence <- function(spliceai, sai, variant, chrom, strand, samples, junctions, region_start, region_end) {
    if (!strand %in% c("+", "-")) stop_input("Transcript strand is required for splice-site evidence.")
    if (!all(c("label", "condition") %in% names(samples)) ||
        any(!samples$label %in% names(junctions))) stop_input("Splice-site evidence requires sample counts.")
    columns <- c("DS_AG", "DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL")
    sources <- list(standard_SpliceAI = spliceai, transcript_SAI10k_input = sai$scores)
    rows <- list()
    add <- function(source, event, score, offset, position, sample, condition, status, observed) {
        rows[[length(rows) + 1L]] <<- data.frame(source = source, event = event, delta_score = score,
            offset_bp = offset, site_position_1based = position, sample = sample, condition = condition,
            observation = status, observed_junctions_and_reads = observed, stringsAsFactors = FALSE)
    }
    for (source in names(sources)) {
        scores <- sources[[source]]
        if (is.null(scores) || !nrow(scores) || !all(c("ALLELE", columns) %in% names(scores))) {
            add(source, NA_character_, NA_real_, NA_real_, NA_real_, NA_character_, NA_character_,
                "prediction_unavailable", NA_character_)
            next
        }
        scores <- scores[!is.na(scores$ALLELE) & scores$ALLELE == variant$alt, , drop = FALSE]
        if (!nrow(scores)) {
            add(source, NA_character_, NA_real_, NA_real_, NA_real_, NA_character_, NA_character_,
                "prediction_unavailable_for_alt", NA_character_)
            next
        }
        for (i in seq_len(nrow(scores))) for (event in c("AG", "AL", "DG", "DL")) {
            score <- suppressWarnings(as.numeric(as.character(scores[[paste0("DS_", event)]][i])))
            offset <- suppressWarnings(as.numeric(as.character(scores[[paste0("DP_", event)]][i])))
            valid_score <- is.finite(score) && score >= 0 && score <= 1
            valid_offset <- is.finite(offset) && offset == floor(offset) && variant$pos + offset >= 1
            position <- if (valid_score && valid_offset && score > 0) variant$pos + offset else NA_real_
            for (s in seq_len(nrow(samples))) {
                sample <- samples$label[s]
                status <- if (!valid_score || !valid_offset) "score_or_position_unavailable" else if (score == 0) "zero_score_no_informative_site" else
                    if (position < region_start || position > region_end) "outside_extracted_region" else "not_observed_coverage_unassessed"
                observed <- NA_character_
                if (status == "not_observed_coverage_unassessed" && nrow(junctions)) {
                    left_boundary <- if (event %in% c("DG", "DL")) strand == "+" else strand == "-"
                    boundary <- if (left_boundary) junctions$intron_start_0 else junctions$intron_end_0 + 1
                    matches <- which(!is.na(junctions$strand) & junctions$strand == strand &
                        junctions$chrom == chrom & boundary == position &
                        !is.na(junctions[[sample]]) & junctions[[sample]] > 0)
                    if (length(matches)) {
                        status <- "junction_at_site_observed"
                        observed <- paste(paste0(junctions$junction_id[matches], ":", junctions[[sample]][matches]), collapse = "; ")
                    }
                }
                add(source, event, if (valid_score) score else NA_real_, if (valid_offset) offset else NA_real_,
                    position, sample, samples$condition[s], status, observed)
            }
        }
    }
    do.call(rbind, rows)
}

read_ase_counts <- function(path, chrom, pos, ref, alt) {
    data <- read.csv(path, colClasses = "character", comment.char = "#", check.names = FALSE)
    needed <- c("contig", "position", "refAllele", "altAllele", "refCount", "altCount")
    if (!all(needed %in% names(data))) stop_input("ASEReadCounter output missing required columns: ", path)
    if (nrow(data) > 1L) stop_input("ASEReadCounter returned multiple records: ", path)
    if (!nrow(data)) return(list(status = "not_reported_by_ASEReadCounter", ref = NA_integer_, alt = NA_integer_, total = NA_integer_, fraction = NA_real_))
    if (anyNA(data[1L, c("contig", "position", "refAllele", "altAllele")]) ||
        data$contig != chrom || data$position != pos || data$refAllele != ref || data$altAllele != alt) stop_input("ASEReadCounter variant mismatch: ", path)
    counts <- suppressWarnings(as.numeric(c(data$refCount, data$altCount)))
    if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts))) stop_input("Invalid ASE counts: ", path)
    total <- sum(counts)
    list(status = if (total == 0) "zero_informative_reads" else if (total < 10) "low_depth_exploratory" else "counts_available_exploratory",
         ref = counts[1L], alt = counts[2L], total = total, fraction = if (total) counts[2L] / total else NA_real_)
}

score_band <- function(value) {
    x <- suppressWarnings(as.numeric(as.character(value)))
    if (length(x) != 1L || !is.finite(x) || x < 0 || x > 1) return("unavailable")
    if (x < 0.2) return("low")
    if (x < 0.5) return("recall")
    if (x < 0.8) return("recommended")
    "precision"
}

html_table <- function(data, highlight = NULL, score_columns = character(), candidate = NULL, link_columns = list()) {
    if (!nrow(data)) return("<p>Ingen data.</p>")
    cells <- function(row, tag) paste0("<", tag, ">", html_escape(vapply(row, report_value, "")), "</", tag, ">", collapse = "")
    row_cells <- function(i) {
        paste(vapply(seq_along(data), function(j) {
            value <- data[[j]][i]
            text <- report_value(value)
            if (names(data)[j] %in% names(link_columns)) {
                url <- link_columns[[names(data)[j]]]
                return(paste0('<td><a href="', html_escape(url), '">', html_escape(text), "</a></td>"))
            }
            if (names(data)[j] %in% score_columns) {
                band <- score_band(value)
                if (band != "unavailable") text <- report_value(as.numeric(as.character(value)))
                return(paste0('<td class="score-', band, '" title="SpliceAI: ', band, '">',
                              html_escape(text), ' <small>(', band, ')</small></td>'))
            }
            paste0("<td>", html_escape(text), "</td>")
        }, ""), collapse = "")
    }
    paste0("<table><thead><tr>", cells(names(data), "th"), "</tr></thead><tbody>",
           paste(vapply(seq_len(nrow(data)), function(i) {
               classes <- c(if (!is.null(highlight) && isTRUE(highlight[i])) "near-variant",
                            if (!is.null(candidate) && isTRUE(candidate[i])) "candidate")
               paste0(if (length(classes)) paste0('<tr class="', paste(classes, collapse = " "), '">') else "<tr>",
                      row_cells(i), "</tr>")
           }, ""),
                 collapse = ""), "</tbody></table>")
}

html_scroll_table <- function(data, label, highlight = FALSE, near_variant = FALSE) {
    if (!nrow(data)) return("<p>Ingen data.</p>")
    cells <- function(row, tag) paste0("<", tag, " title=\"", html_escape(vapply(row, report_value, "")),
                                       "\">", html_escape(vapply(row, report_value, "")),
                                       "</", tag, ">", collapse = "")
    paste0('<div class="scroll-table-x" role="region" aria-label="', html_escape(label),
           '" tabindex="0"><div class="scroll-table" tabindex="0"><table><thead><tr>', cells(names(data), "th"),
           "</tr></thead><tbody>",
           paste(vapply(seq_len(nrow(data)), function(i) {
                 classes <- c(if (isTRUE(rep_len(near_variant, nrow(data))[i])) "near-variant",
                              if (isTRUE(rep_len(highlight, nrow(data))[i])) "candidate")
                 paste0(if (length(classes)) paste0('<tr class="', paste(classes, collapse = " "), '">') else "<tr>",
                        cells(data[i, ], "td"), "</tr>")
           }, ""),
                 collapse = ""),
           "</tbody></table></div></div>")
}

site_evidence_section <- function(data, source, title, sai_prediction = NULL) {
    if (!all(c("source", "event", "delta_score", "observation") %in% names(data)) ||
        !is.numeric(data$delta_score)) stop_input("Invalid splice-site evidence for report.")
    rows <- data[!is.na(data$source) & data$source == source, , drop = FALSE]
    unavailable <- nrow(rows) == 0L || any(is.na(rows$delta_score) | !is.finite(rows$delta_score))
    selected <- rows[!is.na(rows$delta_score) & is.finite(rows$delta_score) &
                     rows$delta_score >= 0.5, , drop = FALSE]
    effects <- c(AG = "Acceptor gain", AL = "Acceptor loss", DG = "Donor gain", DL = "Donor loss")
    if (nrow(selected)) {
        if (anyNA(selected$event) || any(!selected$event %in% names(effects)))
            stop_input("Invalid splice-site evidence event.")
        selected$predicted_site_effect <- unname(effects[selected$event])
        selected <- selected[append(setdiff(names(selected), "predicted_site_effect"),
                                    "predicted_site_effect", after = match("event", names(selected)))]
    }
    c(paste0("<h3>", html_escape(title), "</h3>"),
      if (unavailable) '<p class="score-unavailable">Nogle eller alle scores er ikke tilgængelige; se TSV og prædiktionsstatus.</p>',
      if (nrow(selected)) html_scroll_table(selected, paste("Splice-site evidens:", title)) else
          "<p>Ingen tilgængelige scores på mindst 0,5.</p>",
      if (!is.null(sai_prediction)) c(
          "<h4>SAI-10k: samlet prædikteret effekt</h4>",
          "<p>Den samlede SAI-prædiktion vises separat og er ikke nødvendigvis knyttet til en bestemt række ovenfor. Den er ikke filtreret efter delta-score.</p>",
          paste0("<p>Status: ", html_escape(sai_prediction$status), "</p>"),
          html_table(sai_prediction$data)))
}

bank_comparison_tables <- function(data, patient_sample, controls) {
    keys <- c("chrom", "intron_start_0", "intron_end_0", "strand")
    required <- c(keys, "patient_reads", "patient_status", "control_sample", "control_person",
                  "control_reads", "control_status")
    if (!all(required %in% names(data))) stop_input("Bank comparison is missing required columns.")
    if (length(patient_sample) != 1L || is.na(patient_sample) || !nzchar(patient_sample))
        stop_input("Bank comparison requires a patient sample ID.")
    if (!all(c("sample_id", "person_id") %in% names(controls)) ||
        anyNA(controls[c("sample_id", "person_id")]) || anyDuplicated(controls$sample_id) ||
        any(!data$control_sample %in% controls$sample_id))
        stop_input("Invalid bank control metadata.")
    data$patient_sample <- rep(patient_sample, nrow(data))
    data$raw_difference <- data$patient_reads - data$control_reads
    data <- data[order(is.na(data$patient_reads), -data$patient_reads, data$chrom,
                       data$intron_start_0, data$intron_end_0, data$strand, data$control_sample), , drop = FALSE]
    data <- data[c("patient_sample", keys, "patient_reads", "patient_status", "control_sample",
                   "control_person", "control_reads", "control_status", "raw_difference")]
    groups <- split(seq_len(nrow(data)), paste(data$chrom, data$intron_start_0,
                    data$intron_end_0, data$strand, sep = "\t"))
    junctions <- if (!length(groups)) data.frame(patient_sample = character(), chrom = character(),
        intron_start_0 = integer(), intron_end_0 = integer(), strand = character(), patient_reads = numeric(),
        patient_status = character(), controls_observed = integer(), controls_total = integer(),
        observed_median = numeric(), observed_min = numeric(), observed_max = numeric(),
        patient_vs_observed_range = character()) else do.call(rbind, lapply(groups, function(rows) {
        d <- data[rows, , drop = FALSE]
        observed <- d$control_reads[!is.na(d$control_reads)]
        relation <- if (is.na(d$patient_reads[1L])) "patient_not_observed" else
            if (!length(observed)) "no_control_observed" else
            if (d$patient_reads[1L] < min(observed)) "below_observed_range" else
            if (d$patient_reads[1L] > max(observed)) "above_observed_range" else "within_observed_range"
        cbind(d[1L, c("patient_sample", keys, "patient_reads", "patient_status"), drop = FALSE],
              controls_observed = length(observed), controls_total = nrow(d),
              observed_median = if (length(observed)) median(observed) else NA_real_,
              observed_min = if (length(observed)) min(observed) else NA_real_,
              observed_max = if (length(observed)) max(observed) else NA_real_,
              patient_vs_observed_range = relation)
    }))
    junctions <- junctions[order(is.na(junctions$patient_reads), -junctions$patient_reads,
                                  junctions$chrom, junctions$intron_start_0, junctions$intron_end_0,
                                  junctions$strand), , drop = FALSE]
    individuals <- if (!nrow(controls)) data.frame(patient_sample = character(), control_sample = character(),
        control_person = character(), both_observed = integer(), patient_more = integer(),
        equal = integer(), control_more = integer(), patient_only_observed = integer(),
        control_only_observed = integer(), neither_observed = integer()) else
        do.call(rbind, lapply(seq_len(nrow(controls)), function(i) {
            d <- data[data$control_sample == controls$sample_id[i], , drop = FALSE]
            if (nrow(d) && any(d$control_person != controls$person_id[i]))
                stop_input("Bank control person differs from control metadata.")
            p <- !is.na(d$patient_reads)
            c <- !is.na(d$control_reads)
            both <- p & c
            data.frame(patient_sample = patient_sample, control_sample = controls$sample_id[i],
                control_person = controls$person_id[i], both_observed = sum(both),
                patient_more = sum(d$patient_reads[both] > d$control_reads[both]),
                equal = sum(d$patient_reads[both] == d$control_reads[both]),
                control_more = sum(d$patient_reads[both] < d$control_reads[both]),
                patient_only_observed = sum(p & !c), control_only_observed = sum(!p & c),
                neither_observed = sum(!p & !c))
        }))
    list(details = data, junctions = junctions, individuals = individuals)
}

exploratory_junction_usage <- function(data, junctions, variant, patient_sample, controls) {
    selected <- junctions[junctions$reference_status == "selected_transcript", , drop = FALSE]
    if (!nrow(selected)) return(list(status = "Ingen observeret annoteret transkriptjunction.", rows = data.frame()))
    selected <- selected[selected$variant_distance_bp == min(selected$variant_distance_bp), , drop = FALSE]
    if (nrow(selected) != 1L)
        return(list(status = "Flere annoterede junctions er lige nær varianten; automatisk valg er ikke entydigt.", rows = data.frame()))
    j <- selected[1L, ]
    variant_end <- variant$pos + nchar(variant$ref) - 1L
    boundary_distance <- function(p) pmax(variant$pos - p, p - variant_end, 0)
    left_dist <- boundary_distance(j$intron_start_0 + 1L)
    right_dist <- boundary_distance(j$intron_end_0)
    if (left_dist == right_dist)
        return(list(status = "Begge introngrænser er lige nær varianten; konkurrerende grænse er ikke entydig.", rows = data.frame()))
    boundary <- if (left_dist < right_dist) "intron_start_0" else "intron_end_0"
    subset <- data[data$chrom == j$chrom & data$strand == j$strand &
                   data[[boundary]] == j[[boundary]], , drop = FALSE]
    if (!nrow(subset)) return(list(status = "Den valgte junction mangler i banksammenligningen.", rows = data.frame()))
    patient <- subset[!duplicated(subset[c("chrom", "intron_start_0", "intron_end_0", "strand")]), , drop = FALSE]
    pnum <- sum(patient$patient_reads[patient$intron_start_0 == j$intron_start_0 &
                                     patient$intron_end_0 == j$intron_end_0], na.rm = TRUE)
    ptotal <- sum(patient$patient_reads, na.rm = TRUE)
    row <- function(role, id, person, n, total) data.frame(role = role, sample_id = id, person_id = person,
        numerator = n, denominator = total, fraction = if (total >= 20) n / total else NA_real_,
        status = if (total >= 20) "exploratory" else "low_support", stringsAsFactors = FALSE)
    rows <- list(row("patient", patient_sample, NA_character_, pnum, ptotal))
    for (i in seq_len(nrow(controls))) {
        x <- subset[subset$control_sample == controls$sample_id[i], , drop = FALSE]
        n <- sum(x$control_reads[x$intron_start_0 == j$intron_start_0 & x$intron_end_0 == j$intron_end_0], na.rm = TRUE)
        total <- sum(x$control_reads, na.rm = TRUE)
        rows[[length(rows) + 1L]] <- row("control", controls$sample_id[i], controls$person_id[i], n, total)
    }
    list(status = paste("Eksplorativ junctionandel:", j$junction_id, j$chrom, j$intron_start_0,
                        j$intron_end_0, j$strand, "; fælles grænse:", boundary,
                        "; observerede junctions ved grænsen:", nrow(patient),
                        if (nrow(patient) == 1L) "; ingen observeret alternativ junction" else "",
                        "; minimum 20 reads."),
         rows = do.call(rbind, rows))
}

select_junctions <- function(junctions, sample_cols, top, near_limit = Inf) {
    if (!nrow(junctions)) return(junctions)
    counts <- rowSums(junctions[sample_cols])
    ranked <- order(-counts, junctions$junction_id)
    near <- which(junctions$near_variant)
    near <- near[order(junctions$variant_distance_bp[near], -counts[near], junctions$junction_id[near])]
    keep <- unique(c(head(ranked, top), head(near, near_limit)))
    junctions[keep, , drop = FALSE]
}

order_transcript_junctions <- function(data, strand) {
    if (!nrow(data)) return(data)
    if (!strand %in% c("+", "-")) stop_input("Transcript strand is required for junction ordering.")
    direction <- if (strand == "+") 1 else -1
    first <- if (strand == "+") data$intron_start_0 else data$intron_end_0
    second <- if (strand == "+") data$intron_end_0 else data$intron_start_0
    data[order(data$chrom, direction * first, direction * second, data$strand), , drop = FALSE]
}

candidate_junctions <- function(junctions, samples, strand) {
    if (!"condition" %in% names(samples)) return(data.frame())
    patients <- samples$label[samples$condition %in% c("nt", "puro", "treatment_unknown")]
    patients <- intersect(patients, names(junctions))
    if (!length(patients) || !nrow(junctions)) return(junctions[FALSE, , drop = FALSE])
    pieces <- lapply(patients, function(patient) {
        condition <- samples$condition[match(patient, samples$label)]
        matching <- if (condition %in% c("nt", "puro")) paste0("control_", condition) else
            if (condition == "treatment_unknown") "control_nt" else character()
        controls <- intersect(samples$label[samples$condition %in% c("control_unspecified", matching)], names(junctions))
        if (!length(controls)) return(NULL)
        keep <- !is.na(junctions[[patient]]) & junctions[[patient]] >= 20 &
            rowSums(is.na(junctions[controls])) == 0 &
            rowSums(junctions[controls] > 0) == 0
        x <- junctions[keep, , drop = FALSE]
        x$patient_sample <- rep(patient, nrow(x))
        x$patient_reads <- x[[patient]]
        x$reference_samples <- rep(paste(controls, collapse = ", "), nrow(x))
        x$reference_reads <- rep(0, nrow(x))
        x[c("patient_sample", "junction_id", "chrom", "intron_start_0", "intron_end_0",
            "strand", "left_boundary_exon", "right_boundary_exon", "patient_reads",
            "reference_samples", "reference_reads", "variant_distance_bp", "reference_status")]
    })
    pieces <- Filter(Negate(is.null), pieces)
    if (!length(pieces)) return(junctions[FALSE, , drop = FALSE])
    order_transcript_junctions(do.call(rbind, pieces), strand)
}

selected_exons <- function(reference, tx) {
    records <- strsplit(reference$lines, "\t", fixed = TRUE)
    records <- Filter(function(x) length(x) >= 9L && x[3L] == "exon" && {
        m <- regmatches(x[9L], regexec('(?:^|;[[:space:]]*)transcript_id "([^"]+)"', x[9L], perl = TRUE))[[1L]]
        length(m) > 1L && identical(m[2L], tx)
    }, records)
    if (!length(records) || !reference$strand %in% c("+", "-")) stop_input("Selected transcript exons or strand missing.")
    e <- unique(data.frame(start = as.integer(vapply(records, `[`, "", 4L)),
                           end = as.integer(vapply(records, `[`, "", 5L))))
    if (anyNA(e) || any(e$start < 1L | e$end < e$start)) stop_input("Invalid exon coordinates.")
    e <- e[order(e$start, decreasing = reference$strand == "-"), , drop = FALSE]
    e$exon <- seq_len(nrow(e))
    e
}

exon_depth_overview <- function(reference, tx, bams, labels, output, logs, figure) {
    exons <- selected_exons(reference, tx)
    if (length(bams) != length(labels) || !length(bams)) stop_input("Invalid exon depth inputs.")
    rows <- list()
    for (i in seq_along(bams)) for (j in seq_len(nrow(exons))) {
        e <- exons[j, ]
        prefix <- file.path(logs, sprintf("exon_depth_%03d_%03d", i, j))
        depthfile <- paste0(prefix, ".tsv")
        run_checked("samtools", c("depth", "-aa", "-r",
            paste0(reference$chrom, ":", e$start, "-", e$end), bams[i]),
            depthfile, paste0(prefix, ".err"))
        d <- read.delim(depthfile, header = FALSE, colClasses = c("character", "integer", "numeric"))
        if (ncol(d) != 3L || nrow(d) != e$end - e$start + 1L ||
            any(d[[1L]] != reference$chrom) || !identical(d[[2L]], seq.int(e$start, e$end)) ||
            anyNA(d[[3L]]) || any(d[[3L]] < 0))
            stop_input("Invalid exon depth output: ", depthfile)
        rows[[length(rows) + 1L]] <- data.frame(sample = labels[i], exon = e$exon,
            chrom = reference$chrom, start_1 = e$start, end_1 = e$end, mean_depth = mean(d[[3L]]))
        if (!file.remove(depthfile)) stop_input("Could not remove temporary exon depth file: ", depthfile)
    }
    data <- do.call(rbind, rows)
    write.table(data, output, sep = "\t", quote = FALSE, row.names = FALSE)
    grDevices::svg(figure, width = max(10, nrow(exons) * 0.6), height = 6)
    on.exit(grDevices::dev.off())
    values <- matrix(data$mean_depth, nrow = nrow(exons))
    colors <- rep(c("#264C97", "#5E95D6", "#00805F"), length.out = length(labels))
    if (length(labels) > 2L) colors[3:length(labels)] <- "#00805F"
    graphics::layout(matrix(c(1, 2), ncol = 1), heights = c(4, 1))
    graphics::par(mar = c(3, 5, 2, 2))
    graphics::matplot(seq_len(nrow(exons)), values, type = "b", lty = 1, pch = 16,
                      col = colors, xaxt = "n", xlab = "Exon (transcript direction)",
                      ylab = "Mean depth (raw alignments)", ylim = c(0, max(1, values)))
    graphics::axis(1, at = seq_len(nrow(exons)), labels = paste0("E", exons$exon))
    graphics::legend("topright", legend = labels, col = colors, lty = 1, pch = 16, cex = 0.75)
    graphics::par(mar = c(1, 5, 0, 2))
    graphics::plot.new()
    graphics::plot.window(xlim = c(0.5, nrow(exons) + 0.5), ylim = c(0, 1), xaxs = "i", yaxs = "i")
    graphics::segments(1, 0.5, nrow(exons), 0.5)
    graphics::rect(exons$exon - 0.2, 0.3, exons$exon + 0.2, 0.7, col = "#d428d4", border = "#862086")
    graphics::mtext("Exons (schematic)", side = 2, line = 2, cex = 0.75)
    invisible(data)
}

write_junction_bed <- function(junctions, path, candidate_ids) {
    if (!"junction_id" %in% names(junctions) ||
        length(candidate_ids) && (anyNA(candidate_ids) || any(!nzchar(candidate_ids))))
        stop_input("Invalid junction IDs for the IGV BED track.")
    candidate_ids <- unique(as.character(candidate_ids))
    if (length(setdiff(candidate_ids, junctions$junction_id)))
        stop_input("Candidate junction ID is absent from the junction table.")
    junctions <- junctions[match(candidate_ids, junctions$junction_id), , drop = FALSE]
    bed <- data.frame(chrom = junctions$chrom, start = junctions$intron_start_0,
        end = junctions$intron_end_0, name = junctions$junction_id, score = rep(0L, nrow(junctions)),
        strand = ifelse(junctions$strand %in% c("+", "-"), junctions$strand, "."))
    write.table(bed, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

marked_plot_junctions <- function(junctions, samples, chrom, strand) {
    if (is.null(junctions)) return(data.frame())
    candidates <- candidate_junctions(junctions, samples, strand)
    ids <- if ("junction_id" %in% names(candidates)) candidates$junction_id else character()
    marked <- junctions[junctions$chrom == chrom &
        (junctions$near_variant | junctions$junction_id %in% ids), , drop = FALSE]
    marked$highlight <- ifelse(marked$junction_id %in% ids, "candidate", "near_variant")
    order_transcript_junctions(marked, strand)
}

junction_arc_coordinates <- function(start, end, baseline) {
    if (length(start) != 1L || length(end) != 1L || length(baseline) != 1L ||
        any(!is.finite(c(start, end, baseline))) || start > end)
        stop_input("Invalid junction arc coordinates.")
    if (start == end) return(list(x = start, y = baseline))
    x <- seq(start, end, length.out = 100L)
    list(x = x, y = baseline + 0.36 * sin(pi * (x - start) / (end - start)))
}

plot_junction_arcs <- function(path, junctions, samples, reference, tx, variant_pos = NULL) {
    exons <- selected_exons(reference, tx)
    marked <- marked_plot_junctions(junctions, samples, reference$chrom, reference$strand)
    marked <- marked[!is.na(marked$strand) & marked$strand == reference$strand &
                         marked$intron_start_0 + 1L >= min(exons$start) &
                         marked$intron_end_0 <= max(exons$end), , drop = FALSE]
    shown <- head(marked, 40L)
    grDevices::svg(path, width = 13, height = max(5, 2.8 + nrow(shown) * 0.45))
    on.exit(grDevices::dev.off())
    graphics::par(mar = c(5, 7, 4, 2), xpd = FALSE)
    graphics::plot.new()
    span <- max(exons$end) - min(exons$start)
    if (span <= 0) stop_input("Invalid selected transcript exon span.")
    x_left <- min(exons$start)
    x_right <- max(exons$end)
    model_y <- nrow(shown) + 1.8
    graphics::plot.window(xlim = c(x_left, x_right + span * 0.34), ylim = c(0, model_y + 1.1),
                          xaxs = "i", yaxs = "i")
    graphics::title(main = "Markerede junctions - valgt transkript", line = 1.5)
    if (!is.null(variant_pos)) {
        if (length(variant_pos) != 1L || !is.finite(variant_pos) || variant_pos < 1 ||
            variant_pos != floor(variant_pos))
            stop_input("Invalid variant position for junction arcs.")
        if (variant_pos >= x_left && variant_pos <= x_right)
            graphics::abline(v = variant_pos, col = "#d00000", lwd = 1.5)
        else
            graphics::mtext("Varianten ligger uden for transkriptets viste interval", side = 3, line = 0, cex = 0.75)
    }
    graphics::segments(x_left, model_y, x_right, model_y, col = "#6b7280", lwd = 2)
    graphics::rect(exons$start, model_y - 0.13, exons$end, model_y + 0.13,
                   col = "#526989", border = "#263b52")
    graphics::text((exons$start + exons$end) / 2, model_y + 0.4,
                   paste0("E", exons$exon), cex = 0.7)
    graphics::text(x_left, model_y - 0.55,
                   if (reference$strand == "-") "5' til 3': <-" else "5' til 3': ->",
                   adj = 0, cex = 0.8)
    if (!nrow(shown)) graphics::text((x_left + x_right) / 2, model_y / 2,
                                     "Ingen markerede junctions i transkriptets interval")
    for (i in seq_len(nrow(shown))) {
        row <- shown[i, ]
        y <- nrow(shown) - i + 0.6
        start <- row$intron_start_0 + 1
        end <- row$intron_end_0
        arc <- junction_arc_coordinates(start, end, y)
        col <- if (row$highlight == "candidate") "#b52c2c" else "#bd7800"
        graphics::lines(arc$x, arc$y, col = col, lwd = 2)
        graphics::points(c(start, end), c(y, y), pch = 16, cex = 0.55, col = col)
        graphics::text(mean(c(start, end)), max(arc$y) + 0.1, row$junction_id, cex = 0.8)
    }
    graphics::legend(x_right + span * 0.02, model_y - 0.7,
                     legend = c("Kandidat", "Naer variant"), col = c("#b52c2c", "#bd7800"),
                     lwd = 2, bty = "n", cex = 0.8)
    graphics::axis(1, at = pretty(c(x_left, x_right), n = 5))
    graphics::mtext("Genomisk position (1-baseret)", side = 1, line = 2.8)
    invisible(list(shown = nrow(shown), omitted = nrow(marked) - nrow(shown)))
}

plot_junction_labels <- function(data) {
    compact <- function(x) {
        x <- gsub("exon ", "E", x, fixed = TRUE)
        x <- gsub(" (exact)", "", x, fixed = TRUE)
        x <- sub(" \\(nearest; ([0-9]+) bp\\)", " (~\\1bp)", x)
        x
    }
    paste0(data$junction_id, "  ", compact(data$left_boundary_exon), " - ",
           compact(data$right_boundary_exon), " [", data$strand, "]",
           ifelse(data$near_variant, " *", ""))
}

report_sample_labels <- function(samples) {
    if (!all(c("label", "condition") %in% names(samples)) || anyNA(samples[c("label", "condition")]) ||
        anyDuplicated(samples$label) ||
        any(!samples$condition %in% c("nt", "puro", "treatment_unknown",
                                      "control_unspecified", "control_nt", "control_puro")))
        stop_input("Invalid sample labels for report.")
    controls <- startsWith(samples$condition, "control_")
    patients <- !controls
    result <- character(nrow(samples))
    unspecified <- samples$condition == "control_unspecified"
    result[unspecified] <- paste0("Ctl ", seq_len(sum(unspecified)))
    matched <- samples$condition %in% c("control_nt", "control_puro")
    result[matched] <- paste0("Pool ", sub("^control_", "", samples$condition[matched]))
    result[patients] <- if (sum(patients) == 1L) "Patient" else
        paste0("Patient ", samples$condition[patients])
    if (anyDuplicated(result) || anyNA(result) || any(!nzchar(result)))
        stop_input("Ambiguous report sample labels.")
    setNames(result, samples$label)
}

report_display_data <- function(data, aliases, control_aliases = character(), junction_columns = FALSE,
                                patient_aliases = aliases) {
    if (is.null(data) || !is.data.frame(data)) return(data)
    replace_exact <- function(x, map) {
        x <- as.character(x)
        i <- match(x, names(map))
        if (any(!is.na(x) & is.na(i))) stop_input("Missing report display label for a sample.")
        x[!is.na(i)] <- unname(map[i[!is.na(i)]])
        x
    }
    for (col in intersect(names(data), c("sample", "label")))
        data[[col]] <- replace_exact(data[[col]], aliases)
    if ("patient_sample" %in% names(data))
        data$patient_sample <- replace_exact(data$patient_sample, patient_aliases)
    if ("control_sample" %in% names(data))
        data$control_sample <- replace_exact(data$control_sample, control_aliases)
    if ("sample_id" %in% names(data)) {
        if ("role" %in% names(data)) {
            patient <- !is.na(data$role) & data$role == "patient"
            control <- !is.na(data$role) & data$role == "control"
            if (any(!is.na(data$sample_id) & !patient & !control))
                stop_input("Missing report role for a sample.")
            data$sample_id[patient] <- replace_exact(data$sample_id[patient], patient_aliases)
            data$sample_id[control] <- replace_exact(data$sample_id[control], control_aliases)
        } else data$sample_id <- replace_exact(data$sample_id, c(control_aliases, aliases))
    }
    if ("reference_samples" %in% names(data)) data$reference_samples <- vapply(data$reference_samples, function(x) {
        if (is.na(x)) return(NA_character_)
        paste(replace_exact(strsplit(x, ", ", fixed = TRUE)[[1L]], aliases), collapse = ", ")
    }, "")
    if ("person_id" %in% names(data)) data$person_id <- NULL
    if ("control_person" %in% names(data)) data$control_person <- NULL
    if (junction_columns) for (i in seq_along(aliases)) {
        names(data)[names(data) == names(aliases)[i]] <- paste0(aliases[i], " Raw")
        names(data)[names(data) == paste0(names(aliases)[i], "_per_million_mapped")] <- paste0(aliases[i], " PM")
    }
    short <- c(junction_id = "Junction", chrom = "Chr", intron_start_0 = "Intron start (0)",
               intron_end_0 = "Intron end (0)", strand = "Strand",
               left_boundary_exon = "Exon venstre", right_boundary_exon = "Exon højre",
               variant_distance_bp = "Variantafstand bp", reference_status = "Reference")
    if (junction_columns) {
        matches <- match(names(data), names(short))
        names(data)[!is.na(matches)] <- unname(short[matches[!is.na(matches)]])
    }
    data
}

report_run_details <- function(project, cli_args, options, script) {
    provenance <- file.path(project, "tmp", "report_provenance.txt")
    values <- list(server = "Ikke tilgængelig", image = "Ikke tilgængeligt",
                   image_id = "Ikke tilgængeligt", invocation = NULL,
                   command_label = "Faktisk Rscript-kald (ikke nødvendigvis genkørbart)",
                   command = paste(c("Rscript", shQuote(script, type = "sh"),
                                     shQuote(cli_args, type = "sh")), collapse = " "))
    if (file.exists(provenance)) {
        lines <- readLines(provenance, warn = FALSE, encoding = "UTF-8")
        value <- function(key) {
            prefix <- paste0(key, ": ")
            match <- lines[startsWith(lines, prefix)]
            if (length(match) != 1L || !nzchar(substring(match, nchar(prefix) + 1L)))
                stop_input("Invalid launcher report provenance: ", key)
            substring(match, nchar(prefix) + 1L)
        }
        values$server <- value("Server")
        values$image <- value("Image")
        values$image_id <- value("Image-ID")
        values$invocation <- value("Original invocation")
        values$command <- value("Reconstructed launcher command")
        values$command_label <- "Genkørbar launcherkommando, rekonstrueret ud fra de validerede valg"
    }
    labels <- c("-variant" = "Variant / VCF", "-gene" = "Gen", "-tx" = "Transkript",
                "-s" = "Prøve-ID", "-gt" = "Genotype", "-bam" = "BAM-mappe",
                "-refs" = "Reference-BAM-mappe", "-g" = "Referencegenom", "-gtf" = "GTF",
                "-vep" = "VEP-cache", "-online-vep" = "Online VEP-resultat",
                "-p" = "Outputmappe", "-project-dir" = "Projektmappe",
                "-bank" = "Junctionbank", "-bank-person" = "Patientens bank-person-ID",
                "-bank-nt" = "Kontrolliste nt", "-bank-puro" = "Kontrolliste puro",
                "-bank-condition" = "Enkeltprøvens behandling", "-bank-approved" = "Bank godkendt",
                "-intron-root" = "Intron-kontrol-BAM-rod", "-sai-module" = "SAI-modul",
                "-sai-env" = "SAI-miljø", "-exon-script" = "Exon-script",
                "-gene-models" = "Genmodeller", "-igv-snapshot" = "IGV-snapshot",
                "-bank-subsample-20m" = "Bankens patientforbehandling",
                "-bank-auto-controls" = "Automatisk bankudvalg")
    if (is.null(options[["-gt"]])) options[["-gt"]] <- "unknown"
    if (!is.null(options[["-sai-module"]]) && is.null(options[["-sai-env"]]))
        options[["-sai-env"]] <- "KGA_Splice"
    switches <- c("Junctionbank" = !is.null(options[["-bank"]]),
                  "Intronanalyse" = !is.null(options[["-intron-root"]]),
                  "Exonbin-tællinger" = !is.null(options[["-exon-script"]]),
                  "StringTie-genmodeller" = !is.null(options[["-gene-models"]]),
                  "SAI-10k" = !is.null(options[["-sai-module"]]),
                  "IGV-snapshot" = !is.null(options[["-igv-snapshot"]]))
    options <- options[!vapply(options, is.null, logical(1))]
    keys <- names(options)
    names_shown <- ifelse(keys %in% names(labels), labels[keys], keys)
    values$parameters <- data.frame(Parameter = unname(names_shown),
                                    Værdi = vapply(options, as.character, ""), check.names = FALSE)
    values$parameters <- rbind(values$parameters, data.frame(Parameter = names(switches),
        Værdi = ifelse(switches, "Aktiveret", "Ikke aktiveret"), check.names = FALSE))
    values
}

add_report_contents <- function(doc) {
    sections <- c("1. Variant og beregnede forudsigelser" = "variant",
                  "Eksplorativ PSI-analyse" = "psi",
                  "2. Prøvedata og RNA-målinger" = "proever",
                  "3. Observeret splejsning og transkriptstruktur" = "splejsning",
                  "4. Sammenligning med junction-referencebank" = "bank",
                  "4. Kørselsdetaljer" = "koersel", "5. Kørselsdetaljer" = "koersel")
    links <- character()
    for (title in names(sections)) {
        old <- paste0("<h2>", title, "</h2>")
        matches <- sum(lengths(regmatches(doc, gregexpr(old, doc, fixed = TRUE))))
        if (matches > 1L) stop_input("Duplicate report section: ", title)
        if (matches == 1L) {
            id <- unname(sections[[title]])
            doc <- gsub(old, paste0('<h2 id="', id, '">', title, "</h2>"), doc, fixed = TRUE)
            links <- c(links, paste0('<li><a href="#', id, '">', html_escape(title), '</a></li>'))
        }
    }
    anchor <- grep("</h1>", doc, fixed = TRUE)
    if (length(anchor) != 1L) stop_input("Report title missing or duplicated.")
    doc[anchor] <- sub("</h1>", paste0('</h1><nav aria-label="Indholdsfortegnelse"><h2>Indhold</h2><ul>',
                                      paste(links, collapse = ""), "</ul></nav>"), doc[anchor], fixed = TRUE)
    doc
}

# Write HTML with descriptive results and explicit limitations.
write_report <- function(path, gene, variant, tx, genotype, vep, spliceai, samples, depth, ase, junctions,
                         sai = list(status = "not_enabled", data = data.frame()),
                         igv_snapshot = list(status = "not_enabled", detail = ""), bank_report = NULL,
                         intron_report = NULL, transcript_strand = "+", exon_figure = FALSE,
                         gene_model_summary = NULL, site_evidence = NULL, clinvar_url = NULL,
                         report_aliases = NULL, sample_ids = NULL, run_details = NULL, patient_id_aliases = NULL,
                         pool_candidate_matches = NULL, matched_pool_info = NULL, full_pool_counts = NULL,
                         splicewiz_report = NULL, splicewiz_plot = NULL,
                         psi_report = NULL, psi_status = NULL, psi_summary = NULL,
                         vep_source = "local") {
    sample_cols <- intersect(samples$label, names(junctions))
    same_strand <- !is.na(junctions$strand) & junctions$strand == transcript_strand
    main_junctions <- junctions[same_strand, , drop = FALSE]
    other_junctions <- order_transcript_junctions(junctions[!same_strand, , drop = FALSE], transcript_strand)
    all_candidates <- candidate_junctions(junctions, samples, transcript_strand)
    candidates <- all_candidates
    candidate_ids <- if ("junction_id" %in% names(all_candidates)) unique(all_candidates$junction_id) else character()
    chosen <- select_junctions(main_junctions, sample_cols, 30L)
    extra <- main_junctions[main_junctions$junction_id %in% setdiff(candidate_ids, chosen$junction_id), , drop = FALSE]
    sorted <- order_transcript_junctions(rbind(chosen, extra), transcript_strand)
    if (is.null(report_aliases)) report_aliases <- setNames(samples$label, samples$label)
    if (is.null(patient_id_aliases)) patient_id_aliases <- report_aliases
    bank_controls <- if (!is.null(bank_report)) unique(unlist(lapply(bank_report, function(x) x$controls$sample_id), use.names = FALSE)) else character()
    bank_aliases <- setNames(bank_controls, bank_controls)
    display <- function(x, controls = character(), junction_columns = FALSE, patient_ids = FALSE)
        report_display_data(x, report_aliases, controls, junction_columns,
                            if (patient_ids) patient_id_aliases else report_aliases)
    exon_colors <- rep(c("#c62525", "#2369b2", "#00805f", "#9d6a00"), length.out = nrow(samples))
    exon_legend <- paste(vapply(seq_len(nrow(samples)), function(i)
        paste0('<div><span style="display:inline-block;width:1em;height:1em;background:',
               exon_colors[i], ';margin-right:.5em"></span>', html_escape(unname(report_aliases[samples$label[i]])),
               "</div>"), character(1)), collapse = "")
    if (!is.null(clinvar_url)) vep$ClinVar <- rep("Søg i ClinVar (GRCh38)", nrow(vep))
    bank_display <- function(data) {
        keys <- c("chrom", "intron_start_0", "intron_end_0", "strand")
        key <- function(x) do.call(paste, c(x[keys], sep = "\t"))
        match_row <- match(key(data), key(sorted))
        data <- data[!is.na(match_row), , drop = FALSE]
        match_row <- match_row[!is.na(match_row)]
        data$junction_id <- sorted$junction_id[match_row]
        data$near_variant <- sorted$near_variant[match_row]
        first <- intersect(c("junction_id", "chrom", "intron_start_0", "intron_end_0", "strand",
                             "left_boundary_exon", "right_boundary_exon", "reference_status"), names(data))
        data <- data[c(first, setdiff(names(data), first))]
        order_transcript_junctions(data, transcript_strand)
    }
    bank_overview <- NULL
    if (!is.null(bank_report)) {
        bank_detail_path <- file.path(dirname(path), "bank_details.html")
        if (file.exists(bank_detail_path)) stop_input("Bank detail report already exists: ", bank_detail_path)
        bank_overview <- c('<h2>Individuel junction-referencebank</h2>',
            '<p class="warning">Deskriptiv forskningssammenligning, ikke en klinisk konklusion eller statistisk test. En ikke-observeret junction er ikke et biologisk nul; lokal dækning er ikke vurderet. Rå tællinger er ikke PSI og afhænger af genekspression og dybde.</p>',
            '<p>Visningen omfatter kun junctions i hovedtabellen ovenfor, på genets strand. De ufiltrerede TSV-filer bevares. Kontrollerne er godkendt af operatøren; identitet, slægtskab, genotype og QC er ikke fuldt verificeret.</p>',
            if (isTRUE(bank_report[[1L]]$automatic_controls))
                paste0('<p class="warning">Samme person under et andet ID og slægtninge kan ikke opdages automatisk. ',
                       bank_report[[1L]]$excluded_controls, ' bankprøver blev udeladt. ',
                       '<a href="../Logs/excluded_bank_controls.tsv">Fravalg</a> · ',
                       '<a href="../JunctionBank/bank_inventory.tsv">Bankoversigt</a>.</p>'),
            if (isTRUE(bank_report[[1L]]$subsample_20m))
                '<p>Patientens banktællinger er separat filtreret med samtools -F 0x904 -q 20 og nedprøvet mod ca. 20 mio. egnede alignments med seed 100; de øvrige junctionfigurer og IGV bruger de oprindelige regionsudsnit. Kontroller skal være forbehandlet på samme måde; dette er operatørens ansvar og verificeres ikke af banken. Nedprøvning normaliserer ikke genekspression.</p>',
            '<p>Plots viser markerede junctions med bankdata: sort diamant er patienten, blå punkter er observerede kontroller. Manglende observationer tegnes ikke, og punkter kan overlappe. Rød og gul junctiontekst følger hovedtabellens markeringer.</p>',
            '<p><a href="bank_details.html">Åbn detaljeret bankrapport</a></p>')
        bank_details <- c('<!doctype html><html lang="da"><head><meta charset="utf-8"><title>KGA Splice bank</title>',
            '<style>body{font:15px sans-serif;max-width:2000px;margin:2em auto;padding:0 1.5em}table{border-collapse:collapse}td,th{border:1px solid #bbb;padding:.4em}th{background:#edf1f5}tr.near-variant{background:#f4f1e8}tr.candidate{background:#ffe0dc;font-weight:600}tr.near-variant.candidate{box-shadow:inset 5px 0 #e6a000}.scroll-table-x{overflow-x:auto}.scroll-table{overflow-y:auto;max-height:22rem}.scroll-table th{position:sticky;top:0}img{max-width:100%}.warning{border-left:3px solid #8794a3;background:#f6f7f8;padding:.5em .8em}.exploratory-banner{background:#fff1d2;padding:.85em 1em;border-left:4px solid #d59b00;font-weight:600}</style></head><body>',
            '<h1>Individuel junction-referencebank</h1><p><a href="index.html">Tilbage til hovedrapport</a></p>',
            '<p class="warning">Forsknings-/valideringskandidat. Ikke klinisk valideret. Kontroller og patient sammenlignes deskriptivt; ikke-observeret betyder ukendt lokal dækning, ikke biologisk nul. Ingen statistisk test eller normalområde.</p>',
            '<p>Kun junctions i hovedtabellen vises, med eksakt match på kromosom, 0-baserede halvåbne introngrænser og strand. Rød angiver samme poolkandidat som i hovedtabellen, gul højst 100 bp fra varianten; begge markeringer kan gælde samtidig. Kontrol-ID er faktiske sample-ID’er. Regionsgrænser, dybde og genekspression kan påvirke sammenligningen.</p>')
        for (x in bank_report) {
            matching_patient <- samples$label[samples$condition == x$condition]
            if (!length(matching_patient) && "treatment_unknown" %in% samples$condition && x$condition == "nt")
                matching_patient <- samples$label[samples$condition == "treatment_unknown"]
            condition_candidate_ids <- if ("patient_sample" %in% names(all_candidates))
                unique(all_candidates$junction_id[all_candidates$patient_sample %in% matching_patient]) else character()
            details <- bank_display(x$details)
            filtered <- bank_comparison_tables(details, x$patient_sample, x$controls)
            summary <- bank_display(filtered$junctions)
            individuals <- filtered$individuals
            plotted <- plot_bank_comparison(file.path(dirname(path), paste0("bank_", x$condition, ".svg")),
                                            summary, details, condition_candidate_ids)
            bank_overview <- c(bank_overview, paste0("<p>", html_escape(x$condition), ": ", x$n,
                " kontroller; ", nrow(summary), " viste junctions med bankdata.</p>"),
                if (plotted) paste0('<img src="bank_', html_escape(x$condition), '.svg" alt="Patient og individuelle bankkontroller: ', html_escape(x$condition), '">') else
                    "<p>Ingen markerede junctions med bankdata til plot.</p>")
            bank_details <- c(bank_details, paste0("<h2>", html_escape(x$condition), " – ", x$n, " kontroller</h2>"),
                '<p>Plots viser kun markerede junctions med bankdata; hvert blåt punkt er en observeret kontrol, sort diamant er patienten. Manglende observationer tegnes ikke. Sammenfaldende punkter kan overlappe; se tabellen for alle sample-ID’er. Interval og median omfatter kun observerede kontroller.</p>',
                paste0('<p>Ufiltrerede TSV: <a href="../JunctionBank/', html_escape(x$condition),
                       '/comparison_details.tsv">individuelle målinger</a> · <a href="../JunctionBank/',
                       html_escape(x$condition), '/summary.tsv">junctions</a> · <a href="../JunctionBank/',
                       html_escape(x$condition), '/sample_summary.tsv">kontroller</a>.</p>'),
                "<h3>Opsummering pr. junction</h3>",
                html_scroll_table(display(summary[, setdiff(names(summary), "near_variant"), drop = FALSE], bank_aliases, patient_ids = TRUE),
                    paste(x$condition, "junctionopsummering"), summary$junction_id %in% condition_candidate_ids, summary$near_variant),
                "<h3>Individuelle målinger</h3>",
                html_scroll_table(display(details[, setdiff(names(details), "near_variant"), drop = FALSE], bank_aliases, patient_ids = TRUE),
                    paste(x$condition, "individuelle junctions"), details$junction_id %in% condition_candidate_ids, details$near_variant),
                "<h3>Opsummering pr. kontrolprøve for viste junctions</h3>",
                html_scroll_table(display(individuals, bank_aliases, patient_ids = TRUE), paste(x$condition, "kontrolopsummering")),
                "<h3>Eksplorativ junctionandel</h3>",
                '<p>Den nærmeste annoterede junctions reads divideres med observerede junctionreads ved samme grænse. Nævneren kan omfatte junctions uden for rapportens udvalg; ikke-observeret er ikke bevist fravær. Under 20 reads vises NA. Dette er ikke PSI eller en statistisk test.</p>',
                if (nrow(x$usage$rows) && any(startsWith(x$usage$status,
                        paste0("Eksplorativ junctionandel: ", sorted$junction_id, " ")))) c(
                    paste0("<p>", html_escape(x$usage$status), "</p>"),
                    html_scroll_table(display(x$usage$rows, bank_aliases, patient_ids = TRUE), paste(x$condition, "junctionandel")))
                else "<p>Andelen vises ikke: den valgte junction mangler i hovedtabellen, eller andelen kunne ikke beregnes. Se eventuelt rå TSV.</p>")
        }
        writeLines(c(bank_details, "</body></html>"), bank_detail_path, useBytes = TRUE)
    }
    doc <- c('<!doctype html><html lang="da"><head><meta charset="utf-8"><title>KGA Splice report</title>',
        '<style>body{font:15px sans-serif;max-width:2000px;margin:2em auto;padding:0 1.5em;color:#20232a}table{border-collapse:collapse;display:block;overflow-x:auto;margin:1em 0}td,th{border:1px solid #bbb;padding:.4em;text-align:left}th{background:#edf1f5}tr.near-variant{background:#f4f1e8}tr.candidate{background:#ffe0dc;font-weight:600}tr.candidate td:first-child{border-left:5px solid #d00000}img{max-width:100%}.scroll-table-x{overflow-x:auto;margin:1em 0}.scroll-table{overflow-y:auto;max-height:22rem;width:max-content;min-width:100%}.scroll-table table{display:table;overflow:visible;margin:0;border-collapse:separate;border-spacing:0;white-space:nowrap}.scroll-table th{position:sticky;top:0;z-index:1}.scroll-table th,.scroll-table td{box-sizing:border-box;height:2rem;line-height:1rem;padding:0 .4rem}.scroll-table tbody tr{height:2rem}.heatmaps{overflow-x:auto}.heatmaps img{display:block;width:75%;min-width:800px;max-width:1200px;height:auto}.heatmap-scale{display:flex;align-items:center;gap:.5em}.heatmap-gradient{display:inline-block;width:10em;height:1em;background:linear-gradient(to right,#f7fbff,#6baed6,#08306b)}.warning{border-left:3px solid #8794a3;background:#f6f7f8;padding:.5em .8em;margin:.7em 0}.exploratory-banner{background:#fff1d2;padding:.85em 1em;border-left:4px solid #d59b00;font-weight:600}.score-low{background:#dcecff}.score-recall{background:#b9e2e8}.score-recommended{background:#ffdf9b}.score-precision{background:#f7b2b2}.score-unavailable{background:#e5e5e5}details{margin:1em 0;padding:.6em .8em;border:1px solid #d5d9de;border-radius:4px}details summary{cursor:pointer;font-weight:600}pre{overflow-x:auto;white-space:pre-wrap;overflow-wrap:anywhere}</style></head><body>',
        '<style>tr.near-variant.candidate{box-shadow:inset 5px 0 #d00000}</style>',
        '<style>.splicewiz-plot{display:block;width:100%;max-width:1600px;height:auto}</style>',
        paste0("<h1>KGA Splice: ", html_escape(gene), if (length(sample_ids)) paste0(" – ", html_escape(paste(sample_ids, collapse = ", "))) else "", "</h1>"),
        '<p class="exploratory-banner">Eksplorativ analyse til forskning og validering — ikke klinisk valideret og ikke til selvstændig patientbeslutning.</p>',
        '<p class="warning">Ingen automatisk klinisk klassifikation. nt og puro er ikke biologiske replikater; referencepool er ikke en uafhængig kontrolkohorte.</p>',
        if ("treatment_unknown" %in% samples$condition)
            '<p class="warning">Enkelt patientprøve med ukendt behandling; ingen nt/puro-sammenligning. Kontrollér prøvens metadata.</p>',
        if ("treatment_unknown" %in% samples$condition && "control_nt" %in% samples$condition)
            '<p class="warning">Behandlingen er ukendt: nt-poolen er valgt som standard, ikke som bekræftet behandlingsmatch. Kontrollér prøvens behandling før fortolkning.</p>',
        if (any(samples$condition %in% c("control_nt", "control_puro")))
            '<p class="warning">Patient nt sammenlignes med pool nt, patient puro med pool puro; ved ukendt behandling bruges pool nt som uverificeret standard. Fælles farvemarkeringer kan gælde én af behandlingerne; se kandidatlisten for det konkrete patient/pool-par. Poolene er ikke individuelle kontroller, og fravær af ID-match dokumenterer ikke uafhængighed.</p>',
        if (!is.null(matched_pool_info)) c(
            '<p>Junctiontabeller og figurer er talt på regionsudsnit. Hel-BAM-pooltællinger for området vises separat i <a href="../Junctions/pool_full_bam_region.tsv">pool_full_bam_region.tsv</a>; de kan afvige ved regionsgrænser. Ingen automatisk erstatning eller test af lighed er foretaget.</p>',
            '<details><summary>Hel-BAM-pooltællinger for området</summary><p>Introngrænser er 0-baserede og halvåbne. Tællingerne er rå, og de to pools er ikke individuelle kontrolpersoner.</p>',
            html_scroll_table(full_pool_counts, "Hel-BAM-pooltællinger"), '</details>',
            vapply(matched_pool_info, function(p) paste0('<p class="warning">Pool ', html_escape(p$condition), ': ',
                if (length(p$patient_matches)) paste0("Muligt patient-ID-match: ", html_escape(paste(p$patient_matches, collapse = ", ")),
                    ". Patienten kan indgå i poolen.") else
                    "Intet direkte patient-ID-match; dette beviser ikke uafhængighed.",
                ' Kontrollér identitet og behandlingsmetadata. <a href="../Logs/pool_', html_escape(p$condition),
                '_inputs.txt">Inputliste</a>.</p>'), character(1))),
        paste0("<p>Gen: ", html_escape(gene), "; variant: ", html_escape(variant), "; transkript: ", html_escape(tx),
               "; angivet zygositet: ", html_escape(genotype), " (ikke bekræftet af RNA).</p>"),
        "<h2>1. Variant og beregnede forudsigelser</h2>",
        if (identical(vep_source, "online"))
            '<h3>VEP online: valgt transkript</h3><p>Online VEP fra Ensembl REST med RefSeq er anvendt i stedet for den lokale cache. Kun den normaliserede genomiske variant blev sendt; gen og transkript blev brugt lokalt til filtrering. Prøve- og patientidentitet blev ikke sendt. Database- og API-version kan afvige fra lokale referencer. Konsekvensen er ikke en observeret RNA-effekt eller en klinisk klassifikation.</p>'
        else
            "<h3>VEP: valgt transkript</h3><p>VEP annoterer varianten i forhold til transkriptet og tilgængelige databaser; konsekvensen er ikke en observeret RNA-effekt.</p>",
        html_table(vep, link_columns = if (!is.null(clinvar_url)) list(ClinVar = clinvar_url) else list()),
        if (identical(vep_source, "online"))
            '<p><a href="../tmp/VEP_Online/response.json">Rå Ensembl VEP JSON</a> · <a href="../tmp/VEP_Online/provenance.json">Forespørgselsprovenance</a>.</p>'
        else NULL,
        if (!is.null(clinvar_url)) c(
            "<p>Søgningen åbnes først ved klik og sender positionen til NCBI. Resultater kan omfatte andre varianter; kontrollér kromosom, position, REF og ALT manuelt. Linket bekræfter ikke, at varianten findes i ClinVar, og indeholder ikke et verificeret ClinVar-ID.</p>"),
        '<h3>SpliceAI</h3><p>DS_AG/AL og DS_DG/DL beskriver prædikteret acceptor- eller donor-gain/loss (0-1); DP angiver position relativt til varianten. Standardkørslen bruger indbygget genannotation og D=150, ikke nødvendigvis det valgte transkript. Farverne gælder kun DS-værdier, ikke DP. For variantens samlede score bruges normalt maksimum af de fire DS.</p>',
        '<p>Vejledende SpliceAI-grænser: <span class="score-low">&lt;0,2 low</span>; <span class="score-recall">≥0,2 recall</span> (høj følsomhed); <span class="score-recommended">≥0,5 recommended</span> (forfatterens anbefalede balance); <span class="score-precision">≥0,8 precision</span> (høj præcision). Farver bygger på den uafrundede værdi og kan ved tærskler afvige fra den afrundede visning. Grå unavailable betyder manglende/ugyldig score. Farve er ikke en klinisk klassifikation; lav score udelukker ikke splice-effekt. Tærskler afhænger af kontekst og validering. Kilde: <a href="https://github.com/Illumina/SpliceAI">SpliceAI dokumentation</a>.</p>',
        html_table(spliceai, score_columns = c("DS_AG", "DS_AL", "DS_DG", "DS_DL")),
        "<h3>SAI-10k: prædikteret effekt</h3><p>Broad Lookup-algoritmen bruger lokale, transkriptspecifikke SpliceAI-deltascores. Separate REF/ALT- og alle positionsscores anvendes ikke, og stopkodon/proteinsekvens vurderes ikke. Resultatet kan afvige fra websiden. Hypoteserne er ikke observeret RNA eller en klinisk klassifikation; fravær af prædiktion udelukker ikke effekt.</p>",
        paste0("<p>Status: ", html_escape(sai$status), "</p>"), html_table(sai$data),
        "<p>SAI-effekten er kategorisk og har ikke en selvstændig 0-1-score. Tabellen nedenfor viser de transkriptspecifikke SpliceAI-input (D=4999, raw) på samme farveskala som ovenfor; grænserne er ikke validerede SAI-10k-effekttærskler. De kan afvige fra standardkørslens scores.</p>",
        if (is.null(sai$scores)) '<p class="score-unavailable">Transkriptspecifikke scorer er ikke tilgængelige.</p>' else
            html_table(sai$scores, score_columns = c("DS_AG", "DS_AL", "DS_DG", "DS_DL")),
        if (!is.null(psi_status)) c("<h2>Eksplorativ PSI-analyse</h2>",
            paste0('<p class="warning">', html_escape(psi_status),
                   ' FRASER og rMATS er ikke klinisk valideret. Pools er ikke uafhængige kontroller.</p>'),
            if (!is.null(psi_report)) paste0('<p><a href="', html_escape(psi_report),
                '">Åbn PSI-rapport med prædiktionsprioriterede events</a></p>'),
            if (!is.null(psi_summary)) psi_summary_html(psi_summary, "psi_oversigt.svg")),
        "<h2>2. Prøvedata og RNA-målinger</h2>",
        "<h3>Prøver og regionsstatistik</h3><p>Antal reads gælder BAM-udsnittet, ikke normaliseret ekspression. XS/strandfiltrerede coverage-tracks udelader andre reads.</p>", html_table(display(samples[, setdiff(names(samples), c("input_bam", "region_bam")), drop = FALSE])),
        if (any(samples$condition == "control_unspecified"))
            '<p class="warning">Indholdet af reference-BAM er ikke dokumenteret i denne kørsel. En samlet reference-BAM kan indeholde patienten; dette spor er ikke en uafhængig kontrol. Ingen automatisk udelukkelse fra en eksisterende BAM foretages.</p>',
        if (!is.null(pool_candidate_matches))
            paste0('<p class="warning">Uverificeret kandidatliste for reference-BAM: ',
                   if (length(pool_candidate_matches)) "Patient-ID er fundet i kandidatlisten; patienten kan være inkluderet."
                   else "Intet patient-ID blev fundet i kandidatlisten; det dokumenterer ikke fravær.",
                   ' Listen er ikke verificeret mod BAM-filen. <a href="../Logs/pool_candidate_inputs.txt">Kandidatliste</a>.</p>'),
        "<h3>Dækning ved variant</h3><p>Samtools depth-standardfiltre; nul udelukker ikke splejsningseffekt, især ikke ved introniske positioner.</p>", html_table(display(depth)),
        "<h3>Alleludtryk (ASE/MAE)</h3><p>Deskriptive alleltællinger for angivet heterozygot SNP. Lav dækning, mappingsbias, PCR-duplikater, splice-mønster og manglende fase kan påvirke fortolkningen. Ingen automatisk MAE- eller klinisk konklusion.</p>", html_table(display(ase)),
        "<h2>3. Observeret splejsning og transkriptstruktur</h2>",
        if (!is.null(intron_report)) c(
            "<h3>Eksplorativ introndækning</h3>",
            '<p class="warning">Dette er ikke en retentionsprocent eller påvist intronretention og er ikke klinisk valideret. Kontroller alternativ exonannotation og reads over begge exon-intron-grænser i IGV.</p>',
            '<p>De fem transkriptintroner med nærmeste grænse til varianten vælges; dette er geografisk prioritering, ikke en retentionsdiagnose. Samtools depth tæller alignments med MAPQ mindst 20 og udelader unmapped, sekundære, QC-fail, duplikate og supplementære alignments. Ingen strandfiltrering eller korrektion for overlappende readpar. Gennemsnitlig introndækning (10 baser udeladt ved hver ende) divideres med gennemsnittet af 25 exonbaser på hver side. Ratio kan overstige 1; lav eller manglende exondækning gør den ustabil eller utilgængelig. Korte exoner/introner og introner over 1 Mb markeres utilgængelige. Der beregnes ingen statistisk test.</p>',
            '<p>Introndækning kan stamme fra præ-mRNA, alternative exoner, overlappende gener, DNA eller mappingfejl. other_transcript_exon_overlap angiver overlap med andre annoterede transkripter i det valgte gen; andre gener og uannoterede exoner kontrolleres ikke. Denne enkle pilot er ikke IRFinder og estimerer ikke andelen tilbageholdte transkripter. Se <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7078297/">Challenges in detecting and quantifying intron retention</a> og <a href="https://doi.org/10.1186/s13059-021-02515-8">IRFinder-S</a> for metoder og fejlkilder.</p>',
            '<p><a href="../IntronExploratory/sample_depth.tsv">Download alle patient- og kontrolmålinger</a></p>',
            "<h3>Patient og kontrolinterval</h3>",
            html_scroll_table(display(intron_report$summary, patient_ids = TRUE), "Opsummering af introndækning"),
            "<h3>Individuelle målinger</h3>",
            html_scroll_table(display(intron_report$details, bank_aliases, patient_ids = TRUE), "Eksplorativ introndækning")),
        "<h3>Observerede junctions</h3><h4>Fremhævede patientjunctions på alle strenge</h4><p class=\"warning\">Eksplorativ visningsregel: mindst 20 reads i den enkelte patientprøve og nul observerede reads i alle relevante kontrolprøver (generelle kontroller samt behandlingsmatchede nt/puro-kontroller, hvis de findes); manglende pooltælling kvalificerer ikke. Kandidater vælges separat pr. patient/behandling; samme junction kan derfor forekomme mere end én gang. Udvælgelsen gælder alle strenge og kræver ikke nærhed til varianten, så listen stemmer med de røde kandidatlinjer i IGV-BED. Dette er ikke en klassifikation: en pool er ikke en individuel kontrol, og nul er ikke bevis for biologisk fravær eller patientspecificitet. Kontrollér lokal dækning, strand og reads i IGV.</p>",
        html_scroll_table(display(candidates), "Fremhævede patientjunctioner på alle strenge", highlight = TRUE),
        "<p>Coverage og junctions vises med sashimipy (fr-firststrand og XS-tag antages; kontrollér biblioteket). Plotgrænsen er 20 junction-reads, så fravær i figuren er ikke bevis for fravær. Figuren bruger BAM-reads og kan adskille sig fra regtools-tabellen. Begge heatmaps viser samme top 20 efter samlede reads samt op til 20 ekstra nærliggende junctions. Tabellen viser top 30 og alle nærliggende junctions; alle junctions findes i junction_counts.tsv. J-ID er fælles for denne kørsels figurer, tabel, TSV og IGV-BED, men kan ændres mellem kørsler. Det er ikke statistiske test; kontrollér dækning og reads i IGV.</p>",
        "<p>Normaliseret værdi = junction-reads × 1.000.000 / mappede alignments i hele input-BAM ifølge samtools idxstats. Det er ikke PSI eller en test for differential splejsning og korrigerer ikke genekspression, library-præparation, mapping eller kvalitet. idxstats kan tælle sekundære/supplementære alignments; regtools og nævneren kan anvende forskellige filtre. En pooled reference er ikke uafhængige prøver. Nul mappede alignments giver NA, ikke nul; disse felter er grå i det normaliserede heatmap.</p>",
        "<p>Stjerne i figuren og farvet tabelrække markerer højst 100 bp mellem en af junctionens første/sidste intronbaser og nærmeste base i variantens REF-interval (1-baseret). Det er en praktisk visuel grænse, ikke en biologisk eller klinisk tærskel. Ved insertion anvendes VCF-ankerbasen. Nærhed beviser ikke sammenhæng, og fjernere junctions kan være relevante. E1/E2 er exoner i valgt transkript; ~ angiver nærmeste grænse med afstand.</p>",
        "<p>Exonkolonnerne sammenligner hver genomisk venstre/højre introngrænse med henholdsvis exon-slut/start i det valgte transkript. Exoner nummereres i transkriptets 5'-til-3'-retning ud fra GTF-koordinater; på minus-strand går numrene derfor fra højre mod venstre. Exact betyder eksakt grænse; nearest viser den nærmeste tilsvarende grænse og absolut afstand i bp, ikke et bekræftet splice-site. Lige nære exoner vises alle. Disse positionsbaserede sammenligninger vises også ved ukendt eller modsat strand og bekræfter ikke junctionens strand eller transkript. Reference-status kræver derimod eksakte introngrænser og korrekt strand; andre transkripter kan have andre exoner.</p>",
        "<p>Hovedfigur og hovedtabel viser junctions på genets strand. J-ID tildeles først disse i transkriptets 5'-til-3'-retning og derefter øvrige strandværdier. Et J-ID er et løbenummer for observerede junctions, ikke et exonnummer; alternative junctions og områdegrænser kan gøre, at J1 ikke er den annoterede exon 1-junction. Modsat og ukendt strand vises separat nedenfor.</p>",
        '<p><a href="sashimi.pdf">Åbn sashimi-plot (PDF)</a>. PDF&#39;en genereres, men indlejres ikke i rapporten.</p>',
        if (!is.null(splicewiz_plot)) c(
            "<h3>CHEK2 SpliceWiz: coverage, exoner og genmodel</h3>",
            '<p class="warning">Eksplorativ visning for patientprøver og matchede reference-pools. Pools er ikke uafhængige biologiske replikater; figuren giver ingen inferentiel statistik eller klinisk konklusion.</p>',
            '<p>Den lodrette røde linje angiver variantens 1-baserede VCF-ankerposition, når den ligger i det viste exoninterval. Se den fulde SpliceWiz-rapport for oplysninger, hvis positionen er uden for intervallet.</p>',
            paste0('<p><a href="', html_escape(splicewiz_plot), '"><img class="splicewiz-plot" src="',
                   html_escape(splicewiz_plot),
                   '" alt="CHEK2 SpliceWiz coverage, exon-sammenligning og genmodel for alle fire prøver"></a></p>')
        ),
        if (!is.null(splicewiz_report))
            paste0('<p><a href="', html_escape(splicewiz_report),
                   '">Åbn fuld CHEK2 SpliceWiz-rapport</a></p>'),
        "<h3>Visuel gennemgang: IGV-snapshot</h3>",
        if (identical(igv_snapshot$status, "available"))
            paste0('<p>Statisk visning af ', html_escape(igv_snapshot$detail),
                   '. Alignment-tracks er skjult. Billedet stammer fra IGV-sessionen og kan indeholde oprindelige prøve- og kontrolnavne. Kontrollér den interaktive IGV-session; billedet kan være ufuldstændigt og er ikke en automatisk fortolkning.</p>',
                   '<p><a href="igv_snapshot.svg">Åbn SVG</a></p><img src="igv_snapshot.svg" alt="IGV-snapshot">')
        else paste0('<p class="warning">IGV-snapshot: ', html_escape(igv_snapshot$status), ". ",
                    if (grepl("[/\\\\]", igv_snapshot$detail)) "Se Logs for detaljer." else html_escape(igv_snapshot$detail), "</p>"),
        "<p>Heatmaps: én række pr. junction og én kolonne pr. prøve. Begge viser samme rækker ovenfra i valgt transkripts retning, sorteret efter første genomiske junctiongrænse i denne retning, som tabellen; exonnumre er nærmeste reference-exoner, ikke nødvendigvis eksakte grænser. På minusstrengen vises faldende genomisk position. Mørkere blå angiver højere værdi; farven bruger log(1 + værdi). Hvert heatmap har sin egen skala, så farver kan ikke sammenlignes direkte på tværs af de to figurer. Grå betyder utilgængelig; lyseste blå betyder nul, ikke nødvendigvis tilstrækkelig dækning. Celletal er afrundede; se TSV for fulde værdier.</p>",
        '<p class="heatmap-scale">0 <span class="heatmap-gradient" aria-hidden="true"></span> højeste værdi i hvert heatmap (vises over figuren)</p>',
        '<div class="heatmaps"><img src="junction_heatmaps.svg" alt="Rå junctiontællinger og junctions per million mappede alignments med fælles rækker"></div>',
        "<p>Rød markerer patientjunction med mindst 20 reads og ingen observerede reads i referencepoolen; gul markerer junction højst 100 bp fra varianten. Farvede striber i begge heatmaps angiver de samme kriterier. Begge markeringer kan gælde samtidig. IGV-BED indeholder kun de røde kandidatjunctions og vises med rød sporfarve; junctions markeret alene pga. variantnærhed udelades. Nul i poolen er ikke bevis for biologisk fravær.</p>",
        "<p>Raw = rå junctionreads; PM = junctionreads pr. million mappede alignments. Intronstart og -slut er 0-baserede, halvåbne koordinater.</p>",
        html_table(display(sorted[, setdiff(names(sorted), "near_variant"), drop = FALSE], junction_columns = TRUE), sorted$near_variant,
                   candidate = sorted$junction_id %in% candidate_ids),
        if (exon_figure) c(
            '<h3>Markerede junctions ved det valgte transkript</h3><p>J-ID over hver bue svarer til tabellen. Hver bue forbinder intronets første og sidste base; buens højde og farve er ikke et readantal eller PSI. Rød bue angiver kandidat med mindst 20 patientreads og ingen observerede poolreads; gul angiver højst 100 bp fra varianten. En junction, der opfylder begge, vises rød. Den lodrette røde linje markerer variantens 1-baserede VCF-ankerposition, hvis den ligger i det viste interval. Kun junctions på genets strand inden for exonmodellens interval vises; højst 40 vises. Exonmodellen og aksen følger stigende genomisk position. Kontrollér reads og strand i IGV; figuren beviser ikke en fuldlængdemodel.</p>',
            '<img src="junction_arcs.svg" alt="Markerede junctions vist som buer over genomiske koordinater">'),
        if (!is.null(site_evidence)) c(
            "<h3>Forudsagte splice-sites sammenholdt med observerede junctions</h3>",
            '<p class="warning">Eksplorativ sammenstilling, ikke en valideret effektvurdering eller klinisk konklusion. Dette sammenligner SpliceAI-sites, ikke direkte SAI-10k-effekter som exon skipping eller frameshift. En junction ved et gain-site beviser ikke, at det er skabt af varianten; junctionreads ved et loss-site udelukker ikke delvist tab. Der er ikke testet allelspecifik oprindelse, PSI eller signifikans.</p>',
            '<p>Tabellerne er opdelt i standard-SpliceAI og transkriptspecifikke SpliceAI-input til SAI-10k. De viser kun sites med uafrundet delta-score ≥ 0,5, pr. prøve. Grænsen er et visningsfilter, ikke en valideret SAI-effekttærskel; lavere scores udelukker ikke splice-effekt. AG/AL er acceptor gain/loss, DG/DL donor gain/loss. Position er 1-baseret VCF-position plus DP; junctions matches eksakt på tilsvarende exonrand, kromosom og valgt transkriptstreng. Junction-ID:reads viser observerede reads i den pågældende prøve; patient og referencepool vises separat, og nt/puro er ikke uafhængige replikater. Indels, især insertioner, kan gøre positionsfortolkning vanskelig. Standard-SpliceAI bruger ikke nødvendigvis valgt transkript.</p>',
            '<p>junction_at_site_observed betyder kun, at mindst én junction er observeret ved det forudsagte site. not_observed_coverage_unassessed er ikke et biologisk nul: lokal dækning og sensitivitet er ikke vurderet. outside_extracted_region betyder, at site ligger uden for BAM-udsnittet; også nær regionsgrænser kan junctions mangle. Ukendt eller modsat strand udelades. Kontrollér lokal dækning, andre junctions og IGV. Manglende scores og SAI-input angives eksplicit.</p>',
            '<p><a href="splice_site_evidence.tsv">Download den ufiltrerede sammenstilling (TSV)</a></p>',
            site_evidence_section(display(site_evidence), "standard_SpliceAI", "SpliceAI – standard"),
            site_evidence_section(display(site_evidence), "transcript_SAI10k_input", "SAI – transkriptspecifikke SpliceAI-input", sai)),
        "<details><summary>Junctions med modsat eller ukendt strand</summary><p>Disse junctions er udeladt af hovedfigur og hovedtabel, men bevares her og i TSV. Kun rapportens kandidatjunctions med mindst 20 patientreads og nul reads i relevant referencepool medtages i IGV-BED-sporet. Kontrollér XS-tags, bibliotekets strandretning og eventuelle overlappende gener. Strand er ikke bekræftet af denne visning.</p>",
        html_table(display(other_junctions[, setdiff(names(other_junctions), "near_variant"), drop = FALSE], junction_columns = TRUE),
                   other_junctions$near_variant, candidate = other_junctions$junction_id %in% candidate_ids), "</details>",
        if (exon_figure) c('<h3>Eksplorative exontællinger for valgt transkript</h3><p>Hele exoner fra det valgte reference-transkript tælles med summarizeOverlaps Union for parrede fragmenter og reverse-strand-antagelsen. Andre transkripters og StringTie-modellers exoner er ikke med. DEXSeq plotDEXSeq viser rå fragmenttællinger: size factors er sat til 1, selv om aksen hedder Normalized counts. Der er ikke udført DEU-statistik. Exoner vises i stigende genomisk retning, også på minusstrengen; E-numre følger transkriptets 5&#39;-til-3&#39;-retning og svarer til exon_number i TSV. Fragmenter, der overlapper flere exonfeatures, udelades som tvetydige. Bibliotekets strandretning skal verificeres; poolen er ikke uafhængige kontroller. Forskelle kan skyldes sekventeringsdybde og protokol.</p>',
            '<div style="display:flex;align-items:flex-start;gap:1em;overflow-x:auto"><img style="min-width:800px;max-width:85%;height:auto" src="exon_bins.svg" alt="DEXSeq exontællinger for valgt transkript"><div style="min-width:120px"><strong>Prøver</strong>',
            exon_legend, '</div></div><p><a href="../Coverage/exon_bins.tsv">Download exontællinger (TSV)</a></p>'),
        if (!is.null(gene_model_summary)) c(
            '<h3>Eksplorative genmodeller</h3><p>StringTie-modeller er samlet separat for hver prøve og er ikke validerede. Kandidater kræver gffcompare klasse j og junctionstøtte: 20 reads, eller 10 reads inden for 250 bp af varianten. Et tomt kandidatresultat udelukker ikke en alternativ model. Rå modeller og eventuelle kandidater vises separat i IGV; kontrollér BAM og strandretning. Metoden bekræfter ikke intronretention, pseudoexoner eller fuldlængdetranskripter.</p>',
            html_table(display(gene_model_summary)),
            '<p class="warning">SpliceWiz-pseudoexonanalyse er ikke udført.</p>'),
        if (!is.null(bank_overview)) c("<h2>4. Sammenligning med junction-referencebank</h2>", bank_overview),
        if (!is.null(run_details)) c(
            paste0("<h2>", if (is.null(bank_overview)) "4" else "5", ". Kørselsdetaljer</h2>"),
            '<details class="run-details"><summary>Kørselsparametre og provenance</summary>',
            '<p class="warning">Indeholder prøvenumre og stier. Kommandoen kan oprette et nyt projekt; kontrollér inputs, referencer og rettigheder før genkørsel.</p>',
            html_table(run_details$parameters),
            paste0("<p>Server: ", html_escape(run_details$server), "<br>Docker-image: ", html_escape(run_details$image),
                   "<br>Image-ID: ", html_escape(run_details$image_id), "</p>"),
            paste0("<p>", html_escape(run_details$command_label), ":</p><pre>", html_escape(run_details$command), "</pre>"),
            if (!is.null(run_details$invocation)) paste0("<p>Launcherens script og faktiske argumenter (skallens oprindelige tekst er ikke kendt):</p><pre>", html_escape(run_details$invocation), "</pre>"),
            "</details>"),
        '<p>Se også IGV-session, rå VCF, BED-filer og logs. Relative figurfiler skal forblive sammen med rapporten.</p></body></html>')
    doc <- add_report_contents(doc)
    writeLines(doc, path, useBytes = TRUE)
}

sashimi_labels <- function(labels) {
    if (!length(labels) || anyNA(labels) || any(!nzchar(labels)))
        stop_input("Sashimi display labels must not be empty.")
    result <- gsub("[[:space:]]+", "_", labels)
    if (anyDuplicated(result)) stop_input("Sashimi display labels collide after whitespace replacement.")
    result
}

# Limit the view around transcript exons and run sashimipy.
run_sashimi <- function(path, bams, labels, gtf, reference, transcript, variant_pos, region_start, region_end, logs, display_labels = labels) {
    if (!length(bams) || length(bams) != length(labels) || length(labels) != length(display_labels) ||
        anyNA(bams) || any(!nzchar(bams)) || any(grepl("[[:space:]]", bams)))
        stop_input("Sashimi requires one label per BAM and BAM paths without whitespace.")
    plot_labels <- sashimi_labels(display_labels)
    records <- strsplit(reference$lines, "\t", fixed = TRUE)
    exon_rows <- Filter(function(x) {
        x[3L] == "exon" && {
            match <- regmatches(x[9L], regexec('(?:^|;[[:space:]]*)transcript_id "([^"]+)"', x[9L], perl = TRUE))[[1L]]
            length(match) > 1L && identical(match[2L], transcript)
        }
    }, records)
    if (!length(exon_rows) || !reference$strand %in% c("+", "-")) stop_input("Sashimi requires selected-transcript exons and a known strand.")
    exons <- unique(data.frame(start = as.integer(vapply(exon_rows, `[`, "", 4L)),
                               end = as.integer(vapply(exon_rows, `[`, "", 5L))))
    exons <- exons[order(exons$start, exons$end), , drop = FALSE]
    distance <- pmax(exons$start - variant_pos, variant_pos - exons$end, 0)
    nearest <- which.min(distance)
    left <- if (nearest > 2L) exons$start[nearest - 2L] else exons$start[nearest] - 2500L
    right <- if (nearest + 2L <= nrow(exons)) exons$end[nearest + 2L] else exons$end[nearest] + 2500L
    left <- max(region_start, min(left, variant_pos), 1L)
    right <- min(region_end, max(right, variant_pos))
    if (left > variant_pos || right < variant_pos || left >= right) stop_input("Invalid sashimi plot window.")
    density <- file.path(logs, "sashimi_density.tsv")
    colors <- rep(c("#264C97", "#5E95D6", "#00805F"), length.out = length(bams))
    if (length(bams) > 2L) colors[3:length(bams)] <- "#00805F"
    writeLines(paste(bams, "bam", labels, colors, "frf", sep = "\t"), density)
    if (!identical(plot_labels, labels)) {
        density <- file.path(logs, "sashimi_density_report.tsv")
        writeLines(paste(bams, "bam", plot_labels, colors, "frf", sep = "\t"), density)
    }
    sites <- sort(unique(c(exons$start, exons$end)))
    sites <- sites[sites >= left & sites <= right]
    args <- c("run", "--no-capture-output", "-n", "KGA_Splice", "sashimipy",
              "-e", paste0(reference$chrom, ":", left, "-", right, ":", reference$strand),
              "--density", density, "-r", gtf, "-o", path, "-d", "300", "-t", "20",
              "--show-junction-num", "--density-by-strand", "--same-y", "--intron-scale", "0.3",
              "--reverse-minus", "--rs", paste0("XS:A:", reference$strand),
              if (length(sites)) c("--sites", paste(sites, collapse = ",")),
              "--stroke", paste0(variant_pos, "-", variant_pos, ":", variant_pos, "-", variant_pos, "@red"), "--show-id")
    run_checked("conda", args, file.path(logs, "sashimi.out"), file.path(logs, "sashimi.err"))
    if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size < 5L ||
        !identical(rawToChar(readBin(path, "raw", n = 5L)), "%PDF-")) stop_input("sashimipy did not create a valid PDF header: ", path)
}

heatmap_junctions <- function(junctions, sample_cols, strand) {
    junctions <- junctions[!is.na(junctions$strand) & junctions$strand == strand, , drop = FALSE]
    order_transcript_junctions(select_junctions(junctions, sample_cols, 20L, 20L), strand)
}

draw_junction_heatmap <- function(data, sample_cols, normalized = FALSE, show_labels = TRUE, display_labels = sample_cols,
                                  candidate_ids = character()) {
    if (!nrow(data)) {
        graphics::plot.new()
        graphics::text(0.5, 0.5, "No junctions observed; coverage not assessed")
        return(invisible(NULL))
    }
    columns <- if (normalized) paste0(sample_cols, "_per_million_mapped") else sample_cols
    if (any(!columns %in% names(data))) stop_input("Missing junction plot columns.")
    if (!length(columns) || any(!vapply(data[columns], is.numeric, logical(1))))
        stop_input("Junction heatmap requires numeric sample columns.")
    counts <- as.matrix(data[columns])
    if (any(is.infinite(counts)) || any(counts < 0, na.rm = TRUE))
        stop_input("Invalid junction heatmap values.")
    max_value <- if (all(is.na(counts))) 0 else max(counts, na.rm = TRUE)
    palette <- grDevices::colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(256)
    graphics::plot.new()
    graphics::plot.window(xlim = c(0.5, length(columns) + 0.5),
                          ylim = c(0.5, nrow(data) + 0.5), xaxs = "i", yaxs = "i")
    for (i in seq_len(nrow(data))) for (j in seq_along(columns)) {
        value <- counts[i, j]
        shade <- if (is.na(value)) NA_integer_ else if (max_value == 0) 1L else
            1L + as.integer(round(255 * log1p(value) / log1p(max_value)))
        y <- nrow(data) - i + 1L
        graphics::rect(j - 0.5, y - 0.5, j + 0.5, y + 0.5,
                       col = if (is.na(shade)) "#bdbdbd" else palette[shade], border = "white")
        if (length(columns) <= 8L)
            graphics::text(j, y, report_value(value),
                           cex = 0.65, col = if (!is.na(shade) && shade > 155) "white" else "#20232a")
    }
    for (i in seq_len(nrow(data))) {
        y <- nrow(data) - i + 1L
        if (isTRUE(data$near_variant[i]))
            graphics::rect(0.5, y - 0.5, 0.56, y + 0.5, col = "#e6a000", border = NA)
        if (data$junction_id[i] %in% candidate_ids)
            graphics::rect(0.56, y - 0.5, 0.62, y + 0.5, col = "#d73027", border = NA)
    }
    if (length(display_labels) != length(sample_cols)) stop_input("Invalid heatmap display labels.")
    graphics::axis(1, at = seq_along(columns), labels = display_labels, las = 2, tick = FALSE, cex.axis = 0.75)
    if (show_labels) graphics::axis(2, at = nrow(data):1L, labels = plot_junction_labels(data), las = 2,
                                  tick = FALSE, cex.axis = 0.7)
    graphics::title(main = if (normalized) "Per million mapped alignments" else "Raw junction reads")
    graphics::mtext(paste0("log(1 + value); scale 0 - ", report_value(max_value),
                           "; grey = NA"), side = 3, line = 0.4, cex = 0.75)
}

plot_junctions <- function(path, junctions, sample_cols, strand, normalized = FALSE, display_labels = sample_cols,
                           candidate_ids = character()) {
    data <- heatmap_junctions(junctions, sample_cols, strand)
    grDevices::svg(path, width = max(10, 5 + length(sample_cols) * 0.75),
                   height = max(6, 3 + nrow(data) * 0.3))
    on.exit(grDevices::dev.off())
    graphics::par(mar = c(9, 23, 5, 2), xpd = NA)
    draw_junction_heatmap(data, sample_cols, normalized, display_labels = display_labels, candidate_ids = candidate_ids)
    invisible(data)
}

plot_junction_heatmaps <- function(path, junctions, sample_cols, strand, display_labels = sample_cols,
                                   candidate_ids = character()) {
    data <- heatmap_junctions(junctions, sample_cols, strand)
    panel_width <- max(3, length(sample_cols) * 0.75)
    left_width <- 4.7 + panel_width
    right_width <- 0.5 + panel_width
    grDevices::svg(path, width = left_width + right_width,
                   height = max(6, 3 + nrow(data) * 0.3))
    on.exit(grDevices::dev.off())
    graphics::layout(matrix(1:2, nrow = 1L), widths = c(left_width, right_width))
    graphics::par(cex = 1, mex = 1, mar = c(9, 23, 5, 0.5), xpd = NA)
    draw_junction_heatmap(data, sample_cols, display_labels = display_labels, candidate_ids = candidate_ids)
    graphics::par(mar = c(9, 0.5, 5, 2), xpd = NA)
    draw_junction_heatmap(data, sample_cols, normalized = TRUE, show_labels = FALSE, display_labels = display_labels,
                          candidate_ids = candidate_ids)
    invisible(data)
}
