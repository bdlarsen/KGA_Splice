select_exon_window <- function(exons, variant) {
    left <- head(order(-exons$end[exons$end < variant$start]), 2L)
    right <- head(order(exons$start[exons$start > variant$end]), 2L)
    l <- which(exons$end < variant$start)[left]
    r <- which(exons$start > variant$end)[right]
    overlap <- which(exons$start <= variant$end & exons$end >= variant$start)
    chosen_exons <- unique(c(l, overlap, r))
    list(indices = chosen_exons,
         bounds = range(c(variant$start, variant$end, exons$start[chosen_exons], exons$end[chosen_exons])))
}

read_psi_summary <- function(psi_dir, variant_vcf, gene_gtf, transcript, output_dir) {
    api <- new.env(parent = globalenv())
    source(file.path(script_dir, "render_psi_pilot.R"), local = api)
    if (!startsWith(readLines(file.path(psi_dir, "rapport", "STATUS.txt"), n = 1L), "COMPLETE"))
        stop("PSI report is incomplete")
    variant <- api$read_variant(variant_vcf)
    gene <- api$read_gene_reference(gene_gtf, variant)
    exons <- api$read_transcript_exons(gene_gtf, transcript, gene)
    evidence_path <- file.path(dirname(psi_dir), "Report", "splice_site_evidence.tsv")
    evidence <- read.delim(evidence_path, stringsAsFactors = FALSE, check.names = FALSE)
    sites <- api$prediction_sites(evidence, exons, gene$strand)
    selection <- select_exon_window(exons, variant)
    chosen_exons <- selection$indices
    window <- selection$bounds
    methods <- c(psi5 = "FRASER psi5", psi3 = "FRASER psi3", rmats = "rMATS JC")
    rows <- lapply(names(methods), function(metric) {
        x <- read.delim(file.path(psi_dir, "rapport", paste0(metric, "_filtered.tsv")),
                        stringsAsFactors = FALSE, check.names = FALSE)
        required <- c("feature", "condition", "coordinates", "patient_psi", "pool_psi",
                      "delta_psi", "patient_counts", "pool_counts", "patient_support",
                      "pool_support", "prediction_match")
        if (!all(required %in% names(x))) stop("PSI summary columns missing: ", metric)
        x$metode <- rep(methods[[metric]], nrow(x))
        x$metric <- rep(metric, nrow(x))
        x
    })
    raw <- list(api$read_fraser(file.path(psi_dir, "fraser"), "psi5"),
                api$read_fraser(file.path(psi_dir, "fraser"), "psi3"),
                api$read_rmats(file.path(psi_dir, "rmats")))
    supported <- vapply(seq_along(raw), function(i) {
        x <- raw[[i]]
        if (!nrow(x)) return(0L)
        x <- x[x$chrom == gene$chrom & x$strand == gene$strand, , drop = FALSE]
        nrow(api$select_comparisons(x, if (i == 3L) "rMATS" else "FRASER",
                                    variant, min_delta = 0))
    }, integer(1))
    counts <- data.frame(Metode = unname(methods), `Sammenligninger med støtte` = supported,
        `Filtrerede sammenligninger` = vapply(rows, nrow, integer(1)),
        `Unikke filtrerede events` = vapply(rows, function(x) length(unique(x$feature)), integer(1)),
        check.names = FALSE)
    selected <- list()
    for (x in rows) for (i in seq_len(nrow(x))) {
        row <- x[i, , drop = FALSE]
        structure <- api$feature_structure(row, row$metric, exons)
        matches <- api$prediction_matches(structure, sites, gene$strand, window)
        if (!nrow(matches)) next
        matches <- matches[order(-matches$score, matches$distance, matches$source,
                                 matches$event, matches$position), , drop = FALSE]
        best <- matches[1L, , drop = FALSE]
        if (!is.finite(row$patient_psi) || !is.finite(row$pool_psi) ||
            row$patient_psi < 0 || row$patient_psi > 1 || row$pool_psi < 0 || row$pool_psi > 1 ||
            !is.finite(row$delta_psi) || abs(row$patient_psi - row$pool_psi - row$delta_psi) > 1e-8 ||
            row$patient_support < 20 || row$pool_support < 20 || abs(row$delta_psi) < .2 - 1e-10)
            stop("Invalid filtered PSI comparison")
        selected[[length(selected) + 1L]] <- data.frame(
            Metode = row$metode, Event = row$feature, Behandling = row$condition,
            `Patient PSI` = row$patient_psi, `Pool PSI` = row$pool_psi, `Delta PSI` = row$delta_psi,
            `PSI ratio patient/pool` = if (row$pool_psi == 0) NA_real_ else row$patient_psi / row$pool_psi,
            `Patient tællinger` = row$patient_counts, `Pool tællinger` = row$pool_counts,
            `Højeste DS` = best$score, `Prædiktion` = api$danish_text(paste(
                best$source, best$event, best$site_class, best$position, "afstand", best$distance, "bp")),
            `Eventgrænse` = best$boundary, `Exontilknytning` = api$danish_text(structure$detail),
            check.names = FALSE, stringsAsFactors = FALSE)
    }
    top <- if (length(selected)) do.call(rbind, selected) else data.frame()
    if (nrow(top)) top <- head(top[order(-top$`Højeste DS`, -abs(top$`Delta PSI`),
                                         top$Metode, top$Event, top$Behandling), , drop = FALSE], 3L)
    if (nrow(top)) top <- cbind(Nr = seq_len(nrow(top)), top)
    figure <- NULL
    if (nrow(top)) {
        figure <- file.path(output_dir, "psi_oversigt.svg")
        if (file.exists(figure)) stop("PSI figure already exists: ", figure)
        grDevices::svg(figure, width = 12, height = 6)
        tryCatch({
            graphics::layout(matrix(c(1, 2), 2L), heights = c(1, 1.8))
            graphics::par(mar = c(4, 8, 3, 2))
            padding <- max(20, diff(window) * .04)
            limits <- window + c(-padding, padding)
            graphics::plot(NA, xlim = limits, ylim = c(0, 1), yaxt = "n", ylab = "",
                xlab = paste(gene$chrom, "genomisk position (1-baseret)"),
                main = paste(gene$gene, transcript, "— område ved variant"))
            api$draw_gene_track(exons[chosen_exons, , drop = FALSE], .4, limits)
            graphics::abline(v = variant$start, col = "#b32323", lty = 2)
            graphics::points(top$Eventgrænse, rep(.1, nrow(top)), pch = 17, col = "#a85d00")
            graphics::text(top$Eventgrænse, rep(.02, nrow(top)), labels = seq_len(nrow(top)), cex = .7)
            graphics::mtext("Stiplet linje: VCF REF-start inklusive ankerbase", side = 3, line = .2, cex = .8)
            graphics::par(mar = c(5, 20, 2, 2))
            y <- rev(seq_len(nrow(top)))
            graphics::plot(NA, xlim = c(0, 1), ylim = c(.5, nrow(top) + .5),
                yaxt = "n", ylab = "", xlab = "PSI", main = "Patient og matchende pool")
            graphics::axis(2, at = y, labels = paste(top$Nr, top$Metode, top$Event, top$Behandling), las = 1, cex.axis = .65)
            graphics::segments(top$`Patient PSI`, y, top$`Pool PSI`, y, col = "#888888")
            graphics::points(top$`Patient PSI`, y, pch = 16, col = "#b32323")
            graphics::points(top$`Pool PSI`, y, pch = 1, col = "#235caf")
            graphics::legend("bottomright", c("Patient", "Matchende pool"), pch = c(16, 1),
                             col = c("#b32323", "#235caf"), bty = "n")
        }, finally = grDevices::dev.off())
    }
    log_path <- file.path(psi_dir, "rmats", "rmats.log")
    outcomes <- NULL
    if (file.exists(log_path)) {
        log <- readLines(log_path, warn = FALSE)
        first <- grep("^read outcome totals across all BAMs$", log)
        if (length(first) == 1L) {
            end <- grep("^total: [0-9]+$", log)
            end <- end[end > first]
            if (length(end)) {
                block <- log[first:end[1L]]
                values <- vapply(c("USED", "CLIPPED", "total"), function(key) {
                    item <- grep(paste0("^", key, ": [0-9]+$"), block, value = TRUE)
                    if (length(item) != 1L) return(NA_real_)
                    as.numeric(sub("^[^:]+: ", "", item))
                }, numeric(1))
                if (all(is.finite(values)) && sum(values[c("USED", "CLIPPED")]) <= values["total"])
                    outcomes <- values
            }
        }
    }
    list(counts = counts, top = top, figure = figure, outcomes = outcomes,
         region = paste0(gene$chrom, ":", window[1L], "-", window[2L]),
         exon_labels = paste(exons$label[chosen_exons], collapse = ", "))
}

psi_summary_html <- function(summary, figure_link) {
    if (is.null(summary)) return(NULL)
    c('<p>Støtte betyder mindst 20 counts i både patient og matchende pool. Filtreret kræver desuden |ΔPSI| ≥0,20. FRASER og rMATS måler forskellige former for PSI og kan ikke direkte sammenlignes.</p>',
      html_table(summary$counts),
      if (is.null(summary$outcomes)) '<p class="warning">rMATS read-kategorier mangler eller er ugyldige; undersøg loggen.</p>' else
          paste0('<p>rMATS alignments: anvendt (USED) ', summary$outcomes[["USED"]],
                 ', udeladt som clipped (CLIPPED) ', summary$outcomes[["CLIPPED"]],
                 ', i alt ', summary$outcomes[["total"]], '.</p>'),
      paste0('<p>Udvalg: ', html_escape(summary$region), ' (',
             html_escape(summary$exon_labels), '). Området omfatter op til to exoner på hver genomisk side af VCF-referenceintervallet og eventuelle overlappende exoner. Nummerering følger transkriptets 5′–3′-retning; genomiske positioner stiger mod højre. VCF-intervallet kan omfatte en ankerbase. Højst tre sammenligninger med relevant prædiktionssted inden for 100 bp af en eventgrænse i området, sorteret efter højeste DS og derefter absolut ΔPSI. Begge prøver skal have ≥20 counts og |ΔPSI| ≥0,20.</p>'),
      '<p class="warning">Eksplorativ prioritering, ikke en statistisk test eller årsagssammenhæng. Region-BAM kan mangle konkurrerende junctions; pools er ikke individuelle replikater. rMATS udelader clipped alignments. SpliceAI og SAI er ikke uafhængige kilder.</p>',
      if (nrow(summary$top)) c(html_table(summary$top),
          '<p>PSI-ratio er patientens PSI divideret med poolens PSI; NA betyder udefineret ved pool-PSI 0. Ratio er ustabil ved små poolværdier og bruges ikke til rangering. Numre i figuren følger tabellens rækkefølge og markerer den matchede eventgrænse; øvrige eventgrænser kan ligge uden for figuren.</p>',
          paste0('<img src="', html_escape(figure_link), '" alt="PSI og valgt transkript omkring varianten">')) else
          '<p>Ingen sammenligninger opfyldte kriterierne i området; se den fulde PSI-rapport for øvrige resultater.</p>')
}
