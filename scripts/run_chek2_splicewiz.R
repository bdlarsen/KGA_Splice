#!/usr/bin/env Rscript

is_symlink <- function(path) {
    target <- Sys.readlink(path)
    length(target) == 1L && !is.na(target) && nzchar(target)
}

parse_args <- function(args) {
    if (length(args) == 1L && args[[1L]] %in% c("--help", "-h")) {
        cat(
            "Usage: Rscript run_chek2_splicewiz.R --project-dir PROJECT",
            "--reference-dir REFERENCE --output-dir OUTPUT [--threads N] [--variant-pos POS]\n",
            "       Rscript run_chek2_splicewiz.R --plots-only --output-dir EXISTING_OUTPUT [--variant-pos POS]\n",
            "Creates high-resolution CHEK2 coverage, exon-comparison, and gene-model plots.\n"
        )
        return(NULL)
    }

    plots_only <- "--plots-only" %in% args
    if (sum(args == "--plots-only") > 1L)
        stop("--plots-only may be specified only once.", call. = FALSE)
    args <- args[args != "--plots-only"]
    if (length(args) == 0L || length(args) %% 2L != 0L)
        stop("Arguments must be supplied as --option value pairs.", call. = FALSE)

    options <- list(`--threads` = "24")
    for (i in seq.int(1L, length(args), by = 2L)) {
        key <- args[[i]]
        if (!key %in% c("--project-dir", "--reference-dir", "--output-dir", "--threads", "--variant-pos"))
            stop("Unknown option: ", key, call. = FALSE)
        if (!is.null(options[[key]]) && key != "--threads")
            stop("Option supplied more than once: ", key, call. = FALSE)
        options[[key]] <- args[[i + 1L]]
    }

    required <- if (plots_only) c("--output-dir") else
        c("--project-dir", "--reference-dir", "--output-dir")
    missing <- required[vapply(required, function(key) is.null(options[[key]]), logical(1))]
    if (length(missing))
        stop("Missing required options: ", paste(missing, collapse = ", "), call. = FALSE)

    threads <- suppressWarnings(as.integer(options[["--threads"]]))
    if (length(threads) != 1L || is.na(threads) || threads < 1L || threads > 24L)
        stop("--threads must be an integer from 1 to 24.", call. = FALSE)

    variant_pos <- options[["--variant-pos"]]
    if (!is.null(variant_pos) &&
        (!grepl("^[0-9]+$", variant_pos) ||
         !is.finite(as.numeric(variant_pos)) || as.numeric(variant_pos) < 1))
        stop("--variant-pos must be a positive 1-based genomic position.", call. = FALSE)

    list(
        project_dir = options[["--project-dir"]],
        reference_dir = options[["--reference-dir"]],
        output_dir = options[["--output-dir"]],
        threads = threads,
        variant_pos = if (is.null(variant_pos)) NULL else as.numeric(variant_pos),
        plots_only = plots_only
    )
}

make_table <- function(headers, rows) {
    htmltools::tags$table(
        class = "data",
        htmltools::tags$thead(
            htmltools::tags$tr(lapply(headers, htmltools::tags$th))
        ),
        htmltools::tags$tbody(lapply(rows, function(row) {
            htmltools::tags$tr(lapply(row, htmltools::tags$td))
        }))
    )
}

save_splicewiz_plot <- function(plot, path, title, width, height) {
    if (!inherits(plot, "ggplot") && !inherits(plot, "patchwork"))
        stop(title, " did not return a ggplot object.", call. = FALSE)
    ggplot2::ggsave(
        filename = path,
        plot = plot,
        width = width,
        height = height,
        units = "in",
        dpi = 300,
        bg = "white"
    )
    if (!file.exists(path) || file.info(path)$size <= 0)
        stop(title, " plot was not written: ", path, call. = FALSE)
}

filter_plot_junctions <- function(plot_object, sample_name, min_reads) {
    if (!sample_name %in% names(plot_object@junc))
        stop("SpliceWiz returned no junction data for sample: ", sample_name,
             call. = FALSE)

    junctions <- plot_object@junc[[sample_name]]
    counts <- S4Vectors::mcols(junctions)$count
    if (is.null(counts) || length(counts) != length(junctions))
        stop("SpliceWiz returned invalid junction counts for sample: ",
             sample_name, call. = FALSE)

    plot_object@junc[[sample_name]] <-
        junctions[!is.na(counts) & counts >= min_reads]
    plot_object
}

get_splicewiz_exon_ranges <- function(plot_object, track_name, track_label) {
    temp_plot <- tempfile(fileext = ".pdf")
    grDevices::pdf(temp_plot, width = 18, height = 9)
    device_id <- grDevices::dev.cur()
    device_open <- TRUE
    on.exit({
        if (device_open && device_id %in% grDevices::dev.list())
            grDevices::dev.off(device_id)
        unlink(temp_plot)
    }, add = TRUE)

    exon_ranges <- SpliceWiz::plotView(
        object = plot_object,
        trackList = stats::setNames(list(track_name), track_label),
        filterByTranscripts = "NM_007194.4",
        plotJunctions = FALSE,
        showExonRanges = TRUE,
        usePlotly = FALSE
    )
    grDevices::dev.off(device_id)
    device_open <- FALSE

    if (!inherits(exon_ranges, "GRanges") || length(exon_ranges) == 0L)
        stop("SpliceWiz did not return CHEK2 exon ranges.", call. = FALSE)
    exon_ranges
}

make_exon_track <- function(exon_ranges) {
    exons <- as.data.frame(exon_ranges)
    required_columns <- c("start", "end", "exon_name")
    if (!all(required_columns %in% names(exons)))
        stop("SpliceWiz exon ranges are missing required labels or coordinates.",
             call. = FALSE)

    exons <- exons[!is.na(exons$exon_name), , drop = FALSE]
    if (nrow(exons) == 0L)
        stop("No named CHEK2 exons are available for the exon track.",
             call. = FALSE)
    exons$exon_label <- sub("^NM_007194\\.4-", "", exons$exon_name)

    x_limits <- range(c(exons$start, exons$end))
    ggplot2::ggplot(exons) +
        ggplot2::geom_segment(
            ggplot2::aes(x = start, xend = end, y = 0.5, yend = 0.5),
            linewidth = 2,
            colour = "#20242a"
        ) +
        ggplot2::geom_text(
            ggplot2::aes(
                x = (start + end) / 2,
                y = 0.35,
                label = exon_label
            ),
            angle = 45,
            hjust = 1,
            vjust = 1,
            size = 3
        ) +
        ggplot2::scale_x_continuous(
            labels = function(x) paste0(format(round(x / 1e6, 2), nsmall = 2), " Mb")
        ) +
        ggplot2::scale_y_continuous(NULL, breaks = NULL) +
        ggplot2::coord_cartesian(
            xlim = x_limits,
            ylim = c(-1.5, 0.8),
            clip = "off",
            expand = FALSE
        ) +
        ggplot2::labs(x = "CHEK2 genomic position") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
            axis.title.y = ggplot2::element_blank(),
            panel.grid = ggplot2::element_blank(),
            plot.margin = ggplot2::margin(8, 24, 8, 8)
        )
}

make_exon_coverage_comparison <- function(exon_ranges, process_dir, samples) {
    conditions <- c("nt", "puro", "control_nt", "control_puro")
    if (nrow(samples) != length(conditions) ||
        anyDuplicated(samples$condition) ||
        !setequal(samples$condition, conditions)) {
        stop("Expected one sample for each patient/control nt/puro condition.",
             call. = FALSE)
    }

    exons <- as.data.frame(exon_ranges)
    exons$exon_label <- sub("^NM_007194\\.4-", "", exons$exon_name)
    exon_number <- suppressWarnings(as.integer(sub("^E", "", exons$exon_label)))
    if (anyNA(exon_number))
        stop("Could not determine CHEK2 exon order from SpliceWiz exon labels.",
             call. = FALSE)
    exon_order <- order(exon_number)
    exons <- exons[exon_order, , drop = FALSE]
    regions <- exon_ranges[exon_order]

    sample_coverage <- lapply(conditions, function(condition) {
        sample <- samples[samples$condition == condition, , drop = FALSE]
        cov_path <- file.path(process_dir, paste0(sample$label, ".cov"))
        if (!file.exists(cov_path))
            stop("Coverage file is missing for condition ", condition, ": ",
                 cov_path, call. = FALSE)

        measured <- SpliceWiz::getCoverageRegions(
            file = cov_path,
            regions = regions,
            strandMode = "unstranded"
        )
        mean_depth <- S4Vectors::mcols(measured)$cov_mean
        if (length(mean_depth) != nrow(exons) || anyNA(mean_depth) ||
            any(!is.finite(mean_depth)) || any(mean_depth < 0)) {
            stop("Invalid exon coverage values for condition ", condition,
                 call. = FALSE)
        }

        median_depth <- stats::median(mean_depth)
        if (!is.finite(median_depth) || median_depth <= 0)
            stop("Cannot normalize exon coverage for condition ", condition,
                 ": median transcript-exon coverage is not positive.",
                 call. = FALSE)

        data.frame(
            exon = exons$exon_label,
            condition = condition,
            mean_depth = mean_depth,
            relative_coverage = (mean_depth + 0.5) / (median_depth + 0.5),
            stringsAsFactors = FALSE
        )
    })
    coverage <- do.call(rbind, sample_coverage)

    patient_control_pairs <- list(
        nt = c("nt", "control_nt"),
        puro = c("puro", "control_puro")
    )
    comparison <- do.call(rbind, lapply(names(patient_control_pairs), function(name) {
        pair <- patient_control_pairs[[name]]
        patient <- coverage[coverage$condition == pair[[1L]], ]
        control <- coverage[coverage$condition == pair[[2L]], ]
        patient <- patient[match(exons$exon_label, patient$exon), ]
        control <- control[match(exons$exon_label, control$exon), ]
        data.frame(
            exon = exons$exon_label,
            comparison = name,
            log2_patient_control = log2(
                patient$relative_coverage / control$relative_coverage
            ),
            stringsAsFactors = FALSE
        )
    }))

    list(coverage = coverage, comparison = comparison)
}

make_exon_coverage_table <- function(coverage, comparison, exon_order) {
    result <- data.frame(exon = exon_order, stringsAsFactors = FALSE)
    for (condition in c("nt", "puro", "control_nt", "control_puro")) {
        condition_rows <- coverage[coverage$condition == condition, ]
        condition_rows <- condition_rows[match(exon_order, condition_rows$exon), ]
        result[[paste0("mean_depth_", condition)]] <- condition_rows$mean_depth
        result[[paste0("relative_coverage_", condition)]] <-
            condition_rows$relative_coverage
    }
    for (comparison_name in c("nt", "puro")) {
        comparison_rows <- comparison[
            comparison$comparison == comparison_name, ]
        comparison_rows <- comparison_rows[
            match(exon_order, comparison_rows$exon), ]
        result[[paste0("log2_patient_pool_", comparison_name)]] <-
            comparison_rows$log2_patient_control
    }
    result
}

make_exon_coverage_plot <- function(comparison, exon_ranges) {
    exons <- as.data.frame(exon_ranges)
    x_limits <- range(c(exons$start, exons$end))
    exons$exon <- sub(
        "^NM_007194\\.4-",
        "",
        exons$exon_name
    )
    comparison$midpoint <- (exons$start[
        match(comparison$exon, exons$exon)
    ] + exons$end[match(comparison$exon, exons$exon)]) / 2
    comparison$exon <- factor(
        comparison$exon,
        levels = unique(comparison$exon)
    )
    comparison$comparison <- factor(
        comparison$comparison,
        levels = c("nt", "puro"),
        labels = c("nt: patient / pool", "puro: patient / pool")
    )

    ggplot2::ggplot(
        comparison,
        ggplot2::aes(
            x = midpoint,
            y = log2_patient_control,
            colour = comparison
        )
    ) +
        ggplot2::geom_hline(yintercept = 0, colour = "#555555", linewidth = 0.4) +
        ggplot2::geom_segment(
            ggplot2::aes(
                xend = midpoint,
                y = 0,
                yend = log2_patient_control
            ),
            linewidth = 0.8,
            show.legend = FALSE
        ) +
        ggplot2::geom_point(size = 2, show.legend = TRUE) +
        ggplot2::facet_grid(comparison ~ ., switch = "y") +
        ggplot2::scale_colour_manual(
            values = c("#2878B5", "#D9534F"),
            labels = c("Patient / pool (nt)", "Patient / pool (puro)"),
            name = NULL
        ) +
        ggplot2::scale_x_continuous(
            labels = function(x) paste0(format(round(x / 1e6, 2), nsmall = 2), " Mb")
        ) +
        ggplot2::coord_cartesian(
            xlim = x_limits,
            expand = FALSE
        ) +
        ggplot2::labs(
            x = "CHEK2 genomic position",
            y = "log2 relative exon coverage\n(patient / pool)"
        ) +
        ggplot2::theme_minimal(base_size = 10) +
        ggplot2::theme(
            axis.title.y = ggplot2::element_text(size = 9),
            strip.placement = "outside",
            strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1),
            panel.grid.minor = ggplot2::element_blank(),
            legend.position = "bottom",
            plot.margin = ggplot2::margin(8, 24, 8, 8)
        )
}

make_gene_model_track <- function(exon_ranges) {
    exons <- as.data.frame(exon_ranges)
    exons <- exons[!is.na(exons$exon_name), , drop = FALSE]
    if (nrow(exons) == 0L)
        stop("No CHEK2 exons are available for the gene model.",
             call. = FALSE)
    x_limits <- range(c(exons$start, exons$end))
    model_y <- 0.55
    label_x <- mean(x_limits)
    model_line <- data.frame(
        start = min(exons$start),
        end = max(exons$end),
        y = model_y
    )
    ggplot2::ggplot(exons) +
        ggplot2::geom_segment(
            ggplot2::aes(
                x = start,
                xend = end,
                y = y,
                yend = y
            ),
            data = model_line,
            inherit.aes = FALSE,
            linewidth = 0.6,
            colour = "#20242a"
        ) +
        ggplot2::geom_rect(
            ggplot2::aes(
                xmin = start,
                xmax = end,
                ymin = model_y - 0.18,
                ymax = model_y + 0.18
            ),
            fill = "#20242a"
        ) +
        ggplot2::annotate(
            "text",
            x = label_x,
            y = 0.05,
            label = "CHEK2  |  NM_007194.4",
            fontface = "bold",
            size = 4
        ) +
        ggplot2::scale_x_continuous(
            labels = function(x) paste0(format(round(x / 1e6, 2), nsmall = 2), " Mb")
        ) +
        ggplot2::scale_y_continuous(NULL, breaks = NULL) +
        ggplot2::coord_cartesian(
            xlim = x_limits,
            ylim = c(-0.2, 0.9),
            clip = "off",
            expand = FALSE
        ) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
            axis.title.y = ggplot2::element_blank(),
            panel.grid = ggplot2::element_blank(),
            plot.margin = ggplot2::margin(8, 24, 8, 8)
        )
}

combine_coverage_tracks <- function(coverage_plot, exon_plot, gene_model_plot,
                                    comparison_plot, variant_pos = NULL) {
    if (!requireNamespace("patchwork", quietly = TRUE))
        stop("The combined plot requires patchwork.", call. = FALSE)
    if (!is.null(variant_pos)) {
        variant_line <- ggplot2::geom_vline(xintercept = variant_pos, colour = "#d00000", linewidth = 0.6)
        coverage_plot <- coverage_plot & variant_line
        exon_plot <- exon_plot + variant_line
        gene_model_plot <- gene_model_plot + variant_line
        comparison_plot <- comparison_plot + variant_line
    }
    patchwork::wrap_plots(
        coverage_plot, exon_plot, gene_model_plot, comparison_plot,
        ncol = 1, heights = c(4, 1.5, 1.2, 2)
    )
}

build_report <- function(output_dir, samples, process_dir, plot_dir, coverage_files,
                         coverage_table, package_version, threads,
                         report_filename, junction_min_reads, variant_note) {
    sample_rows <- lapply(seq_len(nrow(samples)), function(i) {
        sample <- samples[i, , drop = FALSE]
        sw_file <- file.path(process_dir, paste0(sample$label, ".txt.gz"))
        cov_file <- file.path(process_dir, paste0(sample$label, ".cov"))
        data.frame(
            sample = sample$label,
            condition = sample$condition,
            bam = if ("region_bam" %in% names(sample)) basename(sample$region_bam) else sample$bam,
            process_output_mb = sprintf("%.1f", file.info(sw_file)$size / 1024^2),
            cov_file_mb = sprintf("%.1f", file.info(cov_file)$size / 1024^2),
            stringsAsFactors = FALSE
        )
    })
    sample_table <- do.call(rbind, sample_rows)

    manifest_path <- file.path(output_dir, "sample_manifest.tsv")
    manifest <- data.frame(
        label = samples$label,
        condition = samples$condition,
        bam = if ("region_bam" %in% names(samples)) basename(samples$region_bam) else samples$bam,
        stringsAsFactors = FALSE
    )
    write.table(
        manifest,
        manifest_path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    page <- htmltools::tags$html(
        htmltools::tags$head(
            htmltools::tags$meta(charset = "utf-8"),
            htmltools::tags$title("CHEK2 SpliceWiz exploratory report"),
            htmltools::tags$style(htmltools::HTML(
                "body{font:16px/1.5 system-ui,sans-serif;max-width:1800px;margin:2rem auto;padding:0 1rem;color:#20242a}
                .banner{padding:1rem;background:#fff1d2;border-left:5px solid #d59b00;font-weight:600}
                .note{padding:.8rem;background:#f3f5f7;border-left:4px solid #7b8794}
                table{border-collapse:collapse;width:100%;margin:1rem 0}
                th,td{border:1px solid #d5d9de;padding:.45rem .6rem;text-align:left}
                th{background:#f3f5f7}
                img.plot-image{display:block;width:100%;height:auto;margin:1rem 0 2rem}
                details{margin:1rem 0} code{overflow-wrap:anywhere}"
            ))
        ),
        htmltools::tags$body(
            htmltools::tags$h1("CHEK2 — SpliceWiz"),
            htmltools::tags$p(
                class = "banner",
                "Eksplorativ analyse. Ikke klinisk valideret; ikke til selvstændige patientbeslutninger."
            ),
            htmltools::tags$p(
                class = "note",
                "Input er fire CHEK2-region-BAM'er, ikke fuldlængde-BAM'er. ",
                "Plots og optællinger er derfor afgrænset til det udtrukne område. ",
                "Kontrol-pools er referencepuljer, ikke uafhængige biologiske replikater. ",
                "Bibliotekets strandprotokol er ikke uafhængigt valideret. ",
                "Coverage vises samlet for alle fire prøver i samme visningsstørrelse som før, med forkortede labels. ",
                "Genmodellen er begrænset til NM_007194.4. ",
                "Rapporten laver ingen differentialstatistik eller signifikanspåstande."
            ),
            htmltools::tags$h2("Prøver og processBAM-output"),
            make_table(
                c("Sample", "Condition", "Input BAM", "processBAM .txt.gz (MB)", "COV (MB)"),
                lapply(seq_len(nrow(sample_table)), function(i) unname(sample_table[i, ]))
            ),
            htmltools::tags$h2("CHEK2 coverage og splice junctions"),
            htmltools::tags$p(
                "Det samlede plot viser Patient nt, Patient puro, Pool nt og Pool puro. ",
                paste0(
                    "Kun junctions med mindst ", junction_min_reads,
                    " reads vises, som i pipelinens sashimipy-plots. "
                ),
                "Exonpanelet viser patient/pool-forhold pr. exon for nt og puro, skaleret til median exondækning pr. prøve. ",
                "Det er deskriptivt; én prøve pr. gruppe giver ikke grundlag for statistik. ",
                "Exonsporet viser E1, E2 osv. fra NM_007194.4; andre transkriptmodeller er filtreret fra. ",
                "Junctiontal på buen er plotlabels, ikke PSI. Klik på et billede for at åbne det i fuld størrelse."
            ),
            htmltools::tags$p(variant_note),
            lapply(seq_along(coverage_files), function(i) {
                relative_path <- file.path(basename(plot_dir), coverage_files[[i]])
                htmltools::tags$section(
                    htmltools::tags$h3("Alle prøver"),
                    htmltools::tags$a(
                        href = relative_path,
                        htmltools::tags$img(
                            class = "plot-image",
                            src = relative_path,
                            alt = "SpliceWiz CHEK2 coverage for all samples",
                            loading = "lazy"
                        )
                    )
                )
            }),
            htmltools::tags$p(
                "Exon coverage-værdier og patient/pool-forhold: ",
                htmltools::tags$a(
                    href = file.path(basename(plot_dir), coverage_table),
                    "exon_coverage_comparison.tsv"
                ),
                ". Tabellen indeholder mean_depth, relativ dækning pr. sample og log2(patient/pool) pr. exon. ",
                "Relativ dækning er skaleret til medianen af CHEK2-exoner med et pseudocount på 0,5; ingen inferentiel test er udført."
            ),
            htmltools::tags$details(
                htmltools::tags$summary("Kørselsdetaljer"),
                htmltools::tags$ul(
                    htmltools::tags$li(paste("SpliceWiz version:", package_version)),
                    htmltools::tags$li(paste("processBAM requested threads:", threads)),
                    htmltools::tags$li(
                        "collateData bruger lowMemoryMode=TRUE; SpliceWiz begrænser da tråde til højst 4."
                    ),
                    htmltools::tags$li(
                        "collateData novelSplicing=FALSE; ingen nye splice events infereres."
                    )
                ),
                htmltools::tags$p(
                    "Prøve-manifest: ",
                    htmltools::tags$code("sample_manifest.tsv"),
                    ". Rå SpliceWiz-output findes i ",
                    htmltools::tags$code("process/"),
                    " og ",
                    htmltools::tags$code("collated/"),
                    "."
                )
            )
        )
    )

    report_path <- file.path(output_dir, report_filename)
    htmltools::save_html(page, file = report_path)
    if (!file.exists(report_path) || file.info(report_path)$size <= 0)
        stop("HTML report was not written: ", report_path, call. = FALSE)
    report_path
}

run_workflow <- function(config) {
    if (!dir.exists(config$output_dir) || is_symlink(config$output_dir))
        stop("Output directory must exist and must not be a symlink.", call. = FALSE)
    output_dir <- normalizePath(config$output_dir, mustWork = TRUE)
    if (!config$plots_only) {
        if (!dir.exists(config$project_dir) || is_symlink(config$project_dir))
            stop("Project directory must exist and must not be a symlink.", call. = FALSE)
        if (!dir.exists(config$reference_dir) || is_symlink(config$reference_dir))
            stop("Reference directory must exist and must not be a symlink.", call. = FALSE)
        existing_output <- setdiff(
            list.files(output_dir, all.files = TRUE, no.. = TRUE),
            "run.log"
        )
        if (length(existing_output) > 0L)
            stop("Output directory is not empty; choose a new output directory.", call. = FALSE)
        project_dir <- normalizePath(config$project_dir, mustWork = TRUE)
        reference_dir <- normalizePath(config$reference_dir, mustWork = TRUE)
    }

    if (!requireNamespace("SpliceWiz", quietly = TRUE))
        stop("SpliceWiz is not installed in this R environment.", call. = FALSE)
    if (!requireNamespace("ggplot2", quietly = TRUE) ||
        !requireNamespace("htmltools", quietly = TRUE))
        stop("The report requires ggplot2 and htmltools.", call. = FALSE)
    package_version <- as.character(utils::packageVersion("SpliceWiz"))
    if (package_version != "1.12.0")
        stop("Expected SpliceWiz 1.12.0; found ", package_version, ".", call. = FALSE)

    manifest_path <- file.path(
        if (config$plots_only) output_dir else project_dir,
        if (config$plots_only) "sample_manifest.tsv" else "samples.tsv"
    )
    if (!file.exists(manifest_path))
        stop("Sample manifest not found: ", manifest_path, call. = FALSE)
    manifest <- read.delim(
        manifest_path,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    required_columns <- if (config$plots_only) c("label", "condition", "bam") else
        c("label", "condition", "region_bam")
    if (!all(required_columns %in% names(manifest)))
        stop("samples.tsv is missing required columns: ",
             paste(setdiff(required_columns, names(manifest)), collapse = ", "),
             call. = FALSE)
    if (nrow(manifest) != 4L || anyDuplicated(manifest$label))
        stop("Expected exactly four uniquely named CHEK2 samples.", call. = FALSE)

    sample_names <- manifest$label
    process_dir <- file.path(output_dir, "process")
    collated_dir <- file.path(output_dir, "collated")
    plot_dir <- file.path(output_dir, if (config$plots_only) "plots_highres" else "plots")
    report_filename <- if (config$plots_only) "index_highres.html" else "index.html"
    variant_file <- file.path(output_dir, "variant_position.txt")
    variant_pos <- config$variant_pos
    if (config$plots_only && is.null(variant_pos) && file.exists(variant_file)) {
        position_lines <- readLines(variant_file, warn = FALSE)
        if (length(position_lines) != 1L || !grepl("^[0-9]+$", position_lines) ||
            !is.finite(as.numeric(position_lines)) || as.numeric(position_lines) < 1)
            stop("Invalid saved variant position: ", variant_file, call. = FALSE)
        variant_pos <- as.numeric(position_lines)
    }

    if (config$plots_only) {
        if (!file.exists(file.path(collated_dir, "seed.Rds")))
            stop("Existing collation is missing seed.Rds: ", collated_dir, call. = FALSE)
        for (sample in sample_names) {
            if (!file.exists(file.path(process_dir, paste0(sample, ".txt.gz"))) ||
                !file.exists(file.path(process_dir, paste0(sample, ".cov"))))
                stop("Existing processBAM output is incomplete for sample: ", sample, call. = FALSE)
        }
        if (dir.exists(plot_dir))
            stop("High-resolution plot directory already exists; preserve it and choose a new output copy.",
                 call. = FALSE)
    } else {
        bam_names <- basename(manifest$region_bam)
        bam_files <- file.path(project_dir, "BAM", bam_names)
        if (!all(file.exists(bam_files)))
            stop("Missing region BAM(s): ",
                 paste(bam_files[!file.exists(bam_files)], collapse = ", "),
                 call. = FALSE)
        if (!all(file.exists(paste0(bam_files, ".bai")) |
                 file.exists(sub("\\.bam$", ".bai", bam_files, ignore.case = TRUE))))
            stop("At least one region BAM is missing its .bai index.", call. = FALSE)
        dir.create(process_dir)
        message("SpliceWiz ", package_version)
        message("Processing ", length(bam_files), " read-only CHEK2 region BAMs.")
        SpliceWiz::processBAM(
            bamfiles = bam_files,
            sample_names = sample_names,
            reference_path = reference_dir,
            output_path = process_dir,
            n_threads = config$threads,
            useOpenMP = TRUE,
            overwrite = FALSE,
            verbose = TRUE
        )

        experiment <- SpliceWiz::findSpliceWizOutput(process_dir)
        if (nrow(experiment) != length(sample_names) ||
            !setequal(experiment$sample, sample_names))
            stop("processBAM output does not contain exactly the four expected samples.",
                 call. = FALSE)

        SpliceWiz::collateData(
            experiment,
            reference_path = reference_dir,
            output_path = collated_dir,
            novelSplicing = FALSE,
            forceStrandAgnostic = FALSE,
            packageCOVfiles = FALSE,
            overwrite = FALSE,
            n_threads = min(config$threads, 4L),
            lowMemoryMode = TRUE
        )
    }
    dir.create(plot_dir)

    col_data <- data.frame(
        sample = sample_names,
        condition = manifest$condition,
        stringsAsFactors = FALSE
    )
    se <- SpliceWiz::makeSE(
        collate_path = collated_dir,
        colData = col_data,
        realize = FALSE
    )

    sample_plot_labels <- c(
        nt = "Patient nt",
        puro = "Patient puro",
        control_nt = "Pool nt",
        control_puro = "Pool puro"
    )
    coverage_labels <- unname(sample_plot_labels[manifest$condition])
    if (anyNA(coverage_labels))
        stop("Unexpected sample condition in sample manifest.", call. = FALSE)
    junction_min_reads <- 20L
    coverage_files <- "chek2_coverage_all_samples.png"
    coverage_data <- SpliceWiz::getCoverageData(
        se = se,
        Gene = "CHEK2",
        tracks = sample_names
    )
    coverage_plot_data <- SpliceWiz::getPlotObject(
        object = coverage_data,
        tracks = sample_names
    )
    for (sample_name in sample_names) {
        coverage_plot_data <- filter_plot_junctions(
            coverage_plot_data,
            sample_name = sample_name,
            min_reads = junction_min_reads
        )
    }
    exon_ranges <- get_splicewiz_exon_ranges(
        coverage_plot_data,
        track_name = sample_names[[1L]],
        track_label = coverage_labels[[1L]]
    )
    exon_coverage <- make_exon_coverage_comparison(
        exon_ranges = exon_ranges,
        process_dir = process_dir,
        samples = manifest
    )
    coverage_table <- "exon_coverage_comparison.tsv"
    utils::write.table(
        make_exon_coverage_table(
            exon_coverage$coverage,
            exon_coverage$comparison,
            exon_order = exon_coverage$coverage$exon[
                !duplicated(exon_coverage$coverage$exon)
            ]
        ),
        file.path(plot_dir, coverage_table),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
    track_list <- stats::setNames(as.list(sample_names), coverage_labels)
    exon_extent <- range(c(
        IRanges::start(exon_ranges),
        IRanges::end(exon_ranges)
    ))
    variant_visible <- !is.null(variant_pos) &&
        variant_pos >= exon_extent[[1L]] && variant_pos <= exon_extent[[2L]]
    variant_note <- if (is.null(variant_pos)) {
        "Variantposition er ikke angivet; ingen variantlinje vises."
    } else if (!variant_visible) {
        paste("Variantens VCF-ankerposition", variant_pos, "ligger uden for det viste exoninterval; ingen variantlinje vises.")
    } else {
        paste("Den lodrette røde linje markerer variantens 1-baserede VCF-ankerposition:", variant_pos, ".")
    }
    if (!config$plots_only && !is.null(variant_pos))
        writeLines(format(variant_pos, scientific = FALSE, trim = TRUE), variant_file)
    if (!variant_visible) message(variant_note)
    coverage_plot <- SpliceWiz::plotView(
        object = coverage_plot_data,
        trackList = track_list,
        view_start = exon_extent[[1L]],
        view_end = exon_extent[[2L]],
        filterByTranscripts = "NM_007194.4",
        plotJunctions = TRUE,
        junctionThreshold = 0,
        plotAnnotations = FALSE,
        usePlotly = FALSE
    )
    exon_plot <- make_exon_track(exon_ranges)
    gene_model_plot <- make_gene_model_track(exon_ranges)
    comparison_plot <- make_exon_coverage_plot(exon_coverage$comparison, exon_ranges)
    combined_plot <- combine_coverage_tracks(
        coverage_plot, exon_plot, gene_model_plot, comparison_plot,
        if (variant_visible) variant_pos else NULL
    )
    save_splicewiz_plot(
        combined_plot,
        file.path(plot_dir, coverage_files),
        "CHEK2 coverage — all samples",
        width = 18,
        height = 14
    )

    report_path <- build_report(
        output_dir = output_dir,
        samples = manifest,
        process_dir = process_dir,
        plot_dir = plot_dir,
        coverage_files = coverage_files,
        coverage_table = coverage_table,
        package_version = package_version,
        threads = config$threads,
        report_filename = report_filename,
        junction_min_reads = junction_min_reads,
        variant_note = variant_note
    )
    message("CHEK2 SpliceWiz report created: ", report_path)
    if (!config$plots_only)
        message("Input BAMs were mounted read-only; outputs are in: ", output_dir)
}

if (sys.nframe() == 0L) {
    config <- parse_args(commandArgs(trailingOnly = TRUE))
    if (!is.null(config)) run_workflow(config)
}
