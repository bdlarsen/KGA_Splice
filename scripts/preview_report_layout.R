#!/usr/bin/env Rscript

replace_once <- function(text, old, new, required = TRUE) {
    positions <- gregexpr(old, text, fixed = TRUE)[[1L]]
    count <- if (positions[1L] < 0L) 0L else length(positions)
    if (count == 0L && !required) return(text)
    if (count != 1L) stop("Expected exactly one occurrence of: ", old, call. = FALSE)
    start <- positions[1L]
    paste0(substr(text, 1L, start - 1L), new,
           substr(text, start + nchar(old), nchar(text)))
}

replace_heading <- function(text, old, new, required = TRUE) {
    replace_once(text, paste0("<h2>", old, "</h2>"),
                 paste0("<h3>", new, "</h3>"), required)
}

is_symlink <- function(path) {
    target <- Sys.readlink(path)
    length(target) == 1L && !is.na(target) && nzchar(target)
}

build_report_preview <- function(html) {
    if (!grepl("<html", html, fixed = TRUE) || !grepl("</body>", html, fixed = TRUE))
        stop("Input is not a complete KGA Splice HTML report.", call. = FALSE)
    if (grepl('class="run-details"', html, fixed = TRUE) ||
        grepl("<h2>1. Variant og beregnede forudsigelser</h2>", html, fixed = TRUE))
        stop("Report already uses the updated layout; refusing to create a duplicate preview.", call. = FALSE)

    banner_count <- gregexpr('class="exploratory-banner"', html, fixed = TRUE)[[1L]]
    banner_count <- if (banner_count[1L] < 0L) 0L else length(banner_count)
    if (banner_count > 1L) stop("Input contains multiple exploratory banners.", call. = FALSE)
    if (banner_count == 0L) {
        h1_end <- regexpr("</h1>", html, fixed = TRUE)[1L]
        if (h1_end < 0L) stop("Report is missing its title.", call. = FALSE)
        banner <- '<p class="exploratory-banner">Eksplorativ analyse til forskning og validering — ikke klinisk valideret og ikke til selvstændig patientbeslutning.</p>'
        html <- paste0(substr(html, 1L, h1_end + nchar("</h1>") - 1L),
                       banner, substr(html, h1_end + nchar("</h1>"), nchar(html)))
    }

    bank_heading <- "<h2>Individuel junction-referencebank</h2>"
    has_bank <- grepl(bank_heading, html, fixed = TRUE)
    run_number <- if (has_bank) "5" else "4"
    run_heading <- "<h2>Kørselsparametre og provenance</h2>"
    run_start <- regexpr(run_heading, html, fixed = TRUE)[1L]
    vep_heading <- "<h2>VEP: valgt transkript</h2>"
    vep_start <- regexpr(vep_heading, html, fixed = TRUE)[1L]
    if (run_start < 0L || vep_start < 0L || run_start >= vep_start)
        stop("Could not locate the legacy run-details section.", call. = FALSE)
    run_content_start <- run_start + nchar(run_heading)
    run_content <- substr(html, run_content_start, vep_start - 1L)
    run_block <- paste0(
        "<h2>", run_number, ". Kørselsdetaljer</h2>",
        '<details class="run-details"><summary>Kørselsparametre og provenance</summary>',
        run_content, "</details>")
    html <- paste0(substr(html, 1L, run_start - 1L),
                   substr(html, vep_start, nchar(html)))

    html <- replace_heading(html, "VEP: valgt transkript",
                            "VEP: valgt transkript")
    html <- replace_once(html, "<h3>VEP: valgt transkript</h3>",
                         "<h2>1. Variant og beregnede forudsigelser</h2><h3>VEP: valgt transkript</h3>")
    html <- replace_heading(html, "SpliceAI", "SpliceAI")
    html <- replace_heading(html, "SAI-10k: prædikteret effekt", "SAI-10k: prædikteret effekt")
    html <- replace_heading(html, "Forventet splice-site-effekt og observerede junctions",
                            "Forudsagte splice-sites sammenholdt med observerede junctions")
    html <- replace_once(html, "<h2>Prøver og regionsstatistik</h2>",
                         "<h2>2. Prøvedata og RNA-målinger</h2><h3>Prøver og regionsstatistik</h3>")
    html <- replace_heading(html, "Dækning ved variant", "Dækning ved variant")
    html <- replace_heading(html, "Alleludtryk (ASE/MAE)", "Alleludtryk (ASE/MAE)")
    html <- replace_once(html, "<h2>Observerede junctions</h2>",
                         "<h2>3. Observeret splejsning og transkriptstruktur</h2><h3>Observerede junctions</h3>")
    html <- replace_once(html, '<h2 id="igv-host-snapshot">IGV-snapshot</h2>',
                         '<h3 id="igv-host-snapshot">IGV-snapshot</h3>', required = FALSE)
    html <- replace_heading(html, "Eksplorative exontællinger for valgt transkript",
                            "Eksplorative exontællinger for valgt transkript", required = FALSE)
    html <- replace_heading(html, "Eksplorative genmodeller",
                            "Eksplorative genmodeller", required = FALSE)
    if (has_bank) {
        html <- replace_once(html, bank_heading,
                             "<h2>4. Sammenligning med junction-referencebank</h2><h3>Individuel junction-referencebank</h3>")
    }
    html <- replace_once(html, "</body>",
                         paste0(run_block, "</body>"))

    style <- paste0(
        '<style id="kga-preview-layout">',
        '.warning{border-left:3px solid #8794a3!important;background:#f6f7f8!important;padding:.5em .8em!important;margin:.7em 0!important}',
        '.exploratory-banner{background:#fff1d2!important;padding:.85em 1em!important;border-left:4px solid #d59b00!important;font-weight:600}',
        'tr.near-variant{background:#f4f1e8!important}',
        'details.run-details{margin:1em 0;padding:.6em .8em;border:1px solid #d5d9de;border-radius:4px}',
        'details.run-details summary{cursor:pointer;font-weight:600}',
        '</style>')
    html <- replace_once(html, "</head>", paste0(style, "</head>"))

    expected <- c("<h2>1. Variant og beregnede forudsigelser</h2>",
                  "<h2>2. Prøvedata og RNA-målinger</h2>",
                  "<h2>3. Observeret splejsning og transkriptstruktur</h2>",
                  if (has_bank) "<h2>4. Sammenligning med junction-referencebank</h2>",
                  paste0("<h2>", run_number, ". Kørselsdetaljer</h2>"),
                  '<details class="run-details"><summary>Kørselsparametre og provenance</summary>')
    positions <- vapply(expected, function(marker) regexpr(marker, html, fixed = TRUE)[1L], integer(1))
    if (any(positions < 0L) || is.unsorted(positions, strictly = TRUE))
        stop("Preview validation failed: report sections are missing or out of order.", call. = FALSE)
    banner_count <- gregexpr('class="exploratory-banner"', html, fixed = TRUE)[[1L]]
    banner_count <- if (banner_count[1L] < 0L) 0L else length(banner_count)
    if (banner_count != 1L) stop("Preview validation failed: expected one exploratory banner.", call. = FALSE)
    html
}

parse_cli <- function(args) {
    if (length(args) == 1L && args[[1L]] %in% c("--help", "-h")) {
        cat("Usage: Rscript preview_report_layout.R --project-dir PROJECT_DIR\n",
            "Creates Report/index_preview.html without changing the existing report or analysis outputs.\n")
        return(NULL)
    }
    if (length(args) != 2L || args[[1L]] != "--project-dir" || !nzchar(args[[2L]]))
        stop("Usage: Rscript preview_report_layout.R --project-dir PROJECT_DIR", call. = FALSE)
    args[[2L]]
}

if (sys.nframe() == 0L) {
    project <- parse_cli(commandArgs(trailingOnly = TRUE))
    if (!is.null(project)) {
        if (!dir.exists(project) || is_symlink(project))
            stop("Project directory must exist and must not be a symlink: ", project, call. = FALSE)
        project <- normalizePath(project, mustWork = TRUE)
        report_dir <- file.path(project, "Report")
        input <- file.path(report_dir, "index.html")
        output <- file.path(report_dir, "index_preview.html")
        if (!dir.exists(report_dir) || is_symlink(report_dir))
            stop("Report directory must exist and must not be a symlink: ", report_dir, call. = FALSE)
        if (!file.exists(input) || dir.exists(input))
            stop("Existing report not found: ", input, call. = FALSE)
        if (file.exists(output) || dir.exists(output) || is_symlink(output))
            stop("Preview already exists; preserve it and choose a different project copy: ", output, call. = FALSE)
        html <- paste(readLines(input, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
        preview <- build_report_preview(html)
        temporary <- tempfile(".index_preview-", tmpdir = report_dir)
        tryCatch(writeLines(preview, temporary, useBytes = TRUE), error = function(error) {
            unlink(temporary)
            stop(error)
        })
        if (file.exists(output) || dir.exists(output) || is_symlink(output) ||
            !file.rename(temporary, output)) {
            unlink(temporary)
            stop("Could not publish preview without overwriting an existing file: ", output, call. = FALSE)
        }
        cat("Preview created: ", output, "\nOriginal report and analysis outputs were not changed.\n", sep = "")
    }
}
