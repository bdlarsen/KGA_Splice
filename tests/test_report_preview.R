#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "preview_report_layout.R"))
tmp <- tempfile("report_preview_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
stopifnot(!is_symlink(file.path(tmp, "not-created.html")))
regular_file <- file.path(tmp, "regular.html")
writeLines("regular", regular_file)
stopifnot(!is_symlink(regular_file))
link_file <- file.path(tmp, "link.html")
if (file.symlink(regular_file, link_file))
    stopifnot(is_symlink(link_file))

legacy <- paste0(
    '<!doctype html><html lang="da"><head><title>KGA Splice</title>',
    '<style>.warning{background:#fff1d2}</style></head><body>',
    '<h1>KGA Splice: TEST</h1><p class="warning">Gammelt banner</p>',
    '<h2>Kørselsparametre og provenance</h2><p>Parametre</p><pre>run</pre>',
    '<h2>VEP: valgt transkript</h2><p>VEP-data</p>',
    '<h2>SpliceAI</h2><p>SpliceAI-data</p>',
    '<h2>SAI-10k: prædikteret effekt</h2><p>SAI-data</p>',
    '<h2>Forventet splice-site-effekt og observerede junctions</h2><p>Site-data</p>',
    '<h2>Prøver og regionsstatistik</h2><p>Samples</p>',
    '<h2>Dækning ved variant</h2><p>Depth</p>',
    '<h2>Alleludtryk (ASE/MAE)</h2><p>ASE</p>',
    '<h2>Observerede junctions</h2><p>Junctions</p>',
    '<h2 id="igv-host-snapshot">IGV-snapshot</h2><p>IGV</p>',
    '<h2>Eksplorative exontællinger for valgt transkript</h2><p>Exons</p>',
    '<h2>Eksplorative genmodeller</h2><p>Models</p>',
    '<h2>Individuel junction-referencebank</h2><p>Bank</p>',
    '<p>Se også IGV-session.</p></body></html>')
preview <- build_report_preview(legacy)
markers <- c(
    "class=\"exploratory-banner\"",
    "<h2>1. Variant og beregnede forudsigelser</h2>",
    "<h2>2. Prøvedata og RNA-målinger</h2>",
    "<h2>3. Observeret splejsning og transkriptstruktur</h2>",
    "<h2>4. Sammenligning med junction-referencebank</h2>",
    "<h2>5. Kørselsdetaljer</h2>",
    '<details class="run-details"><summary>Kørselsparametre og provenance</summary>',
    "Parametre</p><pre>run</pre></details>",
    "VEP-data", "SpliceAI-data", "SAI-data", "Samples", "Depth", "ASE",
    "Junctions", "IGV", "Exons", "Models", "Bank",
    ".warning{border-left:3px solid #8794a3!important")
positions <- vapply(markers, function(marker) regexpr(marker, preview, fixed = TRUE)[1L], integer(1))
stopifnot(all(positions > 0L),
          positions[2L] < positions[3L],
          positions[3L] < positions[4L],
          positions[4L] < positions[5L],
          positions[5L] < positions[6L],
          positions[6L] < positions[7L],
          grepl("Gammelt banner", preview, fixed = TRUE),
          grepl('<h3 id="igv-host-snapshot">IGV-snapshot</h3>', preview, fixed = TRUE),
          !grepl('<h2 id="igv-host-snapshot">IGV-snapshot</h2>', preview, fixed = TRUE))

no_bank <- sub('<h2>Individuel junction-referencebank</h2><p>Bank</p>', "", legacy, fixed = TRUE)
no_bank_preview <- build_report_preview(no_bank)
stopifnot(grepl("<h2>4. Kørselsdetaljer</h2>", no_bank_preview, fixed = TRUE),
          !grepl("<h2>4. Sammenligning med junction-referencebank</h2>", no_bank_preview, fixed = TRUE))

expect_error <- function(expr, expected) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(error) || !grepl(expected, conditionMessage(error), fixed = TRUE))
        stop("Expected error: ", expected)
}
expect_error(build_report_preview(preview), "already uses the updated layout")
expect_error(build_report_preview(sub("</body>", "", legacy, fixed = TRUE)), "complete KGA Splice HTML report")
cat("Report preview tests passed.\n")
