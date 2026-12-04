#!/usr/bin/env Rscript
script_file <- if (sys.nframe() == 0L) {
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
} else {
    tail(Filter(function(x) is.character(x) && length(x) == 1L,
                lapply(sys.frames(), function(frame) frame$ofile)), 1L)[[1L]]
}
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
source(file.path(script_dir, "clinical_core.R"))
source(file.path(script_dir, "igv_snapshot_core.R"))

write_new_report <- function(path, html) {
    con <- file(path, open = "wx", encoding = "UTF-8")
    on.exit(close(con))
    writeLines(html, con, useBytes = TRUE)
}

publish_igv_failure <- function(project) {
    report_dir <- file.path(project, "Report")
    pending <- file.path(report_dir, ".index_pending")
    destination <- file.path(report_dir, "index.html")
    if (!file.exists(pending)) stop_input("Pending report is missing; cannot publish IGV failure report.")
    html <- paste(readLines(pending, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    warning <- '<p class="warning">IGV-snapshot fejlede på værten. Analysen er bevaret uden snapshot; se launcherens fejl og IGV-logs.</p>'
    if (grepl("<body>", html, fixed = TRUE)) {
        html <- sub("<body>", paste0("<body>", warning), html, fixed = TRUE)
    } else {
        html <- paste0(warning, html)
    }
    html <- sub("<tr><td>IGV-snapshot</td><td>Ikke aktiveret</td></tr>",
                "<tr><td>IGV-snapshot</td><td>Fejlet på IGV-værten</td></tr>", html, fixed = TRUE)
    a <- gregexpr("<h2>IGV-snapshot</h2>", html, fixed = TRUE)[[1L]]
    b <- gregexpr("<p>Heatmaps:", html, fixed = TRUE)[[1L]]
    if (length(a) == 1L && length(b) == 1L && a[1L] > 0L && b[1L] > a[1L])
        html <- paste0(substr(html, 1L, a[1L] - 1L), "<h2>IGV-snapshot</h2>", warning,
                       substr(html, b[1L], nchar(html)))
    write_new_report(destination, html)
    invisible(destination)
}

host_igv_snapshot <- function(project, igv, fasta, render = render_igv_snapshot, find_command = Sys.which,
                              run_isolation = system2, pending = FALSE) {
    if (!requireNamespace("xml2", quietly = TRUE)) stop_input("R package xml2 is required on the IGV host.")
    project <- normalizePath(project, mustWork = TRUE)
    if (grepl("[[:space:]]", project)) stop_input("Project path must not contain whitespace.")
    report_dir <- file.path(project, "Report")
    report <- file.path(report_dir, if (pending) ".index_pending" else "index.html")
    session_file <- file.path(project, "IGV", "paired_IGV.xml")
    status_file <- file.path(project, "STATUS.txt")
    if (!file.exists(report) || !file.exists(session_file) || !file.exists(status_file))
        stop_input("A completed KGA Splice project, report and IGV session are required.")
    status <- readLines(status_file, warn = FALSE)
    if (!length(status) || !identical(status[1L], "KGA Splice Pipeline research/validation candidate - not approved for clinical use"))
        stop_input("Project is incomplete; host snapshot requires a completed analysis.")
    if (!file.exists(fasta) || !file.exists(paste0(fasta, ".fai")))
        stop_input("Local FASTA and its .fai index are required.")
    if (!file.exists(igv) || dir.exists(igv) || file.access(igv, 1L) != 0L)
        stop_input("IGV launcher missing or not executable.")
    if (!nzchar(find_command("xvfb-run"))) stop_input("xvfb-run is required on the IGV host.")
    bwrap <- unname(find_command("bwrap"))
    if (length(bwrap) != 1L || is.na(bwrap) || !nzchar(bwrap))
        stop_input("bubblewrap (bwrap) is required to protect input files and isolate IGV.")
    session <- xml2::read_xml(session_file)
    locus <- xml2::xml_attr(xml2::xml_root(session), "locus")
    if (length(locus) != 1L || is.na(locus) ||
        !grepl("^[A-Za-z0-9_.-]+:[0-9]+-[0-9]+$", locus))
        stop_input("IGV session has an invalid or missing locus.")
    paths <- xml2::xml_attr(xml2::xml_find_all(session, ".//Resource[@path]"), "path")
    if (!length(paths) || anyNA(paths) || any(!grepl("^(/|[A-Za-z]:[/\\\\])", paths)) ||
        any(grepl("[[:space:]]", paths)) || any(!file.exists(paths)))
        stop_input("All IGV resources must be existing local absolute paths without whitespace.")
    html <- paste(readLines(report, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    begin <- "<h2>IGV-snapshot</h2>"
    end <- "<p>Heatmaps:"
    a <- gregexpr(begin, html, fixed = TRUE)[[1L]]
    b <- gregexpr(end, html, fixed = TRUE)[[1L]]
    body <- gregexpr("<body>", html, fixed = TRUE)[[1L]]
    if (length(a) != 1L || length(b) != 1L || a[1L] < 0L || b[1L] <= a[1L] ||
        length(body) != 1L || body[1L] < 0L || body[1L] >= a[1L])
        stop_input("Report IGV section is missing or ambiguous; original report was not changed.")
    overview_pattern <- "<tr><td>IGV-snapshot</td><td>(Ikke aktiveret|Aktiveret)</td></tr>"
    overview <- gregexpr(overview_pattern, html)[[1L]]
    if (overview[1L] > 0L && length(overview) != 1L)
        stop_input("Report IGV overview is ambiguous; original report was not changed.")
    work <- tempfile("igv_host_", tmpdir = report_dir)
    if (!dir.create(work, mode = "0700")) stop_input("Cannot create unique snapshot directory.")
    for (name in c("Logs", "Report")) if (!dir.create(file.path(work, name)))
        stop_input("Cannot create snapshot directory: ", name)
    writeLines("INCOMPLETE", file.path(work, "STATUS.txt"))
    isolated_runner <- function(command, args, stdout, stderr, timeout) {
        runtime <- file.path(work, "Logs", "igv_runtime")
        genome_list <- file.path(runtime, "offline_genomes.tsv")
        writeLines(character(), genome_list)
        writeLines(paste0("IGV.genome.sequence.dir=", genome_list), file.path(runtime, "prefs.properties"))
        run_isolation(bwrap, c("--die-with-parent", "--unshare-user", "--unshare-net", "--unshare-pid", "--unshare-ipc",
                         "--ro-bind", "/", "/", "--bind", shQuote(work), shQuote(work),
                         "--tmpfs", "/tmp", "--tmpfs", "/run", "--proc", "/proc",
                         "--dev", "/dev", "--setenv", "HOME", shQuote(work),
                         "--setenv", "JAVA_TOOL_OPTIONS", shQuote(paste0("-Duser.home=", work)),
                         "--", shQuote(command), args),
                stdout = stdout, stderr = stderr, timeout = timeout)
    }
    result <- render(igv, session_file, fasta, work, locus, runner = isolated_runner)
    if (!identical(result$status, "available"))
        stop_input("Host IGV snapshot failed: ", result$detail, ". Logs: ", file.path(work, "Logs"))
    snapshot <- paste0(basename(work), "/Report/igv_snapshot.svg")
    destination <- file.path(report_dir, if (pending) "index.html" else paste0("index_", basename(work), ".html"))
    if (file.exists(destination)) stop_input("Snapshot report already exists: ", destination)
    section <- paste0('<h2 id="igv-host-snapshot">IGV-snapshot</h2>', '<p>Snapshot lavet på IGV-værten. Billedet kan indeholde oprindelige prøve- og kontrolnavne. ',
        'Kontrollér visuelt mod IGV-sessionen; formatkontrol bekræfter ikke, at alle spor er gengivet. ',
        'Ingen automatisk fortolkning.</p><p><a href="', snapshot, '">Åbn SVG</a></p><img src="',
        snapshot, '" alt="IGV-snapshot">')
    updated <- paste0(substr(html, 1L, a[1L] - 1L), section, substr(html, b[1L], nchar(html)))
    body_end <- body[1L] + nchar("<body>") - 1L
    updated <- paste0(substr(updated, 1L, body_end),
                      '<p><a href="#igv-host-snapshot">Gå til IGV-snapshot</a></p>',
                      substr(updated, body_end + 1L, nchar(updated)))
    if (overview[1L] > 0L)
        updated <- sub(overview_pattern, '<tr><td>IGV-snapshot</td><td>Aktiveret på IGV-værten</td></tr>', updated)
    writeLines(c("COMPLETE", paste("Locus:", locus), paste("IGV:", igv),
                 paste("FASTA:", fasta), paste("Report:", destination)),
               file.path(work, "STATUS.txt"))
    write_new_report(destination, updated)
    cat("Host IGV snapshot report: ", destination, "\n", sep = "")
    invisible(destination)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args) %in% c(4L, 5L) || args[4L] != "--network-isolated" ||
        (length(args) == 5L && args[5L] != "--pending-report"))
        stop_input("Usage: host_igv_snapshot.R PROJECT IGV FASTA --network-isolated [--pending-report]")
    pending <- length(args) == 5L
    tryCatch(host_igv_snapshot(args[1L], args[2L], args[3L], pending = pending), error = function(e) {
        if (pending) {
            tryCatch(publish_igv_failure(args[1L]), error = function(publish_error) {
                stop_input("Host IGV failed: ", conditionMessage(e),
                           "; failure report could not be published: ", conditionMessage(publish_error))
            })
        }
        stop_input(conditionMessage(e))
    })
}
