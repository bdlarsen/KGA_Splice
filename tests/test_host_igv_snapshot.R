#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "host_igv_snapshot.R"))
tmp <- tempfile("host_igv_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
for (d in c("Report", "IGV")) dir.create(file.path(tmp, d))
fasta <- file.path(tmp, "genome.fa")
writeLines(">chr17\nA", fasta)
writeLines("chr17\t1\t7\t1\t2", paste0(fasta, ".fai"))
bam <- file.path(tmp, "sample.bam")
file.create(bam)
session <- xml2::xml_new_root("Session", genome = "hg38", locus = "chr17:1-100")
resources <- xml2::xml_add_child(session, "Resources")
xml2::xml_add_child(resources, "Resource", path = bam)
xml2::write_xml(session, file.path(tmp, "IGV", "paired_IGV.xml"))
original <- '<html><body><table><tr><td>IGV-snapshot</td><td>Ikke aktiveret</td></tr></table><h2>IGV-snapshot</h2><p>not enabled</p><p>Heatmaps: test</p></body></html>'
writeLines(original, file.path(tmp, "Report", "index.html"))
writeLines("KGA Splice Pipeline research/validation candidate - not approved for clinical use", file.path(tmp, "STATUS.txt"))
igv <- file.path(tmp, if (.Platform$OS.type == "windows") "igv.exe" else "igv.sh")
if (.Platform$OS.type == "windows") file.copy(file.path(R.home("bin"), "Rscript.exe"), igv) else {
    writeLines("#!/bin/sh", igv)
    Sys.chmod(igv, "0755")
}
finder <- function(x) "xvfb-run"
render <- function(igv, session_path, fasta, project, locus, runner) {
    stopifnot(locus == "chr17:1-100")
    writeLines('<svg xmlns="http://www.w3.org/2000/svg"/>', file.path(project, "Report", "igv_snapshot.svg"))
    list(status = "available", detail = locus)
}
first <- host_igv_snapshot(tmp, igv, fasta, render, finder)
second <- host_igv_snapshot(tmp, igv, fasta, render, finder)
stopifnot(first != second, file.exists(first), file.exists(second),
          identical(readLines(file.path(tmp, "Report", "index.html")), original))
html <- paste(readLines(first, warn = FALSE), collapse = "")
stopifnot(grepl("Snapshot lavet på IGV-værten", html, fixed = TRUE),
          grepl("Report/igv_snapshot.svg", html, fixed = TRUE),
          grepl('href="#igv-host-snapshot"', html, fixed = TRUE),
          grepl('<h2 id="igv-host-snapshot">', html, fixed = TRUE),
          grepl('<tr><td>IGV-snapshot</td><td>Aktiveret på IGV-værten</td></tr>', html, fixed = TRUE),
          !grepl('<tr><td>IGV-snapshot</td><td>Ikke aktiveret</td></tr>', html, fixed = TRUE),
          grepl("<p>Heatmaps: test", html, fixed = TRUE))
original_active <- sub("Ikke aktiveret", "Aktiveret", original, fixed = TRUE)
writeLines(original_active, file.path(tmp, "Report", "index.html"))
active_report <- host_igv_snapshot(tmp, igv, fasta, render, finder)
stopifnot(grepl("Aktiveret på IGV-værten", paste(readLines(active_report, warn = FALSE), collapse = ""), fixed = TRUE),
          identical(readLines(file.path(tmp, "Report", "index.html")), original_active))
original_no_overview <- sub('<table>.*</table>', '', original)
writeLines(original_no_overview, file.path(tmp, "Report", "index.html"))
stopifnot(file.exists(host_igv_snapshot(tmp, igv, fasta, render, finder)))
duplicate <- sub("</table>", '<tr><td>IGV-snapshot</td><td>Aktiveret</td></tr></table>', original, fixed = TRUE)
writeLines(duplicate, file.path(tmp, "Report", "index.html"))
error <- tryCatch(host_igv_snapshot(tmp, igv, fasta, render, finder), error = identity)
stopifnot(inherits(error, "error"), grepl("overview is ambiguous", conditionMessage(error), fixed = TRUE),
          identical(readLines(file.path(tmp, "Report", "index.html")), duplicate))
writeLines(original, file.path(tmp, "Report", "index.html"))
writeLines("INCOMPLETE", file.path(tmp, "STATUS.txt"))
error <- tryCatch(host_igv_snapshot(tmp, igv, fasta, render, finder), error = identity)
stopifnot(inherits(error, "error"), grepl("incomplete", conditionMessage(error), fixed = TRUE))
writeLines("KGA Splice Pipeline research/validation candidate - not approved for clinical use", file.path(tmp, "STATUS.txt"))
error <- tryCatch(host_igv_snapshot(tmp, igv, fasta,
    function(...) list(status = "failed", detail = "mock failure"), finder), error = identity)
stopifnot(inherits(error, "error"), grepl("mock failure", conditionMessage(error), fixed = TRUE),
          identical(readLines(file.path(tmp, "Report", "index.html")), original))
isolation_checked <- FALSE
isolated_render <- function(igv, session_path, fasta, project, locus, runner) {
    runtime <- file.path(project, "Logs", "igv_runtime")
    dir.create(runtime)
    runner("xvfb-run", character(), file.path(project, "Logs", "out"), file.path(project, "Logs", "err"), 180L)
    stopifnot(identical(readLines(file.path(runtime, "prefs.properties")),
                        paste0("IGV.genome.sequence.dir=", file.path(runtime, "offline_genomes.tsv"))),
              file.exists(file.path(runtime, "offline_genomes.tsv")))
    writeLines('<svg xmlns="http://www.w3.org/2000/svg"/>', file.path(project, "Report", "igv_snapshot.svg"))
    list(status = "available", detail = locus)
}
mock_isolation <- function(command, args, stdout, stderr, timeout) {
    stopifnot(command == "xvfb-run", "--unshare-net" %in% args,
              "JAVA_TOOL_OPTIONS" %in% args, any(grepl("-Duser.home=", args, fixed = TRUE)))
    isolation_checked <<- TRUE
    0L
}
host_igv_snapshot(tmp, igv, fasta, isolated_render, finder, mock_isolation)
stopifnot(isolation_checked)
new_project <- function(name) {
    p <- file.path(tmp, name)
    dir.create(p)
    dir.create(file.path(p, "Report"))
    dir.create(file.path(p, "IGV"))
    file.copy(file.path(tmp, "IGV", "paired_IGV.xml"), file.path(p, "IGV", "paired_IGV.xml"))
    writeLines(original, file.path(p, "Report", ".index_pending"))
    writeLines("KGA Splice Pipeline research/validation candidate - not approved for clinical use", file.path(p, "STATUS.txt"))
    p
}
pending_project <- new_project("pending_success")
pending_report <- host_igv_snapshot(pending_project, igv, fasta, render, finder, pending = TRUE)
stopifnot(basename(pending_report) == "index.html",
          grepl("Snapshot lavet på IGV-værten", paste(readLines(pending_report), collapse = ""), fixed = TRUE),
          !length(Sys.glob(file.path(pending_project, "Report", "index_igv_host_*.html"))),
          identical(readLines(file.path(pending_project, "Report", ".index_pending")), original))
failure_project <- new_project("pending_failure")
error <- tryCatch(host_igv_snapshot(failure_project, igv, fasta,
    function(...) list(status = "failed", detail = "mock failure"), finder, pending = TRUE), error = identity)
stopifnot(inherits(error, "error"), grepl("mock failure", conditionMessage(error), fixed = TRUE))
failure_report <- publish_igv_failure(failure_project)
failure_html <- paste(readLines(failure_report), collapse = "")
stopifnot(grepl("IGV-snapshot fejlede på værten", failure_html, fixed = TRUE),
          grepl("<td>Fejlet på IGV-værten</td>", failure_html, fixed = TRUE),
          identical(readLines(file.path(failure_project, "Report", ".index_pending")), original))
error <- tryCatch(publish_igv_failure(failure_project), error = identity)
stopifnot(inherits(error, "error"), identical(paste(readLines(failure_report), collapse = ""), failure_html))
cli_failure_project <- new_project("cli_failure")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
cli_output <- suppressWarnings(system2(rscript,
    shQuote(c(file.path(base, "scripts", "host_igv_snapshot.R"), cli_failure_project,
              file.path(tmp, "missing_igv"), fasta, "--network-isolated", "--pending-report")),
    stdout = TRUE, stderr = TRUE))
stopifnot(!is.null(attr(cli_output, "status")), attr(cli_output, "status") != 0L,
          any(grepl("IGV launcher missing", cli_output, fixed = TRUE)),
          grepl("IGV-snapshot fejlede", paste(readLines(file.path(cli_failure_project, "Report", "index.html")), collapse = ""), fixed = TRUE))
cat("Host IGV snapshot tests passed\n")
