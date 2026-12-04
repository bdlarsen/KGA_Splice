#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
tmp <- tempfile("synthetic_demo_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
output <- file.path(tmp, "demo")
dir.create(output)
script <- file.path(base, "scripts", "generate_synthetic_demo.R")
status <- system2(file.path(R.home("bin"), "Rscript"),
                  c(shQuote(script), "--output", shQuote(output)))
stopifnot(is.null(status) || identical(status, 0L),
          file.exists(file.path(output, "STATUS.txt")),
          file.exists(file.path(output, "Report", "index.html")),
          file.exists(file.path(output, "Report", "igv_snapshot.svg")),
          file.exists(file.path(output, "IGV", "paired_IGV.xml")),
          file.exists(file.path(output, "SpliceWiz", "index.html")),
          file.exists(file.path(output, "PSI", "rapport", "index.html")),
          file.exists(file.path(output, "BAM", "SYNTH_BRCA1_nt.bam.bai")),
          file.exists(file.path(output, "Logs", "SYNTH_BRCA1_nt_view.out")),
          !file.exists(file.path(output, "INCOMPLETE")))
report <- paste(readLines(file.path(output, "Report", "index.html"), warn = FALSE), collapse = "")
stopifnot(grepl("BRCA1", report, fixed = TRUE),
          grepl("Synthetic", report, fixed = TRUE),
          grepl("SpliceWiz", report, fixed = TRUE),
          grepl("PSI", report, fixed = TRUE),
          grepl("igv_snapshot.svg", report, fixed = TRUE))
cat("Synthetic full-report demo tests passed\n")
