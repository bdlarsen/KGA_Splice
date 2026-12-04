#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "clinical_core.R"))
source(file.path(base, "scripts", "intron_exploratory.R"))
tmp <- tempfile("intron_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
reference <- list(chrom = "chr1", strand = "+", lines = c(
    'chr1\ttest\texon\t100\t130\t.\t+\t.\tgene_id "G"; transcript_id "T";',
    'chr1\ttest\texon\t200\t230\t.\t+\t.\tgene_id "G"; transcript_id "T";',
    'chr1\ttest\texon\t300\t330\t.\t+\t.\tgene_id "G"; transcript_id "T";',
    'chr1\ttest\texon\t160\t170\t.\t+\t.\tgene_id "G"; transcript_id "OTHER";'))
variant <- list(pos = 150L, ref = "A")
introns <- select_exploratory_introns(reference, "T", variant)
stopifnot(nrow(introns) == 2L, introns$start[1L] == 131L, introns$end[1L] == 199L,
          introns$other_transcript_exon_overlap[1L], !introns$other_transcript_exon_overlap[2L])
patient <- file.path(tmp, "patient.bam")
control <- file.path(tmp, "control.bam")
for (bam in c(patient, control)) { file.create(bam); file.create(paste0(bam, ".bai")) }
info <- file.info(control)
bank <- list(list(condition = "nt", patient_sample = "P", controls = data.frame(
    sample_id = "C", person_id = "CP", bam = control, size = info$size, modified = as.numeric(info$mtime))))
run_checked <- function(command, args, stdout, stderr) {
    writeLines(character(), stderr)
    if (args[1L] == "--version") { writeLines("mock samtools", stdout); return(invisible(NULL)) }
    stopifnot(identical(args[1:6], c("depth", "-aa", "-Q", "20", "-G", "0xF04")))
    region <- args[8L]
    parts <- regmatches(region, regexec("^chr1:([0-9]+)-([0-9]+)$", region))[[1L]]
    positions <- seq.int(as.integer(parts[2L]), as.integer(parts[3L]))
    writeLines(paste("chr1", positions, 10, sep = "\t"), stdout)
}
res <- run_exploratory_introns(reference, "T", variant, patient, bank, tmp, file.path(tmp, "out"))
stopifnot(nrow(res$details) == 4L, nrow(res$summary) == 2L, all(res$details$ratio == 1),
          all(res$summary$control_median == 1), all(res$summary$controls_available == 1),
          file.exists(file.path(tmp, "out", "summary.tsv")))
bank[[1]]$controls$size <- 123
err <- tryCatch(run_exploratory_introns(reference, "T", variant, patient, bank, tmp, file.path(tmp, "bad")),
                error = identity)
stopifnot(inherits(err, "error"), grepl("changed since bank", conditionMessage(err), fixed = TRUE))
short <- reference
short$lines <- c('chr1\ttest\texon\t100\t110\t.\t+\t.\tgene_id "G"; transcript_id "T";',
                 'chr1\ttest\texon\t115\t140\t.\t+\t.\tgene_id "G"; transcript_id "T";')
stopifnot(select_exploratory_introns(short, "T", variant)$status == "intron_too_short")
bank[[1]]$controls$size <- info$size
run_checked <- function(command, args, stdout, stderr) {
    if (args[1L] == "--version") { writeLines("mock samtools", stdout); return(invisible(NULL)) }
    stop("simulated samtools failure")
}
failure_output <- file.path(tmp, "failed")
err <- tryCatch(run_exploratory_introns(reference, "T", variant, patient, bank, tmp, failure_output),
                error = identity)
stopifnot(inherits(err, "error"), grepl("samtools failure", conditionMessage(err), fixed = TRUE),
          grepl("INCOMPLETE", readLines(file.path(failure_output, "STATUS.txt"))[1L], fixed = TRUE))
cat("Exploratory intron tests passed\n")
