#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "reference_bank.R"))
expect_error <- function(expr, expected) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(err) || !grepl(expected, conditionMessage(err), fixed = TRUE)) stop("Expected error: ", expected)
}
tmp <- tempfile("bank_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
fake_tool <- file.path(tmp, "regtools")
writeLines("mock version", fake_tool)
bank_regtools <- function() fake_tool
reference_run <- function(command, args, stdout, stderr) {
    writeLines(character(), stderr)
    if (command == "samtools" && args[1L] == "view") {
        writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000"), stdout)
    } else if (command == "regtools") {
        if (basename(tail(args, 1L)) == "two.bam") {
            writeLines("chr1\t140\t210\tJ1\t3\t+\t140\t210\t0\t2\t10,10\t0,60", stdout)
        } else {
            writeLines("chr1\t140\t310\tJ2\t4\t+\t140\t310\t0\t2\t10,10\t0,160", stdout)
        }
    } else writeLines(character(), stdout)
}
paths <- file.path(tmp, c("one.bam", "two.bam", "three.bam"))
for (p in paths) { file.create(p); file.create(paste0(p, ".bai")) }
preprocess_dir <- file.path(tmp, "preprocess")
dir.create(preprocess_dir)
calls <- list()
eligible_count <- "40000000"
mock_preprocess <- function(command, args, stdout, stderr) {
    calls[[length(calls) + 1L]] <<- list(command = command, args = args)
    if (command == "samtools" && "-c" %in% args) writeLines(eligible_count, stdout)
    else writeLines("mock output", stdout)
    writeLines(character(), stderr)
}
prepared <- prepare_bank_patient_junctions(paths[1L], paths[2L], "patient", preprocess_dir, tmp, mock_preprocess)
stopifnot(file.exists(prepared), length(calls) == 5L,
          identical(calls[[1L]]$args, c("view", "-c", "-F", "0x904", "-q", "20", paths[1L])),
          identical(calls[[2L]]$args, c("view", "-b", "-F", "0x904", "-q", "20",
                                        "--subsample-seed", "100", "--subsample", "0.5000000000", paths[2L])),
          identical(calls[[3L]]$args[1L], "quickcheck"),
          identical(calls[[4L]]$args[1L], "index"),
          calls[[5L]]$command == "regtools")
provenance <- read.delim(file.path(preprocess_dir, "patient.bank_preprocessing.tsv"))
stopifnot(provenance$eligible_alignments == 40000000, provenance$target_alignments == 20000000,
          provenance$fraction == 0.5, provenance$seed == 100, provenance$filters == "-F 0x904 -q 20")
eligible_count <- "19999999"
expect_error(prepare_bank_patient_junctions(paths[1L], paths[2L], "low", preprocess_dir, tmp, mock_preprocess), "at least 20000000")
eligible_count <- "invalid"
expect_error(prepare_bank_patient_junctions(paths[1L], paths[2L], "bad", preprocess_dir, tmp, mock_preprocess), "Invalid eligible")
changed_info <- file.info(paths[1L])
changed_info$size <- changed_info$size + 1
expect_error(prepare_bank_patient_junctions(paths[1L], paths[2L], "changed", preprocess_dir, tmp,
                                            mock_preprocess, changed_info), "changed since region extraction")
eligible_count <- "20000000"
calls <- list()
prepare_bank_patient_junctions(paths[1L], paths[2L], "exact", preprocess_dir, tmp, mock_preprocess)
stopifnot(!"--subsample" %in% calls[[2L]]$args)
manifest <- file.path(tmp, "manifest.tsv")
dat <- data.frame(sample_id = c("s1", "s2"), person_id = c("p1", "p2"), condition = c("minus", "minus"),
                  bam = paths[1:2], qc = "pass")
write.table(dat, manifest, sep = "\t", quote = FALSE, row.names = FALSE)
bank <- file.path(tmp, "bank")
init_bank(list("--bank" = bank, "--reference-id" = "GRCh38_test"))
expect_error(add_samples(list("--bank" = bank, "--manifest" = manifest, "--workers" = "0")), "positive integer")
expect_error(add_samples(list("--bank" = bank, "--manifest" = manifest, "--workers" = "1.5")), "positive integer")
add_samples(list("--bank" = bank, "--manifest" = manifest))
legacy_path <- file.path(bank, "samples", "s1", "metadata.rds")
legacy <- readRDS(legacy_path)
legacy$condition <- "minus"
saveRDS(legacy, legacy_path)
dat$condition <- "nt"
write.table(dat, manifest, sep = "\t", quote = FALSE, row.names = FALSE)
add_samples(list("--bank" = bank, "--manifest" = manifest))
stopifnot(nrow(bank_samples(bank)) == 2L, all(bank_samples(bank)$condition == "nt"))
extra <- data.frame(sample_id = "s3", person_id = "p3", condition = "plus", bam = paths[3], qc = "pass")
write.table(extra, manifest, sep = "\t", quote = FALSE, row.names = FALSE)
add_samples(list("--bank" = bank, "--manifest" = manifest))
stopifnot(nrow(bank_samples(bank)) == 3L)
bad <- extra
bad$sample_id <- "s4"
bad$bam <- paths[1]
write.table(bad, manifest, sep = "\t", quote = FALSE, row.names = FALSE)
expect_error(add_samples(list("--bank" = bank, "--manifest" = manifest)), "Person/condition already exists")
controls <- file.path(tmp, "controls.txt")
writeLines(c("s1", "s2"), controls)
patient_bed <- file.path(tmp, "patient.bed")
writeLines("chr1\t140\t210\tJ1\t10\t+\t140\t210\t0\t2\t10,10\t0,60", patient_bed)
options <- list("--bank" = bank, "--patient" = "p0", "--condition" = "minus",
                "--junctions" = patient_bed, "--controls" = controls, "--region" = "chr1:100-350",
                "--output-dir" = file.path(tmp, "compare"))
compare_samples(options)
stopifnot(identical(reference_condition(c("nt", "puro", "minus", "plus")), c("nt", "puro", "nt", "puro")))
results <- read.delim(file.path(tmp, "compare", "comparison.tsv"))
stopifnot(nrow(results) == 4L,
          results$control_reads[results$control_sample == "s2" & results$intron_end_0 == 200] == 3L,
          results$patient_status[results$control_sample == "s1" & results$intron_end_0 == 300] == "not_observed_coverage_unassessed",
          is.na(results$control_reads[results$control_sample == "s1" & results$intron_end_0 == 200]))
empty_bed <- file.path(tmp, "empty.bed")
file.create(empty_bed)
empty_options <- options
empty_options[["--junctions"]] <- empty_bed
empty_options[["--region"]] <- "chr1:700-800"
empty_options[["--output-dir"]] <- file.path(tmp, "empty")
compare_samples(empty_options)
stopifnot(nrow(read.delim(file.path(tmp, "empty", "comparison.tsv"))) == 0L)
metrics <- bank_sample_metrics(bank, bank_samples(bank)[bank_samples(bank)$sample_id == "s2", , drop = FALSE])
stopifnot(metrics$total_junctions == 1, metrics$total_junction_reads == 3)
options[["--patient"]] <- "p1"
options[["--output-dir"]] <- file.path(tmp, "self")
expect_error(compare_samples(options), "own control")
options[["--patient"]] <- "p0"
options[["--condition"]] <- "plus"
expect_error(compare_samples(options), "condition does not match")
options[["--condition"]] <- "minus"
options[["--output-dir"]] <- file.path(tmp, "corrupt")
inventory <- readRDS(file.path(bank, "samples", "s1", "inventory.rds"))
writeLines("damaged", file.path(bank, "samples", "s1", inventory$filename[1L]))
expect_error(compare_samples(options), "Missing or damaged chromosome file")
expect_error(bank_sample_metrics(bank, bank_samples(bank)[bank_samples(bank)$sample_id == "s1", , drop = FALSE]),
             "Missing or damaged chromosome file")
for (entry in list(c("patient-A", "patient_person", "nt"),
                   c("patient-B", "patient_person", "puro"))) {
    d <- file.path(bank, "samples", entry[1L])
    dir.create(d)
    saveRDS(data.frame(sample_id = entry[1L], person_id = entry[2L], condition = entry[3L],
                       bam = "fixture", size = 1, modified = 1), file.path(d, "metadata.rds"))
}
auto <- select_automatic_bank_controls(bank, c("patient", "p2"))
stopifnot(setequal(auto$excluded$sample_id, c("patient-A", "patient-B", "s2")),
          setequal(auto$selected$sample_id, c("s1", "s3")))
auto_by_exact <- select_automatic_bank_controls(bank, "patient-A")
stopifnot(setequal(auto_by_exact$excluded$sample_id, c("patient-A", "patient-B")),
          auto_by_exact$excluded$reason[auto_by_exact$excluded$sample_id == "patient-B"] == "same_bank_person_as_match")
auto_by_person <- select_automatic_bank_controls(bank, "unrelated", "p3")
stopifnot(identical(auto_by_person$excluded$sample_id, "s3"))
no_match <- select_automatic_bank_controls(bank, "nobody")
stopifnot(nrow(no_match$excluded) == 0L)
writeLines("changed", fake_tool)
expect_error(add_samples(list("--bank" = bank, "--manifest" = manifest)), "regtools differs")
cat("Reference bank mocked tests passed\n")
