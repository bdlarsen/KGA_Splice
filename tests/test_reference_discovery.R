#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "reference_core.R"))
source(file.path(base, "scripts", "reference_discovery.R"))
expect_error <- function(expr, expected) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(err) || !grepl(expected, conditionMessage(err), fixed = TRUE)) stop("Expected error: ", expected)
}
tmp <- tempfile("discovery_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
dir.create(file.path(tmp, "nested"))
writeLines("fixture", file.path(tmp, "nested", "G150-123-A_test.bam"))
writeLines("fixture", file.path(tmp, "nested", "124.bam"))
selection <- data.frame(sample_id = c("123-A", "124"), person_id = c("p1", "p2"), condition = c("nt", "puro"))
bank <- data.frame(sample_id = character(), person_id = character(), condition = character())
file <- file.path(tmp, "selection.tsv")
write.table(selection, file, sep = "\t", quote = FALSE, row.names = FALSE)
loaded <- read_reference_selection(file)
found <- discover_reference_bams(loaded, bank, tmp)
stopifnot(identical(found$status, c("new", "new")), all(file.exists(found$bam)))
bank <- selection[1L, , drop = FALSE]
found <- discover_reference_bams(loaded, bank, tmp)
stopifnot(identical(found$status, c("already_in_bank", "new")))
conflict <- bank
conflict$person_id <- "wrong"
expect_error(discover_reference_bams(loaded, conflict, tmp), "different person")
conflict <- bank
conflict$sample_id <- "another"
expect_error(discover_reference_bams(loaded, conflict, tmp), "Person/condition already exists")
file.create(file.path(tmp, "123-A_other.bam"))
expect_error(discover_reference_bams(loaded, bank[FALSE, ], tmp), "found 2")
missing <- selection[2L, , drop = FALSE]
missing$sample_id <- "missing"
expect_error(discover_reference_bams(missing, bank, tmp), "found 0")
bad <- rbind(selection, selection[1L, ])
write.table(bad, file, sep = "\t", quote = FALSE, row.names = FALSE)
expect_error(read_reference_selection(file), "Duplicate")
bad <- selection
bad$condition[1L] <- "unknown"
write.table(bad, file, sep = "\t", quote = FALSE, row.names = FALSE)
expect_error(read_reference_selection(file), "nt or puro")
cat("Reference discovery tests passed\n")
