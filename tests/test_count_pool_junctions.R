#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "count_pool_junctions.R"))
expect_error <- function(expr, expected) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(err) || !grepl(expected, conditionMessage(err), fixed = TRUE)) stop("Expected error: ", expected)
}
tmp <- tempfile("pool_junction_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
tool <- file.path(tmp, "regtools")
writeLines("mock regtools", tool)
Sys.which <- function(x) if (identical(x, "regtools")) tool else base::Sys.which(x)
dict <- "SN:chr1\tLN:1000"
bank <- file.path(tmp, "bank")
dir.create(bank)
settings <- list(regtools_md5 = unname(tools::md5sum(tool)),
                 regtools_args = c("-s", "XS", "-a", "8", "-m", "50", "-M", "500000"))
saveRDS(settings, file.path(bank, "settings.rds"))
saveRDS(dict, file.path(bank, "sequence_dictionary.rds"))
pool <- file.path(tmp, "pool")
dir.create(pool)
writeLines("bam", file.path(pool, "reference_nt.bam"))
writeLines("index", file.path(pool, "reference_nt.bam.bai"))
writeLines(c("COMPLETE - visual reference only; not individual controls.",
             "Merge only: inputs were not subsampled or filtered by this pool builder."), file.path(pool, "STATUS.txt"))
writeLines("nt", file.path(pool, "condition.txt"))
writeLines("/example/one.bam", file.path(pool, "input_bams.txt"))
writeLines("/example/one.bam", file.path(pool, "merge_inputs.txt"))
writeLines(dict, file.path(pool, "sequence_dictionary.tsv"))
write.table(data.frame(input_bam = "/example/one.bam", condition = "nt", sampled_fraction = 1),
            file.path(pool, "inputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
reference_run <- function(command, args, stdout, stderr) {
    writeLines(character(), stderr)
    if (command == "samtools" && identical(args[1:2], c("view", "-H"))) {
        writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000"), stdout)
    } else if (command == "regtools") {
        stopifnot(identical(args[3:10], settings$regtools_args))
        writeLines("chr1\t140\t220\tJUNC0001\t7\t+\t140\t220\t255,0,0\t2\t10,10\t0,70", stdout)
    } else writeLines(character(), stdout)
}
out <- file.path(tmp, "counts")
params <- c("--pool-dir", pool, "--condition", "nt", "--bank", bank, "--output-dir", out)
count_pool_junctions(params)
inv <- readRDS(file.path(out, "inventory.rds"))
dat <- readRDS(file.path(out, inv$filename[1L]))
stopifnot(nrow(inv) == 1L, inv$chrom == "chr1", dat$start == 150L, dat$end == 210L,
          dat$reads == 7L, inv$md5 == unname(tools::md5sum(file.path(out, inv$filename))),
          startsWith(readLines(file.path(out, "STATUS.txt"))[1L], "COMPLETE"),
          file.exists(file.path(out, "pool_provenance", "STATUS.txt")))
expect_error(count_pool_junctions(params), "already exists")
expect_error(count_pool_junctions(c("--pool-dir", pool, "--condition", "puro", "--bank", bank,
                                    "--output-dir", file.path(tmp, "wrong"))), "missing required")
saveRDS("SN:chr1\tLN:999", file.path(bank, "sequence_dictionary.rds"))
bad <- file.path(tmp, "bad_dictionary")
expect_error(count_pool_junctions(c("--pool-dir", pool, "--condition", "nt", "--bank", bank,
                                    "--output-dir", bad)), "sequence dictionary differs")
stopifnot(identical(readLines(file.path(bad, "STATUS.txt")), "INCOMPLETE"))
saveRDS(dict, file.path(bank, "sequence_dictionary.rds"))
writeLines("/example/different.bam", file.path(pool, "merge_inputs.txt"))
bad <- file.path(tmp, "bad_provenance")
expect_error(count_pool_junctions(c("--pool-dir", pool, "--condition", "nt", "--bank", bank,
                                    "--output-dir", bad)), "lists differ")
stopifnot(identical(readLines(file.path(bad, "STATUS.txt")), "INCOMPLETE"))
writeLines("/example/one.bam", file.path(pool, "merge_inputs.txt"))
previous_run <- reference_run
reference_run <- function(command, args, stdout, stderr) {
    if (command == "regtools") stop_reference("mock regtools failure")
    previous_run(command, args, stdout, stderr)
}
bad <- file.path(tmp, "failed_regtools")
expect_error(count_pool_junctions(c("--pool-dir", pool, "--condition", "nt", "--bank", bank,
                                    "--output-dir", bad)), "mock regtools failure")
stopifnot(identical(readLines(file.path(bad, "STATUS.txt")), "INCOMPLETE"))
reference_run <- function(command, args, stdout, stderr) {
    previous_run(command, args, stdout, stderr)
    if (command == "regtools") writeLines("changed bam", file.path(pool, "reference_nt.bam"))
}
bad <- file.path(tmp, "changed_bam")
expect_error(count_pool_junctions(c("--pool-dir", pool, "--condition", "nt", "--bank", bank,
                                    "--output-dir", bad)), "BAM changed")
stopifnot(identical(readLines(file.path(bad, "STATUS.txt")), "INCOMPLETE"))
cat("Pool junction count mocked tests passed\n")
