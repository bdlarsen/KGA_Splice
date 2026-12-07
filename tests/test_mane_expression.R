#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "mane_expression.R"))
expect_error <- function(expr, expected) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(err) || !grepl(expected, conditionMessage(err), fixed = TRUE))
        stop("Expected error: ", expected)
}
run_tests <- function() {
    tmp <- tempfile("mane_expression_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    gtf <- file.path(tmp, "input.gtf")
    lines <- c(
        'chr1\ttest\ttranscript\t1\t10\t.\t+\t.\tgene_id "G1"; transcript_id "NM_000001.1"; gene_name "GENE1"; tag "MANE Select";',
        'chr1\ttest\texon\t1\t10\t.\t+\t.\tgene_id "G1"; transcript_id "NM_000001.1"; gene_name "GENE1"; tag "MANE Select";',
        'chr1\ttest\ttranscript\t1\t20\t.\t+\t.\tgene_id "G2"; transcript_id "NM_000002.2"; gene_name "GENE2"; tag "MANE Select";',
        'chr1\ttest\ttranscript\t1\t30\t.\t+\t.\tgene_id "G3"; transcript_id "NM_000003.1"; gene_name "GENE3"; tag "MANE Plus Clinical";')
    writeLines(lines, gtf)
    dir <- file.path(tmp, "expression")
    dir.create(dir)
    writeLines("COMPLETE", file.path(dir, "STATUS.txt"))
    writeLines(paste("GTF MD5:", unname(tools::md5sum(gtf))), file.path(dir, "PROVENANCE.txt"))
    x <- data.frame(transcript = c("NM_000001.1", "NM_000002.1", "NM_000003.1"),
                    gene_id = c("G1", "G2", "G3"), gene_name = c("GENE1", "GENE2", "GENE3"))
    for (condition in c("nt", "puro")) {
        for (col in c("tx_n", "tx_mean", "tx_median", "tx_sd", "tx_q25", "tx_q75",
                      "gene_mean", "gene_fraction_ge_1_tpm"))
            x[[paste0(condition, "_", col)]] <- c(2, 3, 4)
        x[[paste0(condition, "_expression_indicator")]] <- "expression_signal"
    }
    table_path <- file.path(dir, "transcript_expression.tsv")
    write.table(x, table_path, sep = "\t", quote = FALSE, row.names = FALSE)
    out <- file.path(tmp, "out")
    params <- c("--expression-dir", dir, "--gtf", gtf, "--output-dir", out)
    make_mane_expression(params)
    result <- read.delim(file.path(out, "mane_select_expression.tsv"), na.strings = "NA")
    stopifnot(nrow(result) == 2L, result$transcript[1L] == "NM_000001.1",
              result$nt_tx_mean[1L] == 2, result$puro_tx_mean[1L] == 2,
              result$expression_status[1L] == "matched",
              result$transcript[2L] == "NM_000002.2",
              result$expression_status[2L] == "not_in_expression",
              is.na(result$nt_tx_mean[2L]),
              identical(readLines(file.path(out, "STATUS.txt")), "COMPLETE"))
    expect_error(make_mane_expression(params), "already exists")
    writeLines(c(lines, "# changed"), gtf)
    expect_error(make_mane_expression(params), "GTF checksum does not match")
    writeLines(lines, gtf)
    writeLines("INCOMPLETE", file.path(dir, "STATUS.txt"))
    expect_error(make_mane_expression(params), "not complete")
    writeLines("COMPLETE", file.path(dir, "STATUS.txt"))
    x$gene_id[1L] <- "WRONG"
    write.table(x, table_path, sep = "\t", quote = FALSE, row.names = FALSE)
    expect_error(make_mane_expression(params), "gene IDs do not match")
    cat("MANE expression tests passed\n")
}
run_tests()
