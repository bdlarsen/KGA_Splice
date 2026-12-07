#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "reference_expression.R"))

expect_error <- function(expr, expected) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(err) || !grepl(expected, conditionMessage(err), fixed = TRUE))
        stop("Expected error: ", expected)
}

run_tests <- function() {
    tmp <- tempfile("expression_test_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    pool <- file.path(tmp, "pool")
    dir.create(pool)
    for (condition in c("nt", "puro")) {
        dir.create(file.path(pool, condition))
        writeLines(c("COMPLETE - visual reference only; synthetic.",
                     "Merge only: inputs were not subsampled or filtered by this pool builder."),
                   file.path(pool, condition, "STATUS.txt"))
        writeLines(condition, file.path(pool, condition, "condition.txt"))
        bams <- paste0("/historical/", condition, c("1.bam", "2.bam"))
        writeLines(bams, file.path(pool, condition, "input_bams.txt"))
        write.table(data.frame(input_bam = bams, condition = condition, sampled_fraction = 1),
                    file.path(pool, condition, "inputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        bam <- file.path(pool, condition, paste0("reference_", condition, ".bam"))
        file.create(bam)
        file.create(paste0(bam, ".bai"))
    }
    gtf <- file.path(tmp, "annotation.gtf")
    writeLines(c(
        'chr1\ttest\ttranscript\t1\t10\t.\t+\t.\tgene_id "G1"; transcript_id "NM_000001.1"; gene_name "GENE1";',
        'chr1\ttest\texon\t1\t10\t.\t+\t.\tgene_id "G1"; transcript_id "NM_000001.1";',
        'chr1\ttest\ttranscript\t1\t20\t.\t+\t.\tgene_id "G1"; transcript_id "NM_000002.1"; gene_name "GENE1";',
        'chr1\ttest\ttranscript\t1\t30\t.\t+\t.\tgene_id "G2"; transcript_id "NR_000003.1"; gene_name "GENE2";',
        'chr1\ttest\ttranscript\t1\t40\t.\t+\t.\tgene_id "G1"; transcript_id "ENST000004.1"; gene_name "GENE1";'
    ), gtf)
    paths <- file.path(tmp, paste0("input", 1:4, ".quant.sf"))
    for (i in seq_along(paths)) {
        x <- data.frame(Name = c("NM_000001.1", "NM_000002.1", "NR_000003.1", "ENST000004.1"),
                        Length = c(10, 20, 30, 40), EffectiveLength = c(8, 18, 28, 38),
                        TPM = switch(i, c(0, 0, 0, 0), c(2, 1, 0.5, 1), c(0.5, 0.5, 0, 0),
                                     c(0, 0, 0.2, 0)), NumReads = c(1, 2, 3, 4))
        write.table(x, paths[i], sep = "\t", quote = FALSE, row.names = FALSE)
    }
    manifest <- data.frame(sample_id = paste0("sample", 1:4),
                           condition = c("nt", "nt", "puro", "puro"),
                           pool_bam = c("/historical/nt1.bam", "/historical/nt2.bam",
                                        "/historical/puro1.bam", "/historical/puro2.bam"),
                           quant_sf = normalizePath(paths, winslash = "/", mustWork = TRUE))
    manifest_path <- file.path(tmp, "manifest.tsv")
    save_manifest <- function(x) write.table(x, manifest_path, sep = "\t", quote = FALSE, row.names = FALSE)
    save_manifest(manifest)
    out <- file.path(tmp, "output")
    params <- c("--pool-dir", pool, "--manifest", manifest_path, "--gtf", gtf, "--output-dir", out)
    build_reference_expression(params)
    result <- read.delim(file.path(out, "transcript_expression.tsv"), check.names = FALSE)
    one <- result[result$transcript == "NM_000001.1", ]
    other <- result[result$transcript == "NR_000003.1", ]
    stopifnot(nrow(result) == 3L, one$gene_name == "GENE1",
              one$nt_tx_mean == 1, one$nt_tx_median == 1,
              isTRUE(all.equal(one$nt_tx_sd, sqrt(2))),
              one$all_tx_n == 4, one$all_tx_mean == 0.625,
              one$nt_tx_q25 == 0.5, one$nt_tx_q75 == 1.5,
              one$nt_gene_mean == 2, one$puro_gene_mean == 0.5,
              one$nt_expression_indicator == "expression_signal",
              one$puro_expression_indicator == "expression_signal",
              other$nt_expression_indicator == "low_expression_signal",
              all(result$nt_tx_n == 2), all(result$puro_tx_n == 2),
              identical(readLines(file.path(out, "STATUS.txt")), "COMPLETE"),
              identical(unname(tools::md5sum(paths)),
                        unname(tools::md5sum(file.path(out, "samples", paste0(manifest$sample_id, ".quant.sf"))))))
    for (i in seq_len(nrow(manifest))) {
        sample_path <- file.path(out, "samples", "by_sample", manifest$sample_id[i], "source_paths.tsv")
        record <- read.delim(sample_path, colClasses = "character", na.strings = character())
        stopifnot(nrow(record) == 1L, record$sample_id == manifest$sample_id[i],
                  record$condition == manifest$condition[i], record$pool_bam == manifest$pool_bam[i],
                  record$quant_sf == normalizePath(manifest$quant_sf[i]),
                  record$quant_directory == dirname(normalizePath(manifest$quant_sf[i])),
                  record$original_bam == "", record$original_bam_directory == "")
    }
    expect_error(build_reference_expression(params), "already exists")
    bad <- manifest[-1L, ]
    save_manifest(bad)
    expect_error(build_reference_expression(params), "match every nt pool input")
    bad <- manifest
    bad$quant_sf[2L] <- bad$quant_sf[1L]
    save_manifest(bad)
    expect_error(build_reference_expression(params), "Duplicate")
    save_manifest(manifest)
    original <- readLines(paths[2L])
    writeLines(sub("NM_000001.1", "NM_999999.1", original, fixed = TRUE), paths[2L])
    expect_error(build_reference_expression(params), "different transcript IDs or lengths")
    writeLines(original, paths[2L])
    bad_quant <- read.delim(paths[2L], check.names = FALSE)
    bad_quant$TPM[1L] <- -1
    write.table(bad_quant, paths[2L], sep = "\t", quote = FALSE, row.names = FALSE)
    expect_error(build_reference_expression(params), "Invalid TPM")
    writeLines(original, paths[2L])
    reordered <- read.delim(paths[2L], check.names = FALSE)
    write.table(reordered[4:1, ], paths[2L], sep = "\t", quote = FALSE, row.names = FALSE)
    reordered_out <- file.path(tmp, "reordered")
    build_reference_expression(c("--pool-dir", pool, "--manifest", manifest_path,
                                 "--gtf", gtf, "--output-dir", reordered_out))
    reordered_result <- read.delim(file.path(reordered_out, "transcript_expression.tsv"))
    stopifnot(reordered_result$nt_tx_mean[reordered_result$transcript == "NM_000001.1"] == 1)
    writeLines(original, paths[2L])
    cli_out <- file.path(tmp, "cli")
    cli_args <- c(file.path(base, "scripts", "reference_expression.R"),
                  "--pool-dir", pool, "--manifest", manifest_path,
                  "--gtf", gtf, "--output-dir", cli_out)
    cli_log <- system2(file.path(R.home("bin"), "Rscript"), shQuote(cli_args),
                       stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(cli_log, "status"))) stop("CLI failed: ", paste(cli_log, collapse = "\n"))
    stopifnot(identical(readLines(file.path(cli_out, "STATUS.txt")), "COMPLETE"))
    provenance <- file.path(tmp, "copied_subsamples")
    dir.create(provenance)
    dir.create(file.path(provenance, "samples"))
    writeLines("COMPLETE - verified copy", file.path(provenance, "STATUS.txt"))
    copied <- original_manifest <- data.frame(
        sample_id = manifest$sample_id, person_id = paste0("person", 1:4),
        condition = manifest$condition, bam = paste0("/old/copy/samples/folder", 1:4, "/subsample.bam"),
        qc = "pass", stringsAsFactors = FALSE)
    original_manifest$bam <- paste0("/old/source/samples/folder", 1:4, "/subsample.bam")
    source_bams <- sub("\\.quant\\.sf$", ".bam", normalizePath(paths, winslash = "/"))
    history <- data.frame(status = "COMPLETE", input_bam = source_bams,
                          output_bam = original_manifest$bam)
    write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
    write_tsv(copied, file.path(provenance, "pool_manifest.tsv"))
    write_tsv(original_manifest, file.path(provenance, "original_bank_manifest.tsv"))
    write_tsv(history, file.path(provenance, "results.tsv"))
    active <- character(4)
    for (i in seq_len(4)) {
        dir <- file.path(provenance, "samples", paste0("folder", i))
        dir.create(dir)
        writeLines("COMPLETE", file.path(dir, "STATUS.txt"))
        write_tsv(data.frame(bam = source_bams[i], target = "20000000",
                             seed = "100", filters = "-F 0x904 -q 20"),
                  file.path(dir, "input.tsv"))
        active[i] <- file.path(dir, "subsample.bam")
        file.create(active[i])
    }
    active <- normalizePath(active, winslash = "/", mustWork = TRUE)
    for (condition in c("nt", "puro")) {
        selected <- manifest$condition == condition
        writeLines(active[selected], file.path(pool, condition, "input_bams.txt"))
        write_tsv(data.frame(input_bam = active[selected], condition = condition, sampled_fraction = 1),
                  file.path(pool, condition, "inputs.tsv"))
    }
    discover_out <- file.path(tmp, "discovered")
    discover_args <- c(file.path(base, "scripts", "reference_expression.R"),
                       "--pool-dir", pool, "--discover", "yes", "--gtf", gtf,
                       "--output-dir", discover_out)
    log <- system2(file.path(R.home("bin"), "Rscript"), shQuote(discover_args),
                   stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(log, "status"))) stop("Discovery CLI failed: ", paste(log, collapse = "\n"))
    discovered <- read.delim(file.path(discover_out, "discovery.tsv"), colClasses = "character")
    stopifnot(identical(discovered$sample_id, manifest$sample_id),
              identical(discovered$original_bam, source_bams),
              file.exists(file.path(discover_out, "discovery_provenance.tsv")),
              identical(readLines(file.path(discover_out, "STATUS.txt")), "COMPLETE"))
    for (i in seq_len(nrow(manifest))) {
        path <- file.path(discover_out, "samples", "by_sample", manifest$sample_id[i], "source_paths.tsv")
        record <- read.delim(path, colClasses = "character", na.strings = character())
        stopifnot(nrow(record) == 1L, record$sample_id == manifest$sample_id[i],
                  record$condition == manifest$condition[i], record$pool_bam == active[i],
                  record$original_bam == source_bams[i],
                  record$original_bam_directory == dirname(source_bams[i]),
                  record$quant_sf == normalizePath(manifest$quant_sf[i]),
                  record$quant_directory == dirname(normalizePath(manifest$quant_sf[i])))
    }
    rerun <- file.path(tmp, "manifest_rerun")
    build_reference_expression(c("--pool-dir", pool, "--manifest", file.path(discover_out, "manifest.tsv"),
                                 "--gtf", gtf, "--output-dir", rerun))
    for (id in manifest$sample_id) {
        generated <- file.path("samples", "by_sample", id, "source_paths.tsv")
        stopifnot(identical(readLines(file.path(discover_out, generated)),
                            readLines(file.path(rerun, generated))))
    }
    recorded <- read.delim(file.path(discover_out, "manifest.tsv"), colClasses = "character")
    recorded$quant_md5[1L] <- paste(rep("0", 32L), collapse = "")
    write_tsv(recorded, file.path(tmp, "tampered_manifest.tsv"))
    expect_error(read_expression_manifest(file.path(tmp, "tampered_manifest.tsv"), pool),
                 "checksum mismatch")
    write_tsv(rbind(copied, copied[1L, ]), file.path(provenance, "pool_manifest.tsv"))
    expect_error(discover_expression_manifest(pool), "ambiguous in provenance")
    write_tsv(copied, file.path(provenance, "pool_manifest.tsv"))
    history$input_bam[1L] <- source_bams[2L]
    write_tsv(history, file.path(provenance, "results.tsv"))
    expect_error(discover_expression_manifest(pool), "does not match recorded provenance")
    history$input_bam[1L] <- source_bams[1L]
    write_tsv(history, file.path(provenance, "results.tsv"))
    file.rename(paths[1L], paste0(paths[1L], ".hidden"))
    expect_error(discover_expression_manifest(pool), "quantification not found")
    file.rename(paste0(paths[1L], ".hidden"), paths[1L])
    for (condition in c("nt", "puro")) {
        selected <- manifest$condition == condition
        writeLines(manifest$pool_bam[selected], file.path(pool, condition, "input_bams.txt"))
        write_tsv(data.frame(input_bam = manifest$pool_bam[selected], condition = condition, sampled_fraction = 1),
                  file.path(pool, condition, "inputs.tsv"))
    }
    original_gtf <- readLines(gtf)
    # The exon still maps the first transcript; removing both records must fail.
    writeLines(original_gtf[-c(1L, 2L)], gtf)
    expect_error(build_reference_expression(params), "missing from GTF")
    writeLines(original_gtf, gtf)
    writeLines("INCOMPLETE", file.path(pool, "nt", "STATUS.txt"))
    expect_error(build_reference_expression(params), "Matched pool is incomplete")
    single <- expression_stats(matrix(c(0, 2), ncol = 1L), "single_")
    stopifnot(all(is.na(single$single_sd)), identical(single$single_fraction_ge_1_tpm, c(0, 1)))
    cat("Reference expression tests passed\n")
}
run_tests()
