#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "check_reference_consolidation.R"))
source(file.path(base, "scripts", "stage_reference_samples.R"))

expect_error <- function(expr, expected) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(err) || !grepl(expected, conditionMessage(err), fixed = TRUE))
        stop("Expected error: ", expected)
}

run_tests <- function() {
    tmp <- tempfile("consolidation_test_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    orig <- file.path(tmp, "original")
    subs <- file.path(tmp, "subsampled")
    prov <- file.path(tmp, "copied")
    expr <- file.path(tmp, "expression")
    pools <- file.path(tmp, "pools")
    counts <- file.path(tmp, "counts")
    for (d in c(file.path(orig, "samples"), file.path(subs, "samples"),
                file.path(prov, "samples"), file.path(expr, "samples"), pools, counts))
        dir.create(d, recursive = TRUE)
    for (bank in c(orig, subs)) {
        saveRDS(c("SN:chr1\tLN:1000"), file.path(bank, "sequence_dictionary.rds"))
        saveRDS(list(reference_id = "synthetic"), file.path(bank, "settings.rds"))
    }
    writeLines("COMPLETE - copied", file.path(prov, "STATUS.txt"))
    writeLines("COMPLETE", file.path(expr, "STATUS.txt"))
    writeLines("transcript", file.path(expr, "transcript_expression.tsv"))
    manifests <- list()
    copied <- list()
    expressions <- list()
    for (condition in c("nt", "puro")) {
        id <- paste0("person1_", condition)
        old_bam <- paste0("/synthetic/original_", condition, ".bam")
        prior_bam <- paste0("/synthetic/old/", id, "/subsample.bam")
        sample_dir <- file.path(prov, "samples", id)
        dir.create(sample_dir)
        bam <- file.path(sample_dir, "subsample.bam")
        writeLines("synthetic", bam)
        writeLines("index", paste0(bam, ".bai"))
        writeLines("COMPLETE", file.path(sample_dir, "STATUS.txt"))
        write.table(data.frame(bam = old_bam, target = "20000000", seed = "100",
                               filters = "-F 0x904 -q 20"), file.path(sample_dir, "input.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        for (bank in c(orig, subs)) {
            sample <- file.path(bank, "samples", id)
            dir.create(sample)
            saveRDS(data.frame(sample_id = id, person_id = "person1", condition = condition,
                               bam = if (bank == orig) old_bam else prior_bam),
                    file.path(sample, "metadata.rds"))
            chrom <- file.path(sample, "chrom_00001.rds")
            saveRDS(data.frame(chrom = "chr1", start = 10L, end = 20L, strand = "+",
                               reads = if (bank == orig) 3 else 7),
                    chrom)
            saveRDS(data.frame(chrom = "chr1", filename = basename(chrom),
                               md5 = unname(tools::md5sum(chrom))), file.path(sample, "inventory.rds"))
        }
        quant <- file.path(expr, "samples", paste0(id, ".quant.sf"))
        writeLines("synthetic quantification", quant)
        manifests[[condition]] <- data.frame(sample_id = id, person_id = "person1",
                                             condition = condition, bam = prior_bam, qc = "pass")
        copied[[condition]] <- data.frame(sample_id = id, person_id = "person1",
                                          condition = condition, bam = paste0("/historical/", id, "/subsample.bam"), qc = "pass")
        expressions[[condition]] <- data.frame(sample_id = id, condition = condition,
                                                pool_bam = normalizePath(bam, mustWork = TRUE),
                                                quant_sf = paste0("/synthetic/", id, ".quant.sf"),
                                                quant_md5 = unname(tools::md5sum(quant)),
                                                original_bam = old_bam)
        p <- file.path(pools, condition)
        d <- file.path(counts, condition)
        dir.create(p)
        dir.create(d)
        writeLines(c("COMPLETE - visual reference only;",
                     "Merge only: inputs were not subsampled or filtered"), file.path(p, "STATUS.txt"))
        writeLines(condition, file.path(p, "condition.txt"))
        writeLines(expressions[[condition]]$pool_bam, file.path(p, "input_bams.txt"))
        writeLines(expressions[[condition]]$pool_bam, file.path(p, "merge_inputs.txt"))
        write.table(data.frame(input_bam = expressions[[condition]]$pool_bam, condition = condition,
                               sampled_fraction = 1), file.path(p, "inputs.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        pool_bam <- file.path(p, paste0("reference_", condition, ".bam"))
        writeLines("pool", pool_bam)
        writeLines("index", paste0(pool_bam, ".bai"))
        pool <- inspect_matched_pool(p, condition, character())
        chrom <- file.path(d, "chrom_00001.rds")
        saveRDS(data.frame(chrom = "chr1", start = 10L, end = 20L, strand = "+", reads = 5), chrom)
        saveRDS(data.frame(chrom = "chr1", filename = basename(chrom),
                           md5 = unname(tools::md5sum(chrom))), file.path(d, "inventory.rds"))
        info <- file.info(pool_bam)
        saveRDS(list(condition = condition, pool_bam = pool$bam, size = info$size,
                     modified = as.numeric(info$mtime), input_list_md5 = pool$input_list_md5),
                file.path(d, "metadata.rds"))
        writeLines("COMPLETE - pooled junction counts;", file.path(d, "STATUS.txt"))
    }
    write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
    write_tsv(do.call(rbind, manifests), file.path(prov, "original_bank_manifest.tsv"))
    write_tsv(do.call(rbind, copied), file.path(prov, "pool_manifest.tsv"))
    write_tsv(do.call(rbind, expressions), file.path(expr, "manifest.tsv"))
    results <- data.frame(status = "COMPLETE",
                          input_bam = vapply(expressions, `[[`, "", "original_bam"),
                          output_bam = vapply(manifests, `[[`, "", "bam"))
    write_tsv(results, file.path(prov, "results.tsv"))
    cmd <- c("--original-bank", orig, "--subsample-bank", subs, "--subsample-provenance", prov,
             "--expression", expr, "--pool-dir", pools, "--pool-counts", counts)
    stopifnot(isTRUE(check_consolidation(cmd)))
    out <- file.path(tmp, "bank_v1.synthetic")
    staged <- stage_reference_samples(c(cmd, "--output-dir", out))
    stopifnot(identical(normalizePath(staged, winslash = "/", mustWork = TRUE),
                        normalizePath(out, winslash = "/", mustWork = TRUE)))
    stopifnot(startsWith(readLines(file.path(out, "STATUS.txt"))[1L], "STAGED"),
              file.exists(file.path(out, "samples", "person1_nt", "junctions", "full", "inventory.rds")),
              file.exists(file.path(out, "samples", "person1_nt", "junctions", "subsampled", "inventory.rds")),
              identical(unname(tools::md5sum(file.path(out, "samples", "person1_nt", "expression", "quant.sf"))),
                        unname(tools::md5sum(file.path(expr, "samples", "person1_nt.quant.sf")))),
              file.exists(file.path(out, "samples", "person1_nt", "visualization", "subsample", "subsample.bam")),
              nrow(read.delim(file.path(out, "summaries", "samples.tsv"))) == 2L,
              nrow(read.delim(file.path(out, "summaries", "full_junctions.tsv"))) == 2L,
              nrow(read.delim(file.path(out, "summaries", "sample_pairs.tsv"))) == 1L)
    for (condition in c("nt", "puro")) {
        new_pools <- file.path(out, "pools", "reads")
        new_counts <- file.path(out, "pools", "junction_counts")
        pool <- validate_migrated_pool(new_pools, new_counts, condition)
        expected <- normalizePath(file.path(out, "samples", paste0("person1_", condition),
                                            "visualization", "subsample", "subsample.bam"), mustWork = TRUE)
        stopifnot(identical(readLines(pool$input_list), expected),
                  identical(readLines(file.path(new_pools, condition, "merge_inputs.txt")), expected),
                  identical(readLines(file.path(out, "provenance", "pool_relocation", condition,
                                               "input_bams.txt")), expressions[[condition]]$pool_bam),
                  identical(readRDS(file.path(out, "provenance", "pool_relocation", condition, "metadata.rds")),
                            readRDS(file.path(counts, condition, "metadata.rds"))),
                  identical(readLines(file.path(pools, condition, "input_bams.txt")),
                            expressions[[condition]]$pool_bam))
    }
    bad_target <- file.path(tmp, "bad_pool_copy")
    dir.create(file.path(bad_target, "pools", "reads"), recursive = TRUE)
    dir.create(file.path(bad_target, "pools", "junction_counts"), recursive = TRUE)
    dir.create(file.path(bad_target, "samples", "person1_nt", "visualization"), recursive = TRUE)
    stopifnot(file.copy(file.path(pools, "nt"), file.path(bad_target, "pools", "reads"), recursive = TRUE),
              file.copy(file.path(counts, "nt"), file.path(bad_target, "pools", "junction_counts"), recursive = TRUE),
              file.copy(file.path(out, "samples", "person1_nt", "visualization", "subsample"),
                        file.path(bad_target, "samples", "person1_nt", "visualization"), recursive = TRUE))
    expr_manifest <- do.call(rbind, expressions)
    bad_bam <- file.path(bad_target, "pools", "reads", "nt", "reference_nt.bam")
    writeLines("xxxx", bad_bam)
    expect_error(relocate_staged_pool(pools, counts, bad_target, expr_manifest, "nt"),
                 "Copied BAM differs")
    stopifnot(!dir.exists(file.path(bad_target, "provenance")))
    legacy <- file.path(tmp, "legacy")
    dir.create(legacy)
    dir.create(file.path(legacy, "pilot"))
    writeLines("historic", file.path(legacy, "pilot", "example.txt"))
    gtf <- file.path(tmp, "annotation.gtf")
    writeLines('chr1\ttest\ttranscript\t1\t10\t.\t+\t.\tgene_id "G1"; transcript_id "NM_000001.1"; gene_name "GENE1"; tag "MANE Select";', gtf)
    writeLines(c("GTF MD5: PLACEHOLDER"), file.path(expr, "PROVENANCE.txt"))
    writeLines(paste("GTF MD5:", unname(tools::md5sum(gtf))), file.path(expr, "PROVENANCE.txt"))
    expression_columns <- c("nt_tx_n", "nt_tx_mean", "nt_tx_median", "nt_tx_sd", "nt_tx_q25", "nt_tx_q75",
                            "nt_gene_mean", "nt_gene_fraction_ge_1_tpm", "nt_expression_indicator",
                            "puro_tx_n", "puro_tx_mean", "puro_tx_median", "puro_tx_sd", "puro_tx_q25",
                            "puro_tx_q75", "puro_gene_mean", "puro_gene_fraction_ge_1_tpm",
                            "puro_expression_indicator")
    expression_row <- data.frame(transcript = "NM_000001.1", gene_id = "G1", gene_name = "GENE1")
    for (field in expression_columns) expression_row[[field]] <- "1"
    write_tsv(expression_row, file.path(expr, "transcript_expression.tsv"))
    bad_gtf <- file.path(tmp, "different.gtf")
    writeLines("different annotation", bad_gtf)
    rejected <- file.path(tmp, "bank_v1.wrong_gtf")
    expect_error(stage_reference_samples(c(cmd, "--output-dir", rejected,
                                          "--legacy-root", legacy, "--gtf", bad_gtf)),
                 "GTF checksum does not match")
    stopifnot(!dir.exists(rejected))
    completed <- file.path(tmp, "bank_v1.complete")
    stage_reference_samples(c(cmd, "--output-dir", completed, "--legacy-root", legacy, "--gtf", gtf))
    stopifnot(startsWith(readLines(file.path(completed, "STATUS.txt"))[1L], "COMPLETE"),
              any(grepl("exploratory pooled analyses", readLines(file.path(completed, "STATUS.txt")),
                        fixed = TRUE)),
              nrow(bank_samples(completed)) == 2L,
              nrow(bank_sample_metrics(completed, bank_samples(completed))) == 2L,
              file.exists(file.path(completed, "archive", "legacy", "pilot", "example.txt")),
              nrow(read.delim(file.path(completed, "expression", "mane", "mane_select_expression.tsv"))) == 1L)
    expression_api <- new.env(parent = globalenv())
    source(file.path(base, "scripts", "reference_expression.R"), local = expression_api)
    reuse <- expression_api$read_expression_manifest(
        file.path(completed, "expression", "reuse_manifest.tsv"), file.path(completed, "pools", "reads"))
    stopifnot(nrow(reuse) == 2L, all(basename(reuse$quant_sf) == "quant.sf"))
    expect_error(add_samples(list("--bank" = completed)), "immutable")
    patient_bed <- file.path(tmp, "patient.bed")
    writeLines("chr1\t0\t30\tJ1\t2\t+\t0\t30\t0\t2\t10,10\t0,20", patient_bed)
    control_file <- file.path(tmp, "controls.txt")
    writeLines("person1_nt", control_file)
    comparison <- file.path(tmp, "comparison")
    compare_samples(list("--bank" = completed, "--condition" = "nt", "--patient" = "other",
                         "--junctions" = patient_bed, "--controls" = control_file,
                         "--region" = "chr1:1-100", "--output-dir" = comparison))
    compared <- read.delim(file.path(comparison, "comparison.tsv"))
    stopifnot(compared$control_reads[compared$intron_start_0 == 10] == 3)
    completion_status <- readLines(file.path(completed, "STATUS.txt"))
    writeLines("INCOMPLETE", file.path(completed, "STATUS.txt"))
    expect_error(bank_samples(completed), "not complete")
    expect_error(bank_sample_directory(completed, "person1_nt"), "not complete")
    writeLines(completion_status, file.path(completed, "STATUS.txt"))
    stopifnot(file.copy(file.path(pools, "nt", "reference_nt.bam"), bad_bam, overwrite = TRUE))
    bad_merge <- file.path(bad_target, "pools", "reads", "nt", "merge_inputs.txt")
    writeLines("/synthetic/incorrect.bam", bad_merge)
    expect_error(relocate_staged_pool(pools, counts, bad_target, expr_manifest, "nt"),
                 "merge input list differs")
    writeLines(expressions$nt$pool_bam, bad_merge)
    bad_subsample <- file.path(bad_target, "samples", "person1_nt", "visualization", "subsample", "subsample.bam")
    writeLines("wrong data", bad_subsample)
    expect_error(relocate_staged_pool(pools, counts, bad_target, expr_manifest, "nt"),
                 "Copied BAM differs")
    stopifnot(!dir.exists(file.path(bad_target, "provenance")))
    pairs <- read.delim(file.path(out, "summaries", "sample_pairs.tsv"))
    stopifnot(pairs$nt_sample == "person1_nt", pairs$puro_sample == "person1_puro")
    saved <- read.delim(file.path(out, "samples", "person1_nt", "source_paths.tsv"),
                        colClasses = "character")
    stopifnot(saved$original_bam == expressions$nt$original_bam,
              saved$quant_sf == expressions$nt$quant_sf)
    expect_error(stage_reference_samples(c(cmd, "--output-dir", out)), "already exists")
    expect_error(stage_reference_samples(c(cmd, "--output-dir", file.path(tmp, "incorrect"))),
                 "name must be bank_v1")
    expect_error(stage_reference_samples(c(cmd, "--output-dir", file.path(orig, "bank_v1.overlap"))),
                 "must not overlap")
    stage_with_failure <- stage_reference_samples
    failing_env <- new.env(parent = environment(stage_reference_samples))
    failing_env$file.copy <- function(from, to, ...) {
        if (basename(to) == "quant.sf") return(FALSE)
        base::file.copy(from, to, ...)
    }
    environment(stage_with_failure) <- failing_env
    partial <- file.path(tmp, "bank_v1.partial")
    expect_error(stage_with_failure(c(cmd, "--output-dir", partial)), "Cannot checksum or copy")
    stopifnot(startsWith(readLines(file.path(partial, "STATUS.txt"))[1L], "INCOMPLETE"))
    changing_stage <- stage_reference_samples
    changing_env <- new.env(parent = environment(stage_reference_samples))
    changing_env$file.copy <- function(from, to, ...) {
        result <- base::file.copy(from, to, ...)
        if (basename(to) == "quant.sf") writeLines("changed during copy", from)
        result
    }
    environment(changing_stage) <- changing_env
    changed_out <- file.path(tmp, "bank_v1.changed")
    expect_error(changing_stage(c(cmd, "--output-dir", changed_out)), "Source changed or copied checksum differs")
    stopifnot(startsWith(readLines(file.path(changed_out, "STATUS.txt"))[1L], "INCOMPLETE"))
    writeLines("synthetic quantification", file.path(expr, "samples", "person1_nt.quant.sf"))
    altered <- do.call(rbind, expressions)
    altered$original_bam[1L] <- "/synthetic/wrong.bam"
    write_tsv(altered, file.path(expr, "manifest.tsv"))
    expect_error(check_consolidation(cmd), "original BAM provenance disagrees")
    write_tsv(do.call(rbind, expressions), file.path(expr, "manifest.tsv"))
    altered_results <- results
    altered_results$input_bam[1L] <- "/synthetic/wrong.bam"
    write_tsv(altered_results, file.path(prov, "results.tsv"))
    expect_error(check_consolidation(cmd), "Subsample results do not match")
    write_tsv(results, file.path(prov, "results.tsv"))
    altered_manifest <- do.call(rbind, copied)
    altered_manifest$person_id[1L] <- "other"
    write_tsv(altered_manifest, file.path(prov, "pool_manifest.tsv"))
    expect_error(check_consolidation(cmd), "Sample identity")
    write_tsv(do.call(rbind, copied), file.path(prov, "pool_manifest.tsv"))
    quant <- file.path(expr, "samples", "person1_nt.quant.sf")
    writeLines("corrupt", quant)
    expect_error(check_consolidation(cmd), "quantification checksum differs")
    writeLines("synthetic quantification", quant)
    chrom <- file.path(subs, "samples", "person1_nt", "chrom_00001.rds")
    writeLines("corrupt", chrom)
    expect_error(check_consolidation(cmd), "Missing or damaged chromosome file")
}

run_tests()
cat("Reference consolidation preflight tests passed\n")
