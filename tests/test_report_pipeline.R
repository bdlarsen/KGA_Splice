#!/usr/bin/env Rscript
if (!requireNamespace("xml2", quietly = TRUE)) stop("xml2 is required for pipeline test")
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
tmp <- tempfile("report_pipeline_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
for (d in c("bam", "vep", "refs", "out", "vcf_input", "ab", "prefixed", "single", "igv_failed", "igv_empty", "igv_dynamic", "igv_pending", "igv_candidates", "indel", "failed", "failed_plot", "sai", "sai_missing", "sai_failed", "online_vep_run", "bank_pair", "bank_subsample", "bank_auto", "bank_single", "bank_bad", "bank_empty", "bank_intron", "control_bams", "exon", "models", "matched", "matched_single", "matched_bank", "splicewiz", "splicewiz_failed", "splicewiz_without_pools")) dir.create(file.path(tmp, d))
for (d in c("psi", "psi_failed", "psi_single")) dir.create(file.path(tmp, d))
for (id in c("1", "2")) {
    file.create(file.path(tmp, "bam", paste0(id, ".bam")))
    file.create(file.path(tmp, "bam", paste0(id, ".bam.bai")))
}
for (id in c("SYNTH-1234-B", "SYNTH-1234-A")) {
    file.create(file.path(tmp, "bam", paste0(id, "_illumina.bam")))
    file.create(file.path(tmp, "bam", paste0(id, "_illumina.bam.bai")))
}
for (id in c("G150-single", "G150-pair-B-PTEN", "G150-pair-A-PTEN")) {
    file.create(file.path(tmp, "bam", paste0(id, "_illumina.bam")))
    file.create(file.path(tmp, "bam", paste0(id, "_illumina.bam.bai")))
}
file.create(file.path(tmp, "refs", "pool.bam"))
file.create(file.path(tmp, "refs", "pool.bam.bai"))
fa <- file.path(tmp, "genome.fa")
writeLines(">chr17\nA", fa)
writeLines("chr17\t1000\t7\t1\t2", paste0(fa, ".fai"))
file.create(file.path(tmp, "genome.dict"))
module <- file.path(tmp, "sai10k_predictions.py")
writeLines("# simulated module", module)
online_result <- file.path(tmp, "online_result")
dir.create(online_result)
online_row <- setNames(
    as.data.frame(matrix(c(
        "annotation_present", "NM_1.1", "splice_donor_variant", "HIGH",
        "c.4+1A>G", "not provided", "not provided", "not provided", "GENE",
        rep("not provided", 11L)
    ), nrow = 1L), stringsAsFactors = FALSE),
    c("status", "Feature", "Consequence", "IMPACT", "HGVSc", "HGVSp", "EXON", "INTRON",
      "gene_symbol", "gene_id", "biotype", "canonical", "strand", "protein_start",
      "protein_end", "amino_acids", "codons", "existing_variation",
      "clinical_significance", "most_severe_consequence"))
write.table(online_row, file.path(online_result, "annotations.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
writeLines("[{}]", file.path(online_result, "response.json"))
writeLines('{"assembly":"GRCh38"}', file.path(online_result, "provenance.json"))
gtf <- file.path(tmp, "gene.gtf")
writeLines(c('chr17\ttest\texon\t101\t150\t.\t+\t.\tgene_id "GENE"; transcript_id "NM_1.1";',
             'chr17\ttest\texon\t201\t250\t.\t+\t.\tgene_id "GENE"; transcript_id "NM_1.1";',
             'chr17\ttest\tCDS\t111\t150\t.\t+\t0\tgene_id "GENE"; transcript_id "NM_1.1";',
             'chr17\ttest\tCDS\t201\t240\t.\t+\t0\tgene_id "GENE"; transcript_id "NM_1.1";',
             'chr17\ttest\texon\t101\t150\t.\t+\t.\tgene_id "CHEK2"; transcript_id "NM_007194.4";',
             'chr17\ttest\texon\t201\t250\t.\t+\t.\tgene_id "CHEK2"; transcript_id "NM_007194.4";',
             'chr17\ttest\tCDS\t111\t150\t.\t+\t0\tgene_id "CHEK2"; transcript_id "NM_007194.4";',
             'chr17\ttest\tCDS\t201\t240\t.\t+\t0\tgene_id "CHEK2"; transcript_id "NM_007194.4";'), gtf)
splicewiz_reference <- file.path(tmp, "splicewiz_reference")
dir.create(splicewiz_reference)
file.create(file.path(splicewiz_reference, "SpliceWiz.ref.gz"))
matched_args <- character()
for (condition in c("nt", "puro")) {
    p <- file.path(tmp, paste0("pool_", condition))
    count_dir <- file.path(tmp, paste0("pool_counts_", condition))
    dir.create(p); dir.create(count_dir)
    bam <- file.path(p, paste0("reference_", condition, ".bam"))
    writeLines("synthetic bam", bam); file.create(paste0(bam, ".bai"))
    writeLines(c("COMPLETE - visual reference only; not individual controls.",
                 "Merge only: inputs were not subsampled or filtered by this pool builder."), file.path(p, "STATUS.txt"))
    writeLines(condition, file.path(p, "condition.txt"))
    input <- file.path(p, "input_bams.txt")
    writeLines(if (condition == "puro") "/x/G150-1-A_fake/subsample.bam" else "/x/other/subsample.bam", input)
    write.table(data.frame(input_bam = readLines(input), condition = condition, sampled_fraction = 1),
                file.path(p, "inputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    f <- file.path(count_dir, "chrom_00001.rds")
    saveRDS(data.frame(chrom = "chr17", start = 150L, end = 200L, strand = "+", reads = 88), f)
    saveRDS(data.frame(chrom = "chr17", filename = basename(f), md5 = unname(tools::md5sum(f))),
            file.path(count_dir, "inventory.rds"))
    info <- file.info(bam)
    saveRDS(list(condition = condition, pool_bam = normalizePath(bam),
                 input_list_md5 = unname(tools::md5sum(input)), size = info$size,
                 modified = as.numeric(info$mtime)), file.path(count_dir, "metadata.rds"))
    writeLines("COMPLETE - pooled junction counts; research/validation only.", file.path(count_dir, "STATUS.txt"))
    matched_args <- c(matched_args, paste0("-pool-", condition), p,
                      paste0("-pool-counts-", condition), count_dir)
}

run_one <- function(var, gt, output, fail_coverage = FALSE, fail_sashimi = FALSE, enable_sai = FALSE,
                    missing_sai = FALSE, fail_sai = FALSE, sample_ids = "1,2", fail_igv = FALSE,
                    reserved = FALSE, nt_junction_reads = 10L, control_junction_reads = 10L,
                    bank_args = character(), exon_script = NULL,
                    enable_models = FALSE, use_matched = FALSE,
                    splicewiz = FALSE, fail_splicewiz = FALSE, psi = FALSE, fail_psi = FALSE,
                    enable_online_vep = FALSE) {
    env <- new.env(parent = globalenv())
    sai_calls <- 0L
    env$source <- function(file, local = env, ...) {
        result <- base::source(file, local = local, ...)
        if (basename(file) == "reference_bank.R") local$bank_regtools <- function() fake_regtools
        if (basename(file) == "psi_summary.R") local$read_psi_summary <- function(...) list(
            counts = data.frame(Metode = "mock", `Filtrerede sammenligninger` = 0),
            top = data.frame(), outcomes = NULL, region = "synthetic", exon_labels = "E1")
        if (basename(file) == "gene_models.R") local$run_gene_models <- function(project, reference_gtf, reference_lines,
            bams, labels, patient_count, junctions, variant, logs) {
            stopifnot(patient_count == 2L, length(bams) == 3L)
            dir.create(file.path(project, "GeneModels"))
            paths <- file.path(project, "GeneModels", c("nt_raw.bed", "nt_candidate.bed", "puro_raw.bed", "control_raw.bed"))
            for (p in paths) writeLines("chr17\t100\t250\tmodel\t0\t+\t100\t250\t0\t2\t50,50\t0,100", p)
            list(tracks = list(list(path = paths[1L], name = "nt raw unvalidated", sample = labels[1L], type = "raw"),
                               list(path = paths[2L], name = "nt candidate unvalidated", sample = labels[1L], type = "candidate"),
                               list(path = paths[3L], name = "puro raw unvalidated", sample = labels[2L], type = "raw"),
                               list(path = paths[4L], name = "control raw unvalidated", sample = labels[3L], type = "raw")),
                 summary = data.frame(sample = labels, models = 1L, candidates = c(1L, 0L, 0L)))
        }
        result
    }
    env$commandArgs <- function(trailingOnly = FALSE) {
        if (!trailingOnly) return(paste0("--file=", file.path(base, "scripts", "run_analysis.R")))
        c("-variant", var, "-gene", if (splicewiz) "CHEK2" else "GENE",
          "-tx", if (splicewiz) "NM_007194.4" else "NM_1.1",
          if (reserved) "-project-dir" else "-p", output,
          "-bam", file.path(tmp, "bam"), "-s", sample_ids, "-g", fa, "-gtf", gtf,
          if (enable_online_vep) c("-online-vep", online_result) else c("-vep", file.path(tmp, "vep")),
          "-gt", gt,
          if (use_matched) matched_args else c("-refs", file.path(tmp, "refs")),
          if (enable_sai) c("-sai-module", module), bank_args,
          if (!is.null(exon_script)) c("-exon-script", exon_script),
          if (enable_models) c("-gene-models", "yes"),
          if (splicewiz) c("-splicewiz-reference", splicewiz_reference),
          if (psi) c("-psi", "yes"))
    }
    mock_run <- function(command, args, stdout, stderr) {
        writeLines(character(), stderr)
        if (command == "samtools" && args[1L] == "--version") {
            writeLines("samtools test", stdout)
        } else if (command == "samtools" && args[1L] == "faidx") {
            writeLines(c(">chr17", if (var == "17-150-A-G" || grepl("\\.vcf$", var)) "A" else "AC"), stdout)
        } else if (command == "conda") {
            tool <- args[5L]
            if (tool == "Rscript" && grepl("pilot_chek2_fraser_psi.R", args[6L], fixed = TRUE)) {
                if (fail_psi) stop("Simulated PSI failure")
                dir.create(args[8L])
                writeLines("COMPLETE", file.path(args[8L], "STATUS.txt"))
                writeLines("", stdout)
                return(invisible(NULL))
            }
            if (tool == "Rscript" && grepl("run_chek2_splicewiz.R", args[6L], fixed = TRUE)) {
                project_dir <- args[which(args == "--project-dir") + 1L]
                stopifnot(identical(normalizePath(args[which(args == "--reference-dir") + 1L], mustWork = TRUE),
                                    normalizePath(splicewiz_reference, mustWork = TRUE)),
                          args[which(args == "--variant-pos") + 1L] == "150",
                          basename(project_dir) == "CHEK2_1_nt_2_puro",
                          args[which(args == "--output-dir") + 1L] ==
                              file.path(project_dir, "SpliceWiz"))
                if (fail_splicewiz)
                    stop("Simulated SpliceWiz subprocess exit status 134")
                output_dir <- file.path(project_dir, "SpliceWiz")
                stopifnot(dir.exists(output_dir))
                writeLines("<html>SpliceWiz report</html>",
                           file.path(output_dir, "index.html"))
                dir.create(file.path(output_dir, "plots"))
                writeLines("mock plot",
                           file.path(output_dir, "plots", "chek2_coverage_all_samples.png"))
                writeLines(character(), stdout)
                return(invisible(NULL))
            }
            if (tool == "Rscript" && grepl("exon_counts_worker.R", args[6L], fixed = TRUE)) {
                stopifnot(args[14L] == "NM_1.1", file.exists(args[8L]),
                          all(grepl('transcript_id "NM_1.1"', readLines(args[8L]), fixed = TRUE)))
                manifest <- read.delim(args[10L], colClasses = "character")
                counts <- matrix(seq_len(2L * nrow(manifest)), nrow = 2L,
                                 dimnames = list(NULL, manifest$sample))
                saveRDS(list(metadata = data.frame(bin_id = c("E1", "E2"),
                    seqnames = c("chr17", "chr17"), start = c(101L, 201L),
                    end = c(150L, 250L)), counts = counts), args[11L])
                stopifnot(is.data.frame(readRDS(args[13L])))
                writeLines("<svg>mock DEXSeq</svg>", args[12L])
                writeLines("", stdout)
                return(invisible(NULL))
            }
            if (tool == "python") {
                if (!("--check" %in% args)) {
                    if (fail_sai) stop("simulated SAI predictor failure")
                    data <- data.frame(transcript = "NM_1.1", status = "predicted", effect = "partial_exon_deletion",
                        description = "Donor shift", consequence = "exon deletion", size_bp = "1",
                        frameshift = "True", affects_coding = "True")
                    write.table(data, args[which(args == "--output") + 1L], sep = "\t", quote = FALSE, row.names = FALSE)
                    writeLines("{}", args[which(args == "--json") + 1L])
                }
                writeLines(character(), stdout)
                return(invisible(NULL))
            }
            if (tool == "sashimipy") {
                if ("--help" %in% args) {
                    writeLines("sashimipy help", stdout)
                    return(invisible(NULL))
                }
                stopifnot(args[which(args == "-t") + 1L] == "20", "--density-by-strand" %in% args,
                          args[which(args == "--rs") + 1L] == "XS:A:+")
                density <- read.delim(args[which(args == "--density") + 1L], header = FALSE)
                fields <- strsplit(trimws(readLines(args[which(args == "--density") + 1L])), "[[:space:]]+")
                patient_n <- length(strsplit(sample_ids, ",", fixed = TRUE)[[1L]])
                stopifnot(nrow(density) == patient_n + if (use_matched && patient_n == 2L) 2L else 1L,
                          all(lengths(fields) == 5L),
                          all(vapply(fields, function(x) x[5L] == "frf", logical(1))),
                          all(density[[5L]] == "frf"))
                if (fail_sashimi) stop("Simulated sashimipy failure")
                writeLines("%PDF-1.4", args[which(args == "-o") + 1L])
                writeLines(character(), stdout)
                return(invisible(NULL))
            }
            out <- args[which(args == if (tool == "vep") "-o" else "-O") + 1L]
            vcf <- args[which(args == if (tool == "vep") "-i" else "-I") + 1L]
            input <- readLines(vcf)
            input <- input[!startsWith(input, "#")]
            if (tool == "vep") {
                if (enable_online_vep) stop("Local VEP must be skipped in online mode")
                header <- '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: SYMBOL|Consequence|Feature">'
                info <- "CSQ=GENE|splice_donor_variant|NM_1.1"
            } else {
                header <- "##fileformat=VCFv4.2"
                symbol <- if (args[which(args == "-D") + 1L] == "4999") "RefSeqTx-NM_1.1" else "GENE"
                if (symbol == "RefSeqTx-NM_1.1") sai_calls <<- sai_calls + 1L
                info <- paste0("SpliceAI=", strsplit(input, "\t", fixed = TRUE)[[1L]][5L], "|", symbol, "|0.1|0.0|0.0|0.0|1|0|0|0")
                if (symbol == "RefSeqTx-NM_1.1" && missing_sai) info <- "."
            }
            fields <- strsplit(input, "\t", fixed = TRUE)[[1L]]
            fields[8L] <- info
            writeLines(c(header, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", paste(fields, collapse = "\t")), out)
            writeLines(character(), stdout)
        } else if (command == "samtools" && args[1L] == "view" && args[2L] == "-H") {
            writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr17\tLN:1000"), stdout)
        } else if (command == "samtools" && args[1L] == "idxstats") {
            n <- if (basename(args[2L]) == "1.bam") 1000000 else 2000000
            writeLines(c(paste("chr17", 1000, sprintf("%.0f", n), 0, sep = "\t"), "*\t0\t0\t0"), stdout)
        } else if (command == "samtools" && args[1L] == "view" && args[2L] == "-c") {
            writeLines(if ("0x904" %in% args) "40000000" else "2", stdout)
        } else if (command == "samtools" && args[1L] == "depth") {
            if ("-r" %in% args) {
                region <- args[which(args == "-r") + 1L]
                limits <- regmatches(region, regexec("^chr17:([0-9]+)-([0-9]+)$", region))[[1L]]
                positions <- seq.int(as.integer(limits[2L]), as.integer(limits[3L]))
            } else positions <- if (var == "17-150-A-G" || grepl("\\.vcf$", var)) 150L else 150:151
            writeLines(paste("chr17", positions, 20, sep = "\t"), stdout)
        } else if (command == "sambamba" && args[1L] == "view") {
            writeLines("10", stdout)
        } else if (command == "bash" && grepl("pilot_chek2_rmats_psi.sh", args[1L], fixed = TRUE)) {
            dir.create(args[3L])
            writeLines("COMPLETE", file.path(args[3L], "STATUS.txt"))
            writeLines("", stdout)
        } else if (command == "Rscript" && grepl("render_psi_pilot.R", args[1L], fixed = TRUE)) {
            dir.create(args[7L])
            writeLines("COMPLETE", file.path(args[7L], "STATUS.txt"))
            writeLines("<html>PSI</html>", file.path(args[7L], "index.html"))
            writeLines("", stdout)
        } else if (command == "bash") {
            if (fail_coverage) stop("Simulated coverage failure")
            writeLines("chr17\t100\t110\t2", args[4L])
            writeLines("chr17\t100\t110\t-2", args[5L])
            writeLines(character(), stdout)
        } else if (command == "regtools") {
            count <- if (grepl(".bank_subsample.bam", tail(args, 1L), fixed = TRUE)) 7L else
                if (grepl("1_nt.GENE.bam", tail(args, 1L), fixed = TRUE)) nt_junction_reads else control_junction_reads
            writeLines(if (count > 0) paste("chr17", 140, 210, "J1", count, "+", 140, 210, 0, 2, "10,10", "0,60", sep = "\t") else character(), stdout)
        } else if (command == "gatk" && args[1L] == "ASEReadCounter") {
            out <- args[which(args == "-O") + 1L]
            writeLines(c("contig,position,refAllele,altAllele,refCount,altCount", "chr17,150,A,G,12,8"), out)
            writeLines(character(), stdout)
        } else writeLines(character(), stdout)
    }
    exprs <- parse(file.path(base, "scripts", "run_analysis.R"))
    for (expr in exprs) {
        if (grepl('^opt <- parse_options', paste(deparse(expr), collapse = ""))) {
            env$check_required_commands <- function(...) invisible(NULL)
            env$run_checked <- mock_run
            if (fail_igv) env$render_igv_snapshot <- function(...) list(status = "failed", detail = "simulated IGV failure")
        }
        eval(expr, env)
    }
    if (enable_sai) stopifnot(sai_calls == 1L)
    if (reserved) return(normalizePath(output))
    ids <- strsplit(sample_ids, ",", fixed = TRUE)[[1L]]
    condition <- if ("-bank-condition" %in% bank_args) bank_args[match("-bank-condition", bank_args) + 1L] else "treatment_unknown"
    target_gene <- if (splicewiz) "CHEK2" else "GENE"
    file.path(output, if (length(ids) == 1L) paste0(target_gene, "_", ids[1L], "_", condition) else
        paste0(target_gene, "_", ids[1L], "_nt_", ids[2L], "_puro"))
}
fake_regtools <- file.path(tmp, "regtools")
matched_run <- run_one("17-150-A-G", "het", file.path(tmp, "matched"), use_matched = TRUE)
psi_run <- run_one("17-150-A-G", "het", file.path(tmp, "psi"), use_matched = TRUE, psi = TRUE)
psi_html <- paste(readLines(file.path(psi_run, "Report", "index.html"), warn = FALSE), collapse = "\n")
stopifnot(grepl('href="../PSI/rapport/index.html"', psi_html, fixed = TRUE),
          regexpr('<h2 id="variant">', psi_html, fixed = TRUE)[1L] <
              regexpr('<h2 id="psi">', psi_html, fixed = TRUE)[1L],
          regexpr('<h2 id="psi">', psi_html, fixed = TRUE)[1L] <
              regexpr('<h2 id="proever">', psi_html, fixed = TRUE)[1L],
          startsWith(readLines(file.path(psi_run, "PSI", "STATUS.txt"))[1L], "COMPLETE"))
psi_single <- run_one("17-150-A-G", "het", file.path(tmp, "psi_single"),
                      sample_ids = "1", use_matched = TRUE, psi = TRUE)
stopifnot(!dir.exists(file.path(psi_single, "PSI")),
          grepl("Sprunget over", paste(readLines(file.path(psi_single, "Report", "index.html")), collapse = ""), fixed = TRUE))
psi_error <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "psi_failed"),
                              use_matched = TRUE, psi = TRUE, fail_psi = TRUE), error = identity)
stopifnot(inherits(psi_error, "error"),
          startsWith(readLines(file.path(tmp, "psi_failed", "GENE_1_nt_2_puro", "PSI", "STATUS.txt"))[1L], "INCOMPLETE"))
splicewiz_run <- run_one("17-150-A-G", "het", file.path(tmp, "splicewiz"),
                         use_matched = TRUE, splicewiz = TRUE)
splicewiz_html <- paste(readLines(
    file.path(splicewiz_run, "Report", "index.html"),
    warn = FALSE
), collapse = "")
stopifnot(
    file.exists(file.path(splicewiz_run, "SpliceWiz", "index.html")),
    file.exists(file.path(splicewiz_run, "SpliceWiz", "plots", "chek2_coverage_all_samples.png")),
    grepl('href="../SpliceWiz/index.html"', splicewiz_html, fixed = TRUE),
    grepl('src="../SpliceWiz/plots/chek2_coverage_all_samples.png"', splicewiz_html, fixed = TRUE),
    grepl('class="splicewiz-plot"', splicewiz_html, fixed = TRUE),
    grepl('href="sashimi.pdf"', splicewiz_html, fixed = TRUE),
    !grepl('<object data="sashimi.pdf"', splicewiz_html, fixed = TRUE)
)
missing_pools_error <- tryCatch(
    run_one("17-150-A-G", "het", file.path(tmp, "splicewiz_without_pools"),
            splicewiz = TRUE),
    error = identity
)
stopifnot(
    inherits(missing_pools_error, "error"),
    grepl("requires paired nt/puro samples", conditionMessage(missing_pools_error),
          fixed = TRUE)
)
failed_splicewiz_dir <- file.path(tmp, "splicewiz_failed")
splicewiz_error <- tryCatch(
    run_one("17-150-A-G", "het", failed_splicewiz_dir,
            use_matched = TRUE, splicewiz = TRUE, fail_splicewiz = TRUE),
    error = identity
)
failed_splicewiz_project <- file.path(
    failed_splicewiz_dir, "CHEK2_1_nt_2_puro"
)
stopifnot(
    inherits(splicewiz_error, "error"),
    grepl("SpliceWiz subprocess exit status 134",
          conditionMessage(splicewiz_error), fixed = TRUE),
    startsWith(
        readLines(file.path(failed_splicewiz_project, "STATUS.txt"))[1L],
        "INCOMPLETE"
    ),
    !file.exists(file.path(failed_splicewiz_project, "Report", "index.html"))
)
matched_samples <- read.delim(file.path(matched_run, "samples.tsv"), stringsAsFactors = FALSE)
matched_html <- paste(readLines(file.path(matched_run, "Report", "index.html"), warn = FALSE), collapse = "")
matched_xml <- xml2::read_xml(file.path(matched_run, "IGV", "paired_IGV.xml"))
matched_names <- xml2::xml_attr(xml2::xml_find_all(matched_xml, ".//Track"), "name")
matched_counts <- read.delim(file.path(matched_run, "Junctions", "pool_full_bam_region.tsv"))
stopifnot(identical(matched_samples$condition, c("nt", "puro", "control_nt", "control_puro")),
          all(c("Pool nt BAM", "Pool puro BAM") %in% matched_names),
          grepl("Muligt patient-ID-match", matched_html, fixed = TRUE),
          grepl("Intet direkte patient-ID-match", matched_html, fixed = TRUE),
          nrow(matched_counts) == 2L, all(matched_counts$reads == 88))
matched_single <- run_one("17-150-A-G", "het", file.path(tmp, "matched_single"),
                          sample_ids = "single", use_matched = TRUE)
single_conditions <- read.delim(file.path(matched_single, "samples.tsv"))$condition
single_html <- paste(readLines(file.path(matched_single, "Report", "index.html"), warn = FALSE), collapse = "")
stopifnot(identical(single_conditions, c("treatment_unknown", "control_nt")),
          grepl("nt-poolen er valgt som standard", single_html, fixed = TRUE))
missing_status <- file.path(tmp, "pool_puro", "STATUS.txt")
writeLines("INCOMPLETE", missing_status)
err <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "matched"), use_matched = TRUE),
                error = identity)
stopifnot(inherits(err, "error"), grepl("incomplete", conditionMessage(err), fixed = TRUE))
writeLines(c("COMPLETE - visual reference only; not individual controls.",
             "Merge only: inputs were not subsampled or filtered by this pool builder."), missing_status)
err <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "matched"),
                        use_matched = TRUE, bank_args = c("-refs", file.path(tmp, "refs"))), error = identity)
stopifnot(inherits(err, "error"), grepl("cannot be combined", conditionMessage(err), fixed = TRUE))
models_run <- run_one("17-150-A-G", "het", file.path(tmp, "models"), enable_models = TRUE)
models_xml <- xml2::read_xml(file.path(models_run, "IGV", "paired_IGV.xml"))
model_tracks <- xml2::xml_find_all(models_xml, ".//Track")
model_names <- xml2::xml_attr(model_tracks, "name")
expected_names <- c("REFERENCE GENE NM_1.1", "Highlighted candidate junctions (J-ID)",
    "nt raw unvalidated", "nt candidate unvalidated", "Variant",
    "1 -puro + strand", "1 -puro - strand", "1 -puro coverage", "1 -puro junctions", "1 -puro BAM",
    "1 -puro raw coverage", "1 -puro raw junctions", "1 -puro raw BAM",
    "puro raw unvalidated", "2 +puro + strand", "2 +puro - strand", "2 +puro coverage",
    "2 +puro junctions", "2 +puro BAM", "2 +puro raw coverage", "2 +puro raw junctions", "2 +puro raw BAM",
    "control raw unvalidated", "Control pool (treatment unknown) + strand",
    "Control pool (treatment unknown) - strand", "Control pool (treatment unknown) coverage",
    "Control pool (treatment unknown) junctions", "Control pool (treatment unknown) BAM",
    "Control pool (treatment unknown) raw coverage", "Control pool (treatment unknown) raw junctions",
    "Control pool (treatment unknown) raw BAM")
region <- xml2::xml_find_first(models_xml, "./Regions/Region")
model_vs <- xml2::read_xml(file.path(models_run, "IGV", "paired_IGV_vswarehouse.xml"))
stopifnot(all(c("nt raw unvalidated", "nt candidate unvalidated") %in% model_names),
          identical(model_names, expected_names),
          identical(xml2::xml_attr(model_tracks[1:5], "displayMode"),
                    c("COLLAPSED", "COLLAPSED", "COLLAPSED", "SQUISHED", "EXPANDED")),
          all(xml2::xml_attr(model_tracks[c(14L, 23L)], "displayMode") == "COLLAPSED"),
          identical(unname(xml2::xml_attrs(region)[c("chromosome", "start", "end")]), c("chr17", "149", "150")),
          identical(xml2::xml_attr(xml2::xml_find_all(model_vs, ".//Track"), "name"), model_names),
          identical(xml2::xml_attr(xml2::xml_find_all(model_vs, ".//Track"), "displayMode"),
                    xml2::xml_attr(model_tracks, "displayMode")),
          identical(xml2::xml_attrs(xml2::xml_find_first(model_vs, "./Regions/Region")), xml2::xml_attrs(region)),
          length(xml2::xml_find_all(models_xml, ".//Resource[contains(@path, 'GeneModels')]")) == 4L,
          grepl("SpliceWiz-pseudoexonanalyse er ikke udført",
                paste(readLines(file.path(models_run, "Report", "index.html"), warn = FALSE), collapse = ""), fixed = TRUE),
          grepl("SpliceWiz pseudoexon analysis: not performed.",
                paste(readLines(file.path(models_run, "STATUS.txt"), warn = FALSE), collapse = ""), fixed = TRUE))
writeLines("mock regtools", fake_regtools)
bank <- file.path(tmp, "junction_bank")
dir.create(bank)
dir.create(file.path(bank, "samples"))
saveRDS(list(reference_id = "fixture", regtools_md5 = unname(tools::md5sum(fake_regtools)),
             regtools_args = c("-s", "XS", "-a", "8", "-m", "50", "-M", "500000")),
        file.path(bank, "settings.rds"))
saveRDS("SN:chr17\tLN:1000", file.path(bank, "sequence_dictionary.rds"))
for (condition in c("nt", "puro")) {
    sample_dir <- file.path(bank, "samples", paste0("control_", condition))
    dir.create(sample_dir)
    saveRDS(data.frame(sample_id = paste0("control_", condition), person_id = "control_person",
                       condition = condition, bam = "fixture", size = 1, modified = 1),
            file.path(sample_dir, "metadata.rds"))
    junction <- data.frame(chrom = "chr17", start = 150L, end = 200L, strand = "+", reads = 3L)
    saveRDS(junction, file.path(sample_dir, "chrom_00001.rds"))
    saveRDS(data.frame(chrom = "chr17", filename = "chrom_00001.rds",
                       md5 = unname(tools::md5sum(file.path(sample_dir, "chrom_00001.rds")))),
            file.path(sample_dir, "inventory.rds"))
    writeLines(paste0("control_", condition), file.path(tmp, paste0(condition, ".txt")))
}
missing_dir <- file.path(bank, "samples", "control_nt_missing")
dir.create(missing_dir)
saveRDS(data.frame(sample_id = "control_nt_missing", person_id = "other_person", condition = "nt",
                   bam = "fixture2", size = 1, modified = 1), file.path(missing_dir, "metadata.rds"))
saveRDS(data.frame(chrom = character(), filename = character(), md5 = character()),
        file.path(missing_dir, "inventory.rds"))
writeLines(c("control_nt", "control_nt_missing"), file.path(tmp, "nt.txt"))
pool_candidates <- file.path(tmp, "pool_candidates.txt")
writeLines(c("/example/G150-1-A_illumina.bam", "/example/G150-100-A_illumina.bam"), pool_candidates)
bank_common <- c("-bank", bank, "-bank-person", "patient_person", "-bank-approved", "yes")
bank_pair_args <- c(bank_common, "-bank-nt", file.path(tmp, "nt.txt"), "-bank-puro", file.path(tmp, "puro.txt"))
matched_bank <- run_one("17-150-A-G", "het", file.path(tmp, "matched_bank"), use_matched = TRUE,
                        bank_args = c(bank_pair_args, "-bank-subsample-20m", "yes", "-host-igv-pending", "yes"))
stopifnot(file.exists(file.path(matched_bank, "Report", ".index_pending")),
          file.exists(file.path(matched_bank, "Report", "bank_details.html")),
          file.exists(file.path(matched_bank, "JunctionBank", "nt", "summary.tsv")),
          file.exists(file.path(matched_bank, "JunctionBank", "puro", "summary.tsv")),
          file.exists(file.path(matched_bank, "Junctions", "pool_full_bam_region.tsv")))
pending_run <- run_one("17-150-A-G", "het", file.path(tmp, "igv_pending"),
                       bank_args = c(bank_pair_args, "-host-igv-pending", "yes"))
stopifnot(file.exists(file.path(pending_run, "Report", ".index_pending")),
          !file.exists(file.path(pending_run, "Report", "index.html")),
          file.exists(file.path(pending_run, "Report", "bank_details.html")))
bank_pair <- run_one("17-150-A-G", "het", file.path(tmp, "bank_pair"), bank_args = bank_pair_args)
bank_nt <- read.delim(file.path(bank_pair, "JunctionBank", "nt", "summary.tsv"))
bank_detail <- read.delim(file.path(bank_pair, "JunctionBank", "nt", "comparison_details.tsv"),
                          colClasses = "character")
bank_individual <- read.delim(file.path(bank_pair, "JunctionBank", "nt", "sample_summary.tsv"),
                              colClasses = "character")
bank_html <- paste(readLines(file.path(bank_pair, "Report", "index.html"), warn = FALSE), collapse = "")
bank_details_html <- paste(readLines(file.path(bank_pair, "Report", "bank_details.html"), warn = FALSE), collapse = "")
bank_body <- sub("^.*<h2>VEP: valgt transkript", "", bank_html)
stopifnot(nrow(bank_nt) == 1L, bank_nt$patient_reads == 10, bank_nt$controls_observed == 1L,
          bank_nt$controls_total == 2L,
          bank_nt$observed_median == 3, file.exists(file.path(bank_pair, "JunctionBank", "puro", "comparison.tsv")),
          all(bank_detail$patient_sample == "1"), "control_nt_missing" %in% bank_detail$control_sample,
          bank_detail$raw_difference[bank_detail$control_sample == "control_nt"] == "7",
          nrow(bank_individual) == 2L, "control_nt_missing" %in% bank_individual$control_sample,
          grepl("scroll-table", bank_html, fixed = TRUE),
          grepl("Opsummering pr. kontrolprøve", bank_details_html, fixed = TRUE),
          file.exists(file.path(bank_pair, "Logs", "approved_bank_controls_nt.txt")),
          grepl("Individuel junction-referencebank", bank_html, fixed = TRUE),
          grepl("control_nt_missing", bank_details_html, fixed = TRUE),
          !grepl("Bank Ctl 1", bank_details_html, fixed = TRUE),
          !grepl("control_person", bank_details_html, fixed = TRUE),
          grepl('href="bank_details.html"', bank_body, fixed = TRUE),
          grepl("ikke et biologisk nul", bank_html, fixed = TRUE))
subsample_run <- run_one("17-150-A-G", "het", file.path(tmp, "bank_subsample"),
                         bank_args = c(bank_pair_args, "-bank-subsample-20m", "yes"))
subsample_summary <- read.delim(file.path(subsample_run, "JunctionBank", "nt", "summary.tsv"))
subsample_html <- paste(readLines(file.path(subsample_run, "Report", "index.html"), warn = FALSE), collapse = "")
stopifnot(subsample_summary$patient_reads == 7,
          file.exists(file.path(subsample_run, "JunctionBank", "nt_patient_input", "1_nt.bank_preprocessing.tsv")),
          file.exists(file.path(subsample_run, "JunctionBank", "samtools_version.txt")),
          grepl("nedprøvet mod ca. 20 mio.", subsample_html, fixed = TRUE),
          read.delim(file.path(subsample_run, "Junctions", "junction_counts.tsv"))[["1_nt"]][1L] == 10)
for (entry in list(c("1-A", "nt"), c("1-B", "puro"))) {
    d <- file.path(bank, "samples", entry[1L])
    dir.create(d)
    saveRDS(data.frame(sample_id = entry[1L], person_id = "person_1", condition = entry[2L],
                       bam = "fixture", size = 1, modified = 1), file.path(d, "metadata.rds"))
    saveRDS(data.frame(chrom = character(), filename = character(), md5 = character()), file.path(d, "inventory.rds"))
}
auto_run <- run_one("17-150-A-G", "het", file.path(tmp, "bank_auto"),
                    bank_args = c("-bank", bank, "-bank-approved", "yes", "-bank-auto-controls", "yes",
                                  "-pool-candidate-list", pool_candidates))
excluded <- read.delim(file.path(auto_run, "Logs", "excluded_bank_controls.tsv"))
auto_nt <- read.delim(file.path(auto_run, "JunctionBank", "nt", "controls_used.tsv"))
auto_puro <- read.delim(file.path(auto_run, "JunctionBank", "puro", "controls_used.tsv"))
auto_html <- paste(readLines(file.path(auto_run, "Report", "index.html"), warn = FALSE), collapse = "")
inventory <- read.delim(file.path(auto_run, "JunctionBank", "bank_inventory.tsv"))
stopifnot(setequal(excluded$sample_id, c("1-A", "1-B")),
          setequal(auto_nt$sample_id, c("control_nt", "control_nt_missing")),
          identical(auto_puro$sample_id, "control_puro"),
          nrow(inventory) == 5L, inventory$total_junctions[inventory$sample_id == "control_nt"] == 1,
          inventory$total_junction_reads[inventory$sample_id == "control_nt"] == 3,
          grepl("Samme person under et andet ID", auto_html, fixed = TRUE),
          grepl("Patient-ID er fundet i kandidatlisten", auto_html, fixed = TRUE),
          file.exists(file.path(auto_run, "Logs", "pool_candidate_inputs.txt")),
          any(grepl("Patient person ID: unverified", readLines(file.path(auto_run, "JunctionBank", "nt", "STATUS.txt")), fixed = TRUE)))
empty_auto <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "bank_bad"),
    sample_ids = "control_nt,1-A",
    bank_args = c("-bank", bank, "-bank-approved", "yes", "-bank-auto-controls", "yes")), error = identity)
stopifnot(inherits(empty_auto, "error"), grepl("No independent bank controls", conditionMessage(empty_auto), fixed = TRUE))
for (id in c("control_nt", "control_nt_missing", "control_puro")) {
    bam <- file.path(tmp, "control_bams", paste0(id, ".bam"))
    file.create(bam)
    file.create(paste0(bam, ".bai"))
    metadata_file <- file.path(bank, "samples", id, "metadata.rds")
    metadata <- readRDS(metadata_file)
    metadata$bam <- bam
    metadata$size <- file.info(bam)$size
    metadata$modified <- as.numeric(file.info(bam)$mtime)
    saveRDS(metadata, metadata_file)
}
intron_run <- run_one("17-150-A-G", "het", file.path(tmp, "bank_intron"),
                      bank_args = c(bank_pair_args, "-intron-root", file.path(tmp, "control_bams")))
intron_summary <- read.delim(file.path(intron_run, "IntronExploratory", "summary.tsv"))
intron_html <- paste(readLines(file.path(intron_run, "Report", "index.html"), warn = FALSE), collapse = "")
intron_body <- sub("^.*<h2>VEP: valgt transkript", "", intron_html)
stopifnot(nrow(intron_summary) == 2L, all(intron_summary$patient_ratio == 1),
          grepl("Eksplorativ introndækning", intron_html, fixed = TRUE),
          grepl("control_nt_missing", intron_body, fixed = TRUE),
          file.exists(file.path(intron_run, "IntronExploratory", "sample_depth.tsv")))
bank_single_args <- c(bank_common, "-bank-condition", "nt", "-bank-nt", file.path(tmp, "nt.txt"))
bank_single <- run_one("17-150-A-G", "het", file.path(tmp, "bank_single"),
                       sample_ids = "single", bank_args = bank_single_args)
stopifnot(read.delim(file.path(bank_single, "samples.tsv"))$condition[1L] == "nt",
          file.exists(file.path(bank_single, "JunctionBank", "nt", "comparison.tsv")))
empty_list <- file.path(tmp, "empty_controls.txt")
writeLines("control_nt_missing", empty_list)
bank_empty_args <- c(bank_common, "-bank-condition", "nt", "-bank-nt", empty_list)
bank_empty <- run_one("17-150-A-G", "het", file.path(tmp, "bank_empty"),
                      sample_ids = "1", nt_junction_reads = 0L, bank_args = bank_empty_args)
stopifnot(nrow(read.delim(file.path(bank_empty, "JunctionBank", "nt", "summary.tsv"))) == 0L)
stopifnot(nrow(read.delim(file.path(bank_empty, "JunctionBank", "nt", "sample_summary.tsv"))) == 1L)
bad_args <- bank_pair_args
bad_args[which(bad_args == "patient_person")] <- "control_person"
failure <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "bank_bad"), bank_args = bad_args),
                    error = identity)
stopifnot(inherits(failure, "error"), grepl("own control", conditionMessage(failure), fixed = TRUE))
missing_approval <- bank_pair_args[bank_pair_args != "yes"]
failure <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "bank_bad"), bank_args = missing_approval),
                    error = identity)
stopifnot(inherits(failure, "error"))
wrong_condition <- bank_pair_args
wrong_condition[which(wrong_condition == file.path(tmp, "puro.txt"))] <- file.path(tmp, "nt.txt")
failure <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "bank_bad"), bank_args = wrong_condition),
                    error = identity)
stopifnot(inherits(failure, "error"), grepl("condition does not match", conditionMessage(failure), fixed = TRUE))
writeLines("changed regtools", fake_regtools)
failure <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "bank_bad"), bank_args = bank_pair_args),
                    error = identity)
stopifnot(inherits(failure, "error"), grepl("do not match the bank", conditionMessage(failure), fixed = TRUE))
writeLines("mock regtools", fake_regtools)
reserved_project <- file.path(tmp, "1_GENE_unique")
dir.create(reserved_project)
dir.create(file.path(reserved_project, "tmp"))
reserved_result <- run_one("17-150-A-G", "het", reserved_project, reserved = TRUE)
stopifnot(file.exists(file.path(reserved_result, "STATUS.txt")),
          file.exists(file.path(reserved_result, "IGV", "paired_IGV.xml")),
          file.exists(file.path(reserved_result, "IGV", "paired_IGV_vswarehouse.xml")),
          dir.exists(file.path(reserved_result, "tmp")),
          !dir.exists(file.path(reserved_result, "GENE_1_nt_2_puro")))
space_output <- file.path(tmp, "output with spaces")
dir.create(space_output)
space_error <- tryCatch(run_one("17-150-A-G", "het", space_output), error = identity)
space_project <- file.path(space_output, "GENE_1_nt_2_puro")
stopifnot(inherits(space_error, "error"),
          grepl("project path without whitespace", conditionMessage(space_error), fixed = TRUE),
          grepl("INCOMPLETE", readLines(file.path(space_project, "STATUS.txt")), fixed = TRUE),
          !dir.exists(file.path(space_project, "BAM")))
ab <- run_one("17-150-A-G", "het", file.path(tmp, "ab"), sample_ids = "SYNTH-1234-B,SYNTH-1234-A")
ab_samples <- read.delim(file.path(ab, "samples.tsv"), stringsAsFactors = FALSE)
stopifnot(identical(ab_samples$label[1:2], c("SYNTH-1234-B_nt", "SYNTH-1234-A_puro")),
          identical(basename(ab_samples$input_bam[1:2]),
                    c("SYNTH-1234-B_illumina.bam", "SYNTH-1234-A_illumina.bam")),
          identical(ab_samples$condition[1:2], c("nt", "puro")))
prefixed <- run_one("17-150-A-G", "het", file.path(tmp, "prefixed"), sample_ids = "pair-B,pair-A")
prefixed_samples <- read.delim(file.path(prefixed, "samples.tsv"), stringsAsFactors = FALSE)
stopifnot(identical(basename(prefixed_samples$input_bam[1:2]),
                    c("G150-pair-B-PTEN_illumina.bam", "G150-pair-A-PTEN_illumina.bam")),
          identical(prefixed_samples$condition[1:2], c("nt", "puro")))
single <- run_one("17-150-A-G", "het", file.path(tmp, "single"), sample_ids = "single")
single_samples <- read.delim(file.path(single, "samples.tsv"), stringsAsFactors = FALSE)
single_report <- paste(readLines(file.path(single, "Report", "index.html"), warn = FALSE), collapse = "")
single_status <- paste(readLines(file.path(single, "STATUS.txt")), collapse = "")
single_xml <- xml2::read_xml(file.path(single, "IGV", "paired_IGV.xml"))
stopifnot(file.exists(file.path(single, "IGV", "paired_IGV_vswarehouse.xml")))
single_names <- xml2::xml_attr(xml2::xml_find_all(single_xml, ".//Track"), "name")
stopifnot(identical(single_samples$condition, c("treatment_unknown", "control_unspecified")),
          basename(single_samples$input_bam[1]) == "G150-single_illumina.bam",
          grepl("Enkelt patientprøve med ukendt behandling", single_report, fixed = TRUE),
          grepl("no nt/puro comparison", single_status, fixed = TRUE),
          "single (treatment unknown) BAM" %in% single_names,
          !any(grepl("[+-]puro", single_names)))
single_options <- xml2::xml_find_all(single_xml, ".//Track[@clazz='org.broad.igv.sam.AlignmentTrack']/RenderOptions")
stopifnot(length(single_options) == 4L, all(xml2::xml_attr(single_options, "minJunctionCoverage") == "3"),
          grepl("single_treatment_unknown", readLines(file.path(single, "IGV", "junction_threshold.txt")), fixed = TRUE))
project <- run_one("17-150-A-G", "het", file.path(tmp, "out"))
exon_project <- run_one("17-150-A-G", "het", file.path(tmp, "exon"), exon_script = file.path(base, "scripts", "clinical_core.R"))
stopifnot(file.exists(file.path(exon_project, "Report", "exon_bins.svg")),
          file.exists(file.path(exon_project, "Report", "junction_arcs.svg")),
          nrow(read.delim(file.path(exon_project, "Coverage", "exon_bins.tsv"))) == 2L,
          identical(colnames(readRDS(file.path(exon_project, "Coverage", "exon_bins.rds"))$counts),
                    c("1_nt", "2_puro", "control_1")),
          identical(read.delim(file.path(exon_project, "Coverage", "exon_inputs.tsv"))$sample,
                    c("1_nt", "2_puro", "control_1")),
          identical(read.delim(file.path(exon_project, "Coverage", "exon_plot_inputs.tsv"))$sample,
                    c("Patient nt", "Patient puro", "Ctl 1")),
          grepl("plotDEXSeq", paste(readLines(file.path(exon_project, "Report", "index.html")), collapse = ""), fixed = TRUE),
          grepl("mock DEXSeq", readLines(file.path(exon_project, "Report", "exon_bins.svg")), fixed = TRUE))
dynamic <- run_one("17-150-A-G", "het", file.path(tmp, "igv_dynamic"), nt_junction_reads = 1500L)
dynamic_xml <- xml2::read_xml(file.path(dynamic, "IGV", "paired_IGV.xml"))
dynamic_options <- xml2::xml_find_all(dynamic_xml, ".//Track[@clazz='org.broad.igv.sam.AlignmentTrack']/RenderOptions")
stopifnot(length(dynamic_options) == 6L, all(xml2::xml_attr(dynamic_options, "minJunctionCoverage") == "15"))
empty <- run_one("17-150-A-G", "het", file.path(tmp, "igv_empty"), nt_junction_reads = 0L)
empty_xml <- xml2::read_xml(file.path(empty, "IGV", "paired_IGV.xml"))
empty_options <- xml2::xml_find_all(empty_xml, ".//Track[@clazz='org.broad.igv.sam.AlignmentTrack']/RenderOptions")
stopifnot(length(empty_options) == 6L, all(is.na(xml2::xml_attr(empty_options, "minJunctionCoverage"))),
          grepl("IGV default", readLines(file.path(empty, "IGV", "junction_threshold.txt")), fixed = TRUE))
igv_failed <- run_one("17-150-A-G", "het", file.path(tmp, "igv_failed"), fail_igv = TRUE)
stopifnot(grepl("IGV snapshot: failed simulated IGV failure",
                paste(readLines(file.path(igv_failed, "STATUS.txt")), collapse = ""), fixed = TRUE),
          grepl("simulated IGV failure",
                paste(readLines(file.path(igv_failed, "Report", "index.html"), warn = FALSE), collapse = ""), fixed = TRUE))
vcf_file <- file.path(tmp, "input.vcf")
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
             "chr17\t150\t.\tA\tG\t.\t.\t."), vcf_file)
vcf_project <- run_one(vcf_file, "het", file.path(tmp, "vcf_input"))
stopifnot(grepl("chr17-150-A-G", paste(readLines(file.path(vcf_project, "variant_input.txt")), collapse = ""), fixed = TRUE),
          file.exists(file.path(vcf_project, "Report", "index.html")))
online_project <- run_one("17-150-A-G", "het", file.path(tmp, "online_vep_run"),
                          enable_online_vep = TRUE)
online_report <- paste(readLines(file.path(online_project, "Report", "index.html"),
                                 warn = FALSE), collapse = "")
stopifnot(!file.exists(file.path(online_project, "GENE.ann.vep.vcf")),
          grepl("VEP online: valgt transkript", online_report, fixed = TRUE),
          grepl("local VEP skipped",
                paste(readLines(file.path(online_project, "STATUS.txt")), collapse = ""), fixed = TRUE))
stopifnot(grepl("counts_available_exploratory", paste(readLines(file.path(project, "ASE", "allele_counts.tsv")), collapse = "")),
          file.exists(file.path(project, "Report", "index.html")),
          file.exists(file.path(project, "Report", "sashimi.pdf")))
junctions <- read.delim(file.path(project, "Junctions", "junction_counts.tsv"), check.names = FALSE)
report <- paste(readLines(file.path(project, "Report", "index.html"), warn = FALSE), collapse = "")
report_body <- sub("^.*<h2>VEP: valgt transkript", "", report)
stopifnot(junctions$left_boundary_exon == "exon 1 (exact)",
          junctions$right_boundary_exon == "exon 2 (exact)",
          junctions$junction_id == "J1", junctions$variant_distance_bp == 1,
          junctions$near_variant,
          junctions[["1_nt_per_million_mapped"]] == 10,
          junctions[["2_puro_per_million_mapped"]] == 5,
          file.exists(file.path(project, "Report", "junction_normalized.svg")),
          file.exists(file.path(project, "Report", "junction_heatmaps.svg")),
          file.exists(file.path(project, "Report", "splice_site_evidence.tsv")),
          grepl("<h1>KGA Splice: GENE – 1, 2</h1>", report, fixed = TRUE),
          grepl("Patient nt PM", report_body, fixed = TRUE),
          grepl("Patient puro Raw", report_body, fixed = TRUE),
          grepl("Ctl 1 PM", report_body, fixed = TRUE),
          !grepl("1_nt", report_body, fixed = TRUE),
          !grepl("2_puro", report_body, fixed = TRUE),
          identical(read.delim(file.path(project, "Logs", "sashimi_density.tsv"), header = FALSE)[[3L]],
                    c("1_nt", "2_puro", "control_1")),
          identical(read.delim(file.path(project, "Logs", "sashimi_density_report.tsv"), header = FALSE)[[3L]],
                    c("Patient_nt", "Patient_puro", "Ctl_1")),
          !file.exists(file.path(project, "Report", "exon_bins.svg")),
          length(readLines(file.path(project, "Junctions", "junction_ids.bed"))) == 0L,
          grepl("exon 1 (exact)", report, fixed = TRUE),
          grepl("exon 2 (exact)", report, fixed = TRUE),
          grepl('<tr class="near-variant">', report, fixed = TRUE))
xml <- xml2::read_xml(file.path(project, "IGV", "paired_IGV.xml"))
tracks <- xml2::xml_find_all(xml, ".//Track")
names <- xml2::xml_attr(tracks, "name")
stopifnot("Highlighted candidate junctions (J-ID)" %in% names,
          grepl("junction_ids.bed", xml2::xml_attr(
              tracks[names == "Highlighted candidate junctions (J-ID)"], "id"), fixed = TRUE))
candidate_project <- run_one("17-150-A-G", "het", file.path(tmp, "igv_candidates"),
                             nt_junction_reads = 20L, control_junction_reads = 0L)
candidate_bed <- read.delim(file.path(candidate_project, "Junctions", "junction_ids.bed"),
                            header = FALSE, stringsAsFactors = FALSE)
candidate_samples <- read.delim(file.path(candidate_project, "samples.tsv"),
                                stringsAsFactors = FALSE)
candidate_counts <- read.delim(file.path(candidate_project, "Junctions", "junction_counts.tsv"),
                               stringsAsFactors = FALSE, check.names = FALSE)
report_functions <- new.env(parent = baseenv())
source(file.path(base, "scripts", "report_core.R"), local = report_functions)
candidate_ids <- unique(report_functions$candidate_junctions(
    candidate_counts, candidate_samples, "+"
)$junction_id)
candidate_xml <- xml2::read_xml(file.path(candidate_project, "IGV", "paired_IGV.xml"))
candidate_track <- xml2::xml_find_first(
    candidate_xml,
    ".//Track[@name='Highlighted candidate junctions (J-ID)']"
)
stopifnot(nrow(candidate_bed) == 1L, candidate_bed[[4L]] == "J1",
          identical(candidate_bed[[4L]], candidate_ids),
          xml2::xml_attr(candidate_track, "color") == "181,44,44")
alignments <- tracks[xml2::xml_attr(tracks, "clazz") == "org.broad.igv.sam.AlignmentTrack"]
stopifnot(length(alignments) == 6L, all(xml2::xml_attr(alignments, "visible") == "false"),
          all(xml2::xml_attr(xml2::xml_find_all(alignments, "./RenderOptions"), "minJunctionCoverage") == "3"))
warehouse_xml <- xml2::read_xml(file.path(project, "IGV", "paired_IGV_vswarehouse.xml"))
warehouse_options <- xml2::xml_find_all(warehouse_xml, ".//Track[@clazz='org.broad.igv.sam.AlignmentTrack']/RenderOptions")
stopifnot(length(warehouse_options) == 6L,
          all(xml2::xml_attr(warehouse_options, "minJunctionCoverage") == "3"),
          grepl("3 reads", readLines(file.path(project, "IGV", "junction_threshold.txt")), fixed = TRUE),
          grepl("1_nt", readLines(file.path(project, "IGV", "junction_threshold.txt")), fixed = TRUE))
other_tracks <- tracks[xml2::xml_attr(tracks, "clazz") %in%
    c("org.broad.igv.sam.CoverageTrack", "org.broad.igv.sam.SpliceJunctionTrack")]
stopifnot(length(other_tracks) == 12L, all(is.na(xml2::xml_attr(other_tracks, "visible"))))
stopifnot("1 -puro BAM" %in% names, "2 +puro BAM" %in% names,
          "1 -puro + strand" %in% names, "1 -puro - strand" %in% names,
          all(c("1 -puro raw BAM", "2 +puro raw BAM", "Control pool (treatment unknown) raw BAM") %in% names),
          xml2::xml_attr(tracks[names == "Variant"], "color") == "255,0,0",
          xml2::xml_attr(tracks[names == "1 -puro BAM"], "color") != xml2::xml_attr(tracks[names == "2 +puro BAM"], "color"),
          xml2::xml_attr(tracks[names == "1 -puro BAM"], "color") != xml2::xml_attr(tracks[names == "Control pool (treatment unknown) BAM"], "color"))
resources <- normalizePath(xml2::xml_attr(xml2::xml_find_all(xml, ".//Resource"), "path"), winslash = "/", mustWork = TRUE)
expected_bams <- normalizePath(c(file.path(tmp, "bam", c("1.bam", "2.bam")), file.path(tmp, "refs", "pool.bam")),
                               winslash = "/", mustWork = TRUE)
stopifnot(all(expected_bams %in% resources))
indel <- run_one("17-150-AC-A", "het", file.path(tmp, "indel"))
stopifnot(grepl("indel_not_supported", paste(readLines(file.path(indel, "ASE", "allele_counts.tsv")), collapse = "")))
sai <- run_one("17-150-AC-A", "het", file.path(tmp, "sai"), enable_sai = TRUE)
stopifnot(grepl("RefSeqTx-NM_1.1", paste(readLines(file.path(sai, "Report", "index.html")), collapse = ""), fixed = TRUE),
          grepl("score-low", paste(readLines(file.path(sai, "Report", "index.html")), collapse = ""), fixed = TRUE))
stopifnot(grepl("prediction_available_exploratory", paste(readLines(file.path(sai, "STATUS.txt")), collapse = ""), fixed = TRUE),
          grepl("partial_exon_deletion", paste(readLines(file.path(sai, "Report", "index.html")), collapse = ""), fixed = TRUE),
          file.exists(file.path(sai, "SAI10k", "predictions.json")))
sai_missing <- run_one("17-150-A-G", "het", file.path(tmp, "sai_missing"), enable_sai = TRUE, missing_sai = TRUE)
stopifnot(grepl("spliceai_annotation_unavailable", paste(readLines(file.path(sai_missing, "STATUS.txt")), collapse = ""), fixed = TRUE))
err_sai <- tryCatch(run_one("17-150-AC-A", "het", file.path(tmp, "sai_failed"), enable_sai = TRUE, fail_sai = TRUE), error = identity)
stopifnot(inherits(err_sai, "error"), grepl("simulated SAI predictor failure", conditionMessage(err_sai), fixed = TRUE),
          startsWith(readLines(file.path(tmp, "sai_failed", "GENE_1_nt_2_puro", "STATUS.txt"))[1L], "INCOMPLETE"))
error <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "failed"), TRUE), error = identity)
failed_status <- file.path(tmp, "failed", "GENE_1_nt_2_puro", "STATUS.txt")
stopifnot(inherits(error, "error"), grepl("Simulated coverage failure", conditionMessage(error), fixed = TRUE),
          grepl("INCOMPLETE", readLines(failed_status)[1L], fixed = TRUE))
error <- tryCatch(run_one("17-150-A-G", "het", file.path(tmp, "failed_plot"), fail_sashimi = TRUE), error = identity)
failed_status <- file.path(tmp, "failed_plot", "GENE_1_nt_2_puro", "STATUS.txt")
stopifnot(inherits(error, "error"), grepl("Simulated sashimipy failure", conditionMessage(error), fixed = TRUE),
          grepl("INCOMPLETE", readLines(failed_status)[1L], fixed = TRUE))
cat("Mocked report pipeline tests passed\n")
