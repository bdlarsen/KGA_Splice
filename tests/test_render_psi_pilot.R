#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(root, "scripts", "render_psi_pilot.R"))
scratch <- tempfile("psi_report_test_")
dir.create(scratch)
on.exit(unlink(scratch, recursive = TRUE))
fraser <- file.path(scratch, "fraser")
rmats <- file.path(scratch, "rmats")
dir.create(fraser)
dir.create(rmats)
dir.create(file.path(rmats, "results"))
for (directory in c(fraser, rmats)) writeLines("COMPLETE - synthetic", file.path(directory, "STATUS.txt"))
writeLines(c("nt", "puro", "control_nt", "control_puro"), file.path(rmats, "sample_order.txt"))
variant_vcf <- file.path(scratch, "variant.vcf")
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
             "chr1\t100\t.\tAC\tA\t.\t.\t."), variant_vcf)
variant <- read_variant(variant_vcf)
stopifnot(variant$start == 100, variant$end == 101)
gene_gtf <- file.path(scratch, "gene.gtf")
writeLines('chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id "TEST"; transcript_id "T";', gene_gtf)
fixture <- data.frame(sample = c("patient_nt", "patient_puro", "pool_nt", "pool_puro"),
    chrom = "chr1", start_1based = 101, end_1based = 200, strand = "+",
    numerator = c(4, 0, 8, 0), denominator = c(20, 0, 20, 0), psi = c(.2, NA, .4, NA))
opposite <- fixture
opposite$strand <- "-"
fixture <- rbind(fixture, opposite)
for (metric in c("psi5", "psi3"))
    write.table(fixture, file.path(fraser, paste0(metric, ".tsv")), sep = "\t",
                row.names = FALSE, quote = FALSE, na = "NA")
header <- paste(c("ID", "chr", "strand", "exonStart_0base", "exonEnd",
    "upstreamES", "upstreamEE", "downstreamES", "downstreamEE", "ID",
    "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IncFormLen", "SkipFormLen", "IncLevel1"), collapse = "\t")
for (event in c("SE", "A5SS", "A3SS", "MXE", "RI")) {
    path <- file.path(rmats, "results", paste0(event, ".MATS.JC.txt"))
    lines <- header
    if (event == "SE") lines <- c(lines,
        paste(c("0", "chr1", "+", "100", "200", "0", "50", "300", "350", "0", "16,0,8,0", "4,0,12,0",
                "200", "100", "0.667,NA,0.25,NA"), collapse = "\t"))
    writeLines(lines, path)
}
out <- file.path(scratch, "out")
render_psi_pilot(fraser, rmats, variant_vcf, gene_gtf, "T", out)
stopifnot(all(file.exists(file.path(out, c("index.html", "psi5.svg", "psi3.svg", "rmats.svg",
    "psi5_filtered.tsv", "psi3_filtered.tsv", "rmats_filtered.tsv",
    "gene_overview.svg", "transcript_exons.tsv", "psi5-001.svg")))))
f <- read.delim(file.path(out, "psi5_filtered.tsv"))
r <- read.delim(file.path(out, "rmats_filtered.tsv"))
stopifnot(nrow(f) == 1L, f$condition == "nt", abs(f$delta_psi + .2) < 1e-10,
          f$strand == "+",
          f$variant_relation == "within junction span", f$boundary_distance_bp == 0,
          nrow(r) == 1L, r$condition == "nt", abs(r$patient_psi - 2/3) < 1e-10,
          r$variant_relation == "overlaps reported interval", r$boundary_distance_bp == 0,
          r$inclusion_length == 200,
          grepl("exonStart_0base: E1 \\(exact\\)", r$reference_exon_mapping))
stopifnot(identical(exon_interval_label(101, 200, data.frame(start=101, end=200, label="E1")), "E1 (exact)"),
          grepl("overlap only", exon_interval_label(150, 210, data.frame(start=101, end=200, label="E1")), fixed=TRUE))
minus_gtf <- file.path(scratch, "minus.gtf")
writeLines(c('chr1\ttest\texon\t101\t200\t.\t-\t.\tgene_id "TEST"; transcript_id "M"; exon_number "2";',
             'chr1\ttest\texon\t301\t400\t.\t-\t.\tgene_id "TEST"; transcript_id "M"; exon_number "1";'), minus_gtf)
minus_exons <- read_transcript_exons(minus_gtf, "M", list(chrom="chr1", strand="-"))
stopifnot(identical(minus_exons$label, c("E1", "E2")), identical(minus_exons$start, c(301, 101)),
          grepl("E2", variant_exon_description(variant, minus_exons), fixed=TRUE))
structure <- feature_structure(data.frame(coordinates="junction_1based=201-300"), "psi5", minus_exons)
stopifnot(grepl("left junction boundary: E2", structure$detail, fixed=TRUE),
          grepl("right boundary: E1", structure$detail, fixed=TRUE))
evidence <- data.frame(source = c("standard_SpliceAI", "transcript_SAI10k_input", "standard_SpliceAI"),
    event = c("DG", "DL", "AG"), delta_score = c(.5, .49, .3),
    site_position_1based = c(301, 301, 250))
sites <- prediction_sites(evidence, minus_exons, "-")
stopifnot(identical(sites$eligible, c(TRUE, FALSE, TRUE)),
          sites$site_class[1L] == "annotated selected-transcript site",
          sites$site_class[3L] == "unannotated site candidate",
          grepl("DG", prediction_match(structure, sites, "-"), fixed = TRUE),
          !grepl(" DL ", prediction_match(structure, sites, "-"), fixed = TRUE))
far <- sites; far$position <- far$position + 1000
stopifnot(prediction_match(structure, far, "-") == "No eligible prediction within 100 bp")
ev_path <- file.path(scratch, "evidence.tsv")
write.table(data.frame(source = "standard_SpliceAI", event = "AG", delta_score = .3,
                       site_position_1based = 101), ev_path, row.names = FALSE,
            sep = "\t", quote = FALSE)
guided_out <- file.path(scratch, "guided")
render_psi_pilot(fraser, rmats, variant_vcf, gene_gtf, "T", guided_out, ev_path)
guided <- read.delim(file.path(guided_out, "rmats_filtered.tsv"))
stopifnot(grepl("standard_SpliceAI AG", guided$prediction_match, fixed = TRUE))
guided_html <- paste(readLines(file.path(guided_out, "index.html")), collapse = "\n")
stopifnot(grepl("Prædiktionsprioriterede sammenligninger", guided_html, fixed = TRUE),
          grepl("<details><summary>Øvrige filtrerede", guided_html, fixed = TRUE))
for (type in c("SE", "A5SS", "A3SS", "MXE", "RI")) {
    all_names <- c("upstreamES", "exonStart_0base", "downstreamES",
                   "longExonStart_0base", "flankingES", "shortES",
                   "1stExonStart_0base", "2ndExonStart_0base", "riExonStart_0base")
    all_intervals <- matrix(seq_len(length(all_names) * 2), ncol=2,
                            dimnames=list(all_names, NULL))
    stopifnot(length(event_patterns(paste(type, "#0"), all_intervals)) == 2L)
}
html <- paste(readLines(file.path(out, "index.html"), warn = FALSE), collapse = "\n")
stopifnot(grepl("ikke klinisk valideret", html, fixed = TRUE),
          grepl("ikke individuelle kontroller", html, fixed = TRUE),
          grepl("Nærhed beviser ikke", html, fixed = TRUE),
          startsWith(readLines(file.path(out, "STATUS.txt"), warn = FALSE), "COMPLETE"))
stopifnot(variant_location("chr1", c(201, 300), matrix(c(201, 300), nrow = 1), variant)[["relation"]] == "near reported boundary",
          variant_location("chr1", c(202, 300), matrix(c(202, 300), nrow = 1), variant)[["relation"]] == "outside reported intervals",
          variant_location("chr2", c(201, 300), matrix(c(201, 300), nrow = 1), variant)[["relation"]] == "different chromosome")
f_input <- read_fraser(fraser, "psi5")
f_input <- f_input[f_input$strand == "+", , drop = FALSE]
low <- f_input; low$denominator[1L] <- 19
stopifnot(nrow(select_comparisons(low, "FRASER", variant)) == 0L)
small <- f_input; small$psi[3L] <- .399
stopifnot(nrow(select_comparisons(small, "FRASER", variant)) == 0L)
dup <- rbind(f_input, f_input[1L, ])
if (!inherits(tryCatch(select_comparisons(dup, "FRASER", variant), error = identity), "error"))
    stop("Duplicate sample feature accepted")
if (!inherits(tryCatch(render_psi_pilot(fraser, rmats, variant_vcf, gene_gtf, "T", out), error = identity), "error"))
    stop("Existing output must not be overwritten")
empty_fixture <- fixture
empty_fixture$numerator[empty_fixture$sample == "pool_nt"] <- 4
empty_fixture$psi[empty_fixture$sample == "pool_nt"] <- .2
for (metric in c("psi5", "psi3"))
    write.table(empty_fixture, file.path(fraser, paste0(metric, ".tsv")), sep = "\t",
                row.names = FALSE, quote = FALSE, na = "NA")
empty_out <- file.path(scratch, "empty")
render_psi_pilot(fraser, rmats, variant_vcf, gene_gtf, "T", empty_out)
stopifnot(nrow(read.delim(file.path(empty_out, "psi5_filtered.tsv"))) == 0L,
          !file.exists(file.path(empty_out, "psi5.svg")),
          grepl("<details open><summary>Øvrige filtrerede",
                paste(readLines(file.path(empty_out, "index.html")), collapse = "\n"), fixed = TRUE),
          grepl("Ingen sammenligninger", paste(readLines(file.path(empty_out, "index.html")),
                                                 collapse = "\n"), fixed = TRUE))
script_dir <- file.path(root, "scripts")
source(file.path(script_dir, "psi_summary.R"))
window_exons <- data.frame(start = c(10, 30, 50, 70, 90), end = c(19, 39, 59, 79, 99),
                           label = paste0("E", 1:5))
stopifnot(identical(select_exon_window(window_exons, list(start = 60, end = 60))$indices, c(3L, 2L, 4L, 5L)),
          identical(select_exon_window(window_exons, list(start = 50, end = 50))$bounds, c(10, 99)),
          identical(select_exon_window(window_exons, list(start = 1, end = 1))$bounds, c(1, 39)),
          identical(select_exon_window(window_exons[5:1, ], list(start = 60, end = 60))$bounds, c(30, 99)))
local_match <- prediction_matches(structure, sites, "-", c(290, 310))
stopifnot(nrow(local_match) == 1L, local_match$boundary == 301, local_match$score == .5,
          nrow(prediction_matches(structure, sites, "-", c(1, 100))) == 0L)
project <- file.path(scratch, "summary_project")
dir.create(project)
dir.create(file.path(project, "Report"))
psi_root <- file.path(project, "PSI")
dir.create(psi_root)
stopifnot(file.copy(fraser, psi_root, recursive = TRUE),
          file.copy(rmats, psi_root, recursive = TRUE),
          file.copy(ev_path, file.path(project, "Report", "splice_site_evidence.tsv")))
summary_evidence <- file.path(project, "Report", "splice_site_evidence.tsv")
write.table(data.frame(source = "standard_SpliceAI", event = "DG", delta_score = .3,
                       site_position_1based = 100), summary_evidence, row.names = FALSE,
            sep = "\t", quote = FALSE)
zero_fixture <- fixture
zero_fixture$numerator[zero_fixture$sample == "pool_nt"] <- 0
zero_fixture$psi[zero_fixture$sample == "pool_nt"] <- 0
for (metric in c("psi5", "psi3"))
    write.table(zero_fixture, file.path(psi_root, "fraser", paste0(metric, ".tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
writeLines(c("read outcome totals across all BAMs", "USED: 10", "CLIPPED: 5", "total: 20"),
           file.path(psi_root, "rmats", "rmats.log"))
render_psi_pilot(file.path(psi_root, "fraser"), file.path(psi_root, "rmats"),
                 variant_vcf, gene_gtf, "T", file.path(psi_root, "rapport"), summary_evidence)
summary <- read_psi_summary(psi_root, variant_vcf, gene_gtf, "T", file.path(project, "Report"))
stopifnot(nrow(summary$top) == 3L, file.exists(summary$figure),
          identical(unname(summary$outcomes), c(10, 5, 20)),
          any(is.na(summary$top$`PSI ratio patient/pool`)),
          all(diff(summary$top$`Højeste DS`) <= 0),
          summary$top$Metode[1L] == "rMATS JC",
          summary$counts$`Filtrerede sammenligninger`[1L] == 1L)
write.table(data.frame(source = character(), event = character(), delta_score = numeric(),
                       site_position_1based = numeric()),
            file.path(project, "Report", "splice_site_evidence.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
writeLines(c("read outcome totals across all BAMs", "USED: 10", "total: 20"),
           file.path(psi_root, "rmats", "rmats.log"))
no_match <- read_psi_summary(psi_root, variant_vcf, gene_gtf, "T", file.path(project, "Report"))
stopifnot(nrow(no_match$top) == 0L, is.null(no_match$figure), is.null(no_match$outcomes))
fixture$psi[2L] <- 1
write.table(fixture, file.path(fraser, "psi5.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
if (!inherits(tryCatch(read_fraser(fraser, "psi5"), error = identity), "error"))
    stop("Zero denominator must not be reported as PSI 1")
cat("PSI pilot report tests passed\n")
