#!/usr/bin/env Rscript

stop_demo <- function(...) stop(..., call. = FALSE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || args[1L] != "--output")
    stop_demo("Usage: Rscript generate_synthetic_demo.R --output NEW_DIRECTORY")

output <- normalizePath(args[2L], mustWork = FALSE, winslash = "/")
parent <- dirname(output)
if (!dir.exists(parent)) stop_demo("Output parent does not exist: ", parent)
if (nzchar(Sys.readlink(output)))
    stop_demo("Output must not be a symlink: ", output)
if (file.exists(output)) {
    if (!dir.exists(output) || length(list.files(output, all.files = TRUE, no.. = TRUE)))
        stop_demo("Output must be absent or an existing empty directory: ", output)
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
source(file.path(script_dir, "clinical_core.R"))
source(file.path(script_dir, "report_core.R"))
source(file.path(script_dir, "psi_summary.R"))

if (!requireNamespace("xml2", quietly = TRUE))
    stop_demo("xml2 is required to generate the synthetic IGV sessions.")
if (!nzchar(Sys.which("samtools")))
    stop_demo("samtools is required to generate synthetic indexed BAM files.")
if (!dir.exists(output)) dir.create(output, recursive = FALSE)
writeLines("INCOMPLETE - synthetic public demo generation", file.path(output, "INCOMPLETE"))
for (directory in c("BAM", "Coverage", "GeneModels", "IGV", "Junctions", "Logs",
                    "Report", "PSI/rapport", "SpliceWiz/plots", "SAI10k", "ASE", "tmp"))
    dir.create(file.path(output, directory), recursive = TRUE, showWarnings = FALSE)

run_demo_checked <- function(command, args, label) {
    output_log <- file.path(output, "Logs", paste0(label, ".out"))
    error_log <- file.path(output, "Logs", paste0(label, ".err"))
    result <- suppressWarnings(system2(command, args, stdout = output_log, stderr = error_log))
    if (is.null(result)) result <- 0L
    if (!identical(result, 0L))
        stop_demo("Synthetic demo command failed: ", command, " ", paste(args, collapse = " "),
                  "; inspect ", error_log)
    invisible(result)
}

variant <- parse_variant("17-43071077-G-A")
gene <- "BRCA1"
tx <- "NM_007294.4"
chrom <- "chr17"
position <- variant$pos
strand <- "-"
labels <- c("SYNTH_BRCA1_nt", "SYNTH_BRCA1_puro", "SYNTH_POOL_nt", "SYNTH_POOL_puro")
conditions <- c("nt", "puro", "control_nt", "control_puro")

write_synthetic_bam <- function(path, position, condition) {
    sam <- paste0(path, ".sam")
    sequence <- paste(rep("A", 76L), collapse = "")
    flags <- if (condition %in% c("nt", "control_nt")) c("16", "16", "16") else c("0", "0", "0")
    starts <- c(position - 25L, position - 10L, position + 10L)
    cigars <- c("76M", "35M67N41M", "76M")
    rows <- c("@HD\tVN:1.6\tSO:coordinate",
              "@SQ\tSN:chr17\tLN:83257441",
              vapply(seq_along(starts), function(i) paste(
                  paste0("SYNTH_", condition, "_", i), flags[i], chrom, starts[i],
                  "60", cigars[i], "*", "0", "0", sequence,
                  paste(rep("I", 76L), collapse = ""), paste0("XS:A:", strand),
                  sep = "\t"), character(1)))
    writeLines(rows, sam)
    unsorted <- paste0(path, ".unsorted.bam")
    label <- tools::file_path_sans_ext(basename(path))
    run_demo_checked("samtools", c("view", "-b", "-o", shQuote(unsorted), shQuote(sam)),
                     paste0(label, "_view"))
    run_demo_checked("samtools", c("sort", "-o", shQuote(path), shQuote(unsorted)),
                     paste0(label, "_sort"))
    run_demo_checked("samtools", c("index", shQuote(path)),
                     paste0(label, "_index"))
    unlink(c(sam, unsorted))
    if (!file.exists(path) || !file.exists(paste0(path, ".bai")))
        stop_demo("Could not create synthetic indexed BAM: ", path)
}

bams <- file.path(output, "BAM", paste0(labels, ".bam"))
invisible(Map(write_synthetic_bam, bams, position, conditions))

writeLines(c("##fileformat=VCFv4.2",
             paste0("##contig=<ID=", chrom, ",length=83257441>"),
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
             paste(chrom, position, ".", variant$ref, variant$alt, ".", ".", ".", sep = "\t")),
           file.path(output, "BRCA1.vcf"))
writeLines(c("Synthetic public demo only; no patient data.",
             "Variant is an illustrative GRCh38 splice-site stress case, not a clinical classification.",
             "All BAM reads, sample labels and observations are generated synthetically."),
           file.path(output, "DEMO_NOTICE.txt"))

samples <- data.frame(
    label = labels, condition = conditions, input_bam = bams, region_bam = bams,
    region_reads = c(126L, 142L, 980L, 1030L),
    mapped_alignments_idxstats = c(1000000L, 1200000L, 5000000L, 5100000L),
    xs_plus_flag_plus = c(0L, 0L, 0L, 0L),
    xs_minus_flag_minus = c(120L, 132L, 950L, 990L),
    excluded_from_stranded = c(6L, 10L, 30L, 40L))

junctions <- data.frame(
    chrom = chrom,
    intron_start_0 = c(position - 76L, position - 24L, position + 41L),
    intron_end_0 = c(position - 35L, position + 40L, position + 103L),
    strand = strand,
    SYNTH_BRCA1_nt = c(0L, 24L, 5L),
    SYNTH_BRCA1_puro = c(42L, 8L, 18L),
    SYNTH_POOL_nt = c(1L, 31L, 12L),
    SYNTH_POOL_puro = c(0L, 28L, 10L),
    left_boundary_exon = c("exon 2 (nearest; 1 bp)", "exon 3 (exact)", "exon 4 (exact)"),
    right_boundary_exon = c("exon 3 (exact)", "exon 4 (exact)", "exon 5 (nearest; 2 bp)"))
junctions <- annotate_junction_proximity(junctions, variant, chrom, strand = strand)
junctions$reference_status <- c("not_in_gene_annotation", "selected_transcript", "selected_transcript")
junctions$patient_more_than_pool <- c(TRUE, FALSE, FALSE)
for (name in labels) {
    normalized <- paste0(name, "_per_million_mapped")
    junctions[[normalized]] <- junctions[[name]] / samples$mapped_alignments_idxstats[
        match(name, samples$label)] * 1000000
}
write.table(samples, file.path(output, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(junctions, file.path(output, "Junctions", "junction_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write_junction_bed(junctions, file.path(output, "Junctions", "junction_ids.bed"),
                   unique(junctions$junction_id))

depth <- data.frame(
    sample = rep(labels, each = 3L),
    position_1 = rep(position - 1L + 0:2L, times = length(labels)),
    depth = rep(c(22L, 34L, 19L, 210L), each = 3L))
write.table(depth, file.path(output, "variant_depth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

vep <- data.frame(
    Feature = tx, Consequence = "splice_donor_variant&intron_variant",
    IMPACT = "HIGH", HGVSc = "NM_007294.4:c.SYNTH+1G>A",
    HGVSp = "not provided", EXON = "not provided", INTRON = "3/22",
    CLIN_SIG = "synthetic_demo_only", stringsAsFactors = FALSE)
spliceai <- parse_spliceai(
    "SpliceAI=A|BRCA1|0.12|0.05|0.86|0.08|-8|2|6|1", "BRCA1")
sai <- list(
    status = "prediction_available_exploratory",
    data = data.frame(
        transcript = tx, status = "predicted", effect = "donor_gain",
        description = "Synthetic demonstration effect", consequence = "splice donor shift",
        size_bp = "41", frameshift = "True", affects_coding = "True"),
    scores = spliceai)

splice_sites <- splice_site_evidence(
    spliceai, sai, variant, chrom, strand, samples, junctions, position - 1000L, position + 1000L)
write.table(splice_sites, file.path(output, "Report", "splice_site_evidence.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

ase <- data.frame(
    sample = labels,
    status = c("counts_available_exploratory", "counts_available_exploratory",
               "not_reported", "not_reported"),
    ref = c(18L, 27L, NA_integer_, NA_integer_),
    alt = c(11L, 14L, NA_integer_, NA_integer_),
    total = c(29L, 41L, NA_integer_, NA_integer_),
    fraction = c(11 / 29, 14 / 41, NA_real_, NA_real_))
write.table(ase, file.path(output, "ASE", "allele_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

gene_model_summary <- data.frame(
    sample = labels, models = c(2L, 3L, 2L, 2L), candidates = c(1L, 1L, 0L, 0L))
writeLines(c(
    "chr17\t43070950\t43071220\tSYNTH_raw_nt\t0\t-\t43070950\t43071220\t0\t3\t60,50,50\t0,70,170",
    "chr17\t43070950\t43071220\tSYNTH_candidate\t0\t-\t43070950\t43071220\t0\t2\t80,70\t0,120"),
    file.path(output, "GeneModels", "SYNTH_BRCA1_models.bed"))

psi_summary <- list(
    counts = data.frame(Metode = c("FRASER", "rMATS"), `Patient nt` = c(0.44, 0.38),
                        `Patient puro` = c(0.21, 0.18), `Pool nt` = c(0.43, 0.37),
                        `Pool puro` = c(0.42, 0.36), check.names = FALSE),
    top = data.frame(rank = 1L, method = "rMATS", condition = "puro",
                     variant_distance_bp = 6L, patient_psi = 0.18, pool_psi = 0.36,
                     patient_to_pool_ratio = 0.5),
    outcomes = list(USED = 380000L, CLIPPED = 1200L, total = 381200L),
    region = "chr17 synthetic BRCA1 region", exon_labels = "E2-E5")

svg_file <- function(path, title, width = 1000, height = 500) {
    writeLines(c(
        paste0('<svg xmlns="http://www.w3.org/2000/svg" width="', width, '" height="', height, '" viewBox="0 0 ', width, " ", height, '">'),
        '<rect width="100%" height="100%" fill="#f7f8fa"/>',
        paste0('<text x="30" y="45" font-family="sans-serif" font-size="24" fill="#20232a">', title, "</text>"),
        '<path d="M40 300 L300 120 L560 260 L820 90" fill="none" stroke="#2369b2" stroke-width="10"/>',
        '<path d="M40 350 L300 210 L560 320 L820 170" fill="none" stroke="#c62525" stroke-width="8"/>',
        '<text x="30" y="430" font-family="sans-serif" font-size="16">SYNTHETIC DEMO - generated values, not biological evidence</text>',
        "</svg>"), path)
}
for (item in list(
    c(file.path(output, "Report", "junction_counts.svg"), "Synthetic junction counts"),
    c(file.path(output, "Report", "junction_normalized.svg"), "Synthetic junctions per million"),
    c(file.path(output, "Report", "junction_heatmaps.svg"), "Synthetic heatmaps"),
    c(file.path(output, "Report", "junction_arcs.svg"), "Synthetic junction arcs"),
    c(file.path(output, "Report", "exon_bins.svg"), "Synthetic exon bins"),
    c(file.path(output, "Report", "psi_oversigt.svg"), "Synthetic PSI overview"),
    c(file.path(output, "Report", "igv_snapshot.svg"), "Synthetic IGV snapshot placeholder")))
    svg_file(item[1L], item[2L])
grDevices::png(file.path(output, "SpliceWiz", "plots", "chek2_coverage_all_samples.png"),
               width = 1400, height = 700)
graphics::plot(c(0, 1), c(0, 1), type = "n", axes = FALSE, xlab = "", ylab = "")
graphics::text(0.05, 0.85, "Synthetic SpliceWiz coverage", adj = 0, cex = 2)
graphics::text(0.05, 0.72, "Generated fixture values; no patient data", adj = 0)
graphics::lines(c(0.05, 0.3, 0.55, 0.9), c(0.3, 0.62, 0.44, 0.7), col = "#2369b2", lwd = 8)
graphics::lines(c(0.05, 0.3, 0.55, 0.9), c(0.2, 0.48, 0.3, 0.5), col = "#c62525", lwd = 6)
grDevices::dev.off()
grDevices::pdf(file.path(output, "Report", "sashimi.pdf"), width = 11, height = 7)
graphics::plot.new()
graphics::title(main = "Synthetic BRCA1 sashimi demonstration", sub = "No patient data")
grDevices::dev.off()

writeLines(c("<!doctype html><html><head><meta charset=\"utf-8\"><title>Synthetic SpliceWiz</title></head><body>",
             "<h1>Synthetic SpliceWiz demonstration</h1>",
             "<p>All values are generated fixtures; no patient or control BAM content was used.</p>",
             '<img src="plots/chek2_coverage_all_samples.png" alt="Synthetic SpliceWiz">',
             "</body></html>"), file.path(output, "SpliceWiz", "index.html"))
writeLines(c("<!doctype html><html><head><meta charset=\"utf-8\"><title>Synthetic PSI</title></head><body>",
             "<h1>Synthetic exploratory PSI report</h1>",
             "<p>FRASER and rMATS values are deliberately generated examples, not statistical results.</p>",
             "</body></html>"), file.path(output, "PSI", "rapport", "index.html"))

resources <- paste(vapply(bams, function(path)
    paste0('<Resource path="', path, '"/>'), character(1)), collapse = "")
tracks <- paste(vapply(seq_along(bams), function(i)
    paste0('<Track id="', bams[i], '" name="', labels[i], ' synthetic BAM" ',
           'clazz="org.broad.igv.sam.AlignmentTrack" visible="false"/>'), character(1)), collapse = "")
session <- paste0(
    '<Session genome="hg38" locus="chr17:', position - 1000L, "-", position + 1000L, '" version="8">',
    "<Resources>", resources,
    paste0('<Resource path="', file.path(output, "BRCA1.vcf"), '"/>'),
    "</Resources><Panel>", tracks,
    paste0('<Track id="', file.path(output, "BRCA1.vcf"),
           '" name="Synthetic illustrative variant" clazz="org.broad.igv.variant.VariantTrack"/>'),
    "</Panel></Session>")
writeLines(session, file.path(output, "IGV", "paired_IGV.xml"))
write_vswarehouse_igv_session(file.path(output, "IGV", "paired_IGV.xml"),
                              file.path(output, "IGV", "paired_IGV_vswarehouse.xml"),
                              parse_igv_path_mappings(Sys.getenv("KGA_IGV_PATH_MAPS")))
writeLines(c("IGV default", "Synthetic nt/puro reads; no patient data."),
           file.path(output, "IGV", "junction_threshold.txt"))

run_details <- list(
    server = "Synthetic demonstration",
    image = "kga-splice-pipeline",
    image_id = "not applicable",
    invocation = NULL,
    command_label = "Synthetic fixture generator",
    command = "Rscript scripts/generate_synthetic_demo.R --output NEW_DIRECTORY",
    parameters = data.frame(
        section = c("Mode", "Privacy", "Limit"),
        value = c("Synthetic demonstration",
                  "No patient or reference BAM data",
                  "Not a biological or clinical validation"),
        check.names = FALSE))
writeLines(c("KGA Splice Pipeline synthetic public demo - not clinical data",
             "Variant: illustrative chr17 synthetic splice-site stress case",
             "No patient or laboratory control data is present.",
             "All report values, BAM reads, IDs and predictions are generated fixtures."),
           file.path(output, "STATUS.txt"))
write_report(
    file.path(output, "Report", "index.html"), gene, paste(chrom, position, variant$ref, variant$alt, sep = "-"),
    tx, "het", vep, spliceai, samples, depth, ase, junctions, sai,
    igv_snapshot = list(status = "available",
                        detail = paste0("synthetic chr17:", position - 1000L, "-", position + 1000L)),
    transcript_strand = strand, exon_figure = TRUE, gene_model_summary = gene_model_summary,
    site_evidence = splice_sites,
    clinvar_url = clinvar_search_url(chrom, position, variant$ref),
    report_aliases = setNames(c("Synthetic nt", "Synthetic puro", "Synthetic pool nt",
                                "Synthetic pool puro"), labels),
    sample_ids = c("SYNTH_NT", "SYNTH_PURO"),
    matched_pool_info = list(
        list(condition = "nt", patient_matches = character()),
        list(condition = "puro", patient_matches = character())),
    full_pool_counts = data.frame(
        chrom = chrom, start = junctions$intron_start_0, end = junctions$intron_end_0,
        strand = junctions$strand, reads = c(31L, 28L, 12L),
        condition = c("nt", "puro", "nt")),
    splicewiz_report = "../SpliceWiz/index.html",
    splicewiz_plot = "../SpliceWiz/plots/chek2_coverage_all_samples.png",
    psi_report = "../PSI/rapport/index.html",
    psi_status = "Synthetic PSI demonstration; not calculated from biological data.",
    psi_summary = psi_summary,
    run_details = run_details,
    vep_source = "online")
unlink(file.path(output, "INCOMPLETE"))
cat("Synthetic KGA Splice demo created at ", output, "\n", sep = "")
cat("Open ", file.path(output, "Report", "index.html"), "\n", sep = "")
