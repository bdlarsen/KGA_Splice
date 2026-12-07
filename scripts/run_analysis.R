#!/usr/bin/env Rscript
# Main workflow: targeted analysis of one patient pair and optional references.

# Load shared functions and validate arguments and dependencies.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run with Rscript scripts/run_analysis.R.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
source(file.path(script_dir, "clinical_core.R"))
source(file.path(script_dir, "report_core.R"))
source(file.path(script_dir, "sai_core.R"))
source(file.path(script_dir, "igv_snapshot_core.R"))
cli_args <- commandArgs(trailingOnly = TRUE)
if (!length(cli_args) || identical(cli_args, "--help") || identical(cli_args, "-h")) {
    cat(pipeline_help(), "\n")
    quit(save = "no", status = 0L)
}
opt <- parse_options(cli_args)
initial_opt <- opt
variant <- parse_variant_input(opt[["-variant"]])
gene <- opt[["-gene"]]
tx <- opt[["-tx"]]
genotype <- if (is.null(opt[["-gt"]])) "unknown" else tolower(opt[["-gt"]])
if (!genotype %in% c("het", "hmz", "hemi", "unknown")) stop_input("-gt must be het, hmz or hemi.")
ase_eligible <- genotype == "het" && nchar(variant$ref) == 1L && nchar(variant$alt) == 1L
online_vep_enabled <- !is.null(opt[["-online-vep"]])
if (online_vep_enabled && (!dir.exists(opt[["-online-vep"]]) || nzchar(Sys.readlink(opt[["-online-vep"]]))))
    stop_input("-online-vep must name an existing result directory, not a symlink.")
sai_enabled <- !is.null(opt[["-sai-module"]])
if (!sai_enabled && !is.null(opt[["-sai-env"]])) stop_input("-sai-env requires -sai-module.")
sai_env <- if (is.null(opt[["-sai-env"]])) "KGA_Splice" else opt[["-sai-env"]]
if (!grepl("^[A-Za-z0-9_.-]+$", sai_env)) stop_input("Invalid -sai-env name.")
if (sai_enabled && (!file.exists(opt[["-sai-module"]]) || dir.exists(opt[["-sai-module"]]) ||
                    file.info(opt[["-sai-module"]])$size == 0)) stop_input("SAI module missing or empty: ", opt[["-sai-module"]])
if (!grepl("^[A-Za-z0-9_.-]+$", gene) || !grepl("^[A-Za-z0-9_.-]+$", tx)) stop_input("Invalid gene or transcript.")
exon_enabled <- !is.null(opt[["-exon-script"]])
gene_models_enabled <- !is.null(opt[["-gene-models"]])
if (!is.null(opt[["-psi"]]) && !opt[["-psi"]] %in% c("yes", "no"))
    stop_input("-psi must be yes or no.")
psi_requested <- identical(opt[["-psi"]], "yes")
host_igv_pending <- !is.null(opt[["-host-igv-pending"]])
if (host_igv_pending && (!identical(opt[["-host-igv-pending"]], "yes") || !is.null(opt[["-igv-snapshot"]])))
    stop_input("-host-igv-pending must be yes and cannot be combined with -igv-snapshot.")
if (gene_models_enabled && !identical(opt[["-gene-models"]], "yes"))
    stop_input("-gene-models must be yes when specified.")
if (exon_enabled && (!file.exists(opt[["-exon-script"]]) || dir.exists(opt[["-exon-script"]])))
    stop_input("Exon counting script not found.")
ids <- parse_sample_ids(opt[["-s"]])
matched_keys <- c("-pool-nt", "-pool-puro", "-pool-counts-nt", "-pool-counts-puro")
matched_enabled <- any(vapply(opt[matched_keys], Negate(is.null), logical(1)))
if (matched_enabled && (any(vapply(opt[matched_keys], is.null, logical(1))) ||
                        !is.null(opt[["-refs"]]) || !is.null(opt[["-pool-candidate-list"]])))
    stop_input("Matched pools require both pool directories and both count directories; -refs and -pool-candidate-list cannot be combined.")
if (matched_enabled) source(file.path(script_dir, "pool_counts_core.R"))
bank_options <- c("-bank", "-bank-person", "-bank-approved", "-bank-nt", "-bank-puro", "-bank-condition",
                  "-bank-subsample-20m", "-bank-auto-controls")
bank_enabled <- any(vapply(opt[bank_options], Negate(is.null), logical(1)))
bank_subsample <- identical(opt[["-bank-subsample-20m"]], "yes")
bank_auto <- identical(opt[["-bank-auto-controls"]], "yes")
if (!is.null(opt[["-bank-subsample-20m"]]) && !bank_subsample)
    stop_input("-bank-subsample-20m must be yes when specified.")
if (!is.null(opt[["-bank-auto-controls"]]) && !bank_auto)
    stop_input("-bank-auto-controls must be yes when specified.")
bank_conditions <- character()
auto_selection <- NULL
if (!is.null(opt[["-intron-root"]]) && !bank_enabled)
    stop_input("-intron-root requires an approved junction bank comparison.")
if (bank_enabled) {
    if (is.null(opt[["-bank"]]) || (!bank_auto && is.null(opt[["-bank-person"]])) ||
        !identical(opt[["-bank-approved"]], "yes"))
        stop_input("Bank comparison requires -bank and -bank-approved yes; manual selection also requires -bank-person.")
    if (length(ids) == 1L) {
        if (is.null(opt[["-bank-condition"]]) || !opt[["-bank-condition"]] %in% c("nt", "puro"))
            stop_input("A single sample requires -bank-condition nt or puro.")
        bank_conditions <- opt[["-bank-condition"]]
    } else {
        if (!is.null(opt[["-bank-condition"]])) stop_input("-bank-condition applies only to a single sample.")
        bank_conditions <- c("nt", "puro")
    }
    if (bank_auto) {
        if (!is.null(opt[["-bank-nt"]]) || !is.null(opt[["-bank-puro"]]))
            stop_input("Automatic bank selection cannot be combined with control lists.")
    } else if (any(vapply(bank_conditions, function(x) is.null(opt[[paste0("-bank-", x)]]), logical(1))) ||
               any(vapply(setdiff(c("nt", "puro"), bank_conditions),
                          function(x) !is.null(opt[[paste0("-bank-", x)]]), logical(1))))
        stop_input("Provide exactly one approved control list per patient condition.")
    bank_api <- new.env(parent = globalenv())
    source(file.path(script_dir, "reference_bank.R"), local = bank_api)
    bank_path <- normalizePath(opt[["-bank"]], mustWork = TRUE)
    if (bank_subsample && bank_api$is_consolidated_bank(bank_path))
        stop_input("Consolidated full-input bank comparisons cannot use -bank-subsample-20m.")
    if (bank_api$is_consolidated_bank(bank_path)) bank_api$bank_samples(bank_path)
    settings <- readRDS(file.path(bank_path, "settings.rds"))
    tool <- bank_api$bank_regtools()
    if (!nzchar(tool) || unname(tools::md5sum(tool)) != settings$regtools_md5 ||
        !identical(settings$regtools_args, c("-s", "XS", "-a", "8", "-m", "50", "-M", "500000")))
        stop_input("Patient regtools binary or parameters do not match the bank.")
    if (bank_auto) {
        auto_selection <- bank_api$select_automatic_bank_controls(bank_path, ids, opt[["-bank-person"]])
        for (condition in bank_conditions) {
            selected <- auto_selection$selected[auto_selection$selected$condition == condition, , drop = FALSE]
            if (!nrow(selected) || anyDuplicated(selected$person_id))
                stop_input("No independent bank controls available for condition: ", condition)
        }
    } else invisible(lapply(bank_conditions, function(condition)
        bank_api$select_bank_controls(bank_path, condition, opt[["-bank-person"]], opt[[paste0("-bank-", condition)]])))
}
if (!dir.exists(opt[["-bam"]])) stop_input("BAM directory not found.")
if (!is.null(opt[["-p"]]) && !dir.exists(opt[["-p"]])) stop_input("Output parent directory not found.")
if (!online_vep_enabled && !dir.exists(opt[["-vep"]])) stop_input("VEP cache not found.")
if (!requireNamespace("xml2", quietly = TRUE)) stop_input("R package xml2 is required.")
check_required_commands(c("samtools", "sambamba", "regtools", "conda", "bedtools", "bash", if (ase_eligible) "gatk"))
for (path in c(opt[["-g"]], paste0(opt[["-g"]], ".fai"), opt[["-gtf"]])) {
    if (!file.exists(path)) stop_input("Required reference file not found: ", path)
}

# Find BAMs and verify that the gene, transcript and reference are compatible.
patient <- vapply(ids, function(id) find_sample_bam(opt[["-bam"]], id), character(1))
controls <- character()
pool_info <- list()
control_conditions <- character()
if (matched_enabled) {
    pool_info <- setNames(lapply(c("nt", "puro"), function(condition)
        inspect_matched_pool(opt[[paste0("-pool-", condition)]], condition, ids)), c("nt", "puro"))
    selected_conditions <- if (length(ids) == 2L) c("nt", "puro") else
        if (bank_enabled) bank_conditions else "nt"
    controls <- vapply(pool_info[selected_conditions], `[[`, character(1), "bam", USE.NAMES = FALSE)
    control_conditions <- paste0("control_", selected_conditions)
}
splicewiz_reference <- opt[["-splicewiz-reference"]]
if (!is.null(splicewiz_reference)) {
    if (!identical(toupper(gene), "CHEK2") || !identical(tx, "NM_007194.4"))
        stop_input("SpliceWiz integration currently supports CHEK2 transcript NM_007194.4 only.")
    if (length(ids) != 2L || !matched_enabled ||
        !identical(control_conditions, c("control_nt", "control_puro")))
        stop_input("SpliceWiz requires paired nt/puro samples and their matched nt/puro pools.")
    if (!dir.exists(splicewiz_reference) ||
        !file.exists(file.path(splicewiz_reference, "SpliceWiz.ref.gz")))
        stop_input("SpliceWiz reference is missing or incomplete: ", splicewiz_reference)
    splicewiz_reference <- normalizePath(splicewiz_reference, mustWork = TRUE)
}
if (!is.null(opt[["-refs"]])) {
    if (!dir.exists(opt[["-refs"]])) stop_input("Reference BAM directory not found.")
    controls <- normalizePath(list.files(opt[["-refs"]], pattern = "\\.bam$", full.names = TRUE), mustWork = TRUE)
    if (!length(controls)) stop_input("No BAM files found in reference directory.")
    control_conditions <- rep("control_unspecified", length(controls))
}
pool_candidate_matches <- NULL
if (!is.null(opt[["-pool-candidate-list"]])) {
    if (length(controls) != 1L) stop_input("Pool candidate list requires exactly one reference BAM.")
    pool_candidate_matches <- match_pool_candidate_inputs(opt[["-pool-candidate-list"]], ids)
}
bams <- c(unname(patient), controls)
if (anyDuplicated(bams)) stop_input("The same BAM cannot be used twice.")
invisible(lapply(bams, check_bam_index))
control_labels <- if (length(controls)) paste0("control_", seq_along(controls)) else character()
single_sample <- length(ids) == 1L
patient_labels <- if (single_sample) paste0(ids, "_", if (bank_enabled) bank_conditions else "treatment_unknown") else paste0(ids, c("_nt", "_puro"))
labels <- c(patient_labels, control_labels)
if (exon_enabled && length(labels) < 2L)
    stop_input("DEXSeq exon figure requires at least two samples, for example a patient and a reference pool.")
reference <- read_gene_gtf(opt[["-gtf"]], gene, tx)
fai <- read.delim(paste0(opt[["-g"]], ".fai"), header = FALSE, stringsAsFactors = FALSE)
if (ncol(fai) < 2L) stop_input("Invalid FASTA index.")
chrom <- choose_contig(variant$chrom, fai[[1L]])
if (reference$chrom != chrom) stop_input("GTF and FASTA chromosome names differ: ", reference$chrom, " vs ", chrom)
if (variant$pos < reference$start || variant$pos > reference$end) stop_input("Variant is outside the selected gene coordinates.")
chrom_length <- fai[[2L]][match(chrom, fai[[1L]])]
if (variant$pos + nchar(variant$ref) - 1L > chrom_length) stop_input("Variant exceeds chromosome length.")

# Create a new project; STATUS remains INCOMPLETE if a step fails.
project_name <- if (single_sample) paste0(gene, "_", ids[1L], "_", if (bank_enabled) bank_conditions else "treatment_unknown") else
    paste0(gene, "_", ids[1L], "_nt_", ids[2L], "_puro")
project <- prepare_project(opt[["-p"]], opt[["-project-dir"]], project_name)
writeLines("INCOMPLETE: run did not finish. Inspect console and Logs.", file.path(project, "STATUS.txt"))
if (grepl("[[:space:]]", project))
    stop_input("Sashimi requires a project path without whitespace; choose a different output location.")
for (dir in c("BAM", "Junctions", "IGV", "Logs", "Coverage", "ASE", "Report")) {
    if (!dir.create(file.path(project, dir))) stop_input("Cannot create output directory: ", dir)
}
logs <- file.path(project, "Logs")
if (matched_enabled) {
    for (condition in c("nt", "puro")) {
        p <- pool_info[[condition]]
        if (!file.copy(p$input_list, file.path(logs, paste0("pool_", condition, "_inputs.txt")), overwrite = FALSE))
            stop_input("Cannot preserve pool input provenance: ", condition)
    }
    pool_summary <- do.call(rbind, lapply(pool_info, function(p)
        data.frame(condition = p$condition, bam = p$bam, input_list = p$input_list,
                   input_list_md5 = p$input_list_md5, inputs = p$n_inputs,
                   patient_id_matches = paste(p$patient_matches, collapse = ","))))
    write.table(pool_summary, file.path(logs, "matched_pool_provenance.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
}
if (!is.null(opt[["-pool-candidate-list"]]) &&
    !file.copy(opt[["-pool-candidate-list"]], file.path(logs, "pool_candidate_inputs.txt"), overwrite = FALSE))
    stop_input("Cannot preserve pool candidate list.")
if (bank_enabled) {
    if (bank_auto)
        write.table(auto_selection$excluded, file.path(logs, "excluded_bank_controls.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
    for (condition in bank_conditions) {
        destination <- file.path(logs, paste0("approved_bank_controls_", condition, ".txt"))
        if (bank_auto) {
            writeLines(auto_selection$selected$sample_id[auto_selection$selected$condition == condition], destination)
        } else if (!file.copy(opt[[paste0("-bank-", condition)]], destination, overwrite = FALSE))
            stop_input("Cannot preserve approved bank control list: ", condition)
        opt[[paste0("-bank-", condition)]] <- destination
    }
}
run_checked("conda", c("run", "--no-capture-output", "-n", "KGA_Splice", "sashimipy", "--help"),
            file.path(logs, "sashimi_check.out"), file.path(logs, "sashimi_check.err"))
if (sai_enabled) run_checked("conda", c("run", "--no-capture-output", "-n", sai_env, "python",
    file.path(script_dir, "sai_lookup.py"), "--module", opt[["-sai-module"]], "--check"),
    file.path(logs, "sai_check.out"), file.path(logs, "sai_check.err"))
gene_gtf <- file.path(project, paste0(gene, ".reference.gtf"))
writeLines(reference$lines, gene_gtf)
start <- max(1, reference$start - 10000)
end <- min(chrom_length, reference$end + 10000)
full_pool_counts <- NULL
if (matched_enabled) {
    full_pool_counts <- lapply(c("nt", "puro"), function(condition) {
        dat <- read_pool_counts_region(opt[[paste0("-pool-counts-", condition)]],
                                       pool_info[[condition]], chrom, start, end)
        dat$condition <- rep(condition, nrow(dat))
        dat
    })
    full_pool_counts <- do.call(rbind, full_pool_counts)
    write.table(full_pool_counts, file.path(project, "Junctions", "pool_full_bam_region.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
}
region <- paste0(chrom, ":", start, "-", end)
bed <- file.path(project, paste0(gene, ".regions.bed"))
writeLines(paste(chrom, start - 1, end, sep = "\t"), bed)
variant_bed <- file.path(project, paste0(gene, ".variant.bed"))
writeLines(paste(chrom, variant$pos - 1L, variant$pos - 1L + nchar(variant$ref), "variant", sep = "\t"), variant_bed)
sizes <- file.path(project, "Coverage", "chrom.sizes")
write.table(fai[, 1:2], sizes, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# Verify REF and annotate the shared variant once for the patient pair.
ref_fa <- file.path(logs, "reference_allele.fa")
run_checked("samtools", c("faidx", opt[["-g"]], paste0(chrom, ":", variant$pos, "-", variant$pos + nchar(variant$ref) - 1L)),
            ref_fa, file.path(logs, "reference_allele.err"))
ref_lines <- readLines(ref_fa, warn = FALSE)
ref_seq <- toupper(paste(ref_lines[!startsWith(ref_lines, ">")], collapse = ""))
if (!identical(ref_seq, variant$ref)) stop_input("REF allele does not match FASTA at ", chrom, ":", variant$pos, ".")
vcf <- file.path(project, paste0(gene, ".vcf"))
resolved_variant <- paste(chrom, variant$pos, variant$ref, variant$alt, sep = "-")
writeLines(c(paste("Input:", opt[["-variant"]]), paste("Resolved variant:", resolved_variant),
             "Genome assembly: GRCh38; input VCF genotype is not used."),
           file.path(project, "variant_input.txt"))
writeLines(c("##fileformat=VCFv4.2", paste0("##contig=<ID=", chrom, ",length=", chrom_length, ">"),
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
             paste(chrom, variant$pos, ".", variant$ref, variant$alt, ".", ".", ".", sep = "\t")), vcf)

vep <- file.path(project, paste0(gene, ".ann.vep.vcf"))
spliceai <- file.path(project, paste0(gene, ".spliceai.vcf"))
if (!online_vep_enabled) {
    run_checked("conda", c("run", "--no-capture-output", "-n", "vep_env", "vep", "-i", vcf, "-o", vep,
                           "--cache", "--offline", "--dir_cache", opt[["-vep"]], "--refseq", "--vcf",
                           "--fasta", opt[["-g"]], "--assembly", "GRCh38", "--everything", "--no_stats"),
                file.path(logs, "vep.out"), file.path(logs, "vep.err"))
}
run_checked("conda", c("run", "--no-capture-output", "-n", "spliceai_env", "spliceai", "-I", vcf,
                       "-O", spliceai, "-R", opt[["-g"]], "-A", "grch38", "-D", "150"),
            file.path(logs, "spliceai.out"), file.path(logs, "spliceai.err"))
ai_fields <- validate_annotated_vcf(spliceai, variant, chrom)
if (online_vep_enabled) {
    vep_report <- parse_online_vep(opt[["-online-vep"]], gene, tx)
    vep_status <- if (any(vep_report$status == "annotation_present"))
        "online annotation present; local VEP skipped" else
        "online selected transcript not annotated; local VEP skipped"
} else {
    vep_fields <- validate_annotated_vcf(vep, variant, chrom)
    vep_status <- if (has_info_annotation(vep_fields[8L], "CSQ")) "annotation present" else "not annotated; inspect logs and cache"
    vep_report <- parse_vep(vep, gene, tx)
}
ai_status <- if (has_info_annotation(ai_fields[8L], "SpliceAI")) "annotation present" else "not annotated; inspect logs and reference compatibility"
sai <- if (sai_enabled) run_sai(opt[["-sai-module"]], sai_env, vcf, opt[["-g"]],
                                tx, reference, variant, project, logs, file.path(script_dir, "sai_lookup.py")) else
    list(status = "not_enabled", data = data.frame())

# ASE requires a user-specified heterozygous SNP.
ase_vcf <- NULL
if (ase_eligible) {
    fasta <- opt[["-g"]]
    dict <- sub("\\.(fa|fasta|fna)$", ".dict", fasta, ignore.case = TRUE)
    if (identical(dict, fasta) || !file.exists(dict)) stop_input("GATK reference dictionary is required for ASE: ", dict)
    ase_vcf <- file.path(project, "ASE", "patient_het.vcf")
    writeLines(c("##fileformat=VCFv4.2", paste0("##contig=<ID=", chrom, ",length=", chrom_length, ">"),
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPATIENT",
                 paste(chrom, variant$pos, ".", variant$ref, variant$alt, ".", ".", ".", "GT", "0/1", sep = "\t")), ase_vcf)
    run_checked("gatk", c("IndexFeatureFile", "-I", ase_vcf), file.path(logs, "ase_vcf_index.out"),
                file.path(logs, "ase_vcf_index.err"))
}
# Extract and analyse only the gene region for each patient and reference BAM.
tables <- vector("list", length(bams))
clipped <- character(length(bams))
patient_bam_info <- vector("list", length(ids))
depth_tables <- vector("list", length(bams))
region_counts <- numeric(length(bams))
mapped_counts <- numeric(length(bams))
coverage_plus <- coverage_minus <- character(length(bams))
coverage_plus_reads <- coverage_minus_reads <- numeric(length(bams))
ase_results <- vector("list", length(ids))
for (i in seq_along(bams)) {
    label <- labels[i]
    cat("\nProcessing ", label, ": ", bams[i], "\n", sep = "")
    header <- file.path(logs, paste0(label, "_header.sam"))
    run_checked("samtools", c("view", "-H", bams[i]), header, file.path(logs, paste0(label, "_header.err")))
    header_lines <- readLines(header, warn = FALSE)
    sq <- strsplit(header_lines[startsWith(header_lines, "@SQ\t")], "\t", fixed = TRUE)
    matching_sq <- Filter(function(x) paste0("SN:", chrom) %in% x, sq)
    if (length(matching_sq) != 1L) stop_input("BAM ", label, " does not contain exactly one matching chromosome ", chrom)
    ln <- matching_sq[[1L]][startsWith(matching_sq[[1L]], "LN:")]
    if (length(ln) != 1L || is.na(suppressWarnings(as.numeric(sub("^LN:", "", ln)))) ||
        as.numeric(sub("^LN:", "", ln)) != chrom_length) stop_input("BAM ", label, " chromosome length does not match FASTA.")
    if (bank_enabled && i <= length(ids)) {
        bam_dict <- vapply(sq, function(x) {
            sn <- x[startsWith(x, "SN:")]
            length_tag <- x[startsWith(x, "LN:")]
            if (length(sn) != 1L || length(length_tag) != 1L) stop_input("Invalid BAM sequence dictionary.")
            paste(sn, length_tag, sep = "\t")
        }, character(1))
        if (!identical(unname(bam_dict), readRDS(file.path(bank_path, "sequence_dictionary.rds"))))
            stop_input("Patient BAM sequence dictionary differs from bank: ", label)
    }
    run_checked("samtools", c("quickcheck", bams[i]), file.path(logs, paste0(label, "_input_quickcheck.out")),
                file.path(logs, paste0(label, "_input_quickcheck.err")))
    idxstats <- file.path(logs, paste0(label, "_idxstats.tsv"))
    run_checked("samtools", c("idxstats", bams[i]), idxstats, file.path(logs, paste0(label, "_idxstats.err")))
    mapped_counts[i] <- read_mapped_alignments(idxstats)
    clipped[i] <- file.path(project, "BAM", paste0(label, ".", gene, ".bam"))
    if (bank_subsample && i <= length(ids)) patient_bam_info[[i]] <- file.info(bams[i])
    run_checked("samtools", c("view", "-b", bams[i], region), clipped[i],
                file.path(logs, paste0(label, "_extract.err")))
    run_checked("samtools", c("quickcheck", clipped[i]), file.path(logs, paste0(label, "_quickcheck.out")),
                file.path(logs, paste0(label, "_quickcheck.err")))
    run_checked("sambamba", c("index", clipped[i]), file.path(logs, paste0(label, "_index.out")),
                file.path(logs, paste0(label, "_index.err")))
    run_checked("sambamba", c("view", "-c", clipped[i]), file.path(logs, paste0(label, "_region_read_count.txt")),
                file.path(logs, paste0(label, "_region_read_count.err")))
    count_text <- readLines(file.path(logs, paste0(label, "_region_read_count.txt")), warn = FALSE)
    if (length(count_text) != 1L || !grepl("^[0-9]+$", count_text)) stop_input("Invalid region read count for ", label)
    region_counts[i] <- as.numeric(count_text)
    for (strand in c("plus", "minus")) {
        count_file <- file.path(logs, paste0(label, "_coverage_", strand, "_reads.txt"))
        args <- if (strand == "plus") c("view", "-c", "-d", "XS:+", "-F", "16", clipped[i]) else
            c("view", "-c", "-d", "XS:-", "-f", "16", clipped[i])
        run_checked("samtools", args, count_file, file.path(logs, paste0(label, "_coverage_", strand, "_reads.err")))
        count <- readLines(count_file, warn = FALSE)
        if (length(count) != 1L || !grepl("^[0-9]+$", count)) stop_input("Invalid coverage read count for ", label, " ", strand)
        if (strand == "plus") coverage_plus_reads[i] <- as.numeric(count) else coverage_minus_reads[i] <- as.numeric(count)
    }
    if (coverage_plus_reads[i] + coverage_minus_reads[i] > region_counts[i]) stop_input("Coverage counts exceed region reads for ", label)
    coverage_plus[i] <- file.path(project, "Coverage", paste0(label, ".plus.bedgraph"))
    coverage_minus[i] <- file.path(project, "Coverage", paste0(label, ".minus.bedgraph"))
    run_checked("bash", c(file.path(script_dir, "stranded_coverage.sh"), clipped[i], sizes, coverage_plus[i], coverage_minus[i]),
                file.path(logs, paste0(label, "_coverage.out")), file.path(logs, paste0(label, "_coverage.err")))
    depth_file <- file.path(logs, paste0(label, "_variant_depth.tsv"))
    locus <- paste0(chrom, ":", variant$pos, "-", variant$pos + nchar(variant$ref) - 1L)
    run_checked("samtools", c("depth", "-aa", "-r", locus, clipped[i]), depth_file,
                file.path(logs, paste0(label, "_variant_depth.err")))
    depth <- read.delim(depth_file, header = FALSE, stringsAsFactors = FALSE)
    if (ncol(depth) != 3L || nrow(depth) != nchar(variant$ref) ||
        any(depth[[1L]] != chrom) || any(depth[[2L]] != seq.int(variant$pos, length.out = nchar(variant$ref))) ||
        anyNA(depth[[3L]]) || any(depth[[3L]] < 0)) stop_input("Invalid variant depth output for ", label)
    depth_tables[[i]] <- data.frame(sample = label, chrom = depth[[1L]], position_1 = depth[[2L]], depth = depth[[3L]])
    junctions <- file.path(project, "Junctions", paste0(label, ".bed"))
    run_checked("regtools", c("junctions", "extract", "-s", "XS", "-a", "8", "-m", "50", "-M", "500000", clipped[i]),
                junctions, file.path(logs, paste0(label, "_regtools.err")))
    tables[[i]] <- read_regtools_junctions(junctions, label)
    if (i <= length(ids)) {
        if (ase_eligible) {
            ase_file <- file.path(project, "ASE", paste0(label, ".ase_counts.csv"))
            run_checked("gatk", c("ASEReadCounter", "-R", opt[["-g"]], "-V", ase_vcf, "-I", clipped[i],
                                   "-O", ase_file, "--output-format", "CSV"),
                        file.path(logs, paste0(label, "_ase.out")), file.path(logs, paste0(label, "_ase.err")))
            counts <- read_ase_counts(ase_file, chrom, variant$pos, variant$ref, variant$alt)
        } else {
            status <- if (genotype == "unknown") "genotype_not_provided" else if (genotype != "het") "not_heterozygous" else "indel_not_supported"
            counts <- list(status = status, ref = NA_integer_, alt = NA_integer_, total = NA_integer_, fraction = NA_real_)
        }
        ase_results[[i]] <- data.frame(sample = label, status = counts$status, ref_count = counts$ref,
                                       alt_count = counts$alt, informative_count = counts$total, alt_fraction = counts$fraction)
    }
}
bank_report <- NULL
if (bank_enabled) {
    bank_output <- file.path(project, "JunctionBank")
    if (!dir.create(bank_output)) stop_input("Cannot create junction bank output directory.")
    if (bank_auto) {
        metrics <- bank_api$bank_sample_metrics(bank_path, bank_api$bank_samples(bank_path))
        metrics$selection <- ifelse(metrics$sample_id %in% auto_selection$excluded$sample_id, "excluded_id_match",
                                    ifelse(metrics$condition %in% bank_conditions, "selected", "other_condition"))
        write.table(metrics, file.path(bank_output, "bank_inventory.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    if (bank_subsample) {
        version_file <- file.path(bank_output, "samtools_version.txt")
        run_checked("samtools", "--version", version_file, file.path(logs, "bank_samtools_version.err"))
        version <- readLines(version_file, warn = FALSE)
        if (!length(version) || !startsWith(version[1L], "samtools "))
            stop_input("Could not record samtools version for bank preprocessing.")
    }
    bank_report <- lapply(seq_along(bank_conditions), function(i) {
        condition <- bank_conditions[i]
        out <- file.path(bank_output, condition)
        junction_file <- file.path(project, "Junctions", paste0(patient_labels[i], ".bed"))
        if (bank_subsample) {
            inputs <- file.path(bank_output, paste0(condition, "_patient_input"))
            if (!dir.create(inputs)) stop_input("Cannot create bank patient input directory.")
            junction_file <- bank_api$prepare_bank_patient_junctions(
                patient[i], clipped[i], patient_labels[i], inputs, logs, run_checked, patient_bam_info[[i]])
        }
        bank_api$compare_samples(list("--bank" = bank_path, "--condition" = condition,
            "--patient" = opt[["-bank-person"]],
            "--junctions" = junction_file,
            "--controls" = opt[[paste0("-bank-", condition)]],
            "--region" = region, "--output-dir" = out),
            if (bank_auto) auto_selection$selected[auto_selection$selected$condition == condition, , drop = FALSE] else NULL)
        data <- read.delim(file.path(out, "comparison.tsv"), stringsAsFactors = FALSE,
            colClasses = c("character", "integer", "integer", "character", "numeric", "character",
                           "character", "character", "numeric", "character"))
        selected_controls <- if (bank_auto)
            auto_selection$selected[auto_selection$selected$condition == condition, , drop = FALSE] else
            bank_api$select_bank_controls(bank_path, condition, opt[["-bank-person"]], opt[[paste0("-bank-", condition)]])
        bank_tables <- bank_comparison_tables(data, ids[i], selected_controls)
        for (name in c("details", "junctions", "individuals")) {
            filename <- switch(name, details = "comparison_details.tsv", junctions = "summary.tsv",
                               individuals = "sample_summary.tsv")
            write.table(bank_tables[[name]], file.path(out, filename), sep = "\t", quote = FALSE,
                        row.names = FALSE, na = "NA")
        }
        list(condition = condition, patient_sample = ids[i],
             subsample_20m = bank_subsample,
             automatic_controls = bank_auto,
             excluded_controls = if (bank_auto) nrow(auto_selection$excluded) else 0L,
             n = nrow(selected_controls),
             details = bank_tables$details, summary = bank_tables$junctions, individuals = bank_tables$individuals,
             controls = selected_controls, comparison = data)
    })
}
# Combine junction counts, coverage and allele counts.
comparison <- annotate_junction_proximity(
    annotate_junctions(compare_junctions(tables, labels), reference, tx), variant, chrom, strand = reference$strand)
comparison <- normalize_junctions(comparison, labels, mapped_counts)
if (bank_enabled) for (i in seq_along(bank_report)) {
    x <- bank_report[[i]]
    keys <- c("chrom", "intron_start_0", "intron_end_0", "strand")
    bank_junctions <- annotate_junctions(unique(x$summary[keys]), reference, tx)
    key <- function(d) do.call(paste, c(d[keys], sep = "\t"))
    for (name in c("summary", "details")) {
        rows <- match(key(x[[name]]), key(bank_junctions))
        bank_report[[i]][[name]]$left_boundary_exon <- bank_junctions$left_boundary_exon[rows]
        bank_report[[i]][[name]]$right_boundary_exon <- bank_junctions$right_boundary_exon[rows]
        bank_report[[i]][[name]]$reference_status <- bank_junctions$reference_status[rows]
    }
    usage <- exploratory_junction_usage(x$comparison, comparison, variant, ids[i], x$controls)
    if (nrow(usage$rows)) write.table(usage$rows, file.path(bank_output, x$condition, "junction_usage.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    bank_report[[i]]$usage <- usage
    bank_report[[i]]$comparison <- NULL
}
intron_report <- NULL
if (!is.null(opt[["-intron-root"]])) {
    source(file.path(script_dir, "intron_exploratory.R"))
    intron_report <- run_exploratory_introns(reference, tx, variant, patient, bank_report,
                                               opt[["-intron-root"]], file.path(project, "IntronExploratory"))
}
write.table(comparison, file.path(project, "Junctions", "junction_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(do.call(rbind, depth_tables), file.path(project, "variant_depth.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
ase <- do.call(rbind, ase_results)
write.table(ase, file.path(project, "ASE", "allele_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
samples <- data.frame(label = labels, condition = c(if (single_sample) if (bank_enabled) bank_conditions else "treatment_unknown" else c("nt", "puro"),
                                                   control_conditions),
                      input_bam = bams, region_bam = clipped, region_reads = region_counts,
                      mapped_alignments_idxstats = mapped_counts,
                      xs_plus_flag_plus = coverage_plus_reads, xs_minus_flag_minus = coverage_minus_reads,
                      excluded_from_stranded = region_counts - coverage_plus_reads - coverage_minus_reads)
candidate_ids <- unique(candidate_junctions(comparison, samples, reference$strand)$junction_id)
junction_bed <- file.path(project, "Junctions", "junction_ids.bed")
write_junction_bed(comparison, junction_bed, candidate_ids)
report_labels <- report_sample_labels(samples)
patient_id_aliases <- setNames(unname(report_labels[patient_labels]), ids)
write.table(samples, file.path(project, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
gene_models <- NULL
if (gene_models_enabled) {
    source(file.path(script_dir, "gene_model_screen.R"))
    source(file.path(script_dir, "gene_models.R"))
    gene_models <- run_gene_models(project, gene_gtf, reference$lines, clipped, labels,
                                    length(ids), comparison, variant, logs)
}

# IGV: reference and junction IDs first, followed by tracks grouped by sample.
igv_junction_min <- igv_junction_minimum(comparison[[patient_labels[1L]]])
igv_junction_note <- if (is.na(igv_junction_min)) {
    paste0("IGV junction minimum: IGV default (no positive junction counts for ",
           patient_labels[1L], ").")
} else {
    paste0("IGV junction minimum: ", igv_junction_min, " reads; based on positive regtools junction counts for ",
           patient_labels[1L], " (1% of median, rounded up, range 3-20).")
}
writeLines(igv_junction_note, file.path(project, "IGV", "junction_threshold.txt"))
if (is.na(igv_junction_min)) warning(igv_junction_note, call. = FALSE)
session <- xml2::xml_new_root("Session", genome = "hg38", locus = paste0(chrom, ":", max(1, variant$pos - 1000), "-", variant$pos + 1000), version = "8")
resources <- xml2::xml_add_child(session, "Resources")
coverage_paths <- c(coverage_plus, coverage_minus)
coverage_paths <- coverage_paths[file.info(coverage_paths)$size > 0]
gene_model_paths <- if (gene_models_enabled) vapply(gene_models$tracks, `[[`, "", "path") else character()
for (path in unique(c(variant_bed, gene_gtf, if (nrow(comparison)) junction_bed, gene_model_paths, clipped, coverage_paths, bams))) xml2::xml_add_child(resources, "Resource", path = path)
regions <- xml2::xml_add_child(session, "Regions")
xml2::xml_add_child(regions, "Region", chromosome = chrom, start = as.character(variant$pos - 1L),
                    end = as.character(variant$pos), description = "Variant position")
panel <- xml2::xml_add_child(session, "Panel", name = "DataPanel", height = "1000")
xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.track.FeatureTrack", id = gene_gtf,
                    name = paste("REFERENCE", gene, tx), displayMode = "COLLAPSED")
if (nrow(comparison)) xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.track.FeatureTrack",
    id = junction_bed, name = "Highlighted candidate junctions (J-ID)", color = "181,44,44",
    displayMode = "COLLAPSED", featureVisibilityWindow = "-1")
track_names <- c(if (single_sample) paste(ids, if (bank_enabled) paste0("(", bank_conditions, ")") else "(treatment unknown)") else paste(ids, c("-puro", "+puro")),
                 if (matched_enabled) paste("Pool", selected_conditions) else
                 if (length(controls)) paste("Control", tools::file_path_sans_ext(basename(controls)), "(treatment unknown)") else character())
track_colors <- c(if (single_sample) "38,76,151" else c("38,76,151", "94,149,214"),
                  rep("0,128,95", length(controls)))
for (i in seq_along(clipped)) {
    if (gene_models_enabled) for (track in gene_models$tracks) {
        if (is.null(track$sample) || is.null(track$type) || !track$sample %in% labels ||
            !track$type %in% c("raw", "candidate")) stop_input("Invalid gene model IGV track metadata.")
        if (track$sample == labels[i]) xml2::xml_add_child(panel, "Track",
            clazz = "org.broad.igv.track.FeatureTrack", id = track$path, name = track$name,
            displayMode = if (track$type == "raw") "COLLAPSED" else "SQUISHED", featureVisibilityWindow = "-1")
    }
    if (i == 1L) xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.track.FeatureTrack",
        id = variant_bed, name = "Variant", color = "255,0,0", height = "50",
        displayMode = "EXPANDED", featureVisibilityWindow = "-1")
    for (strand in c("plus", "minus")) {
        path <- if (strand == "plus") coverage_plus[i] else coverage_minus[i]
        if (file.info(path)$size > 0) xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.track.DataTrack",
            id = path, name = paste(track_names[i], if (strand == "plus") "+ strand" else "- strand"),
            color = track_colors[i], height = "80", autoScale = "true")
    }
    xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.sam.CoverageTrack", id = paste0(clipped[i], "_coverage"), name = paste(track_names[i], "coverage"), color = track_colors[i])
    xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.sam.SpliceJunctionTrack", id = paste0(clipped[i], "_junctions"), name = paste(track_names[i], "junctions"), color = track_colors[i], altColor = track_colors[i])
    read_track <- xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.sam.AlignmentTrack", id = clipped[i],
                                     name = paste(track_names[i], "BAM"), color = track_colors[i],
                                     altColor = track_colors[i], experimentType = "RNA", visible = "false")
    render_options <- xml2::xml_add_child(read_track, "RenderOptions")
    if (!is.na(igv_junction_min)) xml2::xml_set_attr(render_options, "minJunctionCoverage", as.character(igv_junction_min))
    xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.sam.CoverageTrack", id = paste0(bams[i], "_coverage"), name = paste(track_names[i], "raw coverage"), color = track_colors[i])
    xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.sam.SpliceJunctionTrack", id = paste0(bams[i], "_junctions"), name = paste(track_names[i], "raw junctions"), color = track_colors[i], altColor = track_colors[i])
    read_track <- xml2::xml_add_child(panel, "Track", clazz = "org.broad.igv.sam.AlignmentTrack", id = bams[i],
                                     name = paste(track_names[i], "raw BAM"), color = track_colors[i],
                                     altColor = track_colors[i], experimentType = "RNA", visible = "false")
    render_options <- xml2::xml_add_child(read_track, "RenderOptions")
    if (!is.na(igv_junction_min)) xml2::xml_set_attr(render_options, "minJunctionCoverage", as.character(igv_junction_min))
}
xml2::write_xml(session, file.path(project, "IGV", "paired_IGV.xml"))
write_vswarehouse_igv_session(file.path(project, "IGV", "paired_IGV.xml"),
                              file.path(project, "IGV", "paired_IGV_vswarehouse.xml"),
                              parse_igv_path_mappings(Sys.getenv("KGA_IGV_PATH_MAPS")))
snapshot_locus <- paste0(chrom, ":", max(1, variant$pos - 1000), "-", min(chrom_length, variant$pos + 1000))
igv_snapshot <- render_igv_snapshot(opt[["-igv-snapshot"]], file.path(project, "IGV", "paired_IGV.xml"),
                                    opt[["-g"]], project, snapshot_locus)
# Generate the report and mark completion only after successful visualisation.
candidate_ids <- unique(candidate_junctions(comparison, samples, reference$strand)$junction_id)
plot_junctions(file.path(project, "Report", "junction_counts.svg"), comparison, labels, reference$strand, display_labels = unname(report_labels), candidate_ids = candidate_ids)
plot_junctions(file.path(project, "Report", "junction_normalized.svg"), comparison, labels, reference$strand, normalized = TRUE, display_labels = unname(report_labels), candidate_ids = candidate_ids)
plot_junction_heatmaps(file.path(project, "Report", "junction_heatmaps.svg"), comparison, labels, reference$strand, display_labels = unname(report_labels), candidate_ids = candidate_ids)
if (exon_enabled) {
    manifest <- data.frame(sample = labels, bam = clipped)
    write.table(manifest, file.path(project, "Coverage", "exon_inputs.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    plot_manifest <- manifest
    plot_manifest$sample <- unname(report_labels)
    plot_manifest_path <- file.path(project, "Coverage", "exon_plot_inputs.tsv")
    write.table(plot_manifest, plot_manifest_path, sep = "\t", quote = FALSE, row.names = FALSE)
    exon_rds <- file.path(project, "Coverage", "exon_bins.rds")
    selected_records <- strsplit(reference$lines, "\t", fixed = TRUE)
    selected_lines <- vapply(selected_records, function(x) {
        if (length(x) < 9L || x[3L] != "exon") return(FALSE)
        m <- regmatches(x[9L], regexec('(?:^|;[[:space:]]*)transcript_id "([^"]+)"', x[9L], perl = TRUE))[[1L]]
        length(m) > 1L && identical(m[2L], tx)
    }, logical(1))
    selected_gtf <- file.path(project, "Coverage", "selected_transcript_exons.gtf")
    writeLines(reference$lines[selected_lines], selected_gtf)
    marked_exon_junctions <- marked_plot_junctions(comparison, samples, chrom, reference$strand)
    arc_summary <- plot_junction_arcs(file.path(project, "Report", "junction_arcs.svg"),
                                      comparison, samples, reference, tx, variant$pos)
    if (arc_summary$omitted > 0L)
        message(arc_summary$omitted, " eligible junction(s) omitted from arc figure due to 40-track limit.")
    marked_file <- file.path(project, "Coverage", "exon_marked_junctions.rds")
    saveRDS(marked_exon_junctions, marked_file)
    run_checked("conda", c("run", "--no-capture-output", "-n", "kga_exon", "Rscript",
        file.path(script_dir, "exon_counts_worker.R"), opt[["-exon-script"]], selected_gtf, gene,
        plot_manifest_path, exon_rds,
        file.path(project, "Report", "exon_bins.svg"), marked_file, tx),
        file.path(logs, "exon_counts.out"), file.path(logs, "exon_counts.err"))
    exon_data <- readRDS(exon_rds)
    if (!identical(colnames(exon_data$counts), unname(report_labels))) stop_input("Exon-count sample labels do not match.")
    colnames(exon_data$counts) <- labels
    saveRDS(exon_data, exon_rds)
    write.table(cbind(exon_data$metadata, exon_data$counts), file.path(project, "Coverage", "exon_bins.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    if (!file.exists(file.path(project, "Report", "exon_bins.svg")) ||
        file.info(file.path(project, "Report", "exon_bins.svg"))$size == 0)
        stop_input("DEXSeq exon figure was not created.")
}
run_sashimi(file.path(project, "Report", "sashimi.pdf"), clipped, labels, gene_gtf, reference, tx,
            variant$pos, start, end, logs, display_labels = unname(report_labels))
splicewiz_report <- NULL
splicewiz_plot <- NULL
if (!is.null(splicewiz_reference)) {
    splicewiz_output <- file.path(project, "SpliceWiz")
    if (!dir.create(splicewiz_output))
        stop_input("Cannot create SpliceWiz output directory: ", splicewiz_output)
    run_checked("conda", c(
        "run", "--no-capture-output", "-n", "kga_splicewiz", "Rscript",
        file.path(script_dir, "run_chek2_splicewiz.R"),
        "--project-dir", project,
        "--reference-dir", splicewiz_reference,
        "--output-dir", splicewiz_output,
        "--variant-pos", as.character(variant$pos),
        "--threads", "24"
    ), file.path(logs, "splicewiz.out"), file.path(logs, "splicewiz.err"))
    splicewiz_report_file <- file.path(splicewiz_output, "index.html")
    if (!file.exists(splicewiz_report_file) || file.info(splicewiz_report_file)$size <= 0)
        stop_input("SpliceWiz did not create its report: ", splicewiz_report_file)
    splicewiz_plot_file <- file.path(
        splicewiz_output, "plots", "chek2_coverage_all_samples.png"
    )
    if (!file.exists(splicewiz_plot_file) || file.info(splicewiz_plot_file)$size <= 0)
        stop_input("SpliceWiz did not create its combined plot: ", splicewiz_plot_file)
    splicewiz_report <- "../SpliceWiz/index.html"
    splicewiz_plot <- "../SpliceWiz/plots/chek2_coverage_all_samples.png"
}
spliceai_report <- parse_spliceai(ai_fields[8L], gene)
site_evidence <- splice_site_evidence(spliceai_report, sai, variant, chrom, reference$strand, samples, comparison, start, end)
write.table(site_evidence, file.path(project, "Report", "splice_site_evidence.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
psi_report <- NULL
psi_summary <- NULL
psi_status <- if (!psi_requested) "Ikke aktiveret." else
    "Sprunget over: PSI kræver patientprøverne nt og puro samt begge matchede pools."
if (psi_requested && !single_sample && matched_enabled &&
    identical(control_conditions, c("control_nt", "control_puro"))) {
    psi_root <- file.path(project, "PSI")
    if (!dir.create(psi_root)) stop_input("Cannot create PSI directory: ", psi_root)
    writeLines("INCOMPLETE - exploratory PSI", file.path(psi_root, "STATUS.txt"))
    run_checked("conda", c("run", "--no-capture-output", "-n", "kga_fraser", "Rscript",
        file.path(script_dir, "pilot_chek2_fraser_psi.R"), project, file.path(psi_root, "fraser")),
        file.path(logs, "psi_fraser.out"), file.path(logs, "psi_fraser.err"))
    run_checked("bash", c(file.path(script_dir, "pilot_chek2_rmats_psi.sh"), project,
        file.path(psi_root, "rmats"), gene),
        file.path(logs, "psi_rmats.out"), file.path(logs, "psi_rmats.err"))
    run_checked("Rscript", c(file.path(script_dir, "render_psi_pilot.R"),
        file.path(psi_root, "fraser"), file.path(psi_root, "rmats"),
        vcf, gene_gtf, tx, file.path(psi_root, "rapport"),
        file.path(project, "Report", "splice_site_evidence.tsv")),
        file.path(logs, "psi_report.out"), file.path(logs, "psi_report.err"))
    psi_index <- file.path(psi_root, "rapport", "index.html")
    if (!file.exists(psi_index) || file.info(psi_index)$size <= 0 ||
        !startsWith(readLines(file.path(psi_root, "rapport", "STATUS.txt"), n = 1L), "COMPLETE"))
        stop_input("PSI report incomplete: ", psi_root)
    source(file.path(script_dir, "psi_summary.R"))
    psi_summary <- read_psi_summary(psi_root, vcf, gene_gtf, tx, file.path(project, "Report"))
    writeLines("COMPLETE - exploratory PSI, not clinically validated.", file.path(psi_root, "STATUS.txt"))
    psi_report <- "../PSI/rapport/index.html"
    psi_status <- "Gennemført som eksplorativ analyse; se PSI-rapporten."
}
write_report(file.path(project, "Report", if (host_igv_pending) ".index_pending" else "index.html"), gene, opt[["-variant"]], tx, genotype,
             vep_report, spliceai_report, samples,
             do.call(rbind, depth_tables), ase, comparison, sai, igv_snapshot, bank_report, intron_report,
             reference$strand, exon_figure = exon_enabled, gene_model_summary = if (gene_models_enabled) gene_models$summary else NULL,
             site_evidence = site_evidence, clinvar_url = clinvar_search_url(chrom, variant$pos, variant$ref),
             report_aliases = report_labels, sample_ids = ids, patient_id_aliases = patient_id_aliases,
             pool_candidate_matches = pool_candidate_matches,
             matched_pool_info = if (matched_enabled) pool_info else NULL,
             full_pool_counts = full_pool_counts,
             splicewiz_report = splicewiz_report,
             splicewiz_plot = splicewiz_plot,
             psi_report = psi_report, psi_status = psi_status, psi_summary = psi_summary,
             run_details = report_run_details(project, cli_args, initial_opt, file.path(script_dir, "run_analysis.R")),
             vep_source = if (online_vep_enabled) "online" else "local")
unknown_strand <- sum(!comparison$strand %in% c("+", "-"))
writeLines(c("KGA Splice Pipeline research/validation candidate - not approved for clinical use",
             paste("Variant:", opt[["-variant"]]), paste("Gene:", gene), paste("Transcript requested:", tx),
             paste("Resolved genomic variant:", resolved_variant),
             if (single_sample && bank_enabled) paste("Single patient sample: operator-confirmed", bank_conditions, "; no nt/puro comparison.") else
             if (single_sample) "Single patient sample: treatment unknown; no nt/puro comparison." else
                 "Patient samples: first nt, second puro; verify treatment metadata.",
             paste("Region:", region), paste("VEP:", vep_status), paste("SpliceAI:", ai_status),
             if (bank_enabled) paste("Junction bank comparison:", paste(bank_conditions, collapse = ", "),
                                     "- manually approved controls; see JunctionBank.") else "Junction bank comparison: not enabled.",
             if (length(controls)) "Reference BAM contents unverified; pooled reference may include the patient." else NULL,
             if (matched_enabled) c(
                 "Matched pools: patient nt versus pool nt; patient puro versus pool puro.",
                 if (single_sample && !bank_enabled) "Unknown patient treatment: pool nt selected by default; treatment is not verified." else NULL,
                 vapply(pool_info, function(p) paste("Pool", p$condition, "possible patient ID matches:",
                     if (length(p$patient_matches)) paste(p$patient_matches, collapse = ", ") else "none; independence not proven"), character(1)),
                 "Whole-BAM pool junction counts are exported separately; primary figures use region-extracted counts.") else NULL,
             if (!is.null(intron_report)) "Exploratory intron depth: enabled; not a retention fraction." else
                 "Exploratory intron depth: not enabled.",
             if (exon_enabled) "Exploratory selected-transcript exon fragment counts: enabled; no DEU test." else
                 "Exploratory selected-transcript exon fragment counts: not enabled.",
             if (gene_models_enabled) "Exploratory StringTie gene models: enabled; see GeneModels; unvalidated." else
                 "Exploratory StringTie gene models: not enabled.",
             if (!is.null(splicewiz_report)) "SpliceWiz coverage report and combined plot: enabled; see Report/index.html and SpliceWiz/index.html." else
                 "SpliceWiz coverage report: not enabled.",
             "SpliceWiz pseudoexon analysis: not performed.",
             paste("SAI-10k-calc:", sai$status),
             paste("PSI:", psi_status),
             paste("IGV snapshot:", igv_snapshot$status, igv_snapshot$detail),
             paste("Samples with zero region reads:", if (any(region_counts == 0)) paste(labels[region_counts == 0], collapse = ", ") else "none"),
             paste("Samples with zero depth at any variant REF base:",
                   if (any(vapply(depth_tables, function(x) any(x$depth == 0), logical(1))))
                       paste(labels[vapply(depth_tables, function(x) any(x$depth == 0), logical(1))], collapse = ", ") else "none"),
             paste("Distinct junctions:", nrow(comparison)), paste("Junctions with unknown strand:", unknown_strand),
             paste("Samples with zero mapped alignments (normalization unavailable):",
                   if (any(mapped_counts == 0)) paste(labels[mapped_counts == 0], collapse = ", ") else "none"),
             "Junctions per million mapped alignments are descriptive, not PSI or a statistical comparison.",
             "Junction counts are descriptive, not PSI or a statistical comparison.",
             "Junction reference status uses exact boundaries and strand in the supplied GTF only.",
             "Zero junction reads do not exclude an event; inspect region counts, local coverage and assay sensitivity.",
             "Input quickcheck checks header and EOF only; it does not scan for internal BAM corruption.",
             "Variant depth uses samtools depth defaults; it does not establish allele-specific coverage or assay adequacy.",
             if (matched_enabled) "Pool treatment membership and independence require verification." else
                 "Controls are not assigned a treatment or assumed independent; verify metadata.",
             "Stranded bedgraphs use XS plus matching alignment strand; they exclude other reads and are not validated transcript strand.",
             "ASE is exploratory, target heterozygous SNP only; indels and other loci are not assessed.",
             "No automatic exon skipping, retention, pseudoexon, frame, NMD or clinical classification is performed.",
             "RNA sample identity, transcript relevance and genotype must be independently verified.",
             "Regtools uses XS strand tags; missing/incorrect tags can invalidate strand-dependent interpretation.",
             "Sashimipy assumes fr-firststrand and XS tags; junction plot threshold is 20 reads.",
             "IGV paths are container paths and may require translation on the IGV host."),
           file.path(project, "STATUS.txt"))
cat("\nKGA Splice Pipeline candidate results: ", project, "\nReview STATUS.txt before interpretation.\n", sep = "")
