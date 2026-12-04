#!/usr/bin/env Rscript
# Whole-BAM junction counts for one visual reference pool, not a bank control.
if (sys.nframe() == 0L) {
    script <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(script) != 1L) stop("Run with Rscript.")
    script_dir <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
} else {
    script_dir <- dirname(normalizePath(sys.frame(1)$ofile, mustWork = TRUE))
}
source(file.path(script_dir, "clinical_core.R"))
source(file.path(script_dir, "reference_core.R"))

count_pool_junctions <- function(args) {
    opt <- reference_options(args, c("--pool-dir", "--condition", "--bank", "--output-dir"),
                             c("--pool-dir", "--condition", "--bank", "--output-dir"))
    condition <- opt[["--condition"]]
    if (!condition %in% c("nt", "puro")) stop_reference("Condition must be nt or puro.")
    pool <- inspect_matched_pool(opt[["--pool-dir"]], condition, character())
    bank <- normalizePath(opt[["--bank"]], mustWork = TRUE)
    settings_path <- file.path(bank, "settings.rds")
    dictionary_path <- file.path(bank, "sequence_dictionary.rds")
    if (!file.exists(settings_path) || !file.exists(dictionary_path))
        stop_reference("Bank settings or sequence dictionary missing.")
    bank_files <- c(settings_path, dictionary_path)
    bank_md5 <- unname(tools::md5sum(bank_files))
    settings <- readRDS(settings_path)
    expected_args <- c("-s", "XS", "-a", "8", "-m", "50", "-M", "500000")
    tool <- Sys.which("regtools")
    if (!nzchar(tool) || !identical(unname(tools::md5sum(tool)), settings$regtools_md5) ||
        !identical(settings$regtools_args, expected_args))
        stop_reference("regtools binary or parameters differ from the bank.")
    reference_bam(pool$bam)
    info <- file.info(pool$bam)
    if (is.na(info$size) || is.na(info$mtime)) stop_reference("Cannot stat pool BAM.")
    out <- opt[["--output-dir"]]
    if (file.exists(out)) stop_reference("Output directory already exists: ", out)
    if (!dir.create(out, recursive = FALSE)) stop_reference("Cannot create output directory: ", out)
    out <- normalizePath(out, mustWork = TRUE)
    writeLines("INCOMPLETE", file.path(out, "STATUS.txt"))
    if (!dir.create(file.path(out, "Logs"))) stop_reference("Cannot create Logs directory.")
    logs <- file.path(out, "Logs")
    provenance <- file.path(out, "pool_provenance")
    if (!dir.create(provenance)) stop_reference("Cannot create pool provenance directory.")
    provenance_files <- file.path(opt[["--pool-dir"]],
                                  c("STATUS.txt", "condition.txt", "input_bams.txt", "inputs.tsv",
                                    "merge_inputs.txt", "sequence_dictionary.tsv"))
    if (any(!file.exists(provenance_files))) stop_reference("Missing pool provenance files.")
    if (!identical(readLines(provenance_files[3L], warn = FALSE),
                   readLines(provenance_files[5L], warn = FALSE)))
        stop_reference("Pool input and merge lists differ.")
    before <- unname(tools::md5sum(provenance_files))
    if (!all(file.copy(provenance_files, provenance, overwrite = FALSE)))
        stop_reference("Could not copy pool provenance.")
    if (!identical(before, unname(tools::md5sum(file.path(provenance, basename(provenance_files))))))
        stop_reference("Copied pool provenance differs from source.")
    sq <- reference_header(pool$bam, file.path(logs, "input"))
    if (!identical(sq, readRDS(dictionary_path)) ||
        !identical(sq, readLines(provenance_files[6L], warn = FALSE)))
        stop_reference("Pool sequence dictionary differs from bank or pool provenance.")
    bed <- file.path(out, "junctions.bed")
    reference_run("regtools", c("junctions", "extract", expected_args, pool$bam),
                  bed, file.path(logs, "regtools.err"))
    after <- file.info(pool$bam)
    if (is.na(after$size) || is.na(after$mtime) || after$size != info$size ||
        as.numeric(after$mtime) != as.numeric(info$mtime))
        stop_reference("Pool BAM changed during extraction.")
    if (!identical(before, unname(tools::md5sum(provenance_files))) ||
        !identical(bank_md5, unname(tools::md5sum(bank_files))) ||
        !identical(unname(tools::md5sum(tool)), settings$regtools_md5))
        stop_reference("Pool provenance, bank settings or regtools changed during extraction.")
    verified_pool <- inspect_matched_pool(opt[["--pool-dir"]], condition, character())
    if (!identical(pool$input_list_md5, verified_pool$input_list_md5) ||
        !identical(pool$bam, verified_pool$bam))
        stop_reference("Pool identity or input list changed during extraction.")
    junctions <- read_reference_bed(bed)
    if (!nrow(junctions)) stop_reference("Pool has no junctions; investigate before accepting output.")
    contigs <- sub("^SN:([^\t]+)\t.*$", "\\1", sq)
    if (any(!junctions$chrom %in% contigs)) stop_reference("Junction contig missing from BAM header.")
    inventory <- data.frame(chrom = character(), filename = character(), md5 = character())
    for (chrom in unique(junctions$chrom)) {
        filename <- sprintf("chrom_%05d.rds", match(chrom, contigs))
        saveRDS(junctions[junctions$chrom == chrom, , drop = FALSE],
                file.path(out, filename), compress = TRUE)
        inventory <- rbind(inventory, data.frame(chrom = chrom, filename = filename,
            md5 = unname(tools::md5sum(file.path(out, filename)))))
    }
    saveRDS(inventory, file.path(out, "inventory.rds"))
    saveRDS(list(condition = condition, pool_bam = pool$bam, size = info$size,
                 modified = as.numeric(info$mtime), input_list_md5 = pool$input_list_md5,
                 bank = bank, reference_id = settings$reference_id,
                 bank_settings_md5 = bank_md5[1L], bank_dictionary_md5 = bank_md5[2L],
                 regtools_path = normalizePath(tool), regtools_md5 = settings$regtools_md5,
                 regtools_args = expected_args,
                 bed_md5 = unname(tools::md5sum(bed)), junctions = nrow(junctions)),
            file.path(out, "metadata.rds"))
    writeLines(c("COMPLETE - pooled junction counts; research/validation only.",
                 "This pool is not an individual control or biological replicate.",
                 "Input identities and treatment membership require independent verification.",
                 "BAM size and modification time checks do not prove full integrity.",
                 "Pipeline integration and equivalence to summed individual counts are not yet validated."),
               file.path(out, "STATUS.txt"))
    cat("Pool junction counts ready: ", out, "\n", sep = "")
}

if (sys.nframe() == 0L) count_pool_junctions(commandArgs(trailingOnly = TRUE))
