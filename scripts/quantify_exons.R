#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(GenomicAlignments)
    library(GenomicFeatures)
    library(GenomicRanges)
    library(rtracklayer)
    library(tidyverse)
    library(DEXSeq)
    library(Rsamtools)
})

standardized_exon_counts <- function(bam_files, gtf_file, gene_id, paired = TRUE, stranded = "reverse", stringtie_gtf = NULL) {
    cat(">>> Standardized Exon Quantitation\n")
    cat("  GTF:", gtf_file, "\n")
    if (!is.null(stringtie_gtf) && file.exists(stringtie_gtf)) {
        cat("  StringTie GTF:", stringtie_gtf, "\n")
    }
    cat("  BAMs:", length(bam_files), "files\n")

    if (length(bam_files) == 1 && grepl(",", bam_files)) {
        bam_files <- strsplit(bam_files, ",")[[1]]
    }

    missing_bams <- bam_files[!file.exists(bam_files)]
    if (length(missing_bams) > 0) {
        stop("BAM files not found: ", paste(missing_bams, collapse = ", "))
    }

    gr_full <- rtracklayer::import(gtf_file)

    # Merge with StringTie GTF if provided
    if (!is.null(stringtie_gtf) && file.exists(stringtie_gtf)) {
        tryCatch(
            {
                gr_st <- rtracklayer::import(stringtie_gtf)
                cat("  Merging", length(gr_st), "StringTie features with", length(gr_full), "MOD features\n")
                gr_full <- c(gr_full, gr_st)
                cat("  Total features after merge:", length(gr_full), "\n")
            },
            error = function(e) {
                cat("  Warning: Could not load StringTie GTF:", e$message, "\n")
            }
        )
    }

    cat("  Searching for gene:", gene_id, "\n")

    gene_id_clean <- trimws(gene_id)
    gene_id_lower <- tolower(gene_id_clean)

    if (!is.null(gr_full$gene_id)) {
        exact_gene_id <- which(tolower(trimws(gr_full$gene_id)) == gene_id_lower)
        if (length(exact_gene_id) > 0) {
            cat("  Found via exact gene_id match\n")
            gr_gene <- gr_full[exact_gene_id]
        }
    }

    if (!exists("gr_gene") || length(gr_gene) == 0) {
        if (!is.null(gr_full$gene_name)) {
            exact_gene_name <- which(tolower(trimws(gr_full$gene_name)) == gene_id_lower)
            if (length(exact_gene_name) > 0) {
                cat("  Found via exact gene_name match\n")
                gr_gene <- gr_full[exact_gene_name]
            }
        }
    }

    if (!exists("gr_gene") || length(gr_gene) == 0) {
        if (!is.null(gr_full$transcript_id)) {
            tx_contains <- which(grepl(gene_id_clean, trimws(gr_full$transcript_id), ignore.case = TRUE))
            if (length(tx_contains) > 0) {
                cat("  Found via transcript_id pattern match\n")
                gr_gene <- gr_full[tx_contains]
            }
        }
    }

    if (!exists("gr_gene") || length(gr_gene) == 0) {
        partial_idx <- c()
        if (!is.null(gr_full$gene_id)) {
            partial_idx <- c(partial_idx, which(grepl(gene_id_clean, trimws(gr_full$gene_id), ignore.case = TRUE)))
        }
        if (!is.null(gr_full$gene_name)) {
            partial_idx <- c(partial_idx, which(grepl(gene_id_clean, trimws(gr_full$gene_name), ignore.case = TRUE)))
        }
        if (length(partial_idx) > 0) {
            cat("  Found via partial match\n")
            gr_gene <- gr_full[unique(partial_idx)]
        }
    }

    if (!exists("gr_gene") || length(gr_gene) == 0) {
        available_genes <- if (!is.null(gr_full$gene_id)) {
            unique(na.omit(trimws(gr_full$gene_id)))
        } else {
            c("No gene_id field in GTF")
        }
        stop("Gene not found in GTF after exhaustive search: ", gene_id_clean)
    }

    exons <- gr_gene[gr_gene$type == "exon"]

    if (length(exons) == 0) {
        stop("No exons found for gene: ", gene_id)
    }

    cat("  Creating DEXSeq exon bins...\n")

    disjoined <- GenomicRanges::disjoin(exons, with.revmap = TRUE, ignore.strand = FALSE)

    revmap <- mcols(disjoined)$revmap
    transcripts_list <- lapply(revmap, function(idx) unique(exons$transcript_id[idx]))
    gene_id_list <- vapply(revmap, function(idx) {
        gid <- unique(exons$gene_id[idx])
        if (length(gid) == 0) NA_character_ else gid[[1]]
    }, character(1))

    disjoined$transcripts <- transcripts_list
    disjoined$gene_id <- gene_id_list
    disjoined$exonic_part <- seq_along(disjoined)

    exon_bins <- disjoined
    names(exon_bins) <- paste0(coalesce(exon_bins$gene_id, gene_id_clean), ":E", sprintf("%03d", seq_along(exon_bins)))

    cat("  Counting reads in exon bins...\n")
    bam_list <- BamFileList(bam_files, yieldSize = 2e6)

    strand_mode <- switch(stranded,
        "reverse" = 2L,
        "yes" = 1L,
        "no" = 0L,
        2L
    )

    se <- summarizeOverlaps(
        features = exon_bins,
        reads = bam_list,
        mode = "Union",
        singleEnd = !paired,
        ignore.strand = (strand_mode == 0),
        preprocess.reads = if (strand_mode == 2) invertStrand else identity,
        fragments = paired
    )

    counts <- assay(se)
    colnames(counts) <- basename(bam_files) %>% sub("\\.region_full\\.bam$", "", .)

    lib_sizes <- colSums(counts)
    cpm <- sweep(counts, 2, lib_sizes / 1e6, FUN = "/")
    log2cpm <- log2(cpm + 1)

    exon_metadata <- tibble(
        bin_id = names(exon_bins),
        seqnames = as.character(seqnames(exon_bins)),
        start = start(exon_bins),
        end = end(exon_bins),
        width = width(exon_bins),
        strand = as.character(strand(exon_bins)),
        transcripts = sapply(exon_bins$transcripts, paste, collapse = ","),
        exonic_part = exon_bins$exonic_part,
        is_mod = grepl("\\.MOD\\.", transcripts)
    )

    return(list(
        counts = counts,
        cpm = cpm,
        log2cpm = log2cpm,
        metadata = exon_metadata,
        exon_bins = exon_bins
    ))
}

run_standardized_quantitation <- function(
    bam_files,
    mod_gtf_file,
    unmod_gtf_file,
    gene_id,
    spliceai_predictions = NULL,
    output_prefix,
    paired = TRUE,
    stranded = "reverse",
    stringtie_gtf = NULL) {
    cat("\nStandardized exon quantitation running...\n")

    mod_quant <- standardized_exon_counts(bam_files, mod_gtf_file, gene_id, paired, stranded, stringtie_gtf)
    cat("MOD quantitation complete\n")

    unmod_quant <- standardized_exon_counts(bam_files, unmod_gtf_file, gene_id, paired, stranded, stringtie_gtf)
    cat("UNMOD quantitation complete\n")

    cat("\nExporting results...\n")
    write_csv(mod_quant$metadata, paste0(output_prefix, "_MOD_exon_quantitation.csv"))
    write_csv(bind_cols(mod_quant$metadata %>% dplyr::select(bin_id, transcripts, start, end), as_tibble(mod_quant$cpm)), paste0(output_prefix, "_MOD_exon_cpm_matrix.csv"))

    write_csv(unmod_quant$metadata, paste0(output_prefix, "_UNMOD_exon_quantitation.csv"))
    write_csv(bind_cols(unmod_quant$metadata %>% dplyr::select(bin_id, transcripts, start, end), as_tibble(unmod_quant$cpm)), paste0(output_prefix, "_UNMOD_exon_cpm_matrix.csv"))

    exon_results <- list(
        mod = mod_quant,
        unmod = unmod_quant,
        mod_ratios = NULL
    )

    return(exon_results)
}

if (identical(sys.nframe(), 0L)) {
    args <- commandArgs(trailingOnly = TRUE)

    if (length(args) < 3) {
        cat("Usage: Rscript quantify_exons_minimal.r <bam_files_csv> <mod_gtf> <gene_id> [unmod_gtf] [output_prefix] [stringtie_gtf]\n")
        quit(status = 1)
    }

    bam_files <- args[[1]]
    mod_gtf <- args[[2]]
    gene_id <- args[[3]]
    unmod_gtf <- if (length(args) >= 4) args[[4]] else sub("\\.mod\\.gtf$", ".unmod.gtf", mod_gtf)
    output_prefix <- if (length(args) >= 5) args[[5]] else file.path(dirname(mod_gtf), gene_id)
    stringtie_gtf <- if (length(args) >= 6) args[[6]] else NULL

    results <- run_standardized_quantitation(
        bam_files = bam_files,
        mod_gtf_file = mod_gtf,
        unmod_gtf_file = unmod_gtf,
        gene_id = gene_id,
        output_prefix = output_prefix,
        paired = TRUE,
        stranded = "reverse",
        stringtie_gtf = stringtie_gtf
    )

    save(results, file = paste0(output_prefix, "_exon_quantitation.RData"))
    cat("Saved results to", paste0(output_prefix, "_exon_quantitation.RData"), "\n")
}
