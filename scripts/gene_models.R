run_gene_models <- function(project, reference_gtf, reference_lines, bams, labels,
                            patient_count, junctions, variant, logs) {
    attributes <- vapply(strsplit(reference_lines, "\t", fixed = TRUE), `[`, "", 9L)
    gene_ids <- unique(unlist(lapply(attributes, function(x) {
        hit <- regmatches(x, regexec('(?:^|;[[:space:]]*)gene_id "([^"]+)"', x, perl = TRUE))[[1L]]
        if (length(hit) == 2L) hit[2L] else character()
    }), use.names = FALSE))
    if (!length(gene_ids)) stop_input("Gene model reference has no gene_id.")
    if (length(bams) != length(labels) || patient_count < 1L || patient_count > length(labels))
        stop_input("Invalid gene model sample inputs.")
    output <- file.path(project, "GeneModels")
    if (!dir.create(output)) stop_input("Cannot create gene model output directory.")
    version_file <- file.path(output, "versions.txt")
    run_checked("conda", c("run", "--no-capture-output", "-n", "kga_gene_model",
                           "bash", "-c",
                           "set -e; stringtie --version; gffcompare --version; gffread --version; samtools --version"),
                version_file, file.path(logs, "gene_model_versions.err"))
    tracks <- list()
    summaries <- list()
    for (i in seq_along(bams)) {
        prefix <- file.path(output, labels[i])
        assembly <- paste0(prefix, ".assembly.gtf")
        base_args <- c("run", "--no-capture-output", "-n", "kga_gene_model")
        run_checked("conda", c(base_args, "stringtie", bams[i], "-G", reference_gtf,
            "-o", assembly, "-l", paste0("kga_", i), "--rf", "-N", "--conservative",
            "-a", "10", "-j", "10", "-f", "0.01", "-p", "2"),
            file.path(logs, paste0(labels[i], "_stringtie.out")),
            file.path(logs, paste0(labels[i], "_stringtie.err")))
        if (!file.exists(assembly)) stop_input("StringTie did not produce an assembly for ", labels[i])
        has_models <- any(grepl("\ttranscript\t", readLines(assembly, warn = FALSE), fixed = TRUE))
        if (!has_models) {
            summaries[[i]] <- data.frame(sample = labels[i], models = 0L,
                                        candidates = if (i <= patient_count) 0L else NA_integer_)
            next
        }
        compare <- paste0(prefix, ".compare")
        run_checked("conda", c(base_args, "gffcompare", "-r", reference_gtf, "-o", compare, assembly),
                    file.path(logs, paste0(labels[i], "_gffcompare.out")),
                    file.path(logs, paste0(labels[i], "_gffcompare.err")))
        extended <- paste0(prefix, ".extended.bed")
        run_checked("conda", c(base_args, "gffread", assembly, "--bed", "-o", extended),
                    file.path(logs, paste0(labels[i], "_gffread.out")),
                    file.path(logs, paste0(labels[i], "_gffread.err")))
        if (!file.exists(extended) || file.info(extended)$size == 0L)
            stop_input("gffread did not produce BED models for ", labels[i])
        bed <- read.delim(extended, header = FALSE, colClasses = "character",
                          quote = "", comment.char = "", check.names = FALSE)
        if (ncol(bed) < 12L) stop_input("gffread output has fewer than 12 BED columns.")
        bed <- bed[, seq_len(12L), drop = FALSE]
        tmap <- paste0(compare, ".", basename(assembly), ".tmap")
        mapping <- read.delim(tmap, colClasses = "character", quote = "",
                              comment.char = "", check.names = FALSE)
        # Validate BED structure and mapping for controls too; only patient candidates are selected.
        screen <- screen_gene_models(bed, mapping, junctions, labels[i], gene_ids,
            variant_start = variant$pos, variant_end = variant$pos + nchar(variant$ref) - 1L)
        raw <- paste0(prefix, ".raw_unvalidated.bed")
        write.table(bed, raw, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
        tracks[[length(tracks) + 1L]] <- list(path = raw, name = paste(labels[i], "raw StringTie - unvalidated"),
                                              sample = labels[i], type = "raw")
        count <- NA_integer_
        if (i <= patient_count) {
            write.table(screen, paste0(prefix, ".screen.tsv"), sep = "\t", quote = FALSE,
                        row.names = FALSE, na = "NA")
            candidates <- bed[match(screen$model_id[screen$status == "candidate_unvalidated"], bed[[4L]]), , drop = FALSE]
            count <- nrow(candidates)
            if (count) {
                path <- paste0(prefix, ".candidate_unvalidated.bed")
                write.table(candidates, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
                tracks[[length(tracks) + 1L]] <- list(path = path, name = paste(labels[i], "candidate models - unvalidated"),
                                                      sample = labels[i], type = "candidate")
            }
        }
        summaries[[i]] <- data.frame(sample = labels[i], models = nrow(bed), candidates = count)
    }
    summary <- do.call(rbind, summaries)
    write.table(summary, file.path(output, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    writeLines(c("Exploratory short-read assemblies; models and thresholds are not clinically validated.",
        "Each sample is assembled independently; treatments are not replicates.",
        "StringTie --rf -N --conservative -a 10 -j 10 -f 0.01 -p 2; verify library strand.",
        "Candidate: gffcompare class j, reference gene, all junctions supported by patient reads,",
        "at least one supported junction absent from gene annotation; 20 reads per junction,",
        "or 10 reads if an intron boundary is within 250 bp of the variant REF interval.",
        "These rules do not validate intron retention, pseudoexons or full-length connectivity.",
        "Only patients are screened; control candidate counts are NA (not screened).",
        "No candidate BED/IGV track is created when no model passes; raw models remain unvalidated.",
        "SpliceWiz pseudoexon analysis was not performed."), file.path(output, "README.txt"))
    list(tracks = tracks, summary = summary)
}
