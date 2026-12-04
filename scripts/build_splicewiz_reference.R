#!/usr/bin/env Rscript

parse_args <- function(args) {
    if (identical(args, "--help") || identical(args, "-h")) {
        cat(
            "Usage: Rscript build_splicewiz_reference.R --fasta FASTA",
            "--gtf GTF --output-dir EMPTY_REFERENCE_DIR\n"
        )
        return(NULL)
    }
    if (!length(args) || length(args) %% 2L != 0L)
        stop("Arguments must be supplied as --option value pairs.", call. = FALSE)

    options <- list()
    for (i in seq.int(1L, length(args), by = 2L)) {
        key <- args[[i]]
        if (!key %in% c("--fasta", "--gtf", "--output-dir"))
            stop("Unknown option: ", key, call. = FALSE)
        if (!is.null(options[[key]]))
            stop("Option supplied more than once: ", key, call. = FALSE)
        options[[key]] <- args[[i + 1L]]
    }
    required <- c("--fasta", "--gtf", "--output-dir")
    missing <- required[vapply(required, function(key) is.null(options[[key]]), logical(1))]
    if (length(missing))
        stop("Missing required options: ", paste(missing, collapse = ", "),
             call. = FALSE)
    options
}

build_reference <- function(config) {
    fasta <- normalizePath(config[["--fasta"]], mustWork = TRUE)
    gtf <- normalizePath(config[["--gtf"]], mustWork = TRUE)
    output_dir <- config[["--output-dir"]]
    parent <- dirname(output_dir)
    if (!dir.exists(parent))
        stop("Reference parent directory does not exist: ", parent, call. = FALSE)
    if (!dir.exists(output_dir) && !dir.create(output_dir))
        stop("Cannot create reference directory: ", output_dir, call. = FALSE)
    if (length(list.files(output_dir, all.files = TRUE, no.. = TRUE)))
        stop("Reference directory must be empty; refusing to overwrite: ",
             output_dir, call. = FALSE)

    if (!requireNamespace("SpliceWiz", quietly = TRUE))
        stop("SpliceWiz is not installed in this R environment.", call. = FALSE)
    if (as.character(utils::packageVersion("SpliceWiz")) != "1.12.0")
        stop("SpliceWiz 1.12.0 is required for this reference workflow.",
             call. = FALSE)

    output_dir <- normalizePath(output_dir, mustWork = TRUE)
    message("Building SpliceWiz reference from the supplied FASTA and GTF.")
    SpliceWiz::buildRef(
        reference_path = output_dir,
        fasta = fasta,
        gtf = gtf,
        genome_type = ""
    )
    reference_file <- file.path(output_dir, "SpliceWiz.ref.gz")
    if (!file.exists(reference_file) || file.info(reference_file)$size <= 0)
        stop("SpliceWiz reference was not created: ", reference_file, call. = FALSE)

    writeLines(
        c(
            "reference_status=COMPLETE",
            "spliceWiz_version=1.12.0",
            paste0("fasta=", fasta),
            paste0("gtf=", gtf),
            "genome_type= (no bundled genome-specific exclusion resources)"
        ),
        file.path(output_dir, "build_manifest.txt")
    )
    message("SpliceWiz reference created: ", reference_file)
}

if (sys.nframe() == 0L) {
    config <- parse_args(commandArgs(trailingOnly = TRUE))
    if (!is.null(config))
        build_reference(config)
}
