# Read one chromosome from whole-BAM pool counts without modifying source data.
read_pool_counts_region <- function(directory, pool, chrom, start, end) {
    if (!is.list(pool) || is.null(pool$bam) || is.null(pool$condition) ||
        is.null(pool$input_list_md5) || !pool$condition %in% c("nt", "puro"))
        stop_input("Invalid pool preflight result.")
    if (length(chrom) != 1L || is.na(chrom) || !nzchar(chrom) ||
        length(start) != 1L || length(end) != 1L ||
        !is.finite(start) || !is.finite(end) || start < 1 || start > end ||
        start != floor(start) || end != floor(end))
        stop_input("Invalid pool count region.")
    if (!dir.exists(directory)) stop_input("Pool junction count directory not found: ", directory)
    paths <- file.path(directory, c("STATUS.txt", "metadata.rds", "inventory.rds"))
    if (any(!file.exists(paths))) stop_input("Pool junction count metadata missing: ", directory)
    status <- readLines(paths[1L], warn = FALSE)
    if (!length(status) || !startsWith(status[1L], "COMPLETE - pooled junction counts;"))
        stop_input("Pool junction count output is incomplete: ", directory)
    meta <- readRDS(paths[2L])
    inv <- readRDS(paths[3L])
    bam_info <- file.info(pool$bam)
    if (!is.list(meta) || !identical(meta$condition, pool$condition) ||
        !identical(meta$pool_bam, pool$bam) ||
        !identical(meta$input_list_md5, pool$input_list_md5) ||
        length(meta$size) != 1L || length(meta$modified) != 1L ||
        is.na(bam_info$size) || is.na(bam_info$mtime) ||
        !identical(as.numeric(meta$size), as.numeric(bam_info$size)) ||
        !identical(as.numeric(meta$modified), as.numeric(bam_info$mtime)))
        stop_input("Pool junction counts do not match the current pool BAM or input list.")
    if (!is.data.frame(inv) || !nrow(inv) || !all(c("chrom", "filename", "md5") %in% names(inv)) ||
        anyNA(inv[c("chrom", "filename", "md5")]) || anyDuplicated(inv$chrom) ||
        any(!nzchar(inv$chrom)) || anyDuplicated(inv$filename) ||
        any(!grepl("^chrom_[0-9]+\\.rds$", inv$filename)) ||
        any(!grepl("^[0-9a-f]{32}$", inv$md5)))
        stop_input("Invalid pool junction inventory: ", directory)
    if (any(!file.exists(file.path(directory, inv$filename))))
        stop_input("Pool chromosome counts missing from inventory: ", directory)
    empty <- data.frame(chrom = character(), start = integer(), end = integer(),
                        strand = character(), reads = numeric())
    row <- match(chrom, inv$chrom)
    if (is.na(row)) return(empty)
    file <- file.path(directory, inv$filename[row])
    if (!file.exists(file) || !identical(unname(tools::md5sum(file)), inv$md5[row]))
        stop_input("Pool chromosome counts missing or checksum mismatch: ", file)
    dat <- readRDS(file)
    cols <- c("chrom", "start", "end", "strand", "reads")
    if (!is.data.frame(dat) || !all(cols %in% names(dat)) || anyNA(dat[cols]) ||
        any(dat$chrom != chrom) || any(!dat$strand %in% c("+", "-", ".", "*", "?")) ||
        !is.numeric(dat$start) || !is.numeric(dat$end) || !is.numeric(dat$reads) ||
        any(!is.finite(dat$start)) || any(!is.finite(dat$end)) || any(!is.finite(dat$reads)) ||
        any(dat$start < 0 | dat$end <= dat$start | dat$reads < 0) ||
        any(dat$start != floor(dat$start) | dat$end != floor(dat$end) | dat$reads != floor(dat$reads)) ||
        anyDuplicated(dat[c("chrom", "start", "end", "strand")]))
        stop_input("Invalid pool chromosome junction counts: ", file)
    dat[dat$end > start - 1L & dat$start < end, cols, drop = FALSE]
}
