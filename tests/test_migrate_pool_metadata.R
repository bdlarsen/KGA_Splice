#!/usr/bin/env Rscript
script <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", script[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "migrate_pool_metadata.R"))

tmp <- tempfile("migration_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
old_pools <- file.path(tmp, "old_pools")
old_counts <- file.path(tmp, "old_counts")
target <- file.path(tmp, "target")
new_pools <- file.path(target, "pools", "reads")
new_counts <- file.path(target, "pools", "junction_counts")
for (directory in c(old_pools, old_counts, new_pools, new_counts))
    dir.create(directory, recursive = TRUE)

for (condition in c("nt", "puro")) {
    p <- file.path(old_pools, condition)
    cdir <- file.path(old_counts, condition)
    dir.create(p)
    dir.create(cdir)
    writeLines(c("COMPLETE - visual reference only;",
                 "Merge only: inputs were not subsampled or filtered"), file.path(p, "STATUS.txt"))
    writeLines(condition, file.path(p, "condition.txt"))
    writeLines("/synthetic/input.bam", file.path(p, "input_bams.txt"))
    writeLines(c("input_bam\tcondition\tsampled_fraction",
                 paste("/synthetic/input.bam", condition, "1", sep = "\t")), file.path(p, "inputs.tsv"))
    bam <- file.path(p, paste0("reference_", condition, ".bam"))
    writeLines("synthetic bam", bam)
    writeLines("index", paste0(bam, ".bai"))
    pool <- inspect_matched_pool(p, condition, character())
    dat <- data.frame(chrom = "chr1", start = 10L, end = 20L, strand = "+", reads = 5)
    chrom_file <- file.path(cdir, "chrom_00001.rds")
    saveRDS(dat, chrom_file)
    saveRDS(data.frame(chrom = "chr1", filename = basename(chrom_file),
                       md5 = unname(tools::md5sum(chrom_file))), file.path(cdir, "inventory.rds"))
    info <- file.info(bam)
    saveRDS(list(condition = condition, pool_bam = pool$bam, size = info$size,
                 modified = as.numeric(info$mtime), input_list_md5 = pool$input_list_md5),
            file.path(cdir, "metadata.rds"))
    writeLines("COMPLETE - pooled junction counts;", file.path(cdir, "STATUS.txt"))
    stopifnot(file.copy(p, new_pools, recursive = TRUE),
              file.copy(cdir, new_counts, recursive = TRUE))
}

run_pool_metadata_migration(c("check", old_pools, old_counts, target))
old_meta <- readRDS(file.path(old_counts, "nt", "metadata.rds"))
run_pool_metadata_migration(c("relocate", old_pools, old_counts, target))
new_meta <- readRDS(file.path(new_counts, "nt", "metadata.rds"))
stopifnot(identical(old_meta, readRDS(file.path(new_counts, "nt", "metadata.original.rds"))),
          identical(old_meta, readRDS(file.path(old_counts, "nt", "metadata.rds"))),
          identical(new_meta$pool_bam, normalizePath(file.path(new_pools, "nt", "reference_nt.bam"),
                                                     mustWork = TRUE)),
          !identical(new_meta$pool_bam, old_meta$pool_bam))

stale_meta <- new_meta
stale_meta$pool_bam <- "/stale/path/reference_nt.bam"
stale_meta$modified <- 1
saveRDS(stale_meta, file.path(new_counts, "nt", "metadata.rds"))
run_pool_metadata_migration(c("rebind", new_pools, new_counts, target))
rebound_meta <- readRDS(file.path(new_counts, "nt", "metadata.rds"))
stopifnot(identical(rebound_meta$pool_bam,
                    normalizePath(file.path(new_pools, "nt", "reference_nt.bam"),
                                  mustWork = TRUE)),
          identical(rebound_meta$input_list_md5, new_meta$input_list_md5),
          identical(old_meta, readRDS(file.path(new_counts, "nt", "metadata.original.rds"))))

file <- file.path(old_counts, "puro", "chrom_00001.rds")
writeLines("corrupt", file)
err <- tryCatch({ run_pool_metadata_migration(c("check", old_pools, old_counts, target)); NULL },
                error = identity)
stopifnot(inherits(err, "error"), grepl("checksum mismatch", conditionMessage(err), fixed = TRUE))
cat("Pool metadata migration tests passed\n")
