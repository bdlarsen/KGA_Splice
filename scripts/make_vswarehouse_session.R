#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run with Rscript scripts/make_vswarehouse_session.R.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
source(file.path(script_dir, "clinical_core.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) %% 2L)
    stop("Usage: make_vswarehouse_session.R INPUT OUTPUT [SOURCE DESTINATION ...]", call. = FALSE)
input <- args[1L]
output <- args[2L]
mapping_args <- args[-c(1L, 2L)]
mappings <- if (!length(mapping_args)) {
    list(list(source = "/drift", destination = "/home/ghuser/Workspace/drift"))
} else {
    lapply(seq.int(1L, length(mapping_args), by = 2L), function(i)
        list(source = mapping_args[i], destination = mapping_args[i + 1L]))
}
if (file.exists(output)) stop("Output already exists: ", output, call. = FALSE)
write_vswarehouse_igv_session(input, output, mappings)
