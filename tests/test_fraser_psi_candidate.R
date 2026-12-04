#!/usr/bin/env Rscript

if (as.character(utils::packageVersion("FRASER")) != "2.6.1")
    stop("Expected FRASER 2.6.1")
library(FRASER)
library(BiocParallel)

run_test <- function() {
work <- tempfile("fraser_psi_fixture_")
if (!dir.create(work)) stop("Unable to create synthetic test directory")
old <- setwd(work)
on.exit({ setwd(old); unlink(work, recursive = TRUE) }, add = TRUE)

register(SerialParam())
fds <- createTestFraserSettings()
fds <- countRNAData(fds, BPPARAM = SerialParam())
fds <- calculatePSIValues(fds, types = c("psi5", "psi3"), BPPARAM = SerialParam())

for (type in c("psi5", "psi3")) {
    numerator <- as.matrix(K(fds, type))
    denominator <- as.matrix(N(fds, type))
    observed <- as.matrix(assay(fds, type = "j", type))
    stopifnot(identical(dim(numerator), dim(denominator)),
              identical(dim(numerator), dim(observed)))
    supported <- is.finite(numerator) & is.finite(denominator) & denominator > 0
    if (!any(supported)) stop("No supported junctions in the FRASER test data")
    if (any(numerator[supported] > denominator[supported]))
        stop("Numerator exceeds denominator")
    expected <- numerator[supported] / denominator[supported]
    if (any(!is.finite(observed[supported])) ||
        any(abs(observed[supported] - expected) > 1e-8))
        stop(type, " differs from K/N for supported junctions")
    cat(type, ": verified ", sum(supported), " supported junction/sample values\n", sep = "")
    cat(type, ": zero-denominator entries: ", sum(denominator == 0, na.rm = TRUE),
        "; these must be reported as unavailable by the pipeline\n", sep = "")
}
cat("FRASER PSI count/denominator test passed; no outlier model was fitted.\n")
}
run_test()
