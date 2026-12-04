args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "gene_model_screen.R"))
source(file.path(base, "scripts", "gene_models.R"))
tmp <- tempfile("gene_models_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
logs <- file.path(tmp, "Logs")
dir.create(logs)
stop_input <- function(...) stop(..., call. = FALSE)
mock_no_models <- FALSE
mock_fail <- FALSE
run_checked <- function(command, args, stdout, stderr) {
    stopifnot(command == "conda", args[4L] == "kga_gene_model")
    writeLines("", stdout)
    writeLines("", stderr)
    tool <- args[5L]
    if (mock_fail && tool == "stringtie") stop("simulated StringTie failure")
    if (tool == "stringtie") {
        path <- args[which(args == "-o") + 1L]
        writeLines(if (mock_no_models) "# no models" else
            'chr17\tmock\ttranscript\t1\t25\t.\t+\t.\tgene_id "x"; transcript_id "candidate";', path)
    } else if (tool == "gffcompare") {
        prefix <- args[which(args == "-o") + 1L]
        assembly <- tail(args, 1L)
        writeLines(c("ref_gene_id\tref_id\tclass_code\tqry_id",
                     "GENE\tNM_1.1\tj\tcandidate"),
                   paste0(prefix, ".", basename(assembly), ".tmap"))
    } else if (tool == "gffread") {
        writeLines("chr17\t0\t25\tcandidate\t0\t+\t0\t25\t0\t3\t5,5,5,\t0,10,20,\tmetadata",
                   args[which(args == "-o") + 1L])
    } else stopifnot(tool == "bash")
}
reference <- 'chr17\ttest\texon\t1\t5\t.\t+\t.\tgene_id "GENE"; transcript_id "NM_1.1";'
junctions <- data.frame(chrom = "chr17", intron_start_0 = c(5, 15),
    intron_end_0 = c(10, 20), strand = "+", junction_id = c("J1", "J2"),
    reference_status = c("selected_transcript", "not_in_gene_annotation"),
    patient_nt = c(20, 10), patient_puro = c(20, 9), control_1 = c(20, 20),
    check.names = FALSE)
result <- run_gene_models(tmp, "reference.gtf", reference,
    c("nt.bam", "puro.bam", "control.bam"), c("patient_nt", "patient_puro", "control_1"),
    2L, junctions, list(pos = 270L, ref = "A"), logs)
stopifnot(nrow(result$summary) == 3L, identical(result$summary$candidates, c(1L, 0L, NA_integer_)),
          length(result$tracks) == 4L,
          identical(vapply(result$tracks, `[[`, "", "sample"), c("patient_nt", "patient_nt", "patient_puro", "control_1")),
          identical(vapply(result$tracks, `[[`, "", "type"), c("raw", "candidate", "raw", "raw")),
          file.exists(file.path(tmp, "GeneModels", "patient_nt.candidate_unvalidated.bed")),
          !file.exists(file.path(tmp, "GeneModels", "patient_puro.candidate_unvalidated.bed")),
          !file.exists(file.path(tmp, "GeneModels", "control_1.candidate_unvalidated.bed")))
bed <- read.delim(file.path(tmp, "GeneModels", "patient_nt.raw_unvalidated.bed"), header = FALSE)
stopifnot(ncol(bed) == 12L)
empty_project <- file.path(tmp, "empty")
dir.create(empty_project)
mock_no_models <- TRUE
empty <- run_gene_models(empty_project, "reference.gtf", reference, "nt.bam", "patient_nt",
                         1L, junctions, list(pos = 270L, ref = "A"), logs)
stopifnot(length(empty$tracks) == 0L, empty$summary$models == 0L, empty$summary$candidates == 0L)
fail_project <- file.path(tmp, "fail")
dir.create(fail_project)
mock_fail <- TRUE
err <- try(run_gene_models(fail_project, "reference.gtf", reference, "nt.bam", "patient_nt",
                           1L, junctions, list(pos = 270L, ref = "A"), logs), silent = TRUE)
stopifnot(inherits(err, "try-error"), grepl("simulated StringTie failure", as.character(err), fixed = TRUE))
cat("Gene model orchestration tests passed (mock tools)\n")
