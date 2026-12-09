#!/usr/bin/env Rscript
args <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", args[1L]), mustWork = TRUE)))
source(file.path(base, "scripts", "clinical_core.R"))
source(file.path(base, "scripts", "report_core.R"))
expect_error <- function(expr, expected) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(error) || !grepl(expected, conditionMessage(error), fixed = TRUE)) stop("Expected error: ", expected)
}
tmp <- tempfile("report_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
dir.create(file.path(tmp, "SpliceWiz", "plots"), recursive = TRUE)
file.create(file.path(tmp, "SpliceWiz", "plots", "chek2_coverage_all_samples.png"))
vep <- file.path(tmp, "vep.vcf")
writeLines(c('##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: SYMBOL|Consequence|Feature|HGVSc|IMPACT">',
             '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
             'chr17\t150\t.\tA\tG\t.\t.\tCSQ=GENE|other|NM_2.1|x|LOW,GENE|splice_donor_variant|NM_1.1|c.4+1A>G|HIGH'), vep)
v <- parse_vep(vep, "GENE", "NM_1.1")
stopifnot(nrow(v) == 1L, v$Consequence == "splice_donor_variant", v$HGVSc == "c.4+1A>G",
          parse_vep(vep, "GENE", "NM_missing")$status == "Selected transcript not annotated by VEP")
online <- file.path(tmp, "VEP_Online")
dir.create(online)
online_row <- setNames(
    as.data.frame(matrix(c(
        "annotation_present", "NM_1.1", "splice_donor_variant", "HIGH",
        "c.4+1A>G", "not provided", "not provided", "not provided", "GENE",
        rep("not provided", 11L)
    ), nrow = 1L), stringsAsFactors = FALSE),
    c("status", "Feature", "Consequence", "IMPACT", "HGVSc", "HGVSp", "EXON", "INTRON",
      "gene_symbol", "gene_id", "biotype", "canonical", "strand", "protein_start",
      "protein_end", "amino_acids", "codons", "existing_variation",
      "clinical_significance", "most_severe_consequence"))
write.table(online_row, file.path(online, "annotations.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
writeLines("[{}]", file.path(online, "response.json"))
writeLines('{"assembly":"GRCh38"}', file.path(online, "provenance.json"))
online_parsed <- parse_online_vep(online, "GENE", "NM_1.1")
stopifnot(nrow(online_parsed) == 1L,
          online_parsed$Consequence == "splice_donor_variant")
ai <- parse_spliceai("SpliceAI=G|GENE|0.02|0|1|0.5|-12|0|3|2", "GENE")
stopifnot(ai$DS_DG == "1", ai$DP_DG == "3",
          parse_spliceai(".", "GENE")$status == "SpliceAI annotation unavailable")
expect_error(parse_spliceai("SpliceAI=G|GENE|0.1", "GENE"), "Invalid SpliceAI")
clinvar <- clinvar_search_url("chr17", 150L, "AC")
stopifnot(grepl("https://www.ncbi.nlm.nih.gov/clinvar/?term=", clinvar, fixed = TRUE),
          utils::URLdecode(sub("^.*term=", "", clinvar)) == "17[chr] AND 150:151[chrpos38]")
expect_error(clinvar_search_url("chr17&x", 150L, "A"), "Invalid variant coordinates")
asefile <- file.path(tmp, "counts.csv")
writeLines(c("contig,position,refAllele,altAllele,refCount,altCount",
             "chr17,150,A,G,3,2"), asefile)
ase <- read_ase_counts(asefile, "chr17", 150L, "A", "G")
stopifnot(ase$status == "low_depth_exploratory", ase$total == 5, ase$fraction == 0.4)
writeLines(c("contig,position,refAllele,altAllele,refCount,altCount",
             "chr19,51024634,C,T,12,8"), asefile)
ase_t <- read_ase_counts(asefile, "chr19", 51024634L, "C", "T")
stopifnot(ase_t$status == "counts_available_exploratory", ase_t$ref == 12,
          ase_t$alt == 8, ase_t$fraction == 0.4)
writeLines(c("contig,position,refAllele,altAllele,refCount,altCount",
             "chr17,150,A,G,3,2"), asefile)
expect_error(read_ase_counts(asefile, "chr17", 151L, "A", "G"), "variant mismatch")
writeLines(c("contig,position,refAllele,altAllele,refCount,altCount", "chr17,150,A,G,0,0"), asefile)
stopifnot(read_ase_counts(asefile, "chr17", 150L, "A", "G")$status == "zero_informative_reads")
for (value in c("Inf", "NA", "-1", "1.5")) {
    writeLines(c("contig,position,refAllele,altAllele,refCount,altCount",
                 paste0("chr17,150,A,G,", value, ",1")), asefile)
    expect_error(read_ase_counts(asefile, "chr17", 150L, "A", "G"), "Invalid ASE counts")
}
writeLines(c("contig,position,refAllele,altAllele,refCount,altCount", "chr17,NA,A,G,1,1"), asefile)
expect_error(read_ase_counts(asefile, "chr17", 150L, "A", "G"), "variant mismatch")
writeLines(c("contig,position,refAllele,altAllele,refCount,altCount",
             "chr17,150,A,G,1,1", "chr17,150,A,G,1,1"), asefile)
expect_error(read_ase_counts(asefile, "chr17", 150L, "A", "G"), "multiple records")
writeLines("contig,position,refAllele,altAllele,refCount,altCount", asefile)
stopifnot(read_ase_counts(asefile, "chr17", 150L, "A", "G")$status == "not_reported_by_ASEReadCounter")
stopifnot(html_escape("<&\"") == "&lt;&amp;&quot;")
stopifnot(identical(sashimi_labels(c("Patient nt", "Patient puro", "Ctl 1")),
                    c("Patient_nt", "Patient_puro", "Ctl_1")))
expect_error(sashimi_labels(c("Patient nt", "Patient_nt")), "collide")
expect_error(sashimi_labels(c("Patient", "")), "must not be empty")
sample_fixture <- data.frame(label = c("ID1_nt", "ID2_puro", "control_1", "control_2"),
                             condition = c("nt", "puro", "control_unspecified", "control_unspecified"))
aliases <- report_sample_labels(sample_fixture)
stopifnot(identical(unname(aliases), c("Patient nt", "Patient puro", "Ctl 1", "Ctl 2")),
          identical(unname(report_sample_labels(sample_fixture[c(1L, 3L), ])), c("Patient", "Ctl 1")))
expect_error(report_sample_labels(rbind(sample_fixture[1L, ], sample_fixture[1L, ])), "Invalid sample labels")
display_fixture <- data.frame(patient_sample = "ID1_nt", control_sample = "bank-a",
    person_id = "private-person", reference_samples = "control_1, control_2",
    other = "ID1_nt in free text", check.names = FALSE)
display_copy <- report_display_data(display_fixture, aliases, c("bank-a" = "Bank Ctl 1"))
stopifnot(display_copy$patient_sample == "Patient nt", display_copy$control_sample == "Bank Ctl 1",
          display_copy$reference_samples == "Ctl 1, Ctl 2", !"person_id" %in% names(display_copy),
          display_copy$other == "ID1_nt in free text", display_fixture$person_id == "private-person")
colliding <- data.frame(role = c("patient", "control"), sample_id = c("ID1_nt", "ID1_nt"))
stopifnot(identical(report_display_data(colliding, aliases, c("ID1_nt" = "Bank Ctl 1"))$sample_id,
                    c("Patient nt", "Bank Ctl 1")))
stopifnot(report_display_data(data.frame(patient_sample = "ID1_nt"), aliases,
    patient_aliases = c("ID1_nt" = "Patient puro"))$patient_sample == "Patient puro")
expect_error(report_display_data(data.frame(sample = "unmapped"), aliases), "Missing report display label")
provenance_dir <- file.path(tmp, "provenance")
dir.create(provenance_dir)
direct <- report_run_details(provenance_dir, c("-gene", "a'b"), list("-gene" = "a'b", "-unused" = NULL), "script.R")
stopifnot(direct$server == "Ikke tilgængelig", grepl("Rscript", direct$command, fixed = TRUE),
          "unknown" %in% direct$parameters$Værdi)
dir.create(file.path(provenance_dir, "tmp"))
writeLines(c("Server: host&one", "Image: image:tag", "Image-ID: sha256:abc", "Invocation type: no",
             "Original invocation: bash script", "Reconstructed launcher command: bash script --gene GENE"),
           file.path(provenance_dir, "tmp", "report_provenance.txt"))
launcher_info <- report_run_details(provenance_dir, character(), list("-gene" = "GENE"), "script.R")
stopifnot(launcher_info$server == "host&one", launcher_info$image_id == "sha256:abc",
          launcher_info$command == "bash script --gene GENE")
writeLines("Server: host", file.path(provenance_dir, "tmp", "report_provenance.txt"))
expect_error(report_run_details(provenance_dir, character(), list(), "script.R"), "Invalid launcher report provenance")
stopifnot(report_value(0.123456789) == "0.1235", report_value(1e-8) == "<0.0001",
          report_value(-1e-8) == ">-0.0001",
          report_value("001.123456") == "001.123456",
          grepl("0.1235", html_table(data.frame(value = 0.123456789)), fixed = TRUE),
          !grepl("0.123456789", html_scroll_table(data.frame(value = 0.123456789), "test"), fixed = TRUE))
formatted_score <- html_table(data.frame(DS_AG = "0.1999999"), score_columns = "DS_AG")
stopifnot(grepl("0.2", formatted_score, fixed = TRUE),
          grepl('class="score-low"', formatted_score, fixed = TRUE))
candidate_input <- data.frame(junction_id = c("J1", "J2", "J3", "J4"),
    chrom = "chr17", intron_start_0 = c(1L, 10L, 20L, 30L),
    intron_end_0 = c(5L, 15L, 25L, 35L), strand = "-",
    left_boundary_exon = "exon", right_boundary_exon = "exon",
    patient = c(19, 20, 70, 90), pool = c(0, 0, 0, 1),
    variant_distance_bp = 1, reference_status = "not_in_gene_annotation")
candidate_samples <- data.frame(label = c("patient", "pool"), condition = c("nt", "control_unspecified"))
candidates <- candidate_junctions(candidate_input, candidate_samples, "-")
stopifnot(identical(candidates$junction_id, c("J3", "J2")),
          identical(candidates$patient_reads, c(70, 20)),
          !nrow(candidate_junctions(candidate_input, candidate_samples[1L, ], "-")))
condition_junctions <- candidate_input
condition_junctions$patient_puro <- c(20, 20, 20, 20)
condition_junctions$pool_nt <- c(0, 0, 1, 0)
condition_junctions$pool_puro <- c(1, 1, 0, 0)
condition_samples <- data.frame(label = c("patient", "patient_puro", "pool_nt", "pool_puro"),
    condition = c("nt", "puro", "control_nt", "control_puro"))
stopifnot(identical(unname(report_sample_labels(condition_samples)),
                    c("Patient nt", "Patient puro", "Pool nt", "Pool puro")))
condition_candidates <- candidate_junctions(condition_junctions, condition_samples, "-")
stopifnot(setequal(condition_candidates$junction_id[condition_candidates$patient_sample == "patient"], c("J2", "J4")),
          setequal(condition_candidates$junction_id[condition_candidates$patient_sample == "patient_puro"], c("J3", "J4")),
          all(condition_candidates$reference_samples[condition_candidates$patient_sample == "patient"] == "pool_nt"),
          all(condition_candidates$reference_samples[condition_candidates$patient_sample == "patient_puro"] == "pool_puro"),
          !nrow(candidate_junctions(condition_junctions, condition_samples[c(1L, 4L), ], "-")))
unknown_samples <- condition_samples[c(1L, 3L, 4L), ]
unknown_samples$condition[1L] <- "treatment_unknown"
unknown_candidates <- candidate_junctions(condition_junctions, unknown_samples, "-")
stopifnot(setequal(unknown_candidates$junction_id, c("J2", "J4")),
          all(unknown_candidates$reference_samples == "pool_nt"),
          !nrow(candidate_junctions(condition_junctions, unknown_samples[c(1L, 3L), ], "-")))
candidate_input$near_variant <- c(FALSE, FALSE, FALSE, TRUE)
site_junctions <- candidate_input
site_junctions$chrom <- "chr17"
site_junctions$strand <- "+"
site_scores <- parse_spliceai("SpliceAI=G|GENE|0.8|0.5|0.9|0.7|6|6|-10|-10", "GENE")
site_variant <- list(pos = 20L, alt = "G")
site_plus <- splice_site_evidence(site_scores, list(scores = site_scores), site_variant, "chr17", "+",
                                  candidate_samples, site_junctions, 1, 100)
stopifnot(nrow(site_plus) == 16L,
          site_plus$observation[1L] == "junction_at_site_observed",
          site_plus$observed_junctions_and_reads[1L] == "J3:70",
          site_plus$observation[2L] == "not_observed_coverage_unassessed",
          site_plus$observed_junctions_and_reads[5L] == "J2:20")
site_junctions$strand <- "-"
minus_scores <- parse_spliceai("SpliceAI=G|GENE|0.8|0.5|0.9|0.7|-10|-10|6|6", "GENE")
site_minus <- splice_site_evidence(minus_scores, list(), site_variant, "chr17", "-",
                                   candidate_samples, site_junctions, 1, 100)
stopifnot(site_minus$observed_junctions_and_reads[1L] == "J2:20",
          site_minus$observed_junctions_and_reads[5L] == "J3:70",
          tail(site_minus$observation, 1L) == "prediction_unavailable")
site_empty <- splice_site_evidence(site_scores, list(), site_variant, "chr17", "+",
                                   candidate_samples, site_junctions[FALSE, ], 1, 5)
stopifnot(all(head(site_empty$observation, 8L) == "outside_extracted_region"))
zero_scores <- parse_spliceai("SpliceAI=G|GENE|0|.|0.2|0.1|0|0|0|0", "GENE")
zero_result <- splice_site_evidence(zero_scores, list(), site_variant, "chr17", "+",
                                    candidate_samples, site_junctions, 1, 100)
stopifnot(zero_result$observation[1L] == "zero_score_no_informative_site",
          is.na(zero_result$site_position_1based[1L]),
          zero_result$observation[3L] == "score_or_position_unavailable")
bad_position_scores <- parse_spliceai("SpliceAI=G|GENE|0.6|0.5|0.2|0.1|.|0|0|0", "GENE")
bad_position <- splice_site_evidence(bad_position_scores, list(), site_variant, "chr17", "+",
                                     candidate_samples, site_junctions, 1, 100)
stopifnot(bad_position$delta_score[1L] == 0.6, is.na(bad_position$site_position_1based[1L]),
          bad_position$observation[1L] == "score_or_position_unavailable")
evidence_filter <- site_plus[c(1L, 3L, 5L, 9L, 11L, 13L), ]
evidence_filter$delta_score <- c(0.49999, 0.5, 0.8, 0.49999, 0.5, 0.8)
evidence_filter$sample <- c("below_standard", "boundary_standard", "above_standard",
                            "below_sai", "boundary_sai", "above_sai")
standard_html <- paste(site_evidence_section(evidence_filter, "standard_SpliceAI", "SpliceAI – standard"), collapse = "")
sai_html <- paste(site_evidence_section(evidence_filter, "transcript_SAI10k_input", "SAI – input"), collapse = "")
stopifnot(!grepl("below_standard", standard_html, fixed = TRUE),
          grepl("boundary_standard", standard_html, fixed = TRUE),
          grepl("above_standard", standard_html, fixed = TRUE),
          grepl("predicted_site_effect", standard_html, fixed = TRUE),
          grepl("Acceptor loss", standard_html, fixed = TRUE),
          grepl("Donor gain", standard_html, fixed = TRUE),
          !grepl("boundary_sai", standard_html, fixed = TRUE),
          !grepl("below_sai", sai_html, fixed = TRUE),
          grepl("boundary_sai", sai_html, fixed = TRUE),
          grepl("above_sai", sai_html, fixed = TRUE),
          !grepl("boundary_standard", sai_html, fixed = TRUE))
sai_summary <- list(status = "prediction_available_exploratory",
                    data = data.frame(effect = "exon_skipping", description = "hypothesis"))
summary_html <- paste(site_evidence_section(evidence_filter, "transcript_SAI10k_input",
                                            "SAI – input", sai_summary), collapse = "")
stopifnot(grepl("SAI-10k: samlet prædikteret effekt", summary_html, fixed = TRUE),
          grepl("exon_skipping", summary_html, fixed = TRUE),
          grepl("ikke nødvendigvis knyttet til en bestemt række", summary_html, fixed = TRUE),
          grepl("ikke filtreret efter delta-score", summary_html, fixed = TRUE))
missing_html <- paste(site_evidence_section(site_minus, "transcript_SAI10k_input", "SAI – input"), collapse = "")
below_html <- paste(site_evidence_section(zero_result, "standard_SpliceAI", "SpliceAI – standard"), collapse = "")
stopifnot(grepl("scores er ikke tilgængelige", missing_html, fixed = TRUE),
          grepl("Ingen tilgængelige scores på mindst 0,5", missing_html, fixed = TRUE),
          grepl("scores er ikke tilgængelige", below_html, fixed = TRUE),
          grepl("Ingen tilgængelige scores på mindst 0,5", below_html, fixed = TRUE))
below_only <- evidence_filter[1L, , drop = FALSE]
below_only_html <- paste(site_evidence_section(below_only, "standard_SpliceAI", "SpliceAI"), collapse = "")
stopifnot(grepl("Ingen tilgængelige scores på mindst 0,5", below_only_html, fixed = TRUE),
          !grepl("scores er ikke tilgængelige", below_only_html, fixed = TRUE))
wrong_strand <- splice_site_evidence(site_scores, list(), site_variant, "chr17", "+",
                                     candidate_samples[1L, , drop = FALSE], site_junctions, 1, 100)
wrong_chrom <- splice_site_evidence(site_scores, list(), site_variant, "chr18", "-",
                                    candidate_samples[1L, , drop = FALSE], site_junctions, 1, 100)
wrong_alt <- splice_site_evidence(site_scores, list(), list(pos = 20L, alt = "T"), "chr17", "-",
                                  candidate_samples, site_junctions, 1, 100)
stopifnot(all(head(wrong_strand$observation, 4L) == "not_observed_coverage_unassessed"),
          all(head(wrong_chrom$observation, 4L) == "not_observed_coverage_unassessed"),
          wrong_alt$observation[1L] == "prediction_unavailable_for_alt")
marked <- marked_plot_junctions(candidate_input, candidate_samples, "chr17", "-")
stopifnot(identical(marked$junction_id, c("J4", "J3", "J2")),
          identical(marked$highlight, c("near_variant", "candidate", "candidate")))
highlighted <- html_table(candidate_input, highlight = c(FALSE, TRUE, FALSE, FALSE),
                          candidate = candidate_input$junction_id %in% candidates$junction_id)
stopifnot(grepl('<tr class="candidate"><td>J3</td>', highlighted, fixed = TRUE),
          grepl('<tr class="near-variant candidate"><td>J2</td>', highlighted, fixed = TRUE),
          !grepl('<tr class="candidate"><td>J1</td>', highlighted, fixed = TRUE),
          !grepl('<tr class="candidate"><td>J4</td>', highlighted, fixed = TRUE))
bed_path <- file.path(tmp, "ids.bed")
write_junction_bed(candidate_input, bed_path, candidates$junction_id)
bed_lines <- readLines(bed_path)
stopifnot(identical(bed_lines, c("chr17\t20\t25\tJ3\t0\t-",
                                "chr17\t10\t15\tJ2\t0\t-")))
write_junction_bed(candidate_input, bed_path, character())
stopifnot(length(readLines(bed_path)) == 0L)
expect_error(write_junction_bed(candidate_input, bed_path, "J_missing"),
             "absent from the junction table")
reference <- list(chrom = "chr17", strand = "-", lines = c(
    'chr17\ttest\texon\t100\t102\t.\t-\t.\tgene_id "G"; transcript_id "T";',
    'chr17\ttest\texon\t200\t201\t.\t-\t.\tgene_id "G"; transcript_id "T";'))
exons <- selected_exons(reference, "T")
stopifnot(identical(exons$start, c(200L, 100L)), identical(exons$exon, 1:2))
run_checked <- function(command, args, stdout, stderr) {
    parts <- regmatches(args[4L], regexec("^chr17:([0-9]+)-([0-9]+)$", args[4L]))[[1L]]
    positions <- seq.int(as.integer(parts[2L]), as.integer(parts[3L]))
    writeLines(paste("chr17", positions, seq_along(positions) - 1L, sep = "\t"), stdout)
    writeLines(character(), stderr)
}
exon_result <- exon_depth_overview(reference, "T", "patient.bam", "patient",
    file.path(tmp, "exon.tsv"), tmp, file.path(tmp, "exon.svg"))
stopifnot(identical(exon_result$mean_depth, c(0.5, 1)),
          file.exists(file.path(tmp, "exon.svg")))
empty_marked <- marked_plot_junctions(candidate_input[FALSE, ], candidate_samples, "chr17", "-")
stopifnot(nrow(empty_marked) == 0L, "highlight" %in% names(empty_marked))
bank_rows <- data.frame(
    chrom = "chr1", intron_start_0 = rep(c(10L, 20L, 30L, 40L), each = 2L),
    intron_end_0 = rep(c(15L, 25L, 35L, 45L), each = 2L), strand = "+",
    patient_reads = rep(c(10, 3, NA, 7), each = 2L),
    patient_status = rep(c("observed", "observed", "not_observed_coverage_unassessed", "observed"), each = 2L),
    control_sample = rep(c("s01", "s02"), 4L), control_person = rep(c("001", "002"), 4L),
    control_reads = c(5, 6, 4, NA, 2, NA, NA, NA),
    control_status = ifelse(is.na(c(5, 6, 4, NA, 2, NA, NA, NA)),
                            "not_observed_coverage_unassessed", "observed"))
bank_controls <- data.frame(sample_id = c("s01", "s02"), person_id = c("001", "002"))
bt <- bank_comparison_tables(bank_rows, "patient01", bank_controls)
stopifnot(nrow(bt$details) == 8L, all(bt$details$patient_sample == "patient01"),
          bt$details$raw_difference[bt$details$intron_start_0 == 10 & bt$details$control_sample == "s01"] == 5,
          is.na(bt$details$raw_difference[bt$details$intron_start_0 == 20 & bt$details$control_sample == "s02"]),
          bt$junctions$patient_vs_observed_range[bt$junctions$intron_start_0 == 10] == "above_observed_range",
          bt$junctions$patient_vs_observed_range[bt$junctions$intron_start_0 == 20] == "below_observed_range",
          bt$junctions$patient_vs_observed_range[bt$junctions$intron_start_0 == 30] == "patient_not_observed",
          bt$junctions$patient_vs_observed_range[bt$junctions$intron_start_0 == 40] == "no_control_observed",
          bt$individuals$both_observed[bt$individuals$control_sample == "s01"] == 2,
          bt$individuals$patient_more[bt$individuals$control_sample == "s01"] == 1,
          bt$individuals$control_more[bt$individuals$control_sample == "s01"] == 1,
          bt$individuals$control_only_observed[bt$individuals$control_sample == "s01"] == 1,
          bt$individuals$patient_only_observed[bt$individuals$control_sample == "s02"] == 2,
          bt$individuals$neither_observed[bt$individuals$control_sample == "s02"] == 1,
          bt$individuals$control_person[1L] == "001")
empty_bank <- bank_comparison_tables(bank_rows[FALSE, ], "patient01", bank_controls)
stopifnot(nrow(empty_bank$junctions) == 0L, nrow(empty_bank$individuals) == 2L,
          all(empty_bank$individuals$both_observed == 0L))
stopifnot(grepl("&lt;sample&gt;", html_scroll_table(data.frame(sample = "<sample>"), "test"), fixed = TRUE))
usage_rows <- data.frame(chrom = "chr1", intron_start_0 = rep(c(10L, 20L), each = 2L),
    intron_end_0 = 50L, strand = "+", patient_reads = rep(c(30, 10), each = 2L),
    control_sample = rep(c("s01", "s02"), 2L), control_person = rep(c("001", "002"), 2L),
    control_reads = c(20, 2, 20, NA))
usage_junction <- data.frame(junction_id = "J1", chrom = "chr1", intron_start_0 = 10L,
    intron_end_0 = 50L, strand = "+", variant_distance_bp = 0L, reference_status = "selected_transcript")
usage <- exploratory_junction_usage(usage_rows, usage_junction, list(pos = 50L, ref = "A"),
                                   "patient01", bank_controls)
stopifnot(nrow(usage$rows) == 3L, usage$rows$fraction[1L] == 0.75,
          usage$rows$fraction[2L] == 0.5, is.na(usage$rows$fraction[3L]),
          usage$rows$status[3L] == "low_support")
ambiguous <- exploratory_junction_usage(usage_rows, rbind(usage_junction, usage_junction),
                                       list(pos = 50L, ref = "A"), "patient01", bank_controls)
stopifnot(nrow(ambiguous$rows) == 0L, grepl("ikke entydigt", ambiguous$status, fixed = TRUE))
stopifnot(identical(unname(vapply(c("0", "0.199", "0.2", "0.499", "0.5", "0.799", "0.8", "1", ".", "1.1"),
                           score_band, "")), c("low", "low", "recall", "recall", "recommended", "recommended",
                                             "precision", "precision", "unavailable", "unavailable")))
samples <- data.frame(label = c("minus", "plus"), region_reads = c(10, 20))
junctions <- data.frame(chrom = "chr17", intron_start_0 = 150L, intron_end_0 = 200L, strand = "+", minus = 2L, plus = 3L,
                        left_boundary_exon = "exon 1 (exact)", right_boundary_exon = "exon 2 (nearest; 4 bp)")
junctions <- annotate_junction_proximity(junctions, parse_variant("17-150-A-G"), "chr17")
stopifnot(junctions$junction_id == "J1", junctions$variant_distance_bp == 1, junctions$near_variant,
          plot_junction_labels(junctions) == "J1  E1 - E2 (~4bp) [+] *")
depth <- data.frame(sample = "minus", position_1 = 150L, depth = 1L)
ase_table <- data.frame(sample = "minus", status = "not_reported")
plot_junctions(file.path(tmp, "junction_counts.svg"), junctions, samples$label, "+")
site_report <- site_plus
site_report$sample <- c(minus = "minus", plus = "plus")[match(site_report$sample, c("patient", "pool"))]
write_report(file.path(tmp, "index.html"), "GENE", "17-150-A-G", "NM_1.1", "het",
             v, ai, samples, depth, ase_table, junctions, exon_figure = TRUE, site_evidence = site_report,
             clinvar_url = clinvar, splicewiz_report = "../SpliceWiz/index.html",
             splicewiz_plot = "../SpliceWiz/plots/chek2_coverage_all_samples.png")
html <- paste(readLines(file.path(tmp, "index.html"), warn = FALSE), collapse = "")
stopifnot(grepl("splice_donor_variant", html, fixed = TRUE), grepl("c.4+1A&gt;G", html, fixed = TRUE),
          grepl("Søg i ClinVar (GRCh38)", html, fixed = TRUE),
          grepl("<th>ClinVar</th>", html, fixed = TRUE),
          grepl("Linket bekræfter ikke", html, fixed = TRUE),
          grepl("junction_heatmaps.svg", html, fixed = TRUE), grepl("sashimi.pdf", html, fixed = TRUE),
          grepl('href="../SpliceWiz/index.html"', html, fixed = TRUE),
          grepl('src="../SpliceWiz/plots/chek2_coverage_all_samples.png"', html, fixed = TRUE),
          grepl('class="splicewiz-plot"', html, fixed = TRUE),
          grepl("fuld CHEK2 SpliceWiz-rapport", html, fixed = TRUE),
          !grepl('<object data="sashimi.pdf"', html, fixed = TRUE),
          grepl('class="heatmaps"', html, fixed = TRUE),
          grepl(".heatmaps{overflow-x:auto}", html, fixed = TRUE),
          grepl(".heatmaps img{display:block;width:75%;min-width:800px;max-width:1200px;height:auto}", html, fixed = TRUE),
          grepl("junction_arcs.svg", html, fixed = TRUE),
          regexpr("junction_arcs.svg", html, fixed = TRUE)[1L] >
              regexpr("Raw = rå junctionreads", html, fixed = TRUE)[1L],
          regexpr("junction_arcs.svg", html, fixed = TRUE)[1L] <
              regexpr("Forudsagte splice-sites", html, fixed = TRUE)[1L],
          grepl("ikke et readantal eller PSI", html, fixed = TRUE),
          grepl("splice_site_evidence.tsv", html, fixed = TRUE),
          grepl("SpliceAI – standard", html, fixed = TRUE),
          grepl("SAI – transkriptspecifikke SpliceAI-input", html, fixed = TRUE),
          grepl("SAI-10k: samlet prædikteret effekt", html, fixed = TRUE),
          grepl("uafrundet delta-score ≥ 0,5", html, fixed = TRUE),
          grepl("ikke direkte SAI-10k-effekter", html, fixed = TRUE),
          grepl("max-width:2000px", html, fixed = TRUE),
          grepl("farver kan ikke sammenlignes direkte", html, fixed = TRUE),
          grepl('class="score-low"', html, fixed = TRUE), grepl('class="score-precision"', html, fixed = TRUE),
          grepl("Exon venstre", html, fixed = TRUE), grepl("exon 1 (exact)", html, fixed = TRUE),
          grepl("exon 2 (nearest; 4 bp)", html, fixed = TRUE),
          grepl('<tr class="near-variant">', html, fixed = TRUE),
          grepl("J1", html, fixed = TRUE), grepl("Variantafstand bp", html, fixed = TRUE),
          file.info(file.path(tmp, "junction_counts.svg"))$size > 0)
write_report(file.path(tmp, "igv_report.html"), "GENE", "17-150-A-G", "NM_1.1", "het",
             v, ai, samples, depth, ase_table, junctions,
             igv_snapshot = list(status = "available", detail = "chr17:1-100"))
igv_html <- paste(readLines(file.path(tmp, "igv_report.html"), warn = FALSE), collapse = "")
stopifnot(grepl('src="igv_snapshot.svg"', igv_html, fixed = TRUE),
          grepl("chr17:1-100", igv_html, fixed = TRUE),
          grepl("kan indeholde oprindelige prøve- og kontrolnavne", igv_html, fixed = TRUE))
write_report(file.path(tmp, "provenance_report.html"), "GENE", "17-150-A-G", "NM_1.1", "het",
             v, ai, samples, depth, ase_table, junctions, sample_ids = "id<&",
             run_details = launcher_info)
provenance_html <- paste(readLines(file.path(tmp, "provenance_report.html"), warn = FALSE), collapse = "")
stopifnot(grepl("GENE – id&lt;&amp;", provenance_html, fixed = TRUE),
          grepl("host&amp;one", provenance_html, fixed = TRUE),
          grepl("rekonstrueret", provenance_html, fixed = TRUE),
          lengths(regmatches(provenance_html,
              gregexpr('class="exploratory-banner"', provenance_html, fixed = TRUE))) == 1L,
          grepl('<details class="run-details"><summary>Kørselsparametre og provenance</summary>',
                provenance_html, fixed = TRUE),
          regexpr('<h2 id="variant">1. Variant og beregnede forudsigelser</h2>',
                  provenance_html, fixed = TRUE)[1L] <
              regexpr('<h2 id="proever">2. Prøvedata og RNA-målinger</h2>',
                      provenance_html, fixed = TRUE)[1L],
          regexpr('<h2 id="proever">2. Prøvedata og RNA-målinger</h2>',
                  provenance_html, fixed = TRUE)[1L] <
              regexpr('<h2 id="splejsning">3. Observeret splejsning og transkriptstruktur</h2>',
                      provenance_html, fixed = TRUE)[1L],
          regexpr('<h2 id="splejsning">3. Observeret splejsning og transkriptstruktur</h2>',
                  provenance_html, fixed = TRUE)[1L] <
              regexpr('<h2 id="koersel">4. Kørselsdetaljer</h2>',
                      provenance_html, fixed = TRUE)[1L],
          grepl(".warning{border-left:3px solid", provenance_html, fixed = TRUE),
          grepl(".exploratory-banner{background:#fff1d2", provenance_html, fixed = TRUE))
large <- junctions[rep(1L, 45L), ]
large$junction_id <- paste0("J", seq_len(nrow(large)))
large$minus <- 45:1
large$plus <- 0L
large$near_variant <- seq_len(nrow(large)) > 20L
large$variant_distance_bp <- seq_len(nrow(large))
selected <- select_junctions(large, samples$label, 20L, 20L)
stopifnot(nrow(selected) == 40L, "J40" %in% selected$junction_id,
          !("J41" %in% selected$junction_id), nrow(select_junctions(large, samples$label, 30L)) == 45L)
plot_junctions(file.path(tmp, "many.svg"), large, samples$label, "+")
plot_junctions(file.path(tmp, "empty.svg"), junctions[FALSE, ], samples$label, "+")
large <- normalize_junctions(large, samples$label, c(0, 2000000))
heatmap_cells <- list()
trace("rect", where = asNamespace("graphics"), print = FALSE,
      tracer = quote({
          if (xright - xleft == 1)
              heatmap_cells[[length(heatmap_cells) + 1L]] <<- c(xleft = xleft, color = col)
      }))
plot_junctions(file.path(tmp, "normalized.svg"), large, samples$label, "+", normalized = TRUE)
untrace("rect", where = asNamespace("graphics"))
cell_columns <- vapply(heatmap_cells, `[[`, "", "xleft")
cell_colors <- vapply(heatmap_cells, `[[`, "", "color")
stopifnot(sum(cell_columns == "0.5") == 40L,
          sum(cell_columns == "1.5") == 40L,
          all(cell_colors[cell_columns == "0.5"] == "#bdbdbd"),
          all(tolower(cell_colors[cell_columns == "1.5"]) == "#f7fbff"))
plot_junction_heatmaps(file.path(tmp, "combined.svg"), large, samples$label, "+")
plot_junction_heatmaps(file.path(tmp, "combined_empty.svg"), junctions[FALSE, ], samples$label, "-")
large <- normalize_junctions(large[, setdiff(names(large), paste0(samples$label, "_per_million_mapped"))],
                             samples$label, c(0, 0))
plot_junctions(file.path(tmp, "unavailable.svg"), large, samples$label, "+", normalized = TRUE)
stopifnot(file.info(file.path(tmp, "many.svg"))$size > 0, file.info(file.path(tmp, "empty.svg"))$size > 0,
          file.info(file.path(tmp, "normalized.svg"))$size > 0, file.info(file.path(tmp, "unavailable.svg"))$size > 0)
ordered <- candidate_input[c(3L, 1L, 4L, 2L), ]
ordered <- normalize_junctions(ordered, c("patient", "pool"), c(100, 0))
raw <- plot_junctions(file.path(tmp, "ordered_raw.svg"), ordered, c("patient", "pool"), "-")
norm <- plot_junctions(file.path(tmp, "ordered_norm.svg"), ordered, c("patient", "pool"), "-", normalized = TRUE)
combined <- plot_junction_heatmaps(file.path(tmp, "ordered_combined.svg"), ordered, c("patient", "pool"), "-")
stopifnot(identical(raw$junction_id, c("J4", "J3", "J2", "J1")),
          identical(raw$junction_id, norm$junction_id),
          identical(raw$junction_id, combined$junction_id),
          nrow(heatmap_junctions(ordered, c("patient", "pool"), "+")) == 0L,
          file.info(file.path(tmp, "ordered_combined.svg"))$size > 0)
ordered_plus <- ordered
ordered_plus$strand <- "+"
stopifnot(identical(heatmap_junctions(ordered_plus, c("patient", "pool"), "+")$junction_id, c("J1", "J2", "J3", "J4")))
crossing <- ordered[1:3, , drop = FALSE]
crossing$junction_id <- c("J125", "J126", "J124")
crossing$intron_start_0 <- c(100L, 200L, 300L)
crossing$intron_end_0 <- c(500L, 400L, 350L)
crossing$near_variant <- FALSE
stopifnot(identical(heatmap_junctions(crossing, c("patient", "pool"), "-")$junction_id,
                    c("J125", "J126", "J124")),
          nrow(heatmap_junctions(crossing, c("patient", "pool"), "+")) == 0L)
same_start <- crossing
same_start$intron_start_0 <- c(100L, 100L, 100L)
stopifnot(identical(heatmap_junctions(same_start, c("patient", "pool"), "-")$junction_id,
                    c("J125", "J126", "J124")))
row_labels <- list()
column_labels <- list()
trace("axis", where = asNamespace("graphics"), print = FALSE,
      tracer = quote({
          if (side == 2) row_labels[[length(row_labels) + 1L]] <<- list(at = at, labels = labels)
          if (side == 1) column_labels[[length(column_labels) + 1L]] <<- labels
      }))
plot_junction_heatmaps(file.path(tmp, "crossing.svg"), crossing, c("patient", "pool"), "-",
                       display_labels = c("Patient", "Ctl 1"))
untrace("axis", where = asNamespace("graphics"))
stopifnot(length(row_labels) == 1L,
          identical(row_labels[[1L]]$at, 3:1),
          all(startsWith(row_labels[[1L]]$labels, c("J125", "J126", "J124"))),
          length(column_labels) == 2L,
          all(vapply(column_labels, identical, logical(1), c("Patient", "Ctl 1"))))
heatmap_geometry <- list()
heatmap_label_axes <- 0L
trace("plot.window", where = asNamespace("graphics"), print = FALSE,
      exit = quote({
          heatmap_geometry[[length(heatmap_geometry) + 1L]] <<- c(
              graphics::grconvertX(c(0.5, 2.5), from = "user", to = "inches"),
              graphics::grconvertY(c(0.5, 4.5), from = "user", to = "inches"))
      }))
trace("axis", where = asNamespace("graphics"), print = FALSE,
      tracer = quote(if (side == 2) heatmap_label_axes <<- heatmap_label_axes + 1L))
plot_junction_heatmaps(file.path(tmp, "geometry.svg"), ordered, c("patient", "pool"), "-")
untrace("plot.window", where = asNamespace("graphics"))
untrace("axis", where = asNamespace("graphics"))
stopifnot(length(heatmap_geometry) == 2L, heatmap_label_axes == 1L,
          isTRUE(all.equal(heatmap_geometry[[1L]][3:4], heatmap_geometry[[2L]][3:4], tolerance = 1e-8)),
          abs(diff(heatmap_geometry[[1L]][1:2]) - diff(heatmap_geometry[[2L]][1:2])) < 0.005,
          heatmap_geometry[[2L]][1L] - heatmap_geometry[[1L]][2L] < 0.3)
plot_junction_heatmaps(file.path(tmp, "one_sample.svg"), ordered, "patient", "-")
many_samples <- paste0("sample", seq_len(12L))
for (sample in many_samples) {
    ordered[[sample]] <- ordered$patient
    ordered[[paste0(sample, "_per_million_mapped")]] <- ordered$patient_per_million_mapped
}
plot_junction_heatmaps(file.path(tmp, "many_samples.svg"), ordered, many_samples, "-")
stopifnot(file.info(file.path(tmp, "many_samples.svg"))$size > 0)
ordered$near_variant[ordered$junction_id == "J2"] <- TRUE
marked_colors <- character()
trace("rect", where = asNamespace("graphics"), print = FALSE,
      tracer = quote(marked_colors <<- c(marked_colors, col)))
plot_junction_heatmaps(file.path(tmp, "marked.svg"), ordered, c("patient", "pool"), "-",
                       candidate_ids = c("J2", "J3"))
untrace("rect", where = asNamespace("graphics"))
stopifnot(sum(marked_colors == "#e6a000", na.rm = TRUE) == 4L,
          sum(marked_colors == "#d73027", na.rm = TRUE) == 4L)
mixed_report <- rbind(junctions, junctions, junctions)
mixed_report$strand <- c("+", "-", ".")
mixed_report$junction_id <- c("J1", "J2", "J3")
mixed_report$minus <- c(2, 25, 2)
mixed_report$plus <- c(3, 0, 3)
write_report(file.path(tmp, "strand_report.html"), "GENE", "17-150-A-G", "NM_1.1", "het",
             v, ai, data.frame(label = c("minus", "plus"), condition = c("nt", "control_unspecified"),
                               region_reads = c(10, 20)), depth, ase_table, mixed_report)
mixed_html <- paste(readLines(file.path(tmp, "strand_report.html"), warn = FALSE), collapse = "")
pieces <- strsplit(mixed_html, "<details><summary>Junctions med modsat eller ukendt strand</summary>", fixed = TRUE)[[1L]]
candidate_piece <- strsplit(pieces[1L], "<h3>Fremhævede patientjunctions på alle strenge</h3>", fixed = TRUE)[[1L]]
candidate_rows <- regmatches(candidate_piece[2L],
    gregexpr('<tr class="[^"]*candidate[^"]*">.*?</tr>', candidate_piece[2L], perl = TRUE))[[1L]]
stopifnot(length(pieces) == 2L, length(candidate_piece) == 2L,
          grepl(">J1</td>", pieces[1L], fixed = TRUE),
          !grepl(">J2</td>", pieces[1L], fixed = TRUE),
          grepl(">J2</td>", pieces[2L], fixed = TRUE), grepl(">J3</td>", pieces[2L], fixed = TRUE),
          any(grepl(">J2</td>", candidate_rows, fixed = TRUE)),
          grepl("tr.candidate td:first-child{border-left:5px solid #d00000}", mixed_html, fixed = TRUE),
          grepl("tr.near-variant.candidate{box-shadow:inset 5px 0 #d00000}", mixed_html, fixed = TRUE))
bank_fixture <- bank_rows[1:6, ]
bank_fixture$chrom <- "chr17"
bank_fixture$intron_start_0 <- rep(c(150L, 150L, 400L), each = 2L)
bank_fixture$intron_end_0 <- rep(c(200L, 200L, 450L), each = 2L)
bank_fixture$strand <- rep(c("+", "-", "+"), each = 2L)
fixture_tables <- bank_comparison_tables(bank_fixture, "patient01", bank_controls)
fixture_report <- list(list(condition = "nt", patient_sample = "patient01", n = 2L,
    details = fixture_tables$details, summary = fixture_tables$junctions,
    individuals = fixture_tables$individuals, controls = bank_controls,
    usage = list(status = "Ingen", rows = data.frame())))
fixture_samples <- data.frame(label = c("minus", "plus"), condition = c("nt", "control_unspecified"),
                              region_reads = c(10, 20))
mixed_report$minus[1L] <- 25
mixed_report$plus[1L] <- 0
mixed_report$reference_status <- "selected_transcript"
extra_same <- mixed_report[rep(1L, 31L), ]
extra_same$junction_id <- paste0("J", 4:34)
extra_same$intron_start_0 <- 400L + seq_len(31L) - 1L
extra_same$intron_end_0 <- extra_same$intron_start_0 + 50L
extra_same$near_variant <- FALSE
extra_same$variant_distance_bp <- 1000L
extra_same$minus <- c(1, rep(500, 30))
extra_same$plus <- 1
mixed_report <- rbind(mixed_report, extra_same)
fixture_dir <- file.path(tmp, "bank_display")
dir.create(fixture_dir)
point_values <- list()
trace("points", where = asNamespace("graphics"), print = FALSE,
      tracer = quote(point_values[[length(point_values) + 1L]] <<- x))
write_report(file.path(fixture_dir, "index.html"), "GENE", "17-150-A-G", "NM_1.1", "het",
    v, ai, fixture_samples, depth, ase_table, mixed_report, bank_report = fixture_report,
    report_aliases = c(minus = "Patient nt", plus = "Pool"),
    patient_id_aliases = c(patient01 = "Patient nt"))
untrace("points", where = asNamespace("graphics"))
fixture_main <- paste(readLines(file.path(fixture_dir, "index.html"), warn = FALSE), collapse = "")
fixture_detail <- paste(readLines(file.path(fixture_dir, "bank_details.html"), warn = FALSE), collapse = "")
stopifnot(grepl('href="bank_details.html"', fixture_main, fixed = TRUE),
          regexpr("Observerede junctions", fixture_main, fixed = TRUE)[1L] <
              regexpr("Individuel junction-referencebank", fixture_main, fixed = TRUE)[1L],
          grepl('<tr class="near-variant candidate"><td title="J1">J1</td>', fixture_detail, fixed = TRUE),
          !grepl('title="J2">J2', fixture_detail, fixed = TRUE),
          !grepl('title="J4">J4', fixture_detail, fixed = TRUE),
          !grepl('title="400">400', fixture_detail, fixed = TRUE),
          grepl("s01", fixture_detail, fixed = TRUE), grepl("s02", fixture_detail, fixed = TRUE),
          !grepl("Bank Ctl", fixture_detail, fixed = TRUE),
          file.info(file.path(fixture_dir, "bank_nt.svg"))$size > 0,
          any(vapply(point_values, identical, logical(1), c(5, 6))),
          any(vapply(point_values, identical, logical(1), 10)))
arc_reference <- list(chrom = "chr17", strand = "-", lines = c(
    'chr17\ttest\texon\t1\t10\t.\t-\t.\tgene_id "G"; transcript_id "T";',
    'chr17\ttest\texon\t30\t50\t.\t-\t.\tgene_id "G"; transcript_id "T";'))
arcs <- candidate_input
arcs$near_variant[arcs$junction_id == "J2"] <- TRUE
arc_lines <- numeric()
arc_text <- character()
trace("abline", where = asNamespace("graphics"), print = FALSE,
      tracer = quote(arc_lines <<- c(arc_lines, v)))
trace("text.default", where = asNamespace("graphics"), print = FALSE,
      tracer = quote(arc_text <<- c(arc_text, as.character(labels))))
arc_result <- plot_junction_arcs(file.path(tmp, "arcs.svg"), arcs, candidate_samples, arc_reference, "T", 25L)
untrace("abline", where = asNamespace("graphics"))
untrace("text.default", where = asNamespace("graphics"))
curve <- junction_arc_coordinates(21, 25, 2)
stopifnot(arc_result$shown == 3L, file.info(file.path(tmp, "arcs.svg"))$size > 0,
          identical(arc_lines, 25), all(c("J2", "J3", "J4") %in% arc_text),
          curve$x[1L] == 21, tail(curve$x, 1L) == 25, max(curve$y) > curve$y[1L])
outside_notice <- character()
trace("mtext", where = asNamespace("graphics"), print = FALSE,
      tracer = quote(outside_notice <<- c(outside_notice, as.character(text))))
plot_junction_arcs(file.path(tmp, "arcs_outside.svg"), arcs, candidate_samples, arc_reference, "T", 60L)
untrace("mtext", where = asNamespace("graphics"))
stopifnot(any(grepl("uden for transkriptets viste interval", outside_notice, fixed = TRUE)))
cat("KGA Splice report tests passed\n")
