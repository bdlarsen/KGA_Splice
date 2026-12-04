#!/usr/bin/env bash
set -euo pipefail

[[ $# == 2 || $# == 3 ]] || { echo "Usage: bash pilot_chek2_rmats_psi.sh PROJECT_DIR OUTPUT_DIR [GENE]" >&2; exit 1; }
project="$1"
output="$2"
gene="${3:-CHEK2}"
[[ "$gene" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "Invalid gene." >&2; exit 1; }
[[ ! -e "$output" && ! -L "$output" ]] || { echo "Output already exists: $output" >&2; exit 1; }
mkdir -- "$output"
printf 'INCOMPLETE - exploratory region-BAM pilot; not clinically validated.\n' > "$output/STATUS.txt"

Rscript - "$project" "$output/bams.txt" <<'RSCRIPT'
a <- commandArgs(trailingOnly = TRUE)
manifest <- read.delim(file.path(a[1], "samples.tsv"), stringsAsFactors = FALSE)
conditions <- c("nt", "puro", "control_nt", "control_puro")
if (!all(c("condition", "region_bam") %in% names(manifest)) ||
    any(vapply(conditions, function(x) sum(manifest$condition == x, na.rm = TRUE) != 1L, logical(1))))
    stop("Expected exactly one region BAM per patient and pool condition")
bams <- file.path(a[1], "BAM", basename(manifest$region_bam[match(conditions, manifest$condition)]))
if (any(!file.exists(bams)) || any(!file.exists(paste0(bams, ".bai"))) ||
    any(grepl(",", bams, fixed = TRUE))) stop("Missing BAM/index or comma in BAM path")
writeLines(paste(bams, collapse = ","), a[2])
writeLines(conditions, file.path(dirname(a[2]), "sample_order.txt"))
RSCRIPT

test -s "$project/$gene.reference.gtf"
mkdir "$output/results" "$output/work"
conda run --no-capture-output -n kga_rmats rmats.py \
  --b1 "$output/bams.txt" --gtf "$project/$gene.reference.gtf" \
  -t paired --libType fr-firststrand --readLength 151 --variable-read-length \
  --nthread 4 --statoff --individual-counts \
  --od "$output/results" --tmp "$output/work" 2>&1 | tee "$output/rmats.log"

for event in SE A5SS A3SS MXE RI; do
  for mode in JC JCEC; do
    test -s "$output/results/$event.MATS.$mode.txt" || {
      echo "Missing rMATS output for $event $mode" >&2; exit 1;
    }
  done
done
cat > "$output/STATUS.txt" <<'EOF'
COMPLETE - exploratory region-BAM pilot; not clinically validated.
Check rmats.log read outcomes, including NH, pairing and strand exclusions.
Sample order in IncLevel1 and counts is in sample_order.txt.
The four BAMs are not independent replicates; no statistical model was fitted.
Pool PSI is read-weighted, not the mean of individual control values.
Read length 151 is a provisional setting based on sampled sequence lengths.
Variable read length does not remove its effect on effective event lengths.
Paired fr-firststrand is assumed; clipped alignments are excluded. Verify library and read length.
EOF
echo "rMATS pilot complete: $output"
