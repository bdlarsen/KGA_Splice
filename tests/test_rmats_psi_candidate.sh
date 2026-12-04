#!/usr/bin/env bash
set -euo pipefail

for tool in samtools conda Rscript; do
  command -v "$tool" >/dev/null || { echo "Missing required tool: $tool" >&2; exit 1; }
done
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT

cat > "$tmp/annotation.gtf" <<'GTF'
chr1	synthetic	exon	101	200	.	+	.	gene_id "GENE1"; transcript_id "INCLUDED"; gene_name "GENE1";
chr1	synthetic	exon	301	400	.	+	.	gene_id "GENE1"; transcript_id "INCLUDED"; gene_name "GENE1";
chr1	synthetic	exon	501	600	.	+	.	gene_id "GENE1"; transcript_id "INCLUDED"; gene_name "GENE1";
chr1	synthetic	exon	101	200	.	+	.	gene_id "GENE1"; transcript_id "SKIPPED"; gene_name "GENE1";
chr1	synthetic	exon	501	600	.	+	.	gene_id "GENE1"; transcript_id "SKIPPED"; gene_name "GENE1";
GTF
{
  printf '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n'
  seq100="$(printf '%100s' '' | tr ' ' A)"
  qual100="$(printf '%100s' '' | tr ' ' I)"
  for i in 1 2 3 4; do
    printf 'include_up_%s\t0\tchr1\t151\t60\t50M100N50M\t*\t0\t0\t%s\t%s\tNH:i:1\n' "$i" "$seq100" "$qual100"
    printf 'include_down_%s\t0\tchr1\t351\t60\t50M100N50M\t*\t0\t0\t%s\t%s\tNH:i:1\n' "$i" "$seq100" "$qual100"
  done
  for i in 1 2; do
    printf 'skip_%s\t0\tchr1\t151\t60\t50M300N50M\t*\t0\t0\t%s\t%s\tNH:i:1\n' "$i" "$seq100" "$qual100"
  done
} > "$tmp/reads.sam"
samtools sort -o "$tmp/reads.bam" "$tmp/reads.sam"
samtools index "$tmp/reads.bam"
printf '%s\n' "$tmp/reads.bam" > "$tmp/b1.txt"
mkdir "$tmp/result" "$tmp/work"
conda run --no-capture-output -n kga_rmats rmats.py \
  --b1 "$tmp/b1.txt" --gtf "$tmp/annotation.gtf" -t single \
  --libType fr-unstranded --readLength 100 --anchorLength 1 \
  --nthread 1 --statoff --od "$tmp/result" --tmp "$tmp/work" 2>&1 | tee "$tmp/rmats.log"
grep -Eq '^USED:[[:space:]]*10[[:space:]]*$' "$tmp/rmats.log" || {
  echo "Expected rMATS to use all 10 synthetic reads" >&2
  exit 1
}

Rscript - "$tmp/result/SE.MATS.JC.txt" <<'RSCRIPT'
path <- commandArgs(trailingOnly = TRUE)[1L]
if (!file.exists(path)) stop("rMATS SE output is missing")
x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
required <- c("chr", "exonStart_0base", "exonEnd", "IJC_SAMPLE_1",
              "SJC_SAMPLE_1", "IncFormLen", "SkipFormLen", "IncLevel1")
if (!all(required %in% names(x))) stop("Missing rMATS output columns")
x <- x[x$chr == "chr1" & x$exonStart_0base == 300 & x$exonEnd == 400, , drop = FALSE]
if (nrow(x) != 1L) stop("Expected exactly one synthetic skipped-exon event")
if (x$IJC_SAMPLE_1 != 8 || x$SJC_SAMPLE_1 != 2)
    stop("Unexpected synthetic inclusion or skipping counts: ",
         x$IJC_SAMPLE_1, ", ", x$SJC_SAMPLE_1)
if (x$IncFormLen <= 0 || x$SkipFormLen <= 0) stop("Invalid effective lengths")
expected <- (8 / x$IncFormLen) / ((8 / x$IncFormLen) + (2 / x$SkipFormLen))
observed <- as.numeric(x$IncLevel1)
if (!is.finite(observed) || abs(observed - expected) > 0.001)
    stop("rMATS PSI does not match length-normalized synthetic counts")
cat("rMATS synthetic skipped exon: inclusion=8 skipping=2 PSI=", observed,
    "; expected=", expected, "\n", sep = "")
RSCRIPT
echo "rMATS synthetic PSI test passed; no statistical model was fitted."
