#!/usr/bin/env bash
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
for tool in Rscript samtools regtools; do
  command -v "$tool" >/dev/null || { echo "Missing required tool: $tool" >&2; exit 1; }
done
tmp="$(mktemp -d)"
trap 'if [[ -s "$tmp/patient_bank_regtools.err" ]]; then echo "Bank regtools stderr:" >&2; cat "$tmp/patient_bank_regtools.err" >&2; fi' ERR
trap 'rm -rf -- "$tmp"' EXIT

for name in one two three; do
  {
    printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n'
    printf '%s_a\t0\tchr1\t141\t60\t10M50N10M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\tXS:A:+\n' "$name"
    printf '%s_b\t0\tchr1\t141\t60\t10M50N10M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\tXS:A:+\n' "$name"
    printf '%s_c\t0\tchr1\t141\t60\t10M50N10M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\tXS:A:+\n' "$name"
  } > "$tmp/$name.sam"
  samtools view -b "$tmp/$name.sam" > "$tmp/$name.bam"
  samtools index "$tmp/$name.bam"
done
printf '%s\n%s\n' "$tmp/one.bam" "$tmp/two.bam" > "$tmp/bams.txt"
Rscript "$root/scripts/reference_pool.R" --list "$tmp/bams.txt" --output-dir "$tmp/pool" \
  --condition minus --target-reads 100 --threads 1
test "$(samtools view -c "$tmp/pool/reference_minus.bam")" = 6
test -s "$tmp/pool/reference_minus.bam.bai"
test "$(wc -l < "$tmp/pool/input_bams.txt")" -eq 2
test "$(($(wc -l < "$tmp/pool/inputs.tsv") - 1))" = 2
Rscript "$root/scripts/reference_pool.R" --list "$tmp/bams.txt" --output-dir "$tmp/merge_only" \
  --condition nt --merge-only yes --threads 1
test "$(samtools view -c "$tmp/merge_only/reference_nt.bam")" = 6
cmp "$tmp/bams.txt" "$tmp/merge_only/merge_inputs.txt"
test -s "$tmp/merge_only/reference_nt.bam.bai"
mkdir -p "$tmp/copy_source/samples" "$tmp/copy_source/jobs" "$tmp/copy_bank/samples"
printf 'COMPLETE\n' > "$tmp/copy_source/STATUS.txt"
printf 'source counts\n' > "$tmp/copy_source/input_counts.tsv"
samtools --version > "$tmp/copy_source/samtools_version.txt"
printf 'status\tinput_bam\toutput_bam\n' > "$tmp/copy_source/results.tsv"
printf 'sample_id\tperson_id\tcondition\tbam\tqc\n' > "$tmp/copy_manifest.tsv"
for name in one two; do
  dir="$tmp/copy_source/samples/$name"
  mkdir "$dir"
  cp "$tmp/$name.bam" "$dir/subsample.bam"
  cp "$tmp/$name.bam.bai" "$dir/subsample.bam.bai"
  printf 'COMPLETE\n' > "$dir/STATUS.txt"
  printf '3\n' > "$dir/observed_alignments.txt"
  printf 'bam\teligible_alignments\ttarget\tfraction\tseed\tfilters\n%s\t30000000\t20000000\t0.6666666667\t100\t-F 0x904 -q 20\n' \
    "$tmp/$name.bam" > "$dir/input.tsv"
  printf 'COMPLETE\t%s\t%s\n' "$tmp/$name.bam" "$dir/subsample.bam" >> "$tmp/copy_source/results.tsv"
  if [[ "$name" == one ]]; then condition=nt; else condition=puro; fi
  printf '%s\t%s\t%s\t%s\tpass\n' "$name" "$name" "$condition" "$dir/subsample.bam" >> "$tmp/copy_manifest.tsv"
  mkdir "$tmp/copy_bank/samples/$name"
  Rscript -e 'a <- commandArgs(TRUE); saveRDS(data.frame(sample_id=a[2], person_id=a[2], condition=a[3], bam=a[4]), file.path(a[1], "metadata.rds"))' \
    "$tmp/copy_bank/samples/$name" "$name" "$condition" "$dir/subsample.bam"
done
Rscript "$root/scripts/copy_reference_subsamples.R" --source "$tmp/copy_source" \
  --manifest "$tmp/copy_manifest.tsv" --bank "$tmp/copy_bank" --output-dir "$tmp/copied" --workers 2
grep -q '^COMPLETE' "$tmp/copied/STATUS.txt"
test "$(wc -l < "$tmp/copied/pool_nt_bams.txt")" -eq 1
test "$(wc -l < "$tmp/copied/pool_puro_bams.txt")" -eq 1
cmp "$tmp/copy_source/samples/one/subsample.bam" "$tmp/copied/samples/one/subsample.bam"
if Rscript "$root/scripts/copy_reference_subsamples.R" --source "$tmp/copy_source" \
  --manifest "$tmp/copy_manifest.tsv" --bank "$tmp/copy_bank" --output-dir "$tmp/copied" --workers 2; then
  echo "Copy must reject an existing output" >&2; exit 1
fi
printf '999\n' > "$tmp/copy_source/samples/one/observed_alignments.txt"
if Rscript "$root/scripts/copy_reference_subsamples.R" --source "$tmp/copy_source" \
  --manifest "$tmp/copy_manifest.tsv" --bank "$tmp/copy_bank" --output-dir "$tmp/copied_bad" --workers 2; then
  echo "Copy must reject inconsistent alignment counts" >&2; exit 1
fi
grep -qx 'INCOMPLETE' "$tmp/copied_bad/STATUS.txt"
Rscript "$root/scripts/reference_pool.R" --list "$tmp/bams.txt" --output-dir "$tmp/subsample" \
  --condition plus --target-reads 2 --threads 1
test -s "$tmp/subsample/reference_plus.bam.bai"
printf 'sample_id\tperson_id\tcondition\tbam\tqc\ns1\tp1\tminus\t%s\tpass\n' "$tmp/one.bam" > "$tmp/manifest.tsv"
Rscript "$root/scripts/reference_bank.R" init --bank "$tmp/bank" --reference-id GRCh38_test
Rscript "$root/scripts/reference_bank.R" add --bank "$tmp/bank" --manifest "$tmp/manifest.tsv"
Rscript "$root/scripts/count_pool_junctions.R" --pool-dir "$tmp/merge_only" \
  --condition nt --bank "$tmp/bank" --output-dir "$tmp/pool_counts"
regtools junctions extract -s XS -a 8 -m 50 -M 500000 "$tmp/merge_only/reference_nt.bam" > "$tmp/pool_expected.bed"
cmp "$tmp/pool_expected.bed" "$tmp/pool_counts/junctions.bed"
Rscript -e 'a <- commandArgs(TRUE); i <- readRDS(file.path(a[1], "inventory.rds")); d <- readRDS(file.path(a[1], i$filename)); stopifnot(nrow(d) == 1L, d$reads == 6L, d$start == 150L, d$end == 200L)' "$tmp/pool_counts"
grep -q '^COMPLETE' "$tmp/pool_counts/STATUS.txt"
printf 'sample_id\tperson_id\tcondition\tbam\tqc\ns1\tp1\tminus\t%s\tpass\ns2\tp2\tminus\t%s\tpass\ns3\tp3\tplus\t%s\tpass\n' "$tmp/one.bam" "$tmp/two.bam" "$tmp/three.bam" > "$tmp/parallel.tsv"
Rscript "$root/scripts/reference_bank.R" init --bank "$tmp/parallel" --reference-id GRCh38_test
Rscript "$root/scripts/reference_bank.R" add --bank "$tmp/parallel" --manifest "$tmp/parallel.tsv" --workers 2
test -s "$tmp/parallel/samples/s1/metadata.rds"
test -s "$tmp/parallel/samples/s2/metadata.rds"
test -s "$tmp/parallel/samples/s3/metadata.rds"
printf 'sample_id\tperson_id\tcondition\tbam\tqc\ns2\tp2\tminus\t%s\tpass\n' "$tmp/two.bam" > "$tmp/manifest.tsv"
Rscript "$root/scripts/reference_bank.R" add --bank "$tmp/bank" --manifest "$tmp/manifest.tsv"
Rscript "$root/scripts/reference_bank.R" add --bank "$tmp/bank" --manifest "$tmp/manifest.tsv"
printf 'sample_id\tperson_id\tcondition\tbam\tqc\ns3\tp3\tplus\t%s\tpass\n' "$tmp/three.bam" > "$tmp/manifest.tsv"
Rscript "$root/scripts/reference_bank.R" add --bank "$tmp/bank" --manifest "$tmp/manifest.tsv"
Rscript -e 'args <- commandArgs(TRUE); for (id in c("s1", "s2", "s3")) { a <- file.path(args[1], "samples", id); b <- file.path(args[2], "samples", id); ia <- readRDS(file.path(a, "inventory.rds")); ib <- readRDS(file.path(b, "inventory.rds")); stopifnot(identical(ia, ib), identical(readRDS(file.path(a, "metadata.rds")), readRDS(file.path(b, "metadata.rds")))); for (f in ia$filename) stopifnot(identical(readRDS(file.path(a, f)), readRDS(file.path(b, f)))) }' "$tmp/bank" "$tmp/parallel"
regtools junctions extract -s XS -a 8 -m 50 -M 500000 "$tmp/one.bam" > "$tmp/patient.bed"
test -s "$tmp/patient.bed"
{
  printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n'
  for i in $(seq 1 64); do
    printf 'sample_%s\t0\tchr1\t141\t60\t10M50N10M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\tXS:A:+\n' "$i"
  done
  printf 'low_mapq\t0\tchr1\t141\t10\t10M50N10M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\tXS:A:+\n'
  printf 'secondary\t256\tchr1\t141\t60\t10M50N10M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\tXS:A:+\n'
} > "$tmp/preprocess.sam"
samtools view -b "$tmp/preprocess.sam" > "$tmp/preprocess.bam"
samtools index "$tmp/preprocess.bam"
samtools view -b "$tmp/preprocess.bam" chr1:100-300 > "$tmp/region.bam"
mkdir "$tmp/bank_patient"
Rscript -e '
  a <- commandArgs(TRUE)
  source(file.path(a[1], "scripts", "reference_bank.R"))
  runner <- function(command, args, stdout, stderr) {
    if (command == "samtools" && "-c" %in% args) {
      writeLines("40000000", stdout)
      writeLines(character(), stderr)
    } else run_checked(command, args, stdout, stderr)
  }
  prepare_bank_patient_junctions(file.path(a[2], "preprocess.bam"), file.path(a[2], "region.bam"),
                                 "patient", file.path(a[2], "bank_patient"), a[2], runner)
' "$root" "$tmp"
samtools view -b -F 0x904 -q 20 --subsample-seed 100 --subsample 0.5000000000 \
  "$tmp/preprocess.bam" > "$tmp/expected.bam"
samtools index "$tmp/expected.bam"
samtools view "$tmp/expected.bam" chr1:100-300 > "$tmp/expected.sam"
samtools view "$tmp/bank_patient/patient.bank_subsample.bam" > "$tmp/actual.sam"
cmp "$tmp/expected.sam" "$tmp/actual.sam"
test -s "$tmp/actual.sam"
if grep -E '^(low_mapq|secondary)[[:space:]]' "$tmp/actual.sam"; then
  echo "Filtered reads were retained in bank preprocessing" >&2; exit 1
fi
regtools junctions extract -s XS -a 8 -m 50 -M 500000 "$tmp/expected.bam" > "$tmp/expected_junctions.bed"
cmp "$tmp/expected_junctions.bed" "$tmp/bank_patient/patient.bank_junctions.bed"
Rscript -e '
  a <- commandArgs(TRUE)
  source(file.path(a[1], "scripts", "reference_bank.R"))
  bank <- file.path(a[2], "bank")
  selected <- select_automatic_bank_controls(bank, "s1")
  stopifnot(identical(selected$excluded$sample_id, "s1"))
  nt <- selected$selected[selected$selected$condition == "nt", , drop = FALSE]
  stopifnot(identical(nt$sample_id, "s2"))
  metrics <- bank_sample_metrics(bank, bank_samples(bank))
  stopifnot(nrow(metrics) == 3L, all(metrics$total_junctions == 1),
            all(metrics$total_junction_reads == 3))
  compare_samples(list("--bank" = bank, "--condition" = "nt",
                       "--junctions" = file.path(a[2], "patient.bed"),
                       "--region" = "chr1:100-300", "--output-dir" = file.path(a[2], "auto_compare")), nt)
  stopifnot(any(grepl("Patient person ID: unverified",
                      readLines(file.path(a[2], "auto_compare", "STATUS.txt")), fixed = TRUE)))
' "$root" "$tmp"
printf 's2\n' > "$tmp/controls.txt"
Rscript "$root/scripts/reference_bank.R" compare --bank "$tmp/bank" --patient p1 --condition minus \
  --junctions "$tmp/patient.bed" --region chr1:100-300 --controls "$tmp/controls.txt" --output-dir "$tmp/compare"
grep -q observed "$tmp/compare/comparison.tsv"
printf 's1\n' > "$tmp/controls.txt"
if Rscript "$root/scripts/reference_bank.R" compare --bank "$tmp/bank" --patient p1 --condition minus \
  --junctions "$tmp/patient.bed" --region chr1:100-300 --controls "$tmp/controls.txt" --output-dir "$tmp/self"; then
  echo "Expected self-control rejection" >&2
  exit 1
fi
echo "Reference workflow integration tests passed."
