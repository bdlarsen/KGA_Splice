#!/usr/bin/env bash
set -euo pipefail

[[ $# == 1 && -d "$1" ]] || { echo "Provide an empty scratch directory" >&2; exit 1; }
scratch="$(cd "$1" && pwd)"
[[ -z "$(ls -A "$scratch")" ]] || { echo "Scratch directory must be empty" >&2; exit 1; }
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
base="$scratch/pipeline"
output="$scratch/results_out"
ref="$base/references"
mkdir -p "$scratch/bin" "$scratch/bams" "$base/bin" "$base/config" "$base/scripts" \
  "$ref/spliceai_lookup/google_cloud_run_services" "$ref/genome" "$ref/annotation" \
  "$ref/splicewiz_reference" "$ref/vep/homo_sapiens_refseq/115_GRCh38" "$output"
for file in "$base/scripts/run_analysis.R" "$base/scripts/clinical_core.R" \
  "$base/scripts/report_core.R" "$base/scripts/reference_bank.R" \
  "$base/scripts/pool_counts_core.R" \
  "$base/scripts/gene_models.R" "$base/scripts/gene_model_screen.R" \
  "$base/scripts/reference_core.R" "$base/scripts/intron_exploratory.R" \
  "$base/scripts/vep_online_lookup.py" \
  "$base/scripts/exon_counts_worker.R" "$base/scripts/quantify_exons.R" \
  "$base/scripts/host_igv_snapshot.R" "$base/scripts/igv_snapshot_core.R" \
  "$ref/spliceai_lookup/google_cloud_run_services/sai10k_predictions.py" \
  "$ref/genome/genome.fa" "$ref/genome/genome.fa.fai" \
  "$base/scripts/run_chek2_splicewiz.R" \
  "$base/scripts/build_splicewiz_reference.R" \
  "$base/scripts/pilot_chek2_fraser_psi.R" "$base/scripts/pilot_chek2_rmats_psi.sh" \
  "$base/scripts/render_psi_pilot.R" "$base/scripts/psi_summary.R" \
  "$ref/annotation/refseq_grch38.gtf"; do
  printf 'fixture\n' > "$file"
done
printf 'fixture\n' > "$ref/splicewiz_reference/SpliceWiz.ref.gz"
printf 'fixture\n' > "$ref/splicewiz_reference/settings.Rds"
pool_root="$ref/pools"
for condition in nt puro; do
  pool="$pool_root/reads/$condition"
  counts="$pool_root/junction_counts/$condition"
  mkdir -p "$pool" "$counts"
  printf 'COMPLETE - visual reference only; test\n' > "$pool/STATUS.txt"
  printf 'COMPLETE - pooled junction counts; test\n' > "$counts/STATUS.txt"
  for file in condition.txt input_bams.txt inputs.tsv "reference_${condition}.bam" "reference_${condition}.bam.bai"; do printf 'fixture\n' > "$pool/$file"; done
  for file in metadata.rds inventory.rds; do printf 'fixture\n' > "$counts/$file"; done
done
cp "$root/bin/run_pipeline.sh" "$base/bin/run_pipeline.sh"
cp "$root/config/paths.env" "$base/config/paths.env"
printf '#!/usr/bin/env bash\nexec bash "%s/bin/run_pipeline.sh" "$@"\n' "$base" > "$scratch/launcher.sh"
export KGA_OUTPUT_BASE="$output" KGA_SPLICEWIZ_REF="$ref/splicewiz_reference"
unset KGA_IMAGE KGA_EXPECTED_IMAGE
cat > "$scratch/bin/docker" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
case "$1" in
  image)
    printf '%s\n' "$@" > "$MOCK_INSPECT_ARGS"
    if [[ "$*" == *'org.kga.splice-pipeline.psi.version'* ]]; then
      printf '%s\n' "${MOCK_PSI_VERSION:-1}"
      exit 0
    fi
    printf '%s %s\n' "${MOCK_IMAGE:-sha256:0fcc6c55625fc7d1e859f28dd401c15e59560ea21d6316871f1340d71f69dce9}" \
      "${MOCK_SPLICEWIZ_VERSION:-1.12.0}" ;;
  run)
    printf '%s\n' "$@" > "$MOCK_ARGS"
    exit "${MOCK_STATUS:-0}" ;;
  *) exit 2 ;;
esac
MOCK
cat > "$scratch/bin/df" <<'MOCK'
#!/usr/bin/env bash
echo "Mock disk report"
MOCK
chmod +x "$scratch/bin/docker" "$scratch/bin/df"
export PATH="$scratch/bin:$PATH" MOCK_ARGS="$scratch/docker_args" MOCK_INSPECT_ARGS="$scratch/docker_inspect_args"

args=(--variant 22-28725241-AC-A --gene CHEK2 --tx NM_007194.4 \
  --samples 123,456 --genotype het --bam "$scratch/bams")
bash "$scratch/launcher.sh" "${args[@]}"
grep -Fx -- '--network' "$MOCK_ARGS" >/dev/null
grep -Fx -- 'none' "$MOCK_ARGS" >/dev/null
grep -Fx -- '123,456' "$MOCK_ARGS" >/dev/null
grep -Fx -- '-exon-script' "$MOCK_ARGS" >/dev/null
grep -Fx -- '-gene-models' "$MOCK_ARGS" >/dev/null
grep -Fx -- '-psi' "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$base/scripts/psi_summary.R,dst=/opt/kga-splice/scripts/psi_summary.R,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- '-splicewiz-reference' "$MOCK_ARGS" >/dev/null
grep -Fx -- "$ref/splicewiz_reference" "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$ref/splicewiz_reference,dst=$ref/splicewiz_reference,readonly" "$MOCK_ARGS" >/dev/null
if MOCK_PSI_VERSION=missing bash "$scratch/launcher.sh" "${args[@]}"; then
  echo "PSI-enabled paired run must require a PSI image" >&2; exit 1
fi
grep -Fx -- '-pool-nt' "$MOCK_ARGS" >/dev/null
grep -Fx -- "$pool_root/reads/nt" "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$pool_root/reads,dst=$pool_root/reads,readonly" "$MOCK_ARGS" >/dev/null
if grep -Fx -- '-refs' "$MOCK_ARGS" >/dev/null; then echo "Unexpected legacy reference" >&2; exit 1; fi
grep -Fx -- "type=bind,src=$base/scripts/gene_models.R,dst=/opt/kga-splice/scripts/gene_models.R,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- '-project-dir' "$MOCK_ARGS" >/dev/null
run_dir="$(find "$output" -mindepth 1 -maxdepth 1 -type d -name '123_CHEK2_*' -print)"
[[ -d "$run_dir/tmp" && -f "$run_dir/tmp/launcher_provenance.txt" && ! -d "$run_dir/output" ]]
grep -Fx -- "Image-ID: sha256:0fcc6c55625fc7d1e859f28dd401c15e59560ea21d6316871f1340d71f69dce9" "$run_dir/tmp/report_provenance.txt" >/dev/null
grep -Fx -- "Server: $(hostname)" "$run_dir/tmp/report_provenance.txt" >/dev/null
work_root="$base/work/tmp"
work_dir="$(sed -n 's/^Temporary working directory: //p' "$run_dir/tmp/launcher_provenance.txt")"
[[ "$work_dir" == "$work_root/"* && -d "$work_dir/cache" && -d "$work_dir/matplotlib" ]]
grep -Fx -- "type=bind,src=$scratch/bams,dst=$scratch/bams,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$work_dir,dst=/tmp" "$MOCK_ARGS" >/dev/null
for env_var in TMPDIR=/tmp TMP=/tmp TEMP=/tmp XDG_CACHE_HOME=/tmp/cache MPLCONFIGDIR=/tmp/matplotlib; do
  grep -Fx -- "$env_var" "$MOCK_ARGS" >/dev/null
done
grep -Fx -- "type=bind,src=$base/scripts/report_core.R,dst=/opt/kga-splice/scripts/report_core.R,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- 'sha256:0fcc6c55625fc7d1e859f28dd401c15e59560ea21d6316871f1340d71f69dce9' "$MOCK_ARGS" >/dev/null
mkdir "$scratch/no_psi_output"
bash "$scratch/launcher.sh" "${args[@]}" --no-psi --output "$scratch/no_psi_output"
grep -Fx -- 'no' "$MOCK_ARGS" >/dev/null
if grep -Fx -- "type=bind,src=$base/scripts/psi_summary.R,dst=/opt/kga-splice/scripts/psi_summary.R,readonly" "$MOCK_ARGS" >/dev/null; then
  echo "Disabled PSI must not mount PSI scripts" >&2; exit 1
fi
mkdir "$scratch/no_splicewiz_output"
bash "$scratch/launcher.sh" "${args[@]}" --output "$scratch/no_splicewiz_output" --no-splicewiz
if grep -Fx -- '-splicewiz-reference' "$MOCK_ARGS" >/dev/null; then
  echo "Disabled SpliceWiz must not pass a reference argument" >&2; exit 1
fi
if grep -F -- "$ref/splicewiz_reference" "$MOCK_ARGS" >/dev/null; then
  echo "Disabled SpliceWiz must not mount its reference" >&2; exit 1
fi
cat > "$scratch/bin/Rscript" <<'MOCK'
#!/usr/bin/env bash
if [[ "$1" != -e ]]; then printf '%s\n' "$@" > "$MOCK_HOST_ARGS"; exit "${MOCK_HOST_STATUS:-0}"; fi
MOCK
cat > "$scratch/bin/xvfb-run" <<'MOCK'
#!/usr/bin/env bash
exit 0
MOCK
cat > "$scratch/bin/igv" <<'MOCK'
#!/usr/bin/env bash
exit 0
MOCK
cat > "$scratch/bin/bwrap" <<'MOCK'
#!/usr/bin/env bash
exit "${MOCK_BWRAP_STATUS:-0}"
MOCK
chmod +x "$scratch/bin/Rscript" "$scratch/bin/xvfb-run" "$scratch/bin/igv" "$scratch/bin/bwrap"
export MOCK_HOST_ARGS="$scratch/host_args"
if bash "$scratch/launcher.sh" "${args[@]}" --host-igv "$scratch/bin/igv"; then
  echo "Host IGV must require network isolation confirmation" >&2; exit 1
fi
bash "$scratch/launcher.sh" "${args[@]}" --host-igv "$scratch/bin/igv" --host-igv-isolated
grep -Fx -- "$scratch/bin/igv" "$MOCK_HOST_ARGS" >/dev/null
grep -Fx -- '--network-isolated' "$MOCK_HOST_ARGS" >/dev/null
grep -Fx -- '--pending-report' "$MOCK_HOST_ARGS" >/dev/null
grep -Fx -- '-host-igv-pending' "$MOCK_ARGS" >/dev/null
if MOCK_HOST_STATUS=8 bash "$scratch/launcher.sh" "${args[@]}" --host-igv "$scratch/bin/igv" --host-igv-isolated; then
  echo "Host snapshot failure must be visible" >&2; exit 1
else
  [[ $? == 2 ]] || { echo "Incorrect snapshot failure code" >&2; exit 1; }
fi
rm -f "$MOCK_ARGS" "$MOCK_HOST_ARGS"
if MOCK_BWRAP_STATUS=1 bash "$scratch/launcher.sh" "${args[@]}" --host-igv "$scratch/bin/igv" --host-igv-isolated; then
  echo "Unavailable isolation must fail preflight" >&2; exit 1
fi
[[ ! -e "$MOCK_ARGS" && ! -e "$MOCK_HOST_ARGS" ]] || { echo "Preflight ran Docker or IGV" >&2; exit 1; }
if MOCK_STATUS=7 bash "$scratch/launcher.sh" "${args[@]}" --host-igv "$scratch/bin/igv" --host-igv-isolated; then
  echo "Docker failure must not run host IGV" >&2; exit 1
fi
[[ ! -e "$MOCK_HOST_ARGS" ]] || { echo "Host IGV ran after failed Docker" >&2; exit 1; }

printf 'fixture\n' > "$scratch/variant.vcf"
mkdir "$scratch/custom"
bash "$scratch/launcher.sh" --variant "$scratch/variant.vcf" --gene CHEK2 --tx NM_1.1 \
  --samples 789 --genotype unknown --bam "$scratch/bams" --output "$scratch/custom" --yes
grep -Fx -- "type=bind,src=$scratch/variant.vcf,dst=$scratch/variant.vcf,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- '789' "$MOCK_ARGS" >/dev/null
custom_dir="$(find "$scratch/custom" -mindepth 1 -maxdepth 1 -type d -name '789_CHEK2_*' -print)"
[[ -d "$custom_dir/tmp" && ! -d "$custom_dir/output" ]]
custom_work="$(sed -n 's/^Temporary working directory: //p' "$custom_dir/tmp/launcher_provenance.txt")"
[[ "$custom_work" == "$work_root/"* && "$custom_work" != "$work_dir" && -d "$custom_work" ]]
grep -Fx -- "type=bind,src=$custom_work,dst=/tmp" "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$custom_dir,dst=$custom_dir" "$MOCK_ARGS" >/dev/null

mkdir "$scratch/bank"
printf 'control_nt\n' > "$scratch/nt.txt"
printf 'control_puro\n' > "$scratch/puro.txt"
bash "$scratch/launcher.sh" "${args[@]}" --bank "$scratch/bank" --bank-person P1 \
  --bank-approved --bank-nt "$scratch/nt.txt" --bank-puro "$scratch/puro.txt"
grep -Fx -- "type=bind,src=$scratch/bank,dst=/kga-bank,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$scratch/nt.txt,dst=/kga-controls-nt,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- '-bank-approved' "$MOCK_ARGS" >/dev/null
grep -Fx -- '/kga-controls-puro' "$MOCK_ARGS" >/dev/null
bash "$scratch/launcher.sh" "${args[@]}" --bank "$scratch/bank" --bank-person P1 \
  --bank-approved --bank-nt "$scratch/nt.txt" --bank-puro "$scratch/puro.txt" --bank-subsample-20m
grep -Fx -- '-bank-subsample-20m' "$MOCK_ARGS" >/dev/null
bash "$scratch/launcher.sh" "${args[@]}" --bank "$scratch/bank" --bank-approved --bank-auto-controls --bank-subsample-20m
grep -Fx -- '-bank-auto-controls' "$MOCK_ARGS" >/dev/null
KGA_BANK_DIR="$scratch/bank" bash "$scratch/launcher.sh" "${args[@]}" --bank-approved --bank-auto-controls
grep -Fx -- "type=bind,src=$scratch/bank,dst=/kga-bank,readonly" "$MOCK_ARGS" >/dev/null
mkdir "$scratch/other_bank"
KGA_BANK_DIR="$scratch/other_bank" bash "$scratch/launcher.sh" "${args[@]}" \
  --bank "$scratch/bank" --bank-approved --bank-auto-controls
grep -Fx -- "type=bind,src=$scratch/bank,dst=/kga-bank,readonly" "$MOCK_ARGS" >/dev/null
KGA_BANK_DIR="$scratch/bank" bash "$scratch/launcher.sh" "${args[@]}"
if grep -Fx -- '-bank' "$MOCK_ARGS" >/dev/null; then
  echo "Configuring a bank must not enable an unapproved comparison" >&2; exit 1
fi
printf '/example/G150-123-A_sample.bam\n' > "$scratch/pool_candidates.txt"
if bash "$scratch/launcher.sh" "${args[@]}" --pool-candidate-list "$scratch/pool_candidates.txt"; then
  echo "Legacy candidate list must be rejected with matched pools" >&2; exit 1
fi
printf 'INCOMPLETE\n' > "$pool_root/reads/puro/STATUS.txt"
if bash "$scratch/launcher.sh" "${args[@]}"; then echo "Incomplete pool must fail" >&2; exit 1; fi
printf 'COMPLETE - visual reference only; test\n' > "$pool_root/reads/puro/STATUS.txt"
if bash "$scratch/launcher.sh" "${args[@]}" --bank "$scratch/bank" --bank-approved \
  --bank-auto-controls --bank-nt "$scratch/nt.txt"; then
  echo "Automatic selection must reject explicit control lists" >&2; exit 1
fi
if bash "$scratch/launcher.sh" "${args[@]}" --bank-subsample-20m; then
  echo "Bank subsampling must require a bank and approval" >&2; exit 1
fi
exon_id=sha256:0fcc6c55625fc7d1e859f28dd401c15e59560ea21d6316871f1340d71f69dce9
MOCK_IMAGE="$exon_id" bash "$scratch/launcher.sh" "${args[@]}" --exon-counts --exon-image-id "$exon_id"
grep -Fx -- "type=bind,src=$base/scripts/quantify_exons.R,dst=/opt/kga-splice/scripts/quantify_exons.R,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- '-exon-script' "$MOCK_ARGS" >/dev/null
if bash "$scratch/launcher.sh" "${args[@]}" --exon-counts --exon-image-id sha256:aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa; then
  echo "Exon counts require the verified main image ID" >&2; exit 1
fi
bash "$scratch/launcher.sh" "${args[@]}" --exon-counts
grep -Fx -- '-exon-script' "$MOCK_ARGS" >/dev/null
mkdir "$scratch/control_bams"
bash "$scratch/launcher.sh" "${args[@]}" --bank "$scratch/bank" --bank-person P1 \
  --bank-approved --bank-nt "$scratch/nt.txt" --bank-puro "$scratch/puro.txt" \
  --intron-root "$scratch/control_bams"
grep -Fx -- "type=bind,src=$scratch/control_bams,dst=$scratch/control_bams,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- '-intron-root' "$MOCK_ARGS" >/dev/null
mkdir "$scratch/bam space \$(false)" "$scratch/output space"
escaped_bam="$scratch/bam space \$(false)"
escaped_output="$scratch/output space"
bash "$scratch/launcher.sh" --variant 22-1-A-G --gene CHEK2 --tx NM_1.1 \
  --samples 789 --genotype unknown --bam "$escaped_bam" --output "$escaped_output" \
  --bank "$scratch/bank" --bank-person P1 --bank-approved --bank-condition nt \
  --bank-nt "$scratch/nt.txt" --intron-root "$scratch/control_bams" \
  --exon-counts --exon-image-id "$exon_id"
escaped_run="$(find "$escaped_output" -mindepth 1 -maxdepth 1 -type d -name '789_CHEK2_*' -print)"
replay="$(sed -n 's/^Reconstructed launcher command: //p' "$escaped_run/tmp/report_provenance.txt")"
eval "roundtrip=( $replay )"
expected=(env "KGA_IMAGE=kga-splice-pipeline:1.0.0" "KGA_EXPECTED_IMAGE=$exon_id" \
  bash "$base/bin/run_pipeline.sh" --variant 22-1-A-G --gene CHEK2 --tx NM_1.1 \
  --samples 789 --genotype unknown --bam "$escaped_bam" --output "$escaped_output" \
  --bank "$scratch/bank" --bank-person P1 --bank-approved --bank-nt "$scratch/nt.txt" \
  --bank-condition nt --intron-root "$scratch/control_bams" --exon-counts --exon-image-id "$exon_id")
[[ ${#roundtrip[@]} == ${#expected[@]} ]]
for i in "${!expected[@]}"; do [[ "${roundtrip[i]}" == "${expected[i]}" ]]; done
if bash "$scratch/launcher.sh" "${args[@]}" --intron-root "$scratch/control_bams"; then
  echo "Intron analysis requires bank" >&2; exit 1
fi
if bash "$scratch/launcher.sh" "${args[@]}" --bank "$scratch/bank" --bank-person P1 \
  --bank-nt "$scratch/nt.txt" --bank-puro "$scratch/puro.txt"; then
  echo "Bank approval must be explicit" >&2; exit 1
fi
bash "$scratch/launcher.sh" --variant 22-1-A-G --gene CHEK2 --tx NM_1.1 \
  --samples 789 --genotype unknown --bam "$scratch/bams" --yes --bank "$scratch/bank" \
  --bank-person P1 --bank-approved --bank-condition nt --bank-nt "$scratch/nt.txt"
grep -Fx -- '-bank-condition' "$MOCK_ARGS" >/dev/null
if bash "$scratch/launcher.sh" --variant 22-1-A-G --gene CHEK2 --tx NM_1.1 \
  --samples 789 --genotype unknown --bam "$scratch/bams" --yes --bank "$scratch/bank" \
  --bank-person P1 --bank-approved --bank-nt "$scratch/nt.txt"; then
  echo "Single-sample bank comparison must specify treatment" >&2; exit 1
fi

if bash "$scratch/launcher.sh" "${args[@]}" --output "$scratch/nonexistent"; then
  echo "Missing output directory should fail" >&2; exit 1
fi
if bash "$scratch/launcher.sh" "${args[@]}" --output "$output" --output "$scratch/custom"; then
  echo "Duplicate output argument should fail" >&2; exit 1
fi

if bash "$scratch/launcher.sh" --variant 22-1-A-G --gene CHEK2 --tx NM_1.1 \
  --samples 123,123 --genotype het --bam "$scratch/bams" --yes; then
  echo "Duplicate samples should fail" >&2; exit 1
fi
if KGA_EXPECTED_IMAGE=sha256:expected MOCK_IMAGE=sha256:wrong \
  bash "$scratch/launcher.sh" "${args[@]}"; then
  echo "Unexpected image should fail" >&2; exit 1
fi
if MOCK_SPLICEWIZ_VERSION=1.11.0 bash "$scratch/launcher.sh" "${args[@]}"; then
  echo "Image without the pinned SpliceWiz version should fail" >&2; exit 1
fi

splicewiz_reference="$ref/splicewiz_reference"
splicewiz_output="$scratch/splicewiz_results"
mkdir -p "$splicewiz_output"
KGA_IMAGE=kga-splice-pipeline:test \
  bash "$scratch/launcher.sh" "${args[@]}" --output "$splicewiz_output" \
  --splicewiz-reference "$splicewiz_reference"
grep -Fx -- "kga-splice-pipeline:test" "$MOCK_INSPECT_ARGS" >/dev/null
grep -Fx -- "-splicewiz-reference" "$MOCK_ARGS" >/dev/null
grep -Fx -- "$splicewiz_reference" "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$splicewiz_reference,dst=$splicewiz_reference,readonly" "$MOCK_ARGS" >/dev/null
grep -Fx -- "type=bind,src=$base/scripts/run_chek2_splicewiz.R,dst=/opt/kga-splice/scripts/run_chek2_splicewiz.R,readonly" "$MOCK_ARGS" >/dev/null
splicewiz_run_dir="$(find "$splicewiz_output" -mindepth 1 -maxdepth 1 -type d -name '123_CHEK2_*')"
grep -F "SpliceWiz reference: $splicewiz_reference" \
  "$splicewiz_run_dir/tmp/launcher_provenance.txt" >/dev/null
grep -Fx "Image: kga-splice-pipeline:test" \
  "$splicewiz_run_dir/tmp/report_provenance.txt" >/dev/null
grep -F "KGA_IMAGE=kga-splice-pipeline:test" \
  "$splicewiz_run_dir/tmp/report_provenance.txt" >/dev/null
grep -F -- "--splicewiz-reference $splicewiz_reference" \
  "$splicewiz_run_dir/tmp/report_provenance.txt" >/dev/null
if MOCK_STATUS=7 bash "$scratch/launcher.sh" "${args[@]}"; then
  echo "Docker failure should propagate" >&2; exit 1
else
  status=$?
  [[ "$status" == 7 ]] || { echo "Wrong Docker exit status: $status" >&2; exit 1; }
fi
cat > "$scratch/bin/python3" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$@" > "$MOCK_PYTHON_ARGS"
output_dir=
for ((i = 1; i <= $#; i++)); do
  if [[ "${!i}" == --output-dir && $((i + 1)) -le $# ]]; then
    next=$((i + 1)); output_dir="${!next}"
  fi
done
[[ -n "$output_dir" ]] || exit 2
mkdir "$output_dir"
printf '[{"input":"22 28725241 . AC A . . ."}]\n' > "$output_dir/response.json"
printf 'status\tFeature\nannotation_present\tNM_007194.4\n' > "$output_dir/annotations.tsv"
printf '{"assembly":"GRCh38","refseq_requested":true}\n' > "$output_dir/provenance.json"
MOCK
chmod +x "$scratch/bin/python3"
export MOCK_PYTHON_ARGS="$scratch/python_args"
online_output="$scratch/online_results"
mkdir "$online_output"
mv "$ref/vep" "$ref/vep.saved"
bash "$scratch/launcher.sh" "${args[@]}" --output "$online_output" --online-vep
grep -Fx -- '-online-vep' "$MOCK_ARGS" >/dev/null
if grep -F -- "$ref/vep" "$MOCK_ARGS" >/dev/null; then
  echo "Online VEP must not require or mount the local VEP cache" >&2; exit 1
fi
grep -Fx -- '22-28725241-AC-A' "$MOCK_PYTHON_ARGS" >/dev/null
grep -Fx -- 'CHEK2' "$MOCK_PYTHON_ARGS" >/dev/null
grep -Fx -- 'NM_007194.4' "$MOCK_PYTHON_ARGS" >/dev/null
if grep -Fx -- '123,456' "$MOCK_PYTHON_ARGS" >/dev/null; then
  echo "Sample identifiers must not be sent to online VEP client" >&2; exit 1
fi
online_run_dir="$(find "$online_output" -mindepth 1 -maxdepth 1 -type d -name '123_CHEK2_*')"
grep -F "VEP mode: online Ensembl REST RefSeq" "$online_run_dir/tmp/launcher_provenance.txt" >/dev/null
grep -F -- "--online-vep" "$online_run_dir/tmp/report_provenance.txt" >/dev/null
echo "Launcher tests passed."
