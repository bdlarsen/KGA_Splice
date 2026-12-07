#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
for file in "$root/config/paths.env" "$root/config/local.env.example"; do
  if LC_ALL=C grep -q $'\r' "$file"; then
    echo "ERROR: Configuration file contains carriage returns: $file" >&2
    exit 1
  fi
done
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
mkdir -p "$tmp/project/bin" "$tmp/project/config"
cp "$root/bin/configure_paths.sh" "$tmp/project/bin/"
cp "$root/config/paths.env" "$tmp/project/config/"
project="$tmp/project"
config="$project/config/local.env"

if printf '\n' | bash "$project/bin/configure_paths.sh" > "$tmp/incomplete.log" 2>&1; then
  echo "Incomplete input must fail" >&2; exit 1
fi
[[ ! -e "$config" ]]

printf '%s\n' '' 'relative' '/external/genome with spaces.fa' '' '/external/vep' \
  '' '' '' '' '/external/results $literal' '' |
  bash "$project/bin/configure_paths.sh" > "$tmp/configure.log" 2>&1
grep -q 'ERROR: Enter an absolute path' "$tmp/configure.log"
KGA_ROOT="$project"
source "$project/config/paths.env"
[[ "$KGA_GENOME_FA" == '/external/genome with spaces.fa' ]]
[[ "$KGA_VEP_REFS" == '/external/vep' ]]
[[ "$KGA_VEP_CACHE" == '/external/vep/homo_sapiens_refseq/115_GRCh38' ]]
[[ "$KGA_OUTPUT_BASE" == '/external/results $literal' ]]
[[ "$KGA_GTF" == "$project/references/annotation/refseq_grch38.gtf" ]]
cp "$config" "$tmp/original"
bash "$project/bin/configure_paths.sh" < /dev/null > "$tmp/existing.log"
cmp "$config" "$tmp/original"
printf '\n\n\n\n\n\n\n\n\n\n' |
  bash "$project/bin/configure_paths.sh" --reconfigure > "$tmp/reconfigure.log"
backup="$(compgen -G "$project/config/local.env.backup.*" | head -n 1)"
[[ -s "$backup" ]]
cmp "$backup" "$tmp/original"
grep -q 'Previous local paths saved' "$tmp/reconfigure.log"

reference_root="$tmp/migrated-references"
mkdir -p "$reference_root/genome" "$reference_root/annotation" \
  "$reference_root/spliceai_lookup/google_cloud_run_services" \
  "$reference_root/splicewiz_grch38" \
  "$reference_root/pools/reads/nt" "$reference_root/pools/reads/puro" \
  "$reference_root/pools/junction_counts/nt" "$reference_root/pools/junction_counts/puro"
for file in \
  genome/genome.fa genome/genome.fa.fai genome/genome.dict \
  annotation/refseq_grch38.gtf \
  spliceai_lookup/google_cloud_run_services/sai10k_predictions.py \
  splicewiz_grch38/SpliceWiz.ref.gz splicewiz_grch38/settings.Rds \
  pools/reads/nt/reference_nt.bam pools/reads/puro/reference_puro.bam \
  pools/junction_counts/nt/inventory.rds pools/junction_counts/puro/inventory.rds; do
  printf 'fixture\n' > "$reference_root/$file"
done
printf '%s\n' "$reference_root" '' '' |
  KGA_BANK_DIR="$tmp/approved-bank" bash "$project/bin/configure_paths.sh" --reconfigure > "$tmp/discovery.log"
grep -q "Found active references and pools under: $reference_root" "$tmp/discovery.log"
grep -q "KGA_GENOME_FA=$reference_root/genome/genome.fa" "$config"
grep -q "KGA_SPLICEWIZ_REF=$reference_root/splicewiz_grch38" "$config"
grep -q "KGA_POOL_DIR=$reference_root/pools/reads" "$config"
grep -q "KGA_BANK_DIR=$tmp/approved-bank" "$config"
echo "Path configuration tests passed."
