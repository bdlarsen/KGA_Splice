#!/usr/bin/env bash
set -euo pipefail

KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
source "$KGA_ROOT/config/paths.env"
fail() { echo "ERROR: $*" >&2; exit 1; }
if [[ "${1:-}" == "--vep-root" ]]; then
  [[ $# -eq 2 && "$2" == /* ]] || fail "Usage: $0 [--vep-root /absolute/path]"
  KGA_VEP_REFS="$2"
  KGA_VEP_CACHE="$KGA_VEP_REFS/homo_sapiens_refseq/115_GRCh38"
elif [[ $# -ne 0 ]]; then
  fail "Usage: $0 [--vep-root /absolute/path]"
fi
for tool in docker python3 mktemp awk dirname basename; do
  command -v "$tool" >/dev/null || fail "Missing command: $tool"
done
for f in "$KGA_GENOME_FA" "$KGA_GENOME_FA.fai"; do
  [[ -s "$f" ]] || fail "Missing reference: $f"
done
[[ -d "$KGA_VEP_CACHE" ]] || fail "Missing RefSeq VEP cache: $KGA_VEP_CACHE"
[[ -d "$KGA_VEP_REFS/homo_sapiens_refseq/115_GRCh38" ]] ||
  fail "RefSeq 115 cache is not present under the VEP cache root: $KGA_VEP_REFS"
[[ "$KGA_GENOME_FA" != *,* && "$KGA_VEP_REFS" != *,* && "$KGA_ROOT" != *,* ]] ||
  fail "Paths containing commas are not supported by Docker mounts."
docker image inspect "$KGA_IMAGE" >/dev/null || fail "Missing image: $KGA_IMAGE"
chrom="$(awk -F '\t' '$1=="chr9" || $1=="9" {print $1}' "$KGA_GENOME_FA.fai")"
[[ "$chrom" == "9" || "$chrom" == "chr9" ]] || fail "Genome must have exactly one 9/chr9 contig."
out="$(mktemp -d "$KGA_ROOT/vep-public-comparison.XXXXXXXX")"
printf 'INCOMPLETE\n' > "$out/STATUS.txt"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n%s\t133256042\t.\tC\tA\t.\t.\t.\n' "$chrom" > "$out/input.vcf"
docker image inspect "$KGA_IMAGE" --format '{{.Id}}' > "$out/image_id.txt"
echo "Offline VEP, network disabled; output: $out"
docker run --rm --network none --user "$(id -u):$(id -g)" \
  --mount "type=bind,src=$(dirname "$KGA_GENOME_FA"),dst=/genome,readonly" \
  --mount "type=bind,src=$KGA_VEP_REFS,dst=/vep-cache,readonly" \
  --mount "type=bind,src=$out,dst=/output" \
  "$KGA_IMAGE" conda run --no-capture-output -n vep_env vep \
  -i /output/input.vcf -o /output/offline.vcf \
  --cache --offline --dir_cache /vep-cache --refseq --vcf \
  --fasta "/genome/$(basename "$KGA_GENOME_FA")" --assembly GRCh38 \
  --everything --no_stats --check_ref > "$out/vep.out" 2> "$out/vep.err"
echo "Online RefSeq VEP for the fixed public variant; no patient data is sent."
python3 "$KGA_ROOT/scripts/pilot_vep_refseq_compare.py" \
  --offline-vcf "$out/offline.vcf" --output "$out/comparison.json"
printf 'COMPLETE - exploratory public-example comparison; not clinically validated.\n' > "$out/STATUS.txt"
echo "Review $out/comparison.json, offline.vcf and vep.err."
