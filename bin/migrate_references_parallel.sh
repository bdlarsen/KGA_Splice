#!/bin/bash
set -euo pipefail

KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
source "$KGA_ROOT/config/paths.env"
DEST="${KGA_MIGRATION_DESTINATION:-/resources/scripts/kga-splice-pipeline}"
SOURCE="${KGA_MIGRATION_SOURCE:-/drift/RNA/TotalRNA_Splice}"
POOL_REL=RefSample/ClinRefBank/subsample_pool_v1.sFTjRNqY
POOL="$SOURCE/$POOL_REL"
workers="${KGA_MIGRATION_WORKERS:-4}"

fail() { echo "ERROR: $*" >&2; exit 1; }
usage() {
  cat <<'EOF'
Usage: bash bin/migrate_references_parallel.sh [--apply]

Default: read-only preflight. --apply copies only active pipeline references
to a new private directory under /resources/scripts/kga-splice-pipeline.
The local VEP cache is deliberately excluded because online VEP is opt-in.
Use --finalize PATH to resume validation, pool metadata relocation, checksum
generation and COMPLETE status for an existing INCOMPLETE migration.

The copy uses direct rsync streams rather than a large generated file list:
one for each nt/puro pool, one for annotation/prediction references and one
for junction counts. Set KGA_MIGRATION_WORKERS to 1-8; the default is 4.
KGA_MIGRATION_SOURCE and KGA_MIGRATION_DESTINATION may override paths.
EOF
}

case "${1:-}" in
  "") mode=check; finalize_run= ;;
  --apply) mode=apply; finalize_run= ;;
  --finalize)
    [[ $# == 2 && -n "$2" ]] || fail "--finalize requires one migration directory"
    mode=finalize
    finalize_run="$2"
    ;;
  -h|--help) usage; exit 0 ;;
  *) usage >&2; exit 2 ;;
esac
[[ "$mode" == finalize || $# -le 1 ]] || { usage >&2; exit 2; }
[[ "$workers" =~ ^[1-8]$ ]] ||
  fail "KGA_MIGRATION_WORKERS must be an integer from 1 to 8."
for tool in docker rsync realpath stat id mktemp chmod du sha256sum find; do
  command -v "$tool" >/dev/null || fail "Required command not found: $tool"
done
docker image inspect "$KGA_IMAGE" >/dev/null || fail "Docker image not found: $KGA_IMAGE"

genome="$SOURCE/Refs/references/genome.fa"
gtf="$SOURCE/GRCh38_Reference.gtf"
sai="$SOURCE/Tools/SpliceAI-lookup/google_cloud_run_services"
splicewiz="$SOURCE/Refs/splicewiz_grch38"
pool_reads="$POOL/pools"
pool_counts="$POOL/pool_junction_counts_v1.PMinaDlv"

echo "[1/4] Checking active reference set; local VEP cache is excluded."
genome_dict="$(dirname "$genome")/genome.dict"
legacy_genome_dict="$(dirname "$genome")/genome.fa.dict"
if [[ ! -s "$genome_dict" && -s "$legacy_genome_dict" ]]; then
  genome_dict="$legacy_genome_dict"
fi
for file in "$genome" "$genome.fai" "$genome_dict" "$gtf" \
  "$sai/sai10k_predictions.py" "$splicewiz/SpliceWiz.ref.gz" \
  "$splicewiz/settings.Rds"; do
  [[ -s "$file" && ! -L "$file" ]] || fail "Missing, empty or symlinked source: $file"
done
for dir in "$sai" "$splicewiz" "$pool_reads/nt" "$pool_reads/puro" \
  "$pool_counts/nt" "$pool_counts/puro"; do
  [[ -d "$dir" && ! -L "$dir" ]] || fail "Missing or symlinked directory: $dir"
  link="$(find "$dir" -type l -print -quit)"
  [[ -z "$link" ]] || fail "Source contains a symlink: $link"
done
for condition in nt puro; do
  for file in STATUS.txt condition.txt input_bams.txt inputs.tsv \
    "reference_${condition}.bam" "reference_${condition}.bam.bai"; do
    [[ -s "$pool_reads/$condition/$file" ]] ||
      fail "Missing required pool file: $pool_reads/$condition/$file"
  done
  for file in STATUS.txt inventory.rds metadata.rds; do
    [[ -s "$pool_counts/$condition/$file" ]] ||
      fail "Missing required pool-count file: $pool_counts/$condition/$file"
  done
done
echo "Active references:"
if [[ "$mode" == finalize ]]; then
  run="$(realpath -e -- "$finalize_run")" ||
    fail "Cannot resolve finalize directory: $finalize_run"
  [[ "$run" == "$DEST"/migration.* && -d "$run" && ! -L "$run" ]] ||
    fail "Finalize path must be an existing migration directory below $DEST: $run"
  [[ "$(head -n 1 "$run/STATUS.txt" 2>/dev/null || true)" == INCOMPLETE ]] ||
    fail "Finalize requires INCOMPLETE status: $run"
  echo "Resuming finalization: $run"
else
  du -sh -- "$genome" "$genome.fai" "$genome_dict" "$gtf" "$sai" "$splicewiz" \
    "$pool_reads/nt" "$pool_reads/puro" "$pool_counts/nt" "$pool_counts/puro"
fi

run_metadata() {
  local action="$1" destination="$2"
  local -a mounts=(
    --mount "type=bind,src=$SOURCE,dst=$SOURCE,readonly"
    --mount "type=bind,src=$KGA_ROOT/scripts,dst=/migration-scripts,readonly"
  )
  if [[ "$action" == relocate ]]; then
    mounts+=(--mount "type=bind,src=$destination,dst=$destination")
  fi
  docker run --rm --network none --read-only --tmpfs /tmp:rw,noexec,nosuid,size=64m \
    --log-driver none --user "$(id -u):$(id -g)" \
    "${mounts[@]}" "$KGA_IMAGE" Rscript /migration-scripts/migrate_pool_metadata.R \
    "$action" "$pool_reads" "$pool_counts" "$destination"
}

echo "[2/4] Checking pool metadata, inventories and source consistency."
run_metadata check "$DEST"
if [[ "$mode" == check ]]; then
  echo "[3/4] No files copied. Maximum active copy streams: $workers."
  echo "[4/4] Read-only preflight complete. VEP was intentionally not checked."
  exit 0
fi

finalize_migration() {
  local target="$1" file condition source_size copied_size
  echo "[4/4] Validating and finalizing migration: $target"
  if [[ -s "$target/genome/genome.fa.dict" && ! -e "$target/genome/genome.dict" ]]; then
    mv -- "$target/genome/genome.fa.dict" "$target/genome/genome.dict"
  fi
  for file in "$target/genome/genome.fa" "$target/genome/genome.fa.fai" \
    "$target/genome/genome.dict" "$target/annotation/refseq_grch38.gtf" \
    "$target/spliceai_lookup/google_cloud_run_services/sai10k_predictions.py" \
    "$target/splicewiz_grch38/SpliceWiz.ref.gz" "$target/splicewiz_grch38/settings.Rds"; do
    [[ -s "$file" ]] || fail "Copied reference is missing or empty: $file"
  done
  for condition in nt puro; do
    source_size="$(stat -c '%s' "$pool_reads/$condition/reference_${condition}.bam")"
    copied_size="$(stat -c '%s' "$target/pools/reads/$condition/reference_${condition}.bam")"
    [[ "$source_size" == "$copied_size" ]] ||
      fail "Copied pool BAM size differs: $condition"
  done
  chmod -R u+rwX,go-rwx -- "$target"
  run_metadata relocate "$target"
  cat > "$target/local.env.example" <<EOF
# Merge these reference paths into config/local.env. Keep output/work unchanged.
KGA_GENOME_FA=$target/genome/genome.fa
KGA_GTF=$target/annotation/refseq_grch38.gtf
KGA_SAI_DIR=$target/spliceai_lookup/google_cloud_run_services
KGA_SPLICEWIZ_REF=$target/splicewiz_grch38
KGA_POOL_DIR=$target/pools/reads
KGA_POOL_COUNTS=$target/pools/junction_counts
EOF
  sha256sum -- "$target/genome/genome.fa.fai" "$target/genome/genome.dict" \
    "$target/annotation/refseq_grch38.gtf" \
    "$target/spliceai_lookup/google_cloud_run_services/sai10k_predictions.py" \
    "$target/splicewiz_grch38/SpliceWiz.ref.gz" \
    "$target/splicewiz_grch38/settings.Rds" \
    > "$target/small-reference-checksums.sha256"
  printf 'COMPLETE - active references copied; VEP cache excluded; pool metadata checked; not clinically validated.\n' \
    > "$target/STATUS.txt"
  echo "Migration completed: $target"
  echo "Review STATUS.txt and merge local.env.example into config/local.env."
}

if [[ "$mode" == finalize ]]; then
  finalize_migration "$run"
  exit 0
fi

[[ -d /resources/scripts && ! -L /resources/scripts &&
   "$(realpath -e /resources/scripts)" == /resources/scripts ]] ||
  fail "/resources/scripts must exist as a real directory."
[[ "$DEST" == /resources/scripts/* ]] ||
  fail "Destination must be below /resources/scripts: $DEST"
[[ ! -L "$DEST" ]] || fail "Destination must not be a symlink."
umask 077
if [[ ! -e "$DEST" ]]; then mkdir -- "$DEST"; fi
[[ -d "$DEST" && "$(realpath -e "$DEST")" == "$DEST" ]] ||
  fail "Destination must be a directory at exactly $DEST."
[[ -r "$DEST" && -w "$DEST" && -x "$DEST" ]] ||
  fail "Destination must be readable, writable and searchable by the current user: $DEST"
permissions="$(stat -c '%a' -- "$DEST")"
(( (8#$permissions & 0022) == 0 )) ||
  echo "WARNING: Destination is group/world writable ($permissions); verify managed ACLs and storage policy." >&2

run="$(mktemp -d "$DEST/migration.XXXXXXXX")"
chmod 700 -- "$run"
printf 'INCOMPLETE\n' > "$run/STATUS.txt"
mkdir -p -- "$run/genome" "$run/annotation" \
  "$run/spliceai_lookup/google_cloud_run_services" "$run/splicewiz_grch38" \
  "$run/pools/reads/nt" "$run/pools/reads/puro" \
  "$run/pools/junction_counts/nt" "$run/pools/junction_counts/puro"
echo "[3/4] Copying active references directly into: $run"

copy_job() {
  local label="$1"
  shift
  echo "Starting: $label"
  rsync --archive --whole-file --partial --inplace --info=stats2 \
    "$@"
  echo "Completed: $label"
}

declare -a pids=() labels=()
failed=0
wait_oldest() {
  if ! wait "${pids[0]}"; then
    echo "ERROR: copy stream failed: ${labels[0]}" >&2
    failed=1
  fi
  pids=("${pids[@]:1}")
  labels=("${labels[@]:1}")
}
queue_job() {
  local label="$1"
  shift
  while (( ${#pids[@]} >= workers )); do wait_oldest; done
  (copy_job "$label" "$@") &
  pids+=("$!")
  labels+=("$label")
}

queue_job "pool nt" "$pool_reads/nt/" "$run/pools/reads/nt/"
queue_job "pool puro" "$pool_reads/puro/" "$run/pools/reads/puro/"
queue_job "junction counts nt" "$pool_counts/nt/" "$run/pools/junction_counts/nt/"
queue_job "junction counts puro" "$pool_counts/puro/" "$run/pools/junction_counts/puro/"
queue_job "genome and FAI" "$genome" "$genome.fai" "$run/genome/"
queue_job "genome dictionary" "$genome_dict" "$run/genome/genome.dict"
queue_job "RefSeq GTF" "$gtf" "$run/annotation/refseq_grch38.gtf"
queue_job "SpliceAI module" "$sai/" "$run/spliceai_lookup/google_cloud_run_services/"
queue_job "SpliceWiz reference" "$splicewiz/" "$run/splicewiz_grch38/"
while (( ${#pids[@]} )); do wait_oldest; done
(( failed == 0 )) || fail "At least one copy stream failed; output remains INCOMPLETE: $run"

finalize_migration "$run"
