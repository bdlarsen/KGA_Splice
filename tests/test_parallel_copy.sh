#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
tmp="$(mktemp -d "$root/.parallel-copy-test.XXXXXXXX")"
trap 'rm -rf -- "$tmp"' EXIT
mkdir -p "$tmp/bin" "$tmp/source/nested" "$tmp/dest/nested" "$tmp/work"
cat > "$tmp/bin/rsync" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
list=
while [[ "$1" != -- ]]; do
  case "$1" in --files-from=*) list="${1#--files-from=}" ;; esac
  shift
done
shift
src="$1" dst="$2"
[[ "${FAIL_COPY:-no}" != yes ]] || exit 23
while IFS= read -r -d '' item; do
  cp -- "$src/$item" "$dst/$item"
done < "$list"
EOF
chmod +x "$tmp/bin/rsync"
export PATH="$tmp/bin:$PATH"
printf 'one\n' > "$tmp/source/one"
printf 'two\n' > "$tmp/source/nested/file with spaces"
printf 'one\0' > "$tmp/work/files.0"
printf 'nested/file with spaces\0' > "$tmp/work/files.1"
printf '\n' > "$tmp/work/count.0"
printf '\n' > "$tmp/work/count.1"
source "$root/bin/reference_copy_workers.sh"
run_copy_workers "$tmp/source" "$tmp/dest" "$tmp/work" 2
cmp "$tmp/source/one" "$tmp/dest/one"
cmp "$tmp/source/nested/file with spaces" "$tmp/dest/nested/file with spaces"
if (export FAIL_COPY=yes; run_copy_workers "$tmp/source" "$tmp/dest" "$tmp/work" 2); then
  echo "ERROR: a failed rsync worker was not detected" >&2
  exit 1
fi

migration_source="$tmp/migration-source"
mkdir -p "$migration_source/Refs/references" \
  "$migration_source/Tools/SpliceAI-lookup/google_cloud_run_services" \
  "$migration_source/Refs/splicewiz_grch38" \
  "$migration_source/RefSample/ClinRefBank/subsample_pool_v1.sFTjRNqY/pools/nt" \
  "$migration_source/RefSample/ClinRefBank/subsample_pool_v1.sFTjRNqY/pools/puro" \
  "$migration_source/RefSample/ClinRefBank/subsample_pool_v1.sFTjRNqY/pool_junction_counts_v1.PMinaDlv/nt" \
  "$migration_source/RefSample/ClinRefBank/subsample_pool_v1.sFTjRNqY/pool_junction_counts_v1.PMinaDlv/puro"
for file in \
  "$migration_source/Refs/references/genome.fa" \
  "$migration_source/Refs/references/genome.fa.fai" \
  "$migration_source/Refs/references/genome.fa.dict" \
  "$migration_source/GRCh38_Reference.gtf" \
  "$migration_source/Tools/SpliceAI-lookup/google_cloud_run_services/sai10k_predictions.py" \
  "$migration_source/Refs/splicewiz_grch38/SpliceWiz.ref.gz" \
  "$migration_source/Refs/splicewiz_grch38/settings.Rds"; do
  printf 'fixture\n' > "$file"
done
pool_root="$migration_source/RefSample/ClinRefBank/subsample_pool_v1.sFTjRNqY"
for condition in nt puro; do
  for file in STATUS.txt condition.txt input_bams.txt inputs.tsv \
    "reference_${condition}.bam" "reference_${condition}.bam.bai"; do
    printf 'fixture\n' > "$pool_root/pools/$condition/$file"
  done
  for file in STATUS.txt inventory.rds metadata.rds; do
    printf 'fixture\n' > "$pool_root/pool_junction_counts_v1.PMinaDlv/$condition/$file"
  done
done
cat > "$tmp/bin/docker" <<'EOF'
#!/usr/bin/env bash
exit 0
EOF
chmod +x "$tmp/bin/docker"
KGA_MIGRATION_SOURCE="$migration_source" KGA_MIGRATION_WORKERS=2 \
  bash "$root/bin/migrate_references_parallel.sh" > "$tmp/migration-preflight.out"
grep -q 'Read-only preflight complete' "$tmp/migration-preflight.out"
grep -q 'VEP was intentionally not checked' "$tmp/migration-preflight.out"
[[ ! -e "$migration_source/VEP_Refs" ]]
echo "Optimized migration preflight and parallel copy tests passed."
