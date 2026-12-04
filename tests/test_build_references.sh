#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT

# The builder must take every path from config/paths.env, like the launcher.
for file in bin/run_pipeline.sh bin/build_references.sh; do
  grep -qF 'source "$KGA_ROOT/config/paths.env"' "$root/$file" || { echo "$file does not source paths.env" >&2; exit 1; }
done
grep -qF 'KGA_GENOME_FA' "$root/bin/run_pipeline.sh"
grep -qF 'KGA_POOL_DIR' "$root/bin/run_pipeline.sh"
grep -qF 'sai10k_predictions.py' "$root/bin/build_references.sh"

fix="$tmp/pipeline"
mkdir -p "$tmp/bin" "$tmp/payload" "$fix/bin" "$fix/config"
cp "$root/bin/build_references.sh" "$fix/bin/"
cp "$root/config/paths.env" "$fix/config/"
script="$fix/bin/build_references.sh"
ref="$fix/references"

# Payloads served by the mock curl.
printf '>chr1\nACGT\n' | gzip -c > "$tmp/payload/genome.gz"
printf 'chr1\tBestRefSeq\texon\t1\t4\t.\t+\t.\tgene_id "G";\nchrX\tBestRefSeq\texon\t1\t4\t.\t+\t.\tgene_id "H";\n' | gzip -c > "$tmp/payload/gtf.gz"
mkdir -p "$tmp/vep_src/homo_sapiens_refseq/115_GRCh38" "$tmp/sai_src/SpliceAI-lookup-abc/google_cloud_run_services"
printf 'cache\n' > "$tmp/vep_src/homo_sapiens_refseq/115_GRCh38/info.txt"
printf 'sai\n' > "$tmp/sai_src/SpliceAI-lookup-abc/google_cloud_run_services/sai10k_predictions.py"
tar -czf "$tmp/payload/vep.tgz" -C "$tmp/vep_src" homo_sapiens_refseq
tar -czf "$tmp/payload/sai.tgz" -C "$tmp/sai_src" SpliceAI-lookup-abc

cat > "$tmp/bin/curl" <<'MOCK'
#!/usr/bin/env bash
printf 'curl %s\n' "$*" >> "$MOCK_CALLS"
out="" url=""
while (($#)); do
  case "$1" in -o) out="$2"; shift 2 ;; -*) shift ;; *) url="$1"; shift ;; esac
done
case "$url" in
  *genome*) cp "$MOCK_PAYLOAD/genome.gz" "$out" ;;
  *gtf*) cp "$MOCK_PAYLOAD/gtf.gz" "$out" ;;
  *vep*) cp "$MOCK_PAYLOAD/vep.tgz" "$out" ;;
  *sai*) cp "$MOCK_PAYLOAD/sai.tgz" "$out" ;;
  *) exit 22 ;;
esac
MOCK
cat > "$tmp/bin/docker" <<'MOCK'
#!/usr/bin/env bash
printf '%s\n' "$*" >> "$MOCK_CALLS"
case "$1" in
  image) echo "sha256:mock ${MOCK_LABEL-1.12.0}" ;;
  run)
    args="$*"
    if [[ "$args" == *"samtools faidx"* ]]; then
      src="$(sed -n 's/.*src=\([^,]*\),dst=\/genome.*/\1/p' <<< "$args")"
      printf 'chr1\t4\t6\t4\t5\n' > "$src/genome.fa.fai"
    fi
    if [[ "$args" == *"CreateSequenceDictionary"* ]]; then
      src="$(sed -n 's/.*src=\([^,]*\),dst=\/genome.*/\1/p' <<< "$args")"
      printf '@HD\tVN:1.6\n' > "$src/genome.dict"
    fi
    if [[ "$args" == *build_splicewiz_reference.R* ]]; then
      src="$(sed -n 's/.*src=\([^,]*\),dst=\/reference.*/\1/p' <<< "$args")"
      for file in SpliceWiz.ref.gz settings.Rds build_manifest.txt; do printf 'x\n' > "$src/$file"; done
    fi ;;
esac
MOCK
chmod +x "$tmp/bin/docker" "$tmp/bin/curl"
unset KGA_IMAGE KGA_REFERENCE_ROOT KGA_GENOME_FA KGA_GTF KGA_VEP_REFS KGA_VEP_CACHE KGA_SAI_DIR \
  KGA_SPLICEWIZ_REF KGA_POOL_DIR KGA_POOL_COUNTS KGA_WORK_ROOT KGA_OUTPUT_BASE
export PATH="$tmp/bin:$PATH" MOCK_CALLS="$tmp/calls" MOCK_PAYLOAD="$tmp/payload" \
  KGA_GENOME_URL=http://mock/genome KGA_GTF_URL=http://mock/gtf KGA_VEP_URL=http://mock/vep \
  KGA_SAI_URL=http://mock/sai KGA_GENOME_GZ_MD5=""

# Check-only never touches Docker, the network or the file system.
: > "$MOCK_CALLS"
if bash "$script" --check-only > "$tmp/check.out" 2>&1; then echo "Missing references should fail." >&2; exit 1; fi
[[ ! -s "$MOCK_CALLS" && ! -e "$ref" ]]
grep -q 'genome.fa (kan hentes)' "$tmp/check.out"

# Everything public is downloaded and built; missing pools give exit status 3.
status=0; bash "$script" > "$tmp/build.out" 2>&1 || status=$?
[[ "$status" == 3 ]] || { echo "Expected exit status 3, got $status" >&2; cat "$tmp/build.out" >&2; exit 1; }
[[ -s "$ref/genome/genome.fa" && -s "$ref/genome/genome.fa.fai" && -s "$ref/annotation/refseq_grch38.gtf" ]]
[[ -s "$ref/genome/genome.dict" ]]
[[ -s "$ref/vep/homo_sapiens_refseq/115_GRCh38/info.txt" ]]
[[ -s "$ref/spliceai_lookup/google_cloud_run_services/sai10k_predictions.py" ]]
[[ -s "$ref/splicewiz_grch38/SpliceWiz.ref.gz" ]]
grep -q '^chr1' "$ref/annotation/refseq_grch38.gtf"
! grep -q '^chrX' "$ref/annotation/refseq_grch38.gtf"
grep -q 'BYGGET' "$tmp/build.out"
grep -q 'MANGLER.*reference_nt.bam' "$tmp/build.out"
grep -q 'faidx' "$MOCK_CALLS"
grep -q 'CreateSequenceDictionary' "$MOCK_CALLS"
grep -q 'build_splicewiz_reference.R' "$MOCK_CALLS"
[[ "$(grep -c '^curl ' "$MOCK_CALLS")" == 4 ]]
compgen -G "$ref/.splicewiz_grch38.building.*" > /dev/null && { echo "Staging remained." >&2; exit 1; }
compgen -G "$ref/*/.*.download.*" > /dev/null && { echo "Download leftovers remained." >&2; exit 1; }

for condition in nt puro; do
  pool="$ref/pools/reads/$condition"; counts="$ref/pools/junction_counts/$condition"
  mkdir -p "$pool" "$counts"
  for file in condition.txt input_bams.txt inputs.tsv "reference_${condition}.bam" "reference_${condition}.bam.bai"; do
    printf 'x\n' > "$pool/$file"
  done
  printf 'COMPLETE - visual reference only; test\n' > "$pool/STATUS.txt"
  printf 'COMPLETE - pooled junction counts; test\n' > "$counts/STATUS.txt"
  printf 'x\n' > "$counts/metadata.rds"; printf 'x\n' > "$counts/inventory.rds"
done

# A complete installation is idempotent: no downloads, no rebuilds, only verification.
: > "$MOCK_CALLS"
bash "$script" > "$tmp/complete.out" 2>&1
! grep -q 'curl\|faidx\|build_splicewiz_reference.R' "$MOCK_CALLS"
grep -q 'Rscript -e' "$MOCK_CALLS"
grep -q 'Alle kontrollerede referencer findes' "$tmp/complete.out"

# The online mode deliberately permits a complete setup without a local VEP cache.
mv "$ref/vep" "$ref/vep.saved"
: > "$MOCK_CALLS"
bash "$script" --skip-vep-cache > "$tmp/online.out" 2>&1
grep -q 'SPRUNGET.*--online-vep' "$tmp/online.out"
! grep -q 'VEP-cache.*MANGLER' "$tmp/online.out"
! grep -q 'curl.*vep' "$MOCK_CALLS"
mv "$ref/vep.saved" "$ref/vep"

# An incomplete SpliceWiz reference is never overwritten.
rm -f "$ref/splicewiz_grch38/settings.Rds"
: > "$MOCK_CALLS"
if bash "$script" > "$tmp/incomplete.out" 2>&1; then echo "Incomplete reference should fail." >&2; exit 1; fi
! grep -q 'build_splicewiz_reference.R' "$MOCK_CALLS"
grep -q 'ufuldstaendig' "$tmp/incomplete.out"

# The image must carry the expected SpliceWiz label.
if MOCK_LABEL=bad bash "$script" > "$tmp/label.out" 2>&1; then echo "Bad label should fail." >&2; exit 1; fi
grep -q 'label' "$tmp/label.out"
echo "build_references tests passed."
