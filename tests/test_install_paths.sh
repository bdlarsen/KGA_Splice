#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
project="$tmp/project"
mkdir -p "$project/bin" "$project/config" "$project/docker" "$project/tests" "$tmp/mock"
cp "$root/bin/install.sh" "$root/bin/configure_paths.sh" "$project/bin/"
cp "$root/config/paths.env" "$project/config/"
cat > "$tmp/mock/docker" <<'EOF'
#!/usr/bin/env bash
printf 'docker %s\n' "$1" >> "$TEST_LOG"
if [[ "$1" == image && "${MOCK_IMAGE_EXISTS:-no}" == yes ]]; then
  printf 'sha256:test 1.12.0 1\n'
fi
if [[ "$1" == run && "${MOCK_IMAGE_INCOMPATIBLE:-no}" == yes ]]; then
  exit 1
fi
EOF
cat > "$project/bin/build_references.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
source "$KGA_ROOT/config/paths.env"
printf 'references %s\n' "$KGA_GENOME_FA" >> "$TEST_LOG"
exit 3
EOF
cat > "$project/tests/run_synthetic_docker.sh" <<'EOF'
#!/usr/bin/env bash
printf 'test %s\n' "$1" >> "$TEST_LOG"
EOF
chmod +x "$tmp/mock/docker"
export PATH="$tmp/mock:$PATH" TEST_LOG="$tmp/events"
unset KGA_GENOME_FA KGA_GTF KGA_VEP_REFS KGA_VEP_CACHE KGA_SAI_DIR \
  KGA_SPLICEWIZ_REF KGA_POOL_DIR KGA_POOL_COUNTS KGA_OUTPUT_BASE KGA_WORK_ROOT \
  KGA_REFERENCE_ROOT KGA_IMAGE
printf '%s\n' '' '/chosen/genome.fa' '' '' '' '' '' '' '' '' |
  bash "$project/bin/install.sh" > "$tmp/install.log"
[[ "$(sed -n '1p' "$TEST_LOG")" == 'docker image' ]]
[[ "$(sed -n '2p' "$TEST_LOG")" == 'docker build' ]]
[[ "$(sed -n '3p' "$TEST_LOG")" == 'references /chosen/genome.fa' ]]
[[ "$(sed -n '4p' "$TEST_LOG")" == 'test kga-splice-pipeline:1.0.0' ]]
[[ -s "$project/config/local.env" ]]
grep -q 'nt/puro-pools mangler' "$tmp/install.log"
: > "$TEST_LOG"
MOCK_IMAGE_EXISTS=yes bash "$project/bin/install.sh" > "$tmp/reuse.log"
grep -q '^docker image$' "$TEST_LOG"
grep -q '^docker run$' "$TEST_LOG"
if grep -q '^docker build$' "$TEST_LOG"; then
  echo "Compatible existing image must not be rebuilt" >&2; exit 1
fi
grep -q 'Kompatibelt image findes' "$tmp/reuse.log"
: > "$TEST_LOG"
MOCK_IMAGE_INCOMPATIBLE=yes MOCK_IMAGE_EXISTS=yes \
  bash "$project/bin/install.sh" > "$tmp/outdated.log"
grep -q '^docker build$' "$TEST_LOG"
grep -q 'for gammelt' "$tmp/outdated.log"
: > "$TEST_LOG"
MOCK_IMAGE_EXISTS=yes bash "$project/bin/install.sh" --rebuild > "$tmp/rebuild.log"
grep -q '^docker build$' "$TEST_LOG"
echo "Installer path integration tests passed."
