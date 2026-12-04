#!/usr/bin/env bash
set -euo pipefail

KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
source "$KGA_ROOT/config/paths.env"
output="${1:-$KGA_ROOT/synthetic-demo-output}"
[[ "$#" -le 1 ]] || { echo "Usage: bash bin/generate_synthetic_demo.sh [NEW_OUTPUT_DIRECTORY]" >&2; exit 2; }
[[ "$output" == /* ]] || { echo "Output must be absolute: $output" >&2; exit 2; }
parent="$(dirname "$output")"
[[ -d "$parent" ]] || mkdir -p -- "$parent"
if [[ -L "$output" ]]; then echo "Output must not be a symlink: $output" >&2; exit 1; fi
if [[ -e "$output" ]]; then
  [[ -d "$output" && -z "$(ls -A -- "$output")" ]] ||
    { echo "Output must be absent or an existing empty directory: $output" >&2; exit 1; }
else
  mkdir -- "$output"
fi
command -v docker >/dev/null || { echo "Docker is required." >&2; exit 1; }

docker run --rm --network none \
  --mount "type=bind,src=$KGA_ROOT/scripts,dst=/opt/kga-splice/scripts,readonly" \
  --mount "type=bind,src=$output,dst=$output" \
  "$KGA_IMAGE" \
  Rscript /opt/kga-splice/scripts/generate_synthetic_demo.R --output "$output"
echo "Synthetic demo completed: $output"
echo "Open: $output/Report/index.html"
