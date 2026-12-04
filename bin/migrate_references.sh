#!/usr/bin/env bash
set -euo pipefail

# Compatibility entry point; all migrations now use the VEP-free optimized copy.
KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
exec bash "$KGA_ROOT/bin/migrate_references_parallel.sh" "$@"
