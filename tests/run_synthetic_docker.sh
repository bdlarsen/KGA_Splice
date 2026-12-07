#!/usr/bin/env bash
set -euo pipefail
KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
# shellcheck source=../config/paths.env
source "$KGA_ROOT/config/paths.env"
IMAGE="${1:-$KGA_IMAGE}"
command -v docker >/dev/null || { echo "FEJL: docker mangler." >&2; exit 1; }
docker image inspect "$IMAGE" >/dev/null || { echo "FEJL: image findes ikke: $IMAGE" >&2; exit 1; }

# Synthetic data only: no reference, patient data or network is mounted.
docker run --rm --network none -w /opt/kga-splice "$IMAGE" bash -euo pipefail -c '
  conda run --no-capture-output -n kga_splicewiz Rscript tests/test_splicewiz_integration.R
  Rscript tests/test_core.R
  Rscript tests/test_report.R
  Rscript tests/test_report_preview.R
  Rscript tests/test_sai.R
  Rscript tests/test_report_pipeline.R
  Rscript tests/test_generate_synthetic_demo.R
  python tests/test_vep_online_lookup.py
  Rscript tests/test_render_psi_pilot.R
  conda run --no-capture-output -n kga_fraser Rscript tests/test_fraser_psi_candidate.R
  bash tests/test_rmats_psi_candidate.sh
  Rscript tests/test_reference_pool.R
  Rscript tests/test_reference_expression.R
  Rscript tests/test_mane_expression.R
  Rscript tests/test_reference_bank.R
  Rscript tests/test_migrate_pool_metadata.R
  Rscript tests/test_reference_consolidation.R
  bash tests/test_mock_pipeline.sh
  bash tests/test_stranded_coverage.sh
  bash tests/test_region_extraction.sh
  bash tests/test_reference_workflows.sh
' || { echo "FEJL: syntetisk Docker-test fejlede for $IMAGE." >&2; exit 1; }
echo "Syntetisk Docker-test bestod for $IMAGE. Det er ikke en patient- eller klinisk validering."
