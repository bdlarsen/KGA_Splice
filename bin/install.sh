#!/usr/bin/env bash
set -euo pipefail

# Installation order: image -> local paths -> references -> synthetic test.
KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
# shellcheck source=../config/paths.env
source "$KGA_ROOT/config/paths.env"

[[ "${1:-}" != -h && "${1:-}" != --help ]] || {
  echo "Brug: bash bin/install.sh [--skip-vep-cache] [--rebuild]"
  echo "1) Validate/reuse image, 2) configure paths, 3) verify/build references, 4) synthetic Docker test."
  echo "Existing config/local.env is preserved; edit it to change configured paths."
  echo "--rebuild forces a Docker image build; otherwise a compatible existing image is reused."
  exit 0
}
skip_vep_cache=no
rebuild=no
while (($#)); do
  case "$1" in
    --skip-vep-cache) [[ "$skip_vep_cache" == no ]] || { echo "FEJL: gentaget --skip-vep-cache" >&2; exit 2; }; skip_vep_cache=yes; shift ;;
    --rebuild) [[ "$rebuild" == no ]] || { echo "FEJL: gentaget --rebuild" >&2; exit 2; }; rebuild=yes; shift ;;
    *) echo "FEJL: ukendt parameter: $1" >&2; exit 2 ;;
  esac
done
command -v docker >/dev/null || { echo "FEJL: docker mangler." >&2; exit 1; }

echo "=== 1/4 Preparing image $KGA_IMAGE ==="
image_info=
if [[ "$rebuild" == no ]]; then
  image_info="$(docker image inspect "$KGA_IMAGE" \
    --format '{{.Id}} {{index .Config.Labels "org.kga.splice-pipeline.splicewiz.version"}} {{index .Config.Labels "org.kga.splice-pipeline.psi.version"}}' 2>/dev/null)" || true
fi
if [[ "$rebuild" == no && -n "$image_info" &&
      "${image_info##* }" == 1 &&
      "$(awk '{print $2}' <<< "$image_info")" == "$KGA_EXPECTED_SPLICEWIZ_VERSION" ]]; then
  image_id="$(awk '{print $1}' <<< "$image_info")"
  echo "Image candidate found; checking bundled code compatibility: $image_id"
  if docker run --rm --network none "$KGA_IMAGE" bash -euo pipefail -c '
      command -v Rscript >/dev/null
      command -v samtools >/dev/null
      test -s /opt/kga-splice/scripts/vep_online_lookup.py
      test -s /opt/kga-splice/tests/test_vep_online_lookup.py
      Rscript -e "stopifnot(requireNamespace(\"xml2\", quietly=TRUE))"
    '; then
    echo "Kompatibelt image findes; Docker build springes over: $image_id"
  else
    echo "Eksisterende image er for gammelt til den aktuelle kildekode; bygger automatisk nyt image."
    docker build -f "$KGA_ROOT/docker/Dockerfile" -t "$KGA_IMAGE" "$KGA_ROOT"
  fi
elif [[ "$rebuild" == yes ]]; then
  echo "Tvinger nyt Docker build med --rebuild."
  docker build -f "$KGA_ROOT/docker/Dockerfile" -t "$KGA_IMAGE" "$KGA_ROOT"
elif [[ -n "$image_info" ]]; then
  echo "FEJL: et image findes, men labels svarer ikke til SpliceWiz $KGA_EXPECTED_SPLICEWIZ_VERSION og PSI-version 1." >&2
  echo "Koer igen med --rebuild for at bygge det nye image." >&2
  exit 1
else
  echo "Image findes ikke; bygger $KGA_IMAGE."
  docker build -f "$KGA_ROOT/docker/Dockerfile" -t "$KGA_IMAGE" "$KGA_ROOT"
fi

echo "=== 2/4 Configuring local paths ==="
bash "$KGA_ROOT/bin/configure_paths.sh"
source "$KGA_ROOT/config/paths.env"
mkdir -p -- "$KGA_OUTPUT_BASE" "$KGA_WORK_ROOT"

echo "=== 3/4 Kontrollerer og bygger referencer ==="
pools_missing=no
reference_args=(--image "$KGA_IMAGE")
[[ "$skip_vep_cache" == no ]] || reference_args+=(--skip-vep-cache)
bash "$KGA_ROOT/bin/build_references.sh" "${reference_args[@]}" || {
  status=$?
  [[ "$status" == 3 ]] || exit "$status"
  pools_missing=yes
}

echo "=== 4/4 Syntetisk test i Docker ==="
bash "$KGA_ROOT/tests/run_synthetic_docker.sh" "$KGA_IMAGE"

echo "Installation faerdig. Image: $KGA_IMAGE."
echo "The synthetic Docker test completed and the configured paths were verified."
if [[ "$skip_vep_cache" == yes ]]; then
  echo "VEP-cache blev sprunget over. Brug --online-vep ved patientkoersler."
fi
if [[ "$pools_missing" == yes ]]; then
  echo "BEMAERK: nt/puro-pools mangler. Opret dem foer koersel paa patientproever (docs/REFERENCEBANK.md)."
fi
