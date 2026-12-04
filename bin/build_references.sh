#!/usr/bin/env bash
set -euo pipefail

# Checks every reference in its configured location and builds what is missing:
# genome + index, RefSeq GTF, VEP cache, SpliceAI-lookup module and the SpliceWiz reference.
# nt/puro pools come from lab-specific control BAMs and cannot be downloaded (see docs/REFERENCEBANK.md).
KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
# shellcheck source=../config/paths.env
source "$KGA_ROOT/config/paths.env"

IMAGE="$KGA_IMAGE"
GENOME="$KGA_GENOME_FA"
GENOME_FAI="$GENOME.fai"
GENOME_DICT="${GENOME%.*}.dict"
LEGACY_GENOME_DICT="$GENOME.dict"
GENOME_DIR="$(dirname "$GENOME")"
GTF="$KGA_GTF"
VEP_REFS="$KGA_VEP_REFS"
VEP_CACHE="$KGA_VEP_CACHE"
SAI="$KGA_SAI_DIR"
SAI_MODULE="$SAI/sai10k_predictions.py"
POOL_DIR="$KGA_POOL_DIR"
POOL_COUNTS="$KGA_POOL_COUNTS"
SPLICEWIZ_REF="$KGA_SPLICEWIZ_REF"
EXPECTED_SPLICEWIZ_VERSION="$KGA_EXPECTED_SPLICEWIZ_VERSION"

# Public sources; override with environment variables or config/local.env.
: "${KGA_GENOME_URL:=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/hg38.analysisSet.fa.gz}"
: "${KGA_GENOME_GZ_MD5=6d3c82e1e12b127d526395294526b9c8}" # sæt tom for at springe md5-kontrol over
: "${KGA_GTF_URL:=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.ncbiRefSeq.gtf.gz}"
: "${KGA_VEP_URL:=https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/homo_sapiens_refseq_vep_115_GRCh38.tar.gz}"
: "${KGA_SAI_COMMIT:=6412f6fdf5ae936bf732d88a7e3c9e5eeb9a272c}"
: "${KGA_SAI_URL:=https://github.com/broadinstitute/SpliceAI-lookup/archive/$KGA_SAI_COMMIT.tar.gz}"

usage() {
  cat <<'EOF'
Kontroller og byg referencer til KGA Splice Pipeline. Ikke godkendt til klinisk brug.

Brug: bash bin/build_references.sh [--check-only] [--skip-vep-cache] [--image IMAGE]

Hver reference kontrolleres i sin konfigurerede mappe (config/paths.env og
config/local.env). Det der mangler hentes eller bygges; eksisterende filer
overskrives aldrig:
  genome.fa (+ .fai), RefSeq-GTF, VEP-cache, SpliceAI-lookup-modul, SpliceWiz-reference.
nt/puro-pools med junctionoptaellinger bygges fra laboratoriets egne
kontrol-BAM-filer og kan ikke hentes. Mangler de, afsluttes med exitstatus 3
(alt andet er i orden). Se docs/REFERENCEBANK.md.

--check-only kontrollerer uden Docker, uden download og uden at aendre noget.
--skip-vep-cache springer den store lokale VEP-cache over. Patientkoersler skal
da bruge --online-vep.
Kraever paa vaerten: docker, curl, gzip, tar, awk, md5sum.
Kilder kan aendres med KGA_GENOME_URL, KGA_GTF_URL, KGA_VEP_URL, KGA_SAI_URL.
EOF
}

fail() { printf 'FEJL: %s\n' "$*" >&2; exit 1; }

check_only=no
skip_vep_cache=no
while (($#)); do
  case "$1" in
    --check-only) check_only=yes; shift ;;
    --skip-vep-cache) [[ "$skip_vep_cache" == no ]] || fail "Gentaget --skip-vep-cache."; skip_vep_cache=yes; shift ;;
    --image) [[ $# -ge 2 && -n "$2" ]] || fail "--image mangler vaerdi."; IMAGE="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) fail "Ukendt parameter: $1" ;;
  esac
done

missing=()
pool_missing=()
built=()
report() { printf '%-9s %s\n' "$1" "$2"; }
nonempty() { [[ -f "$1" && -s "$1" ]]; }
nonempty_dir() { [[ -d "$1" && -n "$(ls -A -- "$1" 2>/dev/null)" ]]; }
note_missing() { missing+=("$1"); report MANGLER "$1"; }
note_pool_missing() { pool_missing+=("$1"); report MANGLER "$1"; }

download() { # url destination
  local url="$1" dest="$2"
  mkdir -p -- "$(dirname "$dest")"
  echo "Henter $url"
  curl -fL --retry 3 --retry-delay 5 -C - -o "$dest.part" "$url" || fail "Download fejlede: $url (delvis fil: $dest.part)"
  mv -f -- "$dest.part" "$dest"
}

if [[ "$check_only" == no ]]; then
  for tool in docker curl gzip tar awk md5sum; do
    command -v "$tool" >/dev/null || fail "$tool mangler paa vaerten."
  done
  mkdir -p -- "$KGA_WORK_ROOT" "$KGA_REFERENCE_ROOT"
  if command -v flock >/dev/null; then
    exec 9>"$KGA_WORK_ROOT/build_references.lock"
    flock -n 9 || fail "En anden build_references-koersel bruger laasen."
  fi
  info="$(docker image inspect --format '{{.Id}} {{index .Config.Labels "org.kga.splice-pipeline.splicewiz.version"}}' "$IMAGE")" ||
    fail "Image findes ikke: $IMAGE. Koer bin/install.sh eller byg docker/Dockerfile foerst."
  [[ "${info##* }" == "$EXPECTED_SPLICEWIZ_VERSION" ]] ||
    fail "Image mangler SpliceWiz $EXPECTED_SPLICEWIZ_VERSION-label: $IMAGE"
  echo "Image: $IMAGE (${info%% *})"
fi

echo "=== Genom ==="
if nonempty "$GENOME"; then
  report FINDES "$GENOME"
elif [[ "$check_only" == yes ]]; then
  note_missing "$GENOME (kan hentes)"
else
  gz="$GENOME_DIR/.genome.download.fa.gz"
  download "$KGA_GENOME_URL" "$gz"
  if [[ -n "$KGA_GENOME_GZ_MD5" ]]; then
    [[ "$(md5sum -- "$gz" | awk '{print $1}')" == "$KGA_GENOME_GZ_MD5" ]] ||
      fail "md5 for $gz stemmer ikke med KGA_GENOME_GZ_MD5 ($KGA_GENOME_GZ_MD5). Filen er bevaret til kontrol."
  fi
  gzip -dc -- "$gz" > "$GENOME.part" && mv -- "$GENOME.part" "$GENOME" && rm -f -- "$gz"
  nonempty "$GENOME" || fail "Kunne ikke pakke genomet ud: $GENOME"
  built+=("$GENOME"); report BYGGET "$GENOME"
fi

echo "=== Genomindeks ==="
if nonempty "$GENOME"; then
  if nonempty "$GENOME_FAI"; then
    report FINDES "$GENOME_FAI"
  elif [[ "$check_only" == yes ]]; then
    note_missing "$GENOME_FAI (kan bygges)"
  else
    echo "Bygger $GENOME_FAI"
    if docker run --rm --network none --mount "type=bind,src=$GENOME_DIR,dst=/genome" \
        "$IMAGE" samtools faidx "/genome/$(basename "$GENOME")" && nonempty "$GENOME_FAI"; then
      built+=("$GENOME_FAI"); report BYGGET "$GENOME_FAI"
    else
      rm -f -- "$GENOME_FAI"
      fail "Kunne ikke bygge $GENOME_FAI."
    fi
  fi
else
  note_missing "$GENOME_FAI (kraever genom)"
fi

echo "=== Genom-dictionary ==="
if nonempty "$GENOME_DICT"; then
  report FINDES "$GENOME_DICT"
elif nonempty "$LEGACY_GENOME_DICT"; then
  cp -p -- "$LEGACY_GENOME_DICT" "$GENOME_DICT" || fail "Kunne ikke normalisere legacy dictionary: $LEGACY_GENOME_DICT"
  built+=("$GENOME_DICT"); report BYGGET "$GENOME_DICT"
elif [[ "$check_only" == yes ]]; then
  note_missing "$GENOME_DICT (kraeves af ASE; kan oprettes med GATK CreateSequenceDictionary)"
else
  [[ -s "$GENOME" ]] || note_missing "$GENOME_DICT (kraever genom)"
  if nonempty "$GENOME"; then
    echo "Bygger $GENOME_DICT"
    docker run --rm --network none --mount "type=bind,src=$GENOME_DIR,dst=/genome" \
      "$IMAGE" gatk CreateSequenceDictionary \
        -R "/genome/$(basename "$GENOME")" -O "/genome/$(basename "$GENOME_DICT")" ||
      fail "Kunne ikke bygge genom-dictionary: $GENOME_DICT"
    nonempty "$GENOME_DICT" || fail "GATK oprettede ikke dictionary: $GENOME_DICT"
    built+=("$GENOME_DICT"); report BYGGET "$GENOME_DICT"
  fi
fi

echo "=== GTF ==="
if nonempty "$GTF"; then
  report FINDES "$GTF"
elif [[ "$check_only" == yes ]]; then
  note_missing "$GTF (kan hentes)"
elif ! nonempty "$GENOME_FAI"; then
  note_missing "$GTF (kraever genomindeks til kontig-filtrering)"
else
  gz="$(dirname "$GTF")/.gtf.download.gtf.gz"
  download "$KGA_GTF_URL" "$gz"
  # Keep only contigs present in the genome so SpliceWiz/VEP never see unknown sequences.
  gzip -dc -- "$gz" | awk 'BEGIN{FS=OFS="\t"} NR==FNR{c[$1]=1;next} /^#/ || ($1 in c)' "$GENOME_FAI" - > "$GTF.part"
  mv -- "$GTF.part" "$GTF" && rm -f -- "$gz"
  nonempty "$GTF" || fail "GTF er tom efter filtrering: $GTF"
  built+=("$GTF"); report BYGGET "$GTF"
fi

echo "=== VEP-cache ==="
if [[ "$skip_vep_cache" == yes ]]; then
  report SPRUNGET "$VEP_CACHE (patientkoersler skal bruge --online-vep)"
elif nonempty_dir "$VEP_CACHE"; then
  report FINDES "$VEP_CACHE"
elif [[ "$check_only" == yes ]]; then
  note_missing "$VEP_CACHE (kan hentes; flere GB)"
else
  archive="$VEP_REFS/.vep_cache.download.tar.gz"
  download "$KGA_VEP_URL" "$archive"
  tar -xzf "$archive" -C "$VEP_REFS" || fail "Kunne ikke pakke VEP-cache ud. Arkiv bevaret: $archive"
  rm -f -- "$archive"
  nonempty_dir "$VEP_CACHE" || fail "VEP-cache ikke fundet efter udpakning: $VEP_CACHE"
  built+=("$VEP_CACHE"); report BYGGET "$VEP_CACHE"
fi

echo "=== SpliceAI-lookup-modul ==="
if nonempty "$SAI_MODULE"; then
  report FINDES "$SAI_MODULE"
elif [[ "$check_only" == yes ]]; then
  note_missing "$SAI_MODULE (kan hentes)"
else
  sai_parent="$(dirname "$SAI")"
  mkdir -p -- "$sai_parent"
  archive="$sai_parent/.sai.download.tar.gz"
  staging="$(mktemp -d "$sai_parent/.sai.extract.XXXXXXXX")"
  download "$KGA_SAI_URL" "$archive"
  tar -xzf "$archive" -C "$staging" --strip-components=1 || fail "Kunne ikke pakke SAI-modulet ud. Staging bevaret: $staging"
  [[ -s "$staging/google_cloud_run_services/sai10k_predictions.py" ]] ||
    fail "sai10k_predictions.py findes ikke i arkivet. Staging bevaret: $staging"
  mkdir -p -- "$SAI"
  cp -a -- "$staging/google_cloud_run_services/." "$SAI/"
  rm -rf -- "$staging" "$archive"
  nonempty "$SAI_MODULE" || fail "SAI-modul mangler efter kopiering: $SAI_MODULE"
  built+=("$SAI"); report BYGGET "$SAI (commit $KGA_SAI_COMMIT)"
fi

echo "=== SpliceWiz-reference ==="
if nonempty "$SPLICEWIZ_REF/SpliceWiz.ref.gz" && nonempty "$SPLICEWIZ_REF/settings.Rds"; then
  report FINDES "$SPLICEWIZ_REF"
  [[ -s "$SPLICEWIZ_REF/build_manifest.txt" ]] ||
    echo "Bemaerk: build_manifest.txt mangler; referencen er ikke bygget af dette script og er ikke verificeret mod FASTA/GTF."
elif [[ -e "$SPLICEWIZ_REF" || -L "$SPLICEWIZ_REF" ]]; then
  note_missing "$SPLICEWIZ_REF (ufuldstaendig; overskrives ikke, flyt eller ret den manuelt)"
elif ! nonempty "$GENOME" || ! nonempty "$GENOME_FAI" || ! nonempty "$GTF"; then
  note_missing "$SPLICEWIZ_REF (kraever genom, genomindeks og GTF)"
elif [[ "$check_only" == yes ]]; then
  note_missing "$SPLICEWIZ_REF (kan bygges)"
else
  stamp="$(date +%Y%m%d_%H%M%S)"
  mkdir -p -- "$(dirname "$SPLICEWIZ_REF")"
  log="$(dirname "$SPLICEWIZ_REF")/splicewiz_grch38.build.$stamp.log"
  staging="$(mktemp -d "$(dirname "$SPLICEWIZ_REF")/.splicewiz_grch38.building.XXXXXXXX")"
  echo "Bygger SpliceWiz-reference; log: $log"
  docker run --rm --network none \
    --mount "type=bind,src=$GENOME_DIR,dst=/genome,readonly" \
    --mount "type=bind,src=$GTF,dst=/tmp/annotation.gtf,readonly" \
    --mount "type=bind,src=$staging,dst=/reference" \
    "$IMAGE" conda run --no-capture-output -n kga_splicewiz \
    Rscript /opt/kga-splice/scripts/build_splicewiz_reference.R \
      --fasta "/genome/$(basename "$GENOME")" --gtf /tmp/annotation.gtf --output-dir /reference \
    2>&1 | tee "$log" || fail "SpliceWiz-build fejlede. Staging og log bevaret: $staging, $log"
  nonempty "$staging/SpliceWiz.ref.gz" && nonempty "$staging/settings.Rds" && nonempty "$staging/build_manifest.txt" ||
    fail "SpliceWiz-output er ufuldstaendigt. Staging og log bevaret: $staging, $log"
  chmod 770 "$staging"
  mv -T -n -- "$staging" "$SPLICEWIZ_REF"
  [[ ! -e "$staging" ]] || fail "Maalmappen opstod under build. Staging bevaret: $staging"
  built+=("$SPLICEWIZ_REF"); report BYGGET "$SPLICEWIZ_REF"
fi

echo "=== nt/puro-pools og pool-junctionoptaellinger (laboratoriespecifikke) ==="
for condition in nt puro; do
  for path in "$POOL_DIR/$condition/STATUS.txt" "$POOL_DIR/$condition/condition.txt" \
      "$POOL_DIR/$condition/input_bams.txt" "$POOL_DIR/$condition/inputs.tsv" \
      "$POOL_DIR/$condition/reference_${condition}.bam" "$POOL_DIR/$condition/reference_${condition}.bam.bai" \
      "$POOL_COUNTS/$condition/STATUS.txt" "$POOL_COUNTS/$condition/metadata.rds" \
      "$POOL_COUNTS/$condition/inventory.rds"; do
    if nonempty "$path"; then report FINDES "$path"; else note_pool_missing "$path"; fi
  done
  nonempty "$POOL_DIR/$condition/STATUS.txt" &&
    [[ "$(head -n 1 "$POOL_DIR/$condition/STATUS.txt")" == 'COMPLETE - visual reference only;'* ]] ||
    note_pool_missing "$POOL_DIR/$condition/STATUS.txt skal begynde med COMPLETE - visual reference only;"
  nonempty "$POOL_COUNTS/$condition/STATUS.txt" &&
    [[ "$(head -n 1 "$POOL_COUNTS/$condition/STATUS.txt")" == 'COMPLETE - pooled junction counts;'* ]] ||
    note_pool_missing "$POOL_COUNTS/$condition/STATUS.txt skal begynde med COMPLETE - pooled junction counts;"
done

if [[ "$check_only" == no ]] && nonempty "$SPLICEWIZ_REF/SpliceWiz.ref.gz"; then
  echo "=== Kontrol af SpliceWiz-reference i imaget ==="
  docker run --rm --network none --mount "type=bind,src=$SPLICEWIZ_REF,dst=/reference,readonly" \
    "$IMAGE" conda run --no-capture-output -n kga_splicewiz Rscript -e '
      stopifnot(as.character(packageVersion("SpliceWiz")) == "1.12.0")
      settings <- readRDS("/reference/settings.Rds")
      stopifnot(is.list(settings))
      con <- gzfile("/reference/SpliceWiz.ref.gz", "rb")
      stopifnot(length(readBin(con, "raw", 16L)) > 0L)
      close(con)' || fail "SpliceWiz-referencen kunne ikke laeses i imaget."
  report OK "SpliceWiz-reference kan laeses; fuld analyse er ikke valideret af dette trin."
fi

echo "=== Resultat ==="
((${#built[@]} == 0)) || printf 'Bygget: %s\n' "${built[@]}"
if ((${#missing[@]})); then
  printf 'Mangler stadig %d ting. Pipelinen er ikke klar.\n' "${#missing[@]}" >&2
  exit 1
fi
if ((${#pool_missing[@]})); then
  printf 'Alle automatiske referencer er paa plads. %d pool-filer mangler (se docs/REFERENCEBANK.md); koersel paa patientproever kraever dem.\n' "${#pool_missing[@]}" >&2
  exit 3
fi
if [[ "$check_only" == yes ]]; then
  echo "Pool metadata rebind is not performed during --check-only."
else
  echo "=== Matcher pool-count metadata med den konfigurerede sti ==="
  "$KGA_CONTAINER_ENGINE" run --rm --network none \
    --user "$(id -u):$(id -g)" \
    --mount "type=bind,src=$POOL_DIR,dst=$POOL_DIR,readonly" \
    --mount "type=bind,src=$POOL_COUNTS,dst=$POOL_COUNTS" \
    --mount "type=bind,src=$KGA_ROOT/scripts,dst=/migration-scripts,readonly" \
    "$IMAGE" Rscript /migration-scripts/migrate_pool_metadata.R \
      rebind "$POOL_DIR" "$POOL_COUNTS" "$KGA_REFERENCE_ROOT" ||
    fail "Kunne ikke matche pool-count metadata til den konfigurerede poolsti."
fi
echo "Alle kontrollerede referencer findes. Dette er ikke en validering af indholdet."
