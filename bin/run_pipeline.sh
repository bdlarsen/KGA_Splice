#!/usr/bin/env bash
set -euo pipefail

KGA_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
# shellcheck source=../config/paths.env
source "$KGA_ROOT/config/paths.env"
DEFAULT_OUTPUT_BASE="$KGA_OUTPUT_BASE"
WORK_ROOT="$KGA_WORK_ROOT"
IMAGE="$KGA_IMAGE"
EXPECTED_IMAGE="${KGA_EXPECTED_IMAGE:-}"
EXPECTED_SPLICEWIZ_VERSION="$KGA_EXPECTED_SPLICEWIZ_VERSION"
SCRIPTS="$KGA_ROOT/scripts"
SAI="$KGA_SAI_DIR"
GENOME="$KGA_GENOME_FA"
GTF="$KGA_GTF"
VEP_REFS="$KGA_VEP_REFS"
VEP_CACHE="$KGA_VEP_CACHE"
POOL_DIR="$KGA_POOL_DIR"
POOL_COUNTS="$KGA_POOL_COUNTS"
original_invocation=()
for arg in "$0" "$@"; do original_invocation+=("$arg"); done
interactive_invocation=no
if (($# == 0)); then interactive_invocation=yes; fi

usage() {
  cat <<'EOF'
KGA Splice Pipeline forsknings-/valideringskandidat. Ikke godkendt til klinisk brug.

Interaktivt: bash bin/run_pipeline.sh
Opsaetning:  bash bin/run_pipeline.sh --setup
Parametre:   bash bin/run_pipeline.sh --variant VAR --gene GEN --tx TRANSKRIPT \
               --samples ID eller ID_NT,ID_PURO --genotype het|hmz|hemi|unknown \
               --bam /absolut/bammappe [--output /absolut/outputmappe]

Variant er CHR-POS-REF-ALT eller en lokal .vcf/.vcf.gz-fil. For et par er
foerste ID uden puromycin og andet ID med puromycin. Enkeltproeve har ukendt
behandling. Identitet, behandling og genotype skal bekraeftes uafhaengigt.
Output er som standard KGA_OUTPUT_BASE (se config/paths.env); --output vaelger en anden eksisterende
outputmappe. Interaktivt bruges standardmappen ved at trykke Enter.
Analysen starter uden et afsluttende ja/nej-spoergsmaal. --yes accepteres
fortsat for kompatibilitet, men er ikke noedvendig.
Bank (valgfri): --bank BANK --bank-person PERSON_ID --bank-approved
  --bank-nt LISTE --bank-puro LISTE
--bank kan udelades, naar KGA_BANK_DIR er konfigureret; --bank tilsidesaetter den.
Ved enkeltproeve: --bank-condition nt|puro og kun den tilsvarende liste.
--bank-approved bekraefter identitet, behandling og manuel kontrol af referencer,
herunder slægtskab, genotype, QC og egnethed for genet.
--bank-auto-controls vaelger alle bankens kontroller efter automatisk ID-fravalg;
samme person under et andet ID og slaegtninge opdages ikke automatisk.
--bank-subsample-20m bekraefter, at bankkontrollerne er filtreret med
samtools -F 0x904 -q 20 og nedproevet til ca. 20 mio. med seed 100.
De faste nt- og puro-pools anvendes som standard; manglende pools stopper koerslen.
--intron-root /absolut/kontrol-bam-rod tilvaelger eksperimentel introndaekning.
SpliceWiz koeres automatisk for CHEK2 NM_007194.4 med et nt/puro-par ved at
bruge KGA_SPLICEWIZ_REF fra config/local.env. --splicewiz-reference
/absolut/reference tilsidesaetter stien; --no-splicewiz fravaelger analysen.
Eksperimentelle exonbin-taellinger er aktiveret som standard.
Eksperimentelle StringTie-genmodeller genereres separat for hver proeve.
FRASER/rMATS PSI koeres for et nt/puro-par med matchede pools; --no-psi fravaelger PSI.
PSI er eksperimentel og antager paired-end, fr-firststrand og 151 bp.
--online-vep bruger Ensembl REST VEP med RefSeq paa vaerten i stedet for den
lokale VEP-cache. Kun den genomiske variant sendes; gen/transkript filtreres lokalt.
Docker-analysen forbliver netvaerksisoleret. Online opslag er opt-in.
KGA_IMAGE vaelger et andet image; KGA_EXPECTED_IMAGE kan fastlaase image-ID.
SpliceWiz-pseudoexonanalyse er endnu ikke udfoert.
--exon-counts og --exon-image-id SHA256 accepteres fortsat for kompatibilitet;
hvis et ID angives, skal det matche det testede hovedimage.
Vaerts-IGV (valgfri): --host-igv /absolut/sti/til/igv --host-igv-isolated
bekraefter at vaertsprocessens netvaerk er isoleret. Resultatet er en ny
rapportfil; den oprindelige rapport aendres ikke.
EOF
}

fail() { printf 'FEJL: %s\n' "$*" >&2; exit 1; }
if (($# == 1)) && [[ "$1" == --setup ]]; then
  exec bash "$KGA_ROOT/bin/configure_paths.sh" --reconfigure
fi
variant= gene= tx= samples= genotype= bam= output_base="$DEFAULT_OUTPUT_BASE" output_set=no confirm=no
bank= bank_person= bank_nt= bank_puro= bank_condition= bank_approved=no bank_subsample=no bank_auto=no intron_root= exon_counts=no exon_image_id=
host_igv= host_igv_isolated=no splicewiz_reference=
splicewiz_reference_explicit=no splicewiz_disabled=no
psi_enabled=yes
online_vep=no
pool_candidate_list=
if (($# == 0)); then
  [[ -t 0 ]] || fail "Interaktiv indtastning kraever en terminal. Se --help."
  read -r -p "Variant (CHR-POS-REF-ALT eller VCF-sti): " variant
  read -r -p "Gen: " gene
  read -r -p "Versionsspecifikt transkript: " tx
  read -r -p "Proeve-ID (et ID eller ID_NT,ID_PURO): " samples
  read -r -p "Genotype (het/hmz/hemi/unknown): " genotype
  read -r -p "Absolut sti til BAM-mappe: " bam
  read -r -p "Outputmappe [${DEFAULT_OUTPUT_BASE}]: " chosen_output
  if [[ -n "$chosen_output" ]]; then output_base="$chosen_output"; fi
  read -r -p "Brug online Ensembl VEP i stedet for lokal cache? [j/N]: " online_choice
  case "${online_choice,,}" in
    j|ja|y|yes) online_vep=yes ;;
    ""|n|nej|no) ;;
    *) fail "Svar ja eller nej til online VEP." ;;
  esac
else
  while (($#)); do
    case "$1" in
      --help|-h) usage; exit 0 ;;
      --yes) [[ "$confirm" == no ]] || fail "Gentaget --yes."; confirm=yes; shift ;;
      --no-psi) [[ "$psi_enabled" == yes ]] || fail "Gentaget --no-psi."; psi_enabled=no; shift ;;
      --bank-approved) [[ "$bank_approved" == no ]] || fail "Gentaget --bank-approved."; bank_approved=yes; shift ;;
      --bank-auto-controls) [[ "$bank_auto" == no ]] || fail "Gentaget --bank-auto-controls."; bank_auto=yes; shift ;;
      --bank-subsample-20m) [[ "$bank_subsample" == no ]] || fail "Gentaget --bank-subsample-20m."; bank_subsample=yes; shift ;;
      --exon-counts) [[ "$exon_counts" == no ]] || fail "Gentaget --exon-counts."; exon_counts=yes; shift ;;
      --host-igv-isolated) [[ "$host_igv_isolated" == no ]] || fail "Gentaget --host-igv-isolated."; host_igv_isolated=yes; shift ;;
      --no-splicewiz) [[ "$splicewiz_disabled" == no ]] || fail "Gentaget --no-splicewiz."; splicewiz_disabled=yes; shift ;;
      --online-vep) [[ "$online_vep" == no ]] || fail "Gentaget --online-vep."; online_vep=yes; shift ;;
      --variant|--gene|--tx|--samples|--genotype|--bam|--output|--bank|--bank-person|--bank-nt|--bank-puro|--bank-condition|--intron-root|--exon-image-id|--host-igv|--pool-candidate-list|--splicewiz-reference)
        key="$1"; (($# >= 2)) || fail "Manglende vaerdi for $key."
        [[ -n "$2" && "$2" != --* ]] || fail "Manglende vaerdi for $key."
        case "$key" in
          --variant) [[ -z "$variant" ]] || fail "Gentaget $key."; variant="$2" ;;
          --gene) [[ -z "$gene" ]] || fail "Gentaget $key."; gene="$2" ;;
          --tx) [[ -z "$tx" ]] || fail "Gentaget $key."; tx="$2" ;;
          --samples) [[ -z "$samples" ]] || fail "Gentaget $key."; samples="$2" ;;
          --genotype) [[ -z "$genotype" ]] || fail "Gentaget $key."; genotype="$2" ;;
          --bam) [[ -z "$bam" ]] || fail "Gentaget $key."; bam="$2" ;;
          --output) [[ "$output_set" == no ]] || fail "Gentaget $key."; output_base="$2"; output_set=yes ;;
          --bank) [[ -z "$bank" ]] || fail "Gentaget $key."; bank="$2" ;;
          --bank-person) [[ -z "$bank_person" ]] || fail "Gentaget $key."; bank_person="$2" ;;
          --bank-nt) [[ -z "$bank_nt" ]] || fail "Gentaget $key."; bank_nt="$2" ;;
          --bank-puro) [[ -z "$bank_puro" ]] || fail "Gentaget $key."; bank_puro="$2" ;;
          --bank-condition) [[ -z "$bank_condition" ]] || fail "Gentaget $key."; bank_condition="$2" ;;
          --intron-root) [[ -z "$intron_root" ]] || fail "Gentaget $key."; intron_root="$2" ;;
          --exon-image-id) [[ -z "$exon_image_id" ]] || fail "Gentaget $key."; exon_image_id="$2" ;;
          --host-igv) [[ -z "$host_igv" ]] || fail "Gentaget $key."; host_igv="$2" ;;
          --pool-candidate-list) [[ -z "$pool_candidate_list" ]] || fail "Gentaget $key."; pool_candidate_list="$2" ;;
          --splicewiz-reference) [[ "$splicewiz_reference_explicit" == no ]] || fail "Gentaget $key."; splicewiz_reference="$2"; splicewiz_reference_explicit=yes ;;
        esac
        shift 2 ;;
      *) fail "Ukendt argument: $1. Se --help." ;;
    esac
  done
fi

[[ -n "$variant" && -n "$gene" && -n "$tx" && -n "$samples" && -n "$genotype" && -n "$bam" ]] ||
  fail "Alle seks patientoplysninger skal angives. Se --help."
if [[ "$splicewiz_disabled" == yes && "$splicewiz_reference_explicit" == yes ]]; then
  fail "--no-splicewiz kan ikke kombineres med --splicewiz-reference."
fi
if [[ "$splicewiz_disabled" == no && "$splicewiz_reference_explicit" == no &&
      "$gene" == CHEK2 && "$tx" == NM_007194.4 && "$samples" == *,* ]]; then
  splicewiz_reference="$KGA_SPLICEWIZ_REF"
fi
[[ "$gene" =~ ^[A-Za-z0-9._-]+$ && "$tx" =~ ^[A-Za-z0-9._-]+$ ]] || fail "Ugyldigt gen eller transkript."
[[ "$samples" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*(,[A-Za-z0-9][A-Za-z0-9._-]*)?$ ]] || fail "Ugyldigt proeve-ID."
first="${samples%%,*}"
[[ "$samples" != *,* || "$first" != "${samples#*,}" ]] || fail "De to proeve-ID'er skal vaere forskellige."
case "$genotype" in het|hmz|hemi|unknown) ;; *) fail "Genotype skal vaere het, hmz, hemi eller unknown." ;; esac
[[ "$bam" == /* && -d "$bam" ]] || fail "BAM-mappen skal vaere en eksisterende absolut sti."
bam="$(realpath -e -- "$bam")"
if [[ -n "$splicewiz_reference" ]]; then
  [[ "$gene" == CHEK2 && "$tx" == NM_007194.4 && "$samples" == *,* ]] ||
    fail "SpliceWiz kraever CHEK2 NM_007194.4 og et parret nt/puro-proevepar."
  [[ "$splicewiz_reference" == /* && -d "$splicewiz_reference" ]] ||
    fail "SpliceWiz-reference skal vaere en eksisterende absolut mappe."
  splicewiz_reference="$(realpath -e -- "$splicewiz_reference")"
  [[ -s "$splicewiz_reference/SpliceWiz.ref.gz" && -s "$splicewiz_reference/settings.Rds" ]] ||
    fail "SpliceWiz-reference er ufuldstaendig; kraever SpliceWiz.ref.gz og settings.Rds: $splicewiz_reference"
  [[ "$splicewiz_reference" != *,* ]] ||
    fail "Stier med komma understottes ikke af Docker --mount: $splicewiz_reference"
fi
[[ "$output_base" == /* && -d "$output_base" ]] || fail "Outputmappen skal vaere en eksisterende absolut sti: $output_base"
output_base="$(realpath -e -- "$output_base")"
[[ -w "$output_base" ]] || fail "Outputmappen er ikke skrivbar: $output_base"
if [[ -n "$host_igv" || "$host_igv_isolated" == yes ]]; then
  [[ -n "$host_igv" && "$host_igv_isolated" == yes ]] || fail "Vaerts-IGV kraever --host-igv og --host-igv-isolated."
  [[ "$host_igv" == /* && -f "$host_igv" && -x "$host_igv" ]] || fail "Vaerts-IGV skal vaere en eksisterende eksekverbar absolut sti."
  [[ -s "$SCRIPTS/host_igv_snapshot.R" && -s "$SCRIPTS/igv_snapshot_core.R" ]] || fail "Vaerts-IGV-scripts mangler."
  command -v Rscript >/dev/null && command -v xvfb-run >/dev/null && command -v bwrap >/dev/null || fail "Vaerts-IGV kraever Rscript, xvfb-run og bubblewrap paa vaerten."
  Rscript -e 'if (!requireNamespace("xml2", quietly=TRUE)) quit(status=1)' || fail "Vaerts-IGV kraever R-pakken xml2 paa vaerten."
  bwrap --die-with-parent --unshare-user --unshare-net --unshare-pid --unshare-ipc --ro-bind / / --tmpfs /tmp --tmpfs /run --proc /proc --dev /dev -- /bin/true || fail "Bubblewrap-isolering virker ikke paa vaerten; vaerts-IGV kan ikke startes sikkert."
  echo "ADVARSEL: Netvaerksisolering for vaerts-IGV er operatorens ansvar; Docker --network none gaelder ikke for vaerten."
fi

bank_mounts=()
bank_args=()
pool_mounts=()
pool_args=()
if [[ -n "$pool_candidate_list" ]]; then
  fail "--pool-candidate-list kan ikke kombineres med de faste matchede pools."
fi
if [[ -n "$bank$bank_person$bank_nt$bank_puro$bank_condition" || "$bank_approved" == yes || "$bank_subsample" == yes || "$bank_auto" == yes ]]; then
  bank="${bank:-$KGA_BANK_DIR}"
  [[ -n "$bank" && "$bank_approved" == yes ]] || fail "Bank kraever --bank eller KGA_BANK_DIR samt --bank-approved."
  [[ "$bank_auto" == yes || -n "$bank_person" ]] || fail "Manuelt bankudvalg kraever --bank-person."
  [[ -z "$bank_person" || "$bank_person" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || fail "Ugyldigt person-ID."
  [[ "$bank" == /* && -d "$bank" ]] || fail "Bank skal vaere en eksisterende absolut mappe."
  bank="$(realpath -e -- "$bank")"
  if [[ "$bank_auto" == yes ]]; then
    [[ -z "$bank_nt$bank_puro" ]] || fail "Automatisk bankudvalg kan ikke kombineres med kontrollister."
    if [[ "$samples" == *,* ]]; then
      [[ -z "$bank_condition" ]] || fail "--bank-condition gaelder kun enkeltproever."
    else
      [[ "$bank_condition" == nt || "$bank_condition" == puro ]] || fail "Enkeltproeve kraever --bank-condition nt eller puro."
    fi
  elif [[ "$samples" == *,* ]]; then
    [[ -z "$bank_condition" && -n "$bank_nt" && -n "$bank_puro" ]] ||
      fail "Et par kraever begge kontrollister og ingen --bank-condition."
  else
    case "$bank_condition" in
      nt) [[ -n "$bank_nt" && -z "$bank_puro" ]] || fail "Enkeltproeve nt kraever kun --bank-nt." ;;
      puro) [[ -n "$bank_puro" && -z "$bank_nt" ]] || fail "Enkeltproeve puro kraever kun --bank-puro." ;;
      *) fail "Enkeltproeve kraever --bank-condition nt eller puro." ;;
    esac
  fi
  [[ "$bank" != *,* ]] || fail "Banksti maa ikke indeholde komma."
  bank_mounts+=(--mount "type=bind,src=$bank,dst=/kga-bank,readonly")
  bank_args=(-bank /kga-bank -bank-approved yes)
  if [[ -n "$bank_person" ]]; then bank_args+=(-bank-person "$bank_person"); fi
  if [[ "$bank_auto" == yes ]]; then bank_args+=(-bank-auto-controls yes); fi
  if [[ "$bank_subsample" == yes ]]; then bank_args+=(-bank-subsample-20m yes); fi
  for condition in nt puro; do
    name="bank_$condition"
    path="${!name}"
    if [[ -n "$path" ]]; then
      [[ "$path" == /* && -f "$path" ]] || fail "Kontrolliste skal vaere en eksisterende absolut fil: $path"
      path="$(realpath -e -- "$path")"
      [[ "$path" != *,* ]] || fail "Kontrollistesti maa ikke indeholde komma."
      bank_mounts+=(--mount "type=bind,src=$path,dst=/kga-controls-$condition,readonly")
      bank_args+=("-bank-$condition" "/kga-controls-$condition")
    fi
  done
  if [[ -n "$bank_condition" ]]; then bank_args+=(-bank-condition "$bank_condition"); fi
fi

if [[ -n "$intron_root" ]]; then
  [[ ${#bank_args[@]} -gt 0 ]] || fail "--intron-root kraever godkendt junctionbank."
  [[ "$intron_root" == /* && -d "$intron_root" ]] || fail "Intron-rod skal vaere en eksisterende absolut mappe."
  intron_root="$(realpath -e -- "$intron_root")"
  [[ "$intron_root" != / && "$intron_root" != *,* ]] || fail "Ugyldig intron-rod."
  [[ -s "$SCRIPTS/intron_exploratory.R" ]] || fail "Intron-script mangler."
  bank_mounts+=(
    --mount "type=bind,src=$intron_root,dst=$intron_root,readonly"
    --mount "type=bind,src=$SCRIPTS/intron_exploratory.R,dst=/opt/kga-splice/scripts/intron_exploratory.R,readonly"
  )
  bank_args+=(-intron-root "$intron_root")
fi

vcf_mount=()
case "$variant" in
  *.vcf|*.vcf.gz)
    [[ "$variant" == /* && -f "$variant" ]] || fail "VCF skal vaere en eksisterende absolut sti."
    variant="$(realpath -e -- "$variant")"
    vcf_mount=(--mount "type=bind,src=$variant,dst=$variant,readonly") ;;
  *)
    [[ "$variant" =~ ^(chr)?([0-9]+|X|Y|M|MT)-[0-9]+-[ACGTacgt]+-[ACGTacgt]+$ ]] ||
      fail "Variant skal vaere CHR-POS-REF-ALT eller en absolut VCF-sti." ;;
esac
for path in "$bam" "$variant" "$KGA_ROOT" "$output_base"; do
  [[ "$path" != *,* ]] || fail "Stier med komma understottes ikke af Docker --mount: $path"
done

for path in "$SCRIPTS/run_analysis.R" "$SCRIPTS/clinical_core.R" "$SCRIPTS/pool_counts_core.R" \
  "$SCRIPTS/report_core.R" "$SCRIPTS/gene_models.R" "$SCRIPTS/gene_model_screen.R" \
  "$GENOME" "$GENOME.fai" \
  "$GTF" "$SAI/sai10k_predictions.py"; do
  [[ -s "$path" ]] || fail "Noedvendig fil mangler eller er tom: $path"
done
if [[ "$online_vep" == yes ]]; then
  [[ -s "$SCRIPTS/vep_online_lookup.py" ]] || fail "Online VEP-script mangler."
  command -v python3 >/dev/null || fail "python3 kraeves til --online-vep."
fi
if [[ ${#bank_args[@]} -gt 0 ]]; then
  for path in "$SCRIPTS/reference_bank.R" "$SCRIPTS/reference_core.R"; do
    [[ -s "$path" ]] || fail "Noedvendig fil mangler eller er tom: $path"
  done
  bank_mounts+=(
    --mount "type=bind,src=$SCRIPTS/reference_bank.R,dst=/opt/kga-splice/scripts/reference_bank.R,readonly"
    --mount "type=bind,src=$SCRIPTS/reference_core.R,dst=/opt/kga-splice/scripts/reference_core.R,readonly"
  )
fi
for path in "$POOL_DIR" "$POOL_COUNTS"; do
  [[ -d "$path" ]] || fail "Noedvendig mappe mangler: $path"
done
if [[ "$online_vep" == no ]]; then
  [[ -d "$VEP_CACHE" ]] ||
    fail "Noedvendig lokal VEP-cache mangler; brug --online-vep uden cache."
fi
for condition in nt puro; do
  for path in "$POOL_DIR/$condition/STATUS.txt" "$POOL_DIR/$condition/condition.txt" \
    "$POOL_DIR/$condition/input_bams.txt" "$POOL_DIR/$condition/inputs.tsv" \
    "$POOL_DIR/$condition/reference_${condition}.bam" "$POOL_DIR/$condition/reference_${condition}.bam.bai" \
    "$POOL_COUNTS/$condition/STATUS.txt" "$POOL_COUNTS/$condition/metadata.rds" \
    "$POOL_COUNTS/$condition/inventory.rds"; do
    [[ -s "$path" ]] || fail "Noedvendig poolfil mangler eller er tom: $path"
  done
  [[ "$(head -n 1 "$POOL_DIR/$condition/STATUS.txt")" == 'COMPLETE - visual reference only;'* ]] ||
    fail "Pool $condition er ikke fuldfoert."
  [[ "$(head -n 1 "$POOL_COUNTS/$condition/STATUS.txt")" == 'COMPLETE - pooled junction counts;'* ]] ||
    fail "Junctiontaelling for pool $condition er ikke fuldfoert."
done
pool_mounts+=(--mount "type=bind,src=$POOL_DIR,dst=$POOL_DIR,readonly"
              --mount "type=bind,src=$POOL_COUNTS,dst=$POOL_COUNTS,readonly"
              --mount "type=bind,src=$SCRIPTS/pool_counts_core.R,dst=/opt/kga-splice/scripts/pool_counts_core.R,readonly")
pool_args=(-pool-nt "$POOL_DIR/nt" -pool-puro "$POOL_DIR/puro"
           -pool-counts-nt "$POOL_COUNTS/nt" -pool-counts-puro "$POOL_COUNTS/puro")
splicewiz_mounts=()
splicewiz_args=()
psi_mounts=()
if [[ "$psi_enabled" == yes && "$samples" == *,* ]]; then
  for name in pilot_chek2_fraser_psi.R pilot_chek2_rmats_psi.sh render_psi_pilot.R psi_summary.R; do
    [[ -s "$SCRIPTS/$name" ]] || fail "PSI-script mangler: $name"
    psi_mounts+=(--mount "type=bind,src=$SCRIPTS/$name,dst=/opt/kga-splice/scripts/$name,readonly")
  done
fi
if [[ -n "$splicewiz_reference" ]]; then
  [[ -s "$SCRIPTS/run_chek2_splicewiz.R" ]] || fail "SpliceWiz-script mangler."
  splicewiz_mounts=(--mount "type=bind,src=$splicewiz_reference,dst=$splicewiz_reference,readonly"
                    --mount "type=bind,src=$SCRIPTS/run_chek2_splicewiz.R,dst=/opt/kga-splice/scripts/run_chek2_splicewiz.R,readonly")
  splicewiz_args=(-splicewiz-reference "$splicewiz_reference")
fi
command -v docker >/dev/null || fail "Docker blev ikke fundet."
exon_mounts=()
exon_args=()
if [[ -n "$exon_image_id" ]]; then
  [[ "$exon_image_id" =~ ^sha256:[0-9a-f]{64}$ ]] || fail "Ugyldigt --exon-image-id."
fi
exon_script="$SCRIPTS/quantify_exons.R"
[[ -s "$exon_script" && -s "$SCRIPTS/exon_counts_worker.R" ]] || fail "Exon-scripts mangler."
exon_mounts=(--mount "type=bind,src=$exon_script,dst=/opt/kga-splice/scripts/quantify_exons.R,readonly"
             --mount "type=bind,src=$SCRIPTS/exon_counts_worker.R,dst=/opt/kga-splice/scripts/exon_counts_worker.R,readonly")
exon_args=(-exon-script /opt/kga-splice/scripts/quantify_exons.R)
image_info="$(docker image inspect "$IMAGE" --format '{{.Id}} {{index .Config.Labels "org.kga.splice-pipeline.splicewiz.version"}}')" ||
  fail "Kan ikke inspicere image $IMAGE."
actual="${image_info%% *}"
splicewiz_version="${image_info#* }"
[[ "$splicewiz_version" == "$EXPECTED_SPLICEWIZ_VERSION" ]] ||
  fail "Hovedimaget mangler SpliceWiz $EXPECTED_SPLICEWIZ_VERSION; byg Dockerfile igen."
if [[ ${#psi_mounts[@]} -gt 0 ]]; then
  psi_version="$(docker image inspect "$IMAGE" --format '{{index .Config.Labels "org.kga.splice-pipeline.psi.version"}}')" ||
    fail "Kan ikke inspicere PSI-image."
  [[ "$psi_version" == 1 ]] || fail "Hovedimaget mangler PSI-understoettelse; byg Dockerfile igen."
fi
if [[ -n "$EXPECTED_IMAGE" && "$actual" != "$EXPECTED_IMAGE" ]]; then
  fail "Image-ID matcher ikke KGA_EXPECTED_IMAGE: $actual"
fi
if [[ -n "$exon_image_id" && "$exon_image_id" != "$actual" ]]; then
  fail "--exon-image-id skal matche hovedimaget: $actual"
fi

echo "Proever: $samples | gen: $gene | transkript: $tx | genotype: $genotype"
echo "Variant: $variant | BAM-mappe: $bam"
if [[ "$samples" == *,* ]]; then
  echo "Foerste ID er nt, andet ID er puro."
else
  if [[ -n "$bank_condition" ]]; then
    echo "Enkeltproeve: behandling angivet som $bank_condition."
  else
    echo "Enkeltproeve: behandling er ukendt; nt-pool bruges som uverificeret standard."
  fi
fi
echo "Docker-netvaerk er deaktiveret."
if [[ "$online_vep" == yes ]]; then
  echo "VEP: online Ensembl RefSeq-opslag paa vaerten; lokal VEP-cache springes over."
else
  echo "VEP: lokal offline-cache."
fi
if [[ -n "$splicewiz_reference" ]]; then
  echo "SpliceWiz 1.12.0: CHEK2 med nt/puro og matchede reference-pools."
fi
if [[ ${#bank_args[@]} -gt 0 ]]; then
  echo "Junctionbank: $bank | patientens person-ID: ${bank_person:-ikke angivet}"
  echo "Kontrollister: nt=${bank_nt:-ikke valgt} | puro=${bank_puro:-ikke valgt}"
  if [[ "$bank_auto" == yes ]]; then
    echo "Automatisk bankudvalg: ID-match udelades; andre identiteter og slaegtninge kontrolleres manuelt."
  fi
  echo "Operator har bekraeftet identitet og referencernes egnethed."
  if [[ "$bank_subsample" == yes ]]; then
    echo "Bank: patient filtreres og nedproeves mod ca. 20 mio.; kontrollernes forbehandling er operatorens ansvar."
  fi
fi
echo "Output oprettes i: $output_base"
mkdir -p -- "$WORK_ROOT"
work_root_real="$(realpath -e -- "$WORK_ROOT")"
[[ "$work_root_real" != / ]] || fail "Ugyldig arbejdsmappe: $work_root_real"
[[ "$work_root_real" != *,* && -w "$work_root_real" ]] || fail "Arbejdsmappe er ikke skrivbar eller indeholder komma: $work_root_real"
echo "Kontroller ledig plads paa /, arbejds- og outputfilsystemet:"
df -h / "$work_root_real" "$output_base"
run_dir="$(mktemp -d "$output_base/${first}_${gene}_XXXXXXXX")"
mkdir "$run_dir/tmp"
work_dir="$(mktemp -d "$work_root_real/$(basename "$run_dir")_XXXXXXXX")"
mkdir "$work_dir/cache" "$work_dir/matplotlib"
echo "Projektmappe: $run_dir"
echo "Midlertidig arbejdsmappe: $work_dir"
online_dir="$run_dir/tmp/VEP_Online"
vep_mounts=()
vep_args=()
if [[ "$online_vep" == yes ]]; then
  if ! python3 "$SCRIPTS/vep_online_lookup.py" --variant "$variant" --gene "$gene" \
    --transcript "$tx" --output-dir "$online_dir" \
    >"$run_dir/tmp/vep_online.out" 2>"$run_dir/tmp/vep_online.err"; then
    {
      echo "INCOMPLETE - online VEP lookup failed."
      echo "See tmp/vep_online.out and tmp/vep_online.err; RNA analysis was not started."
    } > "$run_dir/STATUS.txt"
    echo "FEJL: Online VEP-opslag fejlede. Delvis output: $run_dir" >&2
    exit 3
  fi
  vep_args=(-online-vep "$online_dir")
else
  vep_mounts=(--mount "type=bind,src=$VEP_REFS,dst=$VEP_REFS,readonly")
  vep_args=(-vep "$VEP_REFS")
fi
replay=(env "KGA_IMAGE=$IMAGE" "KGA_EXPECTED_IMAGE=$actual" bash "$KGA_ROOT/bin/run_pipeline.sh" --variant "$variant" --gene "$gene" --tx "$tx"
  --samples "$samples" --genotype "$genotype" --bam "$bam" --output "$output_base")
[[ "$online_vep" == no ]] || replay+=(--online-vep)
if [[ -n "$bank" ]]; then
  replay+=(--bank "$bank")
  [[ -z "$bank_person" ]] || replay+=(--bank-person "$bank_person")
  replay+=(--bank-approved)
  [[ "$bank_auto" == no ]] || replay+=(--bank-auto-controls)
  [[ -z "$bank_nt" ]] || replay+=(--bank-nt "$bank_nt")
  [[ -z "$bank_puro" ]] || replay+=(--bank-puro "$bank_puro")
  [[ -z "$bank_condition" ]] || replay+=(--bank-condition "$bank_condition")
  [[ "$bank_subsample" == no ]] || replay+=(--bank-subsample-20m)
fi
[[ -z "$intron_root" ]] || replay+=(--intron-root "$intron_root")
[[ "$exon_counts" == no ]] || replay+=(--exon-counts)
[[ -z "$exon_image_id" ]] || replay+=(--exon-image-id "$exon_image_id")
[[ -z "$host_igv" ]] || replay+=(--host-igv "$host_igv" --host-igv-isolated)
[[ -z "$pool_candidate_list" ]] || replay+=(--pool-candidate-list "$pool_candidate_list")
[[ -z "$splicewiz_reference" ]] || replay+=(--splicewiz-reference "$splicewiz_reference")
[[ "$splicewiz_disabled" == no ]] || replay+=(--no-splicewiz)
[[ "$psi_enabled" == yes ]] || replay+=(--no-psi)
{
  printf 'Server: %s\n' "$(hostname)"
  printf 'Image: %s\nImage-ID: %s\n' "$IMAGE" "$actual"
  printf 'Invocation type: %s\n' "$interactive_invocation"
  printf 'Original invocation: '; printf '%q ' bash "${original_invocation[@]}"; printf '\n'
  printf 'Reconstructed launcher command: '; printf '%q ' "${replay[@]}"; printf '\n'
} > "$run_dir/tmp/report_provenance.txt"
{
  printf 'Image: %s\nImage-ID: %s\n' "$IMAGE" "$actual"
  printf 'Temporary working directory: %s\n' "$work_dir"
  sha256sum "$SCRIPTS/run_analysis.R" "$SCRIPTS/clinical_core.R" "$SCRIPTS/pool_counts_core.R"
  sha256sum "$SCRIPTS/report_core.R"
  printf 'IGV path mappings: %s\n' \
    "$KGA_IGV_PATH_MAPS"
  if [[ "$online_vep" == yes ]]; then
    printf 'VEP mode: online Ensembl REST RefSeq; local VEP cache not mounted\n'
    sha256sum "$SCRIPTS/vep_online_lookup.py" "$online_dir/response.json" \
      "$online_dir/annotations.tsv" "$online_dir/provenance.json"
  else
    printf 'VEP mode: local offline cache\n'
  fi
  sha256sum "$SCRIPTS/gene_models.R" "$SCRIPTS/gene_model_screen.R"
  if [[ ${#bank_args[@]} -gt 0 ]]; then
    sha256sum "$SCRIPTS/reference_bank.R" "$SCRIPTS/reference_core.R"
    printf 'Bank: %s\nPatient person-ID: %s\n' "$bank" "$bank_person"
    if [[ -n "$bank_nt" ]]; then sha256sum "$bank_nt"; fi
    if [[ -n "$bank_puro" ]]; then sha256sum "$bank_puro"; fi
  fi
  if [[ -n "$intron_root" ]]; then
    printf 'Intron control BAM root: %s\n' "$intron_root"
    sha256sum "$SCRIPTS/intron_exploratory.R"
  fi
  if [[ -n "$pool_candidate_list" ]]; then sha256sum "$pool_candidate_list"; fi
  sha256sum "$exon_script" "$SCRIPTS/exon_counts_worker.R"
  if [[ ${#psi_mounts[@]} -gt 0 ]]; then
    sha256sum "$SCRIPTS/pilot_chek2_fraser_psi.R" "$SCRIPTS/pilot_chek2_rmats_psi.sh" \
      "$SCRIPTS/render_psi_pilot.R" "$SCRIPTS/psi_summary.R"
  fi
  if [[ -n "$splicewiz_reference" ]]; then
    printf 'SpliceWiz reference: %s\n' "$splicewiz_reference"
    printf 'SpliceWiz script: %s\n' "$SCRIPTS/run_chek2_splicewiz.R"
    sha256sum "$SCRIPTS/run_chek2_splicewiz.R" "$SCRIPTS/build_splicewiz_reference.R"
  fi
} > "$run_dir/tmp/launcher_provenance.txt"

host_report_args=()
[[ -z "$host_igv" ]] || host_report_args=(-host-igv-pending yes)
if docker run --rm --network none \
  --hostname kga-splice-local --add-host kga-splice-local:127.0.0.1 \
  --mount "type=bind,src=$bam,dst=$bam,readonly" \
  --mount "type=bind,src=$(dirname "$GENOME"),dst=$(dirname "$GENOME"),readonly" \
  --mount "type=bind,src=$GTF,dst=$GTF,readonly" \
  --mount "type=bind,src=$SAI,dst=$SAI,readonly" \
  --mount "type=bind,src=$run_dir,dst=$run_dir" \
  --mount "type=bind,src=$work_dir,dst=/tmp" \
  --mount "type=bind,src=$SCRIPTS/run_analysis.R,dst=/opt/kga-splice/scripts/run_analysis.R,readonly" \
  --mount "type=bind,src=$SCRIPTS/clinical_core.R,dst=/opt/kga-splice/scripts/clinical_core.R,readonly" \
  --mount "type=bind,src=$SCRIPTS/report_core.R,dst=/opt/kga-splice/scripts/report_core.R,readonly" \
  --mount "type=bind,src=$SCRIPTS/gene_models.R,dst=/opt/kga-splice/scripts/gene_models.R,readonly" \
  --mount "type=bind,src=$SCRIPTS/gene_model_screen.R,dst=/opt/kga-splice/scripts/gene_model_screen.R,readonly" \
  "${vep_mounts[@]}" "${bank_mounts[@]}" "${pool_mounts[@]}" "${vcf_mount[@]}" "${exon_mounts[@]}" "${splicewiz_mounts[@]}" "${psi_mounts[@]}" \
  -e TMPDIR=/tmp -e TMP=/tmp -e TEMP=/tmp \
  -e XDG_CACHE_HOME=/tmp/cache -e MPLCONFIGDIR=/tmp/matplotlib \
  -e KGA_IGV_PATH_MAPS="$KGA_IGV_PATH_MAPS" "$actual" \
  Rscript /opt/kga-splice/scripts/run_analysis.R \
    -variant "$variant" -gene "$gene" -tx "$tx" -project-dir "$run_dir" \
    -bam "$bam" -s "$samples" -gt "$genotype" \
    -g "$GENOME" -gtf "$GTF" \
    "${vep_args[@]}" \
    -sai-module "$SAI/sai10k_predictions.py" -gene-models yes -psi "$psi_enabled" "${bank_args[@]}" "${pool_args[@]}" "${exon_args[@]}" "${splicewiz_args[@]}" "${host_report_args[@]}"; then
  echo "Koersel afsluttet: $run_dir"
  echo "Gennemgaa STATUS.txt og logs foer fortolkning."
  echo "IGV: $run_dir/IGV/paired_IGV.xml"
  echo "IGV VSwarehouse: $run_dir/IGV/paired_IGV_vswarehouse.xml"
  if [[ -n "$host_igv" ]]; then
    if ! Rscript "$SCRIPTS/host_igv_snapshot.R" "$run_dir" "$host_igv" \
      "$GENOME" --network-isolated --pending-report; then
      echo "ADVARSEL: Vaerts-IGV snapshot fejlede; se fejlbesked og rapporten, hvis den blev udgivet." >&2
      exit 2
    fi
  fi
else
  status=$?
  echo "FEJL: Docker/analysen afsluttede med kode $status. Delvis output er bevaret: $run_dir" >&2
  exit "$status"
fi
