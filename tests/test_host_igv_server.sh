#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
igv="${1:-/usr/bin/igv}"
for command in Rscript xvfb-run bwrap sha256sum tr; do
  command -v "$command" >/dev/null || { echo "Mangler: $command" >&2; exit 1; }
done
[[ -x "$igv" && "$igv" == /* ]] || { echo "Angiv en absolut eksekverbar IGV-sti." >&2; exit 1; }
Rscript -e 'if (!requireNamespace("xml2", quietly=TRUE)) quit(status=1)'
[[ "$base" != *[[:space:]\&\<\>]* ]] || { echo "Teststien må ikke indeholde whitespace eller XML-specialtegn." >&2; exit 1; }
testdir="$(mktemp -d "$base/test-host-igv.XXXXXXXX")"
mkdir -p "$testdir/input" "$testdir/project/IGV" "$testdir/project/Report" "$testdir/sandbox"
fasta="$testdir/input/genome.fa"
{ printf '>chrSynthetic\n'; printf '%1000s' '' | tr ' ' A; printf '\n'; } > "$fasta"
printf 'chrSynthetic\t1000\t14\t1000\t1001\n' > "$fasta.fai"
printf 'chrSynthetic\t100\t200\tsynthetic_feature\t0\t+\n' > "$testdir/input/feature.bed"
printf '<Session genome="synthetic" locus="chrSynthetic:1-500" version="8"><Resources><Resource path="%s"/></Resources></Session>\n' \
  "$testdir/input/feature.bed" > "$testdir/project/IGV/paired_IGV.xml"
printf '<html><body><h2>IGV-snapshot</h2><p>Ikke aktiveret</p><p>Heatmaps: synthetic</p></body></html>\n' \
  > "$testdir/project/Report/index.html"
printf '%s\n' 'KGA Splice Pipeline research/validation candidate - not approved for clinical use' > "$testdir/project/STATUS.txt"
host_net="$(readlink /proc/self/ns/net)"
bwrap --die-with-parent --unshare-user --unshare-net --unshare-pid --unshare-ipc --ro-bind / / \
  --bind "$testdir/sandbox" "$testdir/sandbox" --tmpfs /tmp --tmpfs /run \
  --proc /proc --dev /dev --setenv HOME "$testdir/sandbox" -- /bin/sh -c '
    set -eu
    test "$(readlink /proc/self/ns/net)" != "$1"
    if touch "$2/input/forbidden" 2>/dev/null; then
      echo "FEJL: input var ikke skrivebeskyttet" >&2; exit 1
    fi
    touch "$2/sandbox/writable"
  ' sh "$host_net" "$testdir"
inputs=("$fasta" "$fasta.fai" "$testdir/input/feature.bed" \
        "$testdir/project/IGV/paired_IGV.xml" "$testdir/project/Report/index.html" "$testdir/project/STATUS.txt")
sha256sum "${inputs[@]}" > "$testdir/before.sha256"
Rscript "$base/scripts/host_igv_snapshot.R" "$testdir/project" "$igv" "$fasta" --network-isolated
sha256sum -c "$testdir/before.sha256"
[[ ! -e "$testdir/input/feature.bed.idx" ]] || { echo "Uventet indeks ved input" >&2; exit 1; }
mkdir -p "$testdir/new_project/IGV" "$testdir/new_project/Report"
cp "$testdir/project/IGV/paired_IGV.xml" "$testdir/new_project/IGV/paired_IGV.xml"
cp "$testdir/project/Report/index.html" "$testdir/new_project/Report/.index_pending"
cp "$testdir/project/STATUS.txt" "$testdir/new_project/STATUS.txt"
Rscript "$base/scripts/host_igv_snapshot.R" "$testdir/new_project" "$igv" "$fasta" --network-isolated --pending-report
[[ -s "$testdir/new_project/Report/index.html" ]] || { echo "Hovedrapport mangler" >&2; exit 1; }
grep -q 'igv-host-snapshot' "$testdir/new_project/Report/index.html"
[[ -z "$(find "$testdir/new_project/Report" -maxdepth 1 -name 'index_igv_host_*.html' -print)" ]] || {
  echo "Uventet ekstra hovedrapport" >&2; exit 1;
}
mkdir -p "$testdir/failed_project/IGV" "$testdir/failed_project/Report"
cp "$testdir/project/IGV/paired_IGV.xml" "$testdir/failed_project/IGV/paired_IGV.xml"
cp "$testdir/project/Report/index.html" "$testdir/failed_project/Report/.index_pending"
cp "$testdir/project/STATUS.txt" "$testdir/failed_project/STATUS.txt"
if Rscript "$base/scripts/host_igv_snapshot.R" "$testdir/failed_project" "$testdir/missing_igv" "$fasta" --network-isolated --pending-report; then
  echo "Forventet IGV-fejl udeblev" >&2; exit 1
fi
grep -q 'IGV-snapshot fejlede' "$testdir/failed_project/Report/index.html"
echo "Syntetisk IGV-test gennemført: $testdir"
echo "Åbn både index_igv_host_*.html og new_project/Report/index.html, og kontrollér visuelt at synthetic_feature vises."
echo "Læs også Logs/igv_snapshot.out og .err i den nye igv_host_*-mappe."
