# Individual junction reference bank and BAM pools

These workflows are exploratory research candidates, not clinically
validated. Verify identities, treatment, tissue, protocol, QC, relatedness,
genotype and reference compatibility. `qc=pass` is an operator assertion,
not independent quality control. This guide adapts the ClinV1 workflows to
the current scripts; historical paths and unavailable legacy helpers are
not applicable to this pipeline.

For the site-specific migration of the existing ClinV1 references, including
these pools, see [reference migration](REFERENCE_MIGRATION.md).

### Consolidation preflight and comparison strategy

The original full-input individual junction bank is the intended source for
individual comparisons. Subsampled BAMs, their junction bank and merged pools
have a different preprocessing history; keep them separate and do not use
them as the individual comparison bank. The existing pipeline also uses
pooled data for exploratory patient/pool comparisons, including PSI and
CHEK2 SpliceWiz exon coverage, in addition to visualization. These analyses
do not use the individual full-input junction bank as their reference and are
not validated differential statistics. Do not mix their counts or treat
pooled samples as individual controls.
Raw junction read counts are descriptive and depend on sequencing depth and
other technical factors; they are not normalized splice usage or a validated
statistical test.

`scripts/check_reference_consolidation.R` is a read-only preflight for a
specific existing layout. It accepts `--original-bank`, `--subsample-bank`,
`--subsample-provenance`, `--expression`, `--pool-dir` and `--pool-counts`.
It checks cohort identity and recorded provenance, bank chromosome inventories,
pool count metadata and inventories, and copied expression quantification
MD5s. It requires the copied subsample BAMs and indexes to be accessible at
the paths recorded in the expression manifest. A passed check does **not**
establish BAM identity by checksum, verify source stability, perform biological
QC, copy or consolidate files, validate a migrated bank, or change configuration.
All inputs and diagnostic output can contain sensitive sample identifiers or
paths; keep them in the protected environment.

`scripts/stage_reference_samples.R` accepts the same six input options plus
`--output-dir`. With both `--legacy-root` and `--gtf`, it creates a
consolidated bank; without them it creates a partial staging copy only. It
creates a new, non-existing
`bank_v1.<unique-suffix>` directory, re-runs the preflight and copies each
sample's full-input and subsampled junction banks separately, the selected
subsample files and copied DRAGEN quantification. It also copies the two
visualization pools and their junction counts, verifies copied pool and
subsample BAMs and indexes against their sources, and updates the copied
pool input lists and count metadata to point to the staged files. Original
input lists, count metadata and the old-to-new input mapping are preserved
under `provenance/pool_relocation/`. Historical provenance and logs still
refer to their original locations. It preserves original bank
settings and dictionaries, expression provenance and per-sample source paths,
and creates sample, paired-sample, junction and copy-checksum tables. The
`expression/reuse_manifest.tsv` points at the copied per-sample quantifications
and relocated pool inputs and can be passed as `--manifest` to
`reference_expression.R`; it preserves original BAM paths as provenance.
Each copied file is MD5-checked against the source before and after the copy;
sample junction inventories and expression-manifest quantification checksums
are checked again in the staged data. `summaries/copy_inventory.tsv` records
checksums of the initially copied source files; files rewritten during pool
relocation subsequently have different checksums, and their original versions
are preserved in the relocation provenance. Symbolic links are rejected. The output
is private to the invoking user where supported. This performs multiple reads
of each large BAM and requires sufficient free space and substantial time.
Do not run it while source data are being changed.

The full mode copies the remainder of the legacy root to `archive/legacy`,
excluding individual bank sample directories and any exact active pool or
subsample directories already copied into their new locations. This can
include other, non-active subsamples and can require substantial additional
space. It creates a MANE Select table using the GTF identified by the original
expression provenance. The source bank and archive remain untouched.
`STATUS.txt` is marked `COMPLETE` only after copying and structural checks;
this is not biological, clinical or real-server validation. Without the two
full-mode arguments it remains `STAGED` and cannot be used for cutover. If
copying fails, `INCOMPLETE` output is preserved for inspection; use a new
output name for another attempt. Previously created banks may describe pools
as being for visualization without mentioning the existing exploratory
pool-based analyses; that wording does not change their contents or behavior.

The consolidated bank layout is supported for reading and comparison, using
only `junctions/full`. It is immutable: adding samples requires a new bank.
After separate review and validation, merge the generated `local.env.example`
settings into `config/local.env` manually. `KGA_BANK_DIR` supplies a default
bank path for an explicitly requested and approved comparison; `--bank`
overrides it. Setting the path alone does not enable bank comparison.

Existing
individual comparison code can optionally subsample the patient's data when
`--bank-subsample-20m` is explicitly supplied; do not use that option with the
full-input bank. Verify compatible tools, parameters and library protocols
before comparing.

### Running a full consolidation on the server

Transfer the updated scripts and verify that the server checkout contains
`stage_reference_samples.R`, `check_reference_consolidation.R`,
`migrate_pool_metadata.R`, and `mane_expression.R`. Choose approved,
read-only sources and an existing protected destination inside the pipeline
project. The following example assumes all source paths are under `/drift`
or `/resources`. Replace the placeholders locally; do not share the resulting
provenance or logs outside the protected environment.

```bash
cd /absolute/path/to/kga-splice-pipeline-v1
export KGA_ROOT="$PWD"
source config/paths.env
LEGACY_ROOT=/absolute/path/to/legacy-bank
ORIGINAL_BANK="$LEGACY_ROOT/bank_v1"
SUBSAMPLE_BANK=/absolute/path/to/subsample-junction-bank
SUBSAMPLE_PROVENANCE=/absolute/path/to/copied-subsamples
EXPRESSION=/absolute/path/to/completed-expression

# The estimate deliberately double-counts overlapping inputs and reserves 20%.
set -o pipefail
required_kb="$(du -sk -- "$LEGACY_ROOT" "$ORIGINAL_BANK" "$SUBSAMPLE_BANK" \
  "$SUBSAMPLE_PROVENANCE" "$KGA_POOL_DIR" "$KGA_POOL_COUNTS" "$EXPRESSION" |
  awk '{sum += $1} END {printf "%.0f", sum * 1.2}')"
available_kb="$(df -Pk -- "$KGA_REFERENCE_ROOT" | awk 'NR==2 {print $4}')"
printf 'Estimated minimum including margin: %s KiB; available: %s KiB\n' \
  "$required_kb" "$available_kb"
[[ "$required_kb" =~ ^[0-9]+$ && "$available_kb" =~ ^[0-9]+$ &&
   "$available_kb" -ge "$required_kb" ]] || {
  echo "Insufficient or unknown free space; do not start migration." >&2
  return 1 2>/dev/null || exit 1
}
```

Confirm that the sum of the reported source sizes plus a safety margin fits
on the destination, allowing for incomplete attempts. Do not run while inputs
are being written. Preflight first, using a built image:

```bash
docker run --rm --network none --read-only --tmpfs /tmp:rw,size=1g \
  --user "$(id -u):$(id -g)" \
  --mount "type=bind,src=/drift,dst=/drift,readonly" \
  --mount "type=bind,src=/resources,dst=/resources,readonly" \
  --mount "type=bind,src=$KGA_ROOT/scripts,dst=/opt/kga-splice/scripts,readonly" \
  "$KGA_IMAGE" Rscript /opt/kga-splice/scripts/check_reference_consolidation.R \
    --original-bank "$ORIGINAL_BANK" --subsample-bank "$SUBSAMPLE_BANK" \
    --subsample-provenance "$SUBSAMPLE_PROVENANCE" --expression "$EXPRESSION" \
    --pool-dir "$KGA_POOL_DIR" --pool-counts "$KGA_POOL_COUNTS"
```

After preflight succeeds and capacity and permissions are confirmed, create
one unique output parent and copy. No existing source or output is replaced:

```bash
umask 077
RUN_DIR="$(mktemp -d -- "$KGA_REFERENCE_ROOT/consolidation.XXXXXXXX")"
BANK="$RUN_DIR/bank_v1.result"
docker run --rm --network none --read-only --tmpfs /tmp:rw,size=1g \
  --user "$(id -u):$(id -g)" \
  --mount "type=bind,src=/drift,dst=/drift,readonly" \
  --mount "type=bind,src=/resources,dst=/resources,readonly" \
  --mount "type=bind,src=$KGA_ROOT/scripts,dst=/opt/kga-splice/scripts,readonly" \
  --mount "type=bind,src=$RUN_DIR,dst=$RUN_DIR" \
  "$KGA_IMAGE" Rscript /opt/kga-splice/scripts/stage_reference_samples.R \
    --original-bank "$ORIGINAL_BANK" --subsample-bank "$SUBSAMPLE_BANK" \
    --subsample-provenance "$SUBSAMPLE_PROVENANCE" --expression "$EXPRESSION" \
    --pool-dir "$KGA_POOL_DIR" --pool-counts "$KGA_POOL_COUNTS" \
    --legacy-root "$LEGACY_ROOT" --gtf "$KGA_GTF" --output-dir "$BANK"
cat "$BANK/STATUS.txt"
```

Keep the bank at its created path: pool metadata binds absolute paths and
moving it invalidates them. Review archive coverage, inventory, permissions,
expression results and generated settings; independently validate the bank
before manual cutover. Never remove the original data based on `COMPLETE`.

Run commands from the pipeline root in an environment containing R,
samtools and regtools, such as the built image. For host commands:

```bash
export KGA_ROOT="$PWD"
source config/paths.env
```

The launcher requires completed nt/puro pools at `$KGA_POOL_DIR/{nt,puro}`
and full-BAM pool counts at `$KGA_POOL_COUNTS/{nt,puro}`. These must be built
from laboratory-approved control BAMs; they cannot be downloaded. No pool
fallback is provided. One pool is one read-weighted sample, not a set of
independent controls. Identity checks against pool input lists are warnings,
not automatic exclusion; no match does not prove independence.

## Create an individual bank

Use coordinate-sorted, indexed BAMs with the same sequence dictionary and
order. Matching names and lengths do not prove identical alignment references
or protocols. Create a fresh bank, on writable storage:

```bash
Rscript "$KGA_ROOT/scripts/reference_bank.R" init \
  --bank /absolute/path/to/new_bank \
  --reference-id GRCh38_totalRNA_v1
```

The reference ID is supplied by the operator. The bank fixes the regtools
binary MD5 and `junctions extract -s XS -a 8 -m 50 -M 500000`. Rebuild a new
bank if the binary or protocol changes. Counting uses entire BAMs and can
be resource intensive. Unknown strands `.`, `*`, `?` remain distinct and
do not match `+` or `-`.

Create a tab-separated manifest with exactly these columns; identifiers
below are synthetic:

```text
sample_id	person_id	condition	bam	qc
P01_nt	P01	nt	/absolute/path/to/P01_nt.bam	pass
P01_puro	P01	puro	/absolute/path/to/P01_puro.bam	pass
P02_nt	P02	nt	/absolute/path/to/P02_nt.bam	pass
```

Use pseudonymous simple IDs, absolute indexed BAMs, one person per
condition, and `nt` or `puro`. The same BAM must not be assigned twice.
Protect the manifest and bank:

```bash
Rscript "$KGA_ROOT/scripts/reference_bank.R" add \
  --bank /absolute/path/to/new_bank \
  --manifest /absolute/path/to/manifest.tsv --workers 2
```

Workers are parallel samples, not threads per BAM. The first sample of a
new bank fixes its dictionary. Only one `add` process may write to a bank.
Unchanged samples are skipped; changed IDs, paths, condition, size or mtime
are rejected. Size and mtime are not cryptographic identity checks.
Successful samples in a batch can be published even if another fails.
Inspect staging and logs; remove a stale lock only after confirming that no
writer is active. Input BAMs should be read-only and output separately writable.

## Build nt and puro pools

Create two lists with one absolute BAM path per line, one treatment per
list. Blank lines and lines beginning with `#` are ignored; duplicate paths
are rejected. Manually exclude the patient and related or otherwise unsuitable
individuals; the script cannot infer identity, genotype or treatment.
The output directories must not exist, but their parents must exist.

For the launcher and subsequent pool junction counts, prepare **merge-only**
pools. If comparable subsamples are desired, prepare and verify those BAMs
first and supply their paths in the lists; merging does not perform that step.

```bash
Rscript "$KGA_ROOT/scripts/reference_pool.R" \
  --list /absolute/path/to/nt_bams.txt --condition nt \
  --output-dir "$KGA_POOL_DIR/nt" --merge-only yes --threads 4
Rscript "$KGA_ROOT/scripts/reference_pool.R" \
  --list /absolute/path/to/puro_bams.txt --condition puro \
  --output-dir "$KGA_POOL_DIR/puro" --merge-only yes --threads 4
```

In the alternative non-merge-only mode, the target is approximate mapped alignments per input according to idxstats;
subsampling is stochastic and template-based. Inputs below target are not
subsampled. This is not gene-expression normalization, and unmapped reads
are not separately filtered. Defaults are 20 million, seed 100 and two
threads. That mode cannot be used to produce the launcher pool junction
counts described below. `--merge-only yes` instead uses inputs without further filtering or
subsampling and cannot be combined with `--target-reads` or `--seed`.
Merge-only checks input and output mapped/unmapped idxstats sums, not
biological quality or equal sample contribution. Output includes
`reference_nt.bam` or `reference_puro.bam`, index, `inputs.tsv`, input lists,
dictionary, logs and `STATUS.txt`. Partial output is retained as `INCOMPLETE`;
investigate and use a new directory rather than overwriting it.

### Copy existing individual subsamples

`scripts/copy_reference_subsamples.R` copies a completed, compatible
subsampling run and verifies its approved manifest against the bank:

```bash
Rscript "$KGA_ROOT/scripts/copy_reference_subsamples.R" \
  --source /absolute/path/to/completed_subsampling \
  --manifest /absolute/path/to/manifest.tsv \
  --bank /absolute/path/to/bank \
  --output-dir /absolute/path/to/new_copy --workers 2
```

The input must match the script's documented 20M, seed 100, `-F 0x904 -q 20`
metadata and completed sample layout. Individual copied files are compared
by SHA-256, with BAM quickcheck, idxstats and full alignment counts; copied
run provenance and logs are not checksum-verified. Paths in historical
provenance and the original bank are not rewritten. New condition lists
reflect the provided manifest, not an independent approval of its samples.
Do not delete source data or assume the bank now uses copied paths. The old
cohort-specific rename script is not part of this pipeline.

## Count full-BAM pool junctions

`count_pool_junctions.R` expects a **completed merge-only** pool and a
compatible bank; it checks merge/input lists, dictionary and the bank's
regtools binary and parameters. Pool metadata, bank and BAM inputs are
read-only. Create a new counts parent, then run one condition at a time:

```bash
mkdir /absolute/path/to/new_pool_counts
Rscript "$KGA_ROOT/scripts/count_pool_junctions.R" \
  --pool-dir "$KGA_POOL_DIR/nt" --condition nt \
  --bank /absolute/path/to/bank \
  --output-dir /absolute/path/to/new_pool_counts/nt
Rscript "$KGA_ROOT/scripts/count_pool_junctions.R" \
  --pool-dir "$KGA_POOL_DIR/puro" --condition puro \
  --bank /absolute/path/to/bank \
  --output-dir /absolute/path/to/new_pool_counts/puro
```

Configure `KGA_POOL_COUNTS` to that parent. This produces a full-BAM BED,
chromosome-split RDS files, `inventory.rds`, `metadata.rds`, provenance
and logs. It can require substantial CPU, RAM and storage; split processing
loads the BED into memory. A pool is not an individual bank sample. The
main pipeline exports regional pool full-BAM counts separately from the
region-extracted counts used in its plots. Do not equate pool counts with
one individual's counts or assume equality to summed individual counts.
`COMPLETE` is a workflow/format status, not clinical or identity validation.

## Reference transcript expression from existing DRAGEN outputs

`scripts/reference_expression.R` builds an **optional, separate expression
reference** from the original transcript-level DRAGEN `*.quant.sf` files. It
does not recount BAMs, filter on variants, change pools or add samples to the
individual junction bank. It requires every individual input in both active
nt and puro pools, exactly once within its condition. All files and manifests
contain potentially sensitive information and must remain in approved private
storage. The script applies the launcher's matched-pool completeness,
merge-only, index and input-provenance checks before selecting inputs.

The `--discover yes` mode follows each active pool input through the verified
individual-subsample copy's `pool_manifest.tsv`, `original_bank_manifest.tsv`,
`results.tsv` and sample `input.tsv`. The copied manifest may retain its old
directory prefix, so its unique sample-directory name is matched within the
condition and the original sample/person metadata are cross-checked. It uses
the `.quant.sf` with the exact same prefix and directory as the original BAM
in the recorded source. It fails on missing, inconsistent, incomplete or
ambiguous provenance or missing quantification. It does not recursively choose
among alternate runs, guess by patient ID or filter variants. The active
individual subsample paths, copied provenance and original quantifications
must be readable. The original source BAM itself need not be present.
The discovered association remains an inference from stored provenance, not
independent proof of identity or treatment; review it locally.

If the legacy layout or historical paths are unavailable, explicitly prepare
a private manifest instead. Verify all matches against source provenance:

```text
sample_id	condition	pool_bam	quant_sf
sample01_nt	nt	/historical/pool/input1.bam	/approved/quant/sample01_nt.quant.sf
sample01_puro	puro	/historical/pool/input2.bam	/approved/quant/sample01_puro.quant.sf
```

`pool_bam` must be the exact text in the corresponding pool's `input_bams.txt`;
`quant_sf` must be an absolute path. Sample IDs and quantification files must
be unique. This manifest is an operator assertion, not an automated proof of
identity. The example is illustrative: include all pool inputs, not just two.
Do not use `*.quant.genes.sf` in place of transcript-level files.

Independently verify that all files were quantified with compatible DRAGEN
versions and settings, the **same transcript annotation**, tissue and library
protocol. The configured `KGA_GTF` is the pipeline reference used alongside the
active pools, but that does not prove it was the DRAGEN quantification GTF.
Confirm it against DRAGEN run provenance. The script checks exact
transcript ID sets and lengths across files, and requires each quantified
transcript to map unambiguously to a gene in that GTF. These checks do **not**
establish that the reference sequences, DRAGEN versions or protocols match.
Files with missing or duplicate transcripts, incompatible lengths, nonnumeric
or negative TPM, missing samples, and ambiguous GTF mappings fail explicitly;
missing values are never filled with zero. Versioned RefSeq identifiers are
preserved. The summary includes NM/NR/XM/XR RefSeq transcripts; gene TPM is
the sum of **all** quantified transcripts mapped to the gene, including
non-RefSeq transcripts if present.

With R installed, create a **new** directory under the approved reference-bank
storage; its parent must already exist. For the documented copied-subsample
layout:

```bash
Rscript scripts/reference_expression.R \
  --pool-dir "$KGA_POOL_DIR" \
  --discover yes --gtf "$KGA_GTF" \
  --output-dir /approved/reference-bank/expression/run-unique
```

Alternatively use the built image. On the documented server, the old subsample
copies and DRAGEN outputs must be mounted read-only at the same absolute paths
as recorded in their provenance. The following example reserves a fresh output
parent under the configured reference root:

```bash
export KGA_ROOT="$PWD"
source config/paths.env
umask 077
RUN_DIR="$(mktemp -d -- "$KGA_REFERENCE_ROOT/expression.XXXXXXXX")"
docker run --rm --network none --user "$(id -u):$(id -g)" \
  --mount "type=bind,src=$KGA_ROOT/scripts,dst=/opt/kga-splice/scripts,readonly" \
  --mount "type=bind,src=$KGA_POOL_DIR,dst=$KGA_POOL_DIR,readonly" \
  --mount "type=bind,src=$KGA_GTF,dst=/inputs/annotation.gtf,readonly" \
  --mount "type=bind,src=/drift,dst=/drift,readonly" \
  --mount "type=bind,src=/projekt,dst=/projekt,readonly" \
  --mount "type=bind,src=$RUN_DIR,dst=/output" \
  "$KGA_IMAGE" Rscript /opt/kga-splice/scripts/reference_expression.R \
    --pool-dir "$KGA_POOL_DIR" --discover yes \
    --gtf /inputs/annotation.gtf --output-dir /output/expression
echo "Output parent: $RUN_DIR"
```

For other layouts, mount all recorded source roots at their unchanged paths,
or use `--manifest PATH` instead of `--discover yes`.
Docker must be able to access each mount; paths containing commas are not
supported by this `--mount` syntax. Never mount an input directory writable.
No existing output is overwritten; failed partial output remains marked
`INCOMPLETE`. `samples/` contains verified copies of the input quantification
files, one per reference sample. `samples/by_sample/<sample_id>/source_paths.tsv`
records its condition, pool BAM, original BAM and directory when known, and
original quantification path and directory. Discovery records the original
BAM from its checked historical provenance; a manually supplied manifest without
that field leaves the original BAM and directory empty rather than inferring
them. Paths can become stale and are not proof of identity or accessibility.
These per-sample records are created only in the new expression output, not
in existing bank sample directories. `manifest.tsv` records the association and
input MD5 checksums. In discovery mode, `discovery.tsv` records each original
BAM and `discovery_provenance.tsv` records the source metadata checksums.
The generated `manifest.tsv` can also be supplied with `--manifest`; its
recorded quantification checksums are verified on reuse.
`PROVENANCE.txt` records the pool-provenance and GTF checksums, calculation
and limitations. `transcript_expression.tsv` contains the mean, sample SD,
median, quartiles, minimum, maximum and fraction with TPM >= 1 for each
versioned RefSeq transcript, separately for nt and puro and across all samples.
SD is `NA` for a single sample. The combined summary is descriptive only:
paired nt/puro samples are not independent biological replicates.

Gene-level statistics are also shown for each condition. The preliminary
`expression_signal` indicator means gene TPM >= 1 in at least 50% of that
condition's references; `low_expression_signal` means the rule was not met.
The 1 TPM / 50% rule is a heuristic, not a validated detection limit or proof
that a gene or a specific transcript can be analysed. Its two outcomes must not
be interpreted as a clinical pass/fail decision. Junction and exon coverage,
read depth, isoform abundance, tissue and protocol still require independent
review and local validation. Original DRAGEN expression is not expression
calculated from the pool BAM, and the pooled summary is not a statistical test.

### MANE Select expression list

`scripts/mane_expression.R` derives a compact table from a completed
expression run, using the `tag "MANE Select"` transcript records in the same
GTF. It checks the GTF checksum against that run's provenance and joins exact
versioned RefSeq transcript IDs. It does not retrieve the latest MANE release,
and does not include MANE Plus Clinical unless also tagged MANE Select.
The output contains the gene, transcript, matching status, nt/puro sample
counts, transcript mean/median/SD/quartiles, gene mean, fraction of samples
with gene TPM >= 1, and the exploratory gene-expression indicator.
Unmatched GTF transcripts are retained with `NA` expression and
`not_in_expression`; a different accession version is not silently substituted.

```bash
Rscript scripts/mane_expression.R \
  --expression-dir /approved/expression-run/expression \
  --gtf "$KGA_GTF" \
  --output-dir /approved/new-mane-output
```

The output directory must not already exist. It contains
`mane_select_expression.tsv`, `PROVENANCE.txt` with input checksums and match
counts, and `STATUS.txt`. A failure can leave an `INCOMPLETE` directory.
The list is a descriptive research reference, not a validated determination of
whether a gene or variant can be evaluated by splicing analysis.

## Use the bank in a pipeline run

Select one list of approved `sample_id` values per condition, one per line.
The operator must exclude the patient, relatives and unsuitable controls
and assess gene-specific genotype, coverage, phenotype, protocol and QC.
The bank and lists are mounted read-only.

```bash
bash bin/run_pipeline.sh \
  --variant CHR-POS-REF-ALT --gene GENE --tx TRANSCRIPT \
  --samples PATIENT_NT,PATIENT_PURO --genotype het \
  --bam /absolute/path/to/patient_bams \
  --bank /absolute/path/to/bank --bank-person PERSON_ID \
  --bank-nt /absolute/path/to/nt_controls.txt \
  --bank-puro /absolute/path/to/puro_controls.txt --bank-approved
```

Use real, validated values in place of placeholders. `--bank-person` uses
the bank's person identity system. `--bank-approved` is required. For a
single sample specify `--bank-condition nt` or `puro` and the corresponding
list. `--bank-auto-controls --bank-approved` selects all matching-condition
bank samples after exact ID and recognized suffix exclusion; different IDs
for the same person or relatives cannot be detected automatically.
Supplying `--bank-person` can additionally exclude that known person.
Pools remain independent of this bank selection and may contain the patient.
Selection and exclusions are recorded in `Logs/`; individual IDs and paths
are sensitive.

`--bank-subsample-20m` is an operator confirmation that **all selected
controls** were preprocessed with `samtools -F 0x904 -q 20`, seed 100 and
approximately 20 million alignments. The patient is filtered and sampled
for the bank comparison only. Fewer than 20M eligible patient alignments
fails. This is not expression normalization; duplicate/QC-fail filtering,
mate handling and region boundaries still matter.

The bank report compares exact junction boundaries and strand, with raw
individual counts and observed-control median/min/max. Non-observation has
unassessed coverage and is not biological zero. Raw counts differ with depth
and expression; neither the interval nor red highlighting is a validated
normal range or significance test. Full individual outputs are under
`JunctionBank/nt` and `JunctionBank/puro`, with HTML detail in
`Report/bank_details.html`.

The local junction share uses the nearest observed annotated junction and
counts sharing the relevant intron boundary and strand. A denominator below
20, a distance tie or unknown strand makes it unavailable. A value of 1
does not exclude unobserved alternatives; it is not exon PSI or LeafCutter.

### Optional intron coverage

With an approved bank comparison add `--intron-root /absolute/path/to/bams`.
Control BAMs and indexes must be under that read-only root. The five
transcript introns nearest the variant boundary are chosen by distance, not
observed retention. Mean intron-body coverage (excluding 10 bases at each
end) is divided by mean coverage in 25 exon bases at each end using
`samtools depth -aa -Q 20 -G 0xF04`. It is not strand-specific, does not
correct overlapping mates and does not measure splice-boundary reads.
Short regions, introns over 1 Mb and zero exon coverage can be unavailable.
The ratio can exceed 1 and is not a retention percentage. PremRNA, other
transcripts/genes, DNA and mapping can affect it. Outputs include
`IntronExploratory/summary.tsv`, `sample_depth.tsv`, inputs, introns, status
and logs. It is not IRFinder and is not clinically validated.

## Standalone comparison and tests

Supply a patient junction BED produced with compatible regtools/version,
reference and settings; this cannot be established from the BED alone.
Region is 1-based inclusive:

```bash
Rscript "$KGA_ROOT/scripts/reference_bank.R" compare \
  --bank /absolute/path/to/bank --patient P01 --condition nt \
  --junctions /absolute/path/to/patient_junctions.bed \
  --region chr22:100000-200000 --controls /absolute/path/to/nt_controls.txt \
  --output-dir /absolute/path/to/new_comparison
```

Repeat with puro and its own control list/output. Comparison records the
union of patient and selected-control observations; empty inputs or NA
do not establish absence or assessability. Checksummed chromosome data
must pass validation. `minus`/`plus` are legacy aliases for `nt`/`puro`;
their legacy pool output names differ from those expected by the launcher.

```bash
Rscript "$KGA_ROOT/tests/test_reference_pool.R"
Rscript "$KGA_ROOT/tests/test_reference_bank.R"
bash "$KGA_ROOT/tests/test_reference_workflows.sh"
```

The first two use simulated tools; the last uses synthetic BAMs and real
local samtools and regtools. None establishes clinical performance.
