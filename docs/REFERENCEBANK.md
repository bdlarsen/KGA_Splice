# Individual junction reference bank and BAM pools

These workflows are exploratory research candidates, not clinically
validated. Verify identities, treatment, tissue, protocol, QC, relatedness,
genotype and reference compatibility. `qc=pass` is an operator assertion,
not independent quality control. This guide adapts the ClinV1 workflows to
the current scripts; historical paths and unavailable legacy helpers are
not applicable to this pipeline.

For the site-specific migration of the existing ClinV1 references, including
these pools, see [reference migration](REFERENCE_MIGRATION.md).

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
