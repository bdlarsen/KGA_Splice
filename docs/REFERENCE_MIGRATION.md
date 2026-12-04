# Migrate active KGA Splice Pipeline references

The site-specific migration copies only references consumed by the current
pipeline into `/resources/scripts/kga-splice-pipeline` without modifying its
sources or pipeline configuration. Pool BAMs and provenance contain sensitive
control information. Obtain approval for the destination and permissions;
do not publish or share its contents. The individual reference bank and its
original individual control BAMs are not included.

The migration includes `Refs/references/genome.fa`, `.fai` and the sequence
dictionary (`genome.dict` or legacy `genome.fa.dict`, normalized to
`genome.dict`) for ASE, `GRCh38_Reference.gtf`, the complete SAI module directory, the
SpliceWiz reference, both nt/puro pool directories, and the corresponding
pool junction-count directories. The local RefSeq VEP 115 cache is excluded:
the selected migration setup is intended for `--online-vep` runs.
The installed image also contains software and prediction dependencies;
the migration does not copy or rebuild the image. Region BAMs, patient
outputs, individual bank samples and optional intron-root BAMs are not
part of this reference set. Pool source lists preserve historical paths and
identifiers, not newly copied individual BAMs.

## Preparation

The script requires the old `/drift/RNA/TotalRNA_Splice` sources, a built
`KGA_IMAGE`, Docker, R in that image, GNU core utilities and sufficient
free disk space. Source and scripts are mounted read-only, the container
root filesystem is read-only, `/tmp` is an in-memory temporary filesystem,
and Docker has no network access. Docker itself still manages container
state on the host. The old files must remain stable for the entire copy.
The pools alone are roughly 50 GB; the genome, annotation, SpliceWiz and
counts require additional space. Excluding VEP avoids tens of gigabytes of
small cache files. Check the filesystem containing the
destination and plan for a full copy plus any retained incomplete attempts.

`bin/migrate_references_parallel.sh` is the optimized implementation.
`bin/migrate_references.sh` is retained as a compatibility entry point to the
same implementation. It no longer requires or reads
`reference-file-paths-20261203-135903.txt`. Copies go directly into the final
reference layout, avoiding a staging tree and final rearrangement.

Concurrency is limited by default to four independent streams: one for each
pool, one for each count directory, then the smaller annotation/prediction
references. Pool nt and pool puro therefore never launch 48 competing workers.
Set `KGA_MIGRATION_WORKERS` from 1 to 8 if the shared filesystem requires less
concurrency. `KGA_MIGRATION_SOURCE` and `KGA_MIGRATION_DESTINATION` override
the default source and destination. Each file is copied by one `rsync`
process with `--whole-file`; the large BAMs are not split or delta-scanned.
This is substantially lighter on shared network filesystems than per-file
copy and repeated SHA-256 passes. Required small-reference checksums and final
pool sizes are still recorded or checked. Full verification is not performed
for tens-of-gigabyte BAM files.

The parent `/resources/scripts` must already exist and resolve to itself.
The destination may be created by the script; if it exists, it must be
readable, writable and searchable by the executing user. Ownership may belong
to an administrator or service group. A group/world-writable managed
destination is accepted with an explicit warning. Each run creates a new
mode-700 subdirectory. Verify ACLs, backup policy, downstream access
and Docker's access under local policy; Unix mode checks alone do not prove
appropriate access control. The script refuses symlinks in copied trees.

First run the read-only preflight:

```bash
bash bin/migrate_references.sh
```

The optimized implementation can also be called explicitly:

```bash
bash bin/migrate_references_parallel.sh
```

If copying completed but final validation stopped after the copy phase, resume
that unique directory without copying the large files again:

```bash
bash bin/migrate_references_parallel.sh \
  --finalize /resources/scripts/kga-splice-pipeline/migration.XXXXXXXX
```

The finalizer is idempotent only from an `INCOMPLETE` directory. It normalizes
`genome.fa.dict` to `genome.dict`, validates copied files and pool sizes,
relocates pool metadata, creates checksums and `local.env.example`, and writes
`COMPLETE` last.

It reports approximate source sizes and checks each original pool and every
count inventory entry using the pipeline's normal readers. It does not check
the local VEP cache, prove biological compatibility, or verify control
identities. If it fails, investigate before continuing. It does not copy
anything.

## Copy and configure

After reviewing the preflight, capacity and permissions:

```bash
bash bin/migrate_references.sh --apply
```

Or:

```bash
KGA_MIGRATION_WORKERS=2 bash bin/migrate_references_parallel.sh --apply
```

Do not run two migrations concurrently. The script creates a new directory and
does not reuse an older incomplete copy. Failures leave an `INCOMPLETE`
directory for inspection; a new run creates another unique directory.

Files are copied, not moved. A fresh subdirectory and `STATUS.txt` are created.
SHA-256 files are generated for the small active references, and the copied
pool sizes are compared with their sources. Full checksums of large BAM files
are deliberately not generated by default to avoid another full read pass.

Pool count metadata contains the original pool BAM's path, size and mtime.
After copying, the script preserves the original
`metadata.rds` as `metadata.original.rds`, updates only the copied metadata
to the new pool path and rechecks every count inventory entry. Input lists
and other historical provenance are unchanged. Moving the completed
directory again breaks this path binding; a new migration or separately
validated relocation would be necessary.

Review the printed directory's `STATUS.txt` and `local.env.example`.
Run `bash bin/run_pipeline.sh --setup` and enter the six migrated reference
paths. Keep output and work paths on separately authorized writable storage;
the migration does not change `KGA_OUTPUT_BASE` or `KGA_WORK_ROOT`. Leave the
VEP cache unconfigured and select `--online-vep` for patient runs.

Run `bash bin/build_references.sh --check-only --skip-vep-cache` after configuring and before
running the installer or patient analysis. It checks presence, not content
compatibility. Normal installation can attempt to build missing resources
at configured paths; do not permit it to modify a read-only reference area.
Run a separately authorized validation analysis and inspect results before use.
The previous SpliceWiz reference has no local build manifest; its compatibility
with the old genome/GTF remains to be verified.

This migration and its synthetic tests do not establish clinical validity.
