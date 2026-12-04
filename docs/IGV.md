# IGV sessions and optional snapshots

The pipeline creates `IGV/paired_IGV.xml` and
`IGV/paired_IGV_vswarehouse.xml`. The latter translates `/drift/...` to
`/home/ghuser/Workspace/drift/...`; paths outside `/drift` are not translated.
Both environments need access to all original and region BAMs, indexes,
reference and tracks. Opening XML does not verify remote availability.
Check the hg38 reference and inspect all tracks manually.

The junction coverage minimum is shared across patient and control tracks:
1% of the median of positive regional regtools counts for the first patient,
rounded up and clamped to 3–20 reads. With no positive counts IGV's default
is used and a warning is recorded. See `IGV/junction_threshold.txt`. This
is a visualization filter, not an analysis threshold; lower it in IGV to
inspect weak junctions. IGV and regtools counts may differ.

Region/original alignment tracks are initially hidden, not removed.
Coverage and junction tracks remain visible. Junction IDs correspond to the
current report and may change between runs. The red candidate BED contains
only the exploratory patient-read/pool-non-observation candidates; it can
be empty. The VCF anchor is marked as a one-base IGV region, not the full
altered sequence of an indel. StringTie tracks are unvalidated. Snapshots
and sessions can show original identifiers even when HTML uses short labels.

## Host snapshot during a new run

For a parameter-driven launcher invocation add:

```bash
--host-igv /absolute/path/to/igv --host-igv-isolated
```

The host needs executable IGV, Java, `Rscript` with `xml2`, `xvfb-run`,
`bwrap`, the indexed local FASTA and access to every session resource.
Project, FASTA, IGV and resource paths must not contain whitespace. The
operator must verify the host isolation. Docker's `--network none` does
not isolate a host process. The script attempts bubblewrap network, process
and IPC isolation with read-only filesystem and a writable snapshot directory;
it fails if isolation cannot be established.

After a successful analysis the launcher publishes `Report/index.html` with
the host snapshot. The pending report `Report/.index_pending` and unique
`Report/igv_host_*/` files remain. Snapshot failure publishes a warning
report if possible and returns launcher exit code 2; interrupted publication
can leave no public index. Check host logs as well as `STATUS.txt`.

For an already completed project, a separate report is produced without
overwriting the original:

```bash
Rscript scripts/host_igv_snapshot.R \
  /absolute/path/to/completed/project /absolute/path/to/igv \
  /absolute/path/to/genome.fa --network-isolated
```

The flag confirms the operator's isolation responsibility. The project
must have the completed KGA status and an existing report and session.
Snapshot output uses the session locus and may omit or clip tracks; successful
SVG validation does not establish that all tracks rendered. Compare it
visually with IGV, using a synthetic fixture before patient data.

## Translate an existing session for VSwarehouse

For a completed project, use a **new** output filename:

```bash
Rscript scripts/make_vswarehouse_session.R \
  /absolute/path/to/project/IGV/paired_IGV.xml \
  /absolute/path/to/project/IGV/paired_IGV_vswarehouse.xml
```

The tool only rewrites known path prefixes and refuses to overwrite an
existing destination. It cannot verify file visibility on the other host.
See [ANALYSIS_REPORT.md](ANALYSIS_REPORT.md) for interpretation.
