# IGV sessions and optional snapshots

The pipeline creates `IGV/paired_IGV.xml` and
`IGV/paired_IGV_vswarehouse.xml`. The latter translates `/drift/...` to
`/home/ghuser/Workspace/drift/...` and `/resources/...` to
`/home/ghuser/Workspace/resources/...`. These are VSwarehouse container paths,
not Windows drive paths.
The VSwarehouse translations are automatic defaults from `config/paths.env`.
No setup value is required:

```bash
KGA_IGV_PATH_MAPS='/resources=>/home/ghuser/Workspace/resources;;/drift=>/home/ghuser/Workspace/drift'
```

Windows IGV uses a separate host-specific mapping, for example:

```bash
KGA_IGV_PATH_MAPS='/resources/scripts=>W:\scripts;;/drift/RNA=>M:\RNA'
```

`paired_IGV.xml` deliberately keeps the
original Linux paths, while `paired_IGV_vswarehouse.xml` receives mappings.
A project copied after completion cannot make the XML discover its new output
location automatically; regenerate that VSwarehouse session with an explicit
old-output to new-output mapping.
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
only exploratory candidates with at least 20 patient reads and zero observed
reads in all relevant control columns, selected separately for each patient
and on all strands. A missing control count does not qualify, and variant
proximity is not required. The report's highlighted-candidate table uses the
same set, including opposite- and unknown-strand junctions, and marks them
red. The VCF anchor is marked as a one-base IGV region, not the full altered
sequence of an indel. StringTie tracks are unvalidated. Snapshots and sessions
can show original identifiers even when HTML uses short labels.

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

## Translate a moved project for Windows or another mount

When results are opened from a Windows drive or another mapped filesystem,
the session must be translated explicitly. Multiple source/destination pairs
can be supplied:

```bash
Rscript scripts/make_vswarehouse_session.R \
  /absolute/path/to/project/IGV/paired_IGV.xml \
  /absolute/path/to/project/IGV/paired_IGV_windows.xml \
  /resources/scripts 'W:\scripts' \
  /drift/RNA 'M:\RNA'
```

The source prefixes must match the paths inside the original XML exactly.
For the established Windows mount, a concrete example is:

```bash
PROJECT=114489457679_CHEK2_VRZFdna5
LINUX_PROJECT=/resources/scripts/kga-splice-pipeline/test-install/kga-splice-pipeline-v1/results/$PROJECT
WINDOWS_PROJECT="W:\\scripts\\kga-splice-pipeline\\test-install\\kga-splice-pipeline-v1\\results\\$PROJECT"

Rscript scripts/make_vswarehouse_session.R \
  "$LINUX_PROJECT/IGV/paired_IGV.xml" \
  "$LINUX_PROJECT/IGV/paired_IGV_windows.xml" \
  /resources/scripts 'W:\scripts' \
  /drift/RNA 'M:\RNA'
```

`/resources/scripts` maps the project, migrated references and pipeline files
in one rule. `/drift/RNA` maps original BAMs and references to `M:\RNA`.
Paths without either prefix remain unchanged and are reported in a warning.
IGV cannot validate that a Windows/VSwarehouse mount is available.

Each pair is a source prefix followed by its destination prefix. The output
must not exist. Paths without a mapping are retained and reported in a
warning, because silently changing only part of a session can create a mix of
valid and invalid tracks. Verify every translated resource on the IGV host.
