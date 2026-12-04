# KGA Splice Pipeline: quick start

This pipeline is a **research and validation candidate, not clinically
validated**. Results must not be used alone for patient decisions. The host
needs Docker or Podman, Git, curl, network access, and sufficient disk space.
The engine is auto-detected; set `KGA_CONTAINER_ENGINE=podman` in
`config/local.env` to force Podman. For Slurm execution, see
[SLURM.md](SLURM.md).

## 1. Get the code

```bash
git clone git@github.com:bdlarsen/kga-splice-pipeline-v1.git kga-splice-pipeline-v1
cd kga-splice-pipeline-v1
```

If Git reports `dubious ownership` on a network drive, use
`git -c safe.directory="$(pwd -P)" ...`.

## 2. Install

```bash
bash bin/install.sh
```

Use `bash bin/install.sh --skip-vep-cache` if the pipeline will be run with
`--online-vep`. The local cache remains the default and is downloaded by the
ordinary installer.
The installer now validates and reuses an existing compatible
`kga-splice-pipeline:1.0.0` image, including a real container smoke test.
The smoke test also checks that scripts and tests required by the current
checkout are present inside the image. A labels-compatible but stale image is
rebuilt automatically.
Use `--rebuild` only when a source/Dockerfile change must force a new image.

The installer performs these steps in order:

1. Validates and reuses a compatible `kga-splice-pipeline:1.0.0` image, or
   builds it if absent. `--rebuild` forces the full image build and built-in tests.
2. Prompts for absolute server paths, showing defaults under the clone. Press Enter
   to accept a default. It writes the choices to the Git-ignored `config/local.env`.
   Paths cannot contain commas. No server-wide search is performed.
3. Checks and downloads or builds missing genome, index, RefSeq GTF, VEP cache
   (unless `--skip-vep-cache`),
   SpliceAI-lookup module and SpliceWiz reference.
4. Runs synthetic tests in the image without network access or patient data.

An existing `config/local.env` is kept unchanged on subsequent runs. To change
paths, edit that file; `config/local.env.example` lists supported settings.
To run the guided setup directly without building or analysing, use:

```bash
bash bin/run_pipeline.sh --setup
```

It prompts for the genome, annotation, VEP, SAI, SpliceWiz, pools, results and
temporary work paths. If `config/local.env` already exists, `--setup` preserves
it as a timestamped `config/local.env.backup.YYYYMMDDTHHMMSSZ` before writing the
new values. To configure a completed migration in one step, enter its
`migration.XXXXXXXX` directory at the first `Migreret reference-/pool-rod`
prompt. Setup validates and discovers genome, dictionary, GTF, SAI, SpliceWiz,
both pool BAMs and both pool inventories; leave the prompt empty to retain
individual path entry.
You can also create it before installation to reuse existing data. The installer
stops if input ends during initial path configuration.

The first installation may take several hours and considerable disk space. If a
step fails, investigate before rerunning. Check references without making changes:

```bash
bash bin/build_references.sh --check-only
```

**nt/puro pools require the laboratory's own control BAMs** and cannot be
downloaded. If they are missing, the reference builder returns status 3; the
installer continues with a warning and runs the synthetic tests. Patient runs
still require completed pools and junction counts. See the
[reference bank guide](REFERENCEBANK.md).

Passing these checks does not validate reference content or a patient run.
Downloaded references have not been established as identical to earlier local
references.

## 3. Run a patient sample

Interactively:

```bash
bash bin/run_pipeline.sh
```

Or provide parameters for a paired nt/puro sample:

```bash
bash bin/run_pipeline.sh \
  --variant CHR-POS-REF-ALT \
  --gene GENE \
  --tx TRANSCRIPT \
  --samples SAMPLE_NT,SAMPLE_PURO \
  --genotype het \
  --bam /absolute/path/to/bam_directory
```

Add `--online-vep` to use Ensembl REST VEP with RefSeq on the host instead of
the local VEP cache. This requires host `python3` and outbound HTTPS access to
`rest.ensembl.org`. The lookup sends only the normalized genomic variant;
gene/transcript are used locally for filtering. Sample IDs, genotype and BAM
data are not sent. The Docker
analysis remains isolated with `--network none`. Offline VEP remains the
default. Online lookup failures stop the run before RNA analysis.

* Replace **all placeholders** with verified inputs. The variant format is
  `CHR-POS-REF-ALT`. The first sample is without puromycin, the second with it.
  A single sample has unknown treatment. Genotype is `het`, `hmz`, `hemi`, or
  `unknown`.
* Independently confirm sample identity, treatment and genotype before running.
* SpliceWiz runs automatically for CHEK2 `NM_007194.4` with an nt/puro pair.
  It uses `KGA_SPLICEWIZ_REF` from `config/local.env`, which is configured by
  `bin/configure_paths.sh` and validated or built by `bin/build_references.sh`.
  Use `--splicewiz-reference PATH` only to override the configured path, or
  `--no-splicewiz` to disable it for a run.
* FRASER/rMATS PSI runs by default for a paired nt/puro sample with matched
  pools. Use `--no-psi` to skip it. The assumptions and limitations, including
  clipped rMATS reads, are described in [PSI analysis](PSI_PILOT_REPORT.md).
* Results default to `results/ID_GENE_unique/`; use `--output /absolute/path`
  to select another existing directory.
* See `bash bin/run_pipeline.sh --help` for all options.

## 4. Check the result

```bash
OUT=results/DIRECTORY_NAME
cat "$OUT/STATUS.txt"
```

Open `$OUT/Report/index.html`. Review the status and logs in the project
directory and `tmp/` if the run is incomplete or fails. The report includes
provenance and a reconstructed command. Reports and outputs contain sensitive
patient information and must be protected accordingly.

## Synthetic full-report demo

Generate a complete demonstration project without patient, control or reference
BAM content:

```bash
bash bin/generate_synthetic_demo.sh \
  /absolute/path/to/new-synthetic-demo
```

The output directory must be absent or empty. The Docker run uses `--network none` and
creates synthetic nt/puro/indexed BAM fixtures, an illustrative BRCA1 variant,
all report sections, SpliceWiz and PSI pages, SVG/PDF assets, and IGV sessions.
All IDs, reads and report values are generated. The variant is an illustrative
stress case, not a validated BRCA1 variant or clinical interpretation.

## 5. Update

```bash
git pull
bash bin/install.sh
```

Existing local configuration is retained. Existing references are not rebuilt;
build a new SpliceWiz reference in a new directory when the FASTA, GTF or
version changes.

For interpretation, IGV, Docker, reference-bank operation and validation
planning, see the [documentation index](../README.md#documentation).

## Troubleshooting

| Message | Action |
|---|---|
| `config/paths.env: ... $'\r': command not found` | The file has Windows CRLF line endings. On the server, run `sed -i 's/\r$//' config/paths.env` and retry. If `config/local.env` also has CRLF, inspect it and convert it separately; it contains your local settings. |
| `docker mangler` / `curl mangler` | Install the missing host tool. |
| `Download fejlede` | Check connectivity and retry; inspect retained partial downloads if needed. |
| `Image mangler SpliceWiz 1.12.0-label` | Rebuild the image or select the correct image with `KGA_IMAGE`. |
| `MANGLER ... reference_nt.bam` | Create the required pools; see the reference bank guide. |
| Launcher stops because pools are missing | Complete both pools and counts with the expected `COMPLETE` status. |
