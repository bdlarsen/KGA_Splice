# KGA Splice Pipeline

A research and validation candidate for total RNA splicing analysis (nt/puro).
**Not clinically validated**; results must not be used alone for patient decisions.

The pipeline can be installed from a Git clone. The host needs Docker, Git, curl,
network access and sufficient disk space. The laboratory must supply its own control
BAMs for the nt/puro pools before patient analysis.

```bash
git clone git@github.com:bdlarsen/kga-splice-pipeline-v1.git kga-splice-pipeline-v1
cd kga-splice-pipeline-v1
bash bin/install.sh          # build image, configure paths, build references, test
bash bin/run_pipeline.sh     # run a patient sample
```

See the [quick start](docs/QUICKSTART.md).

## Documentation

* [Quick start](docs/QUICKSTART.md): configuration, installation and running.
* [Analysis and report interpretation](docs/ANALYSIS_REPORT.md): inputs,
  outputs, predictions, gene models, SpliceWiz and interpretation limits.
* [IGV sessions and snapshots](docs/IGV.md): host and VSwarehouse workflows.
* [PSI analysis](docs/PSI_PILOT_REPORT.md): FRASER, rMATS and prediction-guided reporting.
* [Online VEP pilot](docs/VEP_ONLINE_PILOT.md): standalone public-example API test.
* [Reference banks and pools](docs/REFERENCEBANK.md): control selection,
  bank/pool preparation and exploratory comparisons.
* [Existing reference migration](docs/REFERENCE_MIGRATION.md): site-specific,
  controlled copying to the designated reference directory.
* [Docker and testing](docs/DOCKER.md): image, references and synthetic tests.
* [Slurm execution](docs/SLURM.md): Docker/Podman execution on Slurm compute nodes.
* [Git and GitHub](docs/GITHUB.md): reviewing and publishing source safely.
* [Cohort validation plan](docs/COHORT_VALIDATION.md): future work, not an
  implemented OUTRIDER or FRASER cohort outlier workflow.

The main report places exploratory FRASER and rMATS PSI after the prediction
section and links to the full PSI report. Paired nt/puro runs with matched pools
enable PSI by default; `--no-psi` disables it. Single samples skip it explicitly.
Paired CHEK2 `NM_007194.4` runs also select the SpliceWiz reference from
`KGA_SPLICEWIZ_REF` automatically. Use `--no-splicewiz` to skip it or
`--splicewiz-reference` to override the configured path.
Library type, read length, clipping exclusions and control-pool composition
must be checked. See [PSI analysis and limitations](docs/PSI_PILOT_REPORT.md).

## Structure

| Directory | Contents |
|---|---|
| `bin/` | Installation, local path configuration, reference building and pipeline launcher |
| `config/` | Shared defaults in `paths.env`; optional local settings in `local.env` |
| `docker/` | Dockerfile for `kga-splice-pipeline:1.0.0` |
| `scripts/` | Analysis, reporting and reference scripts |
| `tests/` | Synthetic tests |
| `docs/` | Quick start and reference bank guide |
| `references/` | Default reference location; not tracked by Git |
| `results/`, `work/` | Default output and temporary data locations; not tracked by Git |

## References and paths

After building the image, the installer prompts for server paths and writes
`config/local.env`. Press Enter to accept each default under the clone. An existing
`config/local.env` is preserved during normal installation; edit it manually
to change settings. No automatic server-wide discovery is performed.
`bash bin/run_pipeline.sh --setup` provides guided reconfiguration without
building the image or starting an analysis. It saves an existing configuration
as a timestamped backup before replacing it.

`bin/build_references.sh` downloads and builds the UCSC hg38 analysisSet genome,
UCSC RefSeq GTF, Ensembl VEP cache 115, pinned SpliceAI-lookup module and SpliceWiz
reference. Runs can opt in to host-side Ensembl REST RefSeq annotation with
`--online-vep` instead of requiring the local VEP cache; offline remains the
default. Use `bash bin/install.sh --skip-vep-cache` to avoid downloading the
large cache when online VEP is the chosen mode. Downloaded references have not been verified as identical to previous
local references. The nt/puro pools require laboratory control BAMs; see the
[reference bank guide](docs/REFERENCEBANK.md).
