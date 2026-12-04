# Slurm execution with Docker or Podman

KGA Splice Pipeline can run as a Slurm job when the allocated compute node can
execute the configured container engine. One Slurm job should run one
patient/sample analysis into a new unique project directory.

The pipeline remains a research and validation candidate, not an approved
clinical diagnostic tool.

## 1. Choose Docker or Podman

`config/paths.env` auto-detects `docker`, otherwise `podman`. Set one explicit
value in the private `config/local.env`:

```bash
KGA_CONTAINER_ENGINE=docker
```

or:

```bash
KGA_CONTAINER_ENGINE=podman
```

On a Podman system, `docker` may be Podman's Docker-compatible client. Setting
`podman` explicitly avoids depending on that wrapper.

Install and validate the image before patient work:

```bash
cd /resources/scripts/kga-splice-pipeline/kga-splice-pipeline-v1
KGA_CONTAINER_ENGINE=podman \
  bash bin/install.sh --skip-vep-cache
```

Use `--rebuild` only to force an image rebuild. Do not rebuild while another
production or patient job uses the host unless the operator has approved it.

## 2. Verify the image on the compute node

Container image stores differ between Docker, Podman, users and nodes. Check
from Slurm rather than only on the login node:

```bash
srun --nodes=1 --ntasks=1 --time=00:05:00 bash -lc '
  set -e
  command -v podman
  podman info >/dev/null
  podman image inspect kga-splice-pipeline:1.0.0 >/dev/null
'
```

For Docker, replace `podman` with `docker`. If the check fails, use the same
engine, user and storage configuration as the image build, or follow the
cluster's approved shared-image procedure.

For rootless Podman, an image on the login node is not automatically visible on
another node. A possible operator-controlled transfer is:

```bash
# Build node
podman save -o /shared/kga-splice-pipeline-1.0.0.tar \
  kga-splice-pipeline:1.0.0

# Execution node or allocated job
podman load -i /shared/kga-splice-pipeline-1.0.0.tar
podman image inspect kga-splice-pipeline:1.0.0
```

Record and compare the loaded image ID with the image that was built and
tested.

## 3. Configure shared absolute paths

Run setup once on the shared project copy:

```bash
bash bin/run_pipeline.sh --setup
```

The pipeline, BAM directory, genome, GTF, SAI module, SpliceWiz reference,
nt/puro pools, pool counts, output parent and work root must use absolute paths
that are available identically on the compute node. The launcher creates a
new unique project beneath the configured/external output parent.

Check required paths from Slurm:

```bash
srun --nodes=1 --ntasks=1 --time=00:05:00 bash -lc '
  test -r /absolute/path/to/reference.fa
  test -r /absolute/path/to/annotation.gtf
  test -d /absolute/path/to/pools/reads
  test -d /absolute/path/to/pools/junction_counts
  test -w /absolute/path/to/results
  test -w /absolute/path/to/work
'
```

Never place output or work below an input/reference directory treated as
read-only or immutable.

## 4. Batch script

Use this as a template. Replace every placeholder and verify sample identity,
treatment and genotype before submission.

```bash
#!/usr/bin/env bash
#SBATCH --job-name=kga-splice
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=kga-splice-%j.out
#SBATCH --error=kga-splice-%j.err

set -euo pipefail

PROJECT=/absolute/shared/path/kga-splice-pipeline-v1
OUTPUT_PARENT=/absolute/protected/path/kga-results

cd "$PROJECT"
KGA_ROOT="$PROJECT"
source "$PROJECT/config/paths.env"
ENGINE="${KGA_CONTAINER_ENGINE:-podman}"

command -v "$ENGINE" >/dev/null
"$ENGINE" info >/dev/null
"$ENGINE" image inspect kga-splice-pipeline:1.0.0 >/dev/null

mkdir -p -- "$OUTPUT_PARENT" "$KGA_WORK_ROOT"
bash bin/build_references.sh --check-only --skip-vep-cache

bash bin/run_pipeline.sh \
  --variant CHR-POS-REF-ALT \
  --gene GENE \
  --tx TRANSCRIPT \
  --samples SAMPLE_NT,SAMPLE_PURO \
  --genotype het \
  --bam /absolute/path/to/patient_bams \
  --output "$OUTPUT_PARENT" \
  --online-vep
```


Command for running sample
```bash
cd /resources/scripts/kga-splice-pipeline-v1

cat > run-kga-patient.slurm <<'EOF'
#!/usr/bin/env bash
#SBATCH --job-name=kga-splice
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=kga-splice-%j.out
#SBATCH --error=kga-splice-%j.err

set -euo pipefail

: "${VARIANT:?Set VARIANT, e.g. 22-28725241-AC-A}"
: "${GENE:?Set GENE}"
: "${TX:?Set transcript}"
: "${SAMPLES:?Set SAMPLE_NT,SAMPLE_PURO}"
: "${GENOTYPE:?Set het, hmz, hemi or unknown}"
: "${BAM_DIR:?Set absolute BAM directory}"
: "${OUTPUT_PARENT:?Set absolute results parent}"
: "${PROJECT:?Set absolute pipeline path}"

cd "$PROJECT"

KGA_ROOT="$PROJECT"
# shellcheck source=/dev/null
source "$PROJECT/config/paths.env"

ENGINE="${KGA_CONTAINER_ENGINE:-podman}"
command -v "$ENGINE" >/dev/null
"$ENGINE" info >/dev/null
"$ENGINE" image inspect "$KGA_IMAGE" >/dev/null

[[ -d "$BAM_DIR" && -r "$BAM_DIR" ]]
[[ -d "$OUTPUT_PARENT" && -w "$OUTPUT_PARENT" ]]
mkdir -p -- "$KGA_WORK_ROOT"

bash bin/build_references.sh --check-only --skip-vep-cache

bash bin/run_pipeline.sh \
  --variant "$VARIANT" \
  --gene "$GENE" \
  --tx "$TX" \
  --samples "$SAMPLES" \
  --genotype "$GENOTYPE" \
  --bam "$BAM_DIR" \
  --output "$OUTPUT_PARENT" \
  --online-vep
EOF

chmod 700 run-kga-patient.slurm

export PROJECT=/resources/scripts/kga-splice-pipeline-v1
export OUTPUT_PARENT=/absolute/protected/path/kga-results
export VARIANT=22-28725241-AC-A
export GENE=CHEK2
export TX=NM_007194.4
export SAMPLES=SAMPLE_NT,SAMPLE_PURO
export GENOTYPE=unknown
export BAM_DIR=/absolute/path/to/patient_bams

sbatch \
  --export=ALL \
  run-kga-patient.slurm

squeue -u "$USER"
sacct -j JOBID --format=JobID,State,Elapsed,MaxRSS,ExitCode
tail -n 100 kga-splice-JOBID.out
tail -n 100 kga-splice-JOBID.err
```

Submit:

```bash
sbatch run-kga-splice.slurm
```

Set `ENGINE=docker` on Docker nodes. Alternatively, set
`KGA_CONTAINER_ENGINE` in `config/local.env` and let the pipeline use it
consistently.

`--skip-vep-cache` is valid only with `--online-vep`. Offline VEP requires the
local VEP cache and a normal `build_references.sh --check-only`.

## 5. Networking and online VEP

The main analysis container always uses `--network none`. With
`--online-vep`, the launcher performs one host-side Ensembl REST request before
starting the container. Therefore:

* the Slurm compute node must allow outbound HTTPS;
* only the normalized genomic variant is sent;
* sample IDs, genotype and BAM data are not sent; and
* the output records REST/data release and raw response provenance.

Do not open networking for the analysis container to solve host-side online
VEP access. If the compute partition blocks outbound HTTPS, use offline VEP
and omit `--online-vep`.

## 6. Resources and concurrency

Measure CPU, memory, wall time and disk needs locally. The pipeline does not
automatically derive all tool thread counts from `SLURM_CPUS_PER_TASK`.

* Start with one job per variant/sample analysis.
* Unique output directories avoid run collisions.
* Work output is retained for traceability; do not delete it during a job.
* Do not `scancel` or remove an in-progress project without operator approval.
* Host IGV is interactive and should normally run after the batch job.

Typical starting limits should be adjusted from actual measurements:

```text
--cpus-per-task=16
--mem=64G
--time=24:00:00
```

Requesting more CPUs does not automatically parallelize every tool.

## 7. Troubleshooting

Check Slurm output and the unique project:

```bash
grep -nE 'ERROR|FEJL|INCOMPLETE|Permission denied|no space' \
  kga-splice-JOBID.out kga-splice-JOBID.err

cat /absolute/protected/path/kga-results/NEW_PROJECT/STATUS.txt
find /absolute/protected/path/kga-results/NEW_PROJECT/Logs \
  -maxdepth 1 -type f -print
```

Common causes include:

* image visible on the login node but absent on the allocated node;
* rootless Podman storage belonging to another user;
* absolute paths unavailable in the compute-node namespace;
* output/work filesystems full or not writable;
* outbound HTTPS blocked for online VEP;
* Slurm memory or time limits too low; and
* stale image content despite a matching tag.

## 8. Acceptance before patient work

Run synthetic checks in the target Slurm environment:

```bash
KGA_CONTAINER_ENGINE=podman bash \
  tests/run_synthetic_docker.sh kga-splice-pipeline:1.0.0

bash bin/generate_synthetic_demo.sh \
  /absolute/shared/test-output/synthetic-brca1-demo
```

Inspect the generated report and IGV sessions before scheduling validation or
patient work. Passing synthetic tests does not establish biological, cluster
or clinical validity.
