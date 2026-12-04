# Docker, installation and testing

The image is built from a public Miniconda base by `docker/Dockerfile`; it
does not require a previously built ClinV1 image. The build downloads Conda
and pip packages and includes synthetic tests. It needs network access,
Docker, substantial disk space and time. The image is a research candidate,
not clinically validated.

From the pipeline root:

```bash
docker build -f docker/Dockerfile -t kga-splice-pipeline:1.0.0 .
bash tests/run_synthetic_docker.sh kga-splice-pipeline:1.0.0
```

The synthetic runner uses `--network none` and no patient data. It includes
mocked orchestration, synthetic region extraction, FRASER package-data and
rMATS PSI tests. Passing them does not validate biological performance or
the reference files. `bash bin/install.sh` builds the configured image,
prompts for paths if `config/local.env` is absent, builds/checks references,
and runs these tests. See [QUICKSTART.md](QUICKSTART.md).

`bin/build_references.sh --check-only` only checks presence. Normal mode can
download the UCSC analysisSet FASTA and RefSeq GTF, Ensembl RefSeq VEP 115
cache and pinned Broad SAI module, then build the FASTA index and SpliceWiz
reference. nt/puro pools and counts must be created from laboratory BAMs;
missing pools return status 3, which the installer reports as a warning.
Reference compatibility with existing local data is not automatically
established. Configure sources and paths in `config/local.env`, which is
private and ignored by Git. Inspect retained partial downloads after failure.

The launcher binds input BAMs, references and selected scripts read-only,
uses `--network none`, and writes to a new project and separate work directory.
The host IGV option is a separate process and requires its own isolation.
Work directories are retained and may contain sensitive data. Docker's image,
containerd and other storage are not relocated by the pipeline's work path.
Check capacity and access controls before building or running.

For an interactive shell with no patient mounts:

```bash
docker run --rm -it --network none kga-splice-pipeline:1.0.0 bash
```

Do not bind patient/reference inputs read-write for manual exploration.
Actual image build, tool tests and patient analysis must be checked on the
Linux server; mock tests and image labels alone are not clinical validation.

## Local acceptance and validation

1. Before building, check free space on the actual Docker data filesystem,
   workspace and reference/output filesystems. Record the tested image ID,
   package versions, reference sources and checksums; tags and indirect
   dependencies may change between builds. Review package licensing.
2. Run the synthetic Docker tests offline and record exit status and logs.
   Failure is not a pass; investigate before continuing. These tests do not
   establish reference compatibility, rendered IGV tracks or sensitivity.
3. Check configured FASTA, index, GTF, VEP cache, SAI module, SpliceWiz
   reference, pool inputs and counts against local versions and assembly.
   Presence checks alone do not establish sequence or sample identity.
4. With appropriate authorization, run a known validation pair to a new
   protected output directory with verified sample, genotype and treatment.
   Compare status, logs, predictions, RNA evidence, PSI, figures and IGV
   resources against independently established expected results. Include
   expected failures, non-assessable cases, different variant/effect types,
   batch and reproducibility in a locally approved validation protocol.
5. Record results and resolve discrepancies before considering deployment.
   A successful example does not establish clinical validity, sensitivity
   or specificity. See the [cohort and validation plan](COHORT_VALIDATION.md).
