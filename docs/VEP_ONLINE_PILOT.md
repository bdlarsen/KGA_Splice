# Ensembl VEP online mode and public-example pilot

The normal pipeline supports opt-in online RefSeq VEP through:

```bash
bash bin/run_pipeline.sh [normal arguments] --online-vep
```

This replaces the local VEP annotation step only. The host runs
`scripts/vep_online_lookup.py` before the analysis container starts and requires
Python 3 plus outbound HTTPS access to `rest.ensembl.org`. It sends one
normalized GRCh38 VCF-style variant. The requested gene and transcript are
used only for local filtering. Sample IDs, genotype, BAM data and other
patient metadata are not included in the request. The later Docker analysis
still runs with `--network none`.

The output is created under the unique run directory as `tmp/VEP_Online/` with
the raw response, selected-transcript TSV and REST/data release provenance.
Malformed HTTP/JSON responses, wrong assembly, mismatched input, unavailable
release metadata or invalid transcript consequence fields cause explicit
failure before RNA analysis. A valid response without the requested exact
RefSeq transcript is retained as `selected_transcript_not_annotated`; it is not
treated as a negative prediction.

Online VEP is a research alternative, not a validated replacement for the
offline RefSeq 115 cache. Current Ensembl release and transcript versions may
differ from local references. The pipeline reports the retrieved service
release, but the API is not a reproducible frozen cache.

## Fixed public-example pilot

This standalone pilot tests network access and JSON responses using the fixed
public example `rs56116432` from Ensembl's API documentation. It accepts no
patient variant, patient ID or input file. It is separate from the integrated
mode, does not create an annotated VCF, and does not replace the offline
RefSeq 115 cache. The example is a public multiallelic database identifier,
not the pipeline's single biallelic variant input. It cannot establish
equivalence with the pipeline's offline VEP output.

From the project directory, on a host with internet access and Python 3:

```bash
python3 scripts/pilot_vep_rest.py --output /absolute/path/to/new-public-pilot.json
```

The output file must not exist, and its parent must exist. The script contacts
`rest.ensembl.org` for REST and data release, default human assembly and VEP
annotations. It records those responses, the public identifier and UTC time.
Network, HTTP, JSON, assembly or response errors cause failure. Do not mistake
a successful query for version pinning, RefSeq coverage or clinical validation.

Without `--online-vep`, ordinary analysis uses `--network none`, offline VEP
with `--refseq` and local SpliceAI/SAI. Installation downloads software and references
over the network; the report's ClinVar link sends the query to NCBI only
when the user opens it. A host IGV process is separate from the isolated
analysis container and must be isolated independently.

Before patient-facing use, obtain local privacy and security approval for
sending genomic coordinates/alleles to a third party. Verify assembly,
transcript sources and service release, examine service uptime and
error handling, define output compatibility and perform representative
offline-versus-online comparisons including variants, transcripts,
annotation fields and indels. Public API data and versions may change; a
current response is not a reproducible snapshot. Offline mode remains the default until the operator explicitly chooses
`--online-vep`.

On 2026-12-03, a direct public API check returned Ensembl release 116,
GRCh38 and two results for the documented multiallelic example. Their
transcript consequence IDs were Ensembl IDs, with no `NM_` or `NR_`
IDs in those two responses. The configured offline pipeline instead
requests the RefSeq 115 cache. This observation is not a comprehensive
API capability test or an equivalence comparison; it is a concrete reason
not to substitute this default endpoint for the existing workflow.

## Public biallelic RefSeq comparison

The region endpoint also supports `refseq=1`. A public API check on the A
allele at the same documented example returned RefSeq transcript `NR_198898.1`;
the earlier result with Ensembl IDs did not request RefSeq. This is evidence
that RefSeq results are available, not evidence that they match offline VEP.

The following standalone command creates a new `vep-public-comparison.*`
directory in the project. It uses the configured genome, RefSeq cache and
Docker image to annotate this fixed public variant offline, then contacts
Ensembl for the same public biallelic variant with `refseq=1`. It records the
image ID, offline VCF, tool logs, API release, raw response and a comparison
of RefSeq transcript IDs and consequence terms. The only external variant
query is the fixed public example; no patient inputs are accepted.

```bash
bash bin/pilot_vep_refseq_compare.sh
```

For a one-off comparison with an existing RefSeq 115 cache root, without
changing the pipeline configuration, use:

```bash
bash bin/pilot_vep_refseq_compare.sh --vep-root /absolute/path/to/vep-cache-root
```

The root must contain `homo_sapiens_refseq/115_GRCh38`.

Docker and Python 3 must be available, the image must contain VEP, and
`config/local.env` must point to a complete compatible genome and cache.
If the test fails, inspect the printed directory's `STATUS.txt` and
`vep.err`. The online service currently has a different release from the
offline 115 cache. The comparison reports both exact transcript IDs and
IDs without version suffixes; ignoring versions does not establish that
the transcript sequences are equivalent. Other VEP fields, indels,
annotation coverage and clinical performance are not compared. A single
example cannot justify deleting the cache or enabling patient API calls.

Sources: [VEP identifier API](https://rest.ensembl.org/documentation/info/vep_id_get),
[Ensembl REST version](https://rest.ensembl.org/documentation/info/rest),
[VEP cache documentation](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html).
