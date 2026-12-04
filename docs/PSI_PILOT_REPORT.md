# Exploratory PSI pilot report

The report renderer consumes completed FRASER and rMATS outputs;
it does not run either tool or modify their inputs. Use a new output directory:

```bash
Rscript scripts/render_psi_pilot.R \
  /path/to/pilot/fraser \
  /path/to/pilot/rmats \
  /path/to/project/CHEK2.vcf \
  /path/to/project/CHEK2.reference.gtf \
  NM_007194.4 \
  /path/to/new/psi-report \
  /path/to/project/Report/splice_site_evidence.tsv
```

Open `index.html` in the output directory. It links to the SVG figures; keep the
directory together when linking it from another report. The TSV files contain
the filtered tables. Each row represents patient nt versus pool nt or patient
puro versus pool puro. Both samples need at least 20 supporting counts and an
absolute PSI difference of at least 0.20. FRASER support is its denominator;
rMATS support is inclusion plus skipping junction counts, and its PSI is
recomputed from unrounded counts and effective lengths. Missing PSI is excluded.
Events must match the single gene chromosome and strand in the GTF; this does
not prove FRASER junctions belong to that gene. Figures show up to 20 passing
comparisons ranked by absolute PSI difference; tables include all passing
comparisons. The rMATS table uses junction-only (JC) counts; unfiltered native
results, including JCEC, remain in the pilot directory.

The final evidence TSV argument is optional. When supplied, eligible
SpliceAI and transcript-specific SAI-10k input sites are matched to
strand-specific event boundaries within 100 bp. Sites annotated in the
selected transcript require DS >= 0.50; unannotated sites require DS >= 0.30
and are candidates, not proven cryptic sites. These prediction sources are
related, not independent. Proximity does not establish event identity,
gain/loss direction, causality or statistical significance. Other filtered
events remain in a collapsible section. If no informative sites are
available, the report states this explicitly and retains all filtered events.

The transcript argument must exactly match a transcript ID in the provided
GTF. A reference gene overview and event-specific SVGs show its exons and the
VCF reference span, with exon numbering in transcript 5-prime to 3-prime
order. In the filtered tables, `model_id` identifies the plot and
`reference_exon_mapping` states exact, overlap-only, or unmatched associations.
FRASER junction endpoints are matched to immediately adjacent selected
transcript exons. rMATS exon intervals are compared to those exons; the
schematic alternatives are derived from event coordinates and are not
validated full-length isoforms. Other transcripts may explain unmatched
intervals. On minus-strand genes, genomic coordinates still increase to the
right; transcript exon numbering proceeds in the opposite direction.

The variant is read from the single-record VCF, using the full 1-based reference
allele span including any VCF anchor. Distances are measured to the nearest
reported junction or exon boundary, with 100 bp marked as near. FRASER's
“within junction span” includes the interval between the junction endpoints;
it does not indicate a direct splice-site overlap. For rMATS, overlapping a
reported interval may mean an alternative or flanking exon, or the RI span.
These coordinates do not establish causality. Confirm reference assembly and
variant normalization; chromosome matching alone cannot verify the assembly.

The chosen thresholds are exploratory, not a validated confidence category
or a substitute for biological replicates and statistical testing. FRASER's
[documented filtering](https://rdrr.io/bioc/FRASER/man/filtering.html) uses
different criteria, including a default minimum of 20 reads in one sample;
our requirement on denominators in both samples is not that default filter.
The [rMATS method](https://pmc.ncbi.nlm.nih.gov/articles/PMC4280593/) models
replicates and statistical uncertainty, neither of which this pilot provides.

The launcher enables both methods by default for a patient nt/puro pair with
matched pools and links the Danish report after predictions in the main report. Use
`--no-psi` to disable it. Direct `scripts/run_analysis.R` invocation enables it explicitly
with `-psi yes`. Single-sample or unmatched-pool runs skip PSI with an
explicit report status. A tool failure leaves both the project and PSI status
incomplete; no successful PSI link is published.

The main report has a linked contents list and an exploratory PSI summary.
It counts comparisons with support of at least 20 in both samples, comparisons
also passing the absolute delta threshold, and unique filtered features.
It reports the rMATS USED, CLIPPED and total alignment counts when available;
missing or malformed counts are explicitly identified rather than treated as
zero. The plot and accompanying table show up to three comparisons from both
methods. The window contains up to two selected-transcript exons on each
genomic side of the VCF reference interval plus any overlapping exons.
An eligible prediction must match a strand-specific event boundary inside
that window within 100 bp. Comparisons are ranked by the highest matched
DS, then absolute delta PSI, with deterministic ties. The table identifies
the prediction source, site class, position, matched boundary and exon mapping.
The ratio is patient PSI divided by matched pool PSI, and is `NA` if pool PSI
is zero; it is unstable at small pool values and is not used for ranking.
Each numbered marker on the gene track identifies the matched boundary for
the corresponding table row, not all boundaries of the event. The complete PSI
report retains the other comparisons and event models.

Build the integrated image from the pipeline root:

```bash
docker build -f docker/Dockerfile -t kga-splice-pipeline:1.0.0 .
```

The build executes synthetic rMATS, FRASER package-data, and report tests. These
are not a replacement for a complete patient pipeline test. The pilot expects
the four sample names and ordering produced by the pipeline manifest, completion
status files, and all five rMATS event files. It does not accept the separate
clipping sensitivity run without those files.

The pilot assumes paired-end, fr-firststrand and read length 151 with
`--variable-read-length`; rMATS excludes clipped alignments. These are
provisional assumptions and must be checked for every input, including pools.
Read-outcome counts and full logs must be inspected. Large clipping exclusions
can substantially alter results; more included reads alone would not prove
validity. The output is exploratory and not clinically validated. Region BAMs
can omit competing junctions, pools are not individual reference samples and
may include the patient, and FRASER and rMATS PSI values are different
measures. No statistical model is fitted.
