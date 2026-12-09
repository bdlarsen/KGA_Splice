# Analysis and report interpretation

This pipeline is a research and validation candidate, not an approved clinical
test. Verify identity, treatment, genotype, reference assembly, read layout,
strandedness and coverage independently. nt and puro from one individual are
different conditions, not independent biological replicates.

## Inputs and workflow

The launcher accepts a single patient sample or an ordered nt,puro pair and
requires both configured matched pools and their full-BAM junction counts.
For a single sample with unknown treatment, the nt pool is an unverified
default, not evidence of treatment. The first paired sample is nt and the
second puro. The launcher does not accept a fallback to an unspecified pool.
The direct R entry point also supports the older `-refs` mode; those BAMs are
not assigned or verified as treatment-matched.

Variants use `CHR-POS-REF-ALT` or a VCF/VCF.GZ with exactly one biallelic,
sequence-resolved record. REF is checked against the FASTA; chromosome
matching does not establish assembly compatibility. HGVS is not accepted.
VCF sample columns and genotype are not used; supply genotype independently.
BAMs are found directly in the supplied directory, by sample ID at the
beginning of the filename, optionally after `G150-`; ambiguous matches fail.
The BAM index, chromosome name and length are checked. `samtools quickcheck`
tests header and EOF, not all internal BAM records. Regions cover the gene
plus 10 kb; extract boundaries may omit competing reads or junctions.

The workflow annotates with VEP and SpliceAI, optionally runs local SAI-10k,
extracts and counts regional reads and junctions, creates coverage and IGV
tracks, and produces the HTML report. `regtools junctions extract` uses
`-s XS -a 8 -m 50 -M 500000`; unknown and opposite strands are not
equivalent to the selected transcript strand. Missing XS tags, short anchors,
limited coverage and region boundaries can omit junctions. Non-observation
is not biological absence.

For direct R invocation see `Rscript scripts/run_analysis.R --help`. It
requires explicit genome and GTF paths plus exactly one of `-vep CACHE` or
`-online-vep RESULT_DIR`. Exactly one of `-p`
(new project under an existing parent) and `-project-dir` (already reserved
empty project, with optional `tmp`) is required. Do not reuse a completed
project directory.

`scripts/batch_preflight.R` checks an output parent, an older reference-BAM
directory, SAI module and sample BAM/index availability from stdin records
`ID|variant|gene|transcript|BAM_DIRECTORY|single` or `...|paired`. Paired mode
looks for `ID-B` and `ID-A`; it does not verify sequence content, sample
identity or the launcher's matched-pool configuration.

## Main output

* `STATUS.txt` records completion and limitations; completion is not proof
  that a variant is interpretable. Failed runs retain `INCOMPLETE` and logs.
* `GENE.vcf`, `GENE.ann.vep.vcf` and `GENE.spliceai.vcf` contain the variant
  and annotation in offline mode; the input genotype is not asserted in the
  VCF. With `--online-vep`, local `GENE.ann.vep.vcf` is not created.
  `tmp/VEP_Online/` instead contains validated `annotations.tsv`, raw
  `response.json` and `provenance.json`.
* `samples.tsv`, `variant_depth.tsv`, `BAM/`, `Coverage/`, `Junctions/`,
  `Logs/`, `IGV/`, and `Report/` record sample mappings, per-REF-base depth,
  indexed region BAMs, coverage, junctions, tool logs and the report.
* `Report/index.html` links the Sashimi PDF and contains junction heatmaps,
  prediction evidence and exploratory PSI when requested. Keep the report
  and linked project files together. Tables are rounded for display; raw
  TSV outputs retain computational precision.
* `SAI10k/`, `ASE/`, `GeneModels/`, `PSI/`, `SpliceWiz/`, and
  `JunctionBank/` are present when their respective analyses run. Work and
  project directories can contain sensitive paths, IDs and data. Short report
  labels are not anonymization. Inspect `tmp/launcher_provenance.txt`,
  report provenance and logs for the actual scripts and environment.

### Depth, ASE and coverage

Variant depth uses `samtools depth` defaults and is not allele-specific.
GATK ASEReadCounter runs only for a supplied heterozygous biallelic SNP at
the target variant; indels and other loci are not tested. Fewer than 10
informative REF+ALT reads is an exploratory low-depth warning, not a
validated threshold. Zero reads and unavailable results are distinct.
Mapping bias, NMD and phasing affect interpretation; there is no automatic
MAE classification or significance test.

Plus/minus bedgraphs use XS tags together with alignment flags; reads with
missing or contradictory tags are excluded and minus values are negative.
These tracks are not necessarily transcript strand in a paired stranded
library. An empty track is not proof of no expression.

### Junctions and exon counts

`Junctions/junction_counts.tsv` uses 0-based half-open intron coordinates
and strand. Exon labels follow the selected transcript's 5-prime to
3-prime direction; nearest labels are not necessarily exact splice sites.
J-IDs link tables, figures and `junction_ids.bed` within a run and can
change across runs. Variant proximity uses the 1-based VCF REF interval,
including any anchor base; 100 bp is a visual prioritization, not a
validated biological threshold.

The exploratory highlighted-candidate list and IGV BED use the same rule,
applied separately to each patient sample: at least 20 patient junction reads,
and zero observed reads in every relevant control column (general and, when
available, treatment-matched controls). Missing control counts do not qualify.
Candidates are selected on **all strands**, not only the selected transcript's
strand, and do not need to be near the variant. The report's main figures and
table show the selected transcript strand; opposite- or unknown-strand
junctions are also listed in the highlighted-candidate table and in a
collapsed detail table. Candidate rows have a red marker in the report, and
candidate features are red in the IGV BED track. J-IDs are assigned within a
run, so compare coordinates and strand as well as IDs. This is an exploratory
display rule, not a classification or validated threshold; inspect local
coverage and reads. Raw counts and per-million-mapped values are not PSI,
normalized expression or statistical tests. Pool full-BAM counts in
`Junctions/pool_full_bam_region.tsv` are separate from the region-BAM counts
in primary figures and can differ at boundaries.

The launcher enables selected-transcript exon fragment counts and plots.
These are whole selected-transcript exons, not a differential exon usage
test. Ambiguous fragments overlapping multiple features are excluded;
overlapping selected exons or insufficient samples/exons produce an error.
Coverage and strand assumptions must be checked.

### Predictions and local evidence

VEP describes annotation, not observed RNA. The ClinVar search opens only
when clicked and sends the position to NCBI; check assembly, REF and ALT
manually, as the link does not establish a ClinVar match.

Standard SpliceAI and transcript-specific SpliceAI inputs to SAI can differ.
DS thresholds 0.2/0.5/0.8 are display guidance, not clinical classification.
`Report/splice_site_evidence.tsv` preserves unfiltered input and observed
junction matches. A site position is VCF position plus DP, 1-based; insertion
coordinates can be ambiguous. A gain-site observation does not prove that the
variant caused it; a loss-site observation does not exclude partial loss.

SAI-10k is a categorical hypothesis, not a separate 0–1 score. The local
Broad module uses transcript-specific SpliceAI deltas, not the full web
service's REF/ALT position scores; protein sequence and stop codons are not
evaluated. SNPs and simple indels are supported; complex substitutions may
be unavailable. Missing predictions do not mean a negative result. Review
status and provenance in `SAI10k/`.

### Gene models and SpliceWiz

StringTie assembles each sample separately with `--rf -N --conservative
-a 10 -j 10 -f 0.01 -p 2`; gffcompare compares with the gene reference.
Raw and candidate tracks are unvalidated. Candidate screening uses class
`j`, matching gene, support for all introns and at least one junction
absent from annotation; minimum support is 20 reads, or 10 near the
variant within 250 bp. Assembly already requires 10 reads. A negative
screen does not exclude alternative models, and short regional reads do not
prove full-length structure or pseudoexons.

SpliceWiz 1.12.0 is limited to CHEK2 `NM_007194.4`, paired nt/puro and matched
pools. `KGA_SPLICEWIZ_REF` from `config/local.env` is selected automatically.
`--splicewiz-reference` overrides that path and `--no-splicewiz` disables the
analysis. It produces a coverage figure and linked `SpliceWiz/index.html`; it
does not perform pseudoexon analysis here. Failures stop the pipeline and
retain incomplete output and logs.

### PSI and reference bank

FRASER splice-site PSI and rMATS event PSI are different measures. The
prediction-guided summary and full report are documented in
[PSI_PILOT_REPORT.md](PSI_PILOT_REPORT.md). Matched pools are read-weighted
and are not individual control distributions; verify whether the patient
contributes to a pool. Individual junction-bank selection and optional
intron-depth limitations are described in [REFERENCEBANK.md](REFERENCEBANK.md).
None of these analyses provides a validated clinical conclusion.
