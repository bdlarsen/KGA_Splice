# Cohort outlier analysis and validation plan

This is a future research plan, **not an implemented pipeline feature**.
The integrated FRASER calculation currently provides descriptive splice-site
PSI for region BAMs and matched pools; it does not fit a cohort outlier model.
OUTRIDER is not integrated. Neither approach by itself proves that a variant
caused an RNA effect.

## Cohorts and controls

Preserve individual BAMs and metadata; pooled BAMs are not independent
individuals and cannot train an individual-level outlier model. nt and puro
from one person are distinct conditions, not independent patients. Start with
separate, protocol-matched nt and puro models. A joint paired model requires
specific software support and separate validation; it is not assumed here.

As a literature-based pilot target, plan at least 50 QC-approved,
independent people per homogeneous tissue/protocol model cohort. The FRASER
vignette recommends at least 50 samples; the OUTRIDER publication reports
approximately 50–60 samples for most strong expression outliers in its
particular cohort. These are not universal minimums or clinical acceptance
criteria. A larger planning target, such as 100+ per condition, still requires
measured performance, batch checks and suitable samples. Patients are not
automatically healthy controls; their eligibility can vary by gene, genotype,
phenotype, relatedness, genomic coverage and protocol.

Keep independent holdout patients, preferably later batches, out of model,
threshold and gene-filter selection. Related or repeated samples from one
individual stay in the same split. Determine validation numbers from
pre-specified performance, uncertainty and effect classes, not the size of
the training set. For illustration, 59 independent representative known
positives all detected give an exact one-sided 95% lower confidence bound
of approximately 95% for sensitivity; that does not establish specificity,
representativeness or performance for each effect type.

Historical local cohort sizes and recruitment estimates in the ClinV1 plan
were time-specific and are not current inventories or implementation claims.
Update such numbers locally from approved metadata rather than publishing
patient-specific details.

## Phase 1: inventory and security

Create access-controlled pseudonymous manifests recording individual and
sample identity, nt/puro, tissue, protocol, RNA quality, library strandedness,
read length, depth, batches, aligner and reference. Track repeated samples,
relatedness, RNA/genomic sample matching, genotype, WES/WGS coverage and
transcript versions. Missing genomic coverage is not a confirmed negative.
Record checksums, software, FASTA/GTF/cache versions and provenance; retain
individual BAM/BAI and FASTQ according to local policy. Avoid external
disclosure of patient information without authorization.

## Phase 2: harmonization and QC

Freeze compatible references, annotation, counting and tool versions.
Reprocess historical data consistently; reuse BAMs only with documented
compatibility. Assess mapping, informative depth, rRNA, duplicates,
exon/intron coverage, junctions, strandedness, RNA quality and 5'/3' bias.
Define appropriate local QC thresholds. Inspect PCA, library size and batch
effects separately for nt/puro; latent correction cannot guarantee recovery
from fully confounded treatment or batch.

## Phase 3: model pilot

Select and pin supported Bioconductor versions and their documented workflows.
OUTRIDER uses comparable gene counts and expression filtering; FRASER uses
individual junction/intron counts and coverage filters. Fit and evaluate
models per condition with synthetic and known biological cases. Record
filtered and non-assessable events, not only significant ones. Examine
latent correction, multiple testing, batch effects and manual IGV evidence.

Evaluate detection of exon skips, donor/acceptor changes, pseudoexons,
retention and expression changes separately, including false positives,
transcript selection and NMD inhibition. Methods may miss particular effects.
Keep an unbiased outlier analysis separate from later genomic and phenotype
prioritization; document WES blind spots and avoid circular reasoning or
double-counting evidence.

## Phase 4: independent validation and introduction

Define intended use, acceptance criteria, assay boundaries, sensitivity,
specificity, reproducibility, robustness, non-assessable results and
turnaround in an approved protocol. Validate with independent positive and
negative cases across effect types, expression levels and batches, with
appropriate truth references and orthogonal confirmation where warranted.
Known positives alone cannot establish specificity. Separate observation,
prediction, coverage, alternatives and uncertainty in reporting; an RNA
outlier is not automatically PS3/BS3 evidence.

Version model cohorts, count pipelines, annotations and thresholds. Document
whether new patients influence their own reference and whether prospective
inference is supported by the selected software version. Compare versions
before controlled release. Introduce clinically only after local analytical
and clinical validation, quality-system and regulatory approval; monitor
drift, non-assessable rates and stop/reanalysis criteria.

## References

* [OUTRIDER publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC6288422/)
* [FRASER vignette](https://bioconductor.org/packages/release/bioc/vignettes/FRASER/inst/doc/FRASER.pdf)
* [OUTRIDER vignette](https://bioconductor.posit.co/packages/3.24/bioc/vignettes/OUTRIDER/inst/doc/OUTRIDER.pdf)
* [ClinGen RNA splicing evidence](https://pubmed.ncbi.nlm.nih.gov/37352859/)
* [regtools junction extraction](https://regtools.readthedocs.io/en/stable/commands/junctions-extract/)
