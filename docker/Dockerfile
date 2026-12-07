# KGA Splice Pipeline image. Self-contained: built from a public base image only.
# Build from the repository root:  docker build -f docker/Dockerfile -t kga-splice-pipeline:1.0.0 .
FROM continuumio/miniconda3:latest

LABEL org.kga.splice-pipeline.splicewiz.version="1.12.0"
LABEL org.kga.splice-pipeline.psi.version="1"

RUN conda install -y -n base -c conda-forge mamba && \
    /opt/conda/bin/python -c 'import glob, json, sys; packages = [json.load(open(p, encoding="utf-8")) for p in glob.glob("/opt/conda/conda-meta/*.json")]; target = "conda-anaconda-telemetry"; dependents = [p["name"] for p in packages if any(d.split()[0] == target for d in p.get("depends", []))]; sys.exit("Cannot remove telemetry: missing package or dependencies: " + repr(dependents)) if not any(p["name"] == target for p in packages) or dependents else print("No installed base package depends on", target)' && \
    conda remove -n base --offline --force-remove -y conda-anaconda-telemetry

# Core tools, annotation and splice-prediction environments.
RUN mamba create -y -n KGA_Splice --override-channels -c conda-forge -c bioconda \
        python=3.10 pip r-base r-xml2 samtools sambamba bedtools \
        gatk4 regtools=1.0.0 pysam matplotlib && \
    conda run --no-capture-output -n KGA_Splice python -m pip install sashimi.py && \
    mamba create -y -n vep_env --override-channels -c conda-forge -c bioconda \
        ensembl-vep=115 perl-compress-raw-zlib=2.214 perl-io-compress=2.214 && \
    mamba create -y -n spliceai_env --override-channels -c conda-forge -c bioconda \
        spliceai numpy=1.23 tensorflow=2.11 'setuptools<70' && \
    conda clean -afy

RUN mamba create -y -n kga_fraser --override-channels -c conda-forge -c bioconda \
        "bioconductor-fraser=2.6.1" && \
    mamba create -y -n kga_rmats --override-channels -c conda-forge -c bioconda \
        "rmats=4.4.0" && \
    conda clean -afy

# Exon quantification, gene-model and SpliceWiz environments.
RUN mamba create -y -n kga_exon --override-channels -c conda-forge -c bioconda \
        r-base bioconductor-genomicalignments bioconductor-genomicfeatures \
        bioconductor-genomicranges bioconductor-rtracklayer r-tidyverse \
        bioconductor-dexseq bioconductor-rsamtools && \
    conda run --no-capture-output -n kga_exon Rscript -e \
        'stopifnot(all(vapply(c("DEXSeq","GenomicAlignments","rtracklayer","Rsamtools"), requireNamespace, logical(1), quietly=TRUE)))' && \
    mamba create -y -n kga_gene_model --override-channels -c conda-forge -c bioconda \
        'stringtie>=3' gffcompare gffread samtools && \
    mamba create -y -n kga_splicewiz --override-channels -c conda-forge -c bioconda \
        "bioconductor-splicewiz=1.12.0" && \
    conda clean -afy

ENV PATH="/opt/conda/envs/KGA_Splice/bin:/opt/conda/bin:${PATH}" \
    MPLBACKEND=Agg \
    VEP_ASSEMBLY=GRCh38

WORKDIR /opt/kga-splice
COPY scripts/ /opt/kga-splice/scripts/
COPY tests/ /opt/kga-splice/tests/

# Fail the image build if any environment or the bundled workflow is unusable.
RUN find /opt/kga-splice/scripts /opt/kga-splice/tests -type f -name '*.sh' -exec sed -i 's/\r$//' {} + && \
    command -v Rscript && command -v samtools && command -v sambamba && command -v bedtools && \
    command -v gatk && command -v regtools && command -v conda && \
    Rscript -e 'stopifnot(requireNamespace("xml2", quietly=TRUE))' && \
    conda run --no-capture-output -n vep_env vep --help > /dev/null && \
    conda run --no-capture-output -n spliceai_env spliceai -h > /dev/null && \
    conda run --no-capture-output -n KGA_Splice sashimipy --help > /dev/null && \
    conda run --no-capture-output -n kga_splicewiz Rscript -e \
      'stopifnot(as.character(packageVersion("SpliceWiz")) == "1.12.0"); invisible(parse(file="scripts/run_chek2_splicewiz.R")); invisible(parse(file="scripts/build_splicewiz_reference.R"))' && \
    conda run --no-capture-output -n kga_splicewiz Rscript tests/test_splicewiz_integration.R && \
    Rscript tests/test_core.R && \
    Rscript tests/test_report.R && \
    Rscript tests/test_report_preview.R && \
    Rscript tests/test_sai.R && \
    Rscript tests/test_report_pipeline.R && \
    Rscript tests/test_generate_synthetic_demo.R && \
    python tests/test_vep_online_lookup.py && \
    Rscript tests/test_render_psi_pilot.R && \
    conda run --no-capture-output -n kga_fraser Rscript tests/test_fraser_psi_candidate.R && \
    bash tests/test_rmats_psi_candidate.sh && \
    Rscript tests/test_reference_pool.R && \
    Rscript tests/test_reference_expression.R && \
    Rscript tests/test_mane_expression.R && \
    Rscript tests/test_reference_bank.R && \
    Rscript tests/test_migrate_pool_metadata.R && \
    bash tests/test_mock_pipeline.sh && \
    bash tests/test_stranded_coverage.sh && \
    bash tests/test_region_extraction.sh && \
    bash tests/test_reference_workflows.sh

CMD ["bash", "--noprofile", "--norc"]
