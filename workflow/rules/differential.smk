# DESeq2 differential testing, one run per assay.


rule run_deseq2:
    """Test kidney against liver for one assay. Runs in R; see src/R/deseq2."""
    input:
        counts=COUNTS / "{assay}/counts.tsv",
        metadata=SAMPLES / "{assay}.csv",
        script="src/R/deseq2/main.R",
    output:
        all=DIFFERENTIAL / "{assay}/{prefix}_differential_all.tsv",
        significant=DIFFERENTIAL / "{assay}/{prefix}_differential_significant.tsv",
        normalized=DIFFERENTIAL / "{assay}/{prefix}_normalized_counts.tsv",
        summary=DIFFERENTIAL / "{assay}/{prefix}_deseq2_summary.txt",
        ma_plot=DIFFERENTIAL / "{assay}/{prefix}_ma_plot.pdf",
        pca_plot=DIFFERENTIAL / "{assay}/{prefix}_pca.pdf",
        session=DIFFERENTIAL / "{assay}/{prefix}_r_session_info.txt",
    params:
        outdir=lambda wildcards: DIFFERENTIAL / wildcards.assay,
    log:
        "logs/run_deseq2_{assay}_{prefix}.log",
    shell:
        "epi run-deseq2"
        " --assay {wildcards.assay}"
        " --counts {input.counts}"
        " --metadata {input.metadata}"
        " --outdir {params.outdir}"
        " > {log} 2>&1"
