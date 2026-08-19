# Where accessibility meets the histone mark: overlap, classify, annotate.


rule attach_coordinates:
    """Put genomic coordinates back onto a DESeq2 table so bedtools can use it."""
    input:
        results=differential_table,
        peaks=lambda wildcards: COUNTS / ASSAY_OF[wildcards.prefix] / "peaks.bed",
    output:
        PEAKS / "{prefix}_{selection}.tsv",
    log:
        "logs/attach_coordinates_{prefix}_{selection}.log",
    shell:
        "epi attach-coordinates"
        " --results {input.results}"
        " --peaks {input.peaks}"
        " --output {output}"
        " > {log} 2>&1"


rule intersect_peaks:
    """Pair every ATAC peak with the H3K27ac peaks it physically overlaps."""
    input:
        atac=PEAKS / f"{ATAC_PREFIX}_{{selection}}.tsv",
        mark=PEAKS / f"{MARK_PREFIX}_{{selection}}.tsv",
    output:
        PEAKS / "overlaps_{selection}.tsv",
    log:
        "logs/intersect_peaks_{selection}.log",
    shell:
        # `tail -n +2` drops the header; bedtools expects none.
        "bedtools intersect"
        " -a <(tail -n +2 {input.atac})"
        " -b <(tail -n +2 {input.mark})"
        " -wa -wb > {output} 2> {log}"


rule classify_overlaps:
    """Label each overlapping pair as coordinated, discordant or neither."""
    input:
        PEAKS / "overlaps_significant.tsv",
    output:
        classified=PEAKS / "overlaps_classified.tsv",
        summary=PEAKS / "overlaps_summary.tsv",
    log:
        "logs/classify_overlaps.log",
    shell:
        "epi classify-overlaps"
        " --overlaps {input}"
        " --output {output.classified}"
        " --summary {output.summary}"
        " > {log} 2>&1"


rule collapse_peaks:
    """One row per ATAC peak, so downstream counts are counts of peaks."""
    input:
        PEAKS / "overlaps_classified.tsv",
    output:
        PEAKS / "regulatory_peaks.tsv",
    log:
        "logs/collapse_peaks.log",
    shell:
        "epi collapse-peaks --classified {input} --output {output} > {log} 2>&1"


rule collapse_background:
    """The universe of testable peaks, used later as the enrichment background."""
    input:
        PEAKS / "overlaps_all_tested.tsv",
    output:
        PEAKS / "background_peaks.tsv",
    log:
        "logs/collapse_background.log",
    shell:
        "epi collapse-background --overlaps {input} --output {output} > {log} 2>&1"


rule prepare_tss:
    """Transcript start sites from the reference GTF."""
    input:
        gtf=lambda wildcards: os.path.expanduser(config["reference"]["gtf"]),
    output:
        tsv=ANNOTATION / "tss.tsv",
        bed=ANNOTATION / "tss.bed",
    log:
        "logs/prepare_tss.log",
    shell:
        "epi prepare-tss"
        " --gtf {input.gtf}"
        " --output-tsv {output.tsv}"
        " --output-bed {output.bed}"
        " > {log} 2>&1"


rule annotate_peaks:
    """Nearest gene and a promoter/distal call for every peak."""
    input:
        peaks=PEAKS / "{set}_peaks.tsv",
        tss=ANNOTATION / "tss.tsv",
    output:
        PEAKS / "{set}_peaks_annotated.tsv",
    wildcard_constraints:
        set="regulatory|background",
    log:
        "logs/annotate_peaks_{set}.log",
    shell:
        "epi annotate-peaks"
        " --peaks {input.peaks}"
        " --tss {input.tss}"
        " --output {output}"
        " > {log} 2>&1"


rule summarize_regions:
    input:
        PEAKS / "regulatory_peaks_annotated.tsv",
    output:
        INTEGRATION / "region_summary.tsv",
    log:
        "logs/summarize_regions.log",
    shell:
        "epi summarize-regions --input {input} --output {output} > {log} 2>&1"


rule test_region_association:
    """Do kidney- and liver-coordinated peaks sit in different genomic contexts?"""
    input:
        PEAKS / "regulatory_peaks_annotated.tsv",
    output:
        summary=INTEGRATION / "region_association.tsv",
        plot=INTEGRATION / "region_distribution.pdf",
    log:
        "logs/test_region_association.log",
    shell:
        "epi test-region-association"
        " --input {input}"
        " --output-summary {output.summary}"
        " --output-plot {output.plot}"
        " > {log} 2>&1"


rule summarize_genes:
    input:
        PEAKS / "regulatory_peaks_annotated.tsv",
    output:
        GENES / "coordinated_regulatory_genes.tsv",
        expand(
            GENES / "{tissue}_promoter_genes.tsv",
            tissue=[config["contrast"]["treatment"], config["contrast"]["reference"]],
        ),
        expand(
            GENES / "{tissue}_distal_nearest_genes.tsv",
            tissue=[config["contrast"]["treatment"], config["contrast"]["reference"]],
        ),
    params:
        outdir=GENES,
    log:
        "logs/summarize_genes.log",
    shell:
        "epi summarize-genes"
        " --input {input}"
        " --output-directory {params.outdir}"
        " > {log} 2>&1"
