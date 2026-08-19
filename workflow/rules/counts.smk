# featureCounts matrices -> clean count tables and peak coordinates.


rule prepare_counts:
    """Split an nf-core featureCounts matrix into counts and a peak BED file."""
    input:
        feature_counts=feature_counts,
        metadata=SAMPLES / "{assay}.csv",
    output:
        counts=COUNTS / "{assay}/counts.tsv",
        peaks=COUNTS / "{assay}/peaks.bed",
    log:
        "logs/prepare_counts_{assay}.log",
    shell:
        "epi prepare-counts"
        " --feature-counts {input.feature_counts}"
        " --metadata {input.metadata}"
        " --counts {output.counts}"
        " --peaks {output.peaks}"
        " > {log} 2>&1"
