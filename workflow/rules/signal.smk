# Signal profiles over the integrated regulatory regions.
#
# This stage depends on `integration` and nothing else. It answers a different
# question from enrichment -- "does the continuous coverage behave the way the
# DESeq2 classification says it does?" -- so the two run side by side.
#
# Three matrices, because the regions are not all alike:
#
#   coordinated  every coordinated peak, anchored on the ATAC peak
#   promoter     promoter peaks only, anchored on the TSS
#   distal       distal peaks only, anchored on the ATAC peak
#
# Kidney-coordinated peaks are ~67% promoter and liver-coordinated ~25%, so a
# single mixed plot would average two different architectures together.


rule prepare_signal_regions:
    """One region group as a deepTools BED. `{tissue}_{set}`, e.g. kidney_distal."""
    input:
        PEAKS / "regulatory_peaks_annotated.tsv",
    output:
        SIGNAL_REGIONS / "{tissue}_{signal_set}.bed",
    params:
        # `coordinated` takes both region types; the others filter to one.
        region_type=lambda w: (
            ""
            if SIGNAL_SETS[w.signal_set]["region_type"] is None
            else f" --region-type {SIGNAL_SETS[w.signal_set]['region_type']}"
        ),
        anchor=lambda w: SIGNAL_SETS[w.signal_set]["anchor"],
    wildcard_constraints:
        tissue="|".join(TISSUES),
        signal_set="|".join(SIGNAL_SETS),
    log:
        "logs/prepare_signal_regions_{tissue}_{signal_set}.log",
    shell:
        "epi prepare-signal-regions"
        " --peaks {input}"
        " --class {wildcards.tissue}_coordinated"
        "{params.region_type}"
        " --anchor {params.anchor}"
        " --output {output}"
        " > {log} 2>&1"


rule compute_signal_matrix:
    """Sample every track across the same window around each region's anchor.

    Replicates stay separate here and in every plot below. Two kidney
    replicates that agree are evidence; two that disagree are something to see
    rather than average away.
    """
    input:
        regions=lambda w: region_beds(w.signal_set),
        tracks=SIGNAL_TRACKS,
    output:
        matrix=SIGNAL_MATRICES / "{signal_set}_signal.mat.gz",
        values=SIGNAL_MATRICES / "{signal_set}_signal.tab",
    params:
        labels=quoted(SIGNAL_LABELS),
        anchor=lambda w: ANCHOR_POINTS[SIGNAL_SETS[w.signal_set]["anchor"]],
        upstream=config["signal"]["upstream"],
        downstream=config["signal"]["downstream"],
        bin_size=config["signal"]["bin_size"],
    wildcard_constraints:
        signal_set="|".join(SIGNAL_SETS),
    threads: 4
    log:
        "logs/compute_signal_matrix_{signal_set}.log",
    shell:
        "computeMatrix reference-point"
        " --referencePoint {params.anchor}"
        " -R {input.regions}"
        " -S {input.tracks}"
        " --samplesLabel {params.labels}"
        " -b {params.upstream}"
        " -a {params.downstream}"
        " --binSize {params.bin_size}"
        # Zero coverage is real information here, not a gap to drop.
        " --missingDataAsZero"
        " -p {threads}"
        " --outFileNameMatrix {output.values}"
        " -o {output.matrix}"
        " > {log} 2>&1"


rule plot_signal_heatmap:
    """Every region as its own row: is the mean representative, or a few loci?"""
    input:
        SIGNAL_MATRICES / "{signal_set}_signal.mat.gz",
    output:
        SIGNAL_PLOTS / "{signal_set}_heatmap.pdf",
    params:
        regions=lambda w: quoted(region_labels(w.signal_set)),
        anchor=lambda w: ANCHOR_LABELS[SIGNAL_SETS[w.signal_set]["anchor"]],
    wildcard_constraints:
        signal_set="|".join(SIGNAL_SETS),
    log:
        "logs/plot_signal_heatmap_{signal_set}.log",
    shell:
        "plotHeatmap"
        " -m {input}"
        " -o {output}"
        " --refPointLabel '{params.anchor}'"
        " --regionsLabel {params.regions}"
        " --sortRegions descend"
        " --sortUsing mean"
        " --heatmapHeight 12"
        " --plotTitle '{wildcards.signal_set} regions'"
        " > {log} 2>&1"


rule plot_signal_profile:
    """Mean signal per track. `--perGroup` gives one panel per region group,
    which puts the comparison that matters -- do the tissues swap between the
    two panels? -- inside a single figure."""
    input:
        SIGNAL_MATRICES / "{signal_set}_signal.mat.gz",
    output:
        SIGNAL_PLOTS / "{signal_set}_profile.pdf",
    params:
        regions=lambda w: quoted(region_labels(w.signal_set)),
        anchor=lambda w: ANCHOR_LABELS[SIGNAL_SETS[w.signal_set]["anchor"]],
    wildcard_constraints:
        signal_set="|".join(SIGNAL_SETS),
    log:
        "logs/plot_signal_profile_{signal_set}.log",
    shell:
        "plotProfile"
        " -m {input}"
        " -o {output}"
        " --refPointLabel '{params.anchor}'"
        " --regionsLabel {params.regions}"
        " --perGroup"
        " --plotTitle '{wildcards.signal_set} regions'"
        " > {log} 2>&1"


rule summarize_signal:
    """Turn the matrices into numbers, so the section can state a result."""
    input:
        expand(
            SIGNAL_MATRICES / "{signal_set}_signal.mat.gz", signal_set=SIGNAL_SETS
        ),
    output:
        summary=SIGNAL_SUMMARIES / "signal_summary.tsv",
        comparison=SIGNAL_SUMMARIES / "signal_by_tissue.tsv",
    params:
        matrices=lambda w, input: " ".join(f"--matrix {path}" for path in input),
    log:
        "logs/summarize_signal.log",
    shell:
        "epi summarize-signal"
        " {params.matrices}"
        " --output {output.summary}"
        " --comparison {output.comparison}"
        " > {log} 2>&1"


rule select_loci:
    """Representative loci plus an IGV session that opens every relevant track."""
    input:
        peaks=PEAKS / "regulatory_peaks_annotated.tsv",
        atac_peaks=COUNTS / "atacseq/peaks.bed",
        mark_peaks=COUNTS / "chipseq/peaks.bed",
        tracks=[track.path for track in CONFIG.tracks(config["signal"]["igv_groups"])],
    output:
        loci=IGV / "representative_loci.tsv",
        session=IGV / "igv_session.xml",
        batch=IGV / "igv_snapshots.bat",
    params:
        outdir=IGV,
    log:
        "logs/select_loci.log",
    shell:
        "epi select-loci"
        " --peaks {input.peaks}"
        " --annotation {input.atac_peaks}"
        " --annotation {input.mark_peaks}"
        " --output-directory {params.outdir}"
        " > {log} 2>&1"
