# Is the H3K27ac signal real enrichment, or just where the reads pile up?
#
# A tall H3K27ac domain sitting on an equally tall input signal is not evidence
# of anything. This stage puts the two side by side and then builds explicit
# log2(ChIP / input) tracks, so the tissue split can be re-checked against
# enrichment rather than raw coverage.
#
# Kept out of the default `signal` target: it is a check you run once, and
# bigwigCompare over four pairs is not free. Run it with:
#
#   snakemake --cores 4 signal_control


rule compare_to_input:
    """log2 enrichment of H3K27ac over its own tissue's input, per replicate."""
    input:
        chip=lambda w: config["signal"]["h3k27ac"][w.sample],
        control=lambda w: config["signal"]["input"][w.sample],
    output:
        SIGNAL_TRACKS_DIR / "h3k27ac_over_input_{sample}.bw",
    params:
        bin_size=config["signal"]["bin_size"],
    wildcard_constraints:
        sample="|".join(config["signal"]["samples"]),
    threads: 4
    log:
        "logs/compare_to_input_{sample}.log",
    shell:
        "bigwigCompare"
        " -b1 {input.chip}"
        " -b2 {input.control}"
        " --operation log2"
        # Without a pseudocount, a zero-coverage input makes the ratio explode.
        " --pseudocount 1"
        " --binSize {params.bin_size}"
        " -p {threads}"
        " -o {output}"
        " > {log} 2>&1"


rule compute_control_matrix:
    """H3K27ac next to its input over the same coordinated regions."""
    input:
        regions=region_beds("coordinated"),
        tracks=[track.path for track in CONTROL_TRACKS],
    output:
        matrix=SIGNAL_MATRICES / "input_control.mat.gz",
    params:
        labels=quoted(CONTROL_LABELS),
        upstream=config["signal"]["upstream"],
        downstream=config["signal"]["downstream"],
        bin_size=config["signal"]["bin_size"],
    threads: 4
    log:
        "logs/compute_control_matrix.log",
    shell:
        "computeMatrix reference-point"
        " --referencePoint center"
        " -R {input.regions}"
        " -S {input.tracks}"
        " --samplesLabel {params.labels}"
        " -b {params.upstream} -a {params.downstream}"
        " --binSize {params.bin_size}"
        " --missingDataAsZero"
        " -p {threads}"
        " -o {output.matrix}"
        " > {log} 2>&1"


rule compute_ratio_matrix:
    """The same regions, but measured as enrichment over input."""
    input:
        regions=region_beds("coordinated"),
        tracks=expand(
            SIGNAL_TRACKS_DIR / "h3k27ac_over_input_{sample}.bw",
            sample=config["signal"]["samples"],
        ),
    output:
        matrix=SIGNAL_MATRICES / "h3k27ac_over_input.mat.gz",
    params:
        labels=quoted(
            f"{track.tissue.capitalize()} H3K27ac/input R{track.replicate}"
            for track in CONFIG.tracks(["h3k27ac"])
        ),
        upstream=config["signal"]["upstream"],
        downstream=config["signal"]["downstream"],
        bin_size=config["signal"]["bin_size"],
    threads: 4
    log:
        "logs/compute_ratio_matrix.log",
    shell:
        "computeMatrix reference-point"
        " --referencePoint center"
        " -R {input.regions}"
        " -S {input.tracks}"
        " --samplesLabel {params.labels}"
        " -b {params.upstream} -a {params.downstream}"
        " --binSize {params.bin_size}"
        " --missingDataAsZero"
        " -p {threads}"
        " -o {output.matrix}"
        " > {log} 2>&1"


rule plot_control_heatmap:
    input:
        SIGNAL_MATRICES / "input_control.mat.gz",
    output:
        SIGNAL_PLOTS / "input_control_heatmap.pdf",
    params:
        regions=quoted(region_labels("coordinated")),
    log:
        "logs/plot_control_heatmap.log",
    shell:
        "plotHeatmap -m {input} -o {output}"
        " --refPointLabel 'ATAC centre'"
        " --regionsLabel {params.regions}"
        " --sortRegions descend --sortUsing mean --heatmapHeight 12"
        " --plotTitle 'H3K27ac against matching input'"
        " > {log} 2>&1"


rule plot_control_profile:
    input:
        SIGNAL_MATRICES / "{control_set}.mat.gz",
    output:
        SIGNAL_PLOTS / "{control_set}_profile.pdf",
    params:
        regions=quoted(region_labels("coordinated")),
    wildcard_constraints:
        control_set="input_control|h3k27ac_over_input",
    log:
        "logs/plot_control_profile_{control_set}.log",
    shell:
        "plotProfile -m {input} -o {output}"
        " --refPointLabel 'ATAC centre'"
        " --regionsLabel {params.regions}"
        " --perGroup"
        " --plotTitle '{wildcards.control_set}'"
        " > {log} 2>&1"
