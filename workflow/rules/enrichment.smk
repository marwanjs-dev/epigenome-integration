# Functional enrichment of the coordinated regulatory genes.

TISSUES = [config["contrast"]["treatment"], config["contrast"]["reference"]]
REGION_TYPES = ["promoter", "distal"]


rule prepare_gene_sets:
    """Foreground gene lists plus the region-matched backgrounds they need."""
    input:
        foreground=PEAKS / "regulatory_peaks_annotated.tsv",
        background=PEAKS / "background_peaks_annotated.tsv",
    output:
        summary=ENRICHMENT / "enrichment_sets_summary.tsv",
        backgrounds=expand(
            ENRICHMENT / "background_{region}_genes.tsv", region=REGION_TYPES
        ),
        foregrounds=expand(
            ENRICHMENT / "{tissue}_{region}_genes.tsv",
            tissue=TISSUES,
            region=REGION_TYPES,
        ),
    params:
        outdir=ENRICHMENT,
    log:
        "logs/prepare_gene_sets.log",
    shell:
        "epi prepare-gene-sets"
        " --foreground {input.foreground}"
        " --background {input.background}"
        " --output-directory {params.outdir}"
        " > {log} 2>&1"


rule run_enrichment:
    """Query the g:Profiler API. Needs network access, so it is allowed retries."""
    input:
        rules.prepare_gene_sets.output,
    output:
        summary=GPROFILER / "functional_enrichment_summary.tsv",
        results=expand(
            GPROFILER / "{tissue}_{region}_enrichment.tsv",
            tissue=TISSUES,
            region=REGION_TYPES,
        ),
    params:
        indir=ENRICHMENT,
        outdir=GPROFILER,
    retries: 2
    log:
        "logs/run_enrichment.log",
    shell:
        "epi run-enrichment"
        " --gene-set-directory {params.indir}"
        " --output-directory {params.outdir}"
        " > {log} 2>&1"


rule plot_enrichment:
    input:
        rules.run_enrichment.output.results,
    output:
        PLOTS / "top_enrichment_terms.tsv",
    params:
        indir=GPROFILER,
        outdir=PLOTS,
    log:
        "logs/plot_enrichment.log",
    shell:
        "epi plot-enrichment"
        " --input-directory {params.indir}"
        " --output-directory {params.outdir}"
        " > {log} 2>&1"
