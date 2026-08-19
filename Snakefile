# ---------------------------------------------------------------------------
# ATAC-seq x H3K27ac epigenome integration
#
#   snakemake --cores 4               run everything that is out of date
#   snakemake --cores 4 -n            show what would run, and why
#   snakemake --cores 4 integration   stop after the integrated peak tables
#   snakemake --dag | dot -Tpdf > dag.pdf
#
# The nf-core read-processing pipelines are not part of this workflow; they are
# long-running and run once. See docs/USAGE.md for those two commands.
# ---------------------------------------------------------------------------

from snakemake.shell import shell

# Process substitution is used when calling bedtools.
shell.executable("/bin/bash")


configfile: "config/config.yaml"


include: "workflow/rules/common.smk"


# Stage targets, in pipeline order. Ask for any of them by name.
TARGETS = {
    "counts": expand(COUNTS / "{assay}/counts.tsv", assay=ASSAYS),
    "differential": [
        DIFFERENTIAL / f"{assay}/{PREFIX[assay]}_differential_significant.tsv"
        for assay in ASSAYS
    ],
    "integration": [
        PEAKS / "regulatory_peaks_annotated.tsv",
        PEAKS / "background_peaks_annotated.tsv",
        INTEGRATION / "region_summary.tsv",
        INTEGRATION / "region_association.tsv",
        GENES / "coordinated_regulatory_genes.tsv",
    ],
    # Enrichment and signal both depend on integration and on nothing else.
    # They answer different questions, so neither waits for the other.
    "enrichment": [
        ENRICHMENT / "enrichment_sets_summary.tsv",
        GPROFILER / "functional_enrichment_summary.tsv",
        PLOTS / "top_enrichment_terms.tsv",
    ],
    "signal": [
        *expand(SIGNAL_PLOTS / "{signal_set}_heatmap.pdf", signal_set=SIGNAL_SETS),
        *expand(SIGNAL_PLOTS / "{signal_set}_profile.pdf", signal_set=SIGNAL_SETS),
        SIGNAL_SUMMARIES / "signal_summary.tsv",
        SIGNAL_SUMMARIES / "signal_by_tissue.tsv",
        IGV / "igv_session.xml",
    ],
    # The H3K27ac-versus-input check. Deliberately not part of `signal`: it is
    # run once to confirm the enrichment is real, not on every rebuild.
    "signal_control": [
        SIGNAL_PLOTS / "input_control_heatmap.pdf",
        SIGNAL_PLOTS / "input_control_profile.pdf",
        SIGNAL_PLOTS / "h3k27ac_over_input_profile.pdf",
    ],
}


rule all:
    input:
        TARGETS["integration"] + TARGETS["enrichment"] + TARGETS["signal"],


rule counts:
    input:
        TARGETS["counts"],


rule differential:
    input:
        TARGETS["differential"],


rule integration:
    input:
        TARGETS["integration"],


rule enrichment:
    input:
        TARGETS["enrichment"],


rule signal:
    input:
        TARGETS["signal"],


rule signal_control:
    input:
        TARGETS["signal_control"],


rule preflight:
    """Check downstream tools and the reference GTF before starting analysis."""
    shell:
        "epi preflight --scope downstream"


include: "workflow/rules/counts.smk"
include: "workflow/rules/differential.smk"
include: "workflow/rules/integration.smk"
include: "workflow/rules/enrichment.smk"
include: "workflow/rules/signal.smk"
include: "workflow/rules/signal_control.smk"
include: "workflow/rules/histone_marks.smk"
