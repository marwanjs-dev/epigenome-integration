# Paths and lookups shared by every rule.
#
# Output locations live here rather than in config.yaml so that there is one
# place to look for "where does this file go", and config.yaml stays a list of
# scientific choices.

import os
from pathlib import Path

RESULTS = Path("results")

PIPELINES = RESULTS / "pipelines"  # nf-core output, produced outside this workflow
COUNTS = RESULTS / "counts"
DIFFERENTIAL = RESULTS / "differential"
ANNOTATION = RESULTS / "annotation"
INTEGRATION = RESULTS / "integration"
PEAKS = INTEGRATION / "peaks"
GENES = INTEGRATION / "genes"
ENRICHMENT = INTEGRATION / "enrichment"
GPROFILER = ENRICHMENT / "gprofiler"
PLOTS = ENRICHMENT / "plots"
SIGNAL = INTEGRATION / "signal"
SIGNAL_REGIONS = SIGNAL / "regions"
SIGNAL_MATRICES = SIGNAL / "matrices"
SIGNAL_SUMMARIES = SIGNAL / "summaries"
SIGNAL_PLOTS = SIGNAL / "plots"
SIGNAL_TRACKS_DIR = SIGNAL / "tracks"
IGV = INTEGRATION / "igv"

SAMPLES = Path("config/samples")

ASSAYS = config["assays"]

#: assay key -> file-name stem for its differential results (chipseq -> h3k27ac)
PREFIX = {assay: settings["prefix"] for assay, settings in ASSAYS.items()}

#: the reverse lookup, for rules whose wildcard is the prefix
ASSAY_OF = {prefix: assay for assay, prefix in PREFIX.items()}

#: the ATAC side and the histone-mark side of the integration
ATAC_PREFIX = PREFIX["atacseq"]
MARK_PREFIX = PREFIX["chipseq"]


wildcard_constraints:
    assay="|".join(ASSAYS),
    prefix="|".join(PREFIX.values()),
    selection="significant|all_tested",


def feature_counts(wildcards):
    """The nf-core featureCounts matrix for one assay."""

    return PIPELINES / wildcards.assay / ASSAYS[wildcards.assay]["feature_counts"]


def differential_table(wildcards):
    """The DESeq2 table a peak selection is built from."""

    assay = ASSAY_OF[wildcards.prefix]
    kind = "significant" if wildcards.selection == "significant" else "all"

    return DIFFERENTIAL / assay / f"{wildcards.prefix}_differential_{kind}.tsv"


# ---------------------------------------------------------------------------
# Signal profiling
#
# The ordering itself lives in epi.config, where it can be unit tested; these
# are the thin accessors the rules use.
# ---------------------------------------------------------------------------

from epi.config import Config, validate_config

validate_config(config)
CONFIG = Config(config)

#: The regulatory classes plotted as separate region groups.
COORDINATED_CLASSES = CONFIG.contrast.coordinated_classes

#: BigWig paths, ordered so the heatmap reads sensibly top to bottom.
SIGNAL_TRACKS = [track.path for track in CONFIG.tracks()]

#: The matching figure labels, e.g. "Kidney ATAC R1".
SIGNAL_LABELS = [track.label for track in CONFIG.tracks()]

#: The two tissues, in plotting order.
TISSUES = [CONFIG.contrast.treatment, CONFIG.contrast.reference]

#: One computeMatrix run per entry: which peaks, and what to align them on.
SIGNAL_SETS = config["signal"]["sets"]

#: Our anchor names translated for deepTools, and for a figure axis.
ANCHOR_POINTS = {"peak": "center", "tss": "TSS"}
ANCHOR_LABELS = {"peak": "ATAC centre", "tss": "TSS"}

#: H3K27ac beside its matching input, for the control plots.
CONTROL_TRACKS = CONFIG.tracks(["h3k27ac", "input"])
CONTROL_LABELS = [track.label for track in CONTROL_TRACKS]


def quoted(names):
    """Join labels into a single shell-safe argument list."""

    return " ".join(f'"{name}"' for name in names)


def region_beds(signal_set):
    """The two region files a matrix is built from, treatment tissue first."""

    return [SIGNAL_REGIONS / f"{tissue}_{signal_set}.bed" for tissue in TISSUES]


def region_labels(signal_set):
    """Matching region-group labels, e.g. 'Kidney coordinated'."""

    return [f"{tissue}_{signal_set}".replace("_", " ").capitalize() for tissue in TISSUES]
