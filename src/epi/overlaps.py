"""Classifying and collapsing overlapping ATAC-seq and H3K27ac peaks.

``bedtools intersect`` gives one row per overlapping *pair*. Everything
downstream wants one row per ATAC peak, so these functions first label each
pair with the regulatory pattern it shows, then collapse the pairs.
"""

from __future__ import annotations

import pandas as pd

from epi.config import Contrast
from epi.tables import peak_columns, require_columns, require_rows

#: Column prefixes used on the two sides of an overlap table.
ATAC = "atac"
MARK = "h3k27ac"

#: Class given to an ATAC peak whose H3K27ac partners disagree with each other.
MIXED_CLASS = f"mixed_{MARK}"

#: Class given to the all-tested peak universe used as an enrichment background.
BACKGROUND_CLASS = "background"


def classify_overlaps(pairs: pd.DataFrame, contrast: Contrast) -> pd.DataFrame:
    """Add overlap extent, regulatory class and effect-size columns to pairs."""

    require_rows(pairs, "Overlap table")

    pairs = pairs.copy()

    pairs["overlap_start"] = pairs[[f"{ATAC}_start", f"{MARK}_start"]].max(axis=1)
    pairs["overlap_end"] = pairs[[f"{ATAC}_end", f"{MARK}_end"]].min(axis=1)
    pairs["overlap_bp"] = pairs["overlap_end"] - pairs["overlap_start"]

    if (pairs["overlap_bp"] <= 0).any():
        raise ValueError(
            "Some rows do not describe a real genomic overlap. Check that "
            "both bedtools inputs came from `epi peaks attach-coordinates`."
        )

    pairs["regulatory_class"] = [
        contrast.classify(atac_log2fc, mark_log2fc)
        for atac_log2fc, mark_log2fc in zip(
            pairs[f"{ATAC}_log2fc"], pairs[f"{MARK}_log2fc"], strict=True
        )
    ]

    pairs[f"{ATAC}_abs_log2fc"] = pairs[f"{ATAC}_log2fc"].abs()
    pairs[f"{MARK}_abs_log2fc"] = pairs[f"{MARK}_log2fc"].abs()
    pairs["combined_effect"] = (
        pairs[f"{ATAC}_abs_log2fc"] + pairs[f"{MARK}_abs_log2fc"]
    )

    return pairs[
        [
            *peak_columns(ATAC),
            *peak_columns(MARK),
            "overlap_start",
            "overlap_end",
            "overlap_bp",
            "regulatory_class",
            f"{ATAC}_abs_log2fc",
            f"{MARK}_abs_log2fc",
            "combined_effect",
        ]
    ]


def overlap_summary(
    classified: pd.DataFrame,
    contrast: Contrast,
) -> pd.DataFrame:
    """Build the metric/value summary table for a classified overlap set."""

    counts = classified["regulatory_class"].value_counts().to_dict()

    coordinated = contrast.coordinated_classes
    discordant = [
        f"discordant_atac_{contrast.treatment}",
        f"discordant_atac_{contrast.reference}",
    ]

    metrics: list[tuple[str, int]] = [
        ("total_overlap_pairs", len(classified)),
        (f"unique_{ATAC}_peaks", classified[f"{ATAC}_peak_id"].nunique()),
        (f"unique_{MARK}_peaks", classified[f"{MARK}_peak_id"].nunique()),
        *((name, counts.get(name, 0)) for name in coordinated),
        ("coordinated_total", sum(counts.get(name, 0) for name in coordinated)),
        *((name, counts.get(name, 0)) for name in discordant),
        ("discordant_total", sum(counts.get(name, 0) for name in discordant)),
        ("zero_effect", counts.get("zero_effect", 0)),
    ]

    return pd.DataFrame(metrics, columns=["metric", "value"])


def collapse_to_peaks(
    classified: pd.DataFrame,
    contrast: Contrast,
) -> pd.DataFrame:
    """Reduce classified pairs to one row per ATAC peak.

    An ATAC peak keeps its class only when every H3K27ac peak it overlaps tells
    the same story; otherwise it becomes ``mixed_h3k27ac``.
    """

    require_columns(
        classified,
        [
            f"{ATAC}_chromosome",
            f"{ATAC}_start",
            f"{ATAC}_end",
            f"{ATAC}_peak_id",
            f"{ATAC}_log2fc",
            f"{ATAC}_padj",
            f"{MARK}_peak_id",
            f"{MARK}_log2fc",
            "overlap_bp",
            "regulatory_class",
        ],
        "Classified overlap table",
    )
    require_rows(classified, "Classified overlap table")

    working = classified.assign(
        _absolute=classified[f"{MARK}_log2fc"].abs()
    )

    peaks = (
        working.groupby(f"{ATAC}_peak_id", sort=False)
        .agg(
            chromosome=(f"{ATAC}_chromosome", "first"),
            start=(f"{ATAC}_start", "first"),
            end=(f"{ATAC}_end", "first"),
            atac_log2fc=(f"{ATAC}_log2fc", "first"),
            atac_padj=(f"{ATAC}_padj", "first"),
            h3k27ac_peak_count=(f"{MARK}_peak_id", "nunique"),
            mean_h3k27ac_log2fc=(f"{MARK}_log2fc", "mean"),
            max_h3k27ac_abs_log2fc=("_absolute", "max"),
            max_overlap_bp=("overlap_bp", "max"),
            _distinct=("regulatory_class", "nunique"),
            _class=("regulatory_class", "first"),
        )
        .reset_index()
    )

    unambiguous = set(contrast.coordinated_classes) | {
        f"discordant_atac_{contrast.treatment}",
        f"discordant_atac_{contrast.reference}",
    }

    peaks["regulatory_class"] = peaks["_class"].where(
        peaks["_distinct"].eq(1) & peaks["_class"].isin(unambiguous),
        MIXED_CLASS,
    )

    return (
        peaks[
            [
                "chromosome",
                "start",
                "end",
                f"{ATAC}_peak_id",
                "atac_log2fc",
                "atac_padj",
                "regulatory_class",
                "h3k27ac_peak_count",
                "mean_h3k27ac_log2fc",
                "max_h3k27ac_abs_log2fc",
                "max_overlap_bp",
            ]
        ]
        .sort_values(
            ["regulatory_class", "max_h3k27ac_abs_log2fc"],
            ascending=[True, False],
        )
        .reset_index(drop=True)
    )


def collapse_to_background(pairs: pd.DataFrame) -> pd.DataFrame:
    """Reduce *unclassified* all-tested pairs to the enrichment background.

    The result carries the same coordinate and class columns as
    :func:`collapse_to_peaks`, so the annotation step can process either
    without knowing which it was handed.
    """

    require_rows(pairs, "All-tested overlap table")

    counts = (
        pairs.groupby(f"{ATAC}_peak_id", sort=False)[f"{MARK}_peak_id"]
        .nunique()
        .rename("h3k27ac_peak_count")
    )

    background = (
        pairs[peak_columns(ATAC)]
        .drop_duplicates(subset=f"{ATAC}_peak_id")
        .merge(counts, on=f"{ATAC}_peak_id", how="left", validate="one_to_one")
        .rename(
            columns={
                f"{ATAC}_chromosome": "chromosome",
                f"{ATAC}_start": "start",
                f"{ATAC}_end": "end",
            }
        )
    )

    background["regulatory_class"] = BACKGROUND_CLASS
    background["mean_h3k27ac_log2fc"] = 0.0

    return background
