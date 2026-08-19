"""Promoter/distal breakdowns of the annotated regulatory peaks."""

from __future__ import annotations

import pandas as pd

from epi.config import Contrast
from epi.tables import TableError, require_columns, require_rows

REGION_TYPES = ["promoter", "distal"]


def summarize_regions(annotated: pd.DataFrame) -> pd.DataFrame:
    """Count peaks and nearest genes for each regulatory class and region type."""

    require_columns(
        annotated,
        ["regulatory_class", "region_type", "nearest_gene_id"],
        "Annotated peaks file",
    )
    require_rows(annotated, "Annotated peaks file")

    grouped = annotated.groupby(
        ["regulatory_class", "region_type"], observed=True
    )

    summary = grouped.agg(
        peak_count=("nearest_gene_id", "size"),
        unique_nearest_genes=("nearest_gene_id", "nunique"),
    ).reset_index()

    within_class = summary.groupby("regulatory_class")["peak_count"].transform("sum")
    within_region = summary.groupby("region_type")["peak_count"].transform("sum")

    summary["percent_within_class"] = summary["peak_count"] / within_class * 100
    summary["percent_within_region_type"] = (
        summary["peak_count"] / within_region * 100
    )

    return (
        summary[
            [
                "regulatory_class",
                "region_type",
                "peak_count",
                "percent_within_class",
                "percent_within_region_type",
                "unique_nearest_genes",
            ]
        ]
        .sort_values(["regulatory_class", "region_type"])
        .reset_index(drop=True)
    )


def region_type_association(
    annotated: pd.DataFrame,
    contrast: Contrast,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Test whether the two coordinated directions differ in genomic context.

    Returns ``(summary, contingency)``. The summary holds the 2x2 counts plus
    the sample odds ratio and a two-sided Fisher exact p-value; the contingency
    table is kept separately for plotting and printing.
    """

    # Imported here so the rest of the package works without SciPy installed.
    from scipy.stats import fisher_exact

    require_columns(
        annotated, ["regulatory_class", "region_type"], "Annotated peaks file"
    )

    classes = contrast.coordinated_classes

    coordinated = annotated[
        annotated["regulatory_class"].isin(classes)
        & annotated["region_type"].isin(REGION_TYPES)
    ]

    if coordinated.empty:
        raise TableError("No coordinated regulatory peaks were found.")

    contingency = pd.crosstab(
        coordinated["regulatory_class"], coordinated["region_type"]
    ).reindex(index=classes, columns=REGION_TYPES, fill_value=0)

    treatment, reference = contrast.treatment, contrast.reference
    counts = {
        f"{treatment}_promoter": contingency.loc[classes[0], "promoter"],
        f"{treatment}_distal": contingency.loc[classes[0], "distal"],
        f"{reference}_promoter": contingency.loc[classes[1], "promoter"],
        f"{reference}_distal": contingency.loc[classes[1], "distal"],
    }

    odds_ratio, p_value = fisher_exact(
        [
            [counts[f"{treatment}_promoter"], counts[f"{treatment}_distal"]],
            [counts[f"{reference}_promoter"], counts[f"{reference}_distal"]],
        ]
    )

    summary = pd.DataFrame(
        {
            "metric": [*counts, "odds_ratio", "fisher_exact_pvalue"],
            "value": [*counts.values(), odds_ratio, p_value],
        }
    )

    return summary, contingency


def region_percentages(contingency: pd.DataFrame) -> pd.DataFrame:
    """Convert a contingency table to row-wise percentages, for plotting."""

    return contingency.div(contingency.sum(axis=1), axis=0) * 100
