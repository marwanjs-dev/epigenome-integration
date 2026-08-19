"""Gene-level views of the annotated regulatory peaks."""

from __future__ import annotations

import pandas as pd

from epi.config import Contrast
from epi.tables import TableError, require_columns

#: Grouping that defines one row of the gene-level summary.
GROUP_KEYS = ["regulatory_class", "region_type", "nearest_gene_id"]

#: Output columns, in order.
SUMMARY_COLUMNS = [
    *GROUP_KEYS,
    "gene_name",
    "peak_count",
    "minimum_distance_to_tss_bp",
    "mean_atac_log2fc",
    "max_atac_abs_log2fc",
    "mean_h3k27ac_log2fc",
    "max_h3k27ac_abs_log2fc",
    "max_combined_effect",
    "representative_peak_id",
]


def summarize_genes(annotated: pd.DataFrame, contrast: Contrast) -> pd.DataFrame:
    """Collapse coordinated peaks to one row per class, region type and gene.

    Each gene's representative peak is the one with the largest combined
    effect, meaning ``|ATAC log2FC| + |mean H3K27ac log2FC|``.
    """

    require_columns(
        annotated,
        [
            "atac_peak_id",
            "atac_log2fc",
            "mean_h3k27ac_log2fc",
            "regulatory_class",
            "region_type",
            "nearest_gene_id",
            "nearest_gene_name",
            "distance_to_tss_bp",
        ],
        "Annotated peaks file",
    )

    coordinated = annotated[
        annotated["regulatory_class"].isin(contrast.coordinated_classes)
    ].copy()

    if coordinated.empty:
        raise TableError("No coordinated regulatory peaks were found.")

    coordinated["_atac_abs"] = coordinated["atac_log2fc"].abs()
    coordinated["_mark_abs"] = coordinated["mean_h3k27ac_log2fc"].abs()
    coordinated["_combined"] = coordinated["_atac_abs"] + coordinated["_mark_abs"]

    grouped = coordinated.groupby(GROUP_KEYS, sort=False)

    summary = grouped.agg(
        peak_count=("atac_peak_id", "size"),
        minimum_distance_to_tss_bp=("distance_to_tss_bp", "min"),
        mean_atac_log2fc=("atac_log2fc", "mean"),
        max_atac_abs_log2fc=("_atac_abs", "max"),
        mean_h3k27ac_log2fc=("mean_h3k27ac_log2fc", "mean"),
        max_h3k27ac_abs_log2fc=("_mark_abs", "max"),
        max_combined_effect=("_combined", "max"),
    )

    # `idxmax` keeps group order, so these line up positionally with `summary`.
    representatives = coordinated.loc[grouped["_combined"].idxmax().to_numpy()]

    summary["gene_name"] = representatives["nearest_gene_name"].to_numpy()
    summary["representative_peak_id"] = representatives["atac_peak_id"].to_numpy()

    return (
        summary.reset_index()[SUMMARY_COLUMNS]
        .sort_values(
            ["regulatory_class", "region_type", "max_combined_effect"],
            ascending=[True, True, False],
        )
        .reset_index(drop=True)
    )


def gene_subsets(
    summary: pd.DataFrame,
    contrast: Contrast,
) -> dict[str, pd.DataFrame]:
    """Split the gene summary into one table per class and region type.

    Keys are file stems such as ``kidney_promoter_genes``; the caller decides
    where to write them.
    """

    subsets: dict[str, pd.DataFrame] = {}

    for tissue in (contrast.treatment, contrast.reference):
        for region_type in ("promoter", "distal"):
            # Distal genes are only the *nearest* gene, never a confirmed
            # target, and the file name should keep saying so.
            suffix = "genes" if region_type == "promoter" else "nearest_genes"

            subsets[f"{tissue}_{region_type}_{suffix}"] = (
                summary[
                    summary["regulatory_class"].eq(f"{tissue}_coordinated")
                    & summary["region_type"].eq(region_type)
                ]
                .sort_values("max_combined_effect", ascending=False)
                .reset_index(drop=True)
            )

    return subsets
