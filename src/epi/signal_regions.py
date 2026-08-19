"""Region sets for signal profiling.

Turns the annotated integrated peak table into BED-shaped tables that deepTools
uses as ``computeMatrix`` region groups. Running deepTools is the workflow's
job, not this module's.

Two anchors are supported, because the two kinds of region have different
landmarks. A distal element has nothing to align on but the accessible peak
itself. A promoter has the transcription start site, which is a real biological
reference point and worth aligning to even though it moves the window off the
peak.
"""

from __future__ import annotations

import pandas as pd

from epi.tables import (
    BED_COLUMNS,
    TableError,
    require_columns,
    require_intervals,
    to_integers,
)

#: Anchor names, and the ``--referencePoint`` value each maps to.
ANCHORS = {"peak": "center", "tss": "TSS"}

#: BED6, which is what deepTools needs to know a region's orientation.
BED6_COLUMNS = [*BED_COLUMNS, "score", "strand"]

REQUIRED_COLUMNS = ["chromosome", "start", "end", "atac_peak_id", "regulatory_class"]

#: Extra columns a TSS-anchored region set needs.
TSS_COLUMNS = ["tss", "gene_strand"]


def chromosome_sort_key(chromosome: pd.Series) -> pd.DataFrame:
    """Order chromosomes the way a genome browser does, not the way strings sort.

    Lexicographic order puts chromosome 10 between 1 and 2. This keeps numbered
    chromosomes in numeric order and puts the named ones (X, Y, MT) after them.
    """

    numeric = pd.to_numeric(chromosome, errors="coerce")

    return pd.DataFrame(
        {
            "_named": numeric.isna().astype(int),
            "_number": numeric.fillna(0),
            "_name": chromosome.astype(str),
        }
    )


def _select(
    peaks: pd.DataFrame,
    regulatory_class: str,
    region_type: str | None,
) -> pd.DataFrame:
    """Filter to one regulatory class and, optionally, one region type."""

    selected = peaks[peaks["regulatory_class"].eq(regulatory_class)]

    if region_type is not None:
        require_columns(peaks, ["region_type"], "Annotated peaks file")
        selected = selected[selected["region_type"].eq(region_type)]

    if selected.empty:
        wanted = regulatory_class

        if region_type is not None:
            wanted += f" / {region_type}"

        available = sorted(peaks["regulatory_class"].unique())

        raise TableError(
            f"No peaks match {wanted!r}. The table contains these classes: "
            f"{available}"
        )

    return selected.copy()


def _sorted_by_position(regions: pd.DataFrame) -> pd.DataFrame:
    order = chromosome_sort_key(regions["chromosome"])
    order[["_start", "_end"]] = regions[["start", "end"]]

    return regions.loc[order.sort_values(list(order.columns)).index].reset_index(
        drop=True
    )


def prepare_signal_regions(
    peaks: pd.DataFrame,
    regulatory_class: str,
    region_type: str | None = None,
    anchor: str = "peak",
) -> pd.DataFrame:
    """Reduce one group of annotated peaks to a BED table for deepTools.

    ``anchor="peak"`` returns BED4 covering the ATAC peak, which deepTools then
    centres on. ``anchor="tss"`` returns BED6 whose interval is the single base
    of the nearest TSS, carrying the gene's strand so that upstream and
    downstream mean the same thing on both strands.

    There is one row per ATAC peak either way, so row counts stay comparable
    across every plot in the project. Two peaks assigned to the same gene
    therefore appear as two rows sharing a TSS, which is the honest picture:
    the heatmap shows peaks, not genes.
    """

    if anchor not in ANCHORS:
        raise TableError(
            f"Unknown anchor {anchor!r}. Choose one of: {sorted(ANCHORS)}"
        )

    require_columns(peaks, REQUIRED_COLUMNS, "Annotated peaks file")

    if anchor == "tss":
        require_columns(peaks, TSS_COLUMNS, "Annotated peaks file")

    selected = _select(peaks, regulatory_class, region_type)

    if anchor == "peak":
        regions = selected[["chromosome", "start", "end", "atac_peak_id"]].copy()
        regions.columns = BED_COLUMNS
    else:
        # A single base, so the window is centred exactly on the TSS. `tss` is
        # already a zero-based coordinate, matching the BED convention.
        regions = pd.DataFrame(
            {
                "chromosome": selected["chromosome"].to_numpy(),
                "start": selected["tss"].to_numpy(),
                "end": selected["tss"].to_numpy() + 1,
                "peak_id": selected["atac_peak_id"].to_numpy(),
                "score": ".",
                "strand": selected["gene_strand"].to_numpy(),
            }
        )

        unexpected = set(regions["strand"]) - {"+", "-"}

        if unexpected:
            raise TableError(
                f"Gene strand must be '+' or '-'; found {sorted(unexpected)}."
            )

    to_integers(regions, ["start", "end"], "Annotated peaks file")
    require_intervals(regions, "Annotated peaks file")

    return _sorted_by_position(regions)
