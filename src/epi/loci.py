"""Choosing representative loci, and building an IGV session to inspect them.

The aggregate heatmaps say the global pattern holds. This picks the specific
places to go and look at it, and writes a session that opens every relevant
track with matched y-axis scales, because two tracks on different scales can be
made to show anything.
"""

from __future__ import annotations

import os
from pathlib import Path
from xml.etree import ElementTree

import pandas as pd

from epi.config import Config, Contrast, Track
from epi.tables import TableError, require_columns

#: How far either side of the peak the IGV view opens.
DEFAULT_FLANK = 5_000

REQUIRED_COLUMNS = [
    "chromosome",
    "start",
    "end",
    "atac_peak_id",
    "atac_log2fc",
    "mean_h3k27ac_log2fc",
    "regulatory_class",
    "region_type",
    "nearest_gene_id",
    "nearest_gene_name",
    "distance_to_tss_bp",
]

LOCUS_COLUMNS = [
    "locus",
    "group",
    "chromosome",
    "start",
    "end",
    "view",
    "atac_peak_id",
    "nearest_gene_name",
    "region_type",
    "regulatory_class",
    "atac_log2fc",
    "mean_h3k27ac_log2fc",
    "combined_effect",
    "distance_to_tss_bp",
    "why",
]


def _groups(contrast: Contrast) -> list[tuple[str, str, str | None]]:
    """The groups to draw examples from: ``(name, class, region_type)``."""

    groups = [
        (f"{tissue}_{region_type}", f"{tissue}_coordinated", region_type)
        for region_type in ("promoter", "distal")
        for tissue in (contrast.treatment, contrast.reference)
    ]

    # The discordant peaks are few and worth a look precisely because they
    # disagree with the headline result.
    groups += [
        (f"discordant_atac_{tissue}", f"discordant_atac_{tissue}", None)
        for tissue in (contrast.treatment, contrast.reference)
    ]

    return groups


def select_loci(
    peaks: pd.DataFrame,
    contrast: Contrast,
    per_group: int = 1,
    flank: int = DEFAULT_FLANK,
) -> pd.DataFrame:
    """Take the strongest example or examples from each group.

    Strength is the combined effect, ``|ATAC log2FC| + |mean H3K27ac log2FC|``,
    the same measure the gene-level tables rank by. Groups with no peaks are
    skipped rather than being an error: there may be no discordant peaks at all.
    """

    require_columns(peaks, REQUIRED_COLUMNS, "Annotated peaks file")

    if per_group < 1:
        raise TableError("At least one locus per group is needed.")

    ranked = peaks.copy()
    ranked["combined_effect"] = (
        ranked["atac_log2fc"].abs() + ranked["mean_h3k27ac_log2fc"].abs()
    )

    chosen = []

    for name, regulatory_class, region_type in _groups(contrast):
        candidates = ranked[ranked["regulatory_class"].eq(regulatory_class)]

        if region_type is not None:
            candidates = candidates[candidates["region_type"].eq(region_type)]

        if candidates.empty:
            continue

        top = candidates.nlargest(per_group, "combined_effect")

        for rank, peak in enumerate(top.itertuples(index=False), start=1):
            view_start = max(0, int(peak.start) - flank)
            view_end = int(peak.end) + flank

            chosen.append(
                {
                    "locus": f"{name}_{rank}",
                    "group": name,
                    "chromosome": str(peak.chromosome),
                    "start": int(peak.start),
                    "end": int(peak.end),
                    "view": f"{peak.chromosome}:{view_start:,}-{view_end:,}".replace(
                        ",", ""
                    ),
                    "atac_peak_id": peak.atac_peak_id,
                    "nearest_gene_name": peak.nearest_gene_name,
                    "region_type": peak.region_type,
                    "regulatory_class": peak.regulatory_class,
                    "atac_log2fc": peak.atac_log2fc,
                    "mean_h3k27ac_log2fc": peak.mean_h3k27ac_log2fc,
                    "combined_effect": peak.combined_effect,
                    "distance_to_tss_bp": int(peak.distance_to_tss_bp),
                    "why": (
                        f"rank {rank} by combined effect among "
                        f"{len(candidates):,} {name.replace('_', ' ')} peaks"
                    ),
                }
            )

    if not chosen:
        raise TableError("No peaks were found for any example group.")

    return pd.DataFrame(chosen, columns=LOCUS_COLUMNS)


# ---------------------------------------------------------------------------
# IGV session
# ---------------------------------------------------------------------------


def _relative(path: str | Path, start: Path) -> str:
    """A path relative to the session file, so the session survives being moved."""

    return os.path.relpath(Path(path).resolve(), start.resolve()).replace(os.sep, "/")


def build_igv_session(
    config: Config,
    loci: pd.DataFrame,
    session_directory: Path,
    annotations: dict[str, str | Path] | None = None,
    project_root: Path = Path("."),
) -> ElementTree.ElementTree:
    """Build an IGV session with every signal track and the peak annotations.

    Tracks are put in one autoscale group per assay, so all ATAC tracks share a
    y-axis and all H3K27ac tracks share another. Comparing replicates or
    tissues on independently scaled axes would be meaningless.
    """

    signal = config.signal
    groups = signal.get("igv_groups", signal["groups"])
    tracks: list[Track] = config.tracks(groups)

    session = ElementTree.Element(
        "Session",
        {
            "genome": str(signal.get("igv_genome", "mm10")),
            "locus": str(loci.iloc[0]["view"]),
            "version": "8",
        },
    )

    resources = ElementTree.SubElement(session, "Resources")
    panel = ElementTree.SubElement(session, "Panel", {"name": "DataPanel"})
    feature_panel = ElementTree.SubElement(session, "Panel", {"name": "FeaturePanel"})

    for track in tracks:
        path = _relative(project_root / track.path, session_directory)

        ElementTree.SubElement(resources, "Resource", {"path": path})
        ElementTree.SubElement(
            panel,
            "Track",
            {
                "id": path,
                "name": track.label,
                "autoScale": "false",
                # One shared scale per assay: replicates and tissues become
                # directly comparable by eye.
                "autoscaleGroup": track.assay,
                "renderer": "BAR_CHART",
                "windowFunction": "mean",
                "height": "40",
            },
        )

    for name, path in (annotations or {}).items():
        relative = _relative(project_root / path, session_directory)

        ElementTree.SubElement(resources, "Resource", {"path": relative})
        ElementTree.SubElement(
            feature_panel,
            "Track",
            {"id": relative, "name": name, "displayMode": "SQUISHED", "height": "25"},
        )

    ElementTree.indent(session, space="  ")

    return ElementTree.ElementTree(session)


def igv_batch_script(loci: pd.DataFrame, snapshot_directory: str) -> str:
    """An IGV batch script that visits each locus and saves a snapshot."""

    lines = [
        "# Run with: igv.sh --batch igv_snapshots.bat",
        "new",
        f"snapshotDirectory {snapshot_directory}",
        "maxPanelHeight 2000",
    ]

    for locus in loci.itertuples(index=False):
        lines += [
            "",
            f"# {locus.group}: {locus.nearest_gene_name} ({locus.atac_peak_id})",
            f"goto {locus.view}",
            f"snapshot {locus.locus}_{locus.nearest_gene_name}.png",
        ]

    return "\n".join(lines) + "\n"
