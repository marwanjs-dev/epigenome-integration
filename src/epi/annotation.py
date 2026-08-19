"""Placing peaks in gene context: TSS extraction and nearest-gene annotation."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

from epi.config import Promoter
from epi.tables import (
    TableError,
    overlap_length,
    require_columns,
    require_intervals,
    require_unique_ids,
    to_integers,
)

_ATTRIBUTE = re.compile(r'(\S+)\s+"([^"]+)"')

#: Columns of the TSS annotation table, in output order.
TSS_COLUMNS = [
    "chromosome",
    "tss_start",
    "tss_end",
    "gene_id",
    "gene_name",
    "transcript_id",
    "transcript_name",
    "strand",
    "gene_biotype",
    "transcript_biotype",
    "tss_id",
]

#: The subset written as a BED file for use with bedtools.
TSS_BED_COLUMNS = [
    "chromosome",
    "tss_start",
    "tss_end",
    "gene_id",
    "gene_name",
    "transcript_id",
    "strand",
]


def parse_attributes(attributes: str) -> dict[str, str]:
    """Parse the key/value ninth column of a GTF row."""

    return dict(_ATTRIBUTE.findall(attributes))


def extract_tss(lines: Iterable[str]) -> pd.DataFrame:
    """Build a transcript-level TSS table from GTF lines.

    GTF coordinates are one-based and inclusive; the returned ``tss_start`` /
    ``tss_end`` pair is a zero-based, half-open, single-base BED interval.
    """

    records: list[dict[str, object]] = []

    for number, line in enumerate(lines, start=1):
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            raise TableError(
                f"Invalid GTF row at line {number}: expected 9 columns, "
                f"found {len(fields)}."
            )

        chromosome, _, feature, start, end, _, strand, _, attributes = fields

        if feature != "transcript":
            continue

        if strand not in {"+", "-"}:
            raise TableError(f"Unexpected strand at line {number}: {strand!r}")

        start, end = int(start), int(end)

        if start < 1 or end < start:
            raise TableError(f"Invalid GTF interval at line {number}.")

        values = parse_attributes(attributes)
        missing = {"gene_id", "transcript_id"} - values.keys()

        if missing:
            raise TableError(
                f"Transcript at line {number} is missing attributes: "
                f"{sorted(missing)}"
            )

        # The TSS is the 5' end, which is `end` on the minus strand.
        tss = start if strand == "+" else end

        records.append(
            {
                "chromosome": chromosome,
                "tss_start": tss - 1,
                "tss_end": tss,
                "gene_id": values["gene_id"],
                "gene_name": values.get("gene_name", values["gene_id"]),
                "transcript_id": values["transcript_id"],
                "transcript_name": values.get(
                    "transcript_name", values["transcript_id"]
                ),
                "strand": strand,
                "gene_biotype": values.get("gene_biotype", ""),
                "transcript_biotype": values.get("transcript_biotype", ""),
                "tss_id": values.get("tss_id", ""),
            }
        )

    if not records:
        raise TableError("No transcript records were found in the GTF.")

    tss = pd.DataFrame(records, columns=TSS_COLUMNS)

    require_unique_ids(tss, "transcript_id", "GTF annotation")
    require_intervals(tss, "GTF annotation", start="tss_start", end="tss_end")

    return tss.sort_values(
        ["chromosome", "tss_start", "gene_id", "transcript_id"]
    ).reset_index(drop=True)


def extract_tss_from_gtf(path: Path) -> pd.DataFrame:
    """Read a GTF file from disk and return its transcript-level TSS table."""

    with Path(path).open(encoding="utf-8") as handle:
        return extract_tss(handle)


def _nearest_tss(midpoint: int, positions: np.ndarray, table: pd.DataFrame):
    """Return the TSS row closest to ``midpoint`` on one chromosome.

    ``positions`` must be ``table["tss_start"]`` already sorted ascending. Ties
    prefer protein-coding genes, then resolve by gene name and transcript ID so
    the result never depends on input ordering.
    """

    insertion = np.searchsorted(positions, midpoint)
    candidates = set()

    if insertion > 0:
        candidates.add(int(positions[insertion - 1]))

    if insertion < len(positions):
        candidates.add(int(positions[insertion]))

    if not candidates:
        raise TableError("The TSS annotation has no entries for a chromosome.")

    closest = min(abs(position - midpoint) for position in candidates)
    tied = [
        position
        for position in candidates
        if abs(position - midpoint) == closest
    ]

    slices = [
        table.iloc[
            np.searchsorted(positions, position, side="left") : np.searchsorted(
                positions, position, side="right"
            )
        ]
        for position in tied
    ]

    rows = pd.concat(slices, ignore_index=True)
    rows = rows.assign(
        _not_coding=rows["gene_biotype"].ne("protein_coding").astype(int)
    ).sort_values(["_not_coding", "gene_name", "transcript_id"])

    return rows.iloc[0]


def annotate_peaks(
    peaks: pd.DataFrame,
    tss: pd.DataFrame,
    promoter: Promoter,
) -> pd.DataFrame:
    """Attach the nearest TSS, its gene, and a promoter/distal call to peaks.

    Distance is signed relative to transcription direction: a negative
    ``relative_distance_to_tss_bp`` means the peak sits upstream of the gene.
    """

    require_columns(
        peaks,
        [
            "chromosome",
            "start",
            "end",
            "atac_peak_id",
            "atac_log2fc",
            "atac_padj",
            "regulatory_class",
            "mean_h3k27ac_log2fc",
        ],
        "Integrated peaks file",
    )
    require_columns(
        tss,
        [
            "chromosome",
            "tss_start",
            "tss_end",
            "gene_id",
            "gene_name",
            "transcript_id",
            "strand",
            "gene_biotype",
            "transcript_biotype",
        ],
        "TSS annotation",
    )

    peaks = peaks.copy()
    tss = tss.copy()

    to_integers(peaks, ["start", "end"], "Integrated peaks file")
    to_integers(tss, ["tss_start", "tss_end"], "TSS annotation")
    require_intervals(peaks, "Integrated peaks file")
    require_intervals(tss, "TSS annotation", start="tss_start", end="tss_end")

    unannotated = set(peaks["chromosome"].astype(str)) - set(
        tss["chromosome"].astype(str)
    )

    if unannotated:
        raise TableError(
            f"No TSS annotation for chromosomes: {sorted(unannotated)}"
        )

    by_chromosome = {
        str(name): group.sort_values("tss_start").reset_index(drop=True)
        for name, group in tss.groupby("chromosome", sort=False)
    }
    positions = {
        name: group["tss_start"].to_numpy()
        for name, group in by_chromosome.items()
    }

    annotations: list[dict[str, object]] = []

    for peak in peaks.itertuples(index=False):
        chromosome = str(peak.chromosome)
        midpoint = (int(peak.start) + int(peak.end)) // 2

        nearest = _nearest_tss(
            midpoint, positions[chromosome], by_chromosome[chromosome]
        )

        position = int(nearest["tss_start"])
        strand = str(nearest["strand"])

        # Flip the sign on the minus strand so "negative" always means
        # upstream of the gene rather than left on the chromosome.
        relative = midpoint - position

        if strand == "-":
            relative = -relative

        promoter_start, promoter_end = promoter.interval(position, strand)
        promoter_overlap = overlap_length(
            int(peak.start), int(peak.end), promoter_start, promoter_end
        )

        annotations.append(
            {
                "peak_midpoint": midpoint,
                "nearest_gene_id": nearest["gene_id"],
                "nearest_gene_name": nearest["gene_name"],
                "nearest_transcript_id": nearest["transcript_id"],
                "gene_strand": strand,
                "gene_biotype": nearest["gene_biotype"],
                "transcript_biotype": nearest["transcript_biotype"],
                "tss": position,
                "distance_to_tss_bp": abs(relative),
                "relative_distance_to_tss_bp": relative,
                "promoter_start": promoter_start,
                "promoter_end": promoter_end,
                "promoter_overlap_bp": promoter_overlap,
                "region_type": "promoter" if promoter_overlap > 0 else "distal",
            }
        )

    return pd.concat(
        [peaks.reset_index(drop=True), pd.DataFrame(annotations)], axis=1
    )
