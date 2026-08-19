"""Reading deepTools matrices and turning them into numbers.

A heatmap shows that one track looks darker than another. This turns that
impression into a table: mean coverage in a window around the anchor, for every
region group and every track, so the signal section can make a claim rather
than an observation.
"""

from __future__ import annotations

import gzip
import json
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from epi.config import Track
from epi.tables import TableError

#: Columns of the output summary, in order.
SUMMARY_COLUMNS = [
    "region_group",
    "assay",
    "sample",
    "tissue",
    "replicate",
    "regions",
    "mean_center_signal",
    "median_center_signal",
]


@dataclass(frozen=True)
class SignalMatrix:
    """A parsed ``computeMatrix`` result.

    ``values`` is one row per region and one column per bin, with every track's
    bins laid end to end; ``sample_boundaries`` and ``group_boundaries`` say
    where each track and each region group begins.
    """

    header: dict
    values: np.ndarray

    @property
    def sample_labels(self) -> list[str]:
        return list(self.header["sample_labels"])

    @property
    def group_labels(self) -> list[str]:
        return list(self.header["group_labels"])

    @property
    def bin_size(self) -> int:
        return int(self.header["bin size"][0])

    @property
    def upstream(self) -> int:
        return int(self.header["upstream"][0])

    def group_rows(self, index: int) -> slice:
        bounds = self.header["group_boundaries"]

        return slice(int(bounds[index]), int(bounds[index + 1]))

    def sample_columns(self, index: int) -> slice:
        bounds = self.header["sample_boundaries"]

        return slice(int(bounds[index]), int(bounds[index + 1]))

    def center_bins(self, window_bp: int) -> slice:
        """Column offsets, within one track, covering ``window_bp`` at the anchor.

        The anchor sits ``upstream / bin_size`` bins into each track's block.
        """

        if window_bp <= 0:
            raise TableError("The centre window must be a positive width.")

        anchor = self.upstream // self.bin_size
        half = max(1, (window_bp // 2) // self.bin_size)

        return slice(max(0, anchor - half), anchor + half)


def read_matrix(path: Path) -> SignalMatrix:
    """Parse a gzipped ``computeMatrix`` output file.

    The first line is a JSON header prefixed with ``@``; every line after it is
    a BED record followed by one value per bin.
    """

    with gzip.open(path, "rt") as handle:
        first = handle.readline()

        if not first.startswith("@"):
            raise TableError(
                f"{path} does not look like a computeMatrix file: no JSON header."
            )

        header = json.loads(first[1:])

        rows = [
            line.rstrip("\n").split("\t")[6:]
            for line in handle
            if line.strip()
        ]

    if not rows:
        raise TableError(f"{path} contains no regions.")

    values = np.array(rows, dtype=object)
    values[values == ""] = "nan"

    return SignalMatrix(header=header, values=values.astype(float))


def summarize_matrix(
    matrix: SignalMatrix,
    tracks: list[Track],
    window_bp: int,
) -> pd.DataFrame:
    """Mean and median coverage near the anchor, per region group and track.

    ``tracks`` supplies the assay, tissue and replicate for each column block.
    Its labels must match the matrix, which catches a configuration edited
    after the matrix was built.
    """

    if [track.label for track in tracks] != matrix.sample_labels:
        raise TableError(
            "The configured tracks do not match the matrix.\n"
            f"  config: {[track.label for track in tracks]}\n"
            f"  matrix: {matrix.sample_labels}"
        )

    center = matrix.center_bins(window_bp)
    rows = []

    for group_index, group in enumerate(matrix.group_labels):
        block = matrix.values[matrix.group_rows(group_index)]

        for sample_index, track in enumerate(tracks):
            columns = matrix.sample_columns(sample_index)
            # Slice the track's block first, then take the centre bins within it.
            window = block[:, columns][:, center]

            # Each region contributes its own mean, so a handful of very strong
            # loci cannot stand in for the group. A region with no data at all
            # stays NaN and drops out rather than counting as zero.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)

                per_region = np.nanmean(window, axis=1)
                mean = float(np.nanmean(per_region))
                median = float(np.nanmedian(per_region))

            rows.append(
                {
                    "region_group": group,
                    "assay": track.assay,
                    "sample": track.sample,
                    "tissue": track.tissue,
                    "replicate": track.replicate,
                    "regions": len(per_region),
                    "mean_center_signal": mean,
                    "median_center_signal": median,
                }
            )

    return pd.DataFrame(rows, columns=SUMMARY_COLUMNS)


def tissue_comparison(summary: pd.DataFrame) -> pd.DataFrame:
    """Pivot the summary into the region-group by tissue table worth reading.

    Replicates are averaged only here, at the very end, once they have already
    been shown separately in the heatmap.
    """

    table = summary.pivot_table(
        index=["region_group", "assay"],
        columns="tissue",
        values="mean_center_signal",
        aggfunc="mean",
    )

    return table.reset_index().rename_axis(columns=None)
