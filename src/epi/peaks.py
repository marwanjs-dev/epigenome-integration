"""Turning nf-core peak output into tables DESeq2 and bedtools can consume."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from epi.tables import (
    BED_COLUMNS,
    DESEQ2_COLUMNS,
    TableError,
    require_columns,
    require_intervals,
    require_unique_ids,
    to_integers,
)

#: Columns featureCounts writes before the per-sample counts begin.
ANNOTATION_COLUMNS = frozenset(
    {"Geneid", "Chr", "Start", "End", "Strand", "Length"}
)


def match_sample_name(count_column: str, samples: list[str]) -> str:
    """Map a featureCounts BAM column onto a sample name from the metadata.

    featureCounts labels each count column with the full BAM path, for example
    ``/path/kidney_ATAC_REP1.mLb.clN.sorted.bam``, which has to be reduced to
    ``kidney_ATAC_REP1``. Where one sample name is a prefix of another, the
    longest match wins.
    """

    bam_name = Path(count_column).name

    matches = [
        sample
        for sample in samples
        if bam_name == sample or bam_name.startswith(f"{sample}.")
    ]

    if not matches:
        raise TableError(
            "Could not match a featureCounts column to any metadata sample: "
            f"{count_column}"
        )

    longest = max(len(sample) for sample in matches)
    best = [sample for sample in matches if len(sample) == longest]

    if len(best) != 1:
        raise TableError(
            f"Ambiguous sample match for featureCounts column {count_column}: "
            f"{best}"
        )

    return best[0]


def prepare_peak_counts(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split a featureCounts matrix into a count table and a peak BED table.

    Returns ``(counts, peaks)`` where ``counts`` has one column per sample in
    metadata order, and ``peaks`` holds the matching zero-based coordinates.
    """

    require_columns(counts, ["Geneid", "Chr", "Start", "End"], "featureCounts file")
    require_unique_ids(metadata, "sample", "Metadata")

    samples = metadata["sample"].tolist()

    peaks = pd.DataFrame(
        {
            "chromosome": counts["Chr"].astype(str),
            "start": counts["Start"] - 1,
            "end": counts["End"],
            "peak_id": counts["Geneid"],
        }
    )

    if peaks["chromosome"].isna().any():
        raise TableError("featureCounts file contains missing chromosomes.")

    to_integers(peaks, ["start", "end"], "featureCounts coordinates")
    require_intervals(peaks, "featureCounts coordinates")

    count_columns = [
        column for column in counts.columns if column not in ANNOTATION_COLUMNS
    ]

    if not count_columns:
        raise TableError("featureCounts file has no sample count columns.")

    renames = {
        column: match_sample_name(column, samples) for column in count_columns
    }

    matched = list(renames.values())

    if len(matched) != len(set(matched)):
        raise TableError(
            "Several featureCounts columns matched the same sample."
        )

    missing = sorted(set(samples) - set(matched))
    unexpected = sorted(set(matched) - set(samples))

    if missing:
        raise TableError(f"Samples missing from the count matrix: {missing}")

    if unexpected:
        raise TableError(f"Unexpected samples in the count matrix: {unexpected}")

    counts = counts.rename(columns={"Geneid": "peak_id", **renames})
    counts = counts[["peak_id", *samples]]

    require_unique_ids(counts, "peak_id", "Count matrix")

    values = counts[samples].apply(pd.to_numeric, errors="coerce")

    if values.isna().any().any():
        raise TableError("The count matrix has missing or non-numeric values.")

    if (values < 0).any().any():
        raise TableError("The count matrix has negative values.")

    if (values % 1 != 0).any().any():
        raise TableError("The count matrix has non-integer values.")

    counts[samples] = values.astype("int64")

    return counts, peaks


def attach_coordinates(
    results: pd.DataFrame,
    peaks: pd.DataFrame,
) -> pd.DataFrame:
    """Prepend genomic coordinates to a DESeq2 result table.

    Works for both the full result table and the significant subset; the row
    order of ``results`` is preserved so the output stays sorted by whatever
    the differential step chose.
    """

    require_unique_ids(results, "peak_id", "Differential results")
    require_columns(results, DESEQ2_COLUMNS, "Differential results")

    merged = results.merge(
        peaks,
        on="peak_id",
        how="left",
        validate="one_to_one",
        indicator=True,
    )

    unmatched = merged.loc[merged["_merge"] != "both", "peak_id"].tolist()

    if unmatched:
        raise TableError(
            "No coordinates were found for these peak identifiers: "
            f"{unmatched[:5]}"
        )

    statistics = [column for column in results.columns if column != "peak_id"]

    return merged[[*BED_COLUMNS, *statistics]]
