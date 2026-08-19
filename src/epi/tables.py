"""Reading, writing and validating the tab-separated tables the pipeline passes around.

Every analysis step needs the same handful of checks: required columns are
present, peak identifiers are unique, genomic intervals make sense. Collecting
them here is what keeps each step short enough to read in one sitting.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


class TableError(ValueError):
    """Raised when an input table is missing, malformed or inconsistent."""


#: The four columns of a minimal BED file, in order.
BED_COLUMNS = ["chromosome", "start", "end", "peak_id"]

#: Statistics DESeq2 reports for every peak.
DESEQ2_COLUMNS = [
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
]

#: A peak plus its differential statistics, as carried through bedtools.
#: Prefixing these with an assay name gives the columns of an overlap table.
PEAK_FIELDS = [
    "chromosome",
    "start",
    "end",
    "peak_id",
    "base_mean",
    "log2fc",
    "lfc_se",
    "stat",
    "pvalue",
    "padj",
]


def peak_columns(prefix: str) -> list[str]:
    """Return the overlap-table column names for one side of a peak pair.

    >>> peak_columns("atac")[:4]
    ['atac_chromosome', 'atac_start', 'atac_end', 'atac_peak_id']
    """

    return [f"{prefix}_{field}" for field in PEAK_FIELDS]


# ---------------------------------------------------------------------------
# Reading and writing
# ---------------------------------------------------------------------------


def read_tsv(path: Path, **kwargs) -> pd.DataFrame:
    """Read a tab-separated table, reporting the file name on failure."""

    try:
        return pd.read_csv(path, sep="\t", **kwargs)
    except FileNotFoundError as error:
        raise TableError(f"Input table does not exist: {path}") from error
    except pd.errors.EmptyDataError as error:
        raise TableError(f"Input table is empty: {path}") from error


def write_tsv(frame: pd.DataFrame, path: Path, *, header: bool = True) -> Path:
    """Write a tab-separated table, creating the parent directory if needed."""

    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, header=header)

    return path


def read_bed(path: Path, source: str = "BED file") -> pd.DataFrame:
    """Read and validate a headerless four-column BED file."""

    frame = read_tsv(
        path,
        header=None,
        dtype={0: "string", 3: "string"},
    )

    if frame.shape[1] != len(BED_COLUMNS):
        raise TableError(
            f"{source} must contain exactly {len(BED_COLUMNS)} columns "
            f"(chromosome, start, end, peak_id); found {frame.shape[1]}."
        )

    frame.columns = BED_COLUMNS

    if frame["chromosome"].isna().any():
        raise TableError(f"{source} contains missing chromosomes.")

    require_unique_ids(frame, "peak_id", source)
    to_integers(frame, ["start", "end"], source)
    require_intervals(frame, source)

    return frame


def read_overlap_pairs(
    path: Path,
    left: str,
    right: str,
    source: str = "Overlap file",
) -> pd.DataFrame:
    """Read the headerless output of ``bedtools intersect -wa -wb``.

    Each row pairs a ``left`` peak with a ``right`` peak it overlaps, carrying
    both sets of differential statistics.
    """

    frame = read_tsv(path, header=None)
    columns = peak_columns(left) + peak_columns(right)

    if frame.shape[1] != len(columns):
        raise TableError(
            f"{source} has {frame.shape[1]} columns but "
            f"{len(columns)} were expected. Were both inputs written by "
            "`epi peaks attach-coordinates`?"
        )

    frame.columns = columns
    require_rows(frame, source)

    for prefix in (left, right):
        to_integers(frame, [f"{prefix}_start", f"{prefix}_end"], source)
        require_intervals(
            frame,
            f"{source} ({prefix})",
            start=f"{prefix}_start",
            end=f"{prefix}_end",
        )

        numeric = [f"{prefix}_{field}" for field in PEAK_FIELDS[4:]]
        frame[numeric] = frame[numeric].apply(pd.to_numeric, errors="raise")

    same_chromosome = frame[f"{left}_chromosome"].astype(str).eq(
        frame[f"{right}_chromosome"].astype(str)
    )

    if not same_chromosome.all():
        raise TableError(
            f"{source} pairs peaks from different chromosomes."
        )

    return frame


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------


def require_columns(
    frame: pd.DataFrame,
    columns: list[str],
    source: str,
) -> None:
    """Raise unless every named column is present."""

    missing = [column for column in columns if column not in frame.columns]

    if missing:
        raise TableError(f"{source} is missing required columns: {missing}")


def require_rows(frame: pd.DataFrame, source: str) -> None:
    """Raise if the table has no rows."""

    if frame.empty:
        raise TableError(f"{source} contains no rows.")


def require_unique_ids(
    frame: pd.DataFrame,
    column: str,
    source: str,
) -> None:
    """Raise unless the identifier column is present, complete and unique."""

    require_columns(frame, [column], source)

    values = frame[column]

    if values.isna().any():
        raise TableError(f"{source} contains missing values in '{column}'.")

    duplicated = values[values.duplicated()].unique().tolist()

    if duplicated:
        raise TableError(
            f"{source} contains duplicate values in '{column}': "
            f"{duplicated[:5]}"
        )


def to_integers(
    frame: pd.DataFrame,
    columns: list[str],
    source: str,
) -> pd.DataFrame:
    """Coerce the named columns to 64-bit integers in place."""

    for column in columns:
        values = pd.to_numeric(frame[column], errors="coerce")

        if values.isna().any():
            raise TableError(
                f"{source} contains missing or non-numeric values "
                f"in '{column}'."
            )

        if (values % 1 != 0).any():
            raise TableError(
                f"{source} contains non-integer values in '{column}'."
            )

        frame[column] = values.astype("int64")

    return frame


def require_intervals(
    frame: pd.DataFrame,
    source: str,
    *,
    start: str = "start",
    end: str = "end",
) -> None:
    """Raise unless every row is a valid half-open genomic interval."""

    if (frame[start] < 0).any():
        raise TableError(f"{source} contains negative start coordinates.")

    if (frame[end] <= frame[start]).any():
        raise TableError(f"{source} contains invalid genomic intervals.")


def overlap_length(
    start_a: pd.Series | int,
    end_a: pd.Series | int,
    start_b: pd.Series | int,
    end_b: pd.Series | int,
):
    """Return the base pairs shared by two half-open intervals, or 0.

    Works elementwise on Series and scalar-wise on plain integers.
    """

    if isinstance(start_a, pd.Series):
        lower = pd.concat([start_a, start_b], axis=1).max(axis=1)
        upper = pd.concat([end_a, end_b], axis=1).min(axis=1)

        return (upper - lower).clip(lower=0)

    return max(0, min(end_a, end_b) - max(start_a, start_b))
