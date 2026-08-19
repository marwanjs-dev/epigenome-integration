from __future__ import annotations

import re
from pathlib import Path, PureWindowsPath
from urllib.parse import urlparse

import pandas as pd


class MetadataValidationError(ValueError):
    """Raised when the FASTQ manifest contains invalid metadata."""


REQUIRED_COLUMNS: frozenset[str] = frozenset(
    {
        "experiment_accession",
        "assay",
        "tissue",
        "target",
        "file_accession",
        "biological_replicates",
        "technical_replicates",
        "run_type",
        "paired_end",
        "paired_with",
        "read_length",
        "file_size_bytes",
        "md5sum",
        "download_url",
        "local_path",
    }
)

EXPERIMENT_ACCESSION_PATTERN = re.compile(r"^ENCSR[A-Z0-9]{6}$")
FILE_ACCESSION_PATTERN = re.compile(r"^ENCFF[A-Z0-9]{6}$")
MD5_PATTERN = re.compile(r"^[a-fA-F0-9]{32}$")

ALLOWED_RUN_TYPES = {
    "single-ended",
    "paired-ended",
}


def load_manifest(path: Path) -> pd.DataFrame:
    """Load a CSV manifest without validating its contents."""

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"Manifest does not exist: {path}")

    if not path.is_file():
        raise MetadataValidationError(
            f"Manifest path is not a file: {path}"
        )

    if path.suffix.lower() != ".csv":
        raise MetadataValidationError(
            f"Manifest must be a CSV file: {path}"
        )

    try:
        manifest = pd.read_csv(path, dtype="string")
    except pd.errors.EmptyDataError as error:
        raise MetadataValidationError(
            f"Manifest contains no data: {path}"
        ) from error
    except pd.errors.ParserError as error:
        raise MetadataValidationError(
            f"Manifest could not be parsed as CSV: {path}"
        ) from error

    manifest.columns = manifest.columns.str.strip()

    return manifest


def _invalid_row_labels(
    manifest: pd.DataFrame,
    invalid: pd.Series,
) -> str:
    """Return accessions identifying invalid rows."""

    if "file_accession" not in manifest.columns:
        return ", ".join(
            str(index) for index in manifest.index[invalid]
        )

    labels = manifest.loc[invalid, "file_accession"]
    labels = labels.fillna("<missing>").astype(str)

    return ", ".join(labels.tolist())


def _validate_required_columns(manifest: pd.DataFrame) -> None:
    missing = REQUIRED_COLUMNS - set(manifest.columns)

    if missing:
        raise MetadataValidationError(
            "Manifest is missing required columns: "
            + ", ".join(sorted(missing))
        )


def _validate_required_values(manifest: pd.DataFrame) -> None:
    required_value_columns = (
        "experiment_accession",
        "assay",
        "tissue",
        "target",
        "file_accession",
        "biological_replicates",
        "technical_replicates",
        "run_type",
        "read_length",
        "file_size_bytes",
        "md5sum",
        "download_url",
        "local_path",
    )

    for column in required_value_columns:
        values = manifest[column].astype("string").str.strip()
        invalid = values.isna() | values.eq("")

        if invalid.any():
            raise MetadataValidationError(
                f"Column {column!r} contains missing values for: "
                f"{_invalid_row_labels(manifest, invalid)}"
            )


def _validate_accessions(manifest: pd.DataFrame) -> None:
    experiments = manifest["experiment_accession"].astype("string")

    invalid_experiments = ~experiments.str.fullmatch(
        EXPERIMENT_ACCESSION_PATTERN,
        na=False,
    )

    if invalid_experiments.any():
        raise MetadataValidationError(
            "Invalid ENCODE experiment accession for: "
            f"{_invalid_row_labels(manifest, invalid_experiments)}"
        )

    files = manifest["file_accession"].astype("string")

    invalid_files = ~files.str.fullmatch(
        FILE_ACCESSION_PATTERN,
        na=False,
    )

    if invalid_files.any():
        raise MetadataValidationError(
            "Invalid ENCODE file accession for: "
            f"{_invalid_row_labels(manifest, invalid_files)}"
        )

    duplicated_files = files.duplicated(keep=False)

    if duplicated_files.any():
        raise MetadataValidationError(
            "Duplicate file accessions found: "
            f"{_invalid_row_labels(manifest, duplicated_files)}"
        )


def _validate_positive_integer_column(
    manifest: pd.DataFrame,
    column: str,
) -> None:
    numeric = pd.to_numeric(
        manifest[column],
        errors="coerce",
    )

    invalid = (
        numeric.isna()
        | (numeric <= 0)
        | ((numeric % 1) != 0)
    )

    if invalid.any():
        raise MetadataValidationError(
            f"Column {column!r} must contain positive integers for: "
            f"{_invalid_row_labels(manifest, invalid)}"
        )

    manifest[column] = numeric.astype("Int64")


def _validate_md5_checksums(manifest: pd.DataFrame) -> None:
    checksums = (
        manifest["md5sum"]
        .astype("string")
        .str.strip()
        .str.lower()
    )

    invalid = ~checksums.str.fullmatch(
        MD5_PATTERN,
        na=False,
    )

    if invalid.any():
        raise MetadataValidationError(
            "Invalid MD5 checksum for: "
            f"{_invalid_row_labels(manifest, invalid)}"
        )

    manifest["md5sum"] = checksums


def _is_valid_https_url(value: object) -> bool:
    if pd.isna(value):
        return False

    parsed = urlparse(str(value))

    return parsed.scheme == "https" and bool(parsed.netloc)


def _validate_urls(manifest: pd.DataFrame) -> None:
    invalid = ~manifest["download_url"].map(
        _is_valid_https_url
    )

    if invalid.any():
        raise MetadataValidationError(
            "Invalid HTTPS download URL for: "
            f"{_invalid_row_labels(manifest, invalid)}"
        )

    accession_missing = ~manifest.apply(
        lambda row: str(row["file_accession"])
        in str(row["download_url"]),
        axis=1,
    )

    if accession_missing.any():
        raise MetadataValidationError(
            "Download URL does not contain its file accession for: "
            f"{_invalid_row_labels(manifest, accession_missing)}"
        )


def _validate_local_paths(manifest: pd.DataFrame) -> None:
    # PureWindowsPath treats both "\" and "/" as separators, so the manifest
    # can be written on Windows and validated anywhere.
    observed_names = manifest["local_path"].map(
        lambda value: PureWindowsPath(str(value)).name
    )

    expected_names = (
        manifest["file_accession"].astype(str)
        + ".fastq.gz"
    )

    invalid_names = observed_names.ne(expected_names)

    if invalid_names.any():
        raise MetadataValidationError(
            "Local filename must equal "
            "'<file_accession>.fastq.gz' for: "
            f"{_invalid_row_labels(manifest, invalid_names)}"
        )

    duplicated_paths = manifest["local_path"].duplicated(
        keep=False
    )

    if duplicated_paths.any():
        raise MetadataValidationError(
            "Duplicate local paths found for: "
            f"{_invalid_row_labels(manifest, duplicated_paths)}"
        )


def _extract_file_accession(
    value: object,
) -> str | None:
    """Extract an ENCFF accession from an ENCODE path or URL."""

    if pd.isna(value):
        return None

    match = re.search(
        r"ENCFF[A-Z0-9]{6}",
        str(value),
    )

    if match is None:
        return None

    return match.group(0)


def _validate_run_types(manifest: pd.DataFrame) -> None:
    normalized = (
        manifest["run_type"]
        .astype("string")
        .str.strip()
        .str.lower()
    )

    invalid = ~normalized.isin(ALLOWED_RUN_TYPES)

    if invalid.any():
        invalid_values = sorted(
            normalized.loc[invalid]
            .dropna()
            .astype(str)
            .unique()
        )

        raise MetadataValidationError(
            "Unsupported run_type values: "
            + ", ".join(invalid_values)
        )

    manifest["run_type"] = normalized


def _validate_pairing_metadata(
    manifest: pd.DataFrame,
) -> None:
    paired_end = pd.to_numeric(
        manifest["paired_end"],
        errors="coerce",
    )

    provided_pair_end = paired_end.notna()

    invalid_pair_end = (
        provided_pair_end
        & ~paired_end.isin([1, 2])
    )

    if invalid_pair_end.any():
        raise MetadataValidationError(
            "paired_end must be 1, 2, or empty for: "
            f"{_invalid_row_labels(manifest, invalid_pair_end)}"
        )

    manifest["paired_end"] = paired_end.astype("Int64")

    paired_rows = manifest["run_type"].eq("paired-ended")
    single_rows = manifest["run_type"].eq("single-ended")

    paired_with = (
        manifest["paired_with"]
        .astype("string")
        .str.strip()
    )

    missing_paired_with = (
        paired_with.isna()
        | paired_with.eq("")
    )

    incomplete_pairs = paired_rows & (
        manifest["paired_end"].isna()
        | missing_paired_with
    )

    if incomplete_pairs.any():
        raise MetadataValidationError(
            "Paired-end rows require paired_end and paired_with for: "
            f"{_invalid_row_labels(manifest, incomplete_pairs)}"
        )

    unexpected_pairing = single_rows & (
        manifest["paired_end"].notna()
        | ~missing_paired_with
    )

    if unexpected_pairing.any():
        raise MetadataValidationError(
            "Single-end rows must not define pairing metadata for: "
            f"{_invalid_row_labels(manifest, unexpected_pairing)}"
        )

    indexed = manifest.set_index(
        "file_accession",
        drop=False,
    )

    for row in manifest.loc[paired_rows].itertuples(
        index=False
    ):
        mate_accession = _extract_file_accession(
            row.paired_with
        )

        if mate_accession is None:
            raise MetadataValidationError(
                "Could not extract a mate accession from "
                f"paired_with for {row.file_accession}."
            )

        if mate_accession not in indexed.index:
            raise MetadataValidationError(
                f"Mate {mate_accession} referenced by "
                f"{row.file_accession} is missing from the manifest."
            )

        mate = indexed.loc[mate_accession]

        expected_mate_end = (
            2 if int(row.paired_end) == 1 else 1
        )

        if int(mate["paired_end"]) != expected_mate_end:
            raise MetadataValidationError(
                f"Paired files {row.file_accession} and "
                f"{mate_accession} do not have opposite "
                "paired_end values."
            )

        reciprocal_accession = _extract_file_accession(
            mate["paired_with"]
        )

        if reciprocal_accession != row.file_accession:
            raise MetadataValidationError(
                f"Pairing between {row.file_accession} and "
                f"{mate_accession} is not reciprocal."
            )

        if (
            mate["experiment_accession"]
            != row.experiment_accession
        ):
            raise MetadataValidationError(
                f"Paired files {row.file_accession} and "
                f"{mate_accession} belong to different experiments."
            )

        if (
            mate["biological_replicates"]
            != row.biological_replicates
        ):
            raise MetadataValidationError(
                f"Paired files {row.file_accession} and "
                f"{mate_accession} belong to different "
                "biological replicates."
            )

        if (
            mate["technical_replicates"]
            != row.technical_replicates
        ):
            raise MetadataValidationError(
                f"Paired files {row.file_accession} and "
                f"{mate_accession} belong to different "
                "technical replicates."
            )


def _validate_experiment_consistency(
    manifest: pd.DataFrame,
) -> None:
    grouped = manifest.groupby(
        "experiment_accession",
        dropna=False,
    )

    for column in ("assay", "tissue", "target"):
        unique_counts = grouped[column].nunique(
            dropna=False
        )

        invalid_experiments = unique_counts[
            unique_counts > 1
        ].index.tolist()

        if invalid_experiments:
            raise MetadataValidationError(
                f"Each experiment must have exactly one {column}. "
                "Inconsistent experiments: "
                + ", ".join(map(str, invalid_experiments))
            )


def validate_manifest_dataframe(
    manifest: pd.DataFrame,
) -> pd.DataFrame:
    """
    Validate and normalize an ENCODE raw-FASTQ manifest.

    This function is useful for pytest because tests can pass
    synthetic DataFrames without writing temporary CSV files.
    """

    manifest = manifest.copy()
    manifest.columns = manifest.columns.str.strip()

    if manifest.empty:
        raise MetadataValidationError(
            "Manifest must not be empty."
        )

    _validate_required_columns(manifest)

    string_columns = manifest.select_dtypes(
        include=["object", "string"]
    ).columns

    for column in string_columns:
        manifest[column] = (
            manifest[column]
            .astype("string")
            .str.strip()
        )

    _validate_required_values(manifest)
    _validate_accessions(manifest)
    _validate_positive_integer_column(
        manifest,
        "read_length",
    )
    _validate_positive_integer_column(
        manifest,
        "file_size_bytes",
    )
    _validate_md5_checksums(manifest)
    _validate_urls(manifest)
    _validate_local_paths(manifest)
    _validate_run_types(manifest)
    _validate_pairing_metadata(manifest)
    _validate_experiment_consistency(manifest)

    return manifest


def validate_fastq_manifest(
    path: Path,
) -> pd.DataFrame:
    """Load, validate, and return a raw-FASTQ manifest."""

    manifest = load_manifest(path)
    return validate_manifest_dataframe(manifest)