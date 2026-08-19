from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


class SamplesheetValidationError(ValueError):
    """Raised when an nf-core samplesheet is invalid."""


ATACSEQ_COLUMNS = [
    "sample",
    "fastq_1",
    "fastq_2",
    "replicate",
]

CHIPSEQ_COLUMNS = [
    "sample",
    "fastq_1",
    "fastq_2",
    "replicate",
    "antibody",
    "control",
    "control_replicate",
]

FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz")
ENCFF_PATTERN = re.compile(r"ENCFF[A-Z0-9]{6}")
WINDOWS_ABSOLUTE_PATH = re.compile(r"^[A-Za-z]:[\\/]")


def _read_csv(path: Path, *, description: str) -> pd.DataFrame:
    """Read a CSV file as strings."""

    path = Path(path)

    if not path.is_file():
        raise FileNotFoundError(f"{description} does not exist: {path}")

    try:
        table = pd.read_csv(
            path,
            dtype=str,
            keep_default_na=False,
        )
    except pd.errors.EmptyDataError as error:
        raise SamplesheetValidationError(
            f"{description} is empty: {path}"
        ) from error
    except pd.errors.ParserError as error:
        raise SamplesheetValidationError(
            f"{description} is not a valid CSV: {path}"
        ) from error

    table.columns = table.columns.str.strip()

    for column in table.columns:
        table[column] = table[column].str.strip()

    if table.empty:
        raise SamplesheetValidationError(
            f"{description} contains no rows: {path}"
        )

    return table


def _validate_columns(
    samplesheet: pd.DataFrame,
    expected_columns: list[str],
) -> None:
    """Require the exact nf-core header and column order."""

    observed_columns = samplesheet.columns.tolist()

    if observed_columns != expected_columns:
        raise SamplesheetValidationError(
            "Invalid samplesheet columns.\n"
            f"Expected: {expected_columns}\n"
            f"Observed: {observed_columns}"
        )


def _load_manifest_accessions(manifest_path: Path) -> set[str]:
    """Load all ENCODE file accessions from the committed manifest."""

    manifest = _read_csv(
        manifest_path,
        description="FASTQ manifest",
    )

    if "file_accession" not in manifest.columns:
        raise SamplesheetValidationError(
            "FASTQ manifest is missing 'file_accession'."
        )

    accessions = set(
        manifest["file_accession"]
        .loc[manifest["file_accession"].ne("")]
        .tolist()
    )

    if not accessions:
        raise SamplesheetValidationError(
            "FASTQ manifest contains no file accessions."
        )

    return accessions


def _extract_accession(path: str) -> str:
    """Extract an ENCFF accession from a FASTQ path."""

    match = ENCFF_PATTERN.search(path)

    if match is None:
        raise SamplesheetValidationError(
            f"FASTQ path does not contain an ENCFF accession: {path}"
        )

    return match.group(0)


def _is_absolute_path(path: str) -> bool:
    """Return whether a path is absolute on Linux or Windows."""

    return (
        Path(path).is_absolute()
        or WINDOWS_ABSOLUTE_PATH.match(path) is not None
    )


def _validate_replicates(samplesheet: pd.DataFrame) -> None:
    """Validate positive and consecutive biological replicate numbers."""

    numeric = pd.to_numeric(
        samplesheet["replicate"],
        errors="coerce",
    )

    invalid = (
        numeric.isna()
        | numeric.le(0)
        | numeric.mod(1).ne(0)
    )

    if invalid.any():
        samples = samplesheet.loc[invalid, "sample"].tolist()

        raise SamplesheetValidationError(
            "Replicate values must be positive integers for: "
            + ", ".join(samples)
        )

    samplesheet["replicate"] = numeric.astype(int)

    for sample, group in samplesheet.groupby("sample"):
        observed = sorted(set(group["replicate"]))
        expected = list(range(1, max(observed) + 1))

        if observed != expected:
            raise SamplesheetValidationError(
                f"Replicates for {sample!r} must begin at 1 and "
                f"be consecutive. Observed: {observed}"
            )


def _validate_fastq_paths(
    samplesheet: pd.DataFrame,
    *,
    manifest_accessions: set[str],
    project_root: Path,
    check_files: bool,
) -> None:
    """Validate FASTQ path syntax, uniqueness, and manifest membership."""

    all_paths: list[str] = []

    for row_number, row in samplesheet.iterrows():
        fastq_1 = row["fastq_1"]
        fastq_2 = row["fastq_2"]

        if fastq_1 == "":
            raise SamplesheetValidationError(
                f"Row {row_number + 2} has an empty fastq_1."
            )

        for column, value in (
            ("fastq_1", fastq_1),
            ("fastq_2", fastq_2),
        ):
            if value == "":
                continue

            if _is_absolute_path(value):
                raise SamplesheetValidationError(
                    f"{column} must be project-relative, not absolute: "
                    f"{value}"
                )

            if not value.lower().endswith(FASTQ_SUFFIXES):
                raise SamplesheetValidationError(
                    f"Invalid FASTQ filename in {column}: {value}"
                )

            accession = _extract_accession(value)

            if accession not in manifest_accessions:
                raise SamplesheetValidationError(
                    f"{accession} is referenced by the samplesheet "
                    "but is missing from the FASTQ manifest."
                )

            if check_files:
                resolved_path = project_root / value

                if not resolved_path.is_file():
                    raise SamplesheetValidationError(
                        f"FASTQ file does not exist: {resolved_path}"
                    )

            all_paths.append(value)

    path_series = pd.Series(all_paths, dtype="string")
    duplicated = path_series[path_series.duplicated(keep=False)]

    if not duplicated.empty:
        duplicate_paths = sorted(duplicated.unique())

        raise SamplesheetValidationError(
            "FASTQ paths are used more than once: "
            + ", ".join(duplicate_paths)
        )


def _validate_common_fields(
    samplesheet: pd.DataFrame,
    *,
    manifest_accessions: set[str],
    project_root: Path,
    check_files: bool,
) -> None:
    """Validate fields shared by ATAC-seq and ChIP-seq."""

    empty_samples = samplesheet["sample"].eq("")

    if empty_samples.any():
        rows = (samplesheet.index[empty_samples] + 2).tolist()

        raise SamplesheetValidationError(
            f"Missing sample names on CSV rows: {rows}"
        )

    _validate_replicates(samplesheet)

    _validate_fastq_paths(
        samplesheet,
        manifest_accessions=manifest_accessions,
        project_root=project_root,
        check_files=check_files,
    )

    samplesheet["_paired"] = samplesheet["fastq_2"].ne("")

    layout_counts = (
        samplesheet.groupby(["sample", "replicate"])["_paired"]
        .nunique()
    )

    inconsistent = layout_counts[layout_counts > 1]

    if not inconsistent.empty:
        groups = [
            f"{sample} replicate {replicate}"
            for sample, replicate in inconsistent.index
        ]

        raise SamplesheetValidationError(
            "Technical runs mix single-end and paired-end data for: "
            + ", ".join(groups)
        )

    samplesheet.drop(columns="_paired", inplace=True)


def validate_atacseq_samplesheet(
    samplesheet_path: Path,
    manifest_path: Path,
    *,
    project_root: Path | None = None,
    check_files: bool = False,
) -> pd.DataFrame:
    """Validate an nf-core/atacseq samplesheet."""

    samplesheet_path = Path(samplesheet_path)
    manifest_path = Path(manifest_path)

    if project_root is None:
        project_root = manifest_path.resolve().parent.parent

    samplesheet = _read_csv(
        samplesheet_path,
        description="ATAC-seq samplesheet",
    )

    _validate_columns(samplesheet, ATACSEQ_COLUMNS)

    manifest_accessions = _load_manifest_accessions(manifest_path)

    _validate_common_fields(
        samplesheet,
        manifest_accessions=manifest_accessions,
        project_root=project_root,
        check_files=check_files,
    )

    return samplesheet


def _validate_chipseq_controls(
    samplesheet: pd.DataFrame,
) -> None:
    """Validate ChIP antibody and input-control relationships."""

    control_rows = samplesheet["antibody"].eq("")
    ip_rows = ~control_rows

    mixed_sample_types = (
        samplesheet.assign(is_control=control_rows)
        .groupby("sample")["is_control"]
        .nunique()
    )

    mixed_sample_types = mixed_sample_types[
        mixed_sample_types > 1
    ]

    if not mixed_sample_types.empty:
        raise SamplesheetValidationError(
            "A sample cannot be both an IP and a control: "
            + ", ".join(mixed_sample_types.index)
        )

    invalid_controls = control_rows & (
        samplesheet["control"].ne("")
        | samplesheet["control_replicate"].ne("")
    )

    if invalid_controls.any():
        samples = samplesheet.loc[
            invalid_controls,
            "sample",
        ].unique()

        raise SamplesheetValidationError(
            "Control samples must have empty control fields: "
            + ", ".join(samples)
        )

    missing_ip_controls = ip_rows & (
        samplesheet["control"].eq("")
        | samplesheet["control_replicate"].eq("")
    )

    if missing_ip_controls.any():
        samples = samplesheet.loc[
            missing_ip_controls,
            "sample",
        ].unique()

        raise SamplesheetValidationError(
            "IP samples must define control and control_replicate: "
            + ", ".join(samples)
        )

    control_replicates = pd.to_numeric(
        samplesheet.loc[ip_rows, "control_replicate"],
        errors="coerce",
    )

    invalid_control_replicates = (
        control_replicates.isna()
        | control_replicates.le(0)
        | control_replicates.mod(1).ne(0)
    )

    if invalid_control_replicates.any():
        raise SamplesheetValidationError(
            "control_replicate must contain positive integers "
            "for all IP samples."
        )

    available_controls = {
        (row.sample, int(row.replicate))
        for row in samplesheet.loc[control_rows].itertuples(
            index=False
        )
    }

    for row in samplesheet.loc[ip_rows].itertuples(index=False):
        control_key = (
            row.control,
            int(row.control_replicate),
        )

        if control_key not in available_controls:
            raise SamplesheetValidationError(
                f"Sample {row.sample!r} references missing control "
                f"{row.control!r}, replicate "
                f"{row.control_replicate}."
            )

        if row.sample == row.control:
            raise SamplesheetValidationError(
                f"Sample {row.sample!r} cannot control itself."
            )


def validate_chipseq_samplesheet(
    samplesheet_path: Path,
    manifest_path: Path,
    *,
    project_root: Path | None = None,
    check_files: bool = False,
) -> pd.DataFrame:
    """Validate an nf-core/chipseq samplesheet."""

    samplesheet_path = Path(samplesheet_path)
    manifest_path = Path(manifest_path)

    if project_root is None:
        project_root = manifest_path.resolve().parent.parent

    samplesheet = _read_csv(
        samplesheet_path,
        description="ChIP-seq samplesheet",
    )

    _validate_columns(samplesheet, CHIPSEQ_COLUMNS)

    manifest_accessions = _load_manifest_accessions(manifest_path)

    _validate_common_fields(
        samplesheet,
        manifest_accessions=manifest_accessions,
        project_root=project_root,
        check_files=check_files,
    )

    _validate_chipseq_controls(samplesheet)

    return samplesheet