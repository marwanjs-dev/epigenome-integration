from __future__ import annotations

import gzip
import hashlib
from dataclasses import dataclass
from pathlib import Path


class DataValidationError(ValueError):
    """Raised when a sequencing data file fails validation."""


@dataclass(frozen=True, slots=True)
class FastqValidationResult:
    """Summary of a successful FASTQ validation."""

    path: Path
    size_bytes: int
    records_checked: int
    md5: str | None


def _validate_fastq_path(path: Path) -> None:
    """Validate that a path points to a supported compressed FASTQ file."""

    if not path.exists():
        raise FileNotFoundError(f"FASTQ file does not exist: {path}")

    if not path.is_file():
        raise DataValidationError(f"FASTQ path is not a file: {path}")

    valid_suffixes = (".fastq.gz", ".fq.gz")

    if not path.name.lower().endswith(valid_suffixes):
        raise DataValidationError(
            "FASTQ file must end with '.fastq.gz' or '.fq.gz': "
            f"{path}"
        )

    if path.stat().st_size == 0:
        raise DataValidationError(f"FASTQ file is empty: {path}")


def _validate_file_size(path: Path, expected_size_bytes: int) -> None:
    """Check that a file has the expected size in bytes."""

    if expected_size_bytes <= 0:
        raise ValueError("Expected file size must be greater than zero.")

    observed_size = path.stat().st_size

    if observed_size != expected_size_bytes:
        raise DataValidationError(
            f"File size mismatch for {path}: "
            f"expected {expected_size_bytes} bytes, "
            f"observed {observed_size} bytes."
        )


def _calculate_md5(
    path: Path,
    *,
    chunk_size: int = 1024 * 1024,
) -> str:
    """Calculate the MD5 checksum of a file."""

    if chunk_size <= 0:
        raise ValueError("Chunk size must be greater than zero.")

    digest = hashlib.md5()

    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)

    return digest.hexdigest()


def _validate_md5(path: Path, expected_md5: str) -> str:
    """Check that a file matches an expected MD5 checksum."""

    normalized_expected = expected_md5.strip().lower()

    if len(normalized_expected) != 32:
        raise ValueError(
            f"Expected MD5 must contain 32 hexadecimal characters: "
            f"{expected_md5!r}"
        )

    try:
        int(normalized_expected, 16)
    except ValueError as error:
        raise ValueError(
            f"Expected MD5 is not hexadecimal: {expected_md5!r}"
        ) from error

    observed_md5 = _calculate_md5(path)

    if observed_md5 != normalized_expected:
        raise DataValidationError(
            f"MD5 mismatch for {path}: "
            f"expected {normalized_expected}, "
            f"observed {observed_md5}."
        )

    return observed_md5


def _validate_gzip_integrity(
    path: Path,
    *,
    chunk_size: int = 1024 * 1024,
) -> None:
    """Read the complete gzip stream to detect corruption."""

    if chunk_size <= 0:
        raise ValueError("Chunk size must be greater than zero.")

    try:
        with gzip.open(path, "rb") as handle:
            while handle.read(chunk_size):
                pass
    except (gzip.BadGzipFile, EOFError, OSError) as error:
        raise DataValidationError(
            f"Invalid or corrupted gzip file: {path}"
        ) from error


def _validate_fastq_structure(
    path: Path,
    *,
    max_records: int | None = 1_000,
) -> int:
    """
    Validate FASTQ record structure.

    Each FASTQ record must contain:

    1. A header beginning with '@'
    2. A nucleotide sequence
    3. A separator beginning with '+'
    4. A quality string with the same length as the sequence

    Set max_records=None to validate every record.
    """

    if max_records is not None and max_records <= 0:
        raise ValueError("max_records must be positive or None.")

    records_checked = 0

    try:
        with gzip.open(
            path,
            mode="rt",
            encoding="ascii",
            errors="strict",
            newline="",
        ) as handle:
            while max_records is None or records_checked < max_records:
                header = handle.readline()

                if header == "":
                    break

                sequence = handle.readline()
                separator = handle.readline()
                quality = handle.readline()

                record_number = records_checked + 1

                if "" in (sequence, separator, quality):
                    raise DataValidationError(
                        f"Incomplete FASTQ record {record_number} "
                        f"in {path}."
                    )

                header = header.rstrip("\r\n")
                sequence = sequence.rstrip("\r\n")
                separator = separator.rstrip("\r\n")
                quality = quality.rstrip("\r\n")

                if not header.startswith("@"):
                    raise DataValidationError(
                        f"FASTQ record {record_number} in {path} "
                        "has a header that does not begin with '@'."
                    )

                if not sequence:
                    raise DataValidationError(
                        f"FASTQ record {record_number} in {path} "
                        "has an empty sequence."
                    )

                if not separator.startswith("+"):
                    raise DataValidationError(
                        f"FASTQ record {record_number} in {path} "
                        "has a separator that does not begin with '+'."
                    )

                if len(sequence) != len(quality):
                    raise DataValidationError(
                        f"Sequence and quality lengths differ in "
                        f"FASTQ record {record_number} in {path}: "
                        f"{len(sequence)} != {len(quality)}."
                    )

                records_checked += 1

    except UnicodeDecodeError as error:
        raise DataValidationError(
            f"FASTQ file contains invalid text encoding: {path}"
        ) from error
    except (gzip.BadGzipFile, EOFError, OSError) as error:
        raise DataValidationError(
            f"Could not read compressed FASTQ file: {path}"
        ) from error

    if records_checked == 0:
        raise DataValidationError(
            f"FASTQ file contains no records: {path}"
        )

    return records_checked


def validate_fastq_file(
    path: Path,
    *,
    expected_size_bytes: int | None = None,
    expected_md5: str | None = None,
    check_gzip_integrity: bool = True,
    max_records: int | None = 1_000,
) -> FastqValidationResult:
    """Run all requested validations for one compressed FASTQ file."""

    path = Path(path)

    _validate_fastq_path(path)

    if expected_size_bytes is not None:
        _validate_file_size(path, expected_size_bytes)
    
    if check_gzip_integrity:
        _validate_gzip_integrity(path)

    records_checked = _validate_fastq_structure(
        path,
        max_records=max_records,
    )

    observed_md5 = None

    if expected_md5 is not None:
        observed_md5 = _validate_md5(path, expected_md5)

    return FastqValidationResult(
        path=path,
        size_bytes=path.stat().st_size,
        records_checked=records_checked,
        md5=observed_md5,
    )