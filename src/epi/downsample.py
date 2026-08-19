"""Reduce the FASTQ files an nf-core sample sheet points at, using SeqKit.

The full ENCODE libraries do not fit on a laptop, so the pilot and analysis
sample sheets reference downsampled copies produced here::

    python -m epi.downsample --help
"""

from __future__ import annotations

import argparse
import csv
import io
import shutil
import subprocess
from pathlib import Path


class DownsamplingError(RuntimeError):
    """Raised when FASTQ downsampling fails."""


FASTQ_COLUMNS = ("fastq_1", "fastq_2")


def _check_seqkit() -> None:
    """Verify that SeqKit and the sample2 command are available."""

    executable = shutil.which("seqkit")

    if executable is None:
        raise DownsamplingError(
            "SeqKit is not installed or is not available on PATH."
        )

    result = subprocess.run(
        ["seqkit", "sample2", "--help"],
        capture_output=True,
        text=True,
        check=False,
    )

    if result.returncode != 0:
        raise DownsamplingError(
            "The installed SeqKit version does not support "
            "'seqkit sample2'."
        )


def _read_samplesheet(
    samplesheet_path: Path,
) -> tuple[list[str], list[dict[str, str]]]:
    """Read an nf-core samplesheet."""

    if not samplesheet_path.is_file():
        raise FileNotFoundError(
            f"Samplesheet does not exist: {samplesheet_path}"
        )

    with samplesheet_path.open(
        mode="r",
        encoding="utf-8-sig",
        newline="",
    ) as handle:
        reader = csv.DictReader(handle)

        if reader.fieldnames is None:
            raise DownsamplingError(
                f"Samplesheet has no header: {samplesheet_path}"
            )

        fieldnames = list(reader.fieldnames)
        rows = list(reader)

    if not rows:
        raise DownsamplingError(
            f"Samplesheet has no sample rows: {samplesheet_path}"
        )

    missing_columns = set(FASTQ_COLUMNS) - set(fieldnames)

    if missing_columns:
        raise DownsamplingError(
            "Samplesheet is missing FASTQ columns: "
            + ", ".join(sorted(missing_columns))
        )

    return fieldnames, rows


def _resolve_fastq_path(
    value: str,
    project_root: Path,
) -> Path:
    """Resolve a project-relative FASTQ path."""

    path = Path(value)

    if path.is_absolute():
        raise DownsamplingError(
            f"FASTQ path must be project-relative: {value}"
        )

    resolved = (project_root / path).resolve()

    if not resolved.is_file():
        raise FileNotFoundError(
            f"FASTQ file does not exist: {resolved}"
        )

    if not resolved.name.lower().endswith(
        (".fastq.gz", ".fq.gz")
    ):
        raise DownsamplingError(
            f"Unsupported FASTQ filename: {resolved}"
        )

    return resolved


def _count_records(path: Path) -> int:
    """Count FASTQ records using SeqKit."""

    result = subprocess.run(
        ["seqkit", "stats", "-T", str(path)],
        capture_output=True,
        text=True,
        check=False,
    )

    if result.returncode != 0:
        raise DownsamplingError(
            f"Could not count records in {path}:\n"
            f"{result.stderr}"
        )

    reader = csv.DictReader(
        io.StringIO(result.stdout),
        delimiter="\t",
    )

    row = next(reader, None)

    if row is None or "num_seqs" not in row:
        raise DownsamplingError(
            f"Could not parse SeqKit statistics for {path}."
        )

    try:
        return int(row["num_seqs"])
    except ValueError as error:
        raise DownsamplingError(
            f"Invalid record count returned for {path}: "
            f"{row['num_seqs']!r}"
        ) from error


def _downsample_fastq(
    input_path: Path,
    output_path: Path,
    *,
    reads: int,
    seed: int,
    overwrite: bool,
) -> None:
    """Downsample one FASTQ to an exact number of records."""

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    if output_path.exists():
        existing_count = _count_records(output_path)

        if existing_count == reads and not overwrite:
            print(
                f"Already complete: {output_path} "
                f"({existing_count:,} reads)"
            )
            return

        if not overwrite:
            raise DownsamplingError(
                f"Output already exists with {existing_count:,} "
                f"reads instead of {reads:,}: {output_path}"
            )

        output_path.unlink()

    temporary_path = output_path.parent / (
        f".{output_path.name}.tmp.fastq.gz"
    )

    temporary_path.unlink(missing_ok=True)

    print(
        f"Downsampling {input_path.name} "
        f"to {reads:,} reads..."
    )

    result = subprocess.run(
        [
            "seqkit",
            "sample2",
            "--two-pass",
            "--number",
            str(reads),
            "--rand-seed",
            str(seed),
            str(input_path),
            "--out-file",
            str(temporary_path),
        ],
        check=False,
    )

    if result.returncode != 0:
        temporary_path.unlink(missing_ok=True)

        raise DownsamplingError(
            f"SeqKit failed while processing {input_path}."
        )

    observed_count = _count_records(temporary_path)

    if observed_count != reads:
        temporary_path.unlink(missing_ok=True)

        raise DownsamplingError(
            f"Incorrect output count for {input_path}: "
            f"expected {reads:,}, observed {observed_count:,}."
        )

    temporary_path.replace(output_path)


def _relative_output_path(
    path: Path,
    project_root: Path,
) -> str:
    """Return a portable project-relative output path."""

    try:
        relative = path.resolve().relative_to(
            project_root.resolve()
        )
    except ValueError as error:
        raise DownsamplingError(
            f"Output is outside the project directory: {path}"
        ) from error

    return relative.as_posix()


def downsample_samplesheet(
    *,
    input_samplesheet: Path,
    output_samplesheet: Path,
    output_directory: Path,
    project_root: Path,
    reads: int,
    seed: int,
    overwrite: bool,
) -> None:
    """Downsample all FASTQs referenced by one samplesheet."""

    if reads <= 0:
        raise ValueError("reads must be greater than zero.")

    _check_seqkit()

    project_root = project_root.resolve()

    fieldnames, rows = _read_samplesheet(
        input_samplesheet
    )

    output_directory = (
        project_root / output_directory
    ).resolve()

    output_samplesheet = (
        project_root / output_samplesheet
    ).resolve()

    record_counts: dict[Path, int] = {}
    generated_paths: dict[Path, str] = {}
    output_rows: list[dict[str, str]] = []

    for row_number, row in enumerate(rows, start=2):
        input_fastq_1 = _resolve_fastq_path(
            row["fastq_1"],
            project_root,
        )

        input_fastq_2 = None

        if row["fastq_2"]:
            input_fastq_2 = _resolve_fastq_path(
                row["fastq_2"],
                project_root,
            )

        for fastq_path in (
            input_fastq_1,
            input_fastq_2,
        ):
            if fastq_path is None:
                continue

            if fastq_path not in record_counts:
                print(f"Counting reads: {fastq_path.name}")
                record_counts[fastq_path] = _count_records(
                    fastq_path
                )

            if record_counts[fastq_path] < reads:
                raise DownsamplingError(
                    f"{fastq_path} contains only "
                    f"{record_counts[fastq_path]:,} reads, but "
                    f"{reads:,} were requested."
                )

        if input_fastq_2 is not None:
            r1_count = record_counts[input_fastq_1]
            r2_count = record_counts[input_fastq_2]

            if r1_count != r2_count:
                raise DownsamplingError(
                    f"Paired FASTQs on samplesheet row "
                    f"{row_number} have different read counts: "
                    f"{input_fastq_1.name}={r1_count:,}, "
                    f"{input_fastq_2.name}={r2_count:,}."
                )

        updated_row = dict(row)

        for column, input_path in (
            ("fastq_1", input_fastq_1),
            ("fastq_2", input_fastq_2),
        ):
            if input_path is None:
                updated_row[column] = ""
                continue

            if input_path not in generated_paths:
                output_path = (
                    output_directory / input_path.name
                )

                _downsample_fastq(
                    input_path,
                    output_path,
                    reads=reads,
                    seed=seed,
                    overwrite=overwrite,
                )

                generated_paths[input_path] = (
                    _relative_output_path(
                        output_path,
                        project_root,
                    )
                )

            updated_row[column] = generated_paths[
                input_path
            ]

        output_rows.append(updated_row)

    output_samplesheet.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output_samplesheet.open(
        mode="w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
        )

        writer.writeheader()
        writer.writerows(output_rows)

    print()
    print(f"Created: {output_samplesheet}")
    print(
        f"Generated {len(generated_paths)} "
        "downsampled FASTQ files."
    )


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description=(
            "Downsample FASTQs referenced by an nf-core "
            "samplesheet."
        )
    )

    parser.add_argument(
        "--input-samplesheet",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--output-samplesheet",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--output-directory",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--reads",
        type=int,
        required=True,
        help="Number of reads or read pairs per samplesheet row.",
    )

    parser.add_argument(
        "--seed",
        type=int,
        default=42,
    )

    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path.cwd(),
    )

    parser.add_argument(
        "--overwrite",
        action="store_true",
    )

    return parser.parse_args()


def main() -> None:
    """Command-line entry point."""

    args = parse_args()

    downsample_samplesheet(
        input_samplesheet=args.input_samplesheet,
        output_samplesheet=args.output_samplesheet,
        output_directory=args.output_directory,
        project_root=args.project_root,
        reads=args.reads,
        seed=args.seed,
        overwrite=args.overwrite,
    )


if __name__ == "__main__":
    main()