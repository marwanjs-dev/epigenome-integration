from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


class SamplesheetBuildError(ValueError):
    """Raised when nf-core samplesheets cannot be generated."""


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

ENCFF_PATTERN = re.compile(r"ENCFF[A-Z0-9]{6}")


def _extract_accession(value: str) -> str:
    """Extract an ENCFF accession from an ENCODE path or URL."""

    match = ENCFF_PATTERN.search(value)

    if match is None:
        raise SamplesheetBuildError(
            f"Could not find an ENCFF accession in {value!r}."
        )

    return match.group(0)


def _make_relative_path(
    value: str,
    project_root: Path,
) -> str:
    """Convert a FASTQ path into a path relative to the project root."""

    path = Path(value)

    if path.is_absolute():
        absolute_path = path.resolve()
    else:
        absolute_path = (project_root / path).resolve()

    try:
        relative_path = absolute_path.relative_to(project_root)
    except ValueError as error:
        raise SamplesheetBuildError(
            f"FASTQ file is outside the project directory: {value}"
        ) from error

    return relative_path.as_posix()


def _load_inputs(
    manifest_path: Path,
    design_path: Path,
) -> pd.DataFrame:
    """Read and combine the ENCODE manifest and experiment design."""

    manifest = pd.read_csv(
        manifest_path,
        dtype=str,
        keep_default_na=False,
    )

    design = pd.read_csv(
        design_path,
        dtype=str,
        keep_default_na=False,
    )

    required_manifest_columns = {
        "experiment_accession",
        "file_accession",
        "biological_replicates",
        "run_type",
        "paired_end",
        "paired_with",
        "local_path",
    }

    required_design_columns = {
        "experiment_accession",
        "sample",
        "pipeline",
        "antibody",
        "control",
    }

    missing_manifest = required_manifest_columns - set(manifest.columns)
    missing_design = required_design_columns - set(design.columns)

    if missing_manifest:
        raise SamplesheetBuildError(
            "Manifest is missing columns: "
            + ", ".join(sorted(missing_manifest))
        )

    if missing_design:
        raise SamplesheetBuildError(
            "Experiment design is missing columns: "
            + ", ".join(sorted(missing_design))
        )

    unknown_experiments = (
        set(manifest["experiment_accession"])
        - set(design["experiment_accession"])
    )

    if unknown_experiments:
        raise SamplesheetBuildError(
            "Experiments missing from experiment design: "
            + ", ".join(sorted(unknown_experiments))
        )

    combined = manifest.merge(
        design,
        on="experiment_accession",
        how="left",
        validate="many_to_one",
    )

    try:
        combined["replicate"] = pd.to_numeric(
            combined["biological_replicates"],
            errors="raise",
        ).astype(int)
    except (TypeError, ValueError) as error:
        raise SamplesheetBuildError(
            "Biological replicate values must be integers."
        ) from error

    return combined


def _create_fastq_rows(
    combined: pd.DataFrame,
    project_root: Path,
) -> pd.DataFrame:
    """Convert one-FASTQ-per-row metadata into nf-core sample rows."""

    by_accession = combined.set_index(
        "file_accession",
        drop=False,
        verify_integrity=True,
    )

    output_rows: list[dict[str, object]] = []

    for row in combined.itertuples(index=False):
        run_type = row.run_type.strip().lower()

        if run_type == "single-ended":
            output_rows.append(
                {
                    "sample": row.sample,
                    "pipeline": row.pipeline,
                    "fastq_1": _make_relative_path(
                        row.local_path,
                        project_root,
                    ),
                    "fastq_2": "",
                    "replicate": row.replicate,
                    "antibody": row.antibody,
                    "control": row.control,
                }
            )
            continue

        if run_type != "paired-ended":
            raise SamplesheetBuildError(
                f"Unsupported run type for {row.file_accession}: "
                f"{row.run_type!r}"
            )

        try:
            paired_end = int(row.paired_end)
        except ValueError as error:
            raise SamplesheetBuildError(
                f"Invalid paired_end for {row.file_accession}: "
                f"{row.paired_end!r}"
            ) from error

        # R2 will be added while processing its R1 row.
        if paired_end == 2:
            continue

        if paired_end != 1:
            raise SamplesheetBuildError(
                f"paired_end must be 1 or 2 for "
                f"{row.file_accession}."
            )

        mate_accession = _extract_accession(row.paired_with)

        if mate_accession not in by_accession.index:
            raise SamplesheetBuildError(
                f"Mate {mate_accession} for {row.file_accession} "
                "is missing from the manifest."
            )

        mate = by_accession.loc[mate_accession]

        if mate["paired_end"] != "2":
            raise SamplesheetBuildError(
                f"Mate {mate_accession} is not marked as R2."
            )

        if mate["experiment_accession"] != row.experiment_accession:
            raise SamplesheetBuildError(
                f"{row.file_accession} and {mate_accession} "
                "belong to different experiments."
            )

        if (
            mate["biological_replicates"]
            != row.biological_replicates
        ):
            raise SamplesheetBuildError(
                f"{row.file_accession} and {mate_accession} "
                "belong to different biological replicates."
            )

        output_rows.append(
            {
                "sample": row.sample,
                "pipeline": row.pipeline,
                "fastq_1": _make_relative_path(
                    row.local_path,
                    project_root,
                ),
                "fastq_2": _make_relative_path(
                    mate["local_path"],
                    project_root,
                ),
                "replicate": row.replicate,
                "antibody": row.antibody,
                "control": row.control,
            }
        )

    rows = pd.DataFrame(output_rows)

    if rows.empty:
        raise SamplesheetBuildError(
            "No samplesheet rows were generated."
        )

    return rows


def _assign_control_replicates(
    chipseq: pd.DataFrame,
) -> pd.DataFrame:
    """Assign matching control replicate numbers to ChIP samples."""

    chipseq = chipseq.copy()

    available_replicates = {
        sample: set(group["replicate"])
        for sample, group in chipseq.groupby("sample")
    }

    control_replicates: list[int | str] = []

    for row in chipseq.itertuples(index=False):
        if row.control == "":
            control_replicates.append("")
            continue

        replicates = available_replicates.get(row.control)

        if not replicates:
            raise SamplesheetBuildError(
                f"Control {row.control!r} referenced by "
                f"{row.sample!r} does not exist."
            )

        if row.replicate in replicates:
            control_replicates.append(row.replicate)
        elif len(replicates) == 1:
            control_replicates.append(next(iter(replicates)))
        else:
            raise SamplesheetBuildError(
                f"Cannot choose a control replicate for "
                f"{row.sample!r} replicate {row.replicate}."
            )

    chipseq["control_replicate"] = control_replicates

    return chipseq


def build_samplesheets(
    manifest_path: Path,
    design_path: Path,
    output_directory: Path,
) -> tuple[Path, Path]:
    """Generate nf-core ATAC-seq and ChIP-seq samplesheets."""

    manifest_path = manifest_path.resolve()
    design_path = design_path.resolve()

    # The manifest is stored in <project_root>/metadata/.
    project_root = manifest_path.parent.parent

    combined = _load_inputs(
        manifest_path=manifest_path,
        design_path=design_path,
    )

    rows = _create_fastq_rows(
        combined=combined,
        project_root=project_root,
    )

    atacseq = (
        rows.loc[
            rows["pipeline"].eq("atacseq"),
            ATACSEQ_COLUMNS,
        ]
        .sort_values(
            ["sample", "replicate", "fastq_1"]
        )
        .reset_index(drop=True)
    )

    chipseq = rows.loc[
        rows["pipeline"].eq("chipseq")
    ].copy()

    chipseq = _assign_control_replicates(chipseq)

    chipseq = (
        chipseq[CHIPSEQ_COLUMNS]
        .sort_values(
            ["sample", "replicate", "fastq_1"]
        )
        .reset_index(drop=True)
    )

    if atacseq.empty:
        raise SamplesheetBuildError(
            "No ATAC-seq samples were generated."
        )

    if chipseq.empty:
        raise SamplesheetBuildError(
            "No ChIP-seq samples were generated."
        )

    output_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    atacseq_path = output_directory / "atacseq_full.csv"
    chipseq_path = output_directory / "chipseq_full.csv"

    atacseq.to_csv(atacseq_path, index=False)
    chipseq.to_csv(chipseq_path, index=False)

    return atacseq_path, chipseq_path


def main() -> None:
    """Generate both samplesheets using the project defaults."""

    atacseq_path, chipseq_path = build_samplesheets(
        manifest_path=Path("metadata/fastq_manifest.csv"),
        design_path=Path("config/experiment_design.csv"),
        output_directory=Path("config/samplesheets"),
    )

    print(f"Created {atacseq_path}")
    print(f"Created {chipseq_path}")


if __name__ == "__main__":
    main()