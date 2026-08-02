from pathlib import Path

from src.validation.samplesheet import (
    validate_atacseq_samplesheet,
    validate_chipseq_samplesheet,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]

MANIFEST_PATH = (
    PROJECT_ROOT
    / "metadata"
    / "fastq_manifest.csv"
)

ATACSEQ_SAMPLESHEET = (
    PROJECT_ROOT
    / "config"
    / "samplesheets"
    / "atacseq_full.csv"
)

CHIPSEQ_SAMPLESHEET = (
    PROJECT_ROOT
    / "config"
    / "samplesheets"
    / "chipseq_full.csv"
)


def test_project_atacseq_samplesheet_is_valid() -> None:
    validate_atacseq_samplesheet(
        samplesheet_path=ATACSEQ_SAMPLESHEET,
        manifest_path=MANIFEST_PATH,
        project_root=PROJECT_ROOT,
        check_files=False,
    )


def test_project_chipseq_samplesheet_is_valid() -> None:
    validate_chipseq_samplesheet(
        samplesheet_path=CHIPSEQ_SAMPLESHEET,
        manifest_path=MANIFEST_PATH,
        project_root=PROJECT_ROOT,
        check_files=False,
    )