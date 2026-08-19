"""The generated nf-core sample sheets stay consistent with the ENCODE manifest."""

from __future__ import annotations

import pandas as pd
import pytest

from epi.validation.metadata import _validate_local_paths, validate_fastq_manifest
from epi.validation.samplesheet import (
    validate_atacseq_samplesheet,
    validate_chipseq_samplesheet,
)

from conftest import PROJECT_ROOT

MANIFEST = PROJECT_ROOT / "metadata" / "fastq_manifest.csv"
SAMPLESHEETS = PROJECT_ROOT / "config" / "samplesheets"


@pytest.mark.parametrize(
    ("name", "validate"),
    [
        ("atacseq_full.csv", validate_atacseq_samplesheet),
        ("atacseq_pilot.csv", validate_atacseq_samplesheet),
        ("atacseq_analysis.csv", validate_atacseq_samplesheet),
        ("chipseq_full.csv", validate_chipseq_samplesheet),
        ("chipseq_pilot.csv", validate_chipseq_samplesheet),
        ("chipseq_analysis.csv", validate_chipseq_samplesheet),
    ],
)
def test_samplesheet_is_valid(name, validate):
    path = SAMPLESHEETS / name

    if not path.exists():
        pytest.skip(f"{name} has not been generated")

    validate(
        samplesheet_path=path,
        manifest_path=MANIFEST,
        project_root=PROJECT_ROOT,
        check_files=False,
    )


def test_project_manifest_is_valid():
    if not MANIFEST.exists():
        pytest.skip("the manifest has not been generated")

    validate_fastq_manifest(MANIFEST)


@pytest.mark.parametrize(
    "local_path",
    [
        r"E:\project\data\raw\atac\ENCFF958YUR.fastq.gz",
        "/home/me/project/data/raw/atac/ENCFF958YUR.fastq.gz",
    ],
)
def test_local_paths_are_checked_on_any_platform(local_path):
    """A manifest written on Windows must still validate on Linux, and back."""

    manifest = pd.DataFrame(
        {"file_accession": ["ENCFF958YUR"], "local_path": [local_path]}
    )

    _validate_local_paths(manifest)  # must not raise
