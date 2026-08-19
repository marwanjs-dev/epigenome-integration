"""Shared fixtures.

Unit tests build tiny synthetic tables so they run in milliseconds and fail
with readable numbers. The regression tests in ``test_regression.py`` use the
real result tables instead, and skip themselves when those are not present.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from epi.config import Config, Contrast, Promoter
from epi.tables import peak_columns

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RESULTS = PROJECT_ROOT / "results"


@pytest.fixture
def contrast() -> Contrast:
    return Contrast(reference="liver", treatment="kidney")


@pytest.fixture
def promoter() -> Promoter:
    return Promoter(upstream=500, downstream=1500)


@pytest.fixture
def config() -> Config:
    return Config.load(PROJECT_ROOT / "config" / "config.yaml")


def make_pair(
    atac_peak_id: str,
    mark_peak_id: str,
    atac_log2fc: float,
    mark_log2fc: float,
    chromosome: str = "1",
    atac_span: tuple[int, int] = (1000, 2000),
    mark_span: tuple[int, int] = (1500, 2500),
) -> dict[str, object]:
    """Build one row of a bedtools overlap table."""

    row: dict[str, object] = {}

    for prefix, peak_id, span, log2fc in (
        ("atac", atac_peak_id, atac_span, atac_log2fc),
        ("h3k27ac", mark_peak_id, mark_span, mark_log2fc),
    ):
        start, end = span
        row.update(
            dict(
                zip(
                    peak_columns(prefix),
                    [
                        chromosome,
                        start,
                        end,
                        peak_id,
                        100.0,
                        log2fc,
                        0.5,
                        log2fc / 0.5,
                        0.001,
                        0.01,
                    ],
                )
            )
        )

    return row


@pytest.fixture
def overlap_pairs() -> pd.DataFrame:
    """Four ATAC peaks covering every regulatory pattern the code can emit."""

    return pd.DataFrame(
        [
            # Both signals up in kidney.
            make_pair("atac_1", "mark_1", 2.0, 1.5),
            # Both signals up in liver.
            make_pair("atac_2", "mark_2", -2.0, -1.0, chromosome="2"),
            # Accessibility up in kidney, the mark up in liver.
            make_pair("atac_3", "mark_3", 1.0, -1.0, chromosome="3"),
            # One ATAC peak whose two partners disagree.
            make_pair("atac_4", "mark_4", 1.0, 2.0, chromosome="4"),
            make_pair("atac_4", "mark_5", 1.0, -3.0, chromosome="4"),
        ]
    )


@pytest.fixture
def tss_table() -> pd.DataFrame:
    """Two genes on chromosome 1: one on each strand."""

    return pd.DataFrame(
        [
            {
                "chromosome": "1",
                "tss_start": 999,
                "tss_end": 1000,
                "gene_id": "ENSG_PLUS",
                "gene_name": "Aaa",
                "transcript_id": "ENST_PLUS",
                "strand": "+",
                "gene_biotype": "protein_coding",
                "transcript_biotype": "protein_coding",
            },
            {
                "chromosome": "1",
                "tss_start": 49999,
                "tss_end": 50000,
                "gene_id": "ENSG_MINUS",
                "gene_name": "Bbb",
                "transcript_id": "ENST_MINUS",
                "strand": "-",
                "gene_biotype": "protein_coding",
                "transcript_biotype": "protein_coding",
            },
        ]
    )


def integrated_peak(
    peak_id: str,
    start: int,
    end: int,
    regulatory_class: str = "kidney_coordinated",
    atac_log2fc: float = 1.0,
    mark_log2fc: float = 1.0,
    chromosome: str = "1",
) -> dict[str, object]:
    """Build one row of the collapsed, pre-annotation peak table."""

    return {
        "chromosome": chromosome,
        "start": start,
        "end": end,
        "atac_peak_id": peak_id,
        "atac_log2fc": atac_log2fc,
        "atac_padj": 0.001,
        "regulatory_class": regulatory_class,
        "h3k27ac_peak_count": 1,
        "mean_h3k27ac_log2fc": mark_log2fc,
        "max_h3k27ac_abs_log2fc": abs(mark_log2fc),
        "max_overlap_bp": 100,
    }
