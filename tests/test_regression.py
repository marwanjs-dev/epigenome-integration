"""Regression tests: does the refactored code still produce the committed tables?

These run the library functions over the real inputs under ``results/`` and
compare the output with the tables that are already there. They are the safety
net for the 2025 restructure, and they skip themselves on a fresh clone where
those files have not been generated yet.

Run just these with::

    pytest -m regression
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from epi.annotation import annotate_peaks
from epi.enrichment import build_gene_sets
from epi.genes import gene_subsets, summarize_genes
from epi.overlaps import (
    ATAC,
    MARK,
    classify_overlaps,
    collapse_to_background,
    collapse_to_peaks,
    overlap_summary,
)
from epi.peaks import attach_coordinates
from epi.regions import summarize_regions
from epi.tables import read_bed, read_overlap_pairs, read_tsv

from conftest import RESULTS

pytestmark = pytest.mark.regression

COUNTS = RESULTS / "counts"
DIFFERENTIAL = RESULTS / "differential"
PEAKS = RESULTS / "integration" / "peaks"
GENES = RESULTS / "integration" / "genes"
ENRICHMENT = RESULTS / "integration" / "enrichment"


def load(path: Path, **kwargs) -> pd.DataFrame:
    """Read a committed result table, or skip the test if it is not there."""

    if not path.exists():
        pytest.skip(f"{path} has not been generated in this checkout")

    return read_tsv(path, **kwargs)


def assert_matches(produced: pd.DataFrame, expected: Path) -> None:
    """Compare a freshly computed table with the committed one."""

    reference = load(expected)

    pd.testing.assert_frame_equal(
        produced.reset_index(drop=True),
        reference.reset_index(drop=True),
        check_dtype=False,
        rtol=1e-9,
    )


# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("prefix", "assay", "selection"),
    [
        ("atacseq", "atacseq", "significant"),
        ("atacseq", "atacseq", "all"),
        ("h3k27ac", "chipseq", "significant"),
        ("h3k27ac", "chipseq", "all"),
    ],
)
def test_attach_coordinates(prefix, assay, selection):
    results = load(
        DIFFERENTIAL / assay / f"{prefix}_differential_{selection}.tsv",
        dtype={"peak_id": "string"},
    )

    if not (COUNTS / assay / "peaks.bed").exists():
        pytest.skip("peak BED file has not been generated")

    produced = attach_coordinates(results, read_bed(COUNTS / assay / "peaks.bed"))
    suffix = "significant" if selection == "significant" else "all_tested"

    assert_matches(produced, PEAKS / f"{prefix}_{suffix}.tsv")


def test_classify_and_summarize_overlaps(contrast):
    path = PEAKS / "overlaps_significant.tsv"

    if not path.exists():
        pytest.skip("overlap table has not been generated")

    pairs = read_overlap_pairs(path, ATAC, MARK)
    classified = classify_overlaps(pairs, contrast)

    assert_matches(classified, PEAKS / "overlaps_classified.tsv")
    assert_matches(
        overlap_summary(classified, contrast), PEAKS / "overlaps_summary.tsv"
    )


def test_collapse_to_peaks(contrast):
    classified = load(PEAKS / "overlaps_classified.tsv")

    assert_matches(
        collapse_to_peaks(classified, contrast), PEAKS / "regulatory_peaks.tsv"
    )


def test_collapse_to_background():
    path = PEAKS / "overlaps_all_tested.tsv"

    if not path.exists():
        pytest.skip("all-tested overlap table has not been generated")

    pairs = read_overlap_pairs(path, ATAC, MARK)

    assert_matches(collapse_to_background(pairs), PEAKS / "background_peaks.tsv")


@pytest.mark.parametrize("which", ["regulatory", "background"])
def test_annotate_peaks(which, config):
    peaks = load(PEAKS / f"{which}_peaks.tsv", dtype={"chromosome": str})
    tss = load(RESULTS / "annotation" / "tss.tsv", dtype={"chromosome": str})

    assert_matches(
        annotate_peaks(peaks, tss, config.promoter),
        PEAKS / f"{which}_peaks_annotated.tsv",
    )


def test_summarize_regions():
    annotated = load(PEAKS / "regulatory_peaks_annotated.tsv")

    assert_matches(
        summarize_regions(annotated), RESULTS / "integration" / "region_summary.tsv"
    )


def test_summarize_genes(contrast):
    annotated = load(PEAKS / "regulatory_peaks_annotated.tsv")
    summary = summarize_genes(annotated, contrast)

    assert_matches(summary, GENES / "coordinated_regulatory_genes.tsv")

    for name, table in gene_subsets(summary, contrast).items():
        assert_matches(table, GENES / f"{name}.tsv")


def test_build_gene_sets(contrast):
    foreground = load(PEAKS / "regulatory_peaks_annotated.tsv")
    background = load(PEAKS / "background_peaks_annotated.tsv")

    tables, summary = build_gene_sets(foreground, background, contrast)

    for name, table in tables.items():
        assert_matches(table, ENRICHMENT / f"{name}.tsv")

    assert_matches(summary, ENRICHMENT / "enrichment_sets_summary.tsv")
