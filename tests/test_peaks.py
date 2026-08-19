"""featureCounts handling and coordinate attachment."""

from __future__ import annotations

import pandas as pd
import pytest

from epi.peaks import attach_coordinates, match_sample_name, prepare_peak_counts
from epi.tables import TableError

SAMPLES = ["kidney_ATAC_REP1", "liver_ATAC_REP1"]


def feature_counts_frame(columns: list[str]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Geneid": ["Interval_1", "Interval_2"],
            "Chr": ["1", "2"],
            "Start": [101, 201],  # featureCounts is 1-based
            "End": [200, 300],
            "Strand": ["+", "+"],
            "Length": [100, 100],
            columns[0]: [10, 20],
            columns[1]: [30, 40],
        }
    )


def metadata_frame() -> pd.DataFrame:
    return pd.DataFrame({"sample": SAMPLES, "tissue": ["kidney", "liver"]})


@pytest.mark.parametrize(
    "column",
    [
        "/path/to/kidney_ATAC_REP1.mLb.clN.sorted.bam",
        "kidney_ATAC_REP1.bam",
        "kidney_ATAC_REP1",
    ],
)
def test_match_sample_name_strips_bam_decoration(column):
    assert match_sample_name(column, SAMPLES) == "kidney_ATAC_REP1"


def test_match_sample_name_prefers_the_longest_match():
    samples = ["kidney", "kidney_ATAC_REP1"]

    assert match_sample_name("kidney_ATAC_REP1.bam", samples) == "kidney_ATAC_REP1"


def test_match_sample_name_rejects_an_unknown_column():
    with pytest.raises(TableError, match="Could not match"):
        match_sample_name("mystery.bam", SAMPLES)


def test_prepare_counts_orders_columns_like_the_metadata():
    # Deliberately reversed relative to the metadata.
    columns = [f"/bam/{name}.mLb.clN.sorted.bam" for name in reversed(SAMPLES)]

    counts, _ = prepare_peak_counts(feature_counts_frame(columns), metadata_frame())

    assert list(counts.columns) == ["peak_id", *SAMPLES]


def test_prepare_counts_converts_coordinates_to_bed():
    columns = [f"/bam/{name}.bam" for name in SAMPLES]

    _, peaks = prepare_peak_counts(feature_counts_frame(columns), metadata_frame())

    assert peaks["start"].tolist() == [100, 200]  # 1-based start minus one
    assert peaks["end"].tolist() == [200, 300]
    assert peaks["peak_id"].tolist() == ["Interval_1", "Interval_2"]


def test_prepare_counts_rejects_a_missing_sample():
    columns = [f"/bam/{SAMPLES[0]}.bam", f"/bam/{SAMPLES[0]}.other.bam"]

    with pytest.raises(TableError, match="matched the same sample"):
        prepare_peak_counts(feature_counts_frame(columns), metadata_frame())


def test_prepare_counts_rejects_fractional_counts():
    columns = [f"/bam/{name}.bam" for name in SAMPLES]
    frame = feature_counts_frame(columns)
    frame[columns[0]] = [1.5, 2.0]

    with pytest.raises(TableError, match="non-integer"):
        prepare_peak_counts(frame, metadata_frame())


# ---------------------------------------------------------------------------
# Coordinate attachment
# ---------------------------------------------------------------------------


def results_frame(peak_ids: list[str]) -> pd.DataFrame:
    size = len(peak_ids)

    return pd.DataFrame(
        {
            "peak_id": peak_ids,
            "baseMean": [100.0] * size,
            "log2FoldChange": [1.0] * size,
            "lfcSE": [0.1] * size,
            "stat": [10.0] * size,
            "pvalue": [0.001] * size,
            "padj": [0.01] * size,
        }
    )


def peaks_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "chromosome": ["1", "2", "3"],
            "start": [100, 200, 300],
            "end": [200, 300, 400],
            "peak_id": ["a", "b", "c"],
        }
    )


def test_attach_coordinates_puts_coordinates_first():
    merged = attach_coordinates(results_frame(["b", "a"]), peaks_frame())

    assert list(merged.columns)[:4] == ["chromosome", "start", "end", "peak_id"]


def test_attach_coordinates_preserves_result_order():
    merged = attach_coordinates(results_frame(["c", "a", "b"]), peaks_frame())

    assert merged["peak_id"].tolist() == ["c", "a", "b"]
    assert merged["start"].tolist() == [300, 100, 200]


def test_attach_coordinates_rejects_a_peak_without_coordinates():
    with pytest.raises(TableError, match="No coordinates were found"):
        attach_coordinates(results_frame(["a", "missing"]), peaks_frame())
