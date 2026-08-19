"""The shared reading and validation helpers everything else depends on."""

from __future__ import annotations

import pandas as pd
import pytest

from epi.tables import (
    TableError,
    overlap_length,
    peak_columns,
    read_bed,
    require_intervals,
    require_unique_ids,
    to_integers,
    write_tsv,
)


def write(path, text: str):
    path.write_text(text, encoding="utf-8")
    return path


def test_peak_columns_are_prefixed():
    assert peak_columns("atac")[:4] == [
        "atac_chromosome",
        "atac_start",
        "atac_end",
        "atac_peak_id",
    ]
    assert len(peak_columns("h3k27ac")) == 10


def test_read_bed_parses_four_columns(tmp_path):
    path = write(tmp_path / "peaks.bed", "1\t100\t200\tpeak_1\n2\t300\t400\tpeak_2\n")

    peaks = read_bed(path)

    assert list(peaks.columns) == ["chromosome", "start", "end", "peak_id"]
    assert peaks["start"].dtype == "int64"
    assert peaks["peak_id"].tolist() == ["peak_1", "peak_2"]


def test_read_bed_rejects_wrong_column_count(tmp_path):
    path = write(tmp_path / "peaks.bed", "1\t100\t200\n")

    with pytest.raises(TableError, match="exactly 4 columns"):
        read_bed(path)


def test_read_bed_rejects_duplicate_peak_ids(tmp_path):
    path = write(tmp_path / "peaks.bed", "1\t100\t200\tp\n1\t300\t400\tp\n")

    with pytest.raises(TableError, match="duplicate"):
        read_bed(path)


def test_read_bed_rejects_inverted_interval(tmp_path):
    path = write(tmp_path / "peaks.bed", "1\t200\t100\tp\n")

    with pytest.raises(TableError, match="invalid genomic intervals"):
        read_bed(path)


def test_read_bed_rejects_missing_file(tmp_path):
    with pytest.raises(TableError, match="does not exist"):
        read_bed(tmp_path / "absent.bed")


def test_require_unique_ids_reports_the_offending_values():
    frame = pd.DataFrame({"peak_id": ["a", "b", "a"]})

    with pytest.raises(TableError, match=r"\['a'\]"):
        require_unique_ids(frame, "peak_id", "Table")


def test_to_integers_rejects_fractional_coordinates():
    frame = pd.DataFrame({"start": [1.5]})

    with pytest.raises(TableError, match="non-integer"):
        to_integers(frame, ["start"], "Table")


def test_require_intervals_rejects_negative_start():
    frame = pd.DataFrame({"start": [-1], "end": [10]})

    with pytest.raises(TableError, match="negative start"):
        require_intervals(frame, "Table")


@pytest.mark.parametrize(
    ("a", "b", "expected"),
    [
        ((0, 10), (5, 20), 5),  # partial
        ((0, 10), (0, 10), 10),  # identical
        ((0, 10), (2, 4), 2),  # contained
        ((0, 10), (10, 20), 0),  # touching, half-open, so no overlap
        ((0, 10), (20, 30), 0),  # disjoint
    ],
)
def test_overlap_length(a, b, expected):
    assert overlap_length(a[0], a[1], b[0], b[1]) == expected


def test_overlap_length_is_vectorised():
    starts_a = pd.Series([0, 0])
    ends_a = pd.Series([10, 10])
    starts_b = pd.Series([5, 20])
    ends_b = pd.Series([20, 30])

    assert overlap_length(starts_a, ends_a, starts_b, ends_b).tolist() == [5, 0]


def test_write_tsv_creates_missing_directories(tmp_path):
    path = write_tsv(pd.DataFrame({"a": [1]}), tmp_path / "deep" / "out.tsv")

    assert path.read_text(encoding="utf-8") == "a\n1\n"
