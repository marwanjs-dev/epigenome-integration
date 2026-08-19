"""Parsing deepTools matrices and turning them into numbers."""

from __future__ import annotations

import gzip
import json

import numpy as np
import pytest

from epi.config import Track
from epi.signal_matrix import (
    read_matrix,
    summarize_matrix,
    tissue_comparison,
)
from epi.tables import TableError

BINS = 8  # 4 bins each side of the anchor, at 50 bp: a 400 bp window
BIN_SIZE = 50
UPSTREAM = 200

TRACKS = [
    Track("atac", "kidney_rep1", "k1.bw"),
    Track("atac", "liver_rep1", "l1.bw"),
]


def write_matrix(path, group_sizes, values_by_group_and_sample):
    """Write a computeMatrix-shaped file with known values.

    ``values_by_group_and_sample[group][sample]`` is the constant every bin of
    that block takes, which makes the expected means trivial to state.
    """

    labels = [track.label for track in TRACKS]
    boundaries = [0]

    for size in group_sizes:
        boundaries.append(boundaries[-1] + size)

    header = {
        "upstream": [UPSTREAM] * len(TRACKS),
        "downstream": [UPSTREAM] * len(TRACKS),
        "bin size": [BIN_SIZE] * len(TRACKS),
        "group_labels": [f"Group {index}" for index in range(len(group_sizes))],
        "group_boundaries": boundaries,
        "sample_labels": labels,
        "sample_boundaries": [index * BINS for index in range(len(TRACKS) + 1)],
    }

    lines = ["@" + json.dumps(header)]

    for group, size in enumerate(group_sizes):
        for row in range(size):
            values = []

            for sample in range(len(TRACKS)):
                values += [values_by_group_and_sample[group][sample]] * BINS

            lines.append(
                "\t".join(
                    ["1", str(row * 100), str(row * 100 + 10), f"p{row}", ".", "+"]
                    + [str(float(value)) for value in values]
                )
            )

    path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))

    return path


@pytest.fixture
def matrix_path(tmp_path):
    # Group 0: kidney track at 10, liver at 2. Group 1: reversed.
    return write_matrix(
        tmp_path / "signal.mat.gz",
        group_sizes=[3, 2],
        values_by_group_and_sample={0: {0: 10.0, 1: 2.0}, 1: {0: 1.0, 1: 8.0}},
    )


def test_read_matrix_recovers_the_header(matrix_path):
    matrix = read_matrix(matrix_path)

    assert matrix.sample_labels == ["Kidney ATAC R1", "Liver ATAC R1"]
    assert matrix.group_labels == ["Group 0", "Group 1"]
    assert matrix.bin_size == BIN_SIZE
    assert matrix.upstream == UPSTREAM


def test_read_matrix_shape_is_regions_by_all_bins(matrix_path):
    matrix = read_matrix(matrix_path)

    assert matrix.values.shape == (5, BINS * len(TRACKS))


def test_read_matrix_rejects_a_file_without_a_header(tmp_path):
    path = tmp_path / "bad.mat.gz"
    path.write_bytes(gzip.compress(b"1\t0\t10\tp\t.\t+\t1.0\n"))

    with pytest.raises(TableError, match="no JSON header"):
        read_matrix(path)


def test_centre_bins_straddle_the_anchor(matrix_path):
    matrix = read_matrix(matrix_path)

    # The anchor is 200 / 50 = bin 4; a 200 bp window is 2 bins either side.
    assert matrix.center_bins(200) == slice(2, 6)


def test_centre_window_must_be_positive(matrix_path):
    with pytest.raises(TableError, match="positive width"):
        read_matrix(matrix_path).center_bins(0)


def test_summary_has_a_row_per_group_and_track(matrix_path):
    summary = summarize_matrix(read_matrix(matrix_path), TRACKS, 200)

    assert len(summary) == 4
    assert set(summary["region_group"]) == {"Group 0", "Group 1"}


def test_summary_reports_the_right_means(matrix_path):
    summary = summarize_matrix(read_matrix(matrix_path), TRACKS, 200).set_index(
        ["region_group", "sample"]
    )

    assert summary.loc[("Group 0", "kidney_rep1"), "mean_center_signal"] == 10.0
    assert summary.loc[("Group 0", "liver_rep1"), "mean_center_signal"] == 2.0
    # The direction reverses in the second region group, which is the whole
    # point of plotting the two classes side by side.
    assert summary.loc[("Group 1", "kidney_rep1"), "mean_center_signal"] == 1.0
    assert summary.loc[("Group 1", "liver_rep1"), "mean_center_signal"] == 8.0


def test_summary_carries_assay_tissue_and_replicate(matrix_path):
    summary = summarize_matrix(read_matrix(matrix_path), TRACKS, 200).iloc[0]

    assert summary["assay"] == "atac"
    assert summary["tissue"] == "kidney"
    assert summary["replicate"] == 1
    assert summary["regions"] == 3


def test_summary_counts_regions_per_group(matrix_path):
    summary = summarize_matrix(read_matrix(matrix_path), TRACKS, 200)

    assert summary.set_index("region_group").loc["Group 1", "regions"].tolist() == [2, 2]


def test_a_track_list_that_does_not_match_the_matrix_is_an_error(matrix_path):
    wrong = [Track("atac", "kidney_rep1", "k1.bw"), Track("input", "liver_rep2", "x")]

    with pytest.raises(TableError, match="do not match the matrix"):
        summarize_matrix(read_matrix(matrix_path), wrong, 200)


def test_missing_values_do_not_poison_the_mean(tmp_path):
    path = write_matrix(
        tmp_path / "m.mat.gz",
        group_sizes=[2],
        values_by_group_and_sample={0: {0: 4.0, 1: 4.0}},
    )
    # Blank one region's bins entirely for the first track.
    text = gzip.decompress(path.read_bytes()).decode().split("\n")
    fields = text[1].split("\t")
    fields[6 : 6 + BINS] = ["nan"] * BINS
    text[1] = "\t".join(fields)
    path.write_bytes(gzip.compress("\n".join(text).encode()))

    summary = summarize_matrix(read_matrix(path), TRACKS, 200).set_index("sample")

    assert summary.loc["kidney_rep1", "mean_center_signal"] == 4.0


def test_tissue_comparison_pivots_to_one_row_per_group_and_assay(matrix_path):
    summary = summarize_matrix(read_matrix(matrix_path), TRACKS, 200)

    comparison = tissue_comparison(summary).set_index(["region_group", "assay"])

    assert comparison.loc[("Group 0", "atac"), "kidney"] == 10.0
    assert comparison.loc[("Group 0", "atac"), "liver"] == 2.0
    assert list(comparison.columns) == ["kidney", "liver"]


def test_replicates_stay_separate_in_the_detailed_summary(tmp_path):
    path = write_matrix(
        tmp_path / "m.mat.gz",
        group_sizes=[1],
        values_by_group_and_sample={0: {0: 10.0, 1: 2.0}},
    )

    summary = summarize_matrix(read_matrix(path), TRACKS, 200)

    # Disagreeing tracks must both be visible; averaging happens only in the
    # comparison table, after the heatmap has already shown them apart.
    assert sorted(summary["mean_center_signal"]) == [2.0, 10.0]
