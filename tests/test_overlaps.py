"""Classification and collapsing of ATAC x H3K27ac peak pairs."""

from __future__ import annotations

import pandas as pd
import pytest

from epi.config import Contrast
from epi.overlaps import (
    BACKGROUND_CLASS,
    MIXED_CLASS,
    classify_overlaps,
    collapse_to_background,
    collapse_to_peaks,
    overlap_summary,
)

from conftest import make_pair


@pytest.mark.parametrize(
    ("atac", "mark", "expected"),
    [
        (2.0, 1.0, "kidney_coordinated"),
        (-2.0, -1.0, "liver_coordinated"),
        (2.0, -1.0, "discordant_atac_kidney"),
        (-2.0, 1.0, "discordant_atac_liver"),
        (0.0, 1.0, "zero_effect"),
        (1.0, 0.0, "zero_effect"),
    ],
)
def test_contrast_names_each_direction(contrast, atac, mark, expected):
    assert contrast.classify(atac, mark) == expected


def test_contrast_labels_follow_the_configured_tissues():
    swapped = Contrast(reference="brain", treatment="heart")

    assert swapped.classify(1.0, 1.0) == "heart_coordinated"
    assert swapped.coordinated_classes == ["heart_coordinated", "brain_coordinated"]


def test_classify_computes_the_shared_interval(contrast, overlap_pairs):
    classified = classify_overlaps(overlap_pairs, contrast)

    first = classified.iloc[0]

    assert first["overlap_start"] == 1500
    assert first["overlap_end"] == 2000
    assert first["overlap_bp"] == 500
    assert first["combined_effect"] == pytest.approx(3.5)


def test_classify_rejects_rows_that_do_not_overlap(contrast):
    pairs = pd.DataFrame(
        [make_pair("a", "b", 1.0, 1.0, atac_span=(0, 100), mark_span=(200, 300))]
    )

    with pytest.raises(ValueError, match="do not describe a real genomic overlap"):
        classify_overlaps(pairs, contrast)


def test_summary_counts_add_up(contrast, overlap_pairs):
    classified = classify_overlaps(overlap_pairs, contrast)
    summary = overlap_summary(classified, contrast).set_index("metric")["value"]

    assert summary["total_overlap_pairs"] == 5
    assert summary["unique_atac_peaks"] == 4
    assert summary["unique_h3k27ac_peaks"] == 5
    assert summary["kidney_coordinated"] == 2  # atac_1 and one atac_4 partner
    assert summary["liver_coordinated"] == 1
    assert summary["coordinated_total"] == 3
    assert summary["discordant_total"] == 2


def test_collapse_gives_one_row_per_atac_peak(contrast, overlap_pairs):
    classified = classify_overlaps(overlap_pairs, contrast)
    peaks = collapse_to_peaks(classified, contrast)

    assert len(peaks) == 4
    assert peaks["atac_peak_id"].is_unique


def test_collapse_marks_disagreeing_partners_as_mixed(contrast, overlap_pairs):
    classified = classify_overlaps(overlap_pairs, contrast)
    peaks = collapse_to_peaks(classified, contrast).set_index("atac_peak_id")

    assert peaks.loc["atac_1", "regulatory_class"] == "kidney_coordinated"
    assert peaks.loc["atac_2", "regulatory_class"] == "liver_coordinated"
    assert peaks.loc["atac_3", "regulatory_class"] == "discordant_atac_kidney"
    # atac_4 overlaps one mark peak up in kidney and one up in liver.
    assert peaks.loc["atac_4", "regulatory_class"] == MIXED_CLASS


def test_collapse_averages_the_mark_across_partners(contrast, overlap_pairs):
    classified = classify_overlaps(overlap_pairs, contrast)
    peaks = collapse_to_peaks(classified, contrast).set_index("atac_peak_id")

    row = peaks.loc["atac_4"]

    assert row["h3k27ac_peak_count"] == 2
    assert row["mean_h3k27ac_log2fc"] == pytest.approx(-0.5)  # (2.0 + -3.0) / 2
    assert row["max_h3k27ac_abs_log2fc"] == pytest.approx(3.0)


def test_a_single_zero_effect_partner_is_also_mixed(contrast):
    pairs = pd.DataFrame([make_pair("atac_1", "mark_1", 0.0, 1.0)])
    classified = classify_overlaps(pairs, contrast)

    peaks = collapse_to_peaks(classified, contrast)

    assert peaks.loc[0, "regulatory_class"] == MIXED_CLASS


def test_background_keeps_every_tested_peak_once(overlap_pairs):
    background = collapse_to_background(overlap_pairs)

    assert len(background) == 4
    assert list(background.columns[:4]) == [
        "chromosome",
        "start",
        "end",
        "atac_peak_id",
    ]
    assert (background["regulatory_class"] == BACKGROUND_CLASS).all()
    assert (background["mean_h3k27ac_log2fc"] == 0.0).all()
    assert background.set_index("atac_peak_id").loc["atac_4", "h3k27ac_peak_count"] == 2
