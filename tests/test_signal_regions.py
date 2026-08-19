"""BED region sets for signal profiling."""

from __future__ import annotations

import pandas as pd
import pytest

from epi.signal_regions import BED6_COLUMNS, prepare_signal_regions
from epi.tables import BED_COLUMNS, TableError


def peak(
    peak_id: str,
    chromosome: str,
    start: int,
    end: int,
    regulatory_class: str = "kidney_coordinated",
    region_type: str = "promoter",
    tss: int | None = None,
    strand: str = "+",
) -> dict[str, object]:
    return {
        "chromosome": chromosome,
        "start": start,
        "end": end,
        "atac_peak_id": peak_id,
        "regulatory_class": regulatory_class,
        "region_type": region_type,
        "tss": start + 100 if tss is None else tss,
        "gene_strand": strand,
        # Columns the BED must drop.
        "nearest_gene_id": "G1",
        "atac_log2fc": 1.0,
    }


PEAKS = pd.DataFrame(
    [
        peak("p_chr2", "2", 500, 900),
        peak("p_chr10", "10", 100, 400),
        peak("p_chrX", "X", 100, 400),
        peak("p_chr1_late", "1", 9000, 9500),
        peak("p_chr1_early", "1", 1000, 1600, strand="-"),
        peak("p_distal", "1", 2000, 2400, region_type="distal"),
        peak("p_liver", "1", 50, 100, regulatory_class="liver_coordinated"),
        peak("p_mixed", "1", 60, 120, regulatory_class="mixed_h3k27ac"),
    ]
)


def test_only_the_requested_class_is_kept():
    regions = prepare_signal_regions(PEAKS, "liver_coordinated")

    assert regions["peak_id"].tolist() == ["p_liver"]


def test_output_is_a_four_column_bed():
    regions = prepare_signal_regions(PEAKS, "kidney_coordinated")

    assert list(regions.columns) == BED_COLUMNS
    assert regions["start"].dtype == "int64"


def test_chromosomes_sort_numerically_not_as_strings():
    regions = prepare_signal_regions(PEAKS, "kidney_coordinated")

    # Lexicographic order would put "10" before "2".
    assert regions["chromosome"].tolist() == ["1", "1", "1", "2", "10", "X"]


def test_rows_sort_by_start_within_a_chromosome():
    regions = prepare_signal_regions(PEAKS, "kidney_coordinated")
    chromosome_1 = regions[regions["chromosome"] == "1"]

    assert chromosome_1["peak_id"].tolist() == [
        "p_chr1_early",  # 1,000
        "p_distal",  # 2,000
        "p_chr1_late",  # 9,000
    ]


def test_named_chromosomes_come_after_numbered_ones():
    regions = prepare_signal_regions(PEAKS, "kidney_coordinated")

    assert regions["chromosome"].iloc[-1] == "X"


def test_an_absent_class_lists_what_is_available():
    with pytest.raises(TableError, match="mixed_h3k27ac"):
        prepare_signal_regions(PEAKS, "brain_coordinated")


def test_a_missing_column_is_an_error():
    with pytest.raises(TableError, match="atac_peak_id"):
        prepare_signal_regions(PEAKS.drop(columns="atac_peak_id"), "kidney_coordinated")


def test_an_inverted_interval_is_an_error():
    broken = pd.DataFrame([peak("p1", "1", 900, 500)])

    with pytest.raises(TableError, match="invalid genomic intervals"):
        prepare_signal_regions(broken, "kidney_coordinated")


def test_regions_keep_their_original_widths():
    regions = prepare_signal_regions(PEAKS, "kidney_coordinated").set_index("peak_id")

    # deepTools does the centring, so widths must survive this step untouched.
    assert regions.loc["p_chr1_early", "start"] == 1000
    assert regions.loc["p_chr1_early", "end"] == 1600


# ---------------------------------------------------------------------------
# Region type
# ---------------------------------------------------------------------------


def test_region_type_narrows_the_selection():
    promoters = prepare_signal_regions(PEAKS, "kidney_coordinated", "promoter")
    distal = prepare_signal_regions(PEAKS, "kidney_coordinated", "distal")

    assert "p_distal" not in set(promoters["peak_id"])
    assert distal["peak_id"].tolist() == ["p_distal"]


def test_the_two_region_types_partition_the_class():
    everything = prepare_signal_regions(PEAKS, "kidney_coordinated")
    promoters = prepare_signal_regions(PEAKS, "kidney_coordinated", "promoter")
    distal = prepare_signal_regions(PEAKS, "kidney_coordinated", "distal")

    assert len(promoters) + len(distal) == len(everything)


def test_an_empty_combination_names_what_was_asked_for():
    with pytest.raises(TableError, match="liver_coordinated / distal"):
        prepare_signal_regions(PEAKS, "liver_coordinated", "distal")


# ---------------------------------------------------------------------------
# TSS anchoring
# ---------------------------------------------------------------------------


def test_tss_anchor_returns_bed6():
    regions = prepare_signal_regions(
        PEAKS, "kidney_coordinated", "promoter", anchor="tss"
    )

    assert list(regions.columns) == BED6_COLUMNS


def test_tss_anchor_emits_a_single_base_at_the_tss():
    regions = prepare_signal_regions(
        PEAKS, "kidney_coordinated", "promoter", anchor="tss"
    ).set_index("peak_id")

    # p_chr1_early starts at 1000, so its TSS is at 1100.
    assert regions.loc["p_chr1_early", "start"] == 1100
    assert regions.loc["p_chr1_early", "end"] == 1101


def test_tss_anchor_carries_the_gene_strand():
    regions = prepare_signal_regions(
        PEAKS, "kidney_coordinated", "promoter", anchor="tss"
    ).set_index("peak_id")

    # Without the strand, deepTools would put upstream on the wrong side for
    # every minus-strand gene.
    assert regions.loc["p_chr1_early", "strand"] == "-"
    assert regions.loc["p_chr1_late", "strand"] == "+"


def test_tss_anchor_keeps_one_row_per_peak():
    shared = pd.DataFrame(
        [
            peak("peak_a", "1", 1000, 1200, tss=1500),
            peak("peak_b", "1", 1800, 2000, tss=1500),
        ]
    )

    regions = prepare_signal_regions(shared, "kidney_coordinated", anchor="tss")

    # Two peaks near the same gene stay two rows: the heatmap shows peaks.
    assert len(regions) == 2
    assert regions["start"].tolist() == [1500, 1500]


def test_tss_anchor_needs_the_annotation_columns():
    without = PEAKS.drop(columns=["tss", "gene_strand"])

    with pytest.raises(TableError, match="tss"):
        prepare_signal_regions(without, "kidney_coordinated", anchor="tss")


def test_an_unusable_strand_is_rejected():
    broken = pd.DataFrame([peak("p1", "1", 100, 200, strand=".")])

    with pytest.raises(TableError, match="Gene strand must be"):
        prepare_signal_regions(broken, "kidney_coordinated", anchor="tss")


def test_an_unknown_anchor_lists_the_valid_ones():
    with pytest.raises(TableError, match="peak.*tss"):
        prepare_signal_regions(PEAKS, "kidney_coordinated", anchor="midpoint")
