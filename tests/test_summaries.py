"""Region, gene-level and enrichment-set summaries."""

from __future__ import annotations

import pandas as pd
import pytest

from epi.enrichment import build_gene_sets, gene_sets, top_terms
from epi.genes import gene_subsets, summarize_genes
from epi.regions import region_percentages, summarize_regions
from epi.tables import TableError


def annotated(rows: list[dict]) -> pd.DataFrame:
    """Build the annotated-peak table these summaries consume."""

    defaults = {
        "atac_padj": 0.001,
        "distance_to_tss_bp": 1000,
        "h3k27ac_peak_count": 1,
    }

    return pd.DataFrame([{**defaults, **row} for row in rows])


PEAKS = annotated(
    [
        {
            "atac_peak_id": "p1",
            "atac_log2fc": 2.0,
            "mean_h3k27ac_log2fc": 1.0,
            "regulatory_class": "kidney_coordinated",
            "region_type": "promoter",
            "nearest_gene_id": "G1",
            "nearest_gene_name": "Aaa",
            "distance_to_tss_bp": 100,
        },
        {
            "atac_peak_id": "p2",
            "atac_log2fc": 1.0,
            "mean_h3k27ac_log2fc": 0.5,
            "regulatory_class": "kidney_coordinated",
            "region_type": "promoter",
            "nearest_gene_id": "G1",
            "nearest_gene_name": "Aaa",
            "distance_to_tss_bp": 50,
        },
        {
            "atac_peak_id": "p3",
            "atac_log2fc": 3.0,
            "mean_h3k27ac_log2fc": 1.0,
            "regulatory_class": "kidney_coordinated",
            "region_type": "distal",
            "nearest_gene_id": "G2",
            "nearest_gene_name": "Bbb",
        },
        {
            "atac_peak_id": "p4",
            "atac_log2fc": -2.0,
            "mean_h3k27ac_log2fc": -2.0,
            "regulatory_class": "liver_coordinated",
            "region_type": "promoter",
            "nearest_gene_id": "G3",
            "nearest_gene_name": "Ccc",
        },
        {
            "atac_peak_id": "p5",
            "atac_log2fc": 1.0,
            "mean_h3k27ac_log2fc": -1.0,
            "regulatory_class": "mixed_h3k27ac",
            "region_type": "distal",
            "nearest_gene_id": "G4",
            "nearest_gene_name": "Ddd",
        },
    ]
)


# ---------------------------------------------------------------------------
# Region summary
# ---------------------------------------------------------------------------


def test_region_summary_counts_peaks_and_genes():
    summary = summarize_regions(PEAKS).set_index(
        ["regulatory_class", "region_type"]
    )

    kidney_promoter = summary.loc[("kidney_coordinated", "promoter")]

    assert kidney_promoter["peak_count"] == 2
    assert kidney_promoter["unique_nearest_genes"] == 1  # both peaks near G1


def test_region_percentages_are_relative_to_the_class():
    summary = summarize_regions(PEAKS).set_index(
        ["regulatory_class", "region_type"]
    )

    # kidney_coordinated has 2 promoter peaks and 1 distal peak.
    assert summary.loc[
        ("kidney_coordinated", "promoter"), "percent_within_class"
    ] == pytest.approx(200 / 3)


def test_region_association_compares_the_two_directions(contrast):
    pytest.importorskip("scipy.stats")

    from epi.regions import region_type_association

    # 8 promoter / 2 distal for kidney against 1 / 9 for liver.
    peaks = annotated(
        [
            {
                "atac_peak_id": f"p{index}",
                "atac_log2fc": 1.0,
                "mean_h3k27ac_log2fc": 1.0,
                "regulatory_class": regulatory_class,
                "region_type": region_type,
                "nearest_gene_id": f"G{index}",
                "nearest_gene_name": f"g{index}",
            }
            for index, (regulatory_class, region_type) in enumerate(
                [("kidney_coordinated", "promoter")] * 8
                + [("kidney_coordinated", "distal")] * 2
                + [("liver_coordinated", "promoter")] * 1
                + [("liver_coordinated", "distal")] * 9
                # Ignored: only the two coordinated classes are tested.
                + [("mixed_h3k27ac", "promoter")] * 5
            )
        ]
    )

    summary, contingency = region_type_association(peaks, contrast)

    assert contingency.loc["kidney_coordinated", "promoter"] == 8
    assert list(summary["metric"]) == [
        "kidney_promoter",
        "kidney_distal",
        "liver_promoter",
        "liver_distal",
        "odds_ratio",
        "fisher_exact_pvalue",
    ]
    # SciPy reports the sample odds ratio, (8 * 9) / (2 * 1).
    assert summary.set_index("metric").loc["odds_ratio", "value"] == pytest.approx(36.0)
    assert summary.set_index("metric").loc["fisher_exact_pvalue", "value"] < 0.05


def test_region_percentages_for_plotting_sum_to_one_hundred():
    contingency = pd.DataFrame(
        {"promoter": [2, 1], "distal": [1, 0]},
        index=["kidney_coordinated", "liver_coordinated"],
    )

    percentages = region_percentages(contingency)

    assert percentages.sum(axis=1).tolist() == pytest.approx([100.0, 100.0])
    assert percentages.loc["kidney_coordinated", "distal"] == pytest.approx(100 / 3)


# ---------------------------------------------------------------------------
# Gene-level summary
# ---------------------------------------------------------------------------


def test_gene_summary_ignores_discordant_and_mixed_peaks(contrast):
    summary = summarize_genes(PEAKS, contrast)

    assert set(summary["regulatory_class"]) == {
        "kidney_coordinated",
        "liver_coordinated",
    }
    assert "G4" not in set(summary["nearest_gene_id"])


def test_gene_summary_merges_peaks_sharing_a_gene(contrast):
    summary = summarize_genes(PEAKS, contrast).set_index("nearest_gene_id")

    gene = summary.loc["G1"]

    assert gene["peak_count"] == 2
    assert gene["minimum_distance_to_tss_bp"] == 50
    assert gene["mean_atac_log2fc"] == pytest.approx(1.5)
    assert gene["max_atac_abs_log2fc"] == pytest.approx(2.0)


def test_representative_peak_has_the_largest_combined_effect(contrast):
    summary = summarize_genes(PEAKS, contrast).set_index("nearest_gene_id")

    # p1: |2.0| + |1.0| = 3.0 beats p2: |1.0| + |0.5| = 1.5
    assert summary.loc["G1", "representative_peak_id"] == "p1"
    assert summary.loc["G1", "max_combined_effect"] == pytest.approx(3.0)


def test_gene_summary_needs_coordinated_peaks(contrast):
    only_mixed = PEAKS[PEAKS["regulatory_class"] == "mixed_h3k27ac"]

    with pytest.raises(TableError, match="No coordinated regulatory peaks"):
        summarize_genes(only_mixed, contrast)


def test_gene_subsets_cover_every_direction_and_region(contrast):
    subsets = gene_subsets(summarize_genes(PEAKS, contrast), contrast)

    assert set(subsets) == {
        "kidney_promoter_genes",
        "kidney_distal_nearest_genes",
        "liver_promoter_genes",
        "liver_distal_nearest_genes",
    }
    assert len(subsets["kidney_promoter_genes"]) == 1  # G1 only
    assert subsets["liver_distal_nearest_genes"].empty


# ---------------------------------------------------------------------------
# Enrichment gene sets
# ---------------------------------------------------------------------------


BACKGROUND = annotated(
    [
        {
            "atac_peak_id": f"b{index}",
            "atac_log2fc": 0.0,
            "mean_h3k27ac_log2fc": 0.0,
            "regulatory_class": "background",
            "region_type": region_type,
            "nearest_gene_id": gene_id,
            "nearest_gene_name": gene_id.lower(),
        }
        for index, (region_type, gene_id) in enumerate(
            [
                ("promoter", "G1"),
                ("promoter", "G3"),
                ("promoter", "G9"),
                ("distal", "G2"),
                ("distal", "G8"),
            ]
        )
    ]
)


def test_gene_sets_are_the_four_direction_by_region_combinations(contrast):
    names = [gene_set.name for gene_set in gene_sets(contrast)]

    assert names == [
        "kidney_promoter",
        "liver_promoter",
        "kidney_distal",
        "liver_distal",
    ]


def test_each_foreground_is_matched_to_its_own_background(contrast):
    tables, summary = build_gene_sets(PEAKS, BACKGROUND, contrast)

    assert set(tables["background_promoter_genes"]["nearest_gene_id"]) == {
        "G1",
        "G3",
        "G9",
    }
    assert set(tables["kidney_distal_genes"]["nearest_gene_id"]) == {"G2"}
    assert summary.loc[0, "background_gene_count"] == 3


def test_a_foreground_gene_outside_its_background_is_an_error(contrast):
    incomplete = BACKGROUND[BACKGROUND["nearest_gene_id"] != "G1"]

    with pytest.raises(TableError, match="missing from the matched background"):
        build_gene_sets(PEAKS, incomplete, contrast)


def test_top_terms_keeps_the_requested_sources_and_count():
    results = pd.DataFrame(
        {
            "source": ["GO:BP", "GO:CC", "GO:BP", "REAC"],
            "name": ["a", "b", "c", "d"],
            "p_value": [0.001, 0.0001, 0.01, 0.02],
            "intersection_size": [5, 5, 5, 5],
        }
    )

    selected = top_terms(results, ["GO:BP", "REAC"], limit=2)

    assert selected["name"].tolist() == ["a", "c"]
    assert selected["minus_log10_pvalue"].iloc[0] == pytest.approx(3.0)


def test_top_terms_on_empty_results_stays_empty():
    assert top_terms(pd.DataFrame(columns=["source", "p_value"]), ["GO:BP"], 5).empty
