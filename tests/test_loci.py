"""Choosing representative loci and building the IGV session."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from epi.config import Config
from epi.loci import build_igv_session, igv_batch_script, select_loci
from epi.tables import TableError

from conftest import PROJECT_ROOT


def peak(
    peak_id: str,
    regulatory_class: str,
    region_type: str,
    atac_log2fc: float,
    mark_log2fc: float,
    gene: str = "Gene1",
    start: int = 10_000,
) -> dict[str, object]:
    return {
        "chromosome": "1",
        "start": start,
        "end": start + 500,
        "atac_peak_id": peak_id,
        "atac_log2fc": atac_log2fc,
        "mean_h3k27ac_log2fc": mark_log2fc,
        "regulatory_class": regulatory_class,
        "region_type": region_type,
        "nearest_gene_id": f"ENS{gene}",
        "nearest_gene_name": gene,
        "distance_to_tss_bp": 250,
    }


PEAKS = pd.DataFrame(
    [
        peak("weak_kp", "kidney_coordinated", "promoter", 1.0, 1.0, "Weak"),
        peak("best_kp", "kidney_coordinated", "promoter", 5.0, 4.0, "Best", 20_000),
        peak("mid_kp", "kidney_coordinated", "promoter", 3.0, 3.0, "Mid", 30_000),
        peak("best_kd", "kidney_coordinated", "distal", 4.0, 4.0, "KidDistal", 40_000),
        peak("best_lp", "liver_coordinated", "promoter", -6.0, -1.0, "LivProm", 50_000),
        peak("best_ld", "liver_coordinated", "distal", -2.0, -2.0, "LivDistal", 60_000),
        peak("disc", "discordant_atac_liver", "promoter", -1.0, 2.0, "Disc", 70_000),
    ]
)


def test_one_locus_per_populated_group(contrast):
    selected = select_loci(PEAKS, contrast)

    assert selected["group"].tolist() == [
        "kidney_promoter",
        "liver_promoter",
        "kidney_distal",
        "liver_distal",
        "discordant_atac_liver",
    ]


def test_groups_with_no_peaks_are_skipped_not_an_error(contrast):
    # There are no kidney-discordant peaks in this project at all.
    selected = select_loci(PEAKS, contrast)

    assert "discordant_atac_kidney" not in set(selected["group"])


def test_the_strongest_combined_effect_wins(contrast):
    selected = select_loci(PEAKS, contrast).set_index("group")

    # best_kp scores 5 + 4 = 9, beating mid_kp at 6 and weak_kp at 2.
    assert selected.loc["kidney_promoter", "atac_peak_id"] == "best_kp"
    assert selected.loc["kidney_promoter", "combined_effect"] == pytest.approx(9.0)


def test_more_than_one_locus_per_group(contrast):
    selected = select_loci(PEAKS, contrast, per_group=2)
    kidney = selected[selected["group"] == "kidney_promoter"]

    assert kidney["atac_peak_id"].tolist() == ["best_kp", "mid_kp"]
    assert kidney["locus"].tolist() == ["kidney_promoter_1", "kidney_promoter_2"]


def test_the_view_window_adds_the_flank(contrast):
    selected = select_loci(PEAKS, contrast, flank=1_000).set_index("group")

    # best_kp spans 20,000-20,500.
    assert selected.loc["kidney_promoter", "view"] == "1:19000-21500"


def test_the_view_window_is_clamped_at_the_chromosome_start(contrast):
    close = pd.DataFrame(
        [peak("edge", "kidney_coordinated", "promoter", 1.0, 1.0, "Edge", start=100)]
    )

    selected = select_loci(close, contrast, flank=5_000)

    assert selected.loc[0, "view"] == "1:0-5600"


def test_each_locus_records_why_it_was_chosen(contrast):
    selected = select_loci(PEAKS, contrast).set_index("group")

    assert "rank 1 by combined effect" in selected.loc["kidney_promoter", "why"]
    assert "3 kidney promoter peaks" in selected.loc["kidney_promoter", "why"]


def test_at_least_one_locus_is_required(contrast):
    with pytest.raises(TableError, match="At least one locus"):
        select_loci(PEAKS, contrast, per_group=0)


def test_a_table_with_no_coordinated_peaks_is_an_error(contrast):
    with pytest.raises(TableError, match="No peaks were found"):
        select_loci(PEAKS[PEAKS["regulatory_class"] == "nothing"], contrast)


# ---------------------------------------------------------------------------
# IGV session
# ---------------------------------------------------------------------------


@pytest.fixture
def session(contrast, tmp_path):
    """The session XML root, built from the project's real config."""

    config = Config.load(PROJECT_ROOT / "config" / "config.yaml")
    tree = build_igv_session(
        config,
        select_loci(PEAKS, contrast),
        session_directory=tmp_path,
        project_root=PROJECT_ROOT,
    )

    return tree.getroot()


def test_session_loads_the_input_tracks_too(session):
    names = [track.get("name") for track in session.iter("Track")]

    assert "Kidney Input R1" in names
    assert len(names) == 12


def test_tracks_share_one_autoscale_group_per_assay(session):
    groups = {
        track.get("name"): track.get("autoscaleGroup")
        for track in session.iter("Track")
    }

    assert groups["Kidney ATAC R1"] == groups["Liver ATAC R2"] == "atac"
    assert groups["Kidney H3K27ac R1"] == "h3k27ac"
    # Comparing tissues on independently scaled axes would prove nothing.
    assert groups["Kidney ATAC R1"] != groups["Kidney H3K27ac R1"]


def test_autoscaling_is_off_so_the_group_is_what_governs(session):
    assert all(track.get("autoScale") == "false" for track in session.iter("Track"))


def test_session_opens_at_the_first_locus(session):
    assert session.get("locus") == "1:15000-25500"


def test_track_paths_are_relative_to_the_session(session):
    paths = [resource.get("path") for resource in session.iter("Resource")]

    assert all(not Path(path).is_absolute() for path in paths)
    assert all(path.startswith("..") for path in paths)


def test_annotations_appear_in_the_feature_panel(contrast, tmp_path):
    config = Config.load(PROJECT_ROOT / "config" / "config.yaml")
    tree = build_igv_session(
        config,
        select_loci(PEAKS, contrast),
        session_directory=tmp_path,
        annotations={"atacseq peaks": "results/counts/atacseq/peaks.bed"},
        project_root=PROJECT_ROOT,
    )

    panels = {panel.get("name"): panel for panel in tree.getroot().iter("Panel")}
    names = [track.get("name") for track in panels["FeaturePanel"]]

    assert names == ["atacseq peaks"]


# ---------------------------------------------------------------------------
# Batch script
# ---------------------------------------------------------------------------


def test_batch_script_visits_every_locus(contrast):
    loci = select_loci(PEAKS, contrast)
    script = igv_batch_script(loci, snapshot_directory="snapshots")

    assert script.count("goto ") == len(loci)
    assert script.count("snapshot ") == len(loci)
    assert "snapshotDirectory snapshots" in script


def test_batch_script_names_snapshots_after_the_gene(contrast):
    script = igv_batch_script(select_loci(PEAKS, contrast), "snapshots")

    assert "snapshot kidney_promoter_1_Best.png" in script
