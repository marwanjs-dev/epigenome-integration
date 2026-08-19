"""Configuration parsing, especially the signal-track ordering.

Track order decides what the heatmap looks like, so it is worth pinning down:
a silent reordering would change the figure without changing any number.
"""

from __future__ import annotations

import pytest

from epi.config import Config, Contrast, Track

from conftest import PROJECT_ROOT

SIGNAL = {
    "upstream": 2000,
    "downstream": 2000,
    "bin_size": 50,
    "groups": ["atac", "h3k27ac"],
    "samples": ["kidney_rep1", "kidney_rep2", "liver_rep1", "liver_rep2"],
    "atac": {
        "kidney_rep1": "k1.bw",
        "kidney_rep2": "k2.bw",
        "liver_rep1": "l1.bw",
        "liver_rep2": "l2.bw",
    },
    "h3k27ac": {
        "kidney_rep1": "hk1.bw",
        "kidney_rep2": "hk2.bw",
        "liver_rep1": "hl1.bw",
        "liver_rep2": "hl2.bw",
    },
    "input": {
        "kidney_rep1": "ik1.bw",
        "kidney_rep2": "ik2.bw",
        "liver_rep1": "il1.bw",
        "liver_rep2": "il2.bw",
    },
}


def make_config(**overrides) -> Config:
    return Config({"signal": {**SIGNAL, **overrides}})


def test_tracks_are_grouped_then_ordered_by_sample():
    paths = [track.path for track in make_config().tracks()]

    assert paths == ["k1.bw", "k2.bw", "l1.bw", "l2.bw", "hk1.bw", "hk2.bw", "hl1.bw", "hl2.bw"]


def test_labels_are_readable():
    labels = [track.label for track in make_config().tracks()]

    assert labels[:3] == ["Kidney ATAC R1", "Kidney ATAC R2", "Liver ATAC R1"]
    assert labels[4] == "Kidney H3K27ac R1"


def test_replicates_are_never_merged():
    tracks = make_config().tracks()

    assert len(tracks) == 8
    assert len({track.path for track in tracks}) == 8


def test_input_tracks_are_configured_but_not_plotted():
    plotted = {track.group for track in make_config().tracks()}

    assert plotted == {"atac", "h3k27ac"}
    # Still reachable on request, for the ChIP-versus-input control.
    assert [t.label for t in make_config().tracks(["input"])][0] == "Kidney Input R1"


def test_an_undefined_group_is_reported():
    with pytest.raises(KeyError, match="h3k4me3"):
        make_config(groups=["atac", "h3k4me3"]).tracks()


def test_a_missing_sample_is_reported():
    with pytest.raises(KeyError, match="liver_rep3"):
        make_config(samples=["kidney_rep1", "liver_rep3"]).tracks()


# ---------------------------------------------------------------------------
# The committed configuration
# ---------------------------------------------------------------------------


def test_project_config_lists_eight_plotted_tracks(config):
    tracks = config.tracks()

    assert len(tracks) == 8
    assert [track.label for track in tracks] == [
        "Kidney ATAC R1",
        "Kidney ATAC R2",
        "Liver ATAC R1",
        "Liver ATAC R2",
        "Kidney H3K27ac R1",
        "Kidney H3K27ac R2",
        "Liver H3K27ac R1",
        "Liver H3K27ac R2",
    ]


def test_project_config_bigwigs_exist(config):
    missing = [
        track.path
        for track in config.tracks(["atac", "h3k27ac", "input"])
        if not (PROJECT_ROOT / track.path).exists()
    ]

    if len(missing) == 12:
        pytest.skip("the nf-core pipelines have not been run in this checkout")

    assert missing == []


def test_contrast_drives_the_region_groups(config):
    assert config.contrast.coordinated_classes == [
        "kidney_coordinated",
        "liver_coordinated",
    ]


def test_signal_window_is_symmetric(config):
    assert config.signal["upstream"] == config.signal["downstream"]
    assert config.signal["upstream"] % config.signal["bin_size"] == 0
