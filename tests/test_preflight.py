"""Configuration-schema and dependency-preflight tests."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path

import pytest

from epi.config import Config, ConfigError, validate_config
from epi.preflight import check_environment, run_preflight

from conftest import PROJECT_ROOT


def test_committed_configuration_matches_schema():
    Config.load(PROJECT_ROOT / "config" / "config.yaml")


def test_schema_reports_the_exact_missing_section():
    with pytest.raises(ConfigError, match=r"<root>.*'signal' is a required property"):
        validate_config({}, PROJECT_ROOT / "config" / "config.schema.yaml")


def test_preflight_reports_missing_tool_and_reference(monkeypatch, config, tmp_path):
    monkeypatch.setattr("epi.preflight.shutil.which", lambda command: None)
    raw = deepcopy(config.raw)
    raw["reference"]["gtf"] = "references/missing.gtf"

    problems = check_environment(
        Config(raw),
        scope="downstream",
        project_root=tmp_path,
    )

    assert any("tool 'bedtools'" in problem for problem in problems)
    assert any("tool 'Rscript'" in problem for problem in problems)
    assert any("GTF file does not exist" in problem for problem in problems)


def test_config_only_preflight_needs_no_external_environment(config, tmp_path):
    run_preflight(config, scope="config", project_root=tmp_path)


def test_relative_track_paths_are_resolved_from_project_root(config, tmp_path):
    monkeypatch_target = "epi.preflight.shutil.which"
    # Tools are irrelevant to this file-resolution check.
    problems = check_environment(
        config,
        scope="signal",
        project_root=tmp_path,
        check_tools=False,
    )

    assert len(problems) == 8
    assert all(str(Path(tmp_path) / "results") in problem for problem in problems)
