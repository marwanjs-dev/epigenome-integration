"""Environment checks that fail before an expensive workflow starts."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import Iterable

from epi.config import Config


class PreflightError(RuntimeError):
    """Raised when required tools, references, or analysis inputs are absent."""


TOOL_HINTS = {
    "bedtools": "install bedtools (for example: apt install bedtools)",
    "Rscript": "install R, then restore DESeq2 with Rscript -e 'renv::restore()'",
    "computeMatrix": "install deepTools",
    "plotHeatmap": "install deepTools",
    "plotProfile": "install deepTools",
    "bigwigCompare": "install deepTools",
    "nextflow": "install Nextflow",
    "docker": "install Docker and make sure the daemon is available",
    "seqkit": "install SeqKit",
}

TOOLS = {
    "config": (),
    "upstream": ("nextflow", "docker", "seqkit"),
    "downstream": ("bedtools", "Rscript"),
    "signal": ("computeMatrix", "plotHeatmap", "plotProfile"),
    "control": ("computeMatrix", "plotHeatmap", "plotProfile", "bigwigCompare"),
}


def _path(value: str, project_root: Path) -> Path:
    path = Path(value).expanduser()
    return path if path.is_absolute() else project_root / path


def _required_tools(scope: str) -> tuple[str, ...]:
    if scope == "all":
        return tuple(dict.fromkeys(tool for tools in TOOLS.values() for tool in tools))
    return TOOLS[scope]


def _reference_paths(config: Config, scope: str) -> Iterable[tuple[str, str, bool]]:
    reference = config.section("reference")
    if scope in {"upstream", "all"}:
        yield "FASTA", reference["fasta"], False
        yield "GTF", reference["gtf"], False
        yield "gene BED", reference["gene_bed"], False
        yield "BWA index", reference["bwa_index"], True
        yield "blacklist", reference["blacklist"], False
    elif scope == "downstream":
        yield "GTF", reference["gtf"], False


def _track_paths(config: Config, scope: str) -> Iterable[tuple[str, str, bool]]:
    if scope not in {"signal", "control", "all"}:
        return

    groups = ["atac", "h3k27ac"]
    if scope in {"control", "all"}:
        groups.append("input")
    for track in config.tracks(groups):
        yield f"signal track ({track.label})", track.path, False


def check_environment(
    config: Config,
    *,
    scope: str,
    project_root: Path,
    check_tools: bool = True,
    check_files: bool = True,
) -> list[str]:
    """Return all environment problems for one pipeline stage."""

    if scope not in {*TOOLS, "all"}:
        raise ValueError(f"Unknown preflight scope: {scope}")

    problems: list[str] = []

    if check_tools:
        for tool in _required_tools(scope):
            if shutil.which(tool) is None:
                problems.append(f"tool '{tool}' was not found on PATH; {TOOL_HINTS[tool]}")

        if scope in {"downstream", "all"} and shutil.which("Rscript"):
            result = subprocess.run(
                [
                    "Rscript",
                    "-e",
                    "if (!requireNamespace('DESeq2', quietly=TRUE)) quit(status=1)",
                ],
                cwd=project_root,
                capture_output=True,
                text=True,
                check=False,
            )
            if result.returncode != 0:
                problems.append(
                    "R package 'DESeq2' is unavailable; run "
                    "Rscript -e 'renv::restore()' from the project root"
                )

    if check_files:
        for label, configured_path, is_directory in (
            *_reference_paths(config, scope),
            *_track_paths(config, scope),
        ):
            path = _path(configured_path, project_root)
            exists = path.is_dir() if is_directory else path.is_file()
            if not exists:
                expected = "directory" if is_directory else "file"
                problems.append(
                    f"{label} {expected} does not exist: {path} "
                    "(update config/config.yaml or create the input)"
                )

    return problems


def run_preflight(
    config: Config,
    *,
    scope: str,
    project_root: Path,
    check_tools: bool = True,
    check_files: bool = True,
) -> None:
    """Raise one readable error containing every failed check."""

    problems = check_environment(
        config,
        scope=scope,
        project_root=project_root,
        check_tools=check_tools,
        check_files=check_files,
    )
    if problems:
        raise PreflightError(
            f"Preflight failed for scope '{scope}':\n"
            + "\n".join(f"  - {problem}" for problem in problems)
        )
