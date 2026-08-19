"""Figures. Every function takes a prepared table and writes one file."""

from __future__ import annotations

from pathlib import Path

import matplotlib

# Chosen before pyplot is imported so the pipeline runs without a display.
matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402


def _save(figure, path: Path, **kwargs) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, **kwargs)
    plt.close(figure)

    return path


def region_distribution(percentages: pd.DataFrame, path: Path) -> Path:
    """Stacked bars showing promoter/distal split per coordinated direction."""

    labels = {
        name: name.replace("_", " ").capitalize() for name in percentages.index
    }

    axes = percentages.rename(index=labels).plot(
        kind="bar", stacked=True, figsize=(8, 6)
    )
    axes.set_ylabel("Percentage of integrated regulatory peaks")
    axes.set_xlabel("")
    axes.set_title("Genomic context of coordinated ATAC-H3K27ac changes")
    axes.legend(title="Region type")
    plt.xticks(rotation=0)
    plt.tight_layout()

    return _save(axes.get_figure(), path)


def enrichment_terms(terms: pd.DataFrame, title: str, path: Path) -> Path:
    """Dot plot of enriched terms; dot area scales with the gene overlap."""

    ordered = terms.sort_values("minus_log10_pvalue", ascending=True)
    height = max(6, len(ordered) * 0.45)

    figure, axes = plt.subplots(figsize=(10, height))
    axes.scatter(
        ordered["minus_log10_pvalue"],
        ordered["name"],
        s=ordered["intersection_size"] * 8,
    )
    axes.set_xlabel("-log10(adjusted p-value)")
    axes.set_ylabel("")
    axes.set_title(title)
    axes.grid(axis="x", alpha=0.25)
    plt.tight_layout()

    return _save(figure, path, bbox_inches="tight")
