"""Functional enrichment of the coordinated regulatory genes, via g:Profiler.

Promoter and distal peaks get separate, matched backgrounds. Testing distal
genes against a promoter universe would just rediscover that promoters sit near
different genes than enhancers do.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

from epi.config import Contrast
from epi.tables import TableError, read_tsv, require_columns

GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"

REQUEST_TIMEOUT_SECONDS = 120

#: Result columns kept from a g:Profiler response, in order.
RESULT_COLUMNS = [
    "source",
    "native",
    "name",
    "p_value",
    "significant",
    "query_size",
    "intersection_size",
    "term_size",
    "effective_domain_size",
    "precision",
    "recall",
]


@dataclass(frozen=True)
class GeneSet:
    """One enrichment test: a foreground and the background it is matched to."""

    name: str
    region_type: str
    regulatory_class: str

    @property
    def foreground_file(self) -> str:
        return f"{self.name}_genes.tsv"

    @property
    def background_file(self) -> str:
        return f"background_{self.region_type}_genes.tsv"

    @property
    def result_file(self) -> str:
        return f"{self.name}_enrichment.tsv"


def gene_sets(contrast: Contrast) -> list[GeneSet]:
    """Enumerate the four tests: each coordinated direction x region type."""

    return [
        GeneSet(
            name=f"{tissue}_{region_type}",
            region_type=region_type,
            regulatory_class=f"{tissue}_coordinated",
        )
        for region_type in ("promoter", "distal")
        for tissue in (contrast.treatment, contrast.reference)
    ]


def unique_genes(peaks: pd.DataFrame) -> pd.DataFrame:
    """Reduce annotated peaks to their distinct nearest genes."""

    return (
        peaks[["nearest_gene_id", "nearest_gene_name"]]
        .dropna()
        .drop_duplicates(subset="nearest_gene_id")
        .sort_values("nearest_gene_id")
        .reset_index(drop=True)
    )


def build_gene_sets(
    foreground: pd.DataFrame,
    background: pd.DataFrame,
    contrast: Contrast,
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    """Derive every foreground and background gene list.

    Returns ``(tables, summary)`` where ``tables`` maps file stems to gene
    tables. Raises if a foreground gene is absent from its own background,
    which would make the enrichment statistics meaningless.
    """

    required = [
        "regulatory_class",
        "region_type",
        "nearest_gene_id",
        "nearest_gene_name",
    ]
    require_columns(foreground, required, "Foreground table")
    require_columns(background, required, "Background table")

    tables: dict[str, pd.DataFrame] = {}
    universes: dict[str, set[str]] = {}

    for region_type in ("promoter", "distal"):
        genes = unique_genes(background[background["region_type"] == region_type])
        tables[f"background_{region_type}_genes"] = genes
        universes[region_type] = set(genes["nearest_gene_id"])

    rows = []

    for gene_set in gene_sets(contrast):
        selected = foreground[
            foreground["regulatory_class"].eq(gene_set.regulatory_class)
            & foreground["region_type"].eq(gene_set.region_type)
        ]
        genes = unique_genes(selected)

        universe = universes[gene_set.region_type]
        missing = sorted(set(genes["nearest_gene_id"]) - universe)

        if missing:
            raise TableError(
                f"{gene_set.name}: foreground genes are missing from the "
                f"matched background: {missing[:5]}"
            )

        tables[f"{gene_set.name}_genes"] = genes

        rows.append(
            {
                "gene_set": gene_set.foreground_file,
                "foreground_gene_count": len(genes),
                "background_gene_count": len(universe),
                "region_type": gene_set.region_type,
                "regulatory_class": gene_set.regulatory_class,
            }
        )

    return tables, pd.DataFrame(rows)


def read_gene_ids(path: Path) -> list[str]:
    """Read the distinct Ensembl gene IDs from a gene-set file."""

    genes = read_tsv(path)
    require_columns(genes, ["nearest_gene_id"], str(path))

    ids = (
        genes["nearest_gene_id"]
        .dropna()
        .astype(str)
        .drop_duplicates()
        .tolist()
    )

    if not ids:
        raise TableError(f"No gene IDs were found in {path}.")

    return ids


def query_gprofiler(
    query: list[str],
    background: list[str],
    settings: dict[str, Any],
) -> list[dict]:
    """POST one enrichment query to g:Profiler and return its result records."""

    payload = {
        "organism": settings["organism"],
        "query": query,
        "background": background,
        "domain_scope": "custom",
        "sources": settings["sources"],
        "user_threshold": settings["user_threshold"],
        "significance_threshold_method": "fdr",
        "no_evidences": True,
    }

    request = Request(
        GPROFILER_URL,
        data=json.dumps(payload).encode("utf-8"),
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "epigenome-integration",
        },
        method="POST",
    )

    try:
        with urlopen(request, timeout=REQUEST_TIMEOUT_SECONDS) as response:
            body = json.loads(response.read().decode("utf-8"))
    except HTTPError as error:
        detail = error.read().decode("utf-8", errors="replace")
        raise RuntimeError(
            f"g:Profiler returned HTTP {error.code}:\n{detail}"
        ) from error
    except URLError as error:
        raise RuntimeError("Could not reach g:Profiler.") from error

    if "result" not in body:
        raise RuntimeError("The g:Profiler response contained no 'result'.")

    return body["result"]


def tidy_results(results: list[dict]) -> pd.DataFrame:
    """Select and sort the g:Profiler columns worth keeping."""

    if not results:
        return pd.DataFrame(columns=RESULT_COLUMNS)

    frame = pd.DataFrame(results)
    frame = frame[[column for column in RESULT_COLUMNS if column in frame.columns]]

    if "p_value" in frame.columns:
        frame = frame.sort_values(["p_value", "source"])

    return frame.reset_index(drop=True)


def top_terms(
    results: pd.DataFrame,
    sources: list[str],
    limit: int,
) -> pd.DataFrame:
    """Take the most significant terms from the sources worth plotting."""

    if results.empty:
        return results

    selected = results[results["source"].isin(sources)]

    if selected.empty:
        return selected

    selected = selected.sort_values("p_value").head(limit).copy()
    selected["minus_log10_pvalue"] = -np.log10(selected["p_value"])

    return selected
