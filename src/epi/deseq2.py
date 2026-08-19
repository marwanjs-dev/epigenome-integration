"""Running the DESeq2 step, which lives in R because DESeq2 does."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import Any

#: Location of the R entry point, relative to the repository root.
SCRIPT = Path("src/R/deseq2/main.R")


def build_command(
    assay: dict[str, Any],
    contrast,
    differential: dict[str, Any],
    counts: Path,
    metadata: Path,
    outdir: Path,
    script: Path = SCRIPT,
) -> list[str]:
    """Assemble the ``Rscript`` invocation for one assay."""

    return [
        "Rscript",
        str(script),
        "--counts", str(counts),
        "--metadata", str(metadata),
        "--outdir", str(outdir),
        "--prefix", assay["prefix"],
        "--title", assay["title"],
        "--signal", assay["signal"],
        "--reference", contrast.reference,
        "--treatment", contrast.treatment,
        "--padj", str(differential["padj_threshold"]),
        "--log2fc", str(differential["log2fc_threshold"]),
        "--min-count", str(differential["min_count"]),
        "--min-samples", str(differential["min_samples"]),
    ]


def run(command: list[str]) -> None:
    """Run ``Rscript``, turning a missing R install into a clear message."""

    if shutil.which("Rscript") is None:
        raise RuntimeError(
            "Rscript was not found on PATH. DESeq2 runs in R; install R and "
            "restore the project library with `Rscript -e 'renv::restore()'`."
        )

    subprocess.run(command, check=True)
