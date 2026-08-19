"""Loading of ``config/config.yaml``.

The pipeline has one contrast (kidney vs liver) whose tissue names appear in
class labels, plot titles and output file names. Deriving those names from the
configuration instead of hard-coding them is what lets the same code serve a
different comparison later.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
import yaml

DEFAULT_CONFIG_PATH = Path("config/config.yaml")
DEFAULT_SCHEMA_PATH = Path("config/config.schema.yaml")


class ConfigError(RuntimeError):
    """Raised when the pipeline configuration does not match its schema."""


def validate_config(
    raw: dict[str, Any],
    schema_path: Path | str = DEFAULT_SCHEMA_PATH,
) -> None:
    """Validate a configuration mapping and report every problem at once."""

    path = Path(schema_path)
    if not path.is_file():
        raise ConfigError(f"Configuration schema does not exist: {path}")

    try:
        with path.open(encoding="utf-8") as handle:
            schema = yaml.safe_load(handle)
    except yaml.YAMLError as error:
        raise ConfigError(f"Could not parse configuration schema {path}: {error}") from error

    validator = Draft202012Validator(schema)
    errors = sorted(
        validator.iter_errors(raw),
        key=lambda error: [str(part) for part in error.absolute_path],
    )
    if not errors:
        return

    details = []
    for error in errors:
        location = ".".join(str(part) for part in error.absolute_path) or "<root>"
        details.append(f"  - {location}: {error.message}")

    raise ConfigError(
        f"Configuration validation failed for {path}:\n" + "\n".join(details)
    )


@dataclass(frozen=True)
class Contrast:
    """The two conditions being compared, and the labels derived from them."""

    reference: str
    treatment: str

    @property
    def coordinated_classes(self) -> list[str]:
        """Classes where accessibility and histone signal move together."""

        return [
            f"{self.treatment}_coordinated",
            f"{self.reference}_coordinated",
        ]

    def classify(self, atac_log2fc: float, mark_log2fc: float) -> str:
        """Name the regulatory pattern of a single overlapping peak pair."""

        if atac_log2fc > 0 and mark_log2fc > 0:
            return f"{self.treatment}_coordinated"

        if atac_log2fc < 0 and mark_log2fc < 0:
            return f"{self.reference}_coordinated"

        if atac_log2fc > 0 and mark_log2fc < 0:
            return f"discordant_atac_{self.treatment}"

        if atac_log2fc < 0 and mark_log2fc > 0:
            return f"discordant_atac_{self.reference}"

        return "zero_effect"


@dataclass(frozen=True)
class Promoter:
    """The window around a TSS that makes a peak a promoter peak."""

    upstream: int
    downstream: int

    def interval(self, tss: int, strand: str) -> tuple[int, int]:
        """Return the promoter interval around ``tss``, oriented by strand.

        The window is defined relative to transcription direction, so on the
        minus strand the genomic coordinates are mirrored.
        """

        if strand == "+":
            start, end = tss - self.upstream, tss + self.downstream
        elif strand == "-":
            start, end = tss - self.downstream, tss + self.upstream
        else:
            raise ValueError(f"Unexpected strand: {strand!r}")

        return max(0, start), end


@dataclass(frozen=True)
class Track:
    """One BigWig in a signal plot, with the label it gets in the figure."""

    group: str
    sample: str
    path: str

    #: How a group key is spelled in a figure legend.
    DISPLAY_NAMES = {"atac": "ATAC", "h3k27ac": "H3K27ac", "input": "Input"}

    @property
    def assay(self) -> str:
        return self.group

    @property
    def tissue(self) -> str:
        return self.sample.rsplit("_rep", 1)[0]

    @property
    def replicate(self) -> int:
        return int(self.sample.rsplit("_rep", 1)[1])

    @property
    def label(self) -> str:
        """A readable label, for example ``Kidney ATAC R1``."""

        name = self.DISPLAY_NAMES.get(self.group, self.group)

        return f"{self.tissue.capitalize()} {name} R{self.replicate}"


@dataclass(frozen=True)
class Config:
    """Parsed ``config.yaml``, with the sections the code actually reads."""

    raw: dict[str, Any]

    @classmethod
    def load(cls, path: Path | str = DEFAULT_CONFIG_PATH) -> Config:
        config_path = Path(path)
        try:
            with config_path.open(encoding="utf-8") as handle:
                raw = yaml.safe_load(handle) or {}
        except yaml.YAMLError as error:
            raise ConfigError(f"Could not parse configuration {config_path}: {error}") from error

        if not isinstance(raw, dict):
            raise ConfigError(
                f"Configuration root must be a mapping, got {type(raw).__name__}."
            )

        schema_path = config_path.with_name("config.schema.yaml")
        if not schema_path.is_file():
            schema_path = DEFAULT_SCHEMA_PATH
        validate_config(raw, schema_path)
        return cls(raw)

    def section(self, name: str) -> dict[str, Any]:
        value = self.raw.get(name)

        if not isinstance(value, dict):
            raise KeyError(f"config.yaml is missing the '{name}' section.")

        return value

    @cached_property
    def contrast(self) -> Contrast:
        return Contrast(**self.section("contrast"))

    @cached_property
    def promoter(self) -> Promoter:
        return Promoter(**self.section("promoter"))

    @cached_property
    def enrichment(self) -> dict[str, Any]:
        return self.section("enrichment")

    @cached_property
    def differential(self) -> dict[str, Any]:
        return self.section("differential")

    @cached_property
    def signal(self) -> dict[str, Any]:
        return self.section("signal")

    def tracks(self, groups: list[str] | None = None) -> list[Track]:
        """List the signal tracks in the order they should be plotted.

        Group order comes first, sample order second, so every group appears
        with its samples in the same sequence. Pass ``groups`` to override the
        configured selection, for example to add ``input`` for a control plot.
        """

        signal = self.signal
        samples = signal["samples"]
        tracks: list[Track] = []

        for group in groups if groups is not None else signal["groups"]:
            if group not in signal:
                raise KeyError(
                    f"config.yaml lists signal group {group!r} but defines no "
                    "tracks for it."
                )

            for sample in samples:
                if sample not in signal[group]:
                    raise KeyError(
                        f"config.yaml has no {sample!r} track in signal group "
                        f"{group!r}."
                    )

                tracks.append(Track(group, sample, signal[group][sample]))

        return tracks
