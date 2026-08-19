import re

import pandas as pd

from epi.tables import TableError


CONTROL_ACCESSION_PATTERN = re.compile(r"ENCFF[A-Z0-9]+")

REQUIRED_EXPERIMENT_COLUMNS = {
    "tissue",
    "mark",
    "experiment_accession",
    "status",
}

REQUIRED_FASTQ_COLUMNS = {
    "file_accession",
    "experiment_accession",
    "biological_replicates",
    "technical_replicates",
    "run_type",
    "read_length",
    "file_size_bytes",
    "download_url",
    "controlled_by",
    "file_status",
}


def _require_columns(
    table: pd.DataFrame,
    required: set[str],
    source: str,
) -> None:
    missing = required - set(table.columns)

    if missing:
        raise TableError(
            f"{source} is missing required columns: "
            f"{', '.join(sorted(missing))}"
        )


def _control_accessions(values: pd.Series) -> list[str]:
    accessions: set[str] = set()

    for value in values:
        accessions.update(
            CONTROL_ACCESSION_PATTERN.findall(str(value))
        )

    return sorted(accessions)


def build_fastq_inventory(
    experiments: pd.DataFrame,
    fastq_tables: dict[str, pd.DataFrame],
) -> pd.DataFrame:
    _require_columns(
        experiments,
        REQUIRED_EXPERIMENT_COLUMNS,
        "Histone experiment manifest",
    )

    experiments = experiments.loc[
        experiments["status"] == "new"
    ].copy()

    rows: list[dict[str, object]] = []

    for experiment in experiments.to_dict(orient="records"):
        accession = str(experiment["experiment_accession"])

        if accession not in fastq_tables:
            raise TableError(
                f"No FASTQ metadata found for {accession}"
            )

        fastqs = fastq_tables[accession]

        _require_columns(
            fastqs,
            REQUIRED_FASTQ_COLUMNS,
            f"{accession} FASTQ metadata",
        )

        if fastqs.empty:
            raise TableError(
                f"No FASTQ records found for {accession}"
            )

        observed_experiments = set(
            fastqs["experiment_accession"]
        )

        if observed_experiments != {accession}:
            raise TableError(
                f"{accession} FASTQ metadata contains unexpected "
                f"experiment accessions: "
                f"{sorted(observed_experiments)}"
            )

        duplicated = fastqs["file_accession"].duplicated()

        if duplicated.any():
            duplicate_accessions = sorted(
                fastqs.loc[
                    duplicated,
                    "file_accession",
                ].unique()
            )

            raise TableError(
                f"{accession} contains duplicate FASTQ files: "
                f"{duplicate_accessions}"
            )

        statuses = set(fastqs["file_status"])

        if statuses != {"released"}:
            raise TableError(
                f"{accession} contains unexpected file statuses: "
                f"{sorted(statuses)}"
            )

        if (fastqs["download_url"] == "").any():
            raise TableError(
                f"{accession} contains FASTQs without download URLs"
            )

        run_types = sorted(
            value
            for value in fastqs["run_type"].unique()
            if value
        )

        if len(run_types) != 1:
            raise TableError(
                f"{accession} contains inconsistent run types: "
                f"{run_types}"
            )

        biological_replicates = sorted(
            value
            for value in fastqs[
                "biological_replicates"
            ].unique()
            if value
        )

        read_lengths = sorted(
            {
                int(value)
                for value in fastqs["read_length"]
                if value
            }
        )

        file_sizes = pd.to_numeric(
            fastqs["file_size_bytes"],
            errors="raise",
        )

        signal_size_bytes = int(file_sizes.sum())

        control_accessions = _control_accessions(
            fastqs["controlled_by"]
        )

        if not control_accessions:
            raise TableError(
                f"No controls found for {accession}"
            )

        rows.append(
            {
                "tissue": experiment["tissue"],
                "mark": experiment["mark"],
                "experiment_accession": accession,
                "n_biological_replicates": len(
                    biological_replicates
                ),
                "biological_replicates": ",".join(
                    biological_replicates
                ),
                "n_fastqs": len(fastqs),
                "run_type": run_types[0],
                "read_lengths": ",".join(
                    str(length)
                    for length in read_lengths
                ),
                "signal_size_bytes": signal_size_bytes,
                "signal_size_gib": round(
                    signal_size_bytes / (1024**3),
                    3,
                ),
                "n_control_files": len(
                    control_accessions
                ),
                "control_file_accessions": ",".join(
                    control_accessions
                ),
            }
        )

    return pd.DataFrame(rows)

def build_control_manifest(
    experiments: pd.DataFrame,
    fastq_tables: dict[str, pd.DataFrame],
) -> pd.DataFrame:
    _require_columns(
        experiments,
        REQUIRED_EXPERIMENT_COLUMNS,
        "Histone experiment manifest",
    )

    experiments = experiments.loc[
        experiments["status"] == "new"
    ].copy()

    rows: list[dict[str, object]] = []

    for experiment in experiments.to_dict(orient="records"):
        accession = str(experiment["experiment_accession"])

        if accession not in fastq_tables:
            raise TableError(
                f"No FASTQ metadata found for {accession}"
            )

        fastqs = fastq_tables[accession]

        _require_columns(
            fastqs,
            REQUIRED_FASTQ_COLUMNS,
            f"{accession} FASTQ metadata",
        )

        for biological_replicate, replicate_fastqs in fastqs.groupby(
            "biological_replicates",
            sort=True,
        ):
            control_accessions = _control_accessions(
                replicate_fastqs["controlled_by"]
            )

            if len(control_accessions) != 1:
                raise TableError(
                    f"{accession} biological replicate "
                    f"{biological_replicate} maps to "
                    f"{len(control_accessions)} controls: "
                    f"{control_accessions}"
                )

            signal_accessions = sorted(
                replicate_fastqs["file_accession"].unique()
            )

            rows.append(
                {
                    "tissue": experiment["tissue"],
                    "mark": experiment["mark"],
                    "experiment_accession": accession,
                    "biological_replicate": biological_replicate,
                    "n_signal_fastqs": len(signal_accessions),
                    "signal_fastq_accessions": ",".join(
                        signal_accessions
                    ),
                    "control_file_accession": control_accessions[0],
                }
            )

    control_manifest = pd.DataFrame(rows)

    return control_manifest.sort_values(
        [
            "tissue",
            "mark",
            "experiment_accession",
            "biological_replicate",
        ]
    ).reset_index(drop=True)