"""Download manifests for the raw FASTQ files of the selected ENCODE experiments.

Only released FASTQ files whose output type is "reads" are considered, and
nothing is downloaded unless ``--download`` is given.

Examples
--------
Write the manifests and print the total download size::

    python -m epi.encode

Download every file, resuming a partial run::

    python -m epi.encode --download

Work against a different project directory::

    python -m epi.encode --root /path/to/project
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from pathlib import Path
from typing import Any
from urllib.parse import urljoin

import requests


ENCODE_BASE_URL = "https://www.encodeproject.org"
SEARCH_URL = f"{ENCODE_BASE_URL}/search/"

EXPERIMENTS: dict[str, dict[str, str]] = {
    "ENCSR032HKE": {
        "assay": "ATAC-seq",
        "tissue": "liver",
        "target": "ATAC",
    },
    "ENCSR758IRM": {
        "assay": "ATAC-seq",
        "tissue": "kidney",
        "target": "ATAC",
    },
    "ENCSR075SNV": {
        "assay": "ChIP-seq",
        "tissue": "liver",
        "target": "H3K27ac",
    },
    "ENCSR742WLX": {
        "assay": "ChIP-seq control",
        "tissue": "liver",
        "target": "input",
    },
    "ENCSR057SHA": {
        "assay": "ChIP-seq",
        "tissue": "kidney",
        "target": "H3K27ac",
    },
    "ENCSR091DHJ": {
        "assay": "ChIP-seq control",
        "tissue": "kidney",
        "target": "input",
    },
}

FASTQ_METADATA_FIELDS = [
    "file_accession",
    "experiment_accession",
    "biological_replicates",
    "technical_replicates",
    "run_type",
    "paired_end",
    "paired_with",
    "read_length",
    "file_size_bytes",
    "md5sum",
    "download_url",
    "controlled_by",
    "file_status",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create ENCODE raw-FASTQ manifests and optionally download the files."
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path.cwd(),
        help="Project root directory. Default: current directory.",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download the FASTQ files after creating the manifests.",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=60,
        help="HTTP timeout in seconds. Default: 60.",
    )
    return parser.parse_args()


def as_csv_value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, list):
        return ",".join(str(item) for item in value)
    return str(value)

def is_released_raw_fastq(record: dict[str, Any]) -> bool:
    return (
        record.get("status") == "released"
        and record.get("file_format") == "fastq"
        and record.get("output_type") == "reads"
    )


def is_released_raw_fastq_metadata_row(row: dict[str, str]) -> bool:
    return (
        row.get("File format") == "fastq"
        and row.get("Output type") == "reads"
        and row.get("File Status") == "released"
    )


def read_encode_metadata(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader)

def fetch_fastq_records(
    session: requests.Session,
    experiment_accession: str,
    timeout: int,
) -> list[dict[str, Any]]:
    params = {
        "type": "File",
        "dataset": f"/experiments/{experiment_accession}/",
        "file_format": "fastq",
        "status": "released",
        "limit": "all",
        "frame": "object",
        "format": "json",
    }

    response = session.get(SEARCH_URL, params=params, timeout=timeout)
    response.raise_for_status()
    payload = response.json()

    records: list[dict[str, Any]] = []
    for record in payload.get("@graph", []):
        if is_released_raw_fastq(record):
            records.append(record)

    if not records:
        raise RuntimeError(
            f"No released raw FASTQ records were found for {experiment_accession}."
        )

    return records


def download_url(record: dict[str, Any]) -> str:
    href = record.get("href")
    if href:
        return urljoin(ENCODE_BASE_URL, str(href))

    accession = record["accession"]
    return (
        f"{ENCODE_BASE_URL}/files/{accession}/@@download/"
        f"{accession}.fastq.gz"
    )


def human_size(num_bytes: int) -> str:
    size = float(num_bytes)
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if size < 1024 or unit == "TiB":
            return f"{size:.2f} {unit}"
        size /= 1024
    return f"{num_bytes} B"


def md5sum(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(
    session: requests.Session,
    url: str,
    destination: Path,
    expected_md5: str,
    timeout: int,
) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_suffix(destination.suffix + ".part")

    existing_bytes = partial.stat().st_size if partial.exists() else 0
    headers = {"Range": f"bytes={existing_bytes}-"} if existing_bytes else {}

    with session.get(
        url,
        headers=headers,
        stream=True,
        timeout=timeout,
    ) as response:
        # A server may ignore Range and return the complete file.
        if existing_bytes and response.status_code == 200:
            existing_bytes = 0
            partial.unlink(missing_ok=True)

        response.raise_for_status()
        mode = "ab" if existing_bytes else "wb"

        with partial.open(mode) as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    handle.write(chunk)

    partial.replace(destination)

    if expected_md5:
        observed = md5sum(destination)
        if observed.lower() != expected_md5.lower():
            raise RuntimeError(
                f"MD5 mismatch for {destination.name}: "
                f"expected {expected_md5}, observed {observed}"
            )

def normalize_fastq_metadata_row(row: dict[str, str]) -> dict[str, str | int]:
    return {
        "file_accession": row["File accession"],
        "experiment_accession": row["Experiment accession"],
        "biological_replicates": row.get("Biological replicate(s)", ""),
        "technical_replicates": row.get("Technical replicate(s)", ""),
        "run_type": row.get("Run type", ""),
        "paired_end": row.get("Paired end", ""),
        "paired_with": row.get("Paired with", ""),
        "read_length": row.get("Read length", ""),
        "file_size_bytes": int(row.get("Size") or 0),
        "md5sum": row.get("md5sum", ""),
        "download_url": row.get("File download URL", ""),
        "controlled_by": row.get("Controlled by", ""),
        "file_status": row.get("File Status", ""),
    }


def extract_fastq_metadata(
    rows: list[dict[str, str]],
) -> list[dict[str, str | int]]:
    fastq_rows = [
        normalize_fastq_metadata_row(row)
        for row in rows
        if is_released_raw_fastq_metadata_row(row)
    ]

    fastq_rows.sort(
        key=lambda row: (
            str(row["experiment_accession"]),
            str(row["biological_replicates"]),
            str(row["technical_replicates"]),
            str(row["paired_end"]),
            str(row["file_accession"]),
        )
    )

    return fastq_rows

def write_fastq_metadata(
    rows: list[dict[str, str | int]],
    path: Path,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=FASTQ_METADATA_FIELDS,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

def extract_fastq_metadata_file(
    input_path: Path,
    output_path: Path,
) -> None:
    rows = read_encode_metadata(input_path)
    fastq_rows = extract_fastq_metadata(rows)

    if not fastq_rows:
        raise RuntimeError(
            f"No released raw FASTQ records found in {input_path}."
        )

    write_fastq_metadata(fastq_rows, output_path)



def main() -> int:
    args = parse_args()
    root = args.root.expanduser().resolve()

    metadata_dir = root / "metadata"
    raw_dir = root / "data" / "raw"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    session = requests.Session()
    session.headers.update(
        {
            "Accept": "application/json",
            "User-Agent": "epigenome-integration-course-project/1.0",
        }
    )

    rows: list[dict[str, str | int]] = []
    seen_accessions: set[str] = set()

    for experiment_accession, experiment_info in EXPERIMENTS.items():
        print(f"Querying {experiment_accession} ...", flush=True)
        records = fetch_fastq_records(
            session=session,
            experiment_accession=experiment_accession,
            timeout=args.timeout,
        )

        for record in records:
            file_accession = str(record["accession"])
            if file_accession in seen_accessions:
                continue
            seen_accessions.add(file_accession)

            local_dir = (
                raw_dir
                / experiment_info["assay"].lower().replace(" ", "_")
                / experiment_info["tissue"]
                / experiment_accession
            )
            local_name = f"{file_accession}.fastq.gz"

            row: dict[str, str | int] = {
                "experiment_accession": experiment_accession,
                "assay": experiment_info["assay"],
                "tissue": experiment_info["tissue"],
                "target": experiment_info["target"],
                "file_accession": file_accession,
                "biological_replicates": as_csv_value(
                    record.get("biological_replicates")
                ),
                "technical_replicates": as_csv_value(
                    record.get("technical_replicates")
                ),
                "run_type": as_csv_value(record.get("run_type")),
                "paired_end": as_csv_value(record.get("paired_end")),
                "paired_with": as_csv_value(record.get("paired_with")),
                "read_length": as_csv_value(record.get("read_length")),
                "file_size_bytes": int(record.get("file_size") or 0),
                "md5sum": as_csv_value(record.get("md5sum")),
                "download_url": download_url(record),
                "local_path": str(local_dir / local_name),
            }
            rows.append(row)

    rows.sort(
        key=lambda row: (
            str(row["assay"]),
            str(row["tissue"]),
            str(row["experiment_accession"]),
            str(row["biological_replicates"]),
            str(row["paired_end"]),
            str(row["file_accession"]),
        )
    )

    manifest_path = metadata_dir / "fastq_manifest.csv"
    urls_path = metadata_dir / "fastq_urls.txt"
    aria2_path = metadata_dir / "aria2_fastqs.txt"

    fieldnames = [
        "experiment_accession",
        "assay",
        "tissue",
        "target",
        "file_accession",
        "biological_replicates",
        "technical_replicates",
        "run_type",
        "paired_end",
        "paired_with",
        "read_length",
        "file_size_bytes",
        "md5sum",
        "download_url",
        "local_path",
    ]

    with manifest_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    with urls_path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(f"{row['download_url']}\n")

    with aria2_path.open("w", encoding="utf-8") as handle:
        for row in rows:
            local_path = Path(str(row["local_path"]))
            handle.write(f"{row['download_url']}\n")
            handle.write(f"  dir={local_path.parent}\n")
            handle.write(f"  out={local_path.name}\n")
            if row["md5sum"]:
                handle.write(f"  checksum=md5={row['md5sum']}\n")
            handle.write("\n")

    total_bytes = sum(int(row["file_size_bytes"]) for row in rows)
    print()
    print(f"FASTQ files found: {len(rows)}")
    print(f"Estimated total download size: {human_size(total_bytes)}")
    print(f"CSV manifest: {manifest_path}")
    print(f"URL list:     {urls_path}")
    print(f"aria2 input:  {aria2_path}")

    if not args.download:
        print()
        print("No files were downloaded.")
        print("Inspect metadata/fastq_manifest.csv first.")
        print("Then download with either:")
        print(f"  aria2c -c -i {aria2_path}")
        print("or rerun this script with --download.")
        return 0

    print()
    for index, row in enumerate(rows, start=1):
        destination = Path(str(row["local_path"]))
        print(
            f"[{index}/{len(rows)}] {row['file_accession']} "
            f"({human_size(int(row['file_size_bytes']))})"
        )
        if destination.exists():
            expected_md5 = str(row["md5sum"])
            if not expected_md5 or md5sum(destination) == expected_md5:
                print("  already present and valid; skipping")
                continue
            print("  existing file failed checksum; downloading again")
            destination.unlink()

        download_file(
            session=session,
            url=str(row["download_url"]),
            destination=destination,
            expected_md5=str(row["md5sum"]),
            timeout=args.timeout,
        )

    print("All downloads completed and checksums verified.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except requests.RequestException as exc:
        print(f"ENCODE request failed: {exc}", file=sys.stderr)
        raise SystemExit(1)
    except RuntimeError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        raise SystemExit(1)
