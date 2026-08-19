import csv

HISTONE_EXPERIMENTS = "metadata/chromhmm_histone_experiments.csv"

def load_new_histone_accessions(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)

        return [
            row["experiment_accession"]
            for row in reader
            if row["status"] == "new"
        ]

NEW_HISTONE_ACCESSIONS = load_new_histone_accessions(
    HISTONE_EXPERIMENTS
)

ENCODE_METADATA_PATTERN = (
    "results/chromhmm/preparation/encode_metadata/"
    "{accession}_metadata.tsv"
)

rule histone_metadata:
    input:
        expand(
            ENCODE_METADATA_PATTERN,
            accession=NEW_HISTONE_ACCESSIONS,
        )


rule fetch_encode_histone_metadata:
    input:
        experiments=HISTONE_EXPERIMENTS
    output:
        ENCODE_METADATA_PATTERN
    params:
        url=lambda wildcards: (
            "https://www.encodeproject.org/metadata/"
            f"?type=Experiment&accession={wildcards.accession}"
        )

    shell:
        """
        mkdir -p $(dirname {output})

        curl \
            --location \
            --fail \
            --silent \
            --show-error \
            --retry 3 \
            "{params.url}" \
            --output "{output}"
        """

HISTONE_MARKS_FASTQ_METADATA = (
    "results/chromhmm/preparation/fastq_metadata/"
    "{accession}_fastqs.tsv"
)

rule extract_encode_fastq_metadata:
    input:
        metadata=ENCODE_METADATA_PATTERN
    output:
        fastqs=HISTONE_MARKS_FASTQ_METADATA
    shell:
        """
        uv run epi extract-fastq-metadata \
            --input "{input.metadata}" \
            --output "{output.fastqs}"
        """

rule histone_fastq_metadata:
    input:
        expand(
            HISTONE_MARKS_FASTQ_METADATA,
            accession=NEW_HISTONE_ACCESSIONS,
        )

HISTONE_FASTQ_INVENTORY = (
    "results/chromhmm/preparation/"
    "histone_fastq_inventory.tsv"
)

rule build_histone_fastq_inventory:
    input:
        experiments=HISTONE_EXPERIMENTS,
        fastq_metadata=expand(
            HISTONE_MARKS_FASTQ_METADATA,
            accession=NEW_HISTONE_ACCESSIONS,
        )
    output:
        inventory=HISTONE_FASTQ_INVENTORY
    shell:
        """
        uv run epi build-histone-fastq-inventory \
            --experiments "{input.experiments}" \
            --fastq-metadata {input.fastq_metadata:q} \
            --output "{output.inventory}"
        """

rule histone_fastq_inventory:
    input:
        HISTONE_FASTQ_INVENTORY

HISTONE_CONTROL_MANIFEST = (
    "results/chromhmm/preparation/"
    "histone_control_manifest.tsv"
)

rule build_histone_control_manifest:
    input:
        experiments=HISTONE_EXPERIMENTS,
        fastq_metadata=expand(
            HISTONE_MARKS_FASTQ_METADATA,
            accession=NEW_HISTONE_ACCESSIONS,
        )
    output:
        manifest=HISTONE_CONTROL_MANIFEST
    shell:
        """
        uv run epi build-histone-control-manifest \
            --experiments "{input.experiments}" \
            --fastq-metadata {input.fastq_metadata:q} \
            --output "{output.manifest}"
        """

rule histone_control_manifest:
    input:
        HISTONE_CONTROL_MANIFEST