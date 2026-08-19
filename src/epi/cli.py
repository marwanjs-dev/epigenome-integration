"""The ``epi`` command line: one entry point for every pipeline step.

Each command is a thin adapter. It reads files, calls one library function,
writes files and prints a short report; the analysis itself lives in the
modules next door, where it can be tested without touching the disk.

Commands are normally invoked by the Snakemake workflow (``snakemake --cores 4``)
but every one of them can be run on its own. Run ``epi --help`` for the list.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Callable

import pandas as pd

from epi import (
    annotation,
    deseq2,
    enrichment,
    genes,
    loci,
    overlaps,
    peaks,
    plots,
    preflight,
    regions,
    encode,
    signal_matrix,
    signal_regions,
    chromhmm,
)
from epi.config import DEFAULT_CONFIG_PATH, Config
from epi.tables import (
    TableError,
    read_bed,
    read_overlap_pairs,
    read_tsv,
    write_tsv,
)

# ---------------------------------------------------------------------------
# Command registry
# ---------------------------------------------------------------------------

Handler = Callable[[argparse.Namespace, Config], None]

_COMMANDS: list[tuple[str, str, Handler]] = []


def command(name: str, help_text: str):
    """Register a function as an ``epi`` subcommand."""

    def register(function: Handler) -> Handler:
        _COMMANDS.append((name, help_text, function))
        return function

    return register


def option(*flags: str, **kwargs):
    """Attach an argparse option to a command. Applied bottom-up."""

    def add(function: Handler) -> Handler:
        options = list(getattr(function, "options", []))
        options.insert(0, (flags, kwargs))
        function.options = options  # type: ignore[attr-defined]
        return function

    return add


def infile(name: str, help_text: str):
    return option(f"--{name}", type=Path, required=True, help=help_text)


def outfile(name: str, help_text: str):
    return option(f"--{name}", type=Path, required=True, help=help_text)


def report(title: str, **items: object) -> None:
    """Print a short, uniform summary of what a command just did."""

    print(title)
    print("=" * len(title))

    width = max((len(key) for key in items), default=0)

    for key, value in items.items():
        label = key.replace("_", " ").capitalize().ljust(width)
        formatted = f"{value:,}" if isinstance(value, int) else value
        print(f"{label}  {formatted}")


# ---------------------------------------------------------------------------
# Peak preparation
# ---------------------------------------------------------------------------


@command("prepare-counts", "Turn a featureCounts matrix into counts + peak BED")
@infile("feature-counts", "featureCounts matrix written by nf-core")
@infile("metadata", "Sample sheet with 'sample' and 'tissue' columns")
@outfile("counts", "Output count matrix, one column per sample")
@outfile("peaks", "Output four-column peak BED file")
def _prepare_counts(args: argparse.Namespace, config: Config) -> None:
    counts, peak_table = peaks.prepare_peak_counts(
        read_tsv(args.feature_counts, comment="#"),
        pd.read_csv(args.metadata),
    )

    write_tsv(counts, args.counts)
    write_tsv(peak_table, args.peaks, header=False)

    report(
        "Peak counts prepared",
        peaks=len(counts),
        samples=", ".join(counts.columns[1:]),
        counts=args.counts,
        coordinates=args.peaks,
    )


@command("attach-coordinates", "Prepend genomic coordinates to DESeq2 results")
@infile("results", "DESeq2 result table with a peak_id column")
@infile("peaks", "Four-column peak BED file")
@outfile("output", "Output coordinate-aware result table")
def _attach_coordinates(args: argparse.Namespace, config: Config) -> None:
    table = peaks.attach_coordinates(
        read_tsv(args.results, dtype={"peak_id": "string"}),
        read_bed(args.peaks, "Peak BED file"),
    )

    write_tsv(table, args.output)
    report("Coordinates attached", peaks=len(table), output=args.output)


@command("run-deseq2", "Run the DESeq2 differential test for one assay")
@option("--assay", required=True, help="Assay key from config.yaml, e.g. atacseq")
@infile("counts", "Count matrix from `epi prepare-counts`")
@infile("metadata", "Sample sheet with 'sample' and 'tissue' columns")
@outfile("outdir", "Directory for result tables, plots and the summary")
def _run_deseq2(args: argparse.Namespace, config: Config) -> None:
    assays = config.section("assays")

    if args.assay not in assays:
        raise TableError(
            f"Unknown assay {args.assay!r}. config.yaml defines: "
            f"{sorted(assays)}"
        )

    deseq2.run(
        deseq2.build_command(
            assay=assays[args.assay],
            contrast=config.contrast,
            differential=config.differential,
            counts=args.counts,
            metadata=args.metadata,
            outdir=args.outdir,
        )
    )


# ---------------------------------------------------------------------------
# ATAC x H3K27ac integration
# ---------------------------------------------------------------------------


@command("classify-overlaps", "Label each overlapping ATAC/H3K27ac peak pair")
@infile("overlaps", "Headerless `bedtools intersect -wa -wb` output")
@outfile("output", "Output classified overlap pairs")
@outfile("summary", "Output metric/value summary")
def _classify_overlaps(args: argparse.Namespace, config: Config) -> None:
    pairs = read_overlap_pairs(
        args.overlaps, overlaps.ATAC, overlaps.MARK, "Overlap file"
    )

    classified = overlaps.classify_overlaps(pairs, config.contrast)
    summary = overlaps.overlap_summary(classified, config.contrast)

    write_tsv(classified, args.output)
    write_tsv(summary, args.summary)

    report(
        "ATAC-seq x H3K27ac overlaps",
        **{row.metric: int(row.value) for row in summary.itertuples()},
        output=args.output,
    )


@command("collapse-peaks", "Reduce classified pairs to one row per ATAC peak")
@infile("classified", "Classified overlaps from `epi classify-overlaps`")
@outfile("output", "Output integrated regulatory peaks")
def _collapse_peaks(args: argparse.Namespace, config: Config) -> None:
    integrated = overlaps.collapse_to_peaks(
        read_tsv(args.classified), config.contrast
    )

    write_tsv(integrated, args.output)

    report(
        "Integrated regulatory peaks",
        peaks=len(integrated),
        **integrated["regulatory_class"].value_counts().to_dict(),
        output=args.output,
    )


@command("collapse-background", "Build the all-tested peak universe")
@infile("overlaps", "Headerless all-tested `bedtools intersect -wa -wb` output")
@outfile("output", "Output background peaks")
def _collapse_background(args: argparse.Namespace, config: Config) -> None:
    pairs = read_overlap_pairs(
        args.overlaps, overlaps.ATAC, overlaps.MARK, "All-tested overlap file"
    )
    background = overlaps.collapse_to_background(pairs)

    write_tsv(background, args.output)

    report(
        "Background peaks",
        overlap_pairs=len(pairs),
        testable_atac_peaks=len(background),
        output=args.output,
    )


# ---------------------------------------------------------------------------
# Gene context
# ---------------------------------------------------------------------------


@command("prepare-tss", "Extract transcript start sites from a GTF annotation")
@infile("gtf", "Reference GTF annotation")
@outfile("output-tsv", "Output full transcript annotation")
@outfile("output-bed", "Output single-base TSS BED file")
def _prepare_tss(args: argparse.Namespace, config: Config) -> None:
    tss = annotation.extract_tss_from_gtf(args.gtf)

    write_tsv(tss, args.output_tsv)
    write_tsv(tss[annotation.TSS_BED_COLUMNS], args.output_bed, header=False)

    report(
        "TSS annotation prepared",
        transcripts=len(tss),
        genes=tss["gene_id"].nunique(),
        annotation=args.output_tsv,
        bed=args.output_bed,
    )


@command("annotate-peaks", "Attach the nearest gene and a promoter/distal call")
@infile("peaks", "Integrated or background peaks")
@infile("tss", "TSS annotation from `epi prepare-tss`")
@outfile("output", "Output annotated peaks")
def _annotate_peaks(args: argparse.Namespace, config: Config) -> None:
    annotated = annotation.annotate_peaks(
        read_tsv(args.peaks, dtype={"chromosome": str}),
        read_tsv(args.tss, dtype={"chromosome": str}),
        config.promoter,
    )

    write_tsv(annotated, args.output)

    report(
        "Peaks annotated",
        peaks=len(annotated),
        nearest_genes=annotated["nearest_gene_id"].nunique(),
        **annotated["region_type"].value_counts().to_dict(),
        output=args.output,
    )


@command("prepare-signal-regions", "Write one region group as a deepTools BED")
@infile("peaks", "Annotated peaks from `epi annotate-peaks`")
@option(
    "--class",
    dest="regulatory_class",
    required=True,
    metavar="CLASS",
    help="Regulatory class to extract, e.g. kidney_coordinated",
)
@option(
    "--region-type",
    choices=["promoter", "distal"],
    help="Restrict to promoter or distal peaks; omit to take both",
)
@option(
    "--anchor",
    choices=sorted(signal_regions.ANCHORS),
    default="peak",
    help="Align on the ATAC peak (default) or on the nearest TSS",
)
@outfile("output", "Output headerless BED file")
def _prepare_signal_regions(args: argparse.Namespace, config: Config) -> None:
    regions = signal_regions.prepare_signal_regions(
        read_tsv(args.peaks, dtype={"chromosome": str}),
        regulatory_class=args.regulatory_class,
        region_type=args.region_type,
        anchor=args.anchor,
    )

    write_tsv(regions, args.output, header=False)

    described = args.regulatory_class

    if args.region_type:
        described += f" / {args.region_type}"

    report(
        f"Signal regions: {described}",
        regions=len(regions),
        chromosomes=regions["chromosome"].nunique(),
        anchor=f"{args.anchor} ({signal_regions.ANCHORS[args.anchor]})",
        columns=len(regions.columns),
        output=args.output,
    )


@command("summarize-signal", "Mean coverage near the anchor, per group and track")
@option(
    "--matrix",
    type=Path,
    action="append",
    required=True,
    metavar="PATH",
    help="computeMatrix output; repeat to combine several region sets",
)
@outfile("output", "Output signal summary TSV")
@option(
    "--comparison",
    type=Path,
    help="Optional path for the compact region-group by tissue table",
)
def _summarize_signal(args: argparse.Namespace, config: Config) -> None:
    window = config.signal["center_window"]
    tracks = config.tracks()

    summary = pd.concat(
        [
            signal_matrix.summarize_matrix(
                signal_matrix.read_matrix(path), tracks, window
            )
            for path in args.matrix
        ],
        ignore_index=True,
    )

    write_tsv(summary, args.output)

    comparison = signal_matrix.tissue_comparison(summary)

    if args.comparison:
        write_tsv(comparison, args.comparison)

    print(f"Mean signal in the central {window:,} bp")
    print("=" * 40)
    print(comparison.to_string(index=False, float_format="%.2f"))
    print(f"\nOutput  {args.output}")


@command("select-loci", "Pick representative loci and write an IGV session")
@infile("peaks", "Annotated peaks from `epi annotate-peaks`")
@outfile("output-directory", "Directory for the locus table and IGV session")
@option(
    "--annotation",
    type=Path,
    action="append",
    default=[],
    metavar="PATH",
    help="Extra BED track to load in IGV; repeat for several",
)
def _select_loci(args: argparse.Namespace, config: Config) -> None:
    settings = config.signal
    peaks_table = read_tsv(args.peaks, dtype={"chromosome": str})

    selected = loci.select_loci(
        peaks_table,
        config.contrast,
        per_group=settings.get("loci_per_group", 1),
        flank=settings.get("loci_flank", loci.DEFAULT_FLANK),
    )

    directory = args.output_directory
    directory.mkdir(parents=True, exist_ok=True)

    write_tsv(selected, directory / "representative_loci.tsv")

    session = loci.build_igv_session(
        config,
        selected,
        session_directory=directory,
        # Two files are both called peaks.bed, so the parent directory has to
        # be part of the track name.
        annotations={
            f"{path.parent.name} {path.stem}": path for path in args.annotation
        },
    )
    session.write(
        directory / "igv_session.xml", encoding="utf-8", xml_declaration=True
    )

    (directory / "igv_snapshots.bat").write_text(
        loci.igv_batch_script(selected, snapshot_directory="snapshots"),
        encoding="utf-8",
    )

    print("Representative loci")
    print("===================")
    print(
        selected[
            ["locus", "nearest_gene_name", "view", "combined_effect"]
        ].to_string(index=False, float_format="%.2f")
    )
    print(f"\nOutput  {directory}")


# ---------------------------------------------------------------------------
# Summaries
# ---------------------------------------------------------------------------


@command("summarize-regions", "Count peaks by regulatory class and region type")
@infile("input", "Annotated peaks from `epi annotate-peaks`")
@outfile("output", "Output summary table")
def _summarize_regions(args: argparse.Namespace, config: Config) -> None:
    summary = regions.summarize_regions(read_tsv(args.input))

    write_tsv(summary, args.output)

    print("Regulatory region summary")
    print("=========================")
    print(summary.to_string(index=False, float_format="%.1f"))
    print(f"\nOutput  {args.output}")


@command(
    "test-region-association",
    "Test whether the two directions differ in genomic context",
)
@infile("input", "Annotated peaks from `epi annotate-peaks`")
@outfile("output-summary", "Output contingency statistics")
@outfile("output-plot", "Output stacked bar plot (PDF)")
def _test_region_association(args: argparse.Namespace, config: Config) -> None:
    summary, contingency = regions.region_type_association(
        read_tsv(args.input), config.contrast
    )

    write_tsv(summary, args.output_summary)
    plots.region_distribution(
        regions.region_percentages(contingency), args.output_plot
    )

    print("Regulatory class x region type")
    print("==============================")
    print(contingency.to_string())
    print()
    report(
        "Fisher exact test",
        odds_ratio=f"{summary.iloc[-2]['value']:.3f}",
        p_value=f"{summary.iloc[-1]['value']:.3e}",
        summary=args.output_summary,
        plot=args.output_plot,
    )


@command("summarize-genes", "Collapse coordinated peaks to a gene-level table")
@infile("input", "Annotated peaks from `epi annotate-peaks`")
@outfile("output-directory", "Directory for the gene tables")
def _summarize_genes(args: argparse.Namespace, config: Config) -> None:
    summary = genes.summarize_genes(read_tsv(args.input), config.contrast)
    subsets = genes.gene_subsets(summary, config.contrast)

    write_tsv(summary, args.output_directory / "coordinated_regulatory_genes.tsv")

    for name, table in subsets.items():
        write_tsv(table, args.output_directory / f"{name}.tsv")

    report(
        "Gene-level regulatory summary",
        genes=len(summary),
        **{name: len(table) for name, table in subsets.items()},
        output=args.output_directory,
    )


# ---------------------------------------------------------------------------
# Functional enrichment
# ---------------------------------------------------------------------------


@command("prepare-gene-sets", "Build matched foreground and background gene lists")
@infile("foreground", "Annotated significant peaks")
@infile("background", "Annotated all-tested peaks")
@outfile("output-directory", "Directory for the gene-set files")
def _prepare_gene_sets(args: argparse.Namespace, config: Config) -> None:
    tables, summary = enrichment.build_gene_sets(
        read_tsv(args.foreground), read_tsv(args.background), config.contrast
    )

    for name, table in tables.items():
        write_tsv(table, args.output_directory / f"{name}.tsv")

    write_tsv(summary, args.output_directory / "enrichment_sets_summary.tsv")

    report(
        "Enrichment gene sets",
        **{name: len(table) for name, table in tables.items()},
        output=args.output_directory,
    )


@command("run-enrichment", "Query g:Profiler for each matched gene set")
@infile("gene-set-directory", "Directory from `epi prepare-gene-sets`")
@outfile("output-directory", "Directory for the enrichment results")
def _run_enrichment(args: argparse.Namespace, config: Config) -> None:
    settings = config.enrichment
    rows = []

    for gene_set in enrichment.gene_sets(config.contrast):
        query = enrichment.read_gene_ids(
            args.gene_set_directory / gene_set.foreground_file
        )
        background = enrichment.read_gene_ids(
            args.gene_set_directory / gene_set.background_file
        )

        missing = sorted(set(query) - set(background))

        if missing:
            raise TableError(
                f"{gene_set.name}: foreground genes are missing from the "
                f"matched background: {missing[:5]}"
            )

        print(f"Querying g:Profiler for {gene_set.name} ...")

        results = enrichment.tidy_results(
            enrichment.query_gprofiler(query, background, settings)
        )
        write_tsv(results, args.output_directory / gene_set.result_file)

        rows.append(
            {
                "gene_set": gene_set.name,
                "foreground_genes": len(query),
                "background_genes": len(background),
                "significant_terms": len(results),
            }
        )

    summary = pd.DataFrame(rows)
    write_tsv(summary, args.output_directory / "functional_enrichment_summary.tsv")

    print("\nFunctional enrichment completed")
    print("==============================")
    print(summary.to_string(index=False))
    print(f"\nOutput  {args.output_directory}")


@command("plot-enrichment", "Plot the top enriched terms for each gene set")
@infile("input-directory", "Directory from `epi run-enrichment`")
@outfile("output-directory", "Directory for the plots")
def _plot_enrichment(args: argparse.Namespace, config: Config) -> None:
    settings = config.enrichment
    selected = []

    for gene_set in enrichment.gene_sets(config.contrast):
        results = read_tsv(args.input_directory / gene_set.result_file)
        terms = enrichment.top_terms(
            results, settings["plot_sources"], settings["top_terms"]
        )

        if terms.empty:
            print(f"{gene_set.name}: no plottable terms.")
            continue

        terms = terms.copy()
        terms.insert(0, "gene_set", gene_set.name)
        selected.append(terms)

        plots.enrichment_terms(
            terms,
            title=gene_set.name.replace("_", " ").title(),
            path=args.output_directory / f"{gene_set.name}_top_terms.pdf",
        )

        print(f"{gene_set.name}: plotted {len(terms)} terms.")

    if selected:
        write_tsv(
            pd.concat(selected, ignore_index=True),
            args.output_directory / "top_enrichment_terms.tsv",
        )


# ---------------------------------------------------------------------------
# ENCODE metadata preparation
# ---------------------------------------------------------------------------

@command(
    "extract-fastq-metadata",
    "Extract released raw FASTQ records from ENCODE experiment metadata",
)
@infile("input", "Raw ENCODE experiment metadata TSV")
@outfile("output", "Normalized FASTQ metadata TSV")
def _extract_fastq_metadata(
    args: argparse.Namespace,
    config: Config,
) -> None:
    metadata = pd.read_csv(
        args.input,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    rows = [
        {str(key): str(value) for key, value in row.items()}
        for row in metadata.to_dict(orient="records")
    ]
    fastq_rows = encode.extract_fastq_metadata(rows)
    if not fastq_rows:
        raise RuntimeError(
            f"No released raw FASTQ records found in {args.input}."
        )
    fastq_table = pd.DataFrame(
        fastq_rows,
        columns=encode.FASTQ_METADATA_FIELDS,
    )
    write_tsv(fastq_table, args.output)
    report(
        "ENCODE FASTQ metadata extracted",
        fastq_files=len(fastq_table),
        biological_replicates=fastq_table["biological_replicates"].nunique(),
        total_size_bytes=int(fastq_table["file_size_bytes"].sum()),
        output=args.output,
    )


# ---------------------------------------------------------------------------
# ChromHMM
# ---------------------------------------------------------------------------

@command(
    "build-histone-fastq-inventory",
    "Summarize and validate FASTQs for ChromHMM histone experiments",
)
@infile(
    "experiments",
    "ChromHMM histone experiment manifest",
)
@option(
    "--fastq-metadata",
    type=Path,
    nargs="+",
    required=True,
    metavar="PATH",
    help="Per-experiment FASTQ metadata TSV files",
)
@outfile(
    "output",
    "Output ChromHMM FASTQ inventory TSV",
)
def _build_histone_fastq_inventory(
    args: argparse.Namespace,
    config: Config,
) -> None:
    experiments = pd.read_csv(
        args.experiments,
        dtype=str,
        keep_default_na=False,
    )

    fastq_tables = {
        path.name.removesuffix("_fastqs.tsv"): pd.read_csv(
            path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        for path in args.fastq_metadata
    }

    inventory = chromhmm.build_fastq_inventory(
        experiments,
        fastq_tables,
    )

    write_tsv(inventory, args.output)

    report(
        "ChromHMM histone FASTQ inventory",
        experiments=len(inventory),
        fastq_files=int(inventory["n_fastqs"].sum()),
        signal_size_gib=round(
            float(inventory["signal_size_gib"].sum()),
            2,
        ),
        output=args.output,
    )

@command(
    "build-histone-control-manifest",
    "Map histone biological replicates to their ENCODE controls",
)
@infile(
    "experiments",
    "ChromHMM histone experiment manifest",
)
@option(
    "--fastq-metadata",
    type=Path,
    nargs="+",
    required=True,
    metavar="PATH",
    help="Per-experiment FASTQ metadata TSV files",
)
@outfile(
    "output",
    "Output ChromHMM control manifest TSV",
)
def _build_histone_control_manifest(
    args: argparse.Namespace,
    config: Config,
) -> None:
    experiments = pd.read_csv(
        args.experiments,
        dtype=str,
        keep_default_na=False,
    )

    fastq_tables = {
        path.name.removesuffix("_fastqs.tsv"): pd.read_csv(
            path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        for path in args.fastq_metadata
    }

    control_manifest = chromhmm.build_control_manifest(
        experiments,
        fastq_tables,
    )

    write_tsv(control_manifest, args.output)

    report(
        "ChromHMM histone control manifest",
        replicate_mappings=len(control_manifest),
        unique_controls=control_manifest[
            "control_file_accession"
        ].nunique(),
        output=args.output,
    )

# ---------------------------------------------------------------------------
# Sample sheets and validation
# ---------------------------------------------------------------------------


@command("build-samplesheets", "Generate nf-core sample sheets from the manifest")
@infile("manifest", "ENCODE FASTQ manifest")
@infile("design", "Experiment design CSV")
@outfile("output-directory", "Directory for the generated sample sheets")
def _build_samplesheets(args: argparse.Namespace, config: Config) -> None:
    from epi.samplesheets import build_samplesheets

    written = build_samplesheets(
        manifest_path=args.manifest,
        design_path=args.design,
        output_directory=args.output_directory,
    )

    report("Sample sheets generated", **{path.stem: path for path in written})


@command("validate-samplesheets", "Check generated sample sheets against the manifest")
@infile("manifest", "ENCODE FASTQ manifest")
@option(
    "--samplesheet",
    type=Path,
    action="append",
    required=True,
    metavar="PATH",
    help="Sample sheet to check; repeat for several",
)
@option(
    "--check-files",
    action="store_true",
    help="Also confirm every referenced FASTQ exists on disk",
)
def _validate_samplesheets(args: argparse.Namespace, config: Config) -> None:
    from epi.validation.samplesheet import (
        validate_atacseq_samplesheet,
        validate_chipseq_samplesheet,
    )

    root = Path.cwd()

    for path in args.samplesheet:
        validate = (
            validate_chipseq_samplesheet
            if "chip" in path.name
            else validate_atacseq_samplesheet
        )
        validate(
            samplesheet_path=path,
            manifest_path=args.manifest,
            project_root=root,
            check_files=args.check_files,
        )
        print(f"OK  {path}")


@command("validate-manifest", "Check the ENCODE FASTQ manifest for consistency")
@infile("manifest", "ENCODE FASTQ manifest")
def _validate_manifest(args: argparse.Namespace, config: Config) -> None:
    from epi.validation.metadata import validate_fastq_manifest

    validate_fastq_manifest(args.manifest)
    print(f"OK  {args.manifest}")


@command("validate-fastq", "Check downloaded FASTQ files against the manifest")
@infile("manifest", "ENCODE FASTQ manifest")
@option(
    "--full",
    action="store_true",
    help="Verify MD5 checksums and read every record, not just the first 1000",
)
def _validate_fastq(args: argparse.Namespace, config: Config) -> None:
    from epi.validation.data import validate_fastq_file
    from epi.validation.metadata import validate_fastq_manifest

    manifest = validate_fastq_manifest(args.manifest)

    for row in manifest.itertuples(index=False):
        result = validate_fastq_file(
            Path(row.local_path),
            expected_size_bytes=int(row.file_size_bytes),
            expected_md5=row.md5sum if args.full else None,
            max_records=None if args.full else 1_000,
        )
        print(f"OK  {result.path}  ({result.records_checked:,} records checked)")

    print(f"\n{len(manifest):,} FASTQ files validated.")


# ---------------------------------------------------------------------------
# Project preflight
# ---------------------------------------------------------------------------


@command("preflight", "Check configuration, tools, references, and signal inputs")
@option(
    "--scope",
    choices=["config", "upstream", "downstream", "signal", "control", "all"],
    default="downstream",
    help="Checks to run (default: downstream)",
)
@option(
    "--skip-tools",
    action="store_true",
    help="Validate configured files without checking executables on PATH",
)
@option(
    "--skip-files",
    action="store_true",
    help="Validate tools without checking references or signal inputs",
)
def _preflight(args: argparse.Namespace, config: Config) -> None:
    preflight.run_preflight(
        config,
        scope=args.scope,
        project_root=Path.cwd(),
        check_tools=not args.skip_tools,
        check_files=not args.skip_files,
    )
    print(f"OK  preflight scope '{args.scope}'")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="epi",
        description=(
            "Steps of the ATAC-seq x H3K27ac integration pipeline. "
            "Run `snakemake --cores 4` to execute them in order."
        ),
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=DEFAULT_CONFIG_PATH,
        help=f"Pipeline configuration (default: {DEFAULT_CONFIG_PATH})",
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    for name, help_text, handler in _COMMANDS:
        subparser = subparsers.add_parser(
            name, help=help_text, description=help_text
        )

        for flags, kwargs in getattr(handler, "options", []):
            subparser.add_argument(*flags, **kwargs)

        subparser.set_defaults(handler=handler)

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    try:
        args.handler(args, Config.load(args.config))
    except (TableError, RuntimeError, FileNotFoundError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
