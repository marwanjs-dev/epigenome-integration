# Tissue-specific regulatory integration of ATAC-seq and H3K27ac

[![CI](https://github.com/marwanjs-dev/epigenome-integration/actions/workflows/ci.yml/badge.svg)](https://github.com/marwanjs-dev/epigenome-integration/actions/workflows/ci.yml)

A reproducible mouse epigenomics workflow that asks whether changes in chromatin
accessibility are accompanied by changes in active regulatory marking between
**kidney and liver**. The project processes public ENCODE ATAC-seq and H3K27ac
ChIP-seq data, identifies differential peaks, integrates them by genomic
overlap, annotates the resulting regulatory regions, and validates the result
with continuous signal profiles and functional enrichment.

> **Core result in the laptop-scale analysis:** accessibility and H3K27ac
> change in the same direction at 2,079 integrated regulatory peaks.
> Kidney-coordinated peaks are predominantly promoter-proximal, whereas
> liver-coordinated peaks are predominantly distal.

> **Analysis scope:** the reported results were generated from deterministic,
> downsampled copies of the ENCODE libraries so the complete workflow could run
> on a laptop. They demonstrate the end-to-end method and recover strong tissue
> structure, but they are not a substitute for a final full-depth reanalysis.

## Project at a glance

| | |
| --- | --- |
| **Biological system** | Mouse kidney versus liver |
| **Reference genome** | GRCm38 / mm10 |
| **Data** | Public ENCODE data downsampled with SeqKit to 6 million ATAC-seq reads/read pairs and 4 million ChIP-seq reads per library; two biological replicates per tissue and assay |
| **Primary question** | Do tissue-specific accessibility and H3K27ac enrichment change together? |
| **Workflow** | nf-core preprocessing followed by a modular Snakemake analysis |
| **Methods** | featureCounts, DESeq2, bedtools, nearest-TSS annotation, Fisher's exact test, g:Profiler, deepTools and IGV |
| **Implementation** | Python package and CLI, R/DESeq2 module, YAML configuration and 157 automated tests |

## Project status

The checklist separates the reproducible core analysis presented in this
repository from validation still awaiting execution and optional extensions.

- [x] Select six ENCODE experiments and preserve download manifests
- [x] Build and validate nf-core sample sheets
- [x] Downsample ATAC-seq to 6 million and ChIP-seq to 4 million reads/read pairs per library with SeqKit (`--rand-seed 42`)
- [x] Process ATAC-seq and H3K27ac ChIP-seq with pinned nf-core workflows
- [x] Perform DESeq2 differential accessibility and enrichment analyses
- [x] Integrate significant ATAC and H3K27ac peaks by genomic overlap
- [x] Classify coordinated and discordant changes and collapse to one row per ATAC peak
- [x] Annotate nearest TSS, promoter/distal context and candidate genes
- [x] Test tissue-by-region association and run matched-background functional enrichment
- [x] Validate the integrated classes with replicate-resolved BigWig signal profiles
- [x] Export representative loci and a portable IGV session
- [x] Add unit/regression tests, configuration schema, dependency preflight and GitHub Actions CI
- [ ] Run and review the separate H3K27ac-versus-input `signal_control` target (rules exist; outputs are not currently present)
- [ ] Repeat the study at full sequencing depth before treating peak counts as definitive biological estimates
- [ ] Complete the optional multi-mark ChromHMM extension described in the roadmap

## Main findings

- **8,185** ATAC peaks were differentially accessible and **3,799** H3K27ac
  peaks were differentially enriched at adjusted p-value < 0.05 and
  |log2 fold-change| >= 1.
- Genomic intersection produced **2,347 significant overlap pairs**, representing
  **2,083 unique ATAC peaks**. After collapsing multiple H3K27ac partners per
  ATAC peak, **2,079 peaks were coordinated** and only **4 were discordant**.
- The coordinated set contains **493 kidney-associated peaks** and **1,586
  liver-associated peaks**.
- **66.7%** of kidney-coordinated peaks are promoter-proximal, compared with
  **25.2%** of liver-coordinated peaks. The association between tissue and
  promoter/distal context is strong (odds ratio **5.97**, Fisher's exact
  p = **7.1 x 10^-62**).
- Continuous BigWig signal supports the DESeq2 classification: both ATAC
  and H3K27ac signal are higher in kidney over kidney-coordinated regions and
  higher in liver over liver-coordinated regions, with replicates retained
  separately in every profile.
- Region-matched enrichment links kidney promoter genes to morphogenesis and
  developmental programs, while liver promoter genes are enriched for
  homeostasis, erythrocyte biology and gas transport.

Nearest-gene assignments are treated as hypotheses rather than evidence of a
causal enhancer-target relationship.

## Results

### Regulatory context differs between tissues

![Promoter and distal composition of kidney- and liver-coordinated peaks](docs/assets/region_distribution.png)

Kidney-coordinated regions are enriched near promoters, while most
liver-coordinated regions are distal. Promoters are defined using a
strand-aware window from 500 bp upstream to 1,500 bp downstream of the nearest
transcription start site.

### Continuous signal validates the integrated classes

![ATAC-seq and H3K27ac signal around coordinated regions](docs/assets/coordinated_signal_heatmap.png)

Rows are integrated ATAC peaks and columns are independent ATAC-seq and
H3K27ac replicates across a +/-2 kb window. Kidney- and liver-coordinated
regions show the expected tissue-specific signal in both assays; the aggregate
profiles make the same pattern easier to compare directly:

![Mean signal around kidney- and liver-coordinated regions](docs/assets/coordinated_signal_profile.png)

Promoter regions are also profiled separately around the TSS, while distal
regions remain centred on the ATAC peak. This avoids mixing two different
regulatory architectures into a single average.

### Functional interpretation uses matched backgrounds

| Kidney-coordinated promoter genes | Liver-coordinated promoter genes |
| :---: | :---: |
| ![Kidney promoter functional enrichment](docs/assets/kidney_promoter_enrichment.png) | ![Liver promoter functional enrichment](docs/assets/liver_promoter_enrichment.png) |

Foreground genes are tested against promoter- or distal-specific background
universes rather than all annotated genes. This reduces bias from the different
genomic composition of the kidney and liver peak sets.

## Analysis design

```mermaid
flowchart TD
    A["ENCODE FASTQ files"] --> B["nf-core/atacseq"]
    A --> C["nf-core/chipseq"]
    B --> D["Consensus ATAC peaks and featureCounts"]
    C --> E["Consensus H3K27ac peaks and featureCounts"]
    D --> F["DESeq2 differential accessibility"]
    E --> G["DESeq2 differential enrichment"]
    F --> H["Attach genomic coordinates"]
    G --> H
    H --> I["bedtools overlap and direction classification"]
    I --> J["One row per ATAC peak"]
    J --> K["Nearest TSS and promoter/distal annotation"]
    K --> L["Region and gene summaries"]
    K --> M["Region-matched g:Profiler enrichment"]
    K --> N["deepTools signal validation"]
    K --> O["Representative loci and IGV session"]
```

The two nf-core workflows perform the long-running read processing and are run
once. The downstream, result-oriented analysis is managed by Snakemake. Rules
are connected through declared files, so only missing or outdated outputs are
rebuilt.

## Data availability

The starting data are released raw FASTQ files from these ENCODE experiments.
The download program queries the current released files for each accession,
writes a checksum-bearing manifest, and stores the FASTQs below `data/raw/`.

| ENCODE experiment | Tissue | Assay / role | Project sample |
| --- | --- | --- | --- |
| [ENCSR032HKE](https://www.encodeproject.org/experiments/ENCSR032HKE/) | Liver | ATAC-seq | `liver_ATAC` |
| [ENCSR758IRM](https://www.encodeproject.org/experiments/ENCSR758IRM/) | Kidney | ATAC-seq | `kidney_ATAC` |
| [ENCSR075SNV](https://www.encodeproject.org/experiments/ENCSR075SNV/) | Liver | H3K27ac ChIP-seq | `liver_H3K27ac` |
| [ENCSR742WLX](https://www.encodeproject.org/experiments/ENCSR742WLX/) | Liver | Input control | `liver_input` |
| [ENCSR057SHA](https://www.encodeproject.org/experiments/ENCSR057SHA/) | Kidney | H3K27ac ChIP-seq | `kidney_H3K27ac` |
| [ENCSR091DHJ](https://www.encodeproject.org/experiments/ENCSR091DHJ/) | Kidney | Input control | `kidney_input` |

These accessions are also machine-readable in
[`config/experiment_design.csv`](config/experiment_design.csv). Raw and
processed sequencing files are excluded from Git because of their size.

## Reproducibility and software design

- **Pinned upstream workflows:** nf-core/atacseq 2.1.2 and nf-core/chipseq
  2.1.0.
- **Locked environments:** Python packages are locked with `uv.lock`; R/DESeq2
  dependencies are recorded with `renv.lock`.
- **Configuration over hard-coding:** contrasts, thresholds, genome paths,
  signal windows and track order live in `config/config.yaml`, which is checked
  against a versioned JSON Schema before the workflow is parsed.
- **Modular workflow:** rules are separated by analysis stage under
  `workflow/rules/`.
- **Reusable implementation:** analysis functions live in `src/epi/`, while
  file I/O and user-facing commands are concentrated in `src/epi/cli.py`.
- **Validation:** 157 unit, integration and regression tests cover table
  schemas, peak logic, annotation, overlap classification, signal matrices and
  real-result invariants.
- **Auditability:** each rule writes a dedicated log, and intermediate tables
  retain peak identifiers and effect sizes.
- **Continuous integration:** GitHub Actions installs the locked environment,
  validates configuration, parses every Snakemake rule and runs the test suite.
- **Preflight checks:** stage-aware checks report missing executables,
  references, R/DESeq2 or BigWig inputs together before a long run starts.

## Repository structure

```text
Snakefile                  top-level workflow and named stage targets
workflow/rules/            Snakemake rules grouped by analysis stage
config/config.yaml         scientific parameters and reference paths
config/config.schema.yaml  machine-readable validation rules for config.yaml
config/samples/            sample-to-tissue metadata
metadata/                  ENCODE manifests and acquisition metadata
src/epi/                   tested Python analysis package and CLI
src/R/deseq2/              DESeq2 analysis, validation and reporting
tests/                     unit and real-table regression tests
.github/workflows/ci.yml   continuous-integration checks
docs/USAGE.md              full setup and execution guide
docs/ROADMAP.md            planned extensions beyond the completed core study
results/                   reproducible outputs; excluded from Git because of size
```

## Running the project

The workflow is designed for Linux or WSL because it uses Bash and bedtools.
Raw data and generated results are intentionally not committed.

### 1. Install the project

Python 3.11 or newer and [`uv`](https://docs.astral.sh/uv/) are required.
On a Windows-mounted WSL repository, keeping the virtual environment in the
Linux filesystem avoids mixing Windows and Linux environments:

```bash
git clone https://github.com/marwanjs-dev/epigenome-integration.git
cd epigenome-integration

export UV_PROJECT_ENVIRONMENT="$HOME/.venvs/epigenome-integration"
uv sync
Rscript -e 'renv::restore()'
```

The full workflow also requires `bedtools`, `deepTools`, R with DESeq2,
Nextflow, Docker and SeqKit. Reference paths are configured in
`config/config.yaml`. Check an installation before starting:

```bash
uv run epi preflight --scope upstream
uv run epi preflight --scope downstream
uv run epi preflight --scope signal
```

### 2. Download and downsample the starting data

Download the released ENCODE FASTQs and verify their checksums:

```bash
uv run python -m epi.encode --download
uv run epi validate-manifest --manifest metadata/fastq_manifest.csv
uv run epi validate-fastq --manifest metadata/fastq_manifest.csv --full
```

The downloader creates `data/raw/<assay>/<tissue>/<experiment>/`. Do not place
FASTQs in the repository root. The laptop analysis used these deterministic
SeqKit commands (seed 42):

```bash
uv run python -m epi.downsample \
  --input-samplesheet config/samplesheets/atacseq_full.csv \
  --output-samplesheet config/samplesheets/atacseq_analysis.csv \
  --output-directory data/downsampled/analysis/atacseq \
  --reads 6000000 --seed 42

uv run python -m epi.downsample \
  --input-samplesheet config/samplesheets/chipseq_full.csv \
  --output-samplesheet config/samplesheets/chipseq_analysis.csv \
  --output-directory data/downsampled/analysis/chipseq \
  --reads 4000000 --seed 42
```

For paired-end ATAC-seq, the same sampled record indices are retained in both
mates, so `6,000,000` represents six million read pairs per paired library.

### 3. Reproduce the upstream pipeline outputs

The ENCODE manifest, validation commands and exact nf-core invocations are
documented in [docs/USAGE.md](docs/USAGE.md). The nf-core outputs are expected
under `results/pipelines/`.

### 4. Inspect and run the downstream workflow

Always start with a dry run:

```bash
uv run snakemake --cores 4 --dry-run
uv run snakemake --cores 4
```

Named stage targets allow partial execution:

```bash
uv run snakemake --cores 4 counts
uv run snakemake --cores 4 differential
uv run snakemake --cores 4 integration
uv run snakemake --cores 4 enrichment
uv run snakemake --cores 4 signal
```

The H3K27ac-versus-input diagnostic is deliberately separate from the default
target:

```bash
uv run snakemake --cores 4 signal_control
```

### 5. Run the tests

```bash
uv run pytest -q
uv run pytest -m regression
```

At the time of this README update, the complete suite passes: **157 passed**.

## Command-line interface

Every substantive workflow operation is also available independently through
the `epi` CLI, which makes individual stages easier to test and reuse:

```bash
uv run epi --help
uv run epi annotate-peaks --help

uv run epi annotate-peaks \
  --peaks results/integration/peaks/regulatory_peaks.tsv \
  --tss results/annotation/tss.tsv \
  --output /tmp/regulatory_peaks_annotated.tsv
```

## Scope and limitations

- The biological design has two replicates per tissue and assay. Tissue
  separation is strong, but the small sample size limits estimates of broader
  biological variability.
- All reported peak counts and effect summaries come from deterministic
  laptop-scale downsampling (SeqKit seed 42; 6 million ATAC-seq and 4 million
  ChIP-seq reads/read pairs per library). A full-depth rerun is required before
  treating them as definitive estimates for the source ENCODE datasets.
- Peak overlap establishes spatial concordance, not physical enhancer-promoter
  contact or causal regulation.
- Distal peaks are assigned to the nearest TSS; orthogonal contact or expression
  data would be needed to validate target genes.
- g:Profiler results depend on the selected ontology release and API response;
  the returned tables are retained for provenance.
- Large raw and processed files are excluded from Git. The committed manifests,
  configuration and workflow describe how to regenerate them.
- ChromHMM and additional histone-mark preparation are active extensions, but
  they are not part of the completed core result presented above or the default
  Snakemake target.
- The H3K27ac-versus-input control workflow is implemented but its generated
  control plots and ratio tracks are not yet present in the current analysis.

## Documentation

- [Detailed setup, execution and result interpretation](docs/USAGE.md)
- [Planned extensions](docs/ROADMAP.md)
