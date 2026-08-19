# Running the pipeline

## 1. Get the data

The six starting experiments and their ENCODE links are listed in the README
and in `config/experiment_design.csv`. Query ENCODE, write a checksum-bearing
manifest and download the released raw FASTQs:

```bash
uv run python -m epi.encode                 # manifests only, prints total size
uv run python -m epi.encode --download      # download, with resume
```

Files are written under
`data/raw/<assay>/<tissue>/<experiment_accession>/`; do not download them into
the repository root. `data/` is ignored by Git.

Then check what arrived and generate the nf-core sample sheets:

```bash
uv run epi validate-manifest --manifest metadata/fastq_manifest.csv

uv run epi build-samplesheets \
  --manifest metadata/fastq_manifest.csv \
  --design config/experiment_design.csv \
  --output-directory config/samplesheets

uv run epi validate-samplesheets \
  --manifest metadata/fastq_manifest.csv \
  --samplesheet config/samplesheets/atacseq_full.csv \
  --samplesheet config/samplesheets/chipseq_full.csv \
  --check-files
```

Validate the complete download when bandwidth and time permit:

```bash
uv run epi validate-fastq --manifest metadata/fastq_manifest.csv --full
```

The reported laptop analysis used SeqKit `sample2` with seed 42, downsampling
each ATAC-seq library to 6 million reads/read pairs and each ChIP-seq or input
library to 4 million reads:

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

For paired-end ATAC-seq, the two mates are sampled consistently; six million
records per mate therefore represent six million read pairs.

## 2. Preflight checks

Configuration is validated automatically against `config/config.schema.yaml`.
Run the scope matching the stage you are about to execute to check external
commands and configured files:

```bash
uv run epi preflight --scope upstream     # Nextflow, Docker, SeqKit, references
uv run epi preflight --scope downstream   # bedtools, R/DESeq2, GTF
uv run epi preflight --scope signal       # deepTools and ATAC/H3K27ac BigWigs
uv run epi preflight --scope control      # signal checks plus input BigWigs
```

`uv run snakemake preflight` is the equivalent downstream check. Preflight
reports all missing requirements together instead of failing at the first one.

## 3. Read processing (nf-core, run once)

These two are long-running and sit outside the Snakemake workflow. Paths come
from the `reference:` and `resources:` sections of `config/config.yaml`; keep
the two in step if you edit either.

```bash
nextflow run nf-core/atacseq \
  -r 2.1.2 \
  -profile docker \
  --input config/samplesheets/atacseq_analysis.csv \
  --outdir results/pipelines/atacseq \
  --igenomes_ignore \
  --aligner bwa \
  --fasta      "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Sequence/WholeGenomeFasta/genome.fa" \
  --gtf        "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Annotation/Genes/genes.gtf" \
  --gene_bed   "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Annotation/Genes/genes.bed" \
  --bwa_index  "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Sequence/BWAIndex/version0.6.0/" \
  --blacklist  "$HOME/references/blacklists/GRCm38-blacklist.v2.bed" \
  --mito_name MT \
  --macs_gsize 2307679482 \
  --max_cpus 4 --max_memory 12.GB --max_time 24.h \
  -work-dir "$HOME/nextflow-work/epigenome-integration/atacseq" \
  -resume

nextflow run nf-core/chipseq \
  -r 2.1.0 \
  -profile docker \
  --input config/samplesheets/chipseq_analysis.csv \
  --outdir results/pipelines/chipseq \
  --igenomes_ignore \
  --aligner bwa \
  --fasta      "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Sequence/WholeGenomeFasta/genome.fa" \
  --gtf        "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Annotation/Genes/genes.gtf" \
  --gene_bed   "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Annotation/Genes/genes.bed" \
  --bwa_index  "$HOME/references/igenomes/Mus_musculus/Ensembl/GRCm38/Sequence/BWAIndex/version0.6.0/" \
  --blacklist  "$HOME/references/blacklists/GRCm38-blacklist.v2.bed" \
  --macs_gsize 2307679482 \
  --max_cpus 4 --max_memory 12.GB --max_time 24.h \
  -work-dir "$HOME/nextflow-work/epigenome-integration/chipseq" \
  -resume
```

## 4. Everything else

```bash
uv run snakemake --cores 4 -n        # what would run, and why
uv run snakemake --cores 4           # run it
```

Stop at a stage by naming it:

```bash
uv run snakemake --cores 4 counts
uv run snakemake --cores 4 differential
uv run snakemake --cores 4 integration
uv run snakemake --cores 4 enrichment
uv run snakemake --cores 4 signal
```

`enrichment` and `signal` both depend on `integration` and on nothing else, so
either can be run without the other.

Useful flags:

| Flag | What it does |
| --- | --- |
| `-n` | dry run |
| `-r` | print why each job is being run |
| `--forcerun RULE` | redo one rule and everything after it |
| `--dag \| dot -Tpdf > dag.pdf` | draw the dependency graph |
| `--report report.html` | HTML report of the last run |

Per-rule output goes to `logs/`.

## Running one step by hand

Every rule is one `epi` command, so anything can be re-run in isolation:

```bash
uv run epi --help
uv run epi annotate-peaks --help

uv run epi annotate-peaks \
  --peaks  results/integration/peaks/regulatory_peaks.tsv \
  --tss    results/annotation/tss.tsv \
  --output /tmp/annotated.tsv
```

`--config` points at a different `config.yaml` if you want to try other
thresholds without editing the committed one.

## Signal profiles

`uv run snakemake --cores 4 signal` asks whether the continuous coverage behaves the
way the DESeq2 classification says it does. It builds three matrices, because
the regions are not all alike:

| Matrix | Regions | Anchored on | Why |
| --- | --- | --- | --- |
| `coordinated` | 493 kidney, 1,586 liver | ATAC peak centre | the headline result, over every coordinated peak |
| `promoter` | 329 kidney, 399 liver | nearest TSS | promoters have a real landmark, so align to it |
| `distal` | 164 kidney, 1,187 liver | ATAC peak centre | distal elements have no landmark but the peak |

Splitting promoter from distal matters here: kidney-coordinated peaks are ~67%
promoter and liver-coordinated only ~25%, so one mixed plot would average a
sharp promoter shape against a broad enhancer one and blur both.

The TSS-anchored region files are BED6 carrying the gene's strand, so deepTools
flips minus-strand genes and "upstream" means the same thing on both. There is
still one row per ATAC peak, not per gene, which keeps the row counts
comparable with the distal plots.

```
results/integration/signal/
├── regions/       six BED files, one per tissue and region set
├── matrices/      one .mat.gz per set
├── summaries/
│   ├── signal_summary.tsv     mean centre signal per group, track and replicate
│   └── signal_by_tissue.tsv   the same, collapsed to region group x tissue
└── plots/         heatmap and profile per set
```

Read the profile for the average shape and the heatmap for whether that average
is representative or the work of a handful of strong loci. `signal_by_tissue.tsv`
turns the impression into a number:

| Region group | Assay | Kidney mean | Liver mean |
| --- | --- | ---: | ---: |
| `kidney_coordinated.bed` | ATAC | 0.827 | 0.446 |
| `kidney_coordinated.bed` | H3K27ac | 1.620 | 0.239 |
| `liver_coordinated.bed` | ATAC | 0.121 | 2.631 |
| `liver_coordinated.bed` | H3K27ac | 0.181 | 2.536 |

These are the actual centre-window means currently stored in
`results/integration/signal/summaries/signal_by_tissue.tsv`, rounded to three
decimals, not illustrative values.

Replicates stay separate everywhere except that final table. Two kidney
replicates that agree are part of the evidence; two that disagree are something
to see rather than average away. nf-core has already produced correlation
heatmaps and PCA plots under `results/pipelines/*/`, so this stage does not
repeat that check — it just never hides it.

## The input control

```bash
uv run snakemake --cores 4 signal_control
```

A tall H3K27ac domain sitting on an equally tall input signal is not evidence
of anything. This stage plots H3K27ac beside its matching input over the
coordinated regions, then builds explicit `log2(H3K27ac / input)` tracks with
`bigwigCompare` and re-checks the tissue split against enrichment rather than
raw coverage.

It is a separate target because it is a check you run once, not on every
rebuild. Its rules are implemented, but the control matrices, plots and ratio
tracks are **not present in the current analysis output**. Run the command
above and review the plots before marking this validation complete. The ratio
tracks land in `results/integration/signal/tracks/`.

## Representative loci and IGV

The aggregate plots say the global pattern holds; `select-loci` picks where to
go and look at it. For each of kidney/liver × promoter/distal, plus any
discordant peaks, it takes the peak with the largest combined effect
(`|ATAC log2FC| + |mean H3K27ac log2FC|`).

```
results/integration/igv/
├── representative_loci.tsv   coordinates, gene, effect sizes, and why each was picked
├── igv_session.xml           12 BigWigs + peak calls, ready to open
└── igv_snapshots.bat         igv.sh --batch igv_snapshots.bat
```

The session puts all ATAC tracks in one autoscale group and all H3K27ac tracks
in another, so replicates and tissues share a y-axis. Two tracks on
independently scaled axes can be made to show anything. Input tracks are
included — judging whether a domain is real needs its input next to it.

Paths in the session are relative to the file, so the whole `igv/` directory
can be moved or shared.


## Changing the analysis

Almost everything worth changing is in `config/config.yaml`:

| Setting | Effect |
| --- | --- |
| `contrast.reference` / `.treatment` | which tissue is the baseline; also names the `*_coordinated` classes |
| `differential.padj_threshold`, `.log2fc_threshold` | what counts as a significant peak |
| `differential.min_count`, `.min_samples` | the low-count filter before DESeq2 |
| `promoter.upstream` / `.downstream` | the window that makes a peak a promoter peak |
| `enrichment.sources`, `.user_threshold` | which ontologies g:Profiler tests |
| `signal.upstream` / `.downstream` / `.bin_size` | the window sampled around each ATAC peak centre |
| `signal.groups`, `.samples` | which BigWig tracks are plotted, and in what order |
| `reference.*` | where the genome, GTF and blacklist live |

After changing a parameter, `uv run snakemake --cores 4` reruns only what
depends on it. Snakemake does not track `config.yaml` edits by default, so add
`--forcerun` for the affected rule if you want to be sure.
