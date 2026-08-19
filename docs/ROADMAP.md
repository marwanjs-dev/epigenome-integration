# Project status and roadmap

This checklist reflects files currently present in the project. A checked item
has reproducible outputs in the laptop-scale analysis; an unchecked item is
implemented but not yet run, or belongs to a future extension. The core
ATAC-seq × H3K27ac study does not depend on completing the ChromHMM extension.

## Core study

### A. Data acquisition and read processing

- [x] Select six released ENCODE experiments
- [x] Preserve experiment design, FASTQ manifests, URLs and checksums
- [x] Build and validate ATAC-seq and ChIP-seq nf-core sample sheets
- [x] Downsample ATAC-seq to 6 million reads/read pairs per library with SeqKit seed 42
- [x] Downsample H3K27ac and input ChIP-seq to 4 million reads per library with SeqKit seed 42
- [x] Run nf-core/atacseq 2.1.2
- [x] Run nf-core/chipseq 2.1.0
- [x] Review pipeline QC, consensus peaks, featureCounts and BigWig tracks
- [ ] Repeat both nf-core workflows at full depth for definitive biological estimates

### B. Differential analysis

- [x] Prepare count matrices and four-column peak BED files
- [x] Run DESeq2 differential accessibility for ATAC-seq
- [x] Run DESeq2 differential enrichment for H3K27ac
- [x] Retain all-tested and significant result tables, normalized counts, PCA and MA plots

### C. ATAC-seq × H3K27ac integration

- [x] Attach coordinates to differential result tables
- [x] Intersect significant peaks by genomic coordinate
- [x] Classify coordinated and discordant changes
- [x] Collapse multiple H3K27ac partners to one row per ATAC peak
- [x] Build the matched all-tested background universe
- [x] Extract transcript start sites from the reference GTF
- [x] Assign nearest TSS and candidate gene
- [x] Annotate strand-aware promoter and distal regions
- [x] Test the tissue-by-region-type association
- [x] Generate gene-level regulatory tables
- [x] Run promoter- and distal-matched g:Profiler enrichment

### D. Signal and locus validation

- [x] Build peak-centred coordinated and distal region BED files
- [x] Build strand-aware, TSS-centred promoter BED files
- [x] Generate replicate-resolved ATAC/H3K27ac signal matrices
- [x] Generate coordinated, promoter and distal heatmaps/profiles
- [x] Quantify centre-window signal by tissue and assay
- [x] Select representative loci and export a portable IGV session
- [ ] Run `uv run snakemake --cores 4 signal_control`
- [ ] Review H3K27ac beside matching input over coordinated regions
- [ ] Review explicit log2(H3K27ac/input) tracks and profiles

The input-control rules are implemented, but their matrices, ratio tracks and
plots are absent from the current result directory. They are therefore not
marked complete.

### E. Reproducibility and portfolio packaging

- [x] Modular Snakemake stage targets
- [x] Reusable Python package and `epi` command-line interface
- [x] R/DESeq2 module and `renv.lock`
- [x] Locked Python environment with `uv.lock`
- [x] Automated unit, integration and regression tests
- [x] Configuration schema with readable validation errors
- [x] Stage-aware dependency/reference preflight checks
- [x] GitHub Actions continuous integration
- [x] Portfolio README with results, figures, data accessions and limitations
- [x] Version the package and source release as `v0.2.0`
- [ ] Publish/review a GitHub release page and attach any compact result assets

## Optional multi-mark ChromHMM extension

### F. Additional histone-mark ChIP-seq

- [x] Add preliminary experiment and FASTQ-manifest scaffolding
- [ ] Finalize compatible kidney/liver experiments for H3K4me1, H3K4me2, H3K4me3, H3K27me3, H3K9me3 and H3K36me3
- [ ] Download and validate the additional FASTQs
- [ ] Create reduced laptop-compatible samples
- [ ] Run nf-core/chipseq and review QC
- [ ] Retain signal tracks and BAMs for ChromHMM

### G. Histone-only ChromHMM segmentation

- [ ] Build the cell-mark file table
- [ ] Run `BinarizeBam`
- [ ] Compare several state counts and choose a model
- [ ] Learn and inspect the final state model
- [ ] Inspect emission, transition and overlap/enrichment plots
- [ ] Assign biological labels such as promoter, enhancer, transcription and heterochromatin

### H. State/accessibility integration

- [ ] Intersect ChromHMM states with all and differential ATAC peaks
- [ ] Compare kidney and liver state/accessibility combinations
- [ ] Profile histone-mark signal over promoters, enhancers and ATAC peaks
- [ ] Train an integrative ATAC-plus-histone ChromHMM model
- [ ] Compare histone-only and ATAC-plus-histone segmentations
- [ ] Build final multi-track IGV examples
- [ ] Write the final multi-mark biological interpretation
