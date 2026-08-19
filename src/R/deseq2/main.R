# Differential accessibility / enrichment testing with DESeq2.
#
# Usage (normally issued for you by `epi diff run`):
#
#   Rscript src/R/deseq2/main.R \
#     --counts     results/counts/atacseq/counts.tsv \
#     --metadata   config/samples/atacseq.csv \
#     --outdir     results/differential/atacseq \
#     --prefix     atacseq \
#     --title      "ATAC-seq differential accessibility analysis" \
#     --signal     accessibility \
#     --reference  liver \
#     --treatment  kidney \
#     --padj 0.05 --log2fc 1 --min-count 10 --min-samples 2

suppressPackageStartupMessages({
  library(DESeq2)
})

script_directory <- local({
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", arguments, value = TRUE)

  if (length(file_argument) == 0) {
    return(".")
  }

  dirname(sub("^--file=", "", file_argument[[1]]))
})

source(file.path(script_directory, "arguments.R"))
source(file.path(script_directory, "validate.R"))
source(file.path(script_directory, "report.R"))


# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

parsed <- parse_arguments(commandArgs(trailingOnly = TRUE))

require_arguments(
  parsed,
  c(
    "counts", "metadata", "outdir", "prefix", "title", "signal",
    "reference", "treatment", "padj", "log2fc", "min_count", "min_samples"
  )
)

settings <- list(
  title = parsed$title,
  signal = parsed$signal,
  reference = parsed$reference,
  treatment = parsed$treatment,
  padj = as_number(parsed, "padj"),
  log2fc = as_number(parsed, "log2fc")
)

minimum_count <- as_number(parsed, "min_count")
minimum_samples <- as_number(parsed, "min_samples")

output_path <- function(suffix) {
  file.path(parsed$outdir, paste0(parsed$prefix, suffix))
}

dir.create(parsed$outdir, recursive = TRUE, showWarnings = FALSE)


# ---------------------------------------------------------------------------
# Read and check the inputs
# ---------------------------------------------------------------------------

count_matrix <- read_count_matrix(parsed$counts)

metadata_df <- read_metadata(
  parsed$metadata,
  sample_columns = colnames(count_matrix),
  reference = settings$reference,
  treatment = settings$treatment
)


# ---------------------------------------------------------------------------
# Fit the model
# ---------------------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata_df,
  design = ~tissue
)

# Peaks seen in only one sample carry no information about a two-group
# contrast and only cost multiple-testing power.
keep <- rowSums(counts(dds) >= minimum_count) >= minimum_samples
dds <- dds[keep, ]

if (nrow(dds) == 0) {
  stop("No peaks remained after low-count filtering.", call. = FALSE)
}

message(sprintf(
  "Retained %s of %s peaks after filtering.",
  format(nrow(dds), big.mark = ","),
  format(nrow(count_matrix), big.mark = ",")
))

dds <- DESeq(dds)

results_object <- results(
  dds,
  contrast = c("tissue", settings$treatment, settings$reference),
  alpha = settings$padj
)


# ---------------------------------------------------------------------------
# Write the outputs
# ---------------------------------------------------------------------------

results_df <- results_to_frame(results_object)

significant_df <- results_df[
  !is.na(results_df$padj) &
    results_df$padj < settings$padj &
    abs(results_df$log2FoldChange) >= settings$log2fc,
]

all_results_path <- write_tsv(results_df, output_path("_differential_all.tsv"))
significant_path <- write_tsv(
  significant_df,
  output_path("_differential_significant.tsv")
)

write_tsv(normalized_counts_frame(dds), output_path("_normalized_counts.tsv"))
write_ma_plot(results_object, output_path("_ma_plot.pdf"), alpha = settings$padj)
write_pca_plot(dds, output_path("_pca.pdf"))

write_summary(
  output_path("_deseq2_summary.txt"),
  settings = settings,
  counts = list(
    input = nrow(count_matrix),
    kept = nrow(dds),
    significant = nrow(significant_df)
  ),
  results_object = results_object
)

write_session_info(output_path("_r_session_info.txt"))

message(settings$title)
message(sprintf("All results:         %s", all_results_path))
message(sprintf("Significant results: %s", significant_path))
message(sprintf(
  "Significant peaks:   %s",
  format(nrow(significant_df), big.mark = ",")
))
