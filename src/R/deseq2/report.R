# Output writing for the DESeq2 step: tables, plots and the text summary.


write_tsv <- function(frame, path) {
  write.table(frame, file = path, sep = "\t", quote = FALSE, row.names = FALSE)

  invisible(path)
}


results_to_frame <- function(results_object) {
  frame <- data.frame(
    peak_id = rownames(results_object),
    as.data.frame(results_object),
    row.names = NULL,
    check.names = FALSE
  )

  # Untested peaks (padj = NA) sort last rather than first.
  frame[order(is.na(frame$padj), frame$padj, frame$pvalue), ]
}


normalized_counts_frame <- function(dds) {
  matrix <- counts(dds, normalized = TRUE)

  data.frame(
    peak_id = rownames(matrix),
    matrix,
    row.names = NULL,
    check.names = FALSE
  )
}


write_ma_plot <- function(results_object, path, alpha) {
  pdf(path, width = 8, height = 6)
  on.exit(dev.off(), add = TRUE)

  plotMA(results_object, alpha = alpha, ylim = c(-5, 5))

  invisible(path)
}


write_pca_plot <- function(dds, path) {
  variance_stabilized <- vst(dds, blind = FALSE)

  pdf(path, width = 8, height = 6)
  on.exit(dev.off(), add = TRUE)

  print(plotPCA(variance_stabilized, intgroup = "tissue"))

  invisible(path)
}


write_summary <- function(path, settings, counts, results_object) {
  connection <- file(path, open = "wt")
  sink(connection)
  on.exit(
    {
      sink()
      close(connection)
    },
    add = TRUE
  )

  cat(settings$title, "\n")
  cat(strrep("=", nchar(settings$title)), "\n\n", sep = "")

  cat(sprintf("Contrast: %s versus %s\n", settings$treatment, settings$reference))
  cat(sprintf(
    "Positive log2FoldChange: greater %s in %s\n",
    settings$signal,
    settings$treatment
  ))
  cat(sprintf(
    "Negative log2FoldChange: greater %s in %s\n\n",
    settings$signal,
    settings$reference
  ))

  cat(sprintf("Adjusted p-value threshold: %.3f\n", settings$padj))
  cat(sprintf("Absolute log2 fold-change threshold: %.2f\n\n", settings$log2fc))

  cat(sprintf("Input peaks: %s\n", format(counts$input, big.mark = ",")))
  cat(sprintf("Peaks after filtering: %s\n", format(counts$kept, big.mark = ",")))
  cat(sprintf(
    "Significant peaks: %s\n\n",
    format(counts$significant, big.mark = ",")
  ))

  print(summary(results_object))

  invisible(path)
}


write_session_info <- function(path) {
  connection <- file(path, open = "wt")
  sink(connection)
  on.exit(
    {
      sink()
      close(connection)
    },
    add = TRUE
  )

  print(sessionInfo())

  invisible(path)
}
