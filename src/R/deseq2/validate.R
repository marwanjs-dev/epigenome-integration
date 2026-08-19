# Input checking for the DESeq2 step.
#
# DESeq2 will happily run on a matrix whose columns are in a different order
# than the metadata rows and silently give the wrong answer, so these checks
# earn their length.


read_count_matrix <- function(path) {
  counts_df <- read.delim(
    path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!"peak_id" %in% colnames(counts_df)) {
    stop("The count matrix must contain a 'peak_id' column.", call. = FALSE)
  }

  if (anyNA(counts_df$peak_id)) {
    stop("The count matrix contains missing peak identifiers.", call. = FALSE)
  }

  if (anyDuplicated(counts_df$peak_id)) {
    stop("The count matrix contains duplicated peak identifiers.", call. = FALSE)
  }

  sample_columns <- setdiff(colnames(counts_df), "peak_id")

  if (length(sample_columns) == 0) {
    stop("The count matrix does not contain sample columns.", call. = FALSE)
  }

  count_matrix <- as.matrix(counts_df[, sample_columns, drop = FALSE])
  rownames(count_matrix) <- counts_df$peak_id

  if (!is.numeric(count_matrix)) {
    stop("The count matrix contains non-numeric values.", call. = FALSE)
  }

  if (anyNA(count_matrix)) {
    stop("The count matrix contains missing values.", call. = FALSE)
  }

  if (any(count_matrix < 0)) {
    stop("The count matrix contains negative values.", call. = FALSE)
  }

  if (any(count_matrix %% 1 != 0)) {
    stop("The count matrix contains non-integer values.", call. = FALSE)
  }

  storage.mode(count_matrix) <- "integer"

  count_matrix
}


read_metadata <- function(path, sample_columns, reference, treatment) {
  metadata_df <- read.csv(
    path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  missing_columns <- setdiff(c("sample", "tissue"), colnames(metadata_df))

  if (length(missing_columns) > 0) {
    stop(
      paste(
        "The metadata is missing required columns:",
        paste(missing_columns, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  if (anyNA(metadata_df$sample)) {
    stop("The metadata contains missing sample names.", call. = FALSE)
  }

  if (anyDuplicated(metadata_df$sample)) {
    stop("The metadata contains duplicated sample names.", call. = FALSE)
  }

  # Order, not just membership: DESeq2 pairs columns with rows positionally.
  if (!identical(metadata_df$sample, sample_columns)) {
    stop(
      paste0(
        "The sample order in the metadata does not match the count-matrix ",
        "columns.\n\n",
        "Metadata order:     ", paste(metadata_df$sample, collapse = ", "),
        "\nCount-matrix order: ", paste(sample_columns, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  metadata_df$tissue <- tolower(trimws(metadata_df$tissue))
  expected <- c(reference, treatment)
  unexpected <- setdiff(unique(metadata_df$tissue), expected)

  if (length(unexpected) > 0) {
    stop(
      paste("Unexpected tissue values:", paste(unexpected, collapse = ", ")),
      call. = FALSE
    )
  }

  if (!all(expected %in% metadata_df$tissue)) {
    stop(
      sprintf(
        "Both '%s' and '%s' must be present in the metadata.",
        reference,
        treatment
      ),
      call. = FALSE
    )
  }

  # The reference level comes first so a positive log2FoldChange means
  # "higher in the treatment tissue".
  metadata_df$tissue <- factor(metadata_df$tissue, levels = expected)
  rownames(metadata_df) <- metadata_df$sample

  metadata_df
}
