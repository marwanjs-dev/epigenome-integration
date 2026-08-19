# Command-line parsing shared by the DESeq2 entry point.
#
# Arguments arrive as `--name value` pairs so that the caller never has to
# remember a positional order. `epi diff run` builds them from config.yaml.

parse_arguments <- function(arguments) {
  if (length(arguments) %% 2 != 0) {
    stop("Arguments must be given as --name value pairs.", call. = FALSE)
  }

  names_given <- arguments[c(TRUE, FALSE)]
  values_given <- arguments[c(FALSE, TRUE)]

  if (!all(startsWith(names_given, "--"))) {
    stop("Every argument name must start with '--'.", call. = FALSE)
  }

  parsed <- as.list(values_given)
  names(parsed) <- gsub("-", "_", substring(names_given, 3), fixed = TRUE)

  parsed
}


require_arguments <- function(parsed, required) {
  missing <- setdiff(required, names(parsed))

  if (length(missing) > 0) {
    stop(
      paste0(
        "Missing required arguments: --",
        paste(gsub("_", "-", missing, fixed = TRUE), collapse = ", --")
      ),
      call. = FALSE
    )
  }

  invisible(parsed)
}


as_number <- function(parsed, name) {
  value <- suppressWarnings(as.numeric(parsed[[name]]))

  if (is.na(value)) {
    stop(
      sprintf("--%s must be a number.", gsub("_", "-", name, fixed = TRUE)),
      call. = FALSE
    )
  }

  value
}
