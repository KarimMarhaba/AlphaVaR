#' Import AlphaGenome Results
#'
#' Reads an AlphaGenome CSV file and creates an \code{AlphaVarSet} object.
#' AlphaGenome ships a stable schema. Column names are preserved verbatim
#' (e.g. \code{variant_id}, \code{quantile_score}, \code{raw_score},
#' \code{output_type}, \code{gene_name}, \code{scored_interval}).
#'
#' @param file Path to the AlphaGenome CSV file.
#' @param sep Field separator (default \code{","}).
#' @param verbose Logical. If \code{TRUE} (default), emit progress messages.
#'
#' @return An \code{AlphaVarSet} object with all CSV columns preserved.
#' @importFrom readr read_delim
#' @importFrom dplyr mutate across any_of
#' @importFrom rlang inform abort warn
#' @export
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file, verbose = FALSE)
#' obj
#'
#' # All 25 AlphaGenome columns survive import. Only low-cardinality metadata
#' # is cast to factor, which keeps large score tables in memory.
#' dim(obj$data)
#' levels(obj$data$output_type)
#'
#' # quantile_score becomes the active score whenever the CSV carries it.
#' obj$meta$active_score
#' av_set_active_score(obj, "raw")$meta$active_score
#' head(av_get_scores(obj))
av_import_csv <- function(file, sep = ",", verbose = TRUE) {
  if (!file.exists(file)) {
    rlang::abort(paste("File not found:", file))
  }

  if (verbose) rlang::inform(paste("Reading", basename(file), "..."))

  raw_data <- readr::read_delim(file, delim = sep, show_col_types = FALSE)

  csv_cols <- names(raw_data)
  if (!"variant_id" %in% csv_cols) {
    rlang::abort(paste0(
      "CSV missing required column 'variant_id'.\n",
      "Found: ", paste(utils::head(csv_cols, 10), collapse = ", ")
    ))
  }
  has_q <- "quantile_score" %in% csv_cols
  has_r <- "raw_score" %in% csv_cols
  if (!has_q && !has_r) {
    rlang::abort(paste0(
      "CSV must contain at least one of 'quantile_score' or 'raw_score'.\n",
      "Found: ", paste(utils::head(csv_cols, 10), collapse = ", ")
    ))
  }

  clean_data <- raw_data
  if (has_q) {
    clean_data <- dplyr::mutate(clean_data, quantile_score = as.numeric(quantile_score))
    n_na <- sum(is.na(clean_data$quantile_score))
    if (n_na > 0) {
      rlang::warn(paste(n_na, "quantile_score values became NA. Check column type."))
    }
  }
  if (has_r) {
    clean_data <- dplyr::mutate(clean_data, raw_score = as.numeric(raw_score))
    n_na <- sum(is.na(clean_data$raw_score))
    if (n_na > 0) {
      rlang::warn(paste(n_na, "raw_score values became NA. Check column type."))
    }
  }

  # Low-cardinality metadata columns get factor-cast to shrink the RAM
  # footprint of large AlphaGenome datasets (many tracks per variant).
  factor_targets <- c(
    "output_type", "track_name", "biosample_name", "biosample_type",
    "ontology_curie", "data_source", "variant_scorer"
  )
  present_targets <- intersect(factor_targets, names(clean_data))
  if (length(present_targets) > 0) {
    clean_data <- dplyr::mutate(
      clean_data,
      dplyr::across(dplyr::any_of(present_targets), factor)
    )
  }

  default_active <- if (has_q) "quantile_score" else "raw_score"

  AlphaVarSet(
    data = clean_data,
    meta = list(
      filename     = basename(file),
      imported_at  = Sys.time(),
      active_score = default_active
    )
  )
}
