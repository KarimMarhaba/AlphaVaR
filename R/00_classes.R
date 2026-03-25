#' Constructor for AlphaVarSet objects
#'
#' Internal function to create the object. Use av_import_csv() instead.
#'
#' @param data A tibble containing the variant data.
#' @param meta A list containing metadata (filename, date).
#'
#' @return An object of class AlphaVarSet.
#' @keywords internal
new_AlphaVarSet <- function(data, meta = list()) {
  # Set default active_score if not provided

  if (is.null(meta$active_score)) {
    meta$active_score <- "score"
  }
  
  structure(
    list(
      data = data,
      meta = meta,
      stats = list() # Placeholder for future results
    ),
    class = "AlphaVarSet"
  )
}

#' Validator for AlphaVarSet objects
#'
#' Checks if the object is structurally sound.
#' Only `variant_id` and `score` are strictly required. All other columns
#' (including `modality`, `gene`, `coords`, etc.) are optional and will be
#' preserved if present.
#'
#' @param x An AlphaVarSet object.
#' @return The object if valid, error otherwise.
#' @keywords internal
validate_AlphaVarSet <- function(x) {
  # 1. Check class
  if (!inherits(x, "AlphaVarSet")) {
    stop("Object is not of class 'AlphaVarSet'", call. = FALSE)
  }
  
  # 2. Check essential internal columns (FLEXIBLE ARCHITECTURE)
  # Only variant_id and score are REQUIRED - all other columns are optional
  required_cols <- c("variant_id", "score")
  missing_cols <- setdiff(required_cols, names(x$data))
  
  if (length(missing_cols) > 0) {
    stop(
      "Invalid AlphaVarSet: Missing required columns: ", 
      paste(missing_cols, collapse = ", "),
      ". At minimum, 'variant_id' and 'score' must be present.",
      call. = FALSE
    )
  }
  
  # 3. Check data types
  if (!is.numeric(x$data$score)) {
    stop("Invalid AlphaVarSet: 'score' column must be numeric.", call. = FALSE)
  }
  
  return(x)
}

#' Helper to create the object safely
#' @keywords internal
AlphaVarSet <- function(data, meta = list()) {
  validate_AlphaVarSet(new_AlphaVarSet(data, meta))
}

#' Print method for AlphaVarSet
#' 
#' Gives a nice summary in the console when typing the object name.
#' @param x An AlphaVarSet object.
#' @param ... Additional arguments.
#' @export
print.AlphaVarSet <- function(x, ...) {
  n_vars <- nrow(x$data)
  n_unique <- dplyr::n_distinct(x$data$variant_id)
  cat("=== AlphaVarSet Object ===\n")
  cat("Entries:   ", format(n_vars, big.mark = ","), "\n")
  cat("Variants:  ", format(n_unique, big.mark = ","), "\n")
  
  # Modality is optional - only show if present
  if ("modality" %in% names(x$data)) {
    n_mods <- length(unique(x$data$modality))
    cat("Modalities:", n_mods, "\n")
  }
  
  # Show additional columns count
  extra_cols <- setdiff(names(x$data), c("variant_id", "score", "modality", "gene", "coords"))
  if (length(extra_cols) > 0) {
    cat("Columns:   ", ncol(x$data), "(incl.", length(extra_cols), "custom)\n")
  }
  
  # Show active score mode
  active <- x$meta$active_score %||% "score"
  if (active != "score") {
    cat("Score Mode:", active, "\n")
  }
  
  cat("Source:    ", x$meta$filename %||% "Unknown", "\n")
  if (length(x$stats) > 0) {
    cat("Computed:  ", paste(names(x$stats), collapse = ", "), "\n")
  }

  invisible(x)
}

#' Set Active Score Type
#'
#' Switch between quantile score and raw score for all downstream analyses.
#' Changing the active score clears cached statistics to prevent stale results.
#'
#' @param obj An AlphaVarSet object.
#' @param score_type Character: "quantile" (default) or "raw".
#'
#' @return The modified AlphaVarSet object with updated meta$active_score.
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' # Check current active score
#' obj$meta$active_score
#' # Switching to raw only works if raw_score column exists
#' \dontrun{
#' obj <- av_set_active_score(obj, "raw")
#' }
av_set_active_score <- function(obj, score_type = c("quantile", "raw")) {
  validate_AlphaVarSet(obj)
  
  score_type <- match.arg(score_type)
  
  # Map user-friendly names to internal column names
  new_col <- if (score_type == "raw") "raw_score" else "score"
  

  # Check if raw_score exists when switching to raw mode
  if (new_col == "raw_score" && !("raw_score" %in% names(obj$data))) {
    stop(
      "Cannot switch to raw score mode: 'raw_score' column not found in data.\n",
      "Available columns: ", paste(head(names(obj$data), 10), collapse = ", "),
      call. = FALSE
    )
  }
  
  # Check if we're actually changing
  old_col <- obj$meta$active_score %||% "score"
  if (new_col != old_col) {
    # Clear stats to prevent stale calculations
    obj$stats <- list()
    rlang::inform(paste0(
      "Switched active score: ", old_col, " -> ", new_col, ". ",
      "Statistics cleared."
    ))
  }
  
  obj$meta$active_score <- new_col
  return(obj)
}

#' Extract Active Score Vector
#'
#' Convenience accessor that returns the numeric score vector corresponding
#' to the currently active score mode (\code{"score"} for quantile,
#' \code{"raw_score"} for raw).
#'
#' @param obj An \code{AlphaVarSet} object.
#'
#' @return A numeric vector of scores (length = \code{nrow(obj$data)}).
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' scores <- av_get_scores(obj)
#' head(scores)
av_get_scores <- function(obj) {
  validate_AlphaVarSet(obj)
  score_col <- get_sc(obj)

  if (!score_col %in% names(obj$data)) {
    rlang::abort(paste0(
      "Active score column '", score_col, "' not found in $data. ",
      "Switch back with av_set_active_score(obj, 'quantile')."
    ))
  }

  obj$data[[score_col]]
}