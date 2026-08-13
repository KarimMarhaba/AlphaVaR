#' Constructor for AlphaVarSet objects
#'
#' Internal function to create the object. Use \code{av_import_csv()} instead.
#'
#' @param data A tibble containing the variant data.
#' @param meta A list containing metadata.
#'
#' @return An object of class \code{AlphaVarSet}.
#' @keywords internal
new_AlphaVarSet <- function(data, meta = list()) {
  if (is.null(meta$active_score)) {
    meta$active_score <- "quantile_score"
  }

  structure(
    list(
      data  = data,
      meta  = meta,
      stats = list()
    ),
    class = "AlphaVarSet"
  )
}

#' Validator for AlphaVarSet objects
#'
#' Checks that the object exposes the new-contract columns: \code{variant_id}
#' plus at least one of \code{quantile_score} or \code{raw_score}, each numeric
#' when present. If \code{meta$active_score} is set, the column it references
#' must exist and be numeric.
#'
#' @param x An \code{AlphaVarSet} object.
#' @return The object if valid, error otherwise.
#' @keywords internal
validate_AlphaVarSet <- function(x) {
  if (!inherits(x, "AlphaVarSet")) {
    stop("Object is not of class 'AlphaVarSet'", call. = FALSE)
  }

  if (!"variant_id" %in% names(x$data)) {
    stop("Invalid AlphaVarSet: column 'variant_id' is required.", call. = FALSE)
  }

  has_q <- "quantile_score" %in% names(x$data)
  has_r <- "raw_score"      %in% names(x$data)
  if (!has_q && !has_r) {
    stop(
      "Invalid AlphaVarSet: must contain at least one of ",
      "'quantile_score' or 'raw_score'.",
      call. = FALSE
    )
  }
  if (has_q && !is.numeric(x$data$quantile_score)) {
    stop("Invalid AlphaVarSet: 'quantile_score' must be numeric.", call. = FALSE)
  }
  if (has_r && !is.numeric(x$data$raw_score)) {
    stop("Invalid AlphaVarSet: 'raw_score' must be numeric.", call. = FALSE)
  }

  active <- x$meta$active_score
  if (!is.null(active) && nzchar(active)) {
    if (!active %in% names(x$data)) {
      stop("Invalid AlphaVarSet: meta$active_score = '", active,
           "' but no such column exists.", call. = FALSE)
    }
    if (!is.numeric(x$data[[active]])) {
      stop("Invalid AlphaVarSet: active score column '", active,
           "' must be numeric.", call. = FALSE)
    }
  }

  x
}

#' Helper to create the object safely
#' @keywords internal
AlphaVarSet <- function(data, meta = list()) {
  validate_AlphaVarSet(new_AlphaVarSet(data, meta))
}

#' Print method for AlphaVarSet
#'
#' @param x An \code{AlphaVarSet} object.
#' @param ... Additional arguments.
#' @export
print.AlphaVarSet <- function(x, ...) {
  n_vars   <- nrow(x$data)
  n_unique <- dplyr::n_distinct(x$data$variant_id)
  cat("=== AlphaVarSet Object ===\n")
  cat("Entries:   ", format(n_vars, big.mark = ","), "\n")
  cat("Variants:  ", format(n_unique, big.mark = ","), "\n")

  if ("output_type" %in% names(x$data)) {
    n_mods <- length(unique(x$data$output_type))
    cat("Modalities:", n_mods, "\n")
  }

  canonical_core <- c("variant_id", "quantile_score", "raw_score",
                      "output_type", "gene_name", "scored_interval")
  extra_cols <- setdiff(names(x$data), canonical_core)
  if (length(extra_cols) > 0) {
    cat("Columns:   ", ncol(x$data),
        "(incl.", length(extra_cols), "extra)\n")
  }

  active <- x$meta$active_score
  if (!is.null(active) && nzchar(active)) {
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
#' Switch between quantile and raw score for downstream analyses. Cached
#' statistics are cleared on a real mode change to prevent stale results.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param score_type Character: \code{"quantile"} (default) or \code{"raw"}.
#'
#' @return The modified \code{AlphaVarSet} with updated \code{meta$active_score}.
#' @export
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#' obj$meta$active_score
#'
#' obj <- av_calc_enrichment(obj, group_by = "output_type")
#' names(obj$stats)
#'
#' # The switch invalidates every cached result computed on the old column.
#' obj <- av_set_active_score(obj, "raw")
#' obj$meta$active_score
#' length(obj$stats)
av_set_active_score <- function(obj, score_type = c("quantile", "raw")) {
  validate_AlphaVarSet(obj)
  score_type <- match.arg(score_type)

  new_col <- if (score_type == "raw") "raw_score" else "quantile_score"

  if (!new_col %in% names(obj$data)) {
    stop(
      "Cannot switch to '", score_type, "' mode: column '", new_col,
      "' not found in data.\nAvailable: ",
      paste(utils::head(names(obj$data), 10), collapse = ", "),
      call. = FALSE
    )
  }

  old_col <- obj$meta$active_score %||% "quantile_score"
  if (new_col != old_col) {
    obj$stats <- list()
    rlang::inform(paste0(
      "Switched active score: ", old_col, " -> ", new_col,
      ". Statistics cleared."
    ))
  }
  obj$meta$active_score <- new_col
  obj
}

#' Extract Active Score Vector
#'
#' Returns the numeric score vector for the currently active score column
#' (\code{"quantile_score"} or \code{"raw_score"}).
#'
#' @param obj An \code{AlphaVarSet} object.
#'
#' @return A numeric vector of length \code{nrow(obj$data)}.
#' @export
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#' summary(av_get_scores(obj))
#'
#' # quantile_score is a bounded rarity measure, raw_score an unbounded
#' # directional effect, so the same call returns a different scale per mode.
#' obj_raw <- av_set_active_score(obj, "raw")
#' summary(av_get_scores(obj_raw))
av_get_scores <- function(obj) {
  validate_AlphaVarSet(obj)
  obj$data[[get_sc(obj)]]
}
