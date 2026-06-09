#' Generate Data-Overview Summary
#'
#' Returns a compact field-coverage overview as an \code{AlphaVarOverview} object.
#' The \code{$summary} tibble contains one row per tracked field showing the
#' number of unique values, missing values (\code{NA}), and empty values
#' (zero-length or whitespace-only strings). A special \code{"entries"} row
#' reports the total row count.
#'
#' The default tracked fields are \code{variant_id}, \code{coords},
#' \code{gene}, \code{modality}, \code{transcription_factor},
#' \code{histone_mark}, and \code{biosample_name}. Fields not present in the
#' data are silently skipped. Fields in \code{extra_cols} that are not found
#' in the data produce a warning and are skipped.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param extra_cols Character vector of additional column names (internal
#'   names as they exist in \code{obj$data}) to include in the summary.
#' @param balance_by Character or \code{NULL}. Variable to balance the score
#'   statistics over (e.g. \code{"output_type"}). When \code{NULL} (default),
#'   \code{mean_score} and \code{median_score} are computed over all rows, which
#'   weights each modality by its track count (\code{CHIP_HISTONE} contributes
#'   far more rows than \code{CAGE}). When set, a two-step aggregation (within
#'   each element, then across elements) gives every element equal weight. Must differ
#'   from the active score column.
#'
#' @return An object of class \code{AlphaVarOverview}, a named list with:
#' \describe{
#'   \item{\code{$summary}}{Tibble with columns \code{field}, \code{n_unique},
#'     \code{n_missing}, \code{n_empty}.}
#'   \item{\code{$score_col}}{Name of the currently active score column.}
#'   \item{\code{$mean_score}}{Mean of the active score column (balanced if
#'     \code{balance_by} is set).}
#'   \item{\code{$median_score}}{Median of the active score column (balanced if
#'     \code{balance_by} is set).}
#'   \item{\code{$balance_by}}{The balancing variable, or \code{NULL} when the
#'     statistics are unbalanced.}
#'   \item{\code{$breakdowns}}{Named list, initially empty. Populate with
#'     \code{av_overview_breakdown()} results for reuse in reports or Shiny.}
#' }
#'
#' @importFrom dplyr n_distinct bind_rows
#' @importFrom tibble tibble
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_overview_summary(obj)
#' av_overview_summary(obj, extra_cols = c("biosample_type", "data_source"))
#' av_overview_summary(obj, balance_by = "output_type")
av_overview_summary <- function(obj, extra_cols = NULL, balance_by = NULL) {
  validate_AlphaVarSet(obj)

  dat       <- obj$data
  score_col <- get_sc(obj)

  if (!is.null(balance_by)) {
    if (!balance_by %in% names(dat)) {
      stop("Column '", balance_by, "' not found in data. Available columns: ",
           paste(names(dat), collapse = ", "), call. = FALSE)
    }
    if (balance_by == score_col) {
      stop("balance_by ('", balance_by, "') must differ from the active score column.",
           call. = FALSE)
    }
  }

  # Warn about unknown extra_cols before silently dropping them
  if (length(extra_cols) > 0L) {
    unknown <- setdiff(extra_cols, names(dat))
    if (length(unknown) > 0L) {
      warning(
        "The following columns in extra_cols were not found in data and are skipped: ",
        paste(unknown, collapse = ", "),
        call. = FALSE
      )
    }
    # "entries" as an extra column would create a duplicate row
    if ("entries" %in% extra_cols) {
      warning(
        "'entries' is a reserved field name and cannot be used in extra_cols.",
        call. = FALSE
      )
      extra_cols <- setdiff(extra_cols, "entries")
    }
  }

  default_fields <- c("variant_id", "scored_interval", "gene_name", "output_type",
                      "transcription_factor", "histone_mark", "biosample_name")
  all_fields <- union(default_fields, extra_cols)
  present    <- intersect(all_fields, names(dat))

  n <- nrow(dat)

  entries_row <- tibble::tibble(
    field       = "entries",
    n_unique    = n,
    pct_unique  = 100,
    n_missing   = 0L,
    pct_missing = 0,
    n_empty     = 0L,
    pct_empty   = 0
  )

  field_rows <- dplyr::bind_rows(lapply(present, function(col) {
    v         <- dat[[col]]
    n_uniq    <- dplyr::n_distinct(v, na.rm = TRUE)
    n_miss    <- sum(is.na(v))
    n_emp     <- qc_n_empty(v)
    tibble::tibble(
      field       = col,
      n_unique    = n_uniq,
      pct_unique  = if (n == 0L) NA_real_ else round(n_uniq  / n * 100, 2L),
      n_missing   = n_miss,
      pct_missing = if (n == 0L) NA_real_ else round(n_miss  / n * 100, 2L),
      n_empty     = n_emp,
      pct_empty   = if (n == 0L) NA_real_ else round(n_emp   / n * 100, 2L)
    )
  }))

  if (is.null(balance_by)) {
    mean_score   <- mean(dat[[score_col]], na.rm = TRUE)
    median_score <- stats::median(dat[[score_col]], na.rm = TRUE)
  } else {
    dat$.qc_unit <- "all"
    bal          <- .balanced_unit_means(dat, ".qc_unit", balance_by, score_col)
    mean_score   <- bal$mean_score[[1L]]
    median_score <- bal$median_score[[1L]]
  }

  structure(
    list(
      summary      = dplyr::bind_rows(entries_row, field_rows),
      score_col    = score_col,
      mean_score   = mean_score,
      median_score = median_score,
      balance_by   = balance_by,
      breakdowns   = list()
    ),
    class = "AlphaVarOverview"
  )
}

#' Print method for AlphaVarOverview
#'
#' @param x An \code{AlphaVarOverview} object.
#' @param ... Ignored.
#' @export
print.AlphaVarOverview <- function(x, ...) {
  bal_label <- if (is.null(x$balance_by)) "unbalanced" else paste0("balanced by ", x$balance_by)
  cat("=== AlphaVarOverview Summary ===\n")
  cat(sprintf("Score: %s | mean: %.4f  median: %.4f  (%s)\n\n",
              x$score_col, x$mean_score, x$median_score, bal_label))
  print(x$summary, n = Inf)
  invisible(x)
}

#' Per-Element Breakdown for a Column
#'
#' Returns a frequency table for a single column, showing count and percentage
#' of each value. \code{NA} values are labelled \code{"(missing)"} and
#' zero-length / whitespace-only strings are labelled \code{"(empty)"}.
#'
#' When \code{extended = TRUE}, score statistics (mean, median, mode, IQR,
#' min, max, range, sd) are appended per element. A warning is issued because
#' these statistics are aggregated across all other grouping variables and
#' have limited biological interpretability. \code{scores} selects which score
#' column(s) the statistics describe: the active score (default) or both
#' \code{raw_score} and \code{quantile_score} side by side, the latter being
#' useful to spot quantile saturation against raw magnitude.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param col Character. Internal column name (as it exists in \code{obj$data}).
#' @param extended Logical. If \code{TRUE}, appends per-element score statistics
#'   and emits a warning about their limited interpretability.
#' @param scores Character. \code{"active"} (default) reports statistics for the
#'   active score column. \code{"both"} reports them for \code{raw_score} and
#'   \code{quantile_score}, with columns suffixed \code{_raw} / \code{_quantile}.
#'   Only relevant when \code{extended = TRUE}. A missing score column is skipped
#'   with a warning.
#'
#' @return A tibble with columns \code{element}, \code{count}, \code{percent}
#'   (and score statistics when \code{extended = TRUE}), sorted by descending
#'   count.
#' @importFrom tibble tibble
#' @importFrom dplyr case_when left_join bind_rows bind_cols
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_overview_breakdown(obj, "output_type")
#' av_overview_breakdown(obj, "output_type", extended = TRUE)
#' av_overview_breakdown(obj, "output_type", extended = TRUE, scores = "both")
av_overview_breakdown <- function(obj, col, extended = FALSE, scores = c("active", "both")) {
  validate_AlphaVarSet(obj)
  scores <- match.arg(scores)

  if (!col %in% names(obj$data)) {
    stop("Column '", col, "' not found in data.", call. = FALSE)
  }

  v     <- obj$data[[col]]
  v_chr <- as.character(v)
  v_lab <- dplyr::case_when(
    is.na(v)            ~ "(missing)",
    trimws(v_chr) == "" ~ "(empty)",
    TRUE                ~ v_chr
  )

  lvl_counts <- sort(table(v_lab), decreasing = TRUE)
  result <- tibble::tibble(
    element   = names(lvl_counts),
    count   = as.integer(lvl_counts),
    percent = as.double(as.integer(lvl_counts)) / length(v) * 100
  )

  if (extended) {
    dat <- obj$data

    if (scores == "both") {
      candidates <- list(
        list(col = "raw_score",      suffix = "_raw"),
        list(col = "quantile_score", suffix = "_quantile")
      )
      specs   <- Filter(function(s) s$col %in% names(dat), candidates)
      missing <- setdiff(c("raw_score", "quantile_score"),
                         vapply(specs, `[[`, character(1L), "col"))
      if (length(missing) > 0L) {
        rlang::warn(paste0(
          "av_overview_breakdown(scores = \"both\"): score column(s) not found and skipped: ",
          paste(missing, collapse = ", "), "."
        ))
      }
      if (length(specs) == 0L) specs <- list(list(col = get_sc(obj), suffix = ""))
    } else {
      specs <- list(list(col = get_sc(obj), suffix = ""))
    }

    warning(
      "Score statistics in av_overview_breakdown(extended = TRUE) are aggregated across ALL ",
      "output types, tissues, and other grouping variables. They reflect a mixture of ",
      "contexts and have limited biological interpretability.\n",
      "Score column(s) reported: ",
      paste(vapply(specs, `[[`, character(1L), "col"), collapse = ", "), ".",
      call. = FALSE
    )

    level_rows <- lapply(result$element, function(lvl) {
      switch(lvl,
        "(missing)" = is.na(v),
        "(empty)"   = !is.na(v) & trimws(v_chr) == "",
        !is.na(v) & v_chr == lvl
      )
    })

    score_stats <- tibble::tibble(element = result$element)
    for (spec in specs) {
      per_level <- dplyr::bind_rows(lapply(level_rows, function(rows) {
        .qc_score_stats(dat[[spec$col]][rows], suffix = spec$suffix)
      }))
      score_stats <- dplyr::bind_cols(score_stats, per_level)
    }

    result <- dplyr::left_join(result, score_stats, by = "element")
  }

  result
}

# One-row tibble of the eight per-element score statistics, column names suffixed.
# min/max/range are guarded for the all-NA element so range() does not warn.
.qc_score_stats <- function(sv, suffix = "") {
  has_val <- !all(is.na(sv))
  out <- tibble::tibble(
    mean   = mean(sv, na.rm = TRUE),
    median = stats::median(sv, na.rm = TRUE),
    mode   = qc_mode_approx(sv),
    iqr    = stats::IQR(sv, na.rm = TRUE),
    min    = if (has_val) min(sv, na.rm = TRUE) else NA_real_,
    max    = if (has_val) max(sv, na.rm = TRUE) else NA_real_,
    range  = if (has_val) diff(range(sv, na.rm = TRUE)) else NA_real_,
    sd     = stats::sd(sv, na.rm = TRUE)
  )
  if (nzchar(suffix)) names(out) <- paste0(names(out), suffix)
  out
}

qc_mode_approx <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  # 4 dp bins near-identical continuous scores before the modal pick.
  as.numeric(names(sort(table(round(x, 4L)), decreasing = TRUE))[[1L]])
}

qc_n_empty <- function(v) {
  v_chr <- as.character(v)
  sum(!is.na(v) & trimws(v_chr) == "")
}
