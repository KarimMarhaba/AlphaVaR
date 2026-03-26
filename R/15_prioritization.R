# ===========================================================================
# 15_prioritization.R — Generic Aggregation Engine & Medical Wrappers
# ===========================================================================
# TASK: Regulatory Impact Prioritization
#
# Architecture:
#   av_summarize()                    — Generic backend engine
#   av_summarize_regulatory_impact()  — Medical frontend wrapper (variant-level)
#
# Storage: obj$stats$summary[[group_by]]
# ===========================================================================


#' Summarize an AlphaVarSet by Arbitrary Grouping
#'
#' Generic aggregation engine that computes a battery of summary statistics
#' per group. Supports optional two-step weighted aggregation via
#' \code{balance_by} to correct for track-imbalance (e.g., CHIP_HISTONE
#' having 15× more tracks than CAGE).
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param group_by Character. Column name to group by (e.g.
#'   \code{"variant_id"}, \code{"modality"}).
#' @param balance_by Character or \code{NULL}. If provided, a two-step
#'   aggregation is performed: first within \code{c(group_by, balance_by)},
#'   then across \code{group_by}. This equalizes the weight of sparse vs.
#'   dense categories for \code{mean_score} and \code{median_score}.
#'   Metrics that must reflect the absolute raw data (\code{max_abs_score},
#'   \code{n_sig_tracks}, \code{lead_category}) bypass this smoothing.
#' @param lead_by Character or \code{NULL}. If provided, identifies the
#'   category (from this column) that produced the single track with the
#'   highest absolute score. Returned as \code{lead_category} (character).
#' @param q_threshold Numeric (0–1). Quantile score threshold for counting
#'   significant tracks (\code{n_sig_tracks}). Default \code{0.95}. Applied
#'   to the \code{score} column (mapped quantile score).
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$summary[[group_by]]} as a tibble.
#'
#' @details
#' **Computed metrics (Compute-All Policy):**
#' \describe{
#'   \item{max_abs_score}{Maximum absolute value of the active score.}
#'   \item{mean_score}{Average of the active score (balanced if \code{balance_by}).}
#'   \item{median_score}{Median of the active score (balanced if \code{balance_by}).}
#'   \item{n_tracks}{Total number of tracks.}
#'   \item{n_tissues}{Number of unique tissues (\code{biosample_name}), or
#'     \code{NA} if column is absent.}
#'   \item{n_sig_tracks}{Count of tracks with \code{abs(score) >= q_threshold}.
#'     Always unbalanced (raw count).}
#'   \item{direction_sign}{Dominant sign of \code{raw_score} (+1 or -1), or
#'     \code{NA} if \code{raw_score} is absent.}
#'   \item{direction_consistency}{Proportion of tracks sharing the dominant
#'     sign (0.5–1.0), or \code{NA} if \code{raw_score} is absent.}
#'   \item{lead_category}{(If \code{lead_by} provided) The category that
#'     produced the max absolute score track. Character.}
#' }
#'
#' @importFrom dplyr group_by summarize n n_distinct left_join
#'   slice_max ungroup across
#' @importFrom rlang sym
#' @importFrom tibble tibble
#' @importFrom stats median
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_summarize(obj, group_by = "variant_id", balance_by = "modality")
#' obj$stats$summary[["variant_id"]]
av_summarize <- function(obj, group_by, balance_by = NULL, lead_by = NULL,
                         q_threshold = 0.95) {
  validate_AlphaVarSet(obj)

  score_col <- get_sc(obj)
  dat <- obj$data

  # --- Input validation -------------------------------------------------------
  if (!group_by %in% names(dat)) {
    stop(paste0("Column '", group_by, "' not found in data."))
  }

  if (!is.null(balance_by) && !balance_by %in% names(dat)) {
    stop(paste0("Column '", balance_by, "' not found in data."))
  }

  if (!is.null(lead_by) && !lead_by %in% names(dat)) {
    stop(paste0("Column '", lead_by, "' not found in data."))
  }

  has_biosample <- "biosample_name" %in% names(dat)
  has_raw       <- "raw_score" %in% names(dat)

  # --- Path 1: Bypass metrics (always from raw, ungrouped data) ---------------
  # These must NOT be affected by balance_by.

  bypass <- dat |>
    dplyr::group_by(!!rlang::sym(group_by)) |>
    dplyr::summarize(
      max_abs_score  = max(abs(.data[[score_col]]), na.rm = TRUE),
      n_tracks       = dplyr::n(),
      n_tissues      = if (has_biosample) {
        dplyr::n_distinct(.data[["biosample_name"]], na.rm = TRUE)
      } else {
        NA_integer_
      },
      n_sig_tracks   = sum(abs(.data[["score"]]) >= q_threshold, na.rm = TRUE),
      .groups = "drop"
    )

  # --- Direction consistency (from raw_score, always unbalanced) ---------------
  if (has_raw) {
    dir_tbl <- dat |>
      dplyr::group_by(!!rlang::sym(group_by)) |>
      dplyr::summarize(
        direction_sign = {
          n_pos <- sum(.data[["raw_score"]] > 0, na.rm = TRUE)
          n_neg <- sum(.data[["raw_score"]] < 0, na.rm = TRUE)
          if (n_pos >= n_neg) 1L else -1L
        },
        direction_consistency = {
          n_pos <- sum(.data[["raw_score"]] > 0, na.rm = TRUE)
          n_neg <- sum(.data[["raw_score"]] < 0, na.rm = TRUE)
          n_total <- n_pos + n_neg
          if (n_total == 0L) NA_real_ else max(n_pos, n_neg) / n_total
        },
        .groups = "drop"
      )

    bypass <- dplyr::left_join(bypass, dir_tbl, by = group_by)
  } else {
    bypass$direction_sign        <- NA_integer_
    bypass$direction_consistency <- NA_real_
  }

  # --- Lead category (from raw data, not balanced) ----------------------------
  if (!is.null(lead_by)) {
    lead_tbl <- dat |>
      dplyr::group_by(!!rlang::sym(group_by)) |>
      dplyr::slice_max(abs(.data[[score_col]]), n = 1, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::select(
        !!rlang::sym(group_by),
        lead_category = !!rlang::sym(lead_by)
      ) |>
      dplyr::mutate(lead_category = as.character(.data[["lead_category"]]))

    bypass <- dplyr::left_join(bypass, lead_tbl, by = group_by)
  }

  # --- Path 2: Balance-sensitive metrics (mean_score, median_score) -----------
  if (!is.null(balance_by)) {
    # Step 1: Aggregate within (group_by × balance_by)
    inner <- dat |>
      dplyr::group_by(!!rlang::sym(group_by), !!rlang::sym(balance_by)) |>
      dplyr::summarize(
        inner_mean   = mean(.data[[score_col]], na.rm = TRUE),
        inner_median = stats::median(.data[[score_col]], na.rm = TRUE),
        .groups = "drop"
      )

    # Step 2: Aggregate across balance categories -> one row per group_by
    balanced <- inner |>
      dplyr::group_by(!!rlang::sym(group_by)) |>
      dplyr::summarize(
        mean_score   = mean(.data[["inner_mean"]], na.rm = TRUE),
        median_score = stats::median(.data[["inner_median"]], na.rm = TRUE),
        .groups = "drop"
      )
  } else {
    # No balancing: compute directly from raw data
    balanced <- dat |>
      dplyr::group_by(!!rlang::sym(group_by)) |>
      dplyr::summarize(
        mean_score   = mean(.data[[score_col]], na.rm = TRUE),
        median_score = stats::median(.data[[score_col]], na.rm = TRUE),
        .groups = "drop"
      )
  }

  # --- Combine both paths ------------------------------------------------------
  result <- dplyr::left_join(bypass, balanced, by = group_by)

  # --- Store & return -----------------------------------------------------------
  if (is.null(obj$stats$summary)) {
    obj$stats$summary <- list()
  }
  obj$stats$summary[[group_by]] <- result

  obj
}


# ===========================================================================
# Medical Wrappers
# ===========================================================================

#' Summarize Regulatory Impact per Variant
#'
#' Convenience wrapper that calls \code{\link{av_summarize}} with
#' biologically meaningful defaults for variant-level prioritization:
#' groups by \code{variant_id}, balances across \code{modality}, and
#' identifies the leading modality.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param q_threshold Numeric (0–1). Quantile score threshold for
#'   counting significant tracks. Default \code{0.95}.
#'
#' @return The updated \code{AlphaVarSet} object with results in
#'   \code{obj$stats$summary[["variant_id"]]}.
#'
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_summarize_regulatory_impact(obj)
#' obj$stats$summary[["variant_id"]]
av_summarize_regulatory_impact <- function(obj, q_threshold = 0.95) {
  av_summarize(obj,
               group_by    = "variant_id",
               balance_by  = "modality",
               lead_by     = "modality",
               q_threshold = q_threshold)
}
