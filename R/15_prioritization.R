#' Summarize an AlphaVarSet by Arbitrary Grouping
#'
#' Generic aggregation engine that computes a battery of summary statistics
#' per group. Supports optional two-step weighted aggregation via
#' \code{balance_by} to correct for track-imbalance (e.g., CHIP_HISTONE
#' having 15× more tracks than CAGE).
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param group_by Character. Column name to group by (e.g.
#'   \code{"variant_id"}, \code{"output_type"}).
#' @param balance_by Character or \code{NULL}. If provided, a two-step
#'   aggregation is performed: first within \code{c(group_by, balance_by)},
#'   then across \code{group_by}. This equalizes the weight of sparse vs.
#'   dense categories for \code{mean_score} and \code{median_score}.
#'   Metrics that must reflect the absolute raw data (\code{max_abs_score},
#'   \code{n_sig_tracks}, \code{lead_category}) bypass this smoothing.
#' @param lead_by Character or \code{NULL}. If provided, identifies the
#'   category (from this column) that produced the single track with the
#'   highest absolute score. Returned as \code{lead_category} (character).
#' @param q_threshold Numeric (0-1). Quantile score threshold for counting
#'   significant tracks (\code{n_sig_tracks}). Default \code{0.95}. Applied
#'   to the \code{quantile_score} column.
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
#'   \item{n_tracks}{Total number of rows (tracks) in the group.}
#'   \item{n_variants}{Number of distinct \code{variant_id} values in the
#'     group. For non-variant groupings (e.g., \code{gene_name}) this is the
#'     count of unique variants annotated to that group.}
#'   \item{n_tissues}{Number of unique tissues (\code{biosample_name}), or
#'     \code{NA} if column is absent.}
#'   \item{n_sig_tracks}{Count of tracks with
#'     \code{abs(quantile_score) >= q_threshold}. Always unbalanced (raw count).}
#'   \item{direction_sign}{Dominant sign of \code{raw_score}: \code{+1L} if
#'     positive scores outnumber negative, \code{-1L} if negative outnumber
#'     positive, \code{NA_integer_} on tie or when no signed values exist.
#'     Also \code{NA} if \code{raw_score} is absent.}
#'   \item{direction_consistency}{Proportion of tracks sharing the dominant
#'     sign (0.5–1.0), or \code{NA} if \code{raw_score} is absent.}
#'   \item{lead_category}{(If \code{lead_by} provided) The category that
#'     produced the max absolute score track. Character.}
#' }
#'
#' @importFrom dplyr group_by summarize mutate select left_join slice_max
#'   ungroup case_when if_else any_of n n_distinct
#' @importFrom rlang sym
#' @importFrom stats median
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_summarize(obj, group_by = "variant_id", balance_by = "output_type")
#' obj$stats$summary[["variant_id"]]
av_summarize <- function(obj, group_by, balance_by = NULL, lead_by = NULL,
                         q_threshold = 0.95) {
  validate_AlphaVarSet(obj)
  # q_threshold = 0.95 marks the top-5% quantile, matching the significance
  # convention used by av_calc_enrichment.

  score_col <- get_sc(obj)
  dat <- obj$data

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

  n_na_variant <- sum(is.na(dat[["variant_id"]]))
  if (n_na_variant > 0L) {
    rlang::warn(sprintf(
      "av_summarize: %d of %d rows have NA variant_id; excluded from n_variants count and contribute NA-arm scores to other metrics.",
      n_na_variant, nrow(dat)
    ))
  }

  # These must NOT be affected by balance_by.
  bypass <- dat |>
    dplyr::group_by(!!rlang::sym(group_by)) |>
    dplyr::summarize(
      max_abs_score  = max(abs(.data[[score_col]]), na.rm = TRUE),
      n_tracks       = dplyr::n(),
      n_variants     = dplyr::n_distinct(.data[["variant_id"]], na.rm = TRUE),
      n_tissues      = if (has_biosample) {
        dplyr::n_distinct(.data[["biosample_name"]], na.rm = TRUE)
      } else {
        NA_integer_
      },
      n_sig_tracks   = sum(abs(.data[["quantile_score"]]) >= q_threshold, na.rm = TRUE),
      .groups = "drop"
    )

  if (has_raw) {
    dir_tbl <- dat |>
      dplyr::group_by(!!rlang::sym(group_by)) |>
      dplyr::summarize(
        n_pos = sum(.data[["raw_score"]] > 0, na.rm = TRUE),
        n_neg = sum(.data[["raw_score"]] < 0, na.rm = TRUE),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        direction_sign = dplyr::case_when(
          n_pos == n_neg ~ NA_integer_,
          n_pos >  n_neg ~ 1L,
          TRUE           ~ -1L
        ),
        direction_consistency = dplyr::if_else(
          (n_pos + n_neg) == 0L,
          NA_real_,
          pmax(n_pos, n_neg) / (n_pos + n_neg)
        )
      ) |>
      dplyr::select(-dplyr::any_of(c("n_pos", "n_neg")))

    bypass <- dplyr::left_join(bypass, dir_tbl, by = group_by)
  } else {
    bypass$direction_sign        <- NA_integer_
    bypass$direction_consistency <- NA_real_
  }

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

  if (!is.null(balance_by)) {
    inner <- dat |>
      dplyr::group_by(!!rlang::sym(group_by), !!rlang::sym(balance_by)) |>
      dplyr::summarize(
        inner_mean   = mean(.data[[score_col]], na.rm = TRUE),
        inner_median = stats::median(.data[[score_col]], na.rm = TRUE),
        .groups = "drop"
      )

    balanced <- inner |>
      dplyr::group_by(!!rlang::sym(group_by)) |>
      dplyr::summarize(
        mean_score   = mean(.data[["inner_mean"]], na.rm = TRUE),
        median_score = stats::median(.data[["inner_median"]], na.rm = TRUE),
        .groups = "drop"
      )
  } else {
    balanced <- dat |>
      dplyr::group_by(!!rlang::sym(group_by)) |>
      dplyr::summarize(
        mean_score   = mean(.data[[score_col]], na.rm = TRUE),
        median_score = stats::median(.data[[score_col]], na.rm = TRUE),
        .groups = "drop"
      )
  }

  result <- dplyr::left_join(bypass, balanced, by = group_by)

  if (is.null(obj$stats$summary)) {
    obj$stats$summary <- list()
  }
  obj$stats$summary[[group_by]] <- result

  obj
}


#' Summarize Regulatory Impact per Variant
#'
#' Convenience wrapper that calls \code{\link{av_summarize}} with
#' biologically meaningful defaults for variant-level prioritization:
#' groups by \code{variant_id}, balances across \code{modality}, and
#' identifies the leading modality.
#'
#' @details
#' Balancing is over \code{output_type} only, not over \code{biosample_name}.
#' A variant whose tracks come predominantly from a single tissue may still
#' have its \code{mean_score} pulled by that tissue. Use the \code{n_tissues}
#' column as a diagnostic for tissue-balance.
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
               balance_by  = "output_type",
               lead_by     = "output_type",
               q_threshold = q_threshold)
}
