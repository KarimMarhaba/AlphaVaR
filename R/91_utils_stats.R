# Internal statistical helpers shared by the enrichment, comparison, and
# specificity engines.


#' Safe Wilcoxon test wrapper
#'
#' Uses the normal approximation (\code{exact = FALSE}) to avoid the
#' "cannot compute exact p-value with ties" warning. Errors return an
#' NA result so callers can keep iterating over items.
#'
#' @param x Numeric vector (first sample).
#' @param y Numeric vector (second sample).
#' @return A list with at least \code{p.value} and \code{statistic}.
#' @keywords internal
#' @noRd
.safe_wilcox <- function(x, y) {
  tryCatch(
    stats::wilcox.test(x, y, exact = FALSE),
    error = function(e) list(p.value = NA_real_, statistic = NA_real_)
  )
}


#' Calculate Rank-Biserial Correlation from Wilcoxon U statistic
#'
#' \eqn{r = 1 - 2U / (n_1 \cdot n_2)}. Positive r indicates the first sample
#' is stochastically larger than the second (i.e., has higher ranks).
#' Bounded from -1 to 1.
#'
#' @param U The Wilcoxon U (W) statistic. May be \code{NULL} or \code{NA}.
#' @param n1 Sample size of first group.
#' @param n2 Sample size of second group.
#' @return Numeric scalar, bounded \code{[-1, 1]}, or \code{NA_real_}.
#' @keywords internal
#' @noRd
.calc_rank_biserial <- function(U, n1, n2) {
  U_val <- if (!is.null(U) && !is.na(U)) unname(U) else NA_real_
  if (!is.na(U_val) && n1 > 0 && n2 > 0) {
    1 - (2 * U_val) / (n1 * n2)
  } else {
    NA_real_
  }
}


#' Matched-pairs rank-biserial correlation (Kerby 2014)
#'
#' Effect size for the paired (repeated-measures) one-vs-rest test:
#' \eqn{r = (W_+ - W_-) / (W_+ + W_-)} from the signed ranks of the within-unit
#' differences. Bounded \code{[-1, 1]}; positive means the "in" arm exceeds the
#' "out" arm. Zero differences are dropped (Wilcoxon convention).
#'
#' @param d Numeric vector of within-unit differences (in - out).
#' @return Numeric scalar in \code{[-1, 1]}, or \code{NA_real_} when every
#'   difference is zero or missing.
#' @keywords internal
#' @noRd
.matched_rank_biserial <- function(d) {
  d <- d[!is.na(d)]
  d <- d[d != 0]
  if (length(d) == 0L) return(NA_real_)
  r_abs <- rank(abs(d))
  w_pos <- sum(r_abs[d > 0])
  w_neg <- sum(r_abs[d < 0])
  (w_pos - w_neg) / (w_pos + w_neg)
}


#' One-vs-rest Wilcoxon for a single element
#'
#' Tests one element (\code{membership == TRUE}) against the pooled rest
#' (\code{membership == FALSE}) on a prepared score vector. Shared engine for
#' the single-element \code{av_compare_target()} and the per-element sweep in
#' \code{av_calc_shift()}: both pass an already abs/raw-transformed,
#' NA-stripped \code{values} vector so the test logic lives in one place.
#'
#' Multiplicity correction (\code{p_adj}, \code{significance_stars}) is left to
#' the caller because the BH family differs: a single comparison versus the
#' full set of swept elements.
#'
#' @param values Numeric vector, already transformed and NA-stripped.
#' @param membership Logical vector, same length as \code{values}. TRUE marks
#'   the element under test, FALSE the pooled rest.
#' @param level_label Character scalar naming the element (the \code{group} cell).
#' @param min_n Minimum n required in each arm; below it the element is dropped.
#' @return A one-row tibble (group, n_group, n_rest, median_group, median_rest,
#'   median_diff, p_val, effect_size, effect_type, method) or \code{NULL} when
#'   either arm has fewer than \code{min_n} observations.
#' @keywords internal
#' @noRd
.one_vs_rest_wilcox <- function(values, membership, level_label, min_n = 5L) {
  inside  <- values[membership]
  outside <- values[!membership]
  n_group <- length(inside)
  n_rest  <- length(outside)
  if (n_group < min_n || n_rest < min_n) return(NULL)

  wt <- .safe_wilcox(inside, outside)
  med_in  <- stats::median(inside,  na.rm = TRUE)
  med_out <- stats::median(outside, na.rm = TRUE)

  tibble::tibble(
    group        = level_label,
    n_group      = n_group,
    n_rest       = n_rest,
    median_group = med_in,
    median_rest  = med_out,
    median_diff  = med_in - med_out,
    p_val        = wt$p.value,
    # group passed first to .safe_wilcox, so positive r means group > rest
    effect_size  = .calc_rank_biserial(wt$statistic, n_group, n_rest),
    effect_type  = "rank_biserial_r",
    method       = "Wilcoxon-Mann-Whitney"
  )
}


#' Paired one-vs-rest Wilcoxon signed-rank for a single element
#'
#' Repeated-measures counterpart to \code{.one_vs_rest_wilcox}: when the same
#' unit (\code{per}) contributes both an "in" and an "out" balanced
#' value (a per-track membership column straddles the unit), the two arms are
#' matched, not independent. Tests the within-unit differences with a paired
#' Wilcoxon signed-rank test over units present in both arms.
#'
#' @param agg Tibble with \code{.unit}, \code{.arm} ("in"/"out") and
#'   \code{mean_score} for one element of the tested variable.
#' @param level_label Character scalar naming the element (the \code{group} cell).
#' @param min_n Minimum number of matched units; below it the element is dropped.
#' @param balance_by,per Names used to build the \code{method} string.
#' @return A one-row tibble in the \code{.empty_ovr_tidy()} layout (minus
#'   p_adj/significance_stars, added by the caller), or \code{NULL} when fewer
#'   than \code{min_n} units appear in both arms.
#' @keywords internal
#' @noRd
.one_vs_rest_signed_rank <- function(agg, level_label, min_n, balance_by, per) {
  agg$.arm <- ifelse(agg$.arm == "in", "arm_in", "arm_out")
  wide <- tidyr::pivot_wider(agg, id_cols = ".unit", names_from = ".arm",
                             values_from = "mean_score")
  # An element whose rows were all removed upstream (NA in balance_by or per)
  # reaches this point with one arm only, so pivot_wider omits that column.
  # Drop the element like any other undersized one instead of indexing NULL.
  if (!all(c("arm_in", "arm_out") %in% names(wide))) return(NULL)
  wide <- wide[!is.na(wide$arm_in) & !is.na(wide$arm_out), , drop = FALSE]
  n_pairs <- nrow(wide)
  if (n_pairs < min_n) return(NULL)

  x <- wide$arm_in
  y <- wide$arm_out
  d <- x - y
  wt <- tryCatch(
    stats::wilcox.test(x, y, paired = TRUE, exact = FALSE),
    error = function(e) list(p.value = NA_real_)
  )
  p_val <- wt$p.value
  if (is.nan(p_val)) p_val <- NA_real_

  tibble::tibble(
    group        = level_label,
    n_group      = n_pairs,
    n_rest       = n_pairs,
    median_group = stats::median(x),
    median_rest  = stats::median(y),
    median_diff  = stats::median(d),
    p_val        = p_val,
    effect_size  = .matched_rank_biserial(d),
    effect_type  = "matched_rank_biserial_r",
    method       = paste0("Wilcoxon signed-rank (paired by ", per,
                          ", balanced by ", balance_by, ")")
  )
}


#' Empty one-vs-rest tidy tibble template
#'
#' Canonical schema for \code{results_tidy} in the one-vs-rest family
#' (\code{av_compare_target}, \code{av_calc_shift}). Distinct from
#' \code{.empty_comparison_tidy()}, which uses the pairwise group_1/group_2
#' framing. Column order here is the canonical order callers reorder to.
#'
#' @return A zero-row tibble with the one-vs-rest schema.
#' @keywords internal
#' @noRd
.empty_ovr_tidy <- function() {
  tibble::tibble(
    group              = character(),
    n_group            = integer(),
    n_rest             = integer(),
    median_group       = numeric(),
    median_rest        = numeric(),
    median_diff        = numeric(),
    p_val              = numeric(),
    p_adj              = numeric(),
    effect_size        = numeric(),
    effect_type        = character(),
    method             = character(),
    significance_stars = character()
  )
}


#' Two-step weighted mean over a balance variable
#'
#' Corrects track imbalance (e.g. CHIP_HISTONE contributing ~30x more tracks
#' than CAGE) by averaging within each \code{balance_col} element first, then
#' across elements, so each element contributes equally regardless of track count.
#' Shared by \code{av_summarize()} (unit = group_by) and the one-vs-rest
#' comparison family (unit = variant_id, optionally split by membership arm).
#'
#' @param df A data frame.
#' @param unit_col Character vector of one or more column names defining the
#'   aggregation unit (the element at which one balanced value is produced).
#' @param balance_col Character. The variable to balance over.
#' @param value_col Character. The score column to aggregate.
#' @return A tibble with the \code{unit_col} columns plus \code{mean_score} and
#'   \code{median_score} (both balanced).
#' @keywords internal
#' @noRd
.balanced_unit_means <- function(df, unit_col, balance_col, value_col) {
  df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(unit_col, balance_col)))) |>
    dplyr::summarize(
      inner_mean   = mean(.data[[value_col]], na.rm = TRUE),
      inner_median = stats::median(.data[[value_col]], na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(unit_col))) |>
    dplyr::summarize(
      mean_score   = mean(.data[["inner_mean"]], na.rm = TRUE),
      median_score = stats::median(.data[["inner_median"]], na.rm = TRUE),
      .groups = "drop"
    )
}


#' Convert p-values to significance stars
#'
#' @param p Numeric vector of p-values.
#' @return Character vector: \code{"***"} (< 0.001), \code{"**"} (< 0.01),
#'   \code{"*"} (< 0.05), \code{"ns"} (>= 0.05), or \code{"NA"}.
#' @keywords internal
#' @noRd
.p_to_stars <- function(p) {
  # Returns the string "NA" (not NA_character_) so downstream table renderers
  # display an explicit marker instead of a blank cell.
  dplyr::case_when(
    is.na(p)  ~ "NA",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}


#' Empty comparison tidy tibble template
#'
#' Canonical schema for all comparison result tables (\code{results_tidy}).
#' Used as fallback when no valid comparisons exist (e.g., all items skipped).
#'
#' Columns \code{epsilon_sq} and \code{kw_p} are included for schema
#' consistency. They are \code{NA} for 2-group comparisons and for
#' enrichment analyses (where Kruskal-Wallis is not applicable).
#'
#' @return A zero-row tibble with the canonical comparison schema.
#' @keywords internal
#' @noRd
.empty_comparison_tidy <- function() {
  tibble::tibble(
    item = character(),
    group_1 = character(),
    group_2 = character(),
    n_1 = integer(),
    n_2 = integer(),
    median_1 = numeric(),
    median_2 = numeric(),
    median_diff = numeric(),
    p_val = numeric(),
    p_adj = numeric(),
    effect_size = numeric(),
    effect_type = character(),
    method = character(),
    significance_stars = character(),
    # Present in all schemas; NA for 2-group and enrichment comparisons
    epsilon_sq = numeric(),
    kw_p = numeric()
  )
}


#' Specificity index Tau (Yanai et al. 2005)
#'
#' \eqn{\tau = \sum_{i=1}^{n} (1 - x_i / \max_j x_j) / (n - 1)}. Bounded
#' \code{[0, 1]}: 0 = uniform signal across all elements (broad / non-specific),
#' 1 = signal concentrated in a single element (element-specific). Requires
#' non-negative inputs, so callers pass per-element magnitudes (e.g. the maximum
#' absolute score per element of a variable such as tissue or modality).
#'
#' @param x Numeric vector of non-negative per-element scores.
#' @return Numeric scalar in \code{[0, 1]}, or \code{NA_real_} when fewer than
#'   two elements are present or the profile is all-zero (specificity undefined).
#' @references Yanai, I. et al. (2005). Genome-wide midrange transcription
#'   profiles reveal expression element relationships in human tissue
#'   specification. \emph{Bioinformatics} 21(5), 650-659.
#' @keywords internal
#' @noRd
.calc_tau <- function(x) {
  x <- x[!is.na(x)]
  n <- length(x)
  if (n < 2L) return(NA_real_)
  mx <- max(x)
  if (mx == 0) return(NA_real_)
  sum(1 - x / mx) / (n - 1)
}
