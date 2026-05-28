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
#' \code{[0, 1]}: 0 = uniform signal across all levels (broad / non-specific),
#' 1 = signal concentrated in a single level (level-specific). Requires
#' non-negative inputs, so callers pass per-level magnitudes (e.g. the maximum
#' absolute score per level of a dimension such as tissue or modality).
#'
#' @param x Numeric vector of non-negative per-level scores.
#' @return Numeric scalar in \code{[0, 1]}, or \code{NA_real_} when fewer than
#'   two levels are present or the profile is all-zero (specificity undefined).
#' @references Yanai, I. et al. (2005). Genome-wide midrange transcription
#'   profiles reveal expression level relationships in human tissue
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
