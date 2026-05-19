#' Calculate Fisher Enrichment Statistics
#'
#' Performs Fisher's Exact Test on per-group hit rates against the rest of the
#' dataset. A "hit" is a variant whose absolute active score meets or exceeds
#' \code{threshold}. Uses the active score column set via
#' \code{av_set_active_score()}. Results are stored at
#' \code{obj$stats$comparisons[["enrichment"]]}.
#'
#' Distribution-shift analysis (Wilcoxon rank-sum one-vs-rest) lives in
#' \code{\link{av_calc_shift}}. Use \code{\link{av_table_enrichment_summary}}
#' to join Fisher and shift results into one table.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param group_by The column to group by (default \code{"output_type"}).
#' @param threshold The score threshold for Fisher's test (default 0.5).
#'   Applied to absolute scores.
#' @param return_only Logical. If \code{TRUE}, returns the \code{fisher_tidy}
#'   tibble directly without mutating \code{obj$stats}. Use this when an
#'   integration function needs enrichment results as input without polluting
#'   the caller's stored stats (default \code{FALSE}).
#'
#' @return If \code{return_only = FALSE} (default), the updated
#'   \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$comparisons[["enrichment"]]} as a list containing:
#'   \describe{
#'     \item{method}{Character. \code{"Fisher Exact (BH)"}.}
#'     \item{global_p}{\code{NA_real_} (not applicable for per-group Fisher tests).}
#'     \item{fisher_tidy}{A tibble with columns \code{group}, \code{n_obs},
#'       \code{n_hits}, \code{or}, \code{log2OR}, \code{p_raw}, \code{p_adj},
#'       \code{neg_log10_fdr}.}
#'     \item{params}{List with \code{threshold}, \code{group_by}, \code{score_col}.}
#'   }
#'   If \code{return_only = TRUE}, returns the \code{fisher_tidy} tibble alone.
#'
#' @importFrom dplyr select filter mutate group_by summarise n arrange desc bind_rows
#' @importFrom stats fisher.test p.adjust
#' @importFrom tibble tibble
#' @importFrom rlang sym warn
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
#' obj$stats$comparisons[["enrichment"]]$fisher_tidy
av_calc_enrichment <- function(obj, group_by = "output_type", threshold = 0.5,
                               return_only = FALSE) {
  validate_AlphaVarSet(obj)

  score_col <- get_sc(obj)

  if (!group_by %in% names(obj$data)) {
    stop(paste("Grouping column", group_by, "not found in data."))
  }
  if (!score_col %in% names(obj$data)) {
    stop(paste("Active score column", score_col, "not found in data.",
               "Available columns:", paste(utils::head(names(obj$data), 5), collapse = ", ")))
  }

  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()

  if (nrow(obj$data) == 0) {
    rlang::warn("Cannot calculate enrichment on empty data. Returning empty stats.")
    empty <- .empty_fisher_tidy()
    if (return_only) return(empty)
    obj$stats$comparisons[["enrichment"]] <- list(
      method = "Fisher Exact (BH)",
      global_p = NA_real_,
      fisher_tidy = empty,
      params = list(threshold = threshold, group_by = group_by, score_col = score_col)
    )
    return(obj)
  }

  df_proc <- .prepare_group_score_df(obj, group_by, score_col) |>
    dplyr::mutate(is_hit = val >= threshold)

  n_total <- nrow(df_proc)
  n_hits_global <- sum(df_proc$is_hit)

  group_summary <- df_proc |>
    dplyr::group_by(group) |>
    dplyr::summarise(n_obs = dplyr::n(), n_hits = sum(is_hit), .groups = "drop")

  fisher_rows <- lapply(seq_len(nrow(group_summary)), function(i) {
    row <- group_summary[i, ]
    a <- row$n_hits
    b <- row$n_obs - row$n_hits
    cc <- n_hits_global - row$n_hits
    d <- (n_total - n_hits_global) - b

    ft <- tryCatch(
      stats::fisher.test(matrix(c(a, cc, b, d), nrow = 2)),
      error = function(e) list(estimate = NA_real_, p.value = NA_real_)
    )

    eps <- if (any(c(a, b, cc, d) == 0L)) 0.5 else 0  # Haldane offset only on zero cell to avoid log2(0/x)
    tibble::tibble(
      group = row$group,
      n_obs = row$n_obs,
      n_hits = row$n_hits,
      or = unname(ft$estimate),
      p_raw = ft$p.value,
      log2OR = log2(((a + eps) * (d + eps)) / ((b + eps) * (cc + eps)))
    )
  })

  enrichment <- dplyr::bind_rows(fisher_rows) |>
    dplyr::mutate(
      p_adj = stats::p.adjust(p_raw, method = "BH"),
      neg_log10_fdr = -log10(p_adj)
    ) |>
    dplyr::select(group, n_obs, n_hits, or, log2OR, p_raw, p_adj, neg_log10_fdr) |>
    dplyr::arrange(p_adj, dplyr::desc(abs(log2OR)))

  if (return_only) return(enrichment)

  obj$stats$comparisons[["enrichment"]] <- list(
    method = "Fisher Exact (BH)",
    global_p = NA_real_,
    fisher_tidy = enrichment,
    params = list(threshold = threshold, group_by = group_by, score_col = score_col)
  )

  obj
}


#' Calculate Distribution Shift (One-vs-Rest Wilcoxon)
#'
#' Tests each group's score distribution against the rest of the dataset using
#' the Wilcoxon rank-sum test. Optionally precedes the per-group tests with a
#' Kruskal-Wallis omnibus test across all groups. Uses the active score column
#' set via \code{av_set_active_score()}. Results are stored at
#' \code{obj$stats$comparisons[["shift"]]}.
#'
#' Counts-based overrepresentation lives in \code{\link{av_calc_enrichment}}.
#' Pairwise group comparisons live in \code{\link{av_compare_groups}}.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param group_by The column to group by (default \code{"output_type"}).
#' @param abs_score Logical. If \code{TRUE} (default), uses absolute scores;
#'   set to \code{FALSE} to use raw (directional) scores.
#' @param omnibus Logical. If \code{TRUE} (default) and at least 3 groups are
#'   present, runs a Kruskal-Wallis omnibus test across groups and stores its
#'   p-value in \code{global_p}. A non-significant KW emits a warning but does
#'   not block the per-group tests.
#' @param min_n Integer. Minimum sample size required on both sides (group and
#'   rest) for a per-group test (default \code{5L}). Wilcoxon power degrades
#'   sharply below this.
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$comparisons[["shift"]]} as a list containing:
#'   \describe{
#'     \item{method}{Character. Indicates whether KW omnibus was run.}
#'     \item{global_p}{Numeric. KW omnibus p-value, or \code{NA_real_}.}
#'     \item{results_tidy}{A tibble with columns \code{group}, \code{n_group},
#'       \code{n_rest}, \code{median_diff}, \code{p_val}, \code{p_adj},
#'       \code{effect_size}, \code{effect_type}, \code{significance_stars}.}
#'     \item{params}{List with \code{group_by}, \code{abs_score},
#'       \code{omnibus}, \code{min_n}, \code{score_col}.}
#'   }
#'
#' @importFrom dplyr arrange desc bind_rows mutate
#' @importFrom stats kruskal.test median p.adjust
#' @importFrom tibble tibble
#' @importFrom rlang warn
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_shift(obj, group_by = "output_type")
#' obj$stats$comparisons[["shift"]]$results_tidy
av_calc_shift <- function(obj, group_by = "output_type", abs_score = TRUE,
                          omnibus = TRUE, min_n = 5L) {
  validate_AlphaVarSet(obj)

  score_col <- get_sc(obj)

  if (!group_by %in% names(obj$data)) {
    stop(paste("Grouping column", group_by, "not found in data."))
  }
  if (!score_col %in% names(obj$data)) {
    stop(paste("Active score column", score_col, "not found in data."))
  }

  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()

  if (nrow(obj$data) == 0) {
    rlang::warn("Cannot calculate shift on empty data. Returning empty stats.")
    obj$stats$comparisons[["shift"]] <- list(
      method = "Wilcoxon One-vs-Rest (BH)",
      global_p = NA_real_,
      results_tidy = .empty_shift_tidy(),
      params = list(group_by = group_by, abs_score = abs_score,
                    omnibus = omnibus, min_n = min_n, score_col = score_col)
    )
    return(obj)
  }

  df_proc <- .prepare_group_score_df(obj, group_by, score_col)
  w_vals <- if (abs_score) df_proc$val else df_proc$.score_val
  grps <- df_proc$group
  u_grps <- unique(grps)

  global_p <- NA_real_
  method <- "Wilcoxon One-vs-Rest (BH)"
  if (omnibus && length(u_grps) >= 3L) {
    kw <- tryCatch(
      stats::kruskal.test(w_vals, factor(grps)),
      error = function(e) list(p.value = NA_real_)
    )
    global_p <- kw$p.value
    method <- "Kruskal-Wallis Omnibus + Wilcoxon One-vs-Rest (BH)"
    if (!is.na(global_p) && global_p >= 0.05) {
      rlang::warn(sprintf(
        "Kruskal-Wallis omnibus is not significant (p = %.3g). Per-group Wilcoxon results follow but should be interpreted with caution.",
        global_p
      ))
    }
  }

  wilcox_list <- lapply(u_grps, function(g) {
    is_g <- grps == g
    x <- w_vals[is_g]
    y <- w_vals[!is_g]
    if (length(x) < min_n || length(y) < min_n) return(NULL)

    wt <- .safe_wilcox(x, y)
    tibble::tibble(
      group = g,
      n_group = length(x),
      n_rest = length(y),
      median_diff = stats::median(x, na.rm = TRUE) - stats::median(y, na.rm = TRUE),
      p_val = wt$p.value,
      effect_size = .calc_rank_biserial(wt$statistic, length(x), length(y)),
      effect_type = "rank_biserial_r"
    )
  })

  shift_res <- dplyr::bind_rows(wilcox_list)

  results_tidy <- if (nrow(shift_res) > 0) {
    shift_res |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_val, method = "BH"),
        significance_stars = .p_to_stars(p_adj)
      ) |>
      dplyr::arrange(dplyr::desc(median_diff))
  } else {
    .empty_shift_tidy()
  }

  obj$stats$comparisons[["shift"]] <- list(
    method = method,
    global_p = global_p,
    results_tidy = results_tidy,
    params = list(group_by = group_by, abs_score = abs_score,
                  omnibus = omnibus, min_n = min_n, score_col = score_col)
  )

  obj
}


#' Join Fisher Enrichment and Distribution Shift Results
#'
#' Combines \code{fisher_tidy} (from \code{\link{av_calc_enrichment}}) and
#' \code{results_tidy} (from \code{\link{av_calc_shift}}) into a single
#' per-group summary table for reports and downstream display.
#'
#' Requires both slots to be populated with matching \code{group_by}. Throws
#' a clear error if either is missing or if \code{group_by} differs between
#' them.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#'
#' @return A tibble with one row per group and columns \code{group},
#'   \code{n_obs}, \code{n_hits}, \code{or}, \code{log2OR},
#'   \code{fisher_p_adj}, \code{fisher_neg_log10_fdr}, \code{n_group},
#'   \code{n_rest}, \code{median_diff}, \code{wilcox_effect_size},
#'   \code{wilcox_p_adj}, \code{significance_stars}. Rows are sorted by
#'   ascending \code{fisher_p_adj}, then by descending \code{abs(log2OR)}.
#'
#' @importFrom dplyr full_join select arrange desc rename
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' obj <- av_calc_shift(obj)
#' av_table_enrichment_summary(obj)
av_table_enrichment_summary <- function(obj) {
  validate_AlphaVarSet(obj)

  enr <- obj$stats$comparisons[["enrichment"]]
  shf <- obj$stats$comparisons[["shift"]]
  if (is.null(enr)) {
    stop("Enrichment slot missing. Run av_calc_enrichment() first.")
  }
  if (is.null(shf)) {
    stop("Shift slot missing. Run av_calc_shift() first.")
  }
  if (!identical(enr$params$group_by, shf$params$group_by)) {
    stop(sprintf(
      "Mismatched group_by: enrichment uses '%s', shift uses '%s'. Recompute both with the same grouping column.",
      enr$params$group_by, shf$params$group_by
    ))
  }

  fisher_renamed <- enr$fisher_tidy |>
    dplyr::rename(fisher_p_adj = p_adj, fisher_neg_log10_fdr = neg_log10_fdr) |>
    dplyr::select(group, n_obs, n_hits, or, log2OR, fisher_p_adj, fisher_neg_log10_fdr)

  shift_renamed <- shf$results_tidy |>
    dplyr::rename(wilcox_effect_size = effect_size, wilcox_p_adj = p_adj) |>
    dplyr::select(group, n_group, n_rest, median_diff, wilcox_effect_size,
                  wilcox_p_adj, significance_stars)

  dplyr::full_join(fisher_renamed, shift_renamed, by = "group") |>
    dplyr::arrange(fisher_p_adj, dplyr::desc(abs(log2OR)))
}


#' @keywords internal
#' @noRd
.prepare_group_score_df <- function(obj, group_by, score_col) {
  grp_sym <- rlang::sym(group_by)
  df_raw <- obj$data |>
    dplyr::mutate(.score_val = .data[[score_col]]) |>
    dplyr::select(group = !!grp_sym, .score_val)
  n_before <- nrow(df_raw)
  df_proc <- df_raw |>
    dplyr::filter(!is.na(group), !is.na(.score_val)) |>
    dplyr::mutate(val = abs(.score_val))
  n_dropped <- n_before - nrow(df_proc)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "Dropped %d of %d rows with NA in '%s' or '%s'.",
      n_dropped, n_before, group_by, score_col
    ))
  }
  df_proc
}


#' @keywords internal
#' @noRd
.empty_fisher_tidy <- function() {
  tibble::tibble(
    group = character(), n_obs = integer(), n_hits = integer(),
    or = numeric(), log2OR = numeric(),
    p_raw = numeric(), p_adj = numeric(), neg_log10_fdr = numeric()
  )
}


#' @keywords internal
#' @noRd
.empty_shift_tidy <- function() {
  tibble::tibble(
    group = character(),
    n_group = integer(), n_rest = integer(),
    median_diff = numeric(), p_val = numeric(), p_adj = numeric(),
    effect_size = numeric(), effect_type = character(),
    significance_stars = character()
  )
}
