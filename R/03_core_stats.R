#' Calculate Fisher Enrichment Statistics
#'
#' Performs Fisher's Exact Test on per-group hit rates against the rest of the
#' dataset. A "hit" is a variant whose absolute active score meets or exceeds
#' \code{threshold}. Uses the active score column set via
#' \code{av_set_active_score()}. Results are stored at
#' \code{obj$stats$comparisons[["enrichment"]]}.
#'
#' Distribution-based group comparisons (Wilcoxon, Kruskal-Wallis) live in
#' \code{\link{av_compare_groups}}.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param group_by The column to group by (default \code{"output_type"}).
#' @param threshold Score threshold for a hit (\code{abs(score) >= threshold}).
#'   If omitted, a score-aware default applies: \code{0.95} for
#'   \code{quantile_score} (top-5 percent rarity, the package-wide convention), or
#'   \code{0.5} with a warning for \code{raw_score} and other unbounded scores,
#'   where no fixed default is defensible. An explicit value is always honored.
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
#' @importFrom rlang sym warn inform
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_scores.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
#' obj$stats$comparisons[["enrichment"]]$fisher_tidy
av_calc_enrichment <- function(obj, group_by = "output_type", threshold, return_only = FALSE) {
  validate_AlphaVarSet(obj)

  score_col <- get_sc(obj)

  if (!group_by %in% names(obj$data)) {
    stop(paste("Grouping column", group_by, "not found in data."))
  }
  if (!score_col %in% names(obj$data)) {
    stop(paste("Active score column", score_col, "not found in data.",
               "Available columns:", paste(utils::head(names(obj$data), 5), collapse = ", ")))
  }

  if (missing(threshold)) threshold <- .enrich_default_threshold(score_col)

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


#' @keywords internal
#' @noRd
.enrich_default_threshold <- function(score_col) {
  if (identical(score_col, "quantile_score")) {
    rlang::inform(
      sprintf("av_calc_enrichment: using default hit threshold %.2f (top-5%% quantile_score rarity).",
              .AV_Q_DEFAULT),
      .frequency = "once", .frequency_id = "av_enrich_q_default"
    )
    return(.AV_Q_DEFAULT)
  }
  # raw_score (and any non-quantile active score) is unbounded and modality-dependent:
  # no fixed default is defensible, so fall back to 0.5 and tell the caller to set one.
  rlang::warn(
    paste0("av_calc_enrichment: no defensible default hit threshold for '", score_col,
           "' (unbounded raw score). Using 0.5; set 'threshold' explicitly and justify it."),
    .frequency = "once", .frequency_id = "av_enrich_raw_default"
  )
  0.5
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

