#' Calculate Enrichment Statistics
#'
#' Performs Fisher's Exact Test and Wilcoxon Rank Sum Test on the variants.
#' Uses the active score column (quantile or raw) set via
#' \code{av_set_active_score()}. Results are stored in the unified comparison
#' architecture at \code{obj$stats$comparisons[["enrichment"]]}.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param group_by The column to group by (default \code{"output_type"}).
#' @param threshold The score threshold for Fisher's test (default 0.5).
#'   Applied to absolute scores regardless of \code{abs_score}.
#' @param abs_score Logical. If \code{TRUE} (default), uses absolute scores
#'   for the Wilcoxon test. Set to \code{FALSE} to use raw (directional) scores.
#' @param run_wilcoxon Logical, whether to run the Wilcoxon test (default
#'   \code{TRUE}). Set to \code{FALSE} for speed when only Fisher results are
#'   needed (e.g., in the Shiny app).
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$comparisons[["enrichment"]]} as a list containing:
#'   \describe{
#'     \item{method}{Character. \code{"Fisher Exact + Wilcoxon Rank Sum"}.}
#'     \item{global_p}{\code{NA_real_} (not applicable for enrichment analysis).}
#'     \item{results_tidy}{A tibble with the Wilcoxon results in the canonical
#'       comparison schema (columns: \code{group}, \code{median_diff}, \code{p_val},
#'       \code{p_adj}, \code{effect_size}, \code{effect_type},
#'       \code{significance_stars}). \code{NULL} if
#'       \code{run_wilcoxon = FALSE}.}
#'     \item{fisher_tidy}{A tibble with the Fisher results (columns:
#'       \code{group}, \code{n_obs}, \code{n_hits}, \code{or}, \code{log2OR},
#'       \code{p_adj}, \code{neg_log10_fdr}).}
#'     \item{params}{List. The parameters used: \code{threshold},
#'       \code{group_by}, \code{abs_score}, \code{score_col}.}
#'   }
#'
#' @importFrom dplyr select filter mutate group_by summarise n ungroup arrange desc bind_rows
#' @importFrom stats fisher.test p.adjust median
#' @importFrom tibble tibble
#' @importFrom rlang sym warn
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
#' obj$stats$comparisons[["enrichment"]]$fisher_tidy
av_calc_enrichment <- function(obj, group_by = "output_type", threshold = 0.5, abs_score = TRUE, run_wilcoxon = TRUE) {
  validate_AlphaVarSet(obj)

  score_col <- get_sc(obj)

  # --- Input validation ---
  if (!group_by %in% names(obj$data)) {
    stop(paste("Grouping column", group_by, "not found in data."))
  }
  if (!score_col %in% names(obj$data)) {
    stop(paste("Active score column", score_col, "not found in data.",
               "Available columns:", paste(utils::head(names(obj$data), 5), collapse = ", ")))
  }

  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()

  # --- Handle empty data ---
  if (nrow(obj$data) == 0) {
    rlang::warn("Cannot calculate enrichment on empty data. Returning empty stats.")
    obj$stats$comparisons[["enrichment"]] <- list(
      method = "Fisher Exact + Wilcoxon Rank Sum",
      global_p = NA_real_,
      results_tidy = NULL,
      fisher_tidy = tibble::tibble(
        group = character(), n_obs = integer(), n_hits = integer(),
        or = numeric(), log2OR = numeric(), p_adj = numeric(), neg_log10_fdr = numeric()
      ),
      params = list(threshold = threshold, group_by = group_by,
                    abs_score = abs_score, score_col = score_col)
    )
    return(obj)
  }

  # --- Prepare data ---
  grp_sym <- rlang::sym(group_by)

  df_raw <- obj$data |>
    dplyr::mutate(.score_val = .data[[score_col]]) |>
    dplyr::select(group = !!grp_sym, .score_val)
  n_before <- nrow(df_raw)
  df_proc <- df_raw |>
    dplyr::filter(!is.na(group), !is.na(.score_val)) |>
    dplyr::mutate(
      val = abs(.score_val),
      is_hit = val >= threshold
    )
  n_dropped <- n_before - nrow(df_proc)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "av_calc_enrichment: dropped %d of %d rows with NA in '%s' or '%s'.",
      n_dropped, n_before, group_by, score_col
    ))
  }

  # --- Fisher's Exact Test (via lapply, replacing rowwise) ---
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
      error = function(e) list(estimate = NA, p.value = NA)
    )

    tibble::tibble(
      group = row$group,
      n_obs = row$n_obs,
      n_hits = row$n_hits,
      or = unname(ft$estimate),
      p_raw = ft$p.value,
      log2OR = log2(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (cc + 0.5)))
    )
  })

  enrichment <- dplyr::bind_rows(fisher_rows) |>
    dplyr::mutate(
      p_adj = stats::p.adjust(p_raw, method = "BH"),
      neg_log10_fdr = -log10(p_adj)
    ) |>
    dplyr::select(group, n_obs, n_hits, or, log2OR, p_adj, neg_log10_fdr) |>
    dplyr::arrange(p_adj, dplyr::desc(abs(log2OR)))

  # --- Wilcoxon Rank Sum Test (one-vs-rest, using shared helpers) ---
  shift <- NULL
  if (run_wilcoxon) {
    # Use abs_score parameter to decide transformation
    w_vals <- if (abs_score) df_proc$val else df_proc$.score_val
    grps <- df_proc$group
    u_grps <- unique(grps)

    wilcox_list <- lapply(u_grps, function(g) {
      is_g <- grps == g
      x <- w_vals[is_g]
      y <- w_vals[!is_g]
      # Robustness check: need at least 5 obs per side
      if (length(x) < 5 || length(y) < 5) return(NULL)

      wt <- .safe_wilcox(x, y)
      r_effect <- .calc_rank_biserial(wt$statistic, length(x), length(y))

      tibble::tibble(
        group = g,
        median_diff = stats::median(x, na.rm = TRUE) - stats::median(y, na.rm = TRUE),
        p_val = wt$p.value,
        effect_size = r_effect,
        effect_type = "rank_biserial_r"
      )
    })

    shift_res <- dplyr::bind_rows(wilcox_list)

    if (nrow(shift_res) > 0) {
      shift <- shift_res |>
        dplyr::mutate(
          p_adj = stats::p.adjust(p_val, method = "BH"),
          significance_stars = .p_to_stars(p_adj)
        ) |>
        dplyr::arrange(dplyr::desc(median_diff))
    } else {
      shift <- tibble::tibble(
        group = character(),
        median_diff = numeric(),
        p_val = numeric(),
        effect_size = numeric(),
        effect_type = character(),
        p_adj = numeric(),
        significance_stars = character()
      )
    }
  }

  # --- Store in unified comparison architecture ---
  obj$stats$comparisons[["enrichment"]] <- list(
    method = "Fisher Exact + Wilcoxon Rank Sum",
    global_p = NA_real_,
    results_tidy = shift,
    fisher_tidy = enrichment,
    params = list(
      threshold = threshold,
      group_by = group_by,
      abs_score = abs_score,
      score_col = score_col
    )
  )

  obj
}
