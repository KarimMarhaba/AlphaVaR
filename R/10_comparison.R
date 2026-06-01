#' Compare Groups: Multi-Group Differential Analysis Engine
#'
#' Performs differential analysis across N groups. For 2 groups, uses the
#' Wilcoxon-Mann-Whitney test. For 3+ groups, uses Kruskal-Wallis for global
#' significance followed by pairwise Wilcoxon post-hoc tests with
#' Benjamini-Hochberg (BH/FDR) correction.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Column name defining the groups to compare (e.g., "tissue").
#'   Supports 2 or more groups.
#' @param compare_by Column name defining the items to compare (e.g., "gene_name").
#'   Must be a categorical column (character or factor).
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param min_n Minimum sample size per group per item (default 5).
#'   Items with fewer observations in any group are excluded with a warning.
#' @param max_items Optional integer. If set and the data contains more than
#'   \code{max_items} unique items, only the top \code{max_items} by within-item
#'   variance are tested. Variance is the natural prefilter for "differential
#'   signal between groups" because low-spread items cannot drive a significant
#'   group difference regardless of group structure. \code{NULL} (default) tests
#'   all items.
#' @param parallel Logical. If \code{TRUE} and the optional \code{furrr}
#'   package is installed, item-level Wilcoxon tests run via
#'   \code{furrr::future_map()}. The user is responsible for configuring a
#'   backend via \code{future::plan()} (e.g. \code{future::plan(multisession)}).
#'   Falls back to sequential \code{lapply()} when \code{furrr} is unavailable.
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$comparisons[[comparison_name]]} as a list containing:
#'   \describe{
#'     \item{method}{Character. e.g., "Wilcoxon-Mann-Whitney (BH)" or
#'       "Kruskal-Wallis + Pairwise Wilcoxon (BH)".}
#'     \item{global_p}{Numeric. For multi-item comparisons with 3+ groups,
#'       this is the \emph{minimum} p-value across all item-specific
#'       Kruskal-Wallis tests (not a single omnibus test across items).
#'       \code{NA_real_} for 2-group comparisons.}
#'     \item{results_tidy}{A tibble with columns: \code{item}, \code{group_1},
#'       \code{group_2}, \code{n_1}, \code{n_2}, \code{median_1}, \code{median_2},
#'       \code{median_diff}, \code{p_val}, \code{p_adj}, \code{effect_size},
#'       \code{effect_type}, \code{method}, \code{significance_stars}.
#'       \code{n_1} / \code{n_2} are the sample sizes used in each pairwise test.
#'       \code{median_diff} is \code{median_1 - median_2} (renamed from \code{diff}
#'       to avoid masking \code{base::diff()}).
#'       The \code{effect_size} column contains Rank-Biserial Correlation (r)
#'       for each pairwise Wilcoxon comparison (bounded from -1 to 1).
#'       Positive r indicates \code{group_1} is stochastically larger than
#'       \code{group_2} (i.e., group_1 has higher ranks).}
#'     \item{params}{List. The parameters used for this comparison:
#'       \code{group_by}, \code{compare_by}, \code{groups}, \code{abs_score},
#'       \code{min_n}.}
#'     \item{dropped_groups}{A named list (keyed by item) of character vectors
#'       listing groups that were excluded due to \code{n < min_n} while at
#'       least 2 valid groups remained. Always empty for 2-group comparisons
#'       (an item is fully skipped if either group falls below \code{min_n}).}
#'     \item{skipped_items}{Character vector of items removed entirely because
#'       too few groups had \code{n >= min_n} to run any test. Mirrors the
#'       console warning so it can be inspected post-hoc.}
#'   }
#'
#' @details
#' This function implements the multi-group differential analysis engine for
#' comparing variant effects across biological or technical dimensions.
#'
#' \strong{Statistical Strategy:}
#' \itemize{
#'   \item \strong{2 groups:} Wilcoxon-Mann-Whitney (non-parametric, robust to
#'     outliers). No valid omnibus test; \code{global_p} is set to
#'     \code{NA_real_}.
#'   \item \strong{3+ groups:} Kruskal-Wallis for omnibus test, followed by
#'     pairwise Wilcoxon tests as post-hoc comparisons.
#'   \item \strong{Correction:} Benjamini-Hochberg FDR across all pairwise tests.
#'   \item \strong{Effect Sizes:} Rank-Biserial Correlation
#'     (\eqn{r = 1 - 2U / (n_1 \cdot n_2)}) for each pairwise Wilcoxon test.
#'     Positive r indicates group_1 is stochastically larger than group_2.
#'     Per-item Epsilon-squared (\eqn{\varepsilon^2 = H / (N - 1)}) is stored
#'     in \code{results_tidy} for Kruskal-Wallis items.
#'   \item \strong{Scores:} Uses the active score via \code{get_sc(obj)}.
#'     Switch with \code{av_set_active_score(obj, "raw")} before calling.
#' }
#'
#' @examples
#' \dontrun{
#' # 2-group comparison
#' obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene_name")
#'
#' # Multi-group comparison (3+ groups)
#' obj <- av_compare_groups(obj, group_by = "output_type", compare_by = "gene_name")
#' names(obj$stats$comparisons)
#'
#' # Large dataset: prefilter top 50 most variable items and parallelize
#' future::plan(future::multisession, workers = 4)
#' obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene_name",
#'                          max_items = 50, parallel = TRUE)
#' }
#'
#' @importFrom dplyr filter group_by summarise mutate arrange desc select bind_rows pull
#' @importFrom tibble tibble
#' @importFrom stats wilcox.test kruskal.test p.adjust median
#' @importFrom rlang warn .data
#' @export
av_compare_groups <- function(obj, group_by, compare_by, abs_score = TRUE,
                              min_n = 5, max_items = NULL, parallel = FALSE) {
  validate_AlphaVarSet(obj)

  if (!group_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(group_by), "not found in data."))
  }
  if (!compare_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(compare_by), "not found in data."))
  }
  # Prevent fatal loops over continuous scores
  if (is.numeric(obj$data[[compare_by]])) {
    stop(paste(
      sQuote(compare_by),
      "is numeric. Expected a categorical column (character or factor)."
    ))
  }

  if (nrow(obj$data) == 0) {
    rlang::warn("Cannot compare groups on empty data. Returning empty comparison stats.")
    comp_name <- paste0(group_by, "_by_", compare_by)
    if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()
    obj$stats$comparisons[[comp_name]] <- list(
      method = NA_character_,
      global_p = NA_real_,
      results_tidy = .empty_comparison_tidy(),
      params = list(
        group_by = group_by, compare_by = compare_by,
        groups = character(), abs_score = abs_score, min_n = min_n,
        score_col = get_sc(obj)
      ),
      dropped_groups = list(),
      skipped_items = character()
    )
    return(obj)
  }

  groups <- unique(obj$data[[group_by]])
  groups <- groups[!is.na(groups)]
  n_groups <- length(groups)

  if (n_groups < 2) {
    stop(paste(
      "Column", sQuote(group_by), "must contain at least 2 groups for comparison.",
      "Found:", n_groups, "group(s)."
    ))
  }

  groups <- sort(groups)

  score_col <- get_sc(obj)

  n_before <- nrow(obj$data)
  dat <- dplyr::filter(
    obj$data,
    !is.na(.data[[group_by]]),
    !is.na(.data[[compare_by]]),
    !is.na(.data[[score_col]])
  )
  n_dropped <- n_before - nrow(dat)
  if (n_dropped > 0) {
    rlang::warn(paste0(
      "Dropped ", n_dropped, " of ", n_before,
      " rows with NA in '", group_by, "', '", compare_by, "', or '", score_col, "'."
    ))
  }
  dat <- dplyr::mutate(
    dat,
    .score_val = .data[[score_col]],
    val = if (abs_score) abs(.score_val) else .score_val
  )

  # Pre-split data by compare_by for O(N) instead of O(N*M) subsetting
  item_splits <- split(dat, dat[[compare_by]])

  if (!is.null(max_items) && length(item_splits) > max_items) {
    item_variance <- vapply(
      item_splits,
      function(d) stats::var(d$val, na.rm = TRUE),
      numeric(1)
    )
    keep <- names(sort(item_variance, decreasing = TRUE, na.last = TRUE))[seq_len(max_items)]
    rlang::inform(paste0(
      "Prefilter: keeping top ", max_items, " of ", length(item_splits),
      " items by within-item variance."
    ))
    item_splits <- item_splits[keep]
  }

  if (n_groups == 2) {
    result <- .compare_two_groups(item_splits, groups, group_by, min_n, parallel)
  } else {
    result <- .compare_n_groups(item_splits, groups, group_by, min_n, parallel)
  }

  if (length(result$skipped) > 0) {
    rlang::warn(paste(
      length(result$skipped), "items skipped due to insufficient sample size (n <", min_n, "):",
      paste(utils::head(result$skipped, 5), collapse = ", "),
      if (length(result$skipped) > 5) paste("... and", length(result$skipped) - 5, "more")
    ))
  }

  comp_name <- paste0(group_by, "_by_", compare_by)
  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()

  obj$stats$comparisons[[comp_name]] <- list(
    method = result$method,
    global_p = result$global_p,
    results_tidy = result$results_tidy,
    params = list(
      group_by = group_by,
      compare_by = compare_by,
      groups = groups,
      abs_score = abs_score,
      min_n = min_n,
      max_items = max_items,
      score_col = score_col
    ),
    dropped_groups = result$dropped_groups,
    skipped_items = result$skipped
  )

  obj
}


#' Compare Against Reference: Many-to-One Differential Analysis
#'
#' Tests all other groups against a single reference level using pairwise
#' Wilcoxon tests with Benjamini-Hochberg (BH) correction. This is the
#' statistically appropriate approach for targeted biological hypotheses
#' (e.g., "Is each region type enriched compared to intergenic?").
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Column name defining the groups (e.g., "region_type").
#' @param compare_by Column name defining the items (e.g., "gene_name").
#'   Must be a categorical column (character or factor).
#' @param reference_level Character. The reference group label to test against
#'   (e.g., "intergenic"). Must exist in the \code{group_by} column.
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param min_n Minimum sample size per group per item (default 5).
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$comparisons[[comparison_name]]} (named
#'   \code{"<group_by>_vs_<reference_level>_by_<compare_by>"}). Structure
#'   matches \code{av_compare_groups()} output (method, global_p, results_tidy,
#'   params, dropped_groups).
#'
#' @details
#' \strong{Why Many-to-One instead of All-vs-All?}
#' When the biological question targets enrichment relative to a neutral
#' baseline (e.g., intergenic), testing all \eqn{k(k-1)/2} pairs inflates the
#' multiple testing burden unnecessarily. Many-to-One tests only \eqn{k-1}
#' comparisons per item, maximizing statistical power under BH correction.
#'
#' \strong{Effect Size:} Rank-Biserial Correlation (r). Positive r indicates
#' the non-reference group is stochastically larger than the reference.
#'
#' @examples
#' \dontrun{
#' obj <- av_compare_against_reference(
#'   obj, group_by = "region_type", compare_by = "gene_name",
#'   reference_level = "intergenic"
#' )
#' }
#'
#' @importFrom dplyr filter mutate bind_rows arrange desc
#' @importFrom tibble tibble
#' @importFrom stats wilcox.test p.adjust median
#' @importFrom rlang warn .data
#' @export
av_compare_against_reference <- function(obj, group_by, compare_by, reference_level, abs_score = TRUE, min_n = 5) {
  validate_AlphaVarSet(obj)

  if (!group_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(group_by), "not found in data."))
  }
  if (!compare_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(compare_by), "not found in data."))
  }

  if (is.numeric(obj$data[[compare_by]])) {
    stop(paste(
      sQuote(compare_by),
      "is numeric. Expected a categorical column (character or factor)."
    ))
  }

  all_groups <- unique(obj$data[[group_by]])
  all_groups <- all_groups[!is.na(all_groups)]

  if (!reference_level %in% all_groups) {
    stop(paste(
      "Reference level", sQuote(reference_level), "not found in column",
      sQuote(group_by), ". Available levels:",
      paste(sort(all_groups), collapse = ", ")
    ))
  }

  test_groups <- sort(setdiff(all_groups, reference_level))
  if (length(test_groups) < 1) {
    stop("Need at least one non-reference group for comparison.")
  }

  score_col <- get_sc(obj)

  n_before <- nrow(obj$data)
  dat <- dplyr::filter(
    obj$data,
    !is.na(.data[[group_by]]),
    !is.na(.data[[compare_by]]),
    !is.na(.data[[score_col]])
  )
  n_dropped <- n_before - nrow(dat)
  if (n_dropped > 0) {
    rlang::warn(paste0(
      "Dropped ", n_dropped, " of ", n_before,
      " rows with NA in '", group_by, "', '", compare_by, "', or '", score_col, "'."
    ))
  }
  dat <- dplyr::mutate(
    dat,
    .score_val = .data[[score_col]],
    val = if (abs_score) abs(.score_val) else .score_val
  )

  item_splits <- split(dat, dat[[compare_by]])
  skipped <- character()
  dropped <- list()
  all_rows <- list()

  for (item_name in names(item_splits)) {
    item_data <- item_splits[[item_name]]
    ref_vals <- item_data$val[item_data[[group_by]] == reference_level]

    if (length(ref_vals) < min_n) {
      skipped <- c(skipped, item_name)
      next
    }

    item_dropped <- character()
    for (tg in test_groups) {
      test_vals <- item_data$val[item_data[[group_by]] == tg]

      if (length(test_vals) < min_n) {
        item_dropped <- c(item_dropped, tg)
        next
      }

      wt <- .safe_wilcox(test_vals, ref_vals)
      r_effect <- .calc_rank_biserial(wt$statistic, length(test_vals), length(ref_vals))

      all_rows[[length(all_rows) + 1L]] <- tibble::tibble(
        item = item_name,
        group_1 = tg,
        group_2 = reference_level,
        n_1 = length(test_vals),
        n_2 = length(ref_vals),
        median_1 = stats::median(test_vals, na.rm = TRUE),
        median_2 = stats::median(ref_vals, na.rm = TRUE),
        median_diff = stats::median(test_vals, na.rm = TRUE) - stats::median(ref_vals, na.rm = TRUE),
        p_val = wt$p.value,
        effect_size = r_effect,
        effect_type = "rank_biserial_r",
        method = "Wilcoxon vs Reference",
        epsilon_sq = NA_real_,
        kw_p = NA_real_
      )
    }

    if (length(item_dropped) > 0) {
      dropped[[item_name]] <- item_dropped
    }
  }

  tidy <- dplyr::bind_rows(all_rows)

  if (nrow(tidy) > 0) {
    tidy <- tidy |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_val, method = "BH"),
        significance_stars = .p_to_stars(p_adj)
      ) |>
      dplyr::arrange(p_adj, dplyr::desc(abs(median_diff)))
  } else {
    tidy <- .empty_comparison_tidy()
  }

  if (length(skipped) > 0) {
    rlang::warn(paste(
      length(skipped), "items skipped (reference group n <", min_n, "):",
      paste(utils::head(skipped, 5), collapse = ", "),
      if (length(skipped) > 5) paste("... and", length(skipped) - 5, "more")
    ))
  }

  comp_name <- paste0(group_by, "_vs_", reference_level, "_by_", compare_by)
  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()

  obj$stats$comparisons[[comp_name]] <- list(
    method = paste0("Many-to-One Wilcoxon vs ", reference_level, " (BH)"),
    global_p = NA_real_,
    results_tidy = tidy,
    params = list(
      group_by = group_by,
      compare_by = compare_by,
      groups = c(test_groups, reference_level),
      reference_level = reference_level,
      abs_score = abs_score,
      min_n = min_n,
      score_col = score_col
    ),
    dropped_groups = dropped,
    skipped_items = skipped
  )

  obj
}


#' @keywords internal
.compare_two_groups <- function(item_splits, groups, group_by, min_n, parallel = FALSE) {
  group_1 <- groups[1]
  group_2 <- groups[2]

  results <- .maybe_future_map(names(item_splits), function(item_name) {
    item_data <- item_splits[[item_name]]
    vals_1 <- item_data$val[item_data[[group_by]] == group_1]
    vals_2 <- item_data$val[item_data[[group_by]] == group_2]

    if (length(vals_1) < min_n || length(vals_2) < min_n) {
      return(list(row = NULL, skipped = item_name, dropped = character()))
    }

    wt <- .safe_wilcox(vals_1, vals_2)
    r_effect <- .calc_rank_biserial(wt$statistic, length(vals_1), length(vals_2))

    row <- tibble::tibble(
      item = item_name,
      group_1 = group_1,
      group_2 = group_2,
      n_1 = length(vals_1),
      n_2 = length(vals_2),
      median_1 = stats::median(vals_1, na.rm = TRUE),
      median_2 = stats::median(vals_2, na.rm = TRUE),
      median_diff = stats::median(vals_1, na.rm = TRUE) - stats::median(vals_2, na.rm = TRUE),
      p_val = wt$p.value,
      effect_size = r_effect,
      effect_type = "rank_biserial_r",
      method = "Wilcoxon",
      epsilon_sq = NA_real_,
      kw_p = NA_real_
    )

    list(row = row, skipped = NULL, dropped = character())
  }, parallel = parallel)

  tidy <- dplyr::bind_rows(lapply(results, `[[`, "row"))
  skipped <- unlist(lapply(results, `[[`, "skipped"))
  if (is.null(skipped)) skipped <- character()

  if (nrow(tidy) > 0) {
    tidy <- tidy |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_val, method = "BH"),
        significance_stars = .p_to_stars(p_adj)
      ) |>
      dplyr::arrange(p_adj, dplyr::desc(abs(median_diff)))
  } else {
    tidy <- .empty_comparison_tidy()
  }

  list(
    method = "Wilcoxon-Mann-Whitney (BH)",
    global_p = NA_real_,
    results_tidy = tidy,
    skipped = skipped,
    dropped_groups = list()
  )
}


#' @keywords internal
.compare_n_groups <- function(item_splits, groups, group_by, min_n, parallel = FALSE) {

  results <- .maybe_future_map(names(item_splits), function(item_name) {
    item_data <- item_splits[[item_name]]

    group_counts <- table(item_data[[group_by]])
    valid_groups <- names(group_counts[group_counts >= min_n])
    invalid_groups <- setdiff(groups, valid_groups)

    if (length(valid_groups) < 2) {
      return(list(rows = NULL, skipped = item_name,
                  dropped = invalid_groups, kw_p = NULL))
    }

    item_data <- item_data[item_data[[group_by]] %in% valid_groups, ]

    # Kruskal-Wallis omnibus test (2-argument form for stability)
    kt <- tryCatch(
      stats::kruskal.test(x = item_data$val, g = factor(item_data[[group_by]])),
      error = function(e) list(p.value = NA_real_, statistic = NA_real_)
    )

    kw_p <- kt$p.value

    # Epsilon-squared effect size for Kruskal-Wallis: H / (N - 1)
    N_item <- nrow(item_data)
    H_stat <- if (!is.null(kt$statistic) && !is.na(kt$statistic)) {
      unname(kt$statistic)
    } else {
      NA_real_
    }
    eps_sq <- if (!is.na(H_stat) && N_item > 1) H_stat / (N_item - 1) else NA_real_

    group_pairs <- utils::combn(sort(valid_groups), 2, simplify = FALSE)

    pair_rows <- lapply(group_pairs, function(pair) {
      g1 <- pair[1]
      g2 <- pair[2]
      vals_1 <- item_data$val[item_data[[group_by]] == g1]
      vals_2 <- item_data$val[item_data[[group_by]] == g2]

      wt <- .safe_wilcox(vals_1, vals_2)
      r_effect <- .calc_rank_biserial(wt$statistic, length(vals_1), length(vals_2))

      tibble::tibble(
        item = item_name,
        group_1 = g1,
        group_2 = g2,
        n_1 = length(vals_1),
        n_2 = length(vals_2),
        median_1 = stats::median(vals_1, na.rm = TRUE),
        median_2 = stats::median(vals_2, na.rm = TRUE),
        median_diff = stats::median(vals_1, na.rm = TRUE) - stats::median(vals_2, na.rm = TRUE),
        p_val = wt$p.value,
        effect_size = r_effect,
        effect_type = "rank_biserial_r",
        method = "Pairwise Wilcoxon",
        kw_p = kw_p,
        epsilon_sq = eps_sq
      )
    })

    list(
      rows = dplyr::bind_rows(pair_rows),
      skipped = NULL,
      dropped = if (length(invalid_groups) > 0) invalid_groups else character(),
      kw_p = kw_p
    )
  }, parallel = parallel)

  tidy <- dplyr::bind_rows(lapply(results, `[[`, "rows"))
  skipped <- unlist(lapply(results, `[[`, "skipped"))
  if (is.null(skipped)) skipped <- character()

  dropped <- list()
  for (res in results) {
    if (length(res$dropped) > 0) {
      item_name <- if (!is.null(res$rows)) res$rows$item[1] else res$skipped
      if (!is.null(item_name)) {
        dropped[[item_name]] <- res$dropped
      }
    }
  }

  global_p_values <- unlist(lapply(results, `[[`, "kw_p"))

  if (nrow(tidy) > 0) {
    # Global BH correction across ALL pairwise tests
    tidy <- tidy |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_val, method = "BH"),
        significance_stars = .p_to_stars(p_adj)
      ) |>
      dplyr::arrange(p_adj, dplyr::desc(abs(median_diff)))
  } else {
    tidy <- .empty_comparison_tidy()
  }

  global_p <- if (length(global_p_values) > 0) {
    min(global_p_values, na.rm = TRUE)
  } else {
    NA_real_
  }
  if (!is.finite(global_p)) global_p <- NA_real_

  list(
    method = "Kruskal-Wallis + Pairwise Wilcoxon (BH)",
    global_p = global_p,
    results_tidy = tidy,
    skipped = skipped,
    dropped_groups = dropped
  )
}


# Statistical helpers (.safe_wilcox, .calc_rank_biserial, .p_to_stars,
# .empty_comparison_tidy) are centralized in R/utils_stats.R.


#' @keywords internal
.maybe_future_map <- function(x, .f, parallel = FALSE) {
  if (parallel && requireNamespace("furrr", quietly = TRUE)) {
    furrr::future_map(x, .f)
  } else {
    lapply(x, .f)
  }
}


#' Split AlphaVarSet into Subsets by Group
#'
#' Splits an \code{AlphaVarSet} into a named list of valid \code{AlphaVarSet}
#' objects based on the levels of a grouping column.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_col Character. Column name to split by.
#'
#' @return A named list of \code{AlphaVarSet} objects, one per group level.
#'   Each sub-object:
#'   \itemize{
#'     \item Inherits all metadata from the parent.
#'     \item Has its \code{filter_history} updated with the split step.
#'     \item Has its \code{$stats} slot cleared (preventing stale stats).
#'     \item Passes \code{validate_AlphaVarSet()}.
#'   }
#'
#' @examples
#' \dontrun{
#' subsets <- av_as_subsets(obj, "tissue")
#' names(subsets)
#' subsets$Brain
#' }
#'
#' @importFrom rlang .data
#' @importFrom dplyr filter
#' @export
av_as_subsets <- function(obj, group_col) {
  validate_AlphaVarSet(obj)

  if (!group_col %in% names(obj$data)) {
    stop(paste("Column", sQuote(group_col), "not found in data."))
  }

  levels <- unique(obj$data[[group_col]])
  levels <- levels[!is.na(levels)]
  levels <- sort(levels)

  history <- obj$meta$filter_history %||% list()

  result <- stats::setNames(
    lapply(levels, function(lvl) {
      sub_data <- dplyr::filter(obj$data, .data[[group_col]] == lvl)

      new_meta <- obj$meta
      new_step <- list(
        step = length(history) + 1,
        description = paste0("Split by ", group_col, " == ", lvl),
        n_before = nrow(obj$data),
        n_after = nrow(sub_data),
        timestamp = Sys.time()
      )
      new_meta$filter_history <- c(history, list(new_step))

      sub_obj <- new_AlphaVarSet(data = sub_data, meta = new_meta)
      sub_obj$stats <- list()
      validate_AlphaVarSet(sub_obj)
      sub_obj
    }),
    levels
  )

  result
}


#' Recode Groups for Comparison Analysis
#'
#' Creates a new categorical column by recoding (collapsing) levels from an
#' existing column. The mapping is stored in \code{obj$meta$group_definitions}
#' for full reproducibility.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param source_col Character. Name of the source column to recode.
#' @param new_col Character. Name of the new column to create.
#' @param mapping A named list where names are the new group labels and values
#'   are character vectors of original levels to collapse. E.g.,
#'   \code{list(Regulatory = c("Promoter", "Enhancer"), Other = c("Intergenic"))}.
#'
#' @return The updated \code{AlphaVarSet} object with:
#'   \itemize{
#'     \item A new column \code{new_col} in \code{$data}.
#'     \item The mapping stored in \code{$meta$group_definitions[[new_col]]}.
#'   }
#'
#' @details
#' Values in \code{source_col} that are not covered by any entry in
#' \code{mapping} are set to \code{NA} with a warning. This ensures only
#' explicitly defined groups are included in downstream comparisons.
#'
#' @examples
#' \dontrun{
#' obj <- av_recode_groups(
#'   obj,
#'   source_col = "region_type",
#'   new_col = "region_class",
#'   mapping = list(
#'     Regulatory = c("promoter", "5utr"),
#'     Background = c("intergenic", "intron")
#'   )
#' )
#' # Then compare:
#' obj <- av_compare_groups(obj, group_by = "region_class", compare_by = "gene_name")
#' }
#'
#' @importFrom dplyr mutate
#' @importFrom rlang warn
#' @export
av_recode_groups <- function(obj, source_col, new_col, mapping) {
  validate_AlphaVarSet(obj)

  if (!source_col %in% names(obj$data)) {
    stop(paste("Column", sQuote(source_col), "not found in data."))
  }
  if (!is.list(mapping) || is.null(names(mapping))) {
    stop("Argument 'mapping' must be a named list.")
  }
  if (any(names(mapping) == "")) {
    stop("All entries in 'mapping' must be named.")
  }

  lookup <- character()
  for (nm in names(mapping)) {
    vals <- mapping[[nm]]
    if (!is.character(vals)) {
      stop(paste("Values for group", sQuote(nm), "must be a character vector."))
    }
    lookup[vals] <- nm
  }

  source_values <- as.character(obj$data[[source_col]])
  recoded <- lookup[source_values]
  n_unmatched <- sum(is.na(recoded) & !is.na(source_values))

  if (n_unmatched > 0) {
    unmatched_levels <- unique(source_values[is.na(recoded) & !is.na(source_values)])
    rlang::warn(paste0(
      n_unmatched, " values in '", source_col,
      "' not covered by mapping and set to NA: ",
      paste(utils::head(unmatched_levels, 5), collapse = ", "),
      if (length(unmatched_levels) > 5) {
        paste(" ... and", length(unmatched_levels) - 5, "more")
      }
    ))
  }

  obj$data[[new_col]] <- unname(recoded)

  # Store mapping for reproducibility
  if (is.null(obj$meta$group_definitions)) {
    obj$meta$group_definitions <- list()
  }
  obj$meta$group_definitions[[new_col]] <- mapping

  obj
}


#' One-vs-rest worker shared by av_compare_target and av_calc_shift
#'
#' Tests each level in \code{levels} against the pooled rest, applies BH across
#' the kept levels, and optionally runs an omnibus. With \code{balance_by} the
#' arms are collapsed to one balanced value per anchor unit \code{per} (two-step
#' weighted mean over \code{balance_by}), removing track imbalance and
#' pseudo-replication. The test model then depends on whether a \code{per} unit
#' straddles several levels of \code{col}:
#' \itemize{
#'   \item no straddle (e.g. is_HAR/gene_name): independent samples, so
#'     Mann-Whitney per level + Kruskal-Wallis omnibus on the balanced units.
#'   \item straddle (e.g. output_type/biosample_name): the two arms come from
#'     the same unit, so a paired Wilcoxon signed-rank per level + Friedman
#'     omnibus blocked by \code{per}.
#' }
#'
#' @keywords internal
#' @noRd
.run_one_vs_rest <- function(obj, col, levels, abs_score, balance_by, min_n,
                             omnibus, per) {
  score_col <- get_sc(obj)
  v <- if (abs_score) abs(obj$data[[score_col]]) else obj$data[[score_col]]

  base <- tibble::tibble(.level = obj$data[[col]], .val = v)
  if (!is.null(balance_by)) {
    base$.unit <- obj$data[[per]]
    base$.balance <- obj$data[[balance_by]]
  }

  n_before <- nrow(base)
  base <- base[stats::complete.cases(base), , drop = FALSE]
  n_dropped <- n_before - nrow(base)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "Dropped %d of %d rows with NA in '%s', '%s'%s.",
      n_dropped, n_before, col, score_col,
      if (!is.null(balance_by)) paste0(", '", balance_by, "', or '", per, "'") else ""
    ))
  }

  if (is.null(balance_by)) {
    regime <- "unbalanced"
  } else {
    straddle <- nrow(base) > 0L &&
      max(tapply(base$.level, base$.unit, function(x) length(unique(x)))) > 1L
    regime <- if (straddle) "paired" else "balanced_indep"
  }

  rows <- lapply(levels, function(lv) {
    inside <- base$.level == lv
    if (regime == "unbalanced") {
      return(.one_vs_rest_wilcox(base$.val, inside, as.character(lv), min_n))
    }
    agg <- .balanced_unit_means(
      tibble::tibble(.unit = base$.unit, .arm = ifelse(inside, "in", "out"),
                     .balance = base$.balance, .val = base$.val),
      unit_col = c(".unit", ".arm"), balance_col = ".balance", value_col = ".val"
    )
    if (regime == "paired") {
      .one_vs_rest_signed_rank(agg, as.character(lv), min_n, balance_by, per)
    } else {
      .one_vs_rest_wilcox(agg$mean_score, agg$.arm == "in", as.character(lv), min_n)
    }
  })
  names(rows) <- as.character(levels)
  dropped <- names(rows)[vapply(rows, is.null, logical(1))]
  tidy <- dplyr::bind_rows(rows)

  if (nrow(tidy) > 0L) {
    tidy <- tidy |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_val, method = "BH"),
        significance_stars = .p_to_stars(p_adj),
        # The paired helper already carries its full method string.
        method = if (regime == "balanced_indep")
          paste0(method, " (balanced by ", balance_by, ")") else method
      ) |>
      dplyr::select(dplyr::all_of(names(.empty_ovr_tidy()))) |>
      dplyr::arrange(p_adj, dplyr::desc(abs(median_diff)))
  } else {
    tidy <- .empty_ovr_tidy()
  }

  om <- .run_one_vs_rest_omnibus(base, regime, omnibus, balance_by, per)

  if (length(dropped) > 0L) {
    rlang::warn(sprintf(
      "%d level(s) dropped (n < %d in one arm): %s", length(dropped), min_n,
      paste(utils::head(dropped, 5), collapse = ", ")
    ))
  }

  list(method = om$method, global_p = om$global_p, global_effect = om$global_effect,
       global_effect_type = om$global_effect_type, results_tidy = tidy,
       dropped_groups = dropped)
}


#' Omnibus dispatch for the one-vs-rest worker
#'
#' Picks the omnibus that matches the per-level test model: Kruskal-Wallis on
#' track-level (unbalanced) or balanced per-unit values (balanced, no straddle),
#' or Friedman blocked by the anchor unit (balanced, straddle). Effect size is
#' epsilon-squared for KW and Kendall's W for Friedman.
#'
#' @keywords internal
#' @noRd
.run_one_vs_rest_omnibus <- function(base, regime, omnibus, balance_by, per) {
  # A 3+ level omnibus only adds information beyond the per-level tests; with two
  # levels it reduces to the single comparison already computed.
  min_omnibus_levels <- 3L
  omnibus_alpha <- 0.05
  out <- list(method = if (regime == "paired") "Wilcoxon signed-rank One-vs-Rest (BH)"
              else "Wilcoxon One-vs-Rest (BH)",
              global_p = NA_real_, global_effect = NA_real_,
              global_effect_type = NA_character_)
  if (!omnibus || nrow(base) == 0L) return(out)

  if (regime == "paired") {
    vl <- .balanced_unit_means(
      tibble::tibble(.unit = base$.unit, .level = base$.level,
                     .balance = base$.balance, .val = base$.val),
      unit_col = c(".unit", ".level"), balance_col = ".balance", value_col = ".val"
    )
    wide <- tidyr::pivot_wider(vl, id_cols = ".unit", names_from = ".level",
                               values_from = "mean_score")
    m <- as.matrix(wide[, setdiff(names(wide), ".unit"), drop = FALSE])
    n_all <- nrow(m)
    m <- m[stats::complete.cases(m), , drop = FALSE]
    n_blocks <- nrow(m)
    k <- ncol(m)
    if (n_all > n_blocks) {
      rlang::warn(sprintf(
        "Friedman omnibus: dropped %d of %d '%s' units with incomplete level coverage.",
        n_all - n_blocks, n_all, per
      ))
    }
    if (n_blocks >= 2L && k >= min_omnibus_levels) {
      ft <- tryCatch(stats::friedman.test(m),
                     error = function(e) list(p.value = NA_real_, statistic = NA_real_))
      out$global_p <- ft$p.value
      if (!is.null(ft$statistic) && !is.na(ft$statistic)) {
        out$global_effect <- unname(ft$statistic) / (n_blocks * (k - 1))
        out$global_effect_type <- "kendall_w"
      }
      out$method <- "Friedman Omnibus + Wilcoxon signed-rank One-vs-Rest (BH)"
    }
    return(out)
  }

  if (regime == "balanced_indep") {
    unit_vals <- .balanced_unit_means(
      tibble::tibble(.unit = base$.unit, .balance = base$.balance, .val = base$.val),
      unit_col = ".unit", balance_col = ".balance", value_col = ".val"
    )
    unit_vals <- dplyr::left_join(
      unit_vals, dplyr::distinct(tibble::tibble(.unit = base$.unit, .level = base$.level)),
      by = ".unit"
    )
    yv <- unit_vals$mean_score
    gv <- unit_vals$.level
  } else {
    yv <- base$.val
    gv <- base$.level
  }

  if (length(unique(gv)) >= min_omnibus_levels) {
    kt <- tryCatch(stats::kruskal.test(yv, factor(gv)),
                   error = function(e) list(p.value = NA_real_, statistic = NA_real_))
    out$global_p <- kt$p.value
    if (!is.null(kt$statistic) && !is.na(kt$statistic) && length(yv) > 1L) {
      out$global_effect <- unname(kt$statistic) / (length(yv) - 1L)
      out$global_effect_type <- "epsilon_sq"
    }
    out$method <- "Kruskal-Wallis Omnibus + Wilcoxon One-vs-Rest (BH)"
    if (!is.na(out$global_p) && out$global_p >= omnibus_alpha) {
      rlang::warn(sprintf(paste0(
        "Kruskal-Wallis omnibus is not significant (p = %.3g). ",
        "Per-level results follow but should be interpreted with caution."
      ), out$global_p))
    }
  }
  out
}


#' Compare One Level vs Rest (Distributional One-vs-Rest Wilcoxon)
#'
#' Tests whether the score distribution of a single target level differs from
#' the pooled background (everything else) via a two-sided Wilcoxon rank-sum
#' test. Target membership is a logical column (e.g. \code{is_HAR}, the whole
#' column is the target) or a value on a categorical column (e.g.
#' \code{gene_name == "FOXP2"}, that value vs every other). This is the
#' single-level case of \code{\link{av_calc_shift}}, which sweeps every level
#' of a column; both share one engine, so a single \code{av_calc_shift} row
#' equals the matching \code{av_compare_target} call.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param target_col Character. Column that defines the target level.
#' @param target_value Value to treat as the target. Default \code{TRUE}
#'   (logical columns); for categorical columns supply the specific level.
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param balance_by Character or NULL. When set, collapses each arm to one
#'   balanced value per anchor unit \code{per} (two-step weighted mean over
#'   \code{balance_by}) before testing, so an over-represented track dimension
#'   (e.g. \code{output_type}) cannot dominate. Must differ from \code{per} and
#'   \code{target_col}.
#' @param per Character. Anchor (replication) unit for \code{balance_by};
#'   default \code{"variant_id"}. The \code{(per, across)} anchor dimension of
#'   the framework. When a \code{per} unit straddles several levels of
#'   \code{target_col} (a per-track column), the test becomes a paired Wilcoxon
#'   signed-rank blocked by \code{per}. Ignored when \code{balance_by} is NULL.
#' @param min_n Minimum n per arm (default 5). Levels below it are dropped.
#'
#' @return The updated \code{AlphaVarSet} with results at
#'   \code{obj$stats$comparisons[[<key>]]}: \code{<key>} is
#'   \code{paste0(target_col, "_vs_rest")} for logical columns or
#'   \code{paste0(target_col, "=", target_value)} otherwise. The entry is a list
#'   (\code{method}, \code{global_p}, \code{results_tidy}, \code{params},
#'   \code{dropped_groups}); \code{results_tidy} carries \code{group},
#'   \code{n_group}, \code{n_rest}, \code{median_group}, \code{median_rest},
#'   \code{median_diff}, \code{p_val}, \code{p_adj}, \code{effect_size}
#'   (rank-biserial r, or matched rank-biserial r when paired),
#'   \code{significance_stars}. The list also carries \code{global_effect} /
#'   \code{global_effect_type} for the omnibus.
#'
#' @seealso \code{\link{av_calc_shift}} for the all-level sweep.
#' @export
#' @examples
#' \dontrun{
#' obj <- av_annotate_regions(obj, "ROIs.bed", label = "is_ROI")
#' obj <- av_compare_target(obj, target_col = "is_ROI")
#' obj <- av_compare_target(obj, target_col = "gene_name", target_value = "FOXP2")
#' }
av_compare_target <- function(obj, target_col, target_value = TRUE, abs_score = TRUE,
                              balance_by = NULL, per = "variant_id", min_n = 5L) {
  validate_AlphaVarSet(obj)
  if (missing(target_col) || !target_col %in% names(obj$data)) {
    stop("Column '", target_col, "' not found in data.")
  }
  if (!is.null(balance_by)) {
    if (!balance_by %in% names(obj$data)) {
      stop("Column '", balance_by, "' not found in data.")
    }
    if (!per %in% names(obj$data)) {
      stop("per column '", per, "' not found in data.")
    }
    if (balance_by == target_col || per == target_col || per == balance_by) {
      stop("target_col, balance_by and per must be three different columns.")
    }
  }

  col_vec <- obj$data[[target_col]]
  if (is.logical(col_vec)) {
    level <- TRUE
    key <- paste0(target_col, "_vs_rest")
  } else {
    if (!target_value %in% unique(col_vec)) {
      stop("target_value '", target_value, "' not found in column '",
           target_col, "'.")
    }
    level <- target_value
    key <- paste0(target_col, "=", target_value)
  }

  res <- .run_one_vs_rest(obj, target_col, levels = level, abs_score = abs_score,
                          balance_by = balance_by, min_n = min_n, omnibus = FALSE,
                          per = per)
  # Label the logical level by the column, not the literal "TRUE".
  if (is.logical(col_vec)) {
    if (nrow(res$results_tidy) > 0L) res$results_tidy$group <- target_col
    res$dropped_groups[res$dropped_groups == "TRUE"] <- target_col
  }

  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()
  obj$stats$comparisons[[key]] <- list(
    method = res$method,
    global_p = res$global_p,
    global_effect = res$global_effect,
    global_effect_type = res$global_effect_type,
    results_tidy = res$results_tidy,
    params = list(
      target_col = target_col, target_value = target_value, abs_score = abs_score,
      min_n = min_n, balance_by = balance_by, per = per, score_col = get_sc(obj)
    ),
    dropped_groups = res$dropped_groups
  )

  obj
}


#' Score Shift Sweep: Every Level vs Rest (One-vs-Rest Wilcoxon)
#'
#' Sweeps every level of \code{group_by}, testing each level's score
#' distribution against the pooled rest (the all-level generalization of
#' \code{\link{av_compare_target}}). Reports a tidy table ranked by shift, with
#' BH correction across levels and, for >= 3 levels, a Kruskal-Wallis omnibus.
#' One-vs-rest is a marginal screen ("which level stands out vs the baseline?");
#' for a specific pairwise contrast use \code{\link{av_compare_groups}}.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Character. Column whose levels are swept (default
#'   \code{"output_type"}).
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param omnibus Logical. If TRUE (default), adds a Kruskal-Wallis omnibus
#'   across all levels when there are >= 3 of them.
#' @param min_n Minimum n per arm (default 5). Levels below it are dropped.
#' @param balance_by Character or NULL. When set, collapses each arm to one
#'   balanced value per anchor unit \code{per} (two-step weighted mean over
#'   \code{balance_by}) before each level's test. Must differ from \code{per}
#'   and \code{group_by}.
#' @param per Character. Anchor (replication) unit for \code{balance_by};
#'   default \code{"variant_id"}. When a \code{per} unit straddles several
#'   levels of \code{group_by} (a per-track column), the sweep uses paired
#'   Wilcoxon signed-rank tests plus a Friedman omnibus blocked by \code{per};
#'   otherwise Mann-Whitney plus a balanced Kruskal-Wallis omnibus. Ignored when
#'   \code{balance_by} is NULL.
#'
#' @return The updated \code{AlphaVarSet} with results at
#'   \code{obj$stats$comparisons[[paste0(group_by, "_vs_rest")]]}: a list with
#'   \code{method}, \code{global_p} (Kruskal-Wallis or Friedman p, or
#'   \code{NA_real_} when no omnibus), \code{global_effect} /
#'   \code{global_effect_type} (epsilon-squared or Kendall's W),
#'   \code{results_tidy} (one row per kept level, schema as in
#'   \code{\link{av_compare_target}}), \code{params}, \code{dropped_groups}.
#'
#' @seealso \code{\link{av_compare_target}} for a single level.
#' @export
#' @examples
#' \dontrun{
#' obj <- av_calc_shift(obj, group_by = "output_type")
#' obj <- av_calc_shift(obj, group_by = "output_type", balance_by = "biosample_name")
#' obj$stats$comparisons[["output_type_vs_rest"]]$results_tidy
#' }
av_calc_shift <- function(obj, group_by = "output_type", abs_score = TRUE,
                          omnibus = TRUE, min_n = 5L, balance_by = NULL,
                          per = "variant_id") {
  validate_AlphaVarSet(obj)
  if (!group_by %in% names(obj$data)) {
    stop("Column '", group_by, "' not found in data.")
  }
  if (!is.null(balance_by)) {
    if (!balance_by %in% names(obj$data)) {
      stop("Column '", balance_by, "' not found in data.")
    }
    if (!per %in% names(obj$data)) {
      stop("per column '", per, "' not found in data.")
    }
    if (balance_by == group_by || per == group_by || per == balance_by) {
      stop("group_by, balance_by and per must be three different columns.")
    }
  }

  levels <- as.character(sort(unique(obj$data[[group_by]])))
  if (nrow(obj$data) > 0L && length(levels) < 2L) {
    stop("Column '", group_by, "' must contain at least 2 levels for a sweep. Found: ",
         length(levels), ".")
  }

  res <- .run_one_vs_rest(obj, group_by, levels = levels, abs_score = abs_score,
                          balance_by = balance_by, min_n = min_n, omnibus = omnibus,
                          per = per)

  key <- paste0(group_by, "_vs_rest")
  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()
  obj$stats$comparisons[[key]] <- list(
    method = res$method,
    global_p = res$global_p,
    global_effect = res$global_effect,
    global_effect_type = res$global_effect_type,
    results_tidy = res$results_tidy,
    params = list(
      group_by = group_by, abs_score = abs_score, omnibus = omnibus,
      min_n = min_n, balance_by = balance_by, per = per, score_col = get_sc(obj)
    ),
    dropped_groups = res$dropped_groups
  )

  obj
}


#' Get Intersection of Top Elements Across N Groups
#'
#' Identifies the global intersection (items present in the top N of ALL groups)
#' and unique elements per group.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Column name defining the groups (e.g., "tissue").
#'   Supports 2 or more groups.
#' @param compare_by Column name for the items to compare (e.g., "gene_name").
#' @param n Number of top items to consider per group (default 50).
#' @param abs_score Logical. If TRUE (default), rank by absolute score.
#' @param aggregation_method Character. How to aggregate scores per item within
#'   each group before ranking. One of \code{"max"} (default, single highest
#'   impact), \code{"median"} (robust central tendency), or \code{"mean"}
#'   (average impact).
#'
#' @return A named list with:
#'   \describe{
#'     \item{shared}{Character vector. Items in the top N of ALL groups (global intersection).}
#'     \item{unique_per_group}{Named list. Items unique to each group's top N.}
#'     \item{top_per_group}{Named list. Full top N list for each group.}
#'     \item{groups}{Character vector. The group names (sorted).}
#'   }
#'   For backwards compatibility with 2 groups, also includes
#'   \code{unique_A}, \code{unique_B}, \code{top_A}, \code{top_B}.
#'
#' @examples
#' \dontrun{
#' result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene_name", n = 20)
#' result$shared
#' result$unique_per_group
#'
#' # Use median aggregation for robust ranking
#' result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene_name",
#'                               aggregation_method = "median")
#' }
#'
#' @importFrom dplyr filter group_by summarise arrange desc slice_head pull mutate
#' @export
av_get_intersection <- function(obj, group_by, compare_by, n = 50, abs_score = TRUE,
                                aggregation_method = c("max", "median", "mean")) {
  validate_AlphaVarSet(obj)
  aggregation_method <- match.arg(aggregation_method)

  if (!group_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(group_by), "not found in data."))
  }

  if (!compare_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(compare_by), "not found in data."))
  }

  groups <- sort(unique(obj$data[[group_by]]))
  groups <- groups[!is.na(groups)]

  if (length(groups) < 2) {
    stop(paste("Column", sQuote(group_by), "must contain at least 2 groups."))
  }

  score_col <- get_sc(obj)

  agg_fn <- switch(aggregation_method,
    max    = function(x) max(x, na.rm = TRUE),
    median = function(x) stats::median(x, na.rm = TRUE),
    mean   = function(x) mean(x, na.rm = TRUE)
  )

  get_top_items <- function(data, group_val) {
    data |>
      dplyr::filter(.data[[group_by]] == group_val, !is.na(.data[[compare_by]])) |>
      dplyr::mutate(
        .score_val = .data[[score_col]],
        val = if (abs_score) abs(.score_val) else .score_val
      ) |>
      dplyr::group_by(.data[[compare_by]]) |>
      dplyr::summarise(agg_score = agg_fn(val), .groups = "drop") |>
      dplyr::arrange(dplyr::desc(agg_score)) |>
      dplyr::slice_head(n = n) |>
      dplyr::pull(.data[[compare_by]])
  }

  top_per_group <- stats::setNames(
    lapply(groups, function(g) get_top_items(obj$data, g)),
    groups
  )

  shared <- Reduce(intersect, top_per_group)

  unique_per_group <- stats::setNames(
    lapply(groups, function(g) {
      others <- unlist(top_per_group[groups != g])
      setdiff(top_per_group[[g]], others)
    }),
    groups
  )

  result <- list(
    shared = shared,
    unique_per_group = unique_per_group,
    top_per_group = top_per_group,
    groups = groups
  )

  # Backwards compatibility for 2-group case
  if (length(groups) == 2) {
    result$unique_A <- unique_per_group[[groups[1]]]
    result$unique_B <- unique_per_group[[groups[2]]]
    result$top_A <- top_per_group[[groups[1]]]
    result$top_B <- top_per_group[[groups[2]]]
  }

  result
}


#' Tag filtered variants as a named cohort
#'
#' Assigns a cohort label to rows of an \code{AlphaVarSet} object based on a
#' filtered subset. The label is written to a new categorical column
#' (\code{custom_cohort} by default) which can then be used in
#' \code{av_compare_groups()} for differential analysis.
#'
#' In long-format data (one row per variant-modality combination), two scoping
#' modes are available:
#' \itemize{
#'   \item \code{"rows"}: Only the exact rows present in \code{filtered_obj}
#'     are tagged (matched via composite key: \code{variant_id} + \code{modality}
#'     + any shared character/factor columns).
#'   \item \code{"variants"}: All rows whose \code{variant_id} appears in
#'     \code{filtered_obj$data} are tagged — including modalities not present
#'     in the filtered subset.
#' }
#'
#' @param obj An \code{AlphaVarSet}. The full (unfiltered) base dataset.
#' @param filtered_obj An \code{AlphaVarSet}. A filtered subset of \code{obj},
#'   typically produced by \code{av_subset()} or \code{av_get_top()}.
#' @param cohort_name Character. Name for the cohort (e.g., \code{"Brain_ATAC"}).
#'   Will be trimmed of whitespace. Must be non-empty.
#' @param col_name Character. Name of the cohort column. Default
#'   \code{"custom_cohort"}.
#' @param bg_label Character. Label for untagged rows. Default
#'   \code{"Unassigned"}.
#' @param scope Character. One of \code{"rows"} or \code{"variants"}.
#'
#' @return An updated \code{AlphaVarSet} with the cohort column added/updated.
#'   The number of overwritten rows (rows that already had a non-background
#'   label) is stored as \code{attr(result, "cohort_overwrite_count")}.
#'   Only \code{obj$stats$comparisons} is cleared, since the new column only
#'   affects group-comparison results. Score-based stats (pleiotropy, evidence,
#'   summary) survive and remain valid.
#'
#' @examples
#' \dontrun{
#' brain_atac <- obj |> av_subset(modality == "ATAC" & score > 0.8)
#' obj <- av_tag_cohort(obj, brain_atac, "Brain_High_ATAC", scope = "variants")
#' obj <- av_compare_groups(obj, group_by = "custom_cohort", compare_by = "gene_name")
#' }
#'
#' @importFrom dplyr semi_join mutate
#' @export
av_tag_cohort <- function(obj, filtered_obj, cohort_name, col_name = "custom_cohort",
                          bg_label = "Unassigned", scope = c("rows", "variants")) {
  validate_AlphaVarSet(obj)
  validate_AlphaVarSet(filtered_obj)
  scope <- match.arg(scope)

  cohort_name <- trimws(cohort_name)
  if (nchar(cohort_name) == 0) {
    stop("'cohort_name' must not be empty after trimming whitespace.")
  }

  dat <- obj$data

  if (!col_name %in% names(dat)) {
    dat[[col_name]] <- bg_label
  }
  dat[[col_name]] <- as.character(dat[[col_name]])

  overwrite_count <- 0L

  if (scope == "variants") {
    tagged_ids <- unique(filtered_obj$data[["variant_id"]])
    to_tag <- dat[["variant_id"]] %in% tagged_ids
    overwrite_count <- sum(to_tag &
                             !is.na(dat[[col_name]]) &
                             dat[[col_name]] != bg_label &
                             dat[[col_name]] != cohort_name)
    dat[[col_name]][to_tag] <- cohort_name

  } else {
    candidate_keys <- "variant_id"
    if ("output_type" %in% names(dat) && "output_type" %in% names(filtered_obj$data)) {
      candidate_keys <- c(candidate_keys, "output_type")
    }
    extra <- setdiff(
      names(dat)[vapply(dat, function(x) is.character(x) || is.factor(x),
                        logical(1))],
      c(candidate_keys, col_name, "gene_name", "scored_interval")
    )
    extra_shared <- intersect(extra, names(filtered_obj$data))
    join_keys <- unique(c(candidate_keys, extra_shared))

    dat$.row_idx <- seq_len(nrow(dat))
    matched <- dplyr::semi_join(
      dat[, c(".row_idx", join_keys)],
      filtered_obj$data[, intersect(names(filtered_obj$data), join_keys),
                        drop = FALSE],
      by = join_keys
    )
    to_tag_idx <- matched$.row_idx
    dat$.row_idx <- NULL

    overwrite_count <- sum(
      !is.na(dat[[col_name]][to_tag_idx]) &
        dat[[col_name]][to_tag_idx] != bg_label &
        dat[[col_name]][to_tag_idx] != cohort_name
    )
    dat[[col_name]][to_tag_idx] <- cohort_name
  }

  obj$data  <- dat
  obj$stats$comparisons <- NULL
  obj$meta$filter_history <- c(
    obj$meta$filter_history,
    list(list(
      description = paste0("Tagged ", sum(dat[[col_name]] == cohort_name),
                           " rows as '", cohort_name, "' in '", col_name,
                           "' (scope: ", scope, ")"),
      n_before    = nrow(dat),
      n_after     = nrow(dat),
      timestamp   = Sys.time()
    ))
  )

  attr(obj, "cohort_overwrite_count") <- overwrite_count
  obj
}
