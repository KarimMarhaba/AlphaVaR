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
#' @param parallel Logical. Request that the item-level tests run via
#'   \code{furrr::future_map()}. The request is honoured only when all four
#'   conditions hold: \code{furrr} is installed, a forking \code{future::plan()}
#'   is active, it has more than one worker, and at least 750 items pass the
#'   \code{min_n} guard and therefore actually run a test. Otherwise the call
#'   falls back to sequential \code{lapply()} and reports the reason once per
#'   session. The conditions are measurements, not caution. The mapped closure
#'   captures the whole per-item split of the data, so a serialising plan
#'   (\code{multisession}, \code{cluster}) resends the full dataset to every
#'   worker and lost at every size tested, aborting above roughly 700 items at
#'   the 500 MiB default of \code{future.globals.maxSize}. With no plan set,
#'   future evaluates sequentially and adds bookkeeping for no benefit. The one
#'   backend that pays is \code{future::plan(future::multicore)}, which shares
#'   the split list copy-on-write; it needs a Unix-alike and is unavailable on
#'   Windows and, by default, inside RStudio. The gate counts testable items
#'   rather than mapped items because items dropped at \code{min_n} cost almost
#'   nothing to map: splitting the example data by \code{track_name} maps 1881
#'   items of which none are testable, and forking those ran 18 times slower
#'   than \code{FALSE}. Even on eight workers the measured gain at the largest
#'   testable set this data reaches is 1.1x to 1.4x, so \code{FALSE} (default)
#'   is the right setting for typical AlphaGenome exports. Results are identical
#'   either way.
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
#' comparing variant effects across biological or technical variables.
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # The two alleles at chr2:60490908, tested modality by modality.
#' obj <- av_compare_groups(obj, group_by = "variant_id", compare_by = "output_type")
#' obj$stats$comparisons[["variant_id_by_output_type"]]$results_tidy
#'
#' # Five biosample types: Kruskal-Wallis per modality plus pairwise post-hoc.
#' obj <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "output_type")
#' res <- obj$stats$comparisons[["biosample_type_by_output_type"]]
#' res$method
#' res$global_p
#' head(res$results_tidy)
#'
#' # max_items prefilters by within-item variance instead of testing all 23 genes.
#' obj <- av_compare_groups(obj, group_by = "variant_id", compare_by = "gene_name",
#'                          max_items = 5)
#' obj$stats$comparisons[["variant_id_by_gene_name"]]$results_tidy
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
#' Tests all other groups against a single reference element using pairwise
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # Cell lines as the baseline: k - 1 tests per modality instead of all pairs.
#' obj <- av_compare_against_reference(
#'   obj,
#'   group_by = "biosample_type",
#'   compare_by = "output_type",
#'   reference_level = "cell_line"
#' )
#' res <- obj$stats$comparisons[["biosample_type_vs_cell_line_by_output_type"]]
#' res$method
#' head(res$results_tidy)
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
      "Reference element", sQuote(reference_level), "not found in column",
      sQuote(group_by), ". Available elements:",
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
  }, parallel = parallel, n_testable = sum(vapply(item_splits, function(it) {
    g <- it[[group_by]]
    sum(g == group_1) >= min_n && sum(g == group_2) >= min_n
  }, logical(1))))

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
  }, parallel = parallel, n_testable = sum(vapply(item_splits, function(it) {
    sum(tabulate(match(it[[group_by]], groups), length(groups)) >= min_n) >= 2L
  }, logical(1))))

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


#' Map over items, using furrr only where parallelism was measured to pay off
#'
#' The mapped closure captures the whole \code{item_splits} list, so every
#' backend that serialises pays for the full dataset once per worker. On the
#' 71,420-row AlphaGenome export all of them are a net loss: with no plan set,
#' future runs sequentially and adds bookkeeping only, and a multisession or
#' cluster plan ships the split list to every worker, with an outright abort
#' once the globals exceed the 500 MiB default of
#' \code{future.globals.maxSize}. A forking plan shares that list
#' copy-on-write and is the only backend that ever came out ahead.
#'
#' @param n_testable Number of items that will actually run a test. Evaluated
#'   lazily, so callers may pass an expression that costs a pass over the data:
#'   it is forced only once the backend checks have already passed.
#' @noRd
.maybe_future_map <- function(x, .f, parallel = FALSE, n_testable = length(x)) {
  # Forking plus the copy-on-write share of the split list costs 0.4 to 0.6 s
  # per call, so it pays only once enough items survive the min_n guard. The
  # count must be of testable items, not mapped ones: splitting the example
  # data by track_name maps 1881 items of which none are testable, and forking
  # those ran 18x slower than lapply(). On testable items two independent
  # measurement series disagree at 500 (0.97 of the sequential time here, 0.86
  # there) and agree only near 750, which is where the switch sits.
  min_testable <- 750L

  if (!parallel) {
    return(lapply(x, .f))
  }

  reason <- if (!requireNamespace("furrr", quietly = TRUE)) {
    c(furrr = "the optional 'furrr' package is not installed")
  } else if (!inherits(future::plan(), "multicore")) {
    c(backend = "no forking future::plan() is active")
  } else if (future::nbrOfWorkers() <= 1L) {
    c(workers = "the active future::plan() has only one worker")
  } else if (n_testable < min_testable) {
    c(items = sprintf("only %d of %d items pass min_n, fewer than the %d that amortise a fork",
                      n_testable, length(x), min_testable))
  }

  if (!is.null(reason)) {
    rlang::inform(
      paste0("parallel = TRUE ignored: ", reason,
             ". Running sequentially, see ?av_compare_groups."),
      .frequency = "once",
      .frequency_id = paste0("av_parallel_", names(reason))
    )
    return(lapply(x, .f))
  }

  furrr::future_map(x, .f)
}


#' One-vs-rest worker shared by av_compare_target and av_calc_shift
#'
#' Tests each element in \code{elements} against the pooled rest, applies BH across
#' the kept elements, and optionally runs an omnibus. With \code{balance_by} the
#' arms are collapsed to one balanced value per unit \code{per} (two-step
#' weighted mean over \code{balance_by}), removing track imbalance and
#' pseudo-replication. The test model then depends on whether a \code{per} unit
#' straddles several elements of \code{col}:
#' \itemize{
#'   \item no straddle (e.g. is_HAR/gene_name): independent samples, so
#'     Mann-Whitney per element + Kruskal-Wallis omnibus on the balanced units.
#'   \item straddle (e.g. output_type/biosample_name): the two arms come from
#'     the same unit, so a paired Wilcoxon signed-rank per element + Friedman
#'     omnibus blocked by \code{per}.
#' }
#'
#' @keywords internal
#' @noRd
.run_one_vs_rest <- function(obj, col, elements, abs_score, balance_by, min_n,
                             omnibus, per) {
  score_col <- get_sc(obj)
  v <- if (abs_score) abs(obj$data[[score_col]]) else obj$data[[score_col]]

  base <- tibble::tibble(.element = obj$data[[col]], .val = v)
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
      max(tapply(base$.element, base$.unit, function(x) length(unique(x)))) > 1L
    regime <- if (straddle) "paired" else "balanced_indep"
  }

  rows <- lapply(elements, function(lv) {
    inside <- base$.element == lv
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
  names(rows) <- as.character(elements)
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
      "%d element(s) dropped (n < %d in one arm): %s", length(dropped), min_n,
      paste(utils::head(dropped, 5), collapse = ", ")
    ))
  }

  list(method = om$method, global_p = om$global_p, global_effect = om$global_effect,
       global_effect_type = om$global_effect_type, results_tidy = tidy,
       dropped_groups = dropped)
}


#' Omnibus dispatch for the one-vs-rest worker
#'
#' Picks the omnibus that matches the per-element test model: Kruskal-Wallis on
#' track-level (unbalanced) or balanced per-unit values (balanced, no straddle),
#' or Friedman blocked by the unit (balanced, straddle). Effect size is
#' epsilon-squared for KW and Kendall's W for Friedman.
#'
#' @keywords internal
#' @noRd
.run_one_vs_rest_omnibus <- function(base, regime, omnibus, balance_by, per) {
  # A 3+ element omnibus only adds information beyond the per-element tests; with two
  # elements it reduces to the single comparison already computed.
  min_omnibus_levels <- 3L
  omnibus_alpha <- 0.05
  out <- list(method = if (regime == "paired") "Wilcoxon signed-rank One-vs-Rest (BH)"
              else "Wilcoxon One-vs-Rest (BH)",
              global_p = NA_real_, global_effect = NA_real_,
              global_effect_type = NA_character_)
  # This string is what av_plot_comparison prints as the method subtitle, so it
  # has to state that the arms were balanced. Without it a balanced result is
  # indistinguishable from a raw track-level one.
  balance_note <- if (is.null(balance_by)) "" else
    paste0(" [balanced by ", balance_by, " per ", per, "]")
  if (!omnibus || nrow(base) == 0L) {
    out$method <- paste0(out$method, balance_note)
    return(out)
  }

  if (regime == "paired") {
    vl <- .balanced_unit_means(
      tibble::tibble(.unit = base$.unit, .element = base$.element,
                     .balance = base$.balance, .val = base$.val),
      unit_col = c(".unit", ".element"), balance_col = ".balance", value_col = ".val"
    )
    wide <- tidyr::pivot_wider(vl, id_cols = ".unit", names_from = ".element",
                               values_from = "mean_score")
    m <- as.matrix(wide[, setdiff(names(wide), ".unit"), drop = FALSE])
    n_all <- nrow(m)
    m <- m[stats::complete.cases(m), , drop = FALSE]
    n_blocks <- nrow(m)
    k <- ncol(m)
    if (n_all > n_blocks) {
      rlang::warn(sprintf(
        "Friedman omnibus: dropped %d of %d '%s' units with incomplete element coverage.",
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
    out$method <- paste0(out$method, balance_note)
    return(out)
  }

  if (regime == "balanced_indep") {
    unit_vals <- .balanced_unit_means(
      tibble::tibble(.unit = base$.unit, .balance = base$.balance, .val = base$.val),
      unit_col = ".unit", balance_col = ".balance", value_col = ".val"
    )
    unit_vals <- dplyr::left_join(
      unit_vals, dplyr::distinct(tibble::tibble(.unit = base$.unit, .element = base$.element)),
      by = ".unit"
    )
    yv <- unit_vals$mean_score
    gv <- unit_vals$.element
  } else {
    yv <- base$.val
    gv <- base$.element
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
        "Per-element results follow but should be interpreted with caution."
      ), out$global_p))
    }
  }
  out$method <- paste0(out$method, balance_note)
  out
}


#' Compare One Element vs Rest (Distributional One-vs-Rest Wilcoxon)
#'
#' Tests whether the score distribution of a single target element differs from
#' the pooled background (everything else) via a two-sided Wilcoxon rank-sum
#' test. Target membership is a logical column (e.g. \code{is_HAR}, the whole
#' column is the target) or a value on a categorical column (e.g.
#' \code{gene_name == "FOXP2"}, that value vs every other). This is the
#' single-element case of \code{\link{av_calc_shift}}, which sweeps every element
#' of a column; both share one engine, so a single \code{av_calc_shift} row
#' equals the matching \code{av_compare_target} call.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param target_col Character. Column that defines the target element.
#' @param target_value Value to treat as the target. Default \code{TRUE}
#'   (logical columns); for categorical columns supply the specific element.
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param balance_by Character or NULL. When set, collapses each arm to one
#'   balanced value per unit \code{per} (two-step weighted mean over
#'   \code{balance_by}) before testing, so an over-represented track variable
#'   (e.g. \code{output_type}) cannot dominate. Must differ from \code{per} and
#'   \code{target_col}.
#' @param per Character. Unit (replication) unit for \code{balance_by};
#'   default \code{"variant_id"}. The \code{(per, across)} unit variable of
#'   the framework. When a \code{per} unit straddles several elements of
#'   \code{target_col} (a per-track column), the test becomes a paired Wilcoxon
#'   signed-rank blocked by \code{per}. Ignored when \code{balance_by} is NULL.
#' @param min_n Minimum n per arm (default 5). Elements below it are dropped.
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
#' @seealso \code{\link{av_calc_shift}} for the all-element sweep.
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # ATAC tracks against every other modality.
#' obj <- av_compare_target(obj, target_col = "output_type", target_value = "ATAC")
#' obj$stats$comparisons[["output_type=ATAC"]]$results_tidy
#'
#' # Collapsing each arm to one value per biosample matches the arms, so the
#' # track-level Mann-Whitney becomes a paired signed-rank test.
#' obj <- av_compare_target(obj, target_col = "output_type", target_value = "ATAC",
#'                          balance_by = "variant_id", per = "biosample_name")
#' res <- obj$stats$comparisons[["output_type=ATAC"]]
#' res$method
#' res$results_tidy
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
    element <- TRUE
    key <- paste0(target_col, "_vs_rest")
  } else {
    if (!target_value %in% unique(col_vec)) {
      stop("target_value '", target_value, "' not found in column '",
           target_col, "'.")
    }
    element <- target_value
    key <- paste0(target_col, "=", target_value)
  }

  res <- .run_one_vs_rest(obj, target_col, elements = element, abs_score = abs_score,
                          balance_by = balance_by, min_n = min_n, omnibus = FALSE,
                          per = per)
  # Label the logical element by the column, not the literal "TRUE".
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


#' Score Shift Sweep: Every Element vs Rest (One-vs-Rest Wilcoxon)
#'
#' Sweeps every element of \code{group_by}, testing each element's score
#' distribution against the pooled rest (the all-element generalization of
#' \code{\link{av_compare_target}}). Reports a tidy table ranked by shift, with
#' BH correction across elements and, for >= 3 elements, a Kruskal-Wallis omnibus.
#' One-vs-rest is a marginal screen ("which element stands out vs the baseline?");
#' for a specific pairwise contrast use \code{\link{av_compare_groups}}.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Character. Column whose elements are swept (default
#'   \code{"output_type"}).
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param omnibus Logical. If TRUE (default), adds a Kruskal-Wallis omnibus
#'   across all elements when there are >= 3 of them.
#' @param min_n Minimum n per arm (default 5). Elements below it are dropped.
#' @param balance_by Character or NULL. When set, collapses each arm to one
#'   balanced value per unit \code{per} (two-step weighted mean over
#'   \code{balance_by}) before each element's test. Must differ from \code{per}
#'   and \code{group_by}.
#' @param per Character. Unit (replication) unit for \code{balance_by};
#'   default \code{"variant_id"}. When a \code{per} unit straddles several
#'   elements of \code{group_by} (a per-track column), the sweep uses paired
#'   Wilcoxon signed-rank tests plus a Friedman omnibus blocked by \code{per};
#'   otherwise Mann-Whitney plus a balanced Kruskal-Wallis omnibus. Ignored when
#'   \code{balance_by} is NULL.
#'
#' @return The updated \code{AlphaVarSet} with results at
#'   \code{obj$stats$comparisons[[paste0(group_by, "_vs_rest")]]}: a list with
#'   \code{method}, \code{global_p} (Kruskal-Wallis or Friedman p, or
#'   \code{NA_real_} when no omnibus), \code{global_effect} /
#'   \code{global_effect_type} (epsilon-squared or Kendall's W),
#'   \code{results_tidy} (one row per kept element, schema as in
#'   \code{\link{av_compare_target}}), \code{params}, \code{dropped_groups}.
#'
#' @seealso \code{\link{av_compare_target}} for a single element.
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' obj <- av_calc_shift(obj, group_by = "output_type")
#' res <- obj$stats$comparisons[["output_type_vs_rest"]]
#' res$method
#' res$global_p
#' res$results_tidy
#'
#' # Tracks without a biosample label cannot be blocked by biosample.
#' obj_bs <- av_subset(obj, !is.na(biosample_name))
#' obj_bs <- av_calc_shift(obj_bs, group_by = "output_type",
#'                         balance_by = "variant_id", per = "biosample_name")
#' obj_bs$stats$comparisons[["output_type_vs_rest"]]$results_tidy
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

  elements <- as.character(sort(unique(obj$data[[group_by]])))
  if (nrow(obj$data) > 0L && length(elements) < 2L) {
    stop("Column '", group_by, "' must contain at least 2 elements for a sweep. Found: ",
         length(elements), ".")
  }

  res <- .run_one_vs_rest(obj, group_by, elements = elements, abs_score = abs_score,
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
#' @param key Name of the slot in \code{obj$stats$comparisons} the result is
#'   written to (default \code{"enrichment"}). One object holds one Fisher
#'   result per key, so an enrichment over a second column (e.g.
#'   \code{group_by = "biosample_name"}) needs its own key to coexist with the
#'   default one instead of overwriting it. Plot and table functions address the
#'   slot through the same argument.
#'
#' @return If \code{return_only = FALSE} (default), the updated
#'   \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$comparisons[[key]]} as a list containing:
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
#' obj$stats$comparisons[["enrichment"]]$fisher_tidy
#'
#' # A second enrichment over another column needs its own key.
#' obj <- av_calc_enrichment(obj, group_by = "biosample_name", threshold = 0.5,
#'                           key = "enrichment_by_biosample")
#' names(obj$stats$comparisons)
av_calc_enrichment <- function(obj, group_by = "output_type", threshold, return_only = FALSE,
                               key = "enrichment") {
  validate_AlphaVarSet(obj)

  if (!is.character(key) || length(key) != 1L || is.na(key) || !nzchar(key)) {
    stop("`key` must be a single non-empty character string.")
  }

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
    obj$stats$comparisons[[key]] <- list(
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

  obj$stats$comparisons[[key]] <- list(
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
