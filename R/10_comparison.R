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
#' @param compare_by Column name defining the items to compare (e.g., "gene").
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param min_n Minimum sample size per group per item (default 5).
#'   Items with fewer observations in any group are excluded with a warning.
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$comparisons[[comparison_name]]} as a list containing:
#'   \describe{
#'     \item{method}{Character. e.g., "Wilcoxon-Mann-Whitney (BH)" or
#'       "Kruskal-Wallis + Pairwise Wilcoxon (BH)".}
#'     \item{global_p}{Numeric. Global p-value (Wilcoxon for 2 groups,
#'       Kruskal-Wallis for 3+).}
#'     \item{epsilon_squared}{Numeric. Omnibus effect size (Kruskal-Wallis only).
#'       Median epsilon-squared across items. NA for 2-group comparisons.}
#'     \item{results_tidy}{A tibble with columns: \code{item}, \code{group_1},
#'       \code{group_2}, \code{p_val}, \code{p_adj}, \code{effect_size},
#'       \code{effect_type}, \code{method}, \code{significance_stars}.
#'       The \code{effect_size} column contains Rank-Biserial Correlation (r)
#'       for each pairwise Wilcoxon comparison (bounded from -1 to 1).}
#'   }
#'   Also stores \code{obj$stats$comparison_params}.
#'
#' @details
#' This function implements the multi-group differential analysis engine for
#' comparing variant effects across biological or technical dimensions.
#'
#' \strong{Statistical Strategy:}
#' \itemize{
#'   \item \strong{2 groups:} Wilcoxon-Mann-Whitney (non-parametric, robust to outliers).
#'   \item \strong{3+ groups:} Kruskal-Wallis for omnibus test, followed by
#'     pairwise Wilcoxon tests as post-hoc comparisons.
#'   \item \strong{Correction:} Benjamini-Hochberg FDR across all pairwise tests.
#'   \item \strong{Effect Sizes:} Rank-Biserial Correlation (r) for each pairwise
#'     Wilcoxon test; Epsilon-squared for Kruskal-Wallis omnibus tests.
#'   \item \strong{Scores:} Uses the active score via \code{get_sc(obj)}.
#'     Switch with \code{av_set_active_score(obj, "raw")} before calling.
#' }
#'
#' @examples
#' \dontrun{
#' # 2-group comparison
#' obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")
#'
#' # Multi-group comparison (3+ groups)
#' obj <- av_compare_groups(obj, group_by = "modality", compare_by = "gene")
#' names(obj$stats$comparisons)
#' }
#'
#' @importFrom dplyr filter group_by summarise mutate arrange desc select n bind_rows pull
#' @importFrom tibble tibble
#' @importFrom stats wilcox.test kruskal.test pairwise.wilcox.test p.adjust median
#' @importFrom rlang sym warn .data
#' @export
av_compare_groups <- function(obj, group_by, compare_by, abs_score = TRUE, min_n = 5) {
  validate_AlphaVarSet(obj)

  # --- Input validation ---
  if (!group_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(group_by), "not found in data."))
  }
  if (!compare_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(compare_by), "not found in data."))
  }

  # Handle empty data
  if (nrow(obj$data) == 0) {
    rlang::warn("Cannot compare groups on empty data. Returning empty comparison stats.")
    comp_name <- paste0(group_by, "_by_", compare_by)
    if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()
    obj$stats$comparisons[[comp_name]] <- list(
      method = NA_character_,
      global_p = NA_real_,
      results_tidy = .empty_comparison_tidy()
    )
    return(obj)
  }

  # Get groups
  groups <- unique(obj$data[[group_by]])
  groups <- groups[!is.na(groups)]
  n_groups <- length(groups)

  if (n_groups < 2) {
    stop(paste(
      "Column", sQuote(group_by), "must contain at least 2 groups for comparison.",
      "Found:", n_groups, "group(s)."
    ))
  }

  # Sort groups alphabetically for consistent output
  groups <- sort(groups)

  # Get active score column
  score_col <- get_sc(obj)

  # --- Prepare data ---
  dat <- obj$data |>
    dplyr::filter(
      !is.na(.data[[group_by]]),
      !is.na(.data[[compare_by]]),
      !is.na(.data[[score_col]])
    ) |>
    dplyr::mutate(
      .score_val = .data[[score_col]],
      val = if (abs_score) abs(.score_val) else .score_val
    )

  items <- unique(dat[[compare_by]])
  skipped_items <- character()

  # --- Dispatch: 2 groups vs N groups ---
  if (n_groups == 2) {
    result <- .compare_two_groups(dat, items, groups, group_by, compare_by, min_n)
  } else {
    result <- .compare_n_groups(dat, items, groups, group_by, compare_by, min_n)
  }

  skipped_items <- result$skipped

  # Warn about skipped items
  if (length(skipped_items) > 0) {
    rlang::warn(paste(
      length(skipped_items), "items skipped due to insufficient sample size (n <", min_n, "):",
      paste(utils::head(skipped_items, 5), collapse = ", "),
      if (length(skipped_items) > 5) paste("... and", length(skipped_items) - 5, "more")
    ))
  }

  # --- Store results ---
  comp_name <- paste0(group_by, "_by_", compare_by)
  if (is.null(obj$stats$comparisons)) obj$stats$comparisons <- list()

  comp_entry <- list(
    method = result$method,
    global_p = result$global_p,
    results_tidy = result$results_tidy
  )
  # Add epsilon_squared if present (KW only)
  if (!is.null(result$epsilon_squared)) {
    comp_entry$epsilon_squared <- result$epsilon_squared
  }

  obj$stats$comparisons[[comp_name]] <- comp_entry

  obj$stats$comparison_params <- list(
    group_by = group_by,
    compare_by = compare_by,
    groups = groups,
    abs_score = abs_score,
    min_n = min_n
  )

  obj
}

# --- Internal: 2-group comparison (Wilcoxon) ---
#' @keywords internal
.compare_two_groups <- function(dat, items, groups, group_by, compare_by, min_n) {
  group_1 <- groups[1]
  group_2 <- groups[2]
  skipped <- character()

  rows <- lapply(items, function(item) {
    item_data <- dat[dat[[compare_by]] == item, ]
    vals_1 <- item_data$val[item_data[[group_by]] == group_1]
    vals_2 <- item_data$val[item_data[[group_by]] == group_2]

    if (length(vals_1) < min_n || length(vals_2) < min_n) {
      skipped <<- c(skipped, item)
      return(NULL)
    }

    wt <- tryCatch(
      stats::wilcox.test(vals_1, vals_2, exact = FALSE),
      error = function(e) list(p.value = NA_real_, statistic = NA_real_),
      warning = function(w) {
        # e.g., "cannot compute exact p-value with ties"
        suppressWarnings(stats::wilcox.test(vals_1, vals_2, exact = FALSE))
      }
    )

    # Identical distributions -> p = 1 (not significant)
    p_value <- if (is.na(wt$p.value) || is.null(wt$p.value)) 1.0 else wt$p.value

    # Rank-Biserial Correlation (r): effect size for Wilcoxon
    # r = 1 - 2U / (n1 * n2), bounded [-1, 1]
    n1 <- length(vals_1)
    n2 <- length(vals_2)
    U <- if (!is.null(wt$statistic) && !is.na(wt$statistic)) {
      unname(wt$statistic)
    } else {
      NA_real_
    }
    r_effect <- if (!is.na(U)) 1 - (2 * U) / (n1 * n2) else NA_real_

    tibble::tibble(
      item = item,
      group_1 = group_1,
      group_2 = group_2,
      median_1 = stats::median(vals_1, na.rm = TRUE),
      median_2 = stats::median(vals_2, na.rm = TRUE),
      diff = stats::median(vals_1, na.rm = TRUE) - stats::median(vals_2, na.rm = TRUE),
      p_val = p_value,
      effect_size = r_effect,
      effect_type = "rank_biserial_r",
      method = "Wilcoxon"
    )
  })

  tidy <- dplyr::bind_rows(rows)

  if (nrow(tidy) > 0) {
    tidy <- tidy |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_val, method = "BH"),
        significance_stars = .p_to_stars(p_adj)
      ) |>
      dplyr::arrange(p_adj, dplyr::desc(abs(diff)))

    global_p <- min(tidy$p_val, na.rm = TRUE)
    if (!is.finite(global_p)) global_p <- NA_real_
  } else {
    tidy <- .empty_comparison_tidy()
    global_p <- NA_real_
  }

  list(
    method = "Wilcoxon-Mann-Whitney (BH)",
    global_p = global_p,
    results_tidy = tidy,
    skipped = skipped
  )
}

# --- Internal: N-group comparison (Kruskal-Wallis + post-hoc) ---
#' @keywords internal
.compare_n_groups <- function(dat, items, groups, group_by, compare_by, min_n) {
  skipped <- character()
  all_rows <- list()
  global_p_values <- numeric()
  epsilon_sq_values <- numeric()

  for (item in items) {
    item_data <- dat[dat[[compare_by]] == item, ]

    # Check min_n per group
    group_counts <- table(item_data[[group_by]])
    valid_groups <- names(group_counts[group_counts >= min_n])

    if (length(valid_groups) < 2) {
      skipped <- c(skipped, item)
      next
    }

    # Filter to valid groups only
    item_data <- item_data[item_data[[group_by]] %in% valid_groups, ]

    # Kruskal-Wallis omnibus test
    kt <- tryCatch(
      stats::kruskal.test(val ~ factor(item_data[[group_by]]), data = item_data),
      error = function(e) list(p.value = NA_real_, statistic = NA_real_)
    )
    global_p_values <- c(global_p_values, kt$p.value)

    # Epsilon-squared effect size for Kruskal-Wallis: H / (N - 1)
    N_item <- nrow(item_data)
    H_stat <- if (!is.null(kt$statistic) && !is.na(kt$statistic)) {
      unname(kt$statistic)
    } else {
      NA_real_
    }
    eps_sq <- if (!is.na(H_stat) && N_item > 1) H_stat / (N_item - 1) else NA_real_
    epsilon_sq_values <- c(epsilon_sq_values, eps_sq)

    # Pairwise Wilcoxon post-hoc
    group_pairs <- utils::combn(sort(valid_groups), 2, simplify = FALSE)

    pair_rows <- lapply(group_pairs, function(pair) {
      g1 <- pair[1]
      g2 <- pair[2]
      vals_1 <- item_data$val[item_data[[group_by]] == g1]
      vals_2 <- item_data$val[item_data[[group_by]] == g2]

      wt <- tryCatch(
        stats::wilcox.test(vals_1, vals_2, exact = FALSE),
        error = function(e) list(p.value = NA_real_, statistic = NA_real_),
        warning = function(w) {
          suppressWarnings(stats::wilcox.test(vals_1, vals_2, exact = FALSE))
        }
      )

      p_value <- if (is.na(wt$p.value) || is.null(wt$p.value)) 1.0 else wt$p.value

      # Rank-Biserial Correlation (r) for each pairwise comparison
      n1 <- length(vals_1)
      n2 <- length(vals_2)
      U <- if (!is.null(wt$statistic) && !is.na(wt$statistic)) {
        unname(wt$statistic)
      } else {
        NA_real_
      }
      r_effect <- if (!is.na(U)) 1 - (2 * U) / (n1 * n2) else NA_real_

      tibble::tibble(
        item = item,
        group_1 = g1,
        group_2 = g2,
        median_1 = stats::median(vals_1, na.rm = TRUE),
        median_2 = stats::median(vals_2, na.rm = TRUE),
        diff = stats::median(vals_1, na.rm = TRUE) - stats::median(vals_2, na.rm = TRUE),
        p_val = p_value,
        effect_size = r_effect,
        effect_type = "rank_biserial_r",
        method = "Pairwise Wilcoxon"
      )
    })

    all_rows <- c(all_rows, pair_rows)
  }

  tidy <- dplyr::bind_rows(all_rows)

  if (nrow(tidy) > 0) {
    # Global BH correction across ALL pairwise tests
    tidy <- tidy |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_val, method = "BH"),
        significance_stars = .p_to_stars(p_adj)
      ) |>
      dplyr::arrange(p_adj, dplyr::desc(abs(diff)))
  } else {
    tidy <- .empty_comparison_tidy()
  }

  global_p <- if (length(global_p_values) > 0) {
    min(global_p_values, na.rm = TRUE)
  } else {
    NA_real_
  }

  list(
    method = "Kruskal-Wallis + Pairwise Wilcoxon (BH)",
    global_p = global_p,
    epsilon_squared = if (length(epsilon_sq_values) > 0) {
      stats::median(epsilon_sq_values, na.rm = TRUE)
    } else {
      NA_real_
    },
    results_tidy = tidy,
    skipped = skipped
  )
}

# --- Internal: p-value to significance stars ---
#' @keywords internal
.p_to_stars <- function(p) {
  dplyr::case_when(
    is.na(p)  ~ "NA",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

# --- Internal: empty tidy tibble template ---
#' @keywords internal
.empty_comparison_tidy <- function() {
  tibble::tibble(
    item = character(),
    group_1 = character(),
    group_2 = character(),
    median_1 = numeric(),
    median_2 = numeric(),
    diff = numeric(),
    p_val = numeric(),
    p_adj = numeric(),
    effect_size = numeric(),
    effect_type = character(),
    method = character(),
    significance_stars = character()
  )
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

  # Get unique non-NA levels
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
#' \code{mapping} are set to \code{NA}. This ensures only explicitly defined
#' groups are included in downstream comparisons.
#'
#' @examples
#' \dontrun{
#' obj <- av_recode_groups(
#'   obj,
#'   source_col = "region_type",
#'   new_col = "region_class",
#'   mapping = list(
#'     Regulatory = c("promoter", "enhancer"),
#'     Background = c("intergenic", "gene_body")
#'   )
#' )
#' # Then compare:
#' obj <- av_compare_groups(obj, group_by = "region_class", compare_by = "gene")
#' }
#'
#' @importFrom dplyr mutate case_match
#' @export
av_recode_groups <- function(obj, source_col, new_col, mapping) {
  validate_AlphaVarSet(obj)

  # Validate inputs
  if (!source_col %in% names(obj$data)) {
    stop(paste("Column", sQuote(source_col), "not found in data."))
  }
  if (!is.list(mapping) || is.null(names(mapping))) {
    stop("Argument 'mapping' must be a named list.")
  }
  if (any(names(mapping) == "")) {
    stop("All entries in 'mapping' must be named.")
  }

  # Build a lookup vector: original_value -> new_label
  lookup <- character()
  for (nm in names(mapping)) {
    vals <- mapping[[nm]]
    if (!is.character(vals)) {
      stop(paste("Values for group", sQuote(nm), "must be a character vector."))
    }
    lookup[vals] <- nm
  }

  # Apply recoding (unmatched -> NA)
  source_values <- obj$data[[source_col]]
  obj$data[[new_col]] <- lookup[as.character(source_values)]
  obj$data[[new_col]] <- as.character(obj$data[[new_col]])

  # Store mapping for reproducibility
  if (is.null(obj$meta$group_definitions)) {
    obj$meta$group_definitions <- list()
  }
  obj$meta$group_definitions[[new_col]] <- mapping

  obj
}


# --- Internal: Global region comparison (used by av_plot_prioritization) ---
#' Compare scores inside vs outside a region (global Wilcoxon)
#'
#' Performs a global Wilcoxon Rank Sum Test comparing variant scores inside vs
#' outside an annotated region. Results are stored in
#' \code{obj$stats$region_comparisons[[region_col]]}.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param region_col Character. Name of the logical column (e.g., "is_HAR").
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$region_comparisons[[region_col]]}.
#'
#' @keywords internal
#' @noRd
.compute_region_comparison <- function(obj, region_col, abs_score = TRUE) {
  score_col <- get_sc(obj)
  inside <- obj$data[[region_col]]
  scores <- if (abs_score) abs(obj$data[[score_col]]) else obj$data[[score_col]]

  n_in  <- sum(inside, na.rm = TRUE)
  n_out <- sum(!inside, na.rm = TRUE)
  scores_inside  <- scores[inside]
  scores_outside <- scores[!inside]

  if (n_in >= 2 && n_out >= 2) {
    wt <- stats::wilcox.test(scores_inside, scores_outside,
                             alternative = "two.sided", exact = FALSE)
    # Rank-Biserial r
    U <- unname(wt$statistic)
    r_effect <- 1 - (2 * U) / (n_in * n_out)

    p_val   <- wt$p.value
    med_in  <- round(stats::median(scores_inside,  na.rm = TRUE), 3)
    med_out <- round(stats::median(scores_outside, na.rm = TRUE), 3)
  } else {
    p_val      <- NA_real_
    r_effect   <- NA_real_
    med_in     <- if (n_in  > 0) round(stats::median(scores_inside,  na.rm = TRUE), 3) else NA_real_
    med_out    <- if (n_out > 0) round(stats::median(scores_outside, na.rm = TRUE), 3) else NA_real_
  }

  result <- list(
    method       = "Wilcoxon-Mann-Whitney",
    p_value      = p_val,
    effect_size  = r_effect,
    effect_type  = "rank_biserial_r",
    median_inside  = med_in,
    median_outside = med_out,
    n_inside     = n_in,
    n_outside    = n_out,
    region_col   = region_col,
    abs_score    = abs_score
  )

  if (is.null(obj$stats$region_comparisons)) {
    obj$stats$region_comparisons <- list()
  }
  obj$stats$region_comparisons[[region_col]] <- result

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
#' @param compare_by Column name for the items to compare (e.g., "gene").
#' @param n Number of top items to consider per group (default 50).
#' @param abs_score Logical. If TRUE (default), rank by absolute score.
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
#' result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene", n = 20)
#' result$shared
#' result$unique_per_group
#' }
#'
#' @importFrom dplyr filter group_by summarise arrange desc slice_head pull mutate
#' @export
av_get_intersection <- function(obj, group_by, compare_by, n = 50, abs_score = TRUE) {
  validate_AlphaVarSet(obj)

  # Input validation
  if (!group_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(group_by), "not found in data."))
  }

  if (!compare_by %in% names(obj$data)) {
    stop(paste("Column", sQuote(compare_by), "not found in data."))
  }

  # Get groups (sorted alphabetically)
  groups <- sort(unique(obj$data[[group_by]]))
  groups <- groups[!is.na(groups)]

  if (length(groups) < 2) {
    stop(paste("Column", sQuote(group_by), "must contain at least 2 groups."))
  }

  # Get active score column
  score_col <- get_sc(obj)

  # Helper function to get top N items for a group
  get_top_items <- function(data, group_val) {
    data |>
      dplyr::filter(.data[[group_by]] == group_val, !is.na(.data[[compare_by]])) |>
      dplyr::mutate(
        .score_val = .data[[score_col]],
        val = if (abs_score) abs(.score_val) else .score_val
      ) |>
      dplyr::group_by(.data[[compare_by]]) |>
      dplyr::summarise(max_score = max(val, na.rm = TRUE), .groups = "drop") |>
      dplyr::arrange(dplyr::desc(max_score)) |>
      dplyr::slice_head(n = n) |>
      dplyr::pull(.data[[compare_by]])
  }

  # Get top N for each group
  top_per_group <- stats::setNames(
    lapply(groups, function(g) get_top_items(obj$data, g)),
    groups
  )

  # Global intersection: items in ALL groups' top N
  shared <- Reduce(intersect, top_per_group)

  # Union of all top items
  all_top <- unique(unlist(top_per_group))

  # Unique per group: in this group's top N but not in any other group's top N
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
