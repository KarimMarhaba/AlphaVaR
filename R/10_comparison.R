#' Compare Groups: Differential Analysis Engine
#'
#' Performs pairwise differential analysis between two groups using the
#' Wilcoxon-Mann-Whitney test. Compares score distributions for each item
#' (e.g., gene) across groups.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Column name defining the two groups to compare (e.g., "tissue").
#'   Must contain exactly 2 unique values.
#' @param compare_by Column name defining the items to compare (e.g., "gene").
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param min_n Minimum sample size per group per item (default 5).
#'   Items with fewer observations are skipped with a warning
#'
#' @return The updated \code{AlphaVarSet} object with results in
#'   \code{obj$stats$comparison} as a tibble with columns:
#'   \itemize{
#'     \item \code{item}: The compared item (e.g., gene name)
#'     \item \code{group_A}, \code{group_B}: Group labels (alphabetical order)
#'     \item \code{median_A}, \code{median_B}: Median scores per group
#'     \item \code{diff}: Difference in medians (A - B)
#'     \item \code{p_val}: Raw Wilcoxon test p-value
#'     \item \code{p_adj}: BH-adjusted p-value
#'   }
#'
#' @details
#' This function implements the differential analysis engine for comparing

#' variant effects across biological or technical dimensions.
#'
#' \strong{Statistical Choices (see DECISION_LOG.md):}
#' \itemize{
#'   \item Wilcoxon-Mann-Whitney: Non-parametric, robust to outliers
#'   \item Benjamini-Hochberg: Balances power and FDR for multiple testing
#'   \item Absolute scores: Effect magnitude regardless of direction
#' }
#'
#' @examples
#' \dontrun{
#' # Compare gene scores between Brain and Heart tissues
#' obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")
#' head(obj$stats$comparison)
#' }
#'
#' @importFrom dplyr filter group_by summarise mutate arrange desc select n
#' @importFrom tibble tibble
#' @importFrom stats wilcox.test p.adjust median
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
    obj$stats$comparison <- tibble::tibble(
      item = character(), group_A = character(), group_B = character(),
      median_A = numeric(), median_B = numeric(), diff = numeric(),
      p_val = numeric(), p_adj = numeric()
    )
    return(obj)
  }

  # Check for exactly 2 groups
  groups <- unique(obj$data[[group_by]])
  groups <- groups[!is.na(groups)]

  if (length(groups) != 2) {
    stop(paste(
      "Column", sQuote(group_by), "must contain exactly 2 groups for comparison.",
      "Found:", length(groups), "groups:", paste(groups, collapse = ", ")
    ))
  }

  # Sort groups alphabetically for consistent output
  groups <- sort(groups)
  group_A <- groups[1]
  group_B <- groups[2]

  # Get active score column
  score_col <- get_sc(obj)

  # --- Prepare data ---
  dat <- obj$data |>
    dplyr::filter(!is.na(.data[[group_by]]), !is.na(.data[[compare_by]]), !is.na(.data[[score_col]])) |>
    dplyr::mutate(.score_val = .data[[score_col]]) |>
    dplyr::mutate(val = if (abs_score) abs(.score_val) else .score_val)

  # Get unique items to compare
  items <- unique(dat[[compare_by]])

  # --- Vectorized comparison (avoiding explicit for-loop via lapply) ---
  skipped_items <- character()

  comparison_list <- lapply(items, function(item) {
    item_data <- dat[dat[[compare_by]] == item, ]

    vals_A <- item_data$val[item_data[[group_by]] == group_A]
    vals_B <- item_data$val[item_data[[group_by]] == group_B]

    # Check minimum sample size
    if (length(vals_A) < min_n || length(vals_B) < min_n) {
      skipped_items <<- c(skipped_items, item)
      return(NULL)
    }

    # Wilcoxon test
    wt <- tryCatch(
      stats::wilcox.test(vals_A, vals_B, exact = FALSE),
      error = function(e) list(p.value = NA_real_)
    )

    tibble::tibble(
      item = item,
      group_A = group_A,
      group_B = group_B,
      median_A = stats::median(vals_A, na.rm = TRUE),
      median_B = stats::median(vals_B, na.rm = TRUE),
      diff = stats::median(vals_A, na.rm = TRUE) - stats::median(vals_B, na.rm = TRUE),
      p_val = wt$p.value
    )
  })

  # Warn about skipped items
  if (length(skipped_items) > 0) {
    rlang::warn(paste(
      length(skipped_items), "items skipped due to insufficient sample size (n <", min_n, "):",
      paste(head(skipped_items, 5), collapse = ", "),
      if (length(skipped_items) > 5) paste("... and", length(skipped_items) - 5, "more")
    ))
  }

  # Combine results
  comparison <- dplyr::bind_rows(comparison_list)

  # Apply BH correction if we have results
  if (nrow(comparison) > 0) {
    comparison <- comparison |>
      dplyr::mutate(p_adj = stats::p.adjust(p_val, method = "BH")) |>
      dplyr::arrange(p_adj, dplyr::desc(abs(diff)))
  } else {
    comparison <- tibble::tibble(
      item = character(), group_A = character(), group_B = character(),
      median_A = numeric(), median_B = numeric(), diff = numeric(),
      p_val = numeric(), p_adj = numeric()
    )
  }

  # Store results
  obj$stats$comparison <- comparison
  obj$stats$comparison_params <- list(
    group_by = group_by,
    compare_by = compare_by,
    groups = c(group_A, group_B),
    abs_score = abs_score,
    min_n = min_n
  )

  obj
}


#' Get Intersection of Top Elements Between Groups
#'
#' Identifies shared and unique high-impact elements (e.g., genes) between
#' two groups based on their top-ranked items.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Column name defining the two groups (e.g., "tissue").
#' @param compare_by Column name for the items to compare (e.g., "gene").
#' @param n Number of top items to consider per group (default 50).
#' @param abs_score Logical. If TRUE (default), rank by absolute score.
#'
#' @return A named list with:
#'   \itemize{
#'     \item \code{shared}: Items in both groups' top N
#'     \item \code{unique_A}: Items only in group A's top N
#'     \item \code{unique_B}: Items only in group B's top N
#'     \item \code{top_A}: Full top N list for group A
#'     \item \code{top_B}: Full top N list for group B
#'   }
#'
#' @examples
#' \dontrun{
#' intersection <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene", n = 20)
#' intersection$shared
#' }
#'
#' @importFrom dplyr filter group_by summarise arrange desc slice_head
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

  if (length(groups) != 2) {
    stop(paste("Column", sQuote(group_by), "must contain exactly 2 groups."))
  }

  group_A <- groups[1]
  group_B <- groups[2]

  # Get active score column
  score_col <- get_sc(obj)

  # Helper function to get top N items for a group
  get_top_items <- function(data, group_val, n, sc_col) {
    data |>
      dplyr::filter(.data[[group_by]] == group_val, !is.na(.data[[compare_by]])) |>
      dplyr::mutate(.score_val = .data[[sc_col]]) |>
      dplyr::mutate(val = if (abs_score) abs(.score_val) else .score_val) |>
      dplyr::group_by(.data[[compare_by]]) |>
      dplyr::summarise(max_score = max(val, na.rm = TRUE), .groups = "drop") |>
      dplyr::arrange(dplyr::desc(max_score)) |>
      dplyr::slice_head(n = n) |>
      dplyr::pull(.data[[compare_by]])
  }

  top_A <- get_top_items(obj$data, group_A, n, score_col)
  top_B <- get_top_items(obj$data, group_B, n, score_col)

  # Calculate intersections
  shared <- intersect(top_A, top_B)
  unique_A <- setdiff(top_A, top_B)
  unique_B <- setdiff(top_B, top_A)

  list(
    shared = shared,
    unique_A = unique_A,
    unique_B = unique_B,
    top_A = top_A,
    top_B = top_B,
    groups = c(A = group_A, B = group_B)
  )
}
