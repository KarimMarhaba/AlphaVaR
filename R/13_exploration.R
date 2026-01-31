#' Subset an AlphaVarSet Object
#'
#' Filter the data in an AlphaVarSet while tracking filter history and clearing
#' stale statistics. This enables dynamic drill-down analysis.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param ... Filter expressions passed to \code{dplyr::filter()}.
#' @param .description Optional character string describing this filter step
#'   (for breadcrumb display).
#'
#' @return A new \code{AlphaVarSet} object with:
#'   \itemize{
#'     \item Filtered \code{data}

#'     \item Cleared \code{stats} slot (to prevent stale statistics)
#'     \item Updated \code{meta$filter_history} with the filter breadcrumb
#'   }
#'
#' @details
#' This function is the core "scalpel" for the dynamic exploration engine.
#' Each call creates a new subset and records the filter in the history,
#' allowing users to trace their analysis path.
#'
#' Statistics are intentionally cleared because global stats computed on the

#' full dataset would be misleading when applied to a subset. Use
#' \code{av_calc_enrichment()} after subsetting to compute fresh statistics.
#'
#' @examples
#' \dontrun{
#' # Filter to a specific modality
#' brain_obj <- av_subset(obj, modality == "Brain", .description = "Brain tissue")
#'
#' # Chain filters for drill-down
#' brain_high <- obj |>
#'   av_subset(modality == "Brain", .description = "Brain") |>
#'   av_subset(abs(score) > 0.8, .description = "High scores")
#' }
#'
#' @importFrom dplyr filter
#' @importFrom rlang enquos expr_deparse
#' @export
av_subset <- function(obj, ..., .description = NULL) {

  validate_AlphaVarSet(obj)

  # Capture filter expressions

  dots <- rlang::enquos(...)

  if (length(dots) == 0) {
    warning("No filter conditions provided. Returning unchanged object.")
    return(obj)

  }

  # Apply filter
  filtered_data <- dplyr::filter(obj$data, !!!dots)

  # Check if any data remains
  if (nrow(filtered_data) == 0) {
    warning("Filter resulted in 0 rows. Returning empty subset.")
  }

  # Build breadcrumb description
  if (is.null(.description)) {
    # Auto-generate from filter expression
    filter_expr <- paste(
      sapply(dots, function(q) rlang::expr_deparse(rlang::quo_get_expr(q))),
      collapse = " & "
    )
    .description <- filter_expr
  }

  # Initialize filter_history if needed
  history <- obj$meta$filter_history %||% list()

  # Append new filter step
  new_step <- list(
    step = length(history) + 1,
    description = .description,
    n_before = nrow(obj$data),
    n_after = nrow(filtered_data),
    timestamp = Sys.time()
  )
  history <- c(history, list(new_step))

  # Build new metadata (preserve existing, update history)
  new_meta <- obj$meta
  new_meta$filter_history <- history

  # Create new object with cleared stats
  new_obj <- new_AlphaVarSet(
    data = filtered_data,
    meta = new_meta
  )

  # Stats are intentionally empty (cleared)
  new_obj$stats <- list()

  validate_AlphaVarSet(new_obj)
}


#' Get Top Entries or Genes
#'
#' A smart ranking function that returns the top entries by score, optionally
#' grouped by gene or other columns.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param n Integer, number of top entries/groups to return (default 10).
#' @param by Column name to rank by (default "score"). Uses absolute values.
#' @param group_by Optional column name to aggregate by before ranking.
#'   If \code{"gene"}, returns the object filtered to the top n genes.
#'   If \code{NULL}, returns the top n individual entries.
#' @param method Aggregation method when \code{group_by} is specified.
#'   One of "max", "mean", "sum", "count_hits" (default "max").
#' @param threshold Threshold for "count_hits" method (default 0.5).
#'
#' @return
#'   \itemize{
#'     \item If \code{group_by = NULL}: An \code{AlphaVarSet} object filtered to
#'       the top n entries by score.
#'     \item If \code{group_by = "gene"}: An \code{AlphaVarSet} object filtered
#'       to entries belonging to the top n genes.
#'   }
#'
#' @details
#' This function supports the dynamic exploration workflow by allowing users
#' to quickly focus on the most interesting entries or genes.
#'
#' When grouping by gene, the function uses \code{av_aggregate_genes()} internally
#' to rank genes, then filters the data to include only variants from those genes.
#'
#' @examples
#' \dontrun{
#' # Get top 20 individual entries
#' top_entries <- av_get_top(obj, n = 20)
#'
#' # Get entries from the top 10 genes (by max score)
#' top_gene_entries <- av_get_top(obj, n = 10, group_by = "gene")
#'
#' # Get entries from top 5 genes by hit count
#' top_hit_genes <- av_get_top(obj, n = 5, group_by = "gene",
#'                             method = "count_hits", threshold = 0.7)
#' }
#'
#' @importFrom dplyr arrange desc slice_head filter
#' @export
av_get_top <- function(obj, n = 10, by = "score", group_by = NULL,
                       method = c("max", "mean", "sum", "count_hits"),
                       threshold = 0.5) {
  validate_AlphaVarSet(obj)
  method <- match.arg(method)

  # Validate 'by' column exists

if (!by %in% names(obj$data)) {
    stop(paste("Column", by, "not found in data."))
  }

  # Initialize filter history
  history <- obj$meta$filter_history %||% list()

  if (is.null(group_by)) {
    # ---- Top N individual entries ----
    top_data <- obj$data |>
      dplyr::arrange(dplyr::desc(abs(.data[[by]]))) |>
      dplyr::slice_head(n = n)

    description <- paste0("Top ", n, " entries by ", by)

  } else if (group_by == "gene") {
    # ---- Top N genes ----
    if (!"gene" %in% names(obj$data)) {
      stop("Column 'gene' not found. Cannot group by gene.")
    }

    # Use existing aggregation function
    gene_ranks <- av_aggregate_genes(obj, method = method, threshold = threshold)

    if (nrow(gene_ranks) == 0) {
      warning("No genes found for ranking.")
      top_data <- obj$data[0, ]
    } else {
      top_genes <- head(gene_ranks$gene, n)
      top_data <- dplyr::filter(obj$data, gene %in% top_genes)
    }

    description <- paste0("Top ", min(n, nrow(gene_ranks)), " genes by ", method)

  } else {
    # ---- Top N by arbitrary grouping ----
    if (!group_by %in% names(obj$data)) {
      stop(paste("Column", group_by, "not found in data."))
    }

    # Aggregate by the specified group
    agg_data <- obj$data |>
      dplyr::filter(!is.na(.data[[group_by]])) |>
      dplyr::group_by(.data[[group_by]]) |>
      dplyr::summarise(
        agg_score = switch(method,
          max = max(abs(.data[[by]]), na.rm = TRUE),
          mean = mean(abs(.data[[by]]), na.rm = TRUE),
          sum = sum(abs(.data[[by]]), na.rm = TRUE),
          count_hits = sum(abs(.data[[by]]) >= threshold, na.rm = TRUE)
        ),
        .groups = "drop"
      ) |>
      dplyr::arrange(dplyr::desc(agg_score))

    top_groups <- head(agg_data[[group_by]], n)
    top_data <- dplyr::filter(obj$data, .data[[group_by]] %in% top_groups)

    description <- paste0("Top ", min(n, length(top_groups)), " ", group_by, " by ", method)
  }

  # Record filter step
  new_step <- list(
    step = length(history) + 1,
    description = description,
    n_before = nrow(obj$data),
    n_after = nrow(top_data),
    timestamp = Sys.time()
  )
  history <- c(history, list(new_step))

  # Build new object
  new_meta <- obj$meta
  new_meta$filter_history <- history

  new_obj <- new_AlphaVarSet(
    data = top_data,
    meta = new_meta
  )
  new_obj$stats <- list()

  validate_AlphaVarSet(new_obj)
}


#' Get Filter History as a Data Frame
#'
#' Returns the breadcrumb trail of filters applied to an AlphaVarSet.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @return A tibble with columns: step, description, n_before, n_after, timestamp.
#'   Returns NULL if no filters have been applied.
#'
#' @examples
#' \dontrun{
#' filtered_obj <- obj |>
#'   av_subset(modality == "Brain") |>
#'   av_get_top(n = 10, group_by = "gene")
#'
#' av_get_filter_history(filtered_obj)
#' }
#'
#' @importFrom tibble tibble
#' @importFrom dplyr bind_rows
#' @export
av_get_filter_history <- function(obj) {
  validate_AlphaVarSet(obj)

  history <- obj$meta$filter_history

  if (is.null(history) || length(history) == 0) {
    message("No filter history. This object has not been subset.")
    return(NULL)
  }

  dplyr::bind_rows(history)
}


#' Print Filter History as Breadcrumbs
#'
#' Displays a human-readable breadcrumb trail of the analysis path.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @return Invisibly returns the object.
#'
#' @examples
#' \dontrun{
#' filtered_obj |> av_print_breadcrumbs()
#' # Output: All Data (43952) -> Brain (12000) -> Top 10 genes (850)
#' }
#'
#' @export
av_print_breadcrumbs <- function(obj) {
  validate_AlphaVarSet(obj)

  history <- obj$meta$filter_history

  if (is.null(history) || length(history) == 0) {
    cat("All Data (", format(nrow(obj$data), big.mark = ","), ")\n", sep = "")
    return(invisible(obj))
  }

  # Build breadcrumb string
  # Start with original count
  first_step <- history[[1]]
  crumbs <- paste0("All Data (", format(first_step$n_before, big.mark = ","), ")")

  for (step in history) {
    crumbs <- paste0(
      crumbs, " -> ",
      step$description, " (", format(step$n_after, big.mark = ","), ")"
    )
  }

  cat(crumbs, "\n")
  invisible(obj)
}
