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
#' # Filter to a specific assay output_type
#' atac_obj <- av_subset(obj, output_type == "ATAC", .description = "ATAC tracks")
#'
#' # Chain filters for drill-down
#' atac_high <- obj |>
#'   av_subset(output_type == "ATAC", .description = "ATAC") |>
#'   av_subset(abs(quantile_score) > 0.8, .description = "High scores")
#' }
#'
#' @importFrom dplyr filter
#' @importFrom rlang enquos expr_deparse
#' @export
av_subset <- function(obj, ..., .description = NULL) {

  validate_AlphaVarSet(obj)

  dots <- rlang::enquos(...)

  if (length(dots) == 0) {
    warning("No filter conditions provided. Returning unchanged object.")
    return(obj)

  }

  filtered_data <- dplyr::filter(obj$data, !!!dots)

  if (nrow(filtered_data) == 0) {
    warning("Filter resulted in 0 rows. Returning empty subset.")
  }

  if (is.null(.description)) {
    .description <- paste(
      vapply(
        dots,
        function(q) paste(rlang::expr_deparse(rlang::quo_get_expr(q)), collapse = " "),
        character(1)
      ),
      collapse = " & "
    )
  }

  history <- obj$meta$filter_history %||% list()

  new_step <- list(
    step = length(history) + 1,
    description = .description,
    n_before = nrow(obj$data),
    n_after = nrow(filtered_data),
    timestamp = Sys.time()
  )
  history <- c(history, list(new_step))

  new_meta <- obj$meta
  new_meta$filter_history <- history

  new_obj <- new_AlphaVarSet(
    data = filtered_data,
    meta = new_meta
  )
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
#' @param by Column name to rank by. Defaults to the active score column
#'   from \code{get_sc(obj)}. Uses absolute values.
#' @param group_by Optional column name to aggregate by before ranking.
#'   If provided, returns the object filtered to entries belonging to the
#'   top \code{n} groups (ranked by \code{method} via \code{\link{av_summarize}}).
#'   If \code{NULL}, returns the top \code{n} individual entries.
#' @param method Aggregation method when \code{group_by} is specified.
#'   One of "max", "mean", "count_hits" (default "max"). Resolved against
#'   \code{\link{av_summarize}} columns: max → \code{max_abs_score},
#'   mean → \code{mean_score} (balanced across \code{output_type} if present),
#'   count_hits → \code{n_sig_tracks}.
#' @param threshold Quantile-score threshold (0-1) for the "count_hits"
#'   method. Default 0.5 (permissive: any track above median rarity counts as
#'   a hit). Only meaningful when the active score is a quantile-style score
#'   in the 0-1 range; for raw_score the absolute scale makes this threshold
#'   uninterpretable. Passed to \code{av_summarize(q_threshold = ...)}.
#'
#' @return
#'   \itemize{
#'     \item If \code{group_by = NULL}: An \code{AlphaVarSet} object filtered to
#'       the top \code{n} entries by score.
#'     \item If \code{group_by} is set: An \code{AlphaVarSet} object filtered
#'       to entries belonging to the top \code{n} groups in that column.
#'   }
#'
#' @details
#' This function supports the dynamic exploration workflow by allowing users
#' to quickly focus on the most interesting entries or genes.
#'
#' When \code{group_by} is set, ranking is delegated to \code{\link{av_summarize}}
#' with \code{balance_by = "output_type"} (when present and not itself the
#' grouping column) to correct for modality-track imbalance. The data is then
#' filtered to the variants belonging to the top \code{n} groups.
#'
#' @examples
#' \dontrun{
#' # Get top 20 individual entries
#' top_entries <- av_get_top(obj, n = 20)
#'
#' # Get entries from the top 10 genes (by max score)
#' top_gene_entries <- av_get_top(obj, n = 10, group_by = "gene_name")
#'
#' # Get entries from top 5 genes by hit count
#' top_hit_genes <- av_get_top(obj, n = 5, group_by = "gene_name",
#'                             method = "count_hits", threshold = 0.7)
#' }
#'
#' @importFrom dplyr arrange desc slice_head filter
#' @export
av_get_top <- function(obj, n = 10, by = NULL, group_by = NULL,
                       method = c("max", "mean", "count_hits"),
                       # 0.5 = above-median rarity, permissive default for count_hits
                       threshold = 0.5) {
  validate_AlphaVarSet(obj)
  method <- match.arg(method)

  if (is.null(by)) by <- get_sc(obj)

  if (!by %in% names(obj$data)) {
    stop(paste("Column", by, "not found in data."))
  }

  history <- obj$meta$filter_history %||% list()

  if (is.null(group_by)) {
    n_na <- sum(is.na(obj$data[[by]]))
    if (n_na > 0) {
      warning(sprintf(
        "Dropping %d row(s) with NA in '%s' before ranking (n_before = %d, n_after = %d).",
        n_na, by, nrow(obj$data), nrow(obj$data) - n_na
      ))
    }

    top_data <- obj$data |>
      dplyr::filter(!is.na(.data[[by]])) |>
      dplyr::arrange(dplyr::desc(abs(.data[[by]]))) |>
      dplyr::slice_head(n = n)

    description <- paste0("Top ", n, " entries by ", by)

  } else {
    if (!group_by %in% names(obj$data)) {
      stop(paste("Column", group_by, "not found in data."))
    }

    has_balance <- "output_type" %in% names(obj$data) && group_by != "output_type"
    obj_sum <- av_summarize(
      obj,
      group_by    = group_by,
      balance_by  = if (has_balance) "output_type" else NULL,
      q_threshold = threshold
    )
    sum_tbl <- obj_sum$stats$summary[[group_by]]

    rank_col <- switch(method,
      max        = "max_abs_score",
      mean       = "mean_score",
      count_hits = "n_sig_tracks"
    )
    sum_tbl <- if (method == "mean") {
      sum_tbl |> dplyr::arrange(dplyr::desc(abs(.data[[rank_col]])))
    } else {
      sum_tbl |> dplyr::arrange(dplyr::desc(.data[[rank_col]]))
    }

    if (nrow(sum_tbl) == 0) {
      warning(paste("No groups found for", group_by, "ranking."))
      top_data <- obj$data[0, ]
    } else {
      top_groups <- head(sum_tbl[[group_by]], n)
      top_data <- dplyr::filter(obj$data, .data[[group_by]] %in% .env$top_groups)
    }

    description <- paste0("Top ", min(n, nrow(sum_tbl)), " ", group_by, " by ", method)
  }

  new_step <- list(
    step = length(history) + 1,
    description = description,
    n_before = nrow(obj$data),
    n_after = nrow(top_data),
    timestamp = Sys.time()
  )
  history <- c(history, list(new_step))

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
#'   Returns an empty tibble (0 rows) if no filters have been applied.
#'
#' @examples
#' \dontrun{
#' filtered_obj <- obj |>
#'   av_subset(output_type == "ATAC") |>
#'   av_get_top(n = 10, group_by = "gene_name")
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
    return(tibble::tibble(
      step        = integer(0),
      description = character(0),
      n_before    = integer(0),
      n_after     = integer(0),
      timestamp   = as.POSIXct(character(0))
    ))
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
#' # Output: All Data (43952) -> ATAC (12000) -> Top 10 genes (850)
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
