# Rebuild an AlphaVarSet from a filtered data frame: append one step to the
# breadcrumb history and clear $stats (the invalidation contract). The shared
# tail of av_subset(), av_get_top() and av_as_subsets(); av_as_subsets() calls
# it once per element, which is the literal "for each element an av_subset".
.av_respawn <- function(obj, new_data, description) {
  history <- obj$meta$filter_history %||% list()

  new_meta <- obj$meta
  new_meta$filter_history <- c(history, list(list(
    step        = length(history) + 1,
    description = description,
    n_before    = nrow(obj$data),
    n_after     = nrow(new_data),
    timestamp   = Sys.time()
  )))

  new_obj <- new_AlphaVarSet(data = new_data, meta = new_meta)
  new_obj$stats <- list()
  validate_AlphaVarSet(new_obj)
}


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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' atac <- av_subset(obj, output_type == "ATAC", .description = "ATAC tracks")
#' nrow(atac$data)
#'
#' # The score column is metadata, so inject it instead of naming it literally.
#' sc <- obj$meta$active_score
#' strong_atac <- av_subset(atac, !!rlang::sym(sc) > 0.9,
#'                          .description = "quantile > 0.9")
#' nrow(strong_atac$data)
#'
#' av_get_filter_history(strong_atac)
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

  .av_respawn(obj, filtered_data, .description)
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' top_tracks <- av_get_top(obj, n = 20)
#' top_tracks$data[, c("output_type", "biosample_name", obj$meta$active_score)]
#'
#' top_modalities <- av_get_top(obj, n = 3, group_by = "output_type", method = "max")
#' unique(top_modalities$data$output_type)
#'
#' # Ranking by hit count picks different modalities than the single peak track.
#' most_hits <- av_get_top(obj, n = 3, group_by = "output_type",
#'                         method = "count_hits", threshold = 0.9)
#' unique(most_hits$data$output_type)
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

  .av_respawn(obj, top_data, description)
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' filtered <- obj |>
#'   av_subset(output_type == "ATAC", .description = "ATAC tracks") |>
#'   av_get_top(n = 50)
#'
#' av_get_filter_history(filtered)
#'
#' av_get_filter_history(obj)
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' av_print_breadcrumbs(obj)
#'
#' obj |>
#'   av_subset(biosample_type == "primary_cell", .description = "primary cells") |>
#'   av_get_top(n = 100) |>
#'   av_print_breadcrumbs()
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


#' Split AlphaVarSet into Subsets by Group
#'
#' Splits an \code{AlphaVarSet} into a named list of valid \code{AlphaVarSet}
#' objects based on the elements of a grouping column.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_col Character. Column name to split by.
#'
#' @return A named list of \code{AlphaVarSet} objects, one per group element.
#'   Each sub-object:
#'   \itemize{
#'     \item Inherits all metadata from the parent.
#'     \item Has its \code{filter_history} updated with the split step.
#'     \item Has its \code{$stats} slot cleared (preventing stale stats).
#'     \item Passes \code{validate_AlphaVarSet()}.
#'   }
#'
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' by_type <- av_as_subsets(obj, "biosample_type")
#' names(by_type)
#' vapply(by_type, function(x) nrow(x$data), integer(1))
#'
#' by_type$tissue
#'
#' @importFrom rlang .data
#' @importFrom dplyr filter
#' @export
av_as_subsets <- function(obj, group_col) {
  validate_AlphaVarSet(obj)

  if (!group_col %in% names(obj$data)) {
    stop(paste("Column", sQuote(group_col), "not found in data."))
  }

  elements <- unique(obj$data[[group_col]])
  elements <- elements[!is.na(elements)]
  elements <- sort(elements)

  stats::setNames(
    lapply(elements, function(lvl) {
      sub_data <- dplyr::filter(obj$data, .data[[group_col]] == lvl)
      .av_respawn(obj, sub_data, paste0("Split by ", group_col, " == ", lvl))
    }),
    elements
  )
}


#' Recode Groups for Comparison Analysis
#'
#' Creates a new categorical column by recoding (collapsing) elements from an
#' existing column. The mapping is stored in \code{obj$meta$group_definitions}
#' for full reproducibility.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param source_col Character. Name of the source column to recode.
#' @param new_col Character. Name of the new column to create.
#' @param mapping A named list where names are the new group labels and values
#'   are character vectors of original elements to collapse. E.g.,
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' obj <- av_recode_groups(
#'   obj,
#'   source_col = "biosample_type",
#'   new_col = "sample_class",
#'   mapping = list(
#'     Cultured = c("cell_line", "in_vitro_differentiated_cells", "organoid"),
#'     Primary  = c("primary_cell", "tissue")
#'   )
#' )
#' table(obj$data$sample_class, useNA = "ifany")
#' obj$meta$group_definitions$sample_class
#'
#' obj <- av_compare_target(obj, target_col = "sample_class", target_value = "Primary")
#' obj$stats$comparisons[["sample_class=Primary"]]$results_tidy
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
#' @param balance_by Column name whose elements are equalized before computing
#'   \code{"mean"} or \code{"median"}, correcting modality-track imbalance
#'   (e.g. CHIP_HISTONE contributing far more tracks than CAGE) via a two-step
#'   weighted mean. Default \code{"output_type"}. Ignored for
#'   \code{aggregation_method = "max"} (a single-track statistic) and
#'   auto-skipped when the column is absent or equals \code{group_by} /
#'   \code{compare_by}. Set \code{NULL} to disable.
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
#' @details
#' \code{"max"} reports the single strongest track per item and is never
#' balanced; smoothing would attenuate the peak. \code{"mean"} and
#' \code{"median"} report the typical signal, where modality imbalance must be
#' corrected, so \code{balance_by} applies the same two-step weighted mean used
#' by \code{\link{av_summarize}}.
#'
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # Which biosamples respond to both alternate alleles at this position?
#' top_shared <- av_get_intersection(obj, group_by = "variant_id",
#'                                   compare_by = "biosample_name", n = 20)
#' top_shared$groups
#' top_shared$shared
#' lengths(top_shared$unique_per_group)
#'
#' balanced <- av_get_intersection(obj, group_by = "variant_id",
#'                                 compare_by = "biosample_name", n = 50,
#'                                 aggregation_method = "mean",
#'                                 balance_by = "output_type")
#' balanced$shared
#'
#' @importFrom dplyr filter group_by summarise arrange desc slice_head pull mutate
#' @export
av_get_intersection <- function(obj, group_by, compare_by, n = 50, abs_score = TRUE,
                                aggregation_method = c("max", "median", "mean"),
                                balance_by = "output_type") {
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

  # mean/median are balanced over balance_by to correct modality-track imbalance;
  # max is a single-track peak and stays unbalanced. Skipped when the column is
  # absent or collides with group_by/compare_by: per, balance, and grouping must
  # be three distinct columns.
  use_balance <- aggregation_method != "max" &&
                 !is.null(balance_by) &&
                 balance_by %in% names(obj$data) &&
                 !balance_by %in% c(group_by, compare_by)

  agg_fn <- switch(aggregation_method,
    max    = function(x) max(x, na.rm = TRUE),
    median = function(x) stats::median(x, na.rm = TRUE),
    mean   = function(x) mean(x, na.rm = TRUE)
  )

  rank_items <- function(df) {
    if (use_balance) {
      rank_col <- if (aggregation_method == "mean") "mean_score" else "median_score"
      .balanced_unit_means(df, unit_col = compare_by,
                           balance_col = balance_by, value_col = "val") |>
        dplyr::mutate(agg_score = .data[[rank_col]])
    } else {
      df |>
        dplyr::group_by(.data[[compare_by]]) |>
        dplyr::summarise(agg_score = agg_fn(val), .groups = "drop")
    }
  }

  get_top_items <- function(data, group_val) {
    data |>
      dplyr::filter(.data[[group_by]] == group_val, !is.na(.data[[compare_by]])) |>
      dplyr::mutate(val = if (abs_score) abs(.data[[score_col]]) else .data[[score_col]]) |>
      rank_items() |>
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
#'     \code{filtered_obj$data} are tagged, including modalities not present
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' ctcf <- av_subset(obj, output_type == "CHIP_TF", transcription_factor == "CTCF",
#'                   .description = "CTCF ChIP tracks")
#'
#' # scope = "rows" tags only the CTCF tracks; scope = "variants" would tag every
#' # track of the two alleles, which here is the whole dataset.
#' obj <- av_tag_cohort(obj, ctcf, "CTCF_sites", scope = "rows")
#' table(obj$data$custom_cohort)
#' attr(obj, "cohort_overwrite_count")
#'
#' obj <- av_compare_target(obj, target_col = "custom_cohort",
#'                          target_value = "CTCF_sites")
#' obj$stats$comparisons[["custom_cohort=CTCF_sites"]]$results_tidy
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
