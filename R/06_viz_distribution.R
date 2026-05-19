#' Prepare data for distribution plots
#'
#' Validates the AlphaVarSet, extracts the active score, builds `val` and
#' `group_var` columns, optionally filters by a user-supplied group list (with
#' a warning on unknown values), and drops NA rows when requested.
#'
#' @keywords internal
#' @noRd
.av_prep_distribution_data <- function(obj, group_by, abs_score = TRUE,
                                       filter_groups = NULL, drop_na = TRUE) {
  validate_AlphaVarSet(obj)

  dat <- obj$data
  score_col <- get_sc(obj)

  if (!group_by %in% names(dat)) {
    stop(sprintf(
      "Column '%s' not found in data. Available columns: %s",
      group_by, paste(names(dat), collapse = ", ")
    ))
  }

  plot_dat <- dat |>
    dplyr::mutate(
      .score_val = .data[[score_col]],
      val = if (abs_score) abs(.score_val) else .score_val,
      group_var = as.character(.data[[group_by]])
    )

  if (!is.null(filter_groups)) {
    available <- unique(plot_dat$group_var)
    unknown <- setdiff(filter_groups, available)
    if (length(unknown) > 0L) {
      rlang::warn(sprintf(
        "filter_groups: ignoring unknown value(s): %s. Available: %s",
        paste(unknown, collapse = ", "),
        paste(available, collapse = ", ")
      ))
    }
    plot_dat <- plot_dat |>
      dplyr::filter(group_var %in% filter_groups)
    if (nrow(plot_dat) == 0L) {
      rlang::warn("No data remaining after filter_groups.")
    }
  }

  if (drop_na) {
    n_before <- nrow(plot_dat)
    plot_dat <- plot_dat |>
      dplyr::filter(!is.na(group_var), !is.na(val))
    n_dropped <- n_before - nrow(plot_dat)
    if (n_dropped > 0L) {
      rlang::warn(sprintf(
        "Dropped %d of %d rows with NA in '%s' or score column.",
        n_dropped, n_before, group_by
      ))
    }
  }

  plot_dat
}


#' Factor-order group_var by shift median or by score median
#'
#' If a tidy shift result is supplied and overlaps the data, levels are ordered
#' by `median_diff` ascending. Otherwise, `forcats::fct_reorder()` is used with
#' the median of `val_col`.
#'
#' @keywords internal
#' @noRd
.av_sort_groups <- function(plot_dat, val_col = "val", shift_tidy = NULL) {
  available <- unique(plot_dat$group_var)

  if (!is.null(shift_tidy) && nrow(shift_tidy) > 0L) {
    order_levels <- shift_tidy |>
      dplyr::arrange(median_diff) |>
      dplyr::pull(group)
    order_levels <- order_levels[order_levels %in% available]
    if (length(order_levels) > 0L) {
      plot_dat$group_var <- factor(plot_dat$group_var, levels = order_levels)
      return(plot_dat)
    }
  }

  plot_dat$group_var <- forcats::fct_reorder(
    plot_dat$group_var, plot_dat[[val_col]], .fun = stats::median
  )
  plot_dat
}


#' Plot Score Distributions (Ridge Plot)
#'
#' Creates a ridge plot (joyplot) of variant scores per group.
#' Automatically sorts groups by median shift if \code{av_calc_shift} was run
#' on the same \code{group_by} column.
#' Uses the active score column (quantile or raw) set via av_set_active_score().
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param group_by Character. Column name to group by (default "output_type").
#'   Can be any categorical column in the data (e.g., "gene_name",
#'   "biosample_name").
#' @param filter_groups Character vector. Optional subset of groups to display.
#'   If NULL (default), all groups are shown. Unknown values trigger a warning
#'   and are ignored.
#' @param drop_na Logical. If TRUE (default), drops rows with NA in
#'   \code{group_by} or the active score column.
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("ridges")
#' @importFrom ggplot2 ggplot aes labs scale_fill_viridis_c scale_y_discrete
#' @importFrom ggridges geom_density_ridges_gradient
#' @importFrom dplyr count
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_ridges(obj)
#' av_plot_ridges(obj, group_by = "gene_name", filter_groups = c("NPAS3", "FOXP2", "SHANK3"))
av_plot_ridges <- function(obj, abs_score = TRUE, group_by = "output_type",
                           filter_groups = NULL, drop_na = TRUE) {
  plot_dat <- .av_prep_distribution_data(
    obj, group_by = group_by, abs_score = abs_score,
    filter_groups = filter_groups, drop_na = drop_na
  )

  shift_entry <- obj$stats$comparisons[["shift"]]
  shift_matches <- !is.null(shift_entry) &&
    identical(shift_entry$params$group_by, group_by) &&
    nrow(shift_entry$results_tidy) > 0L
  plot_dat <- .av_sort_groups(
    plot_dat, val_col = "val",
    shift_tidy = if (shift_matches) shift_entry$results_tidy else NULL
  )

  group_counts <- dplyr::count(plot_dat, group_var, name = "n_grp")
  count_lookup <- stats::setNames(group_counts$n_grp, group_counts$group_var)
  axis_labels <- paste0(
    levels(plot_dat$group_var),
    " (n=", format(count_lookup[levels(plot_dat$group_var)], big.mark = ","), ")"
  )

  subtitle_text <- paste0(
    "Grouped by: ", group_by,
    if (shift_matches) " (sorted by median shift)" else " (sorted by median)"
  )

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  x_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(x = val, y = group_var, group = group_var,
                 fill = ggplot2::after_stat(x))
  ) +
    ggridges::geom_density_ridges_gradient(scale = 2.0, rel_min_height = 0.01) +
    ggplot2::scale_fill_viridis_c(option = "magma", guide = "none") +
    ggplot2::scale_y_discrete(labels = axis_labels) +
    ggplot2::labs(
      title = "Score Distributions",
      subtitle = subtitle_text,
      x = x_label,
      y = NULL
    ) +
    av_theme_alpha()
}

#' Plot Ranked Boxplots
#'
#' Displays boxplots of scores, sorted by median value or by the per-group
#' Wilcoxon shift from \code{av_calc_shift} when run on the same
#' \code{group_by} column.
#' Uses the active score column (quantile or raw) set via av_set_active_score().
#' Supports customizable orientation and optional jitter overlay.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param abs_score Logical. Use absolute scores (default TRUE).
#' @param group_by Character. Column name to group by (default "output_type").
#'   Can be any categorical column in the data (e.g., "gene_name",
#'   "biosample_name").
#' @param filter_groups Character vector. Optional subset of groups to display.
#'   Unknown values trigger a warning and are ignored.
#' @param orientation Character. One of "horizontal" (default, coord_flip) or
#'   "vertical".
#' @param add_jitter Logical. If TRUE, overlay jittered points on boxplots
#'   (default FALSE). When more than 2000 rows are plotted, a reproducible
#'   sample of 2000 is drawn so the renderer doesn't stall.
#' @param drop_na Logical. If TRUE (default), drops rows with NA in
#'   \code{group_by} or the active score column.
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("ranking")
#' @importFrom ggplot2 ggplot aes geom_boxplot geom_jitter geom_hline coord_flip
#'   scale_fill_viridis_d scale_x_discrete labs theme element_text
#' @importFrom dplyr count slice_sample
#' @importFrom rlang arg_match
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_ranking(obj)
#' av_plot_ranking(obj, orientation = "vertical", add_jitter = TRUE)
av_plot_ranking <- function(obj, abs_score = TRUE, group_by = "output_type",
                            filter_groups = NULL,
                            orientation = c("horizontal", "vertical"),
                            add_jitter = FALSE, drop_na = TRUE) {
  orientation <- rlang::arg_match(orientation)

  plot_dat <- .av_prep_distribution_data(
    obj, group_by = group_by, abs_score = abs_score,
    filter_groups = filter_groups, drop_na = drop_na
  )

  shift_entry <- obj$stats$comparisons[["shift"]]
  shift_matches <- !is.null(shift_entry) &&
    identical(shift_entry$params$group_by, group_by) &&
    nrow(shift_entry$results_tidy) > 0L
  plot_dat <- .av_sort_groups(
    plot_dat, val_col = "val",
    shift_tidy = if (shift_matches) shift_entry$results_tidy else NULL
  )

  group_counts <- dplyr::count(plot_dat, group_var, name = "n_grp")
  count_lookup <- stats::setNames(group_counts$n_grp, group_counts$group_var)
  axis_labels <- paste0(
    levels(plot_dat$group_var),
    " (n=", format(count_lookup[levels(plot_dat$group_var)], big.mark = ","), ")"
  )

  global_med <- stats::median(plot_dat$val, na.rm = TRUE)

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  y_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  p <- ggplot2::ggplot(plot_dat,
                       ggplot2::aes(x = group_var, y = val, fill = group_var)) +
    ggplot2::geom_boxplot(outlier.shape = if (add_jitter) NA else 16,
                          outlier.size = 0.3, alpha = 0.8, linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = global_med, linetype = "dashed",
                        color = "firebrick") +
    ggplot2::scale_fill_viridis_d(option = "cividis", guide = "none") +
    ggplot2::scale_x_discrete(labels = axis_labels) +
    ggplot2::labs(
      title = "Effect Size Ranking",
      subtitle = paste0("Grouped by: ", group_by, " | Red line = Global Median"),
      x = NULL,
      y = y_label
    ) +
    av_theme_alpha()

  if (add_jitter) {
    jitter_dat <- if (nrow(plot_dat) > 2000L) {
      withr::with_seed(42L, dplyr::slice_sample(plot_dat, n = 2000L))
    } else {
      plot_dat
    }
    p <- p + ggplot2::geom_jitter(data = jitter_dat, width = 0.2,
                                  alpha = 0.3, size = 0.8)
  }

  if (orientation == "horizontal") {
    p <- p + ggplot2::coord_flip()
  } else {
    p <- p + ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
  }

  p
}

#' Plot Cumulative Distribution (ECDF)
#'
#' Creates an empirical cumulative distribution function (ECDF) plot to compare
#' score distributions across groups. Useful for detecting shifts in score saturation.
#' Uses the active score column (quantile or raw) set via av_set_active_score().
#'
#' When wrapped with \code{plotly::ggplotly()}, hovering over a line shows the
#' modality name, score value, and cumulative probability.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param group_by Character. Column name to group/color by (default
#'   "output_type"). Can be any categorical column in the data (e.g.,
#'   "gene_name", "biosample_name").
#' @param filter_groups Character vector. Optional subset of groups to display.
#'   Unknown values trigger a warning and are ignored.
#' @param drop_na Logical. If TRUE (default), drops rows with NA in
#'   \code{group_by} or the active score column.
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("ecdf")
#' @importFrom ggplot2 ggplot aes stat_ecdf scale_color_viridis_d
#'   labs guide_legend
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_ecdf(obj)
#' av_plot_ecdf(obj, group_by = "gene_name", filter_groups = c("NPAS3", "FOXP2"))
av_plot_ecdf <- function(obj, abs_score = TRUE, group_by = "output_type",
                         filter_groups = NULL, drop_na = TRUE) {
  plot_dat <- .av_prep_distribution_data(
    obj, group_by = group_by, abs_score = abs_score,
    filter_groups = filter_groups, drop_na = drop_na
  )

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  x_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  # No text aesthetic: stat_ecdf computes y internally; a text aesthetic
  # would create ghost hover points in plotly.
  ggplot2::ggplot(plot_dat, ggplot2::aes(x = val, color = group_var)) +
    ggplot2::stat_ecdf(geom = "step", linewidth = 0.9, alpha = 0.85) +
    ggplot2::scale_color_viridis_d(
      guide = ggplot2::guide_legend(override.aes = list(linewidth = 2))
    ) +
    ggplot2::labs(
      title = "Cumulative Score Distribution",
      subtitle = paste0("Grouped by: ", group_by),
      x = x_label,
      y = "Cumulative Probability",
      color = group_by
    ) +
    av_theme_alpha()
}


#' Plot Score Directionality
#'
#' Creates a visualization of signed scores to show the direction of variant
#' effects (Loss vs Gain). Uses a diverging color scale. Reads the active score
#' column (quantile or raw) set via av_set_active_score() — both can carry sign
#' under AlphaGenome's two-tailed quantile convention.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param group_by Character. Column to facet by (default "output_type"). Can
#'   be any categorical column in the data.
#' @param filter_groups Character vector. Optional subset of groups to display.
#'   Unknown values trigger a warning and are ignored.
#' @param loss_color Color for loss-of-function effects (default "#B22222" red).
#' @param gain_color Color for gain-of-function effects (default "#2E8B57" green).
#'
#' @return A ggplot object.
#'
#' @details
#' This plot is useful for understanding the balance of activating vs repressing
#' effects in your dataset. Negative scores indicate loss/repression, positive
#' scores indicate gain/activation. When the facet contains more than one
#' panel, the subtitle is prefixed with "Global:" because the loss/gain counts
#' aggregate across all panels.
#'
#' @eval AlphaVaR:::av_doc_plot_info("directionality")
#' @importFrom ggplot2 ggplot aes geom_histogram scale_fill_gradient2 facet_wrap
#'   labs theme geom_vline scale_y_continuous label_wrap_gen element_text
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_directionality(obj)
av_plot_directionality <- function(obj, group_by = "output_type",
                                   filter_groups = NULL,
                                   loss_color = "#B22222",
                                   gain_color = "#2E8B57") {
  plot_dat <- .av_prep_distribution_data(
    obj, group_by = group_by, abs_score = FALSE,
    filter_groups = filter_groups, drop_na = TRUE
  )

  n_loss <- sum(plot_dat$.score_val < 0, na.rm = TRUE)
  n_gain <- sum(plot_dat$.score_val > 0, na.rm = TRUE)
  total_directional <- n_loss + n_gain
  pct_loss <- if (total_directional > 0L) {
    round(100 * n_loss / total_directional, 1)
  } else {
    NA_real_
  }
  pct_gain <- if (is.na(pct_loss)) NA_real_ else round(100 - pct_loss, 1)
  loss_str <- if (is.na(pct_loss)) "NA%" else paste0(pct_loss, "%")
  gain_str <- if (is.na(pct_gain)) "NA%" else paste0(pct_gain, "%")

  n_panels <- length(unique(plot_dat$group_var))
  scope_prefix <- if (n_panels > 1L) "Global: " else ""

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"

  ggplot2::ggplot(plot_dat, ggplot2::aes(x = .score_val)) +
    ggplot2::geom_histogram(
      ggplot2::aes(fill = ggplot2::after_stat(x)),
      bins = 50, color = "white", linewidth = 0.1
    ) +
    ggplot2::scale_fill_gradient2(
      low = loss_color, mid = "grey90", high = gain_color,
      midpoint = 0, name = "Effect"
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        color = "black", alpha = 0.5) +
    ggplot2::facet_wrap(~ group_var, scales = "free_y", ncol = 2,
                        labeller = ggplot2::label_wrap_gen(width = 10)) +
    ggplot2::scale_y_continuous(n.breaks = 3) +
    ggplot2::labs(
      title = "Effect Directionality Distribution",
      subtitle = paste0(scope_prefix,
                        "Loss: ", n_loss, " (", loss_str, ") | ",
                        "Gain: ", n_gain, " (", gain_str, ")"),
      x = paste0(score_mode, " (negative = Loss, positive = Gain)"),
      y = "Count"
    ) +
    av_theme_alpha() +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))
}


#' Plot Group Comparison (Differential Analysis)
#'
#' Creates a publication-ready visualization of differential effects across
#' groups. Requires \code{av_compare_groups()} to have been run first.
#' Supports both 2-group and multi-group comparisons.
#'
#' @param obj An \code{AlphaVarSet} object with \code{$stats$comparisons} populated.
#' @param label_top_n Integer. Number of top significant items to label (default 10).
#' @param plot_type Character. One of "boxplot" (default) or "ridges".
#' @param sig_threshold Numeric. P-adjusted threshold for significance (default 0.05).
#' @param comparison_name Character. Name of the comparison to plot. If NULL
#'   (default), uses the first available comparison.
#'
#' @return A ggplot object.
#'
#' @details
#' The plot shows score distributions side-by-side for the groups,
#' highlighting items with the largest significant differences.
#' Significance stars are added based on adjusted p-values:
#' \itemize{
#'   \item *** : p_adj < 0.001
#'   \item **  : p_adj < 0.01
#'   \item *   : p_adj < 0.05
#'   \item ns  : not significant
#' }
#'
#' @examples
#' \dontrun{
#' obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene_name")
#' av_plot_comparison(obj, label_top_n = 5)
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_boxplot geom_text facet_wrap labs
#'   theme_minimal theme scale_fill_viridis_d element_text coord_flip
#' @importFrom dplyr filter mutate arrange desc slice_head left_join case_when
#'   distinct pull select
#' @eval AlphaVaR:::av_doc_plot_info("comparison")
#' @export
av_plot_comparison <- function(obj, label_top_n = 10,
                               plot_type = c("boxplot", "ridges"),
                               sig_threshold = 0.05, comparison_name = NULL) {
  validate_AlphaVarSet(obj)
  plot_type <- rlang::arg_match(plot_type)

  if (is.null(obj$stats$comparisons) || length(obj$stats$comparisons) == 0) {
    stop("No comparison statistics found. Run av_compare_groups() first.")
  }

  if (is.null(comparison_name)) {
    comparison_name <- names(obj$stats$comparisons)[1]
  }

  comp_result <- obj$stats$comparisons[[comparison_name]]
  if (is.null(comp_result) || is.null(comp_result$results_tidy) ||
      nrow(comp_result$results_tidy) == 0) {
    stop(
      "No comparison results found for '", comparison_name,
      "'. Available: ",
      paste(names(obj$stats$comparisons), collapse = ", "),
      ". Run av_compare_groups() first."
    )
  }

  params <- comp_result$params
  tidy <- comp_result$results_tidy
  if (!"significance_stars" %in% names(tidy)) {
    stop("Comparison '", comparison_name,
         "' is missing the 'significance_stars' column. ",
         "Recompute with av_compare_groups().")
  }
  group_by_col <- params$group_by
  compare_by_col <- params$compare_by
  abs_score <- params$abs_score
  groups <- params$groups

  item_sig <- tidy |>
    dplyr::group_by(item) |>
    dplyr::summarise(
      best_p_adj = min(p_adj, na.rm = TRUE),
      best_diff = max(abs(median_diff), na.rm = TRUE),
      best_stars = significance_stars[which.min(p_adj)],
      .groups = "drop"
    ) |>
    dplyr::arrange(best_p_adj, dplyr::desc(best_diff))

  top_items <- item_sig |>
    dplyr::filter(best_p_adj < sig_threshold) |>
    dplyr::slice_head(n = label_top_n)

  # Fall back to top items by diff if none are significant
  items_to_plot <- if (nrow(top_items) > 0) {
    top_items$item
  } else {
    utils::head(item_sig$item, label_top_n)
  }

  score_col <- if (!is.null(params$score_col)) params$score_col else get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  axis_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  plot_dat <- obj$data |>
    dplyr::filter(.data[[compare_by_col]] %in% items_to_plot) |>
    dplyr::mutate(
      .score_val = .data[[score_col]],
      val = if (abs_score) abs(.score_val) else .score_val,
      group = .data[[group_by_col]],
      item = .data[[compare_by_col]]
    )

  n_before <- nrow(plot_dat)
  plot_dat <- plot_dat |>
    dplyr::filter(!is.na(group), !is.na(item))
  n_dropped <- n_before - nrow(plot_dat)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "av_plot_comparison: dropped %d of %d rows with NA in '%s' or '%s'.",
      n_dropped, n_before, group_by_col, compare_by_col
    ))
  }

  sig_lookup <- item_sig |>
    dplyr::filter(item %in% items_to_plot) |>
    dplyr::select(item, sig_label = best_stars)

  plot_dat <- plot_dat |>
    dplyr::left_join(sig_lookup, by = "item") |>
    dplyr::mutate(
      sig_label = ifelse(is.na(sig_label), "ns", sig_label),
      item_label = paste0(item, " (", sig_label, ")")
    )

  item_order <- item_sig |>
    dplyr::filter(item %in% items_to_plot) |>
    dplyr::arrange(best_diff) |>
    dplyr::pull(item)

  plot_dat$item_label <- factor(
    plot_dat$item_label,
    levels = paste0(item_order, " (",
                    vapply(item_order, function(i) {
                      lbl <- sig_lookup$sig_label[sig_lookup$item == i]
                      if (length(lbl) == 0) "ns" else lbl
                    }, character(1)), ")")
  )

  subtitle_text <- paste(groups, collapse = " vs ")
  subtitle_text <- paste0(subtitle_text, " | Method: ", comp_result$method)

  caption_text <- NULL
  dropped <- comp_result$dropped_groups
  if (length(dropped) > 0) {
    n_items_dropped <- length(dropped)
    caption_text <- paste0(
      "Note: ", n_items_dropped, " item(s) had groups excluded due to n < ",
      params$min_n, "."
    )
  }

  if (plot_type == "boxplot") {
    p <- ggplot2::ggplot(plot_dat,
                         ggplot2::aes(x = item_label, y = val, fill = group)) +
      ggplot2::geom_boxplot(alpha = 0.8, outlier.size = 0.5) +
      ggplot2::scale_fill_viridis_d(option = "plasma", begin = 0.2, end = 0.8) +
      ggplot2::coord_flip() +
      ggplot2::labs(
        title = "Differential Score Comparison",
        subtitle = subtitle_text,
        x = NULL,
        y = axis_label,
        fill = "Group",
        caption = caption_text
      ) +
      av_theme_alpha() +
      ggplot2::theme(
        axis.text.y = ggplot2::element_text(size = 9)
      )
  } else {
    p <- ggplot2::ggplot(plot_dat,
                         ggplot2::aes(x = val, y = item_label, fill = group)) +
      ggridges::geom_density_ridges(alpha = 0.7, scale = 1.5) +
      ggplot2::scale_fill_viridis_d(option = "plasma", begin = 0.2, end = 0.8) +
      ggplot2::labs(
        title = "Differential Score Distributions",
        subtitle = subtitle_text,
        x = axis_label,
        y = NULL,
        fill = "Group",
        caption = caption_text
      ) +
      av_theme_alpha()
  }

  p
}


#' Plot Target vs Background Score Distribution
#'
#' Generic plot showing variant scores from a target group versus the
#' background (all other variants). Target membership is defined by either a
#' logical column (e.g., \code{is_HAR}) or a value match on a categorical
#' column (e.g., \code{gene_name == "FOXP2"}) — the same logic as
#' \code{av_compare_target()}.
#'
#' Underlies \code{av_plot_prioritization()} (logical region columns) and
#' \code{av_plot_gene_vs_background()} (gene match). Use directly for any
#' other target partition. Reads the cached comparison from
#' \code{obj$stats$target_comparisons[[<key>]]}; hard-errors if missing.
#'
#' @param obj An \code{AlphaVarSet} with cached target comparison stats.
#' @param target_col Character. Column name defining target membership.
#' @param target_value Value to match against \code{target_col}. Default
#'   \code{TRUE} for logical columns; for character/factor columns supply the
#'   specific level (e.g., a gene symbol).
#' @param plot_type Character. One of "violin" (default), "ecdf", or "density".
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param show_pvalue Logical. If TRUE (default), displays the cached p-value.
#' @param target_color Color for the target group (default "#E41A1C").
#' @param bg_color Color for the background (default "#377EB8").
#'
#' @return A ggplot object.
#'
#' @importFrom ggplot2 ggplot aes geom_violin geom_boxplot stat_ecdf
#'   geom_density scale_fill_manual scale_color_manual labs theme annotate
#'   element_text
#' @importFrom rlang arg_match
#' @export
#' @examples
#' \dontrun{
#' obj <- av_compare_target(obj, target_col = "is_ROI")
#' av_plot_target_vs_background(obj, target_col = "is_ROI")
#'
#' obj <- av_compare_target(obj, target_col = "gene_name",
#'                          target_value = "FOXP2")
#' av_plot_target_vs_background(obj, target_col = "gene_name",
#'                              target_value = "FOXP2", plot_type = "density")
#' }
av_plot_target_vs_background <- function(obj, target_col, target_value = TRUE,
                                         plot_type = c("violin", "ecdf", "density"),
                                         abs_score = TRUE, show_pvalue = TRUE,
                                         target_color = "#E41A1C",
                                         bg_color = "#377EB8") {
  validate_AlphaVarSet(obj)
  plot_type <- rlang::arg_match(plot_type)

  if (missing(target_col) || !target_col %in% names(obj$data)) {
    stop("Column '", target_col, "' not found in data.")
  }

  col_vec <- obj$data[[target_col]]
  is_logical <- is.logical(col_vec)
  if (is_logical) {
    key <- target_col
    target_label <- target_col
    bg_label <- paste0("Not ", target_col)
  } else {
    key <- paste0(target_col, "=", target_value)
    target_label <- as.character(target_value)
    bg_label <- "Background"
  }

  rc <- obj$stats$target_comparisons[[key]]
  if (is.null(rc)) {
    hint <- if (is_logical) {
      paste0("av_compare_target(obj, target_col = \"", target_col, "\")")
    } else {
      paste0("av_compare_target(obj, target_col = \"", target_col,
             "\", target_value = \"", target_value, "\")")
    }
    stop("No target comparison found for '", key, "'. Run ", hint, " first.")
  }

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  axis_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  dat <- obj$data
  n_before <- nrow(dat)
  dat <- dat[!is.na(dat[[target_col]]) & !is.na(dat[[score_col]]), , drop = FALSE]
  n_dropped <- n_before - nrow(dat)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "av_plot_target_vs_background: dropped %d of %d rows with NA in '%s' or '%s'.",
      n_dropped, n_before, target_col, score_col
    ))
  }

  inside <- if (is_logical) {
    dat[[target_col]]
  } else {
    dat[[target_col]] == target_value
  }
  dat$target_status <- factor(
    ifelse(inside, target_label, bg_label),
    levels = c(bg_label, target_label)
  )
  dat$val <- if (abs_score) abs(dat[[score_col]]) else dat[[score_col]]

  p_val   <- rc$p_value
  med_in  <- rc$median_inside
  med_out <- rc$median_outside
  n_in    <- rc$n_inside
  n_out   <- rc$n_outside

  p_formatted <- if (!is.na(p_val)) {
    if (p_val < 0.001) "p < 0.001" else paste0("p = ", format(p_val, digits = 3))
  } else {
    NA_character_
  }

  subtitle_text <- if (show_pvalue && !is.na(p_val)) {
    paste0("Wilcoxon: ", p_formatted,
           " | Median ", target_label, ": ", med_in,
           " vs ", bg_label, ": ", med_out)
  } else {
    paste0("n ", target_label, ": ", n_in,
           " | n ", bg_label, ": ", n_out)
  }

  colors <- stats::setNames(c(bg_color, target_color),
                            c(bg_label, target_label))

  if (plot_type == "violin") {
    p <- ggplot2::ggplot(dat,
                         ggplot2::aes(x = target_status, y = val,
                                      fill = target_status)) +
      ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
      ggplot2::geom_boxplot(width = 0.15, fill = "white",
                            alpha = 0.8, outlier.size = 0.5) +
      ggplot2::scale_fill_manual(values = colors) +
      ggplot2::labs(
        title = paste0("Score Distribution: ", target_label, " vs ", bg_label),
        subtitle = subtitle_text,
        x = NULL, y = axis_label, fill = NULL
      ) +
      av_theme_alpha() +
      ggplot2::theme(
        legend.position = "none",
        axis.text.x = ggplot2::element_text(size = 11, face = "bold")
      )

    if (show_pvalue && !is.na(p_val) && p_val < 0.05) {
      sig_label <- if (p_val < 0.001) "***" else if (p_val < 0.01) "**" else "*"
      y_max <- max(dat$val, na.rm = TRUE) * 1.05
      # x = 1.5: midpoint between the two categorical x positions (1, 2).
      p <- p + ggplot2::annotate(
        "text", x = 1.5, y = y_max, label = sig_label,
        size = .av_scaled_size(8), fontface = "bold"
      )
    }
    return(p)
  }

  if (plot_type == "ecdf") {
    return(
      ggplot2::ggplot(dat,
                      ggplot2::aes(x = val, color = target_status)) +
        ggplot2::stat_ecdf(geom = "step", linewidth = 1.2) +
        ggplot2::scale_color_manual(values = colors) +
        ggplot2::labs(
          title = paste0("Cumulative Distribution: ",
                         target_label, " vs ", bg_label),
          subtitle = subtitle_text,
          x = axis_label, y = "Cumulative Probability", color = NULL
        ) +
        av_theme_alpha()
    )
  }

  # plot_type == "density"
  p <- ggplot2::ggplot(dat,
                       ggplot2::aes(x = val, fill = target_status)) +
    ggplot2::geom_density(alpha = 0.5, color = NA) +
    ggplot2::scale_fill_manual(values = colors) +
    ggplot2::labs(
      title = paste0("Density: ", target_label, " vs ", bg_label),
      subtitle = subtitle_text,
      x = axis_label, y = "Density", fill = NULL
    ) +
    av_theme_alpha()

  if (show_pvalue && !is.na(p_val)) {
    p <- p + ggplot2::annotate(
      "label", x = Inf, y = Inf, label = p_formatted,
      hjust = 1.1, vjust = 1.5,
      size = .av_scaled_size(4), fontface = "bold",
      fill = "white", alpha = 0.8
    )
  }

  p
}


#' Plot Region Prioritization Analysis
#'
#' Backwards-compatible wrapper around \code{av_plot_target_vs_background()}
#' for logical region columns produced by \code{av_annotate_regions()}.
#' Reads cached statistics from \code{$stats$target_comparisons[[region_col]]}.
#' Run \code{av_compare_regions()} first.
#'
#' @param obj An \code{AlphaVarSet} object with a logical region column.
#' @param region_col Character. Name of the logical column indicating region
#'   membership (e.g., "is_ROI"). Required.
#' @param plot_type Character. One of "violin" (default) or "ecdf".
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param show_pvalue Logical. If TRUE (default), displays p-value on plot.
#' @param inside_color Color for variants inside the region (default "#E41A1C").
#' @param outside_color Color for variants outside the region (default "#377EB8").
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' obj <- av_annotate_regions(obj, "ROIs.bed", label = "is_ROI")
#' obj <- av_compare_regions(obj, region_col = "is_ROI")
#' av_plot_prioritization(obj, region_col = "is_ROI")
#' }
#'
#' @eval AlphaVaR:::av_doc_plot_info("prioritization")
#' @export
av_plot_prioritization <- function(obj, region_col,
                                   plot_type = c("violin", "ecdf"),
                                   abs_score = TRUE, show_pvalue = TRUE,
                                   inside_color = "#E41A1C",
                                   outside_color = "#377EB8") {
  validate_AlphaVarSet(obj)
  plot_type <- rlang::arg_match(plot_type)

  if (missing(region_col) || !region_col %in% names(obj$data)) {
    stop("Column '", region_col,
         "' not found in data. Run av_annotate_regions() first.")
  }
  if (!is.logical(obj$data[[region_col]])) {
    stop("Column '", region_col, "' must be a logical (boolean) column.")
  }

  if (is.null(obj$stats$target_comparisons[[region_col]])) {
    stop(
      "No region comparison found for '", region_col,
      "'. Run av_compare_regions(obj, region_col = \"", region_col, "\") first."
    )
  }

  av_plot_target_vs_background(
    obj, target_col = region_col, target_value = TRUE,
    plot_type = plot_type, abs_score = abs_score, show_pvalue = show_pvalue,
    target_color = inside_color, bg_color = outside_color
  )
}


#' Plot Gene Score Distribution vs Locus Background
#'
#' Backwards-compatible wrapper around \code{av_plot_target_vs_background()}
#' that highlights variants assigned to a specific gene against the rest of
#' the dataset.
#'
#' @details
#' The annotation overlaid on the plot is a two-sided Wilcoxon-Mann-Whitney
#' score-shift test comparing the gene's variant scores to the background. The
#' p-value is read from
#' \code{obj$stats$target_comparisons[["gene_name=<gene_name>"]]} and computed
#' via \code{av_compare_target()} if not cached.
#'
#' Wilcoxon was chosen over the previous Fisher threshold-based annotation
#' from \code{av_gene_impact_summary()} for two reasons: (1) it operates on
#' the continuous score distribution and has higher power than dichotomising
#' the scores at any fixed threshold, and (2) it does not introduce a
#' threshold parameter into the visualisation. For a threshold-based
#' enrichment view of all genes, use \code{av_gene_impact_summary()} directly;
#' that table reports Fisher p_adj and OR per gene.
#'
#' @param obj An \code{AlphaVarSet} object with a \code{gene_name} column.
#' @param gene_name Character. The gene to highlight.
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param threshold Deprecated. Ignored. Kept in the signature so existing
#'   call sites do not break; the Wilcoxon annotation does not use a
#'   threshold. Call \code{av_gene_impact_summary(obj, threshold = ...)} for
#'   the threshold-based Fisher view.
#' @param gene_color Color for the gene distribution (default "#E74C3C" red).
#' @param bg_color Color for the background distribution (default "#95A5A6" gray).
#'
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("gene_vs_background")
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_gene_vs_background(obj, gene_name = "NPAS3")
av_plot_gene_vs_background <- function(obj, gene_name, abs_score = TRUE,
                                       threshold = 0.5,
                                       gene_color = "#E74C3C",
                                       bg_color = "#95A5A6") {
  validate_AlphaVarSet(obj)

  if (!"gene_name" %in% names(obj$data)) {
    stop("No 'gene_name' column found in data.")
  }
  if (!gene_name %in% obj$data$gene_name) {
    stop(paste("No variants found for gene:", gene_name))
  }

  key <- paste0("gene_name=", gene_name)
  if (is.null(obj$stats$target_comparisons[[key]])) {
    obj <- av_compare_target(obj, target_col = "gene_name",
                             target_value = gene_name, abs_score = abs_score)
  }

  av_plot_target_vs_background(
    obj, target_col = "gene_name", target_value = gene_name,
    plot_type = "density", abs_score = abs_score, show_pvalue = TRUE,
    target_color = gene_color, bg_color = bg_color
  )
}


#' Plot Enrichment Threshold Sensitivity
#'
#' Re-runs Fisher enrichment at a sequence of quantile-score thresholds and
#' plots the resulting \code{log2(OR)} trajectories per group. Flat trajectories
#' indicate threshold-robust enrichment; steeply rising or falling curves
#' indicate that the enrichment signal depends on where the hit/non-hit cutoff
#' is placed.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param thresholds Numeric vector of quantile-score thresholds to scan
#'   (default \code{seq(0.5, 0.95, 0.05)}).
#' @param group_by Character. Column name to group by (default "output_type").
#' @param top_n Integer or NULL. If supplied, keep only the \code{top_n}
#'   groups with the largest \code{max(abs(log2OR))} across all thresholds.
#'   Default \code{NULL} shows every group.
#'
#' @return A ggplot object.
#'
#' @details
#' Each point is a Fisher's exact test on a 2x2 contingency table (group hits
#' / group non-hits / rest hits / rest non-hits) computed by
#' \code{av_calc_enrichment()} with \code{return_only = TRUE} — calling it in a
#' loop does not mutate \code{obj$stats}. Non-finite \code{log2OR} values
#' (caused by all-zero hit counts at very high thresholds) are dropped from
#' the plot with a warning reporting the row delta.
#'
#' @eval AlphaVaR:::av_doc_plot_info("threshold_scan")
#' @importFrom ggplot2 ggplot aes geom_line geom_point geom_hline
#'   scale_color_viridis_d labs
#' @importFrom dplyr bind_rows group_by summarise arrange desc slice_head pull filter
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_threshold_scan(obj)
#' av_plot_threshold_scan(obj, thresholds = seq(0.6, 0.9, 0.05), top_n = 3)
av_plot_threshold_scan <- function(obj, thresholds = seq(0.5, 0.95, 0.05),
                                   group_by = "output_type", top_n = NULL) {
  # thresholds = seq(0.5, 0.95, 0.05): same minimum as av_calc_enrichment's
  # default (0.5), extended to the rarity end; 10 evenly spaced points cover
  # the percentile band that AlphaGenome quantile_score resolves cleanly.
  validate_AlphaVarSet(obj)

  if (!group_by %in% names(obj$data)) {
    stop(sprintf(
      "Column '%s' not found in data. Available columns: %s",
      group_by, paste(names(obj$data), collapse = ", ")
    ))
  }
  if (!is.numeric(thresholds) || length(thresholds) < 1L) {
    stop("`thresholds` must be a non-empty numeric vector.")
  }

  scan_rows <- lapply(thresholds, function(t) {
    fisher_t <- av_calc_enrichment(obj, group_by = group_by,
                                   threshold = t, return_only = TRUE)
    if (nrow(fisher_t) == 0L) return(NULL)
    fisher_t$threshold <- t
    fisher_t
  })
  scan_df <- dplyr::bind_rows(scan_rows)

  if (nrow(scan_df) == 0L) {
    stop("No enrichment results to plot. Check `group_by` and `thresholds`.")
  }

  n_before <- nrow(scan_df)
  scan_df <- scan_df |>
    dplyr::filter(is.finite(log2OR))
  n_dropped <- n_before - nrow(scan_df)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "Dropped %d of %d trajectory points with non-finite log2OR.",
      n_dropped, n_before
    ))
  }
  if (nrow(scan_df) == 0L) {
    stop("All trajectory points were non-finite. Lower the upper threshold.")
  }

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    keep_groups <- scan_df |>
      dplyr::group_by(group) |>
      dplyr::summarise(max_abs = max(abs(log2OR), na.rm = TRUE),
                       .groups = "drop") |>
      dplyr::arrange(dplyr::desc(max_abs)) |>
      dplyr::slice_head(n = top_n) |>
      dplyr::pull(group)
    scan_df <- scan_df |> dplyr::filter(group %in% keep_groups)
  }

  ggplot2::ggplot(scan_df,
                  ggplot2::aes(x = threshold, y = log2OR, color = group)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    ggplot2::geom_line(linewidth = 0.8, alpha = 0.85) +
    ggplot2::geom_point(size = 1.6, alpha = 0.85) +
    ggplot2::scale_color_viridis_d() +
    ggplot2::labs(
      title = "Enrichment Threshold Sensitivity",
      subtitle = paste0("Grouped by: ", group_by),
      x = "Quantile Threshold",
      y = "log2(OR)",
      color = group_by
    ) +
    av_theme_alpha()
}


#' Drill-Down Plot
#'
#' Restricts an \code{AlphaVarSet} to one level of an outer grouping (e.g.,
#' a single \code{output_type}) and re-plots the data with a finer inner
#' grouping (e.g., \code{biosample_name}). Useful for inspecting the
#' composition of a single high-level category seen in a top-level
#' distribution plot.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param outer_group_by Character. Column that defines the outer level to
#'   filter on (e.g., "output_type").
#' @param outer_value Value to keep in \code{outer_group_by}. All other rows
#'   are dropped before plotting.
#' @param inner_group_by Character. Column to group by in the drill-down plot
#'   (default "biosample_name").
#' @param drilldown Character. Which plot function to dispatch to. One of
#'   "directionality" (default), "ridges", "ranking", "ecdf".
#' @param ... Additional arguments forwarded to the chosen plot function
#'   (e.g., \code{abs_score}, \code{filter_groups}, \code{drop_na}).
#'
#' @return A ggplot object produced by the chosen drill-down plot, with a
#'   caption recording the outer filter and the resulting sample size.
#'
#' @details
#' Only the four distribution plots that share the
#' \code{group_by = "output_type"} signature are accepted as drill-down
#' targets. \code{av_plot_comparison}, \code{av_plot_prioritization}, and
#' \code{av_plot_gene_vs_background} use different targeting columns
#' (comparison results / region_col / gene_name) and are not in the
#' \code{drilldown} switch.
#'
#' @eval AlphaVaR:::av_doc_plot_info("drilldown")
#' @importFrom rlang arg_match
#' @importFrom ggplot2 labs
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_drilldown(obj, outer_group_by = "output_type",
#'                   outer_value = unique(obj$data$output_type)[1],
#'                   drilldown = "directionality")
av_plot_drilldown <- function(obj, outer_group_by, outer_value,
                              inner_group_by = "biosample_name",
                              drilldown = c("directionality", "ridges",
                                            "ranking", "ecdf"),
                              ...) {
  validate_AlphaVarSet(obj)
  drilldown <- rlang::arg_match(drilldown)

  if (missing(outer_group_by) || !outer_group_by %in% names(obj$data)) {
    stop(sprintf(
      "Column '%s' not found in data. Available columns: %s",
      outer_group_by, paste(names(obj$data), collapse = ", ")
    ))
  }
  available <- unique(obj$data[[outer_group_by]])
  if (missing(outer_value) || !outer_value %in% available) {
    stop(sprintf(
      "outer_value '%s' not found in column '%s'. Available: %s",
      outer_value, outer_group_by, paste(available, collapse = ", ")
    ))
  }

  # Inline filter rather than av_subset(): the drilled-down object is
  # transient (only fed into the plot dispatch below), so filter_history
  # bookkeeping is not needed and avoids rlang quasi-quotation gymnastics.
  obj_sub <- obj
  keep_mask <- !is.na(obj$data[[outer_group_by]]) &
    obj$data[[outer_group_by]] == outer_value
  obj_sub$data <- obj$data[keep_mask, , drop = FALSE]
  obj_sub$stats <- list()

  if (nrow(obj_sub$data) == 0L) {
    stop(sprintf(
      "No rows remain after filtering %s == %s.", outer_group_by, outer_value
    ))
  }

  plot_fun <- switch(
    drilldown,
    directionality = av_plot_directionality,
    ridges         = av_plot_ridges,
    ranking        = av_plot_ranking,
    ecdf           = av_plot_ecdf
  )

  p <- plot_fun(obj_sub, group_by = inner_group_by, ...)
  p + ggplot2::labs(
    caption = sprintf("Drill-down: %s == %s (n = %d)",
                      outer_group_by, outer_value, nrow(obj_sub$data))
  )
}
