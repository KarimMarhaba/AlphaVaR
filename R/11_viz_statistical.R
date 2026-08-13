#' Prepare data for distribution plots
#'
#' Validates the AlphaVarSet, extracts the active score, builds `val` and
#' `group_var` columns, optionally filters by a user-supplied group list (with
#' a warning on unknown values), and drops NA rows when requested.
#'
#' @keywords internal
#' @noRd
.av_prep_distribution_data <- function(obj, group_by, abs_score = TRUE, filter_groups = NULL, drop_na = TRUE) {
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


#' Factor-order group_var by score median
#'
#' Orders elements with `forcats::fct_reorder()` by the median of `val_col`.
#'
#' @keywords internal
#' @noRd
.av_sort_groups <- function(plot_dat, val_col = "val") {
  plot_dat$group_var <- forcats::fct_reorder(
    plot_dat$group_var, plot_dat[[val_col]], .fun = stats::median
  )
  plot_dat
}


#' Ridge distribution (av_plot_distribution style "ridges")
#'
#' @keywords internal
#' @noRd
#' @importFrom ggplot2 ggplot aes labs scale_fill_viridis_c scale_y_discrete
#' @importFrom ggridges geom_density_ridges_gradient
.av_dist_ridges <- function(obj, abs_score = TRUE, group_by = "output_type", filter_groups = NULL, drop_na = TRUE) {
  plot_dat <- .av_prep_distribution_data(
    obj, group_by = group_by, abs_score = abs_score,
    filter_groups = filter_groups, drop_na = drop_na
  )

  plot_dat <- .av_sort_groups(plot_dat, val_col = "val")

  axis_labels <- .av_n_labels(levels(plot_dat$group_var), table(plot_dat$group_var))

  subtitle_text <- paste0("Grouped by: ", group_by, " (sorted by median)")

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  x_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(x = val, y = group_var, group = group_var,
                 fill = ggplot2::after_stat(x))
  ) +
    # scale = 2.0: ridges overlap ~2 row heights, the ggridges convention that
    # reads as a stacked density without losing per-group shape.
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

#' Ranked boxplots (av_plot_distribution style "boxplots")
#'
#' @keywords internal
#' @noRd
#' @importFrom ggplot2 ggplot aes geom_boxplot geom_jitter geom_hline coord_flip
#' @importFrom ggplot2 scale_fill_viridis_d scale_x_discrete labs theme element_text
#' @importFrom dplyr slice_sample
#' @importFrom rlang arg_match
.av_dist_ranking <- function(obj, abs_score = TRUE, group_by = "output_type",
                             filter_groups = NULL,
                             orientation = c("horizontal", "vertical"),
                             add_jitter = FALSE, drop_na = TRUE) {
  orientation <- rlang::arg_match(orientation)

  plot_dat <- .av_prep_distribution_data(
    obj, group_by = group_by, abs_score = abs_score,
    filter_groups = filter_groups, drop_na = drop_na
  )

  plot_dat <- .av_sort_groups(plot_dat, val_col = "val")

  axis_labels <- .av_n_labels(levels(plot_dat$group_var), table(plot_dat$group_var))

  # The line is drawn on the data actually plotted, so it stops being the global
  # median as soon as filter_groups restricts the panel. Label it accordingly.
  global_med <- stats::median(plot_dat$val, na.rm = TRUE)
  med_label <- if (is.null(filter_groups)) {
    "Red line = Global Median"
  } else {
    "Red line = Median of shown groups"
  }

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
      subtitle = paste0("Grouped by: ", group_by, " | ", med_label),
      x = NULL,
      y = y_label
    ) +
    av_theme_alpha()

  if (add_jitter) {
    # 2000-point cap: beyond this the jitter cloud overplots into a solid mass,
    # so down-sample reproducibly rather than render every point.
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

#' Cumulative distribution (av_plot_distribution style "ecdf")
#'
#' @keywords internal
#' @noRd
#' @importFrom ggplot2 ggplot aes stat_ecdf scale_color_viridis_d
#' @importFrom ggplot2 labs guide_legend
.av_dist_ecdf <- function(obj, abs_score = TRUE, group_by = "output_type",
                          filter_groups = NULL, drop_na = TRUE) {
  plot_dat <- .av_prep_distribution_data(
    obj, group_by = group_by, abs_score = abs_score,
    filter_groups = filter_groups, drop_na = drop_na
  )

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  x_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  n_labels <- .av_n_labels(sort(unique(plot_dat$group_var)), table(plot_dat$group_var))

  # Every legend column is as wide as the longest label, and a key block wider
  # than the device is clipped, not wrapped. 100 characters is roughly one line
  # at the theme's legend size; the key glyph and its gap cost about 5 more.
  # The second term stops long labels from collapsing the legend into a single
  # column many rows deep.
  legend_ncol <- min(4L, max(1L,
                             floor(100 / (max(nchar(n_labels)) + 5)),
                             ceiling(length(n_labels) / 8)))

  # No text aesthetic: stat_ecdf computes y internally; a text aesthetic
  # would create ghost hover points in plotly.
  ggplot2::ggplot(plot_dat, ggplot2::aes(x = val, color = group_var)) +
    ggplot2::stat_ecdf(geom = "step", linewidth = 0.9, alpha = 0.85) +
    ggplot2::scale_color_viridis_d(
      labels = n_labels,
      guide = ggplot2::guide_legend(override.aes = list(linewidth = 2),
                                    ncol = legend_ncol)
    ) +
    ggplot2::labs(
      title = "Cumulative Score Distribution",
      subtitle = paste0("Grouped by: ", group_by),
      x = x_label,
      y = "Cumulative Probability",
      color = group_by
    ) +
    av_theme_alpha() +
    # Title above the keys: beside them it takes width from the key block and
    # pushes the widest column past the device edge.
    ggplot2::theme(legend.title.position = "top",
                   legend.title = ggplot2::element_text(hjust = 0))
}


#' Directionality histogram (av_plot_distribution style "directionality")
#'
#' Signed scores (abs_score forced FALSE) so loss/gain balance is preserved.
#'
#' @keywords internal
#' @noRd
#' @importFrom ggplot2 ggplot aes geom_histogram scale_fill_gradient2 facet_wrap
#' @importFrom ggplot2 labs theme geom_vline scale_y_continuous label_wrap_gen element_text
.av_dist_directionality <- function(obj, group_by = "output_type",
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

  # Counts come from plot_dat, which filter_groups has already reduced: only an
  # unfiltered call may claim the global loss/gain balance.
  n_panels <- length(unique(plot_dat$group_var))
  scope_prefix <- if (!is.null(filter_groups)) {
    "Shown groups: "
  } else if (n_panels > 1L) {
    "Global: "
  } else {
    ""
  }

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"

  strip_labels <- .av_n_labels(
    sort(unique(plot_dat$group_var)), table(plot_dat$group_var), sep = "\n"
  )

  # Facet rows are capped at three: two-line strips plus the bottom guide box
  # consume a fixed share of the figure height, so at more rows the free-y
  # panels collapse and their axis labels overprint each other.
  facet_ncol <- max(1L, min(4L, ceiling(n_panels / 3)))
  sf <- getOption("av_scale_factor", default = 1)

  ggplot2::ggplot(plot_dat, ggplot2::aes(x = .score_val)) +
    # bins = 50: enough resolution to read the loss/gain shoulders without the
    # comb artefacts that finer binning produces on sparse per-facet counts.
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
    ggplot2::facet_wrap(~ group_var, scales = "free_y", ncol = facet_ncol,
                        labeller = ggplot2::labeller(group_var = strip_labels)) +
    ggplot2::scale_y_continuous(n.breaks = 3) +
    ggplot2::labs(
      title = "Effect Directionality",
      subtitle = paste0(scope_prefix,
                        scales::comma(n_loss), " loss (", loss_str, ") | ",
                        scales::comma(n_gain), " gain (", gain_str, ")"),
      x = paste0(score_mode, " (negative = Loss, positive = Gain)"),
      y = "Count"
    ) +
    av_theme_alpha() +
    ggplot2::theme(
      strip.text        = ggplot2::element_text(face = "bold"),
      axis.text         = ggplot2::element_text(size = ggplot2::rel(0.8)),
      # A flat, wide colourbar: the bottom guide box claims a share of the free
      # height that would otherwise go to the panels.
      legend.key.height = ggplot2::unit(8 * sf, "pt"),
      legend.key.width  = ggplot2::unit(72 * sf, "pt")
    )
}


#' Plot Group Comparison (Differential Analysis)
#'
#' Creates a publication-ready visualization of differential effects across
#' groups. Requires \code{av_compare_groups()} to have been run first.
#' Supports both 2-group and multi-group comparisons.
#'
#' @param obj An \code{AlphaVarSet} object with \code{$stats$comparisons} populated.
#' @param label_top_n Integer. Number of top significant items to label (default 10).
#' @param style Character. One of "effect_size" (default, a lollipop forest of
#'   per-item median differences), "boxplots", or "ridges".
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # Item-stratified: each output_type is tested for a T>C vs T>G allele difference.
#' obj <- av_compare_groups(obj, group_by = "variant_id", compare_by = "output_type")
#' head(obj$stats$comparisons[["variant_id_by_output_type"]]$results_tidy, 3)
#'
#' av_plot_comparison(obj, label_top_n = 5)
#' av_plot_comparison(obj, style = "boxplots", label_top_n = 4)
#'
#' # A one-vs-rest sweep carries no item column, so only the forest style applies.
#' obj <- av_calc_shift(obj, group_by = "output_type")
#' av_plot_comparison(obj, comparison_name = "output_type_vs_rest")
#'
#' @importFrom ggplot2 ggplot aes geom_boxplot geom_text facet_wrap labs
#' @importFrom ggplot2 theme_minimal theme scale_fill_viridis_d scale_color_viridis_d element_text
#' @importFrom ggplot2 coord_flip geom_point geom_segment geom_vline
#' @importFrom dplyr filter mutate arrange desc slice_head left_join case_when
#' @importFrom dplyr distinct pull select
#' @eval AlphaVaR:::av_doc_plot_info("comparison")
#' @export
av_plot_comparison <- function(obj, label_top_n = 10,
                               style = c("effect_size", "boxplots", "ridges"),
                               sig_threshold = 0.05, comparison_name = NULL) {
  validate_AlphaVarSet(obj)
  style <- rlang::arg_match(style)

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

  # One-vs-rest comparisons (av_calc_shift sweep / av_compare_target) carry a
  # per-group tidy keyed by `group` with no `item` stratification, so the
  # item-faceted boxplot/ridge paths do not apply. Render the effect_size
  # forest directly from the cached tidy; other styles point elsewhere.
  if (!"item" %in% names(tidy)) {
    if (style != "effect_size") {
      stop(
        "Comparison '", comparison_name, "' is one-vs-rest (no item ",
        "stratification). Only style = \"effect_size\" applies here; use ",
        "av_plot_distribution() for per-group distributions.",
        call. = FALSE
      )
    }
    forest_dat <- dplyr::arrange(tidy, median_diff)
    forest_dat$group <- factor(forest_dat$group, levels = forest_dat$group)
    grp_n <- stats::setNames(forest_dat$n_group, as.character(forest_dat$group))

    return(
      ggplot2::ggplot(forest_dat,
                      ggplot2::aes(x = .data$median_diff, y = .data$group)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
        ggplot2::geom_segment(
          ggplot2::aes(x = 0, xend = .data$median_diff,
                       y = .data$group, yend = .data$group),
          color = "grey70"
        ) +
        ggplot2::geom_point(ggplot2::aes(color = .data$significance_stars), size = 3) +
        ggplot2::geom_text(ggplot2::aes(label = .data$significance_stars),
                           hjust = -0.4, size = .av_scaled_size(3)) +
        ggplot2::scale_color_viridis_d(option = "plasma", begin = 0.2, end = 0.8) +
        ggplot2::scale_y_discrete(labels = .av_n_labels(levels(forest_dat$group), grp_n)) +
        ggplot2::labs(
          title    = "One-vs-Rest Effect Sizes",
          subtitle = comp_result$method,
          x        = "Median difference (group - rest)",
          y        = NULL,
          color    = "Significance"
        ) +
        av_theme_alpha()
    )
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
      n_items_dropped, " item(s) with groups excluded at n < ", params$min_n
    )
  }

  # Counts behind each displayed arm/item: total tracks per group (fill legend)
  # and total tracks per item (forest axis), over the plotted top items.
  group_n <- table(as.character(plot_dat$group))
  item_n  <- table(as.character(plot_dat$item))

  if (style == "effect_size") {
    # Lollipop forest of the per-item effect (max |median difference|) read
    # from the cached tidy; item order and significance stars are reused.
    forest_dat <- item_sig |>
      dplyr::filter(item %in% items_to_plot) |>
      dplyr::mutate(item = factor(item, levels = item_order))

    p <- ggplot2::ggplot(forest_dat,
                         ggplot2::aes(x = best_diff, y = item)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      ggplot2::geom_segment(
        ggplot2::aes(x = 0, xend = best_diff, y = item, yend = item),
        color = "grey70"
      ) +
      ggplot2::geom_point(ggplot2::aes(color = best_stars), size = 3) +
      ggplot2::geom_text(ggplot2::aes(label = best_stars), hjust = -0.4,
                         size = .av_scaled_size(3)) +
      ggplot2::scale_color_viridis_d(option = "plasma", begin = 0.2, end = 0.8) +
      ggplot2::scale_y_discrete(labels = .av_n_labels(levels(forest_dat$item), item_n)) +
      ggplot2::labs(
        title = "Differential Effect Sizes",
        subtitle = subtitle_text,
        x = "Max |median difference|",
        y = NULL,
        color = "Significance",
        caption = caption_text
      ) +
      av_theme_alpha()
  } else if (style == "boxplots") {
    p <- ggplot2::ggplot(plot_dat,
                         ggplot2::aes(x = item_label, y = val, fill = group)) +
      ggplot2::geom_boxplot(alpha = 0.8, outlier.size = 0.5) +
      ggplot2::scale_fill_viridis_d(
        option = "plasma", begin = 0.2, end = 0.8,
        labels = .av_n_labels(names(group_n), group_n)
      ) +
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
      ggplot2::scale_fill_viridis_d(
        option = "plasma", begin = 0.2, end = 0.8,
        labels = .av_n_labels(names(group_n), group_n)
      ) +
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
#' Plot showing variant scores from a target group versus the background (all
#' other variants). Target membership is defined by either a logical column
#' (e.g., \code{is_HAR}) or a value match on a categorical column (e.g.,
#' \code{gene_name == "FOXP2"}), the same logic as \code{av_compare_target()}.
#' Reads the cached comparison from \code{obj$stats$comparisons[[<key>]]} and
#' hard-errors if it is missing. Run \code{av_compare_target()} first.
#'
#' @param obj An \code{AlphaVarSet} with cached target comparison stats.
#' @param target_col Character. Column name defining target membership.
#' @param target_value Value to match against \code{target_col}. Default
#'   \code{TRUE} for logical columns; for character/factor columns supply the
#'   specific element (e.g., a gene symbol).
#' @param style Character. One of "violin" (default), "ecdf", or "density".
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @param show_pvalue Logical. If TRUE (default), displays the cached p-value.
#' @param target_color Color for the target group (default "#E41A1C").
#' @param bg_color Color for the background (default "#377EB8").
#' @param labels Optional named character vector to override the auto-derived
#'   group labels, e.g. \code{c(target = "Inside ROI", background = "Outside")}.
#'   When \code{NULL} (default), labels come from the column: logical columns
#'   give \code{target_col} / "Not \code{target_col}", categorical columns give
#'   \code{target_value} / "Background".
#'
#' @return A ggplot object.
#'
#' @importFrom ggplot2 ggplot aes geom_violin geom_boxplot stat_ecdf
#' @importFrom ggplot2 geom_density scale_fill_manual scale_color_manual labs theme annotate
#' @importFrom ggplot2 element_text
#' @importFrom rlang arg_match
#' @eval AlphaVaR:::av_doc_plot_info("target")
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # gene_name is categorical, so the target is one of its elements: tracks
#' # assigned to BCL11A itself against those of the neighbouring genes.
#' obj <- av_compare_target(obj, target_col = "gene_name", target_value = "BCL11A")
#' obj$stats$comparisons[["gene_name=BCL11A"]]$results_tidy
#'
#' av_plot_target(obj, target_col = "gene_name", target_value = "BCL11A")
#'
#' av_plot_target(obj, target_col = "gene_name", target_value = "BCL11A",
#'                style = "ecdf",
#'                labels = c(target = "BCL11A tracks", background = "Neighbouring genes"))
av_plot_target <- function(obj, target_col, target_value = TRUE,
                           style = c("violin", "ecdf", "density"),
                           abs_score = TRUE, show_pvalue = TRUE,
                           target_color = "#E41A1C",
                           bg_color = "#377EB8",
                           labels = NULL) {
  validate_AlphaVarSet(obj)
  style <- rlang::arg_match(style)

  if (missing(target_col) || !target_col %in% names(obj$data)) {
    stop("Column '", target_col, "' not found in data.")
  }

  col_vec <- obj$data[[target_col]]
  is_logical <- is.logical(col_vec)
  if (is_logical) {
    key <- paste0(target_col, "_vs_rest")
    target_label <- target_col
    bg_label <- paste0("Not ", target_col)
  } else {
    key <- paste0(target_col, "=", target_value)
    target_label <- as.character(target_value)
    bg_label <- "Background"
  }

  if (!is.null(labels)) {
    if (!is.null(labels[["target"]]))     target_label <- labels[["target"]]
    if (!is.null(labels[["background"]])) bg_label     <- labels[["background"]]
  }

  rc <- obj$stats$comparisons[[key]]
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
      "av_plot_target: dropped %d of %d rows with NA in '%s' or '%s'.",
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

  rc_row <- rc$results_tidy
  if (nrow(rc_row) > 0L) {
    p_val   <- rc_row$p_val[1]
    med_in  <- round(rc_row$median_group[1], 3)
    med_out <- round(rc_row$median_rest[1], 3)
    n_in    <- rc_row$n_group[1]
    n_out   <- rc_row$n_rest[1]
  } else {
    # Comparison ran but the element was dropped (n < min_n): plot the
    # distributions without an inferential annotation.
    p_val   <- NA_real_
    med_in  <- NA_real_
    med_out <- NA_real_
    n_in    <- sum(inside, na.rm = TRUE)
    n_out   <- sum(!inside, na.rm = TRUE)
  }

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

  if (style == "violin") {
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

  if (style == "ecdf") {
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

  # density branch (default style)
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


#' Enrichment threshold sweep (av_plot_enrichment style "threshold_scan")
#'
#' Sweeps the hit/non-hit quantile cutoff and traces each group's log2(OR).
#' Uses av_calc_enrichment(return_only = TRUE) so obj$stats is never mutated.
#'
#' @keywords internal
#' @noRd
#' @importFrom ggplot2 ggplot aes geom_line geom_point geom_hline
#' @importFrom ggplot2 scale_color_viridis_d labs
#' @importFrom dplyr bind_rows group_by summarise arrange desc slice_head pull filter
.av_enrich_scan <- function(obj, thresholds = seq(0.5, 0.95, 0.05),
                            group_by = "output_type", top_n = NULL) {
  # Even sweep from 0.5 up to 0.95, the score-aware quantile_score default of
  # av_calc_enrichment; the band covers the percentile range that AlphaGenome
  # quantile_score resolves cleanly.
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
      y = "Log2 Odds Ratio",
      color = group_by
    ) +
    av_theme_alpha()
}


#' Grouped score density (distribution style "density")
#'
#' @keywords internal
#' @noRd
.av_dist_density <- function(obj, group_by, abs_score, filter_groups, drop_na) {
  plot_dat <- .av_prep_distribution_data(obj, group_by, abs_score, filter_groups, drop_na)

  n_labels <- .av_n_labels(sort(unique(plot_dat$group_var)), table(plot_dat$group_var))

  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  x_label <- paste0(score_mode, if (abs_score) " (absolute)" else "")

  ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(x = .data$val, fill = .data$group_var, color = .data$group_var)
  ) +
    ggplot2::geom_density(alpha = 0.4) +
    ggplot2::scale_fill_viridis_d(labels = n_labels) +
    ggplot2::scale_color_viridis_d(labels = n_labels) +
    ggplot2::labs(
      title    = "Score Density",
      subtitle = sprintf("Grouped by: %s", group_by),
      x        = x_label,
      y        = "Density",
      fill     = group_by,
      color    = group_by
    ) +
    av_theme_alpha()
}


#' Raw-vs-quantile calibration scatter (distribution style "calibration")
#'
#' The quantile score saturates near +/-1, so a variant with a catastrophic raw
#' effect can be indistinguishable from a merely strong one on the quantile axis.
#' This joint view exposes that. The quantile axis is bounded; only the raw axis
#' needs outlier handling: "clip" zooms to the central percentile band and pins
#' beyond-range points to the margin with an "x", "pseudolog" keeps every point
#' on a signed pseudo-log10 axis.
#'
#' @keywords internal
#' @noRd
.av_dist_calibration <- function(obj, group_by = "output_type",
                                 outlier_handling = "clip",
                                 clip_probs = c(0.005, 0.995),
                                 max_points = 10000L) {
  validate_AlphaVarSet(obj)
  dat <- obj$data

  if (!all(c("raw_score", "quantile_score") %in% names(dat))) {
    stop(
      "Calibration plot requires both 'raw_score' and 'quantile_score' columns.",
      call. = FALSE
    )
  }

  n_before <- nrow(dat)
  plot_dat <- dat |>
    dplyr::filter(!is.na(.data$raw_score), !is.na(.data$quantile_score))
  if (nrow(plot_dat) == 0L) {
    stop("No rows with both raw_score and quantile_score.", call. = FALSE)
  }
  n_dropped <- n_before - nrow(plot_dat)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "Dropped %d of %d rows with NA in raw_score or quantile_score.",
      n_dropped, n_before
    ))
  }

  # Captured before down-sampling so the caption reports the data range, not the
  # range of the drawn sample.
  raw_range <- range(plot_dat$raw_score, na.rm = TRUE)

  n_total <- nrow(plot_dat)
  sampled <- FALSE
  if (n_total > max_points) {
    plot_dat <- withr::with_seed(42, plot_dat[sample(seq_len(n_total), max_points), ])
    sampled <- TRUE
  }

  has_group <- group_by %in% names(plot_dat)
  if (has_group) {
    # Counts reflect the points actually drawn (post down-sampling); the caption
    # reports the sampling fraction when it applies.
    grp_vals <- as.character(plot_dat[[group_by]])
    n_labels <- .av_n_labels(sort(unique(grp_vals)), table(grp_vals))
    p <- ggplot2::ggplot(
      plot_dat, ggplot2::aes(x = .data$raw_score, y = .data$quantile_score)
    ) +
      ggplot2::geom_point(ggplot2::aes(color = .data[[group_by]]), alpha = 0.6, size = 1) +
      ggplot2::scale_color_viridis_d(name = group_by, labels = n_labels)
  } else if (nrow(plot_dat) > 1000L) {  # >1000 points: hexbin to avoid overplotting
    p <- ggplot2::ggplot(
      plot_dat, ggplot2::aes(x = .data$raw_score, y = .data$quantile_score)
    ) +
      ggplot2::geom_hex(bins = 50) +
      ggplot2::scale_fill_viridis_c(name = "Count", option = "plasma")
  } else {
    p <- ggplot2::ggplot(
      plot_dat, ggplot2::aes(x = .data$raw_score, y = .data$quantile_score)
    ) +
      ggplot2::geom_point(alpha = 0.5, size = 1.5, color = "steelblue")
  }

  # +/-0.99 marks the quantile saturation band; x = 0 marks the no-effect line.
  p <- p +
    ggplot2::geom_hline(yintercept = c(-0.99, 0.99), linetype = "dashed",
                        color = "#E41A1C", alpha = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.3)

  caption <- NULL
  if (outlier_handling == "pseudolog") {
    p <- p + ggplot2::scale_x_continuous(
      transform = scales::pseudo_log_trans(base = 10)
    )
    caption <- "Raw-score axis on signed pseudo-log10 scale"
  } else {
    bounds <- stats::quantile(plot_dat$raw_score, probs = clip_probs, na.rm = TRUE)
    lo <- bounds[[1]]
    hi <- bounds[[2]]
    off <- plot_dat[plot_dat$raw_score < lo | plot_dat$raw_score > hi, , drop = FALSE]
    if (nrow(off) > 0L) {
      off$raw_clamped <- pmin(pmax(off$raw_score, lo), hi)
      p <- p + ggplot2::geom_point(
        data = off,
        ggplot2::aes(x = .data$raw_clamped, y = .data$quantile_score),
        shape = 4, size = 1.4, color = "grey25", alpha = 0.8, inherit.aes = FALSE
      )
      caption <- sprintf(
        "%d plotted track(s) beyond axis (full raw range [%s, %s]) shown as x at the margin",
        nrow(off),
        format(signif(raw_range[1], 5), scientific = FALSE),
        format(signif(raw_range[2], 5), scientific = FALSE)
      )
    }
    p <- p + ggplot2::coord_cartesian(xlim = c(lo, hi))
  }

  if (sampled) {
    note <- sprintf("Showing %s of %s rows",
                    scales::comma(nrow(plot_dat)), scales::comma(n_total))
    caption <- if (is.null(caption)) note else paste(caption, note, sep = " | ")
  }

  p +
    ggplot2::labs(
      title   = "Score Calibration: Raw vs Quantile",
      x       = "Raw Score (Effect Magnitude)",
      y       = "Quantile Score (Rank-based)",
      caption = caption
    ) +
    av_theme_alpha()
}


#' Plot Score Distributions
#'
#' Unified entry point for single-score distribution views over raw
#' \code{obj$data}, stratified by \code{group_by}. \code{style = "density"}
#' overlays per-group densities; \code{"ecdf"} draws cumulative curves;
#' \code{"directionality"} shows the signed loss/gain balance; \code{"ridges"}
#' stacks per-group densities; \code{"boxplots"} ranks groups by median;
#' \code{"calibration"} plots raw against quantile score to expose saturation.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param style One of \code{"density"}, \code{"ecdf"}, \code{"directionality"},
#'   \code{"ridges"}, \code{"boxplots"}, \code{"calibration"}.
#' @param group_by Character. Column to stratify by (default \code{"output_type"}).
#' @param abs_score Logical. Use absolute scores (default \code{TRUE}). Ignored
#'   by \code{"directionality"} (which needs signed scores) and
#'   \code{"calibration"} (which plots both score columns directly).
#' @param filter_groups Optional character vector of groups to keep.
#' @param drop_na Logical. Drop rows with NA group or score (default \code{TRUE}).
#' @param orientation \code{"horizontal"} (default) or \code{"vertical"}, used by
#'   the \code{"boxplots"} style.
#' @param add_jitter Logical. Overlay jittered points on \code{"boxplots"}
#'   (default \code{FALSE}).
#' @param loss_color,gain_color Colours for the \code{"directionality"} diverging
#'   fill.
#' @param outlier_handling For \code{"calibration"}: \code{"clip"} (default,
#'   zoom to the \code{clip_probs} percentile band and pin outliers to the
#'   margin) or \code{"pseudolog"} (signed pseudo-log10 raw axis).
#' @param clip_probs Numeric length-2. Percentile bounds for \code{"clip"}
#'   (default \code{c(0.005, 0.995)}).
#' @param max_points Integer. For \code{"calibration"}, the maximum number of
#'   points to draw; larger inputs are down-sampled reproducibly (default
#'   \code{10000}).
#'
#' @return A \code{ggplot2} object.
#'
#' @eval AlphaVaR:::av_doc_plot_info("distribution")
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_distribution(obj, style = "density")
#' av_plot_distribution(obj, style = "boxplots", group_by = "output_type")
av_plot_distribution <- function(obj,
                                 style = c("density", "ecdf", "directionality",
                                           "ridges", "boxplots", "calibration"),
                                 group_by = "output_type",
                                 abs_score = TRUE,
                                 filter_groups = NULL,
                                 drop_na = TRUE,
                                 orientation = c("horizontal", "vertical"),
                                 add_jitter = FALSE,
                                 loss_color = "#B22222",
                                 gain_color = "#2E8B57",
                                 outlier_handling = c("clip", "pseudolog"),
                                 clip_probs = c(0.005, 0.995),
                                 max_points = 10000L) {
  validate_AlphaVarSet(obj)
  style <- match.arg(style)
  orientation <- match.arg(orientation)
  outlier_handling <- match.arg(outlier_handling)

  switch(style,
    density = .av_dist_density(obj, group_by, abs_score, filter_groups, drop_na),
    ecdf = .av_dist_ecdf(obj, abs_score = abs_score, group_by = group_by,
                         filter_groups = filter_groups, drop_na = drop_na),
    directionality = .av_dist_directionality(obj, group_by = group_by,
                                             filter_groups = filter_groups,
                                             loss_color = loss_color, gain_color = gain_color),
    ridges = .av_dist_ridges(obj, abs_score = abs_score, group_by = group_by,
                             filter_groups = filter_groups, drop_na = drop_na),
    boxplots = .av_dist_ranking(obj, abs_score = abs_score, group_by = group_by,
                                filter_groups = filter_groups, orientation = orientation,
                                add_jitter = add_jitter, drop_na = drop_na),
    calibration = .av_dist_calibration(obj, group_by = group_by,
                                       outlier_handling = outlier_handling,
                                       clip_probs = clip_probs,
                                       max_points = max_points)
  )
}


#' Shared preamble for enrichment plot functions
#'
#' Validates the AlphaVarSet, asserts that enrichment statistics are present,
#' and returns the Fisher results, enrichment parameters, and the active-score
#' label used in plot titles.
#'
#' @keywords internal
#' @noRd
.av_enrich_preamble <- function(obj, key = "enrichment") {
  validate_AlphaVarSet(obj)

  entry <- obj$stats$comparisons[[key]]
  if (is.null(entry)) {
    stop("No enrichment statistics found at key '", key,
         "'. Please run av_calc_enrichment(key = \"", key, "\") first.")
  }
  if (is.null(entry$fisher_tidy)) {
    stop("Entry '", key, "' in obj$stats$comparisons holds no Fisher result. ",
         "It was written by a different av_calc_* function.")
  }

  score_col <- get_sc(obj)
  list(
    res           = entry$fisher_tidy,
    enrich_params = entry$params,
    score_mode    = if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  )
}


#' Enrichment volcano (av_plot_enrichment style "volcano")
#'
#' @keywords internal
#' @noRd
#' @importFrom ggrepel geom_text_repel
.av_enrich_volcano <- function(obj, label_top_n = 15, highlight = NULL,
                               highlight_color = "#FF6600", fdr_threshold = 0.05,
                               key = "enrichment") {
  ctx <- .av_enrich_preamble(obj, key = key)
  res <- ctx$res

  if (nrow(res) < 15) {
    rlang::inform(
      "Fewer than 15 enrichment groups. Consider style = \"bar\" for small group counts."
    )
  }

  if (!is.null(highlight)) {
    missing_hl <- setdiff(highlight, as.character(res$group))
    if (length(missing_hl) > 0) {
      rlang::warn(sprintf(
        "highlight entries not found in enrichment results: %s",
        paste(missing_hl, collapse = ", ")
      ))
    }
  }

  plot_dat <- res |>
    dplyr::mutate(
      class = dplyr::case_when(
        .data$p_adj < fdr_threshold & .data$log2OR > 0 ~ "Enriched",
        .data$p_adj < fdr_threshold & .data$log2OR < 0 ~ "Depleted",
        TRUE ~ "NS"
      ),
      is_highlighted = .data$group %in% highlight,
      point_label = paste0(
        .data$group, "\n(n=", format(.data$n_obs, big.mark = ","), ")"
      ),
      hover_text = paste0(
        .data$group, "\n",
        "Log2 OR: ", round(.data$log2OR, 2), "\n",
        "adj. P: ", format(.data$p_adj, digits = 3, scientific = TRUE), "\n",
        "N entries: ", .data$n_obs
      )
    )

  if (!is.null(highlight)) {
    label_dat <- dplyr::filter(plot_dat, .data$is_highlighted)
  } else {
    # Re-sort locally so labeling does not depend on av_calc_enrichment row order.
    label_dat <- plot_dat |>
      dplyr::arrange(.data$p_adj, dplyr::desc(abs(.data$log2OR))) |>
      utils::head(label_top_n)
  }

  color_values <- c(
    "Enriched" = "#B22222",
    "Depleted" = "#4682B4",
    "NS"       = "grey80"
  )

  p <- ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(x = .data$log2OR, y = .data$neg_log10_fdr, text = .data$hover_text)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(color = .data$class, size = .data$n_obs)
    )

  if (!is.null(highlight) && any(plot_dat$is_highlighted)) {
    p <- p + ggplot2::geom_point(
      data = dplyr::filter(plot_dat, .data$is_highlighted),
      ggplot2::aes(x = .data$log2OR, y = .data$neg_log10_fdr, size = .data$n_obs),
      shape = 21, fill = NA, color = highlight_color, stroke = 1.5,
      show.legend = FALSE
    )
  }

  p <- p +
    ggrepel::geom_text_repel(
      data = label_dat,
      ggplot2::aes(label = .data$point_label),
      size = .av_scaled_size(3),
      max.overlaps = 20,
      force = 2,
      fontface = "bold"
    ) +
    ggplot2::scale_color_manual(values = color_values) +
    # Two-line labels sit beside their point, so the outermost groups need more
    # room than the default 5% expansion before repel pushes them off the panel.
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) +
    ggplot2::geom_hline(
      yintercept = -log10(fdr_threshold),
      linetype = "dashed", alpha = 0.4
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.3) +
    ggplot2::labs(
      title = paste0(
        "Enrichment Volcano Plot (",
        ctx$score_mode, " \u2265 ", ctx$enrich_params$threshold, ")"
      ),
      x = "Log2 Odds Ratio",
      y = expression(-log[10](p[adj])),
      color = "Status",
      size = "N Entries",
      caption = paste0(
        "P-values adjusted via Benjamini-Hochberg | ",
        "Grouped by: ", ctx$enrich_params$group_by
      )
    ) +
    av_theme_alpha()

  if (!is.null(highlight)) {
    p <- p + ggplot2::labs(
      subtitle = paste("Highlighted:", paste(highlight, collapse = ", "))
    )
  }

  p
}


#' Enrichment significance bars (av_plot_enrichment style "bar")
#'
#' @keywords internal
#' @noRd
.av_enrich_bar <- function(obj, fdr_threshold = 0.05, top_n = 20,
                           key = "enrichment") {
  ctx <- .av_enrich_preamble(obj, key = key)

  plot_dat <- ctx$res |>
    dplyr::mutate(
      direction = dplyr::case_when(
        .data$log2OR > 0 ~ "Enriched",
        .data$log2OR < 0 ~ "Depleted",
        TRUE ~ "Neutral"
      ),
      hover_text = paste0(
        .data$group, "\n",
        "Log2 OR: ", round(.data$log2OR, 2), "\n",
        "adj. P: ", format(.data$p_adj, digits = 3, scientific = TRUE), "\n",
        "N entries: ", .data$n_obs
      )
    ) |>
    dplyr::slice_max(.data$neg_log10_fdr, n = top_n, with_ties = FALSE) |>
    dplyr::mutate(
      group = stats::reorder(.data$group, .data$neg_log10_fdr)
    )

  # Same hues as the volcano panel (.av_enrich_volcano): both styles render the
  # same Fisher result, so Enriched must not flip colour between them.
  dir_colors <- c(
    "Enriched" = "#B22222",
    "Depleted" = "#4682B4",
    "Neutral"  = "grey60"
  )
  dir_colors <- dir_colors[names(dir_colors) %in% plot_dat$direction]

  # n_obs is the per-group variant count from av_calc_enrichment, one row per
  # group: surface it on the axis so a Fisher bar is read against its sample size.
  group_n <- stats::setNames(plot_dat$n_obs, as.character(plot_dat$group))

  p <- ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(
      x = .data$neg_log10_fdr, y = .data$group,
      fill = .data$direction, text = .data$hover_text
    )
  ) +
    ggplot2::geom_col(alpha = 0.85, width = 0.7) +
    ggplot2::geom_vline(
      xintercept = -log10(fdr_threshold),
      linetype = "dashed", color = "grey40", linewidth = 0.5
    ) +
    ggplot2::scale_fill_manual(values = dir_colors, name = "Direction") +
    ggplot2::scale_y_discrete(labels = .av_n_labels(levels(plot_dat$group), group_n)) +
    ggplot2::labs(
      title = paste0(
        "Enrichment Significance (",
        ctx$score_mode, " \u2265 ", ctx$enrich_params$threshold, ")"
      ),
      x = expression(-log[10](p[adj])),
      y = NULL,
      caption = paste0(
        "P-values adjusted via Benjamini-Hochberg | ",
        "Dashed line: adj. P = ", fdr_threshold, " | ",
        "Grouped by: ", ctx$enrich_params$group_by
      )
    ) +
    av_theme_alpha() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank()
    )

  p
}


#' Plot Enrichment Results
#'
#' Unified entry point for Fisher's-Exact-Test enrichment visualisations.
#' \code{style = "bar"} ranks groups by significance, \code{"volcano"} plots
#' effect size (Log2 OR) against significance, and \code{"threshold_scan"}
#' sweeps the hit/non-hit quantile cutoff and plots the log2(OR) trajectory per
#' group. The \code{"bar"} and \code{"volcano"} styles read the stored
#' enrichment and require \code{\link{av_calc_enrichment}} to have been run;
#' \code{"threshold_scan"} runs its own enrichment sweep with
#' \code{return_only = TRUE} and does not mutate \code{obj$stats}.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param style One of \code{"bar"}, \code{"volcano"}, \code{"threshold_scan"}.
#' @param group_by Grouping column for the \code{"threshold_scan"} sweep
#'   (default \code{"output_type"}).
#' @param fdr_threshold Adjusted-P cutoff for \code{"bar"}/\code{"volcano"}
#'   significance (default \code{0.05}).
#' @param top_n Maximum number of groups for the \code{"bar"} style
#'   (default \code{20}).
#' @param label_top_n Number of points to label in the \code{"volcano"}
#'   (default \code{15}).
#' @param highlight Character vector of group names to ring and label in the
#'   \code{"volcano"} (optional).
#' @param highlight_color Colour of the volcano highlight ring
#'   (default \code{"#FF6600"}).
#' @param thresholds Numeric vector of quantile thresholds for the
#'   \code{"threshold_scan"} sweep (default \code{seq(0.5, 0.95, 0.05)}).
#' @param scan_top_n Integer or \code{NULL}. For \code{"threshold_scan"}, keep
#'   only the \code{scan_top_n} groups with the largest \code{max(abs(log2OR))}.
#' @param key Slot in \code{obj$stats$comparisons} the \code{"bar"} and
#'   \code{"volcano"} styles read (default \code{"enrichment"}). Must match the
#'   \code{key} passed to \code{\link{av_calc_enrichment}}. Ignored by
#'   \code{"threshold_scan"}, which computes its own sweep.
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{av_calc_enrichment}}
#'
#' @eval AlphaVaR:::av_doc_plot_info("enrichment")
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' av_plot_enrichment(obj, style = "bar")
#' av_plot_enrichment(obj, style = "volcano", label_top_n = 5)
#'
#' # A second enrichment lives under its own key and is plotted through it.
#' obj <- av_calc_enrichment(obj, group_by = "biosample_type",
#'                           key = "enrichment_by_biosample_type")
#' av_plot_enrichment(obj, style = "volcano",
#'                    key = "enrichment_by_biosample_type")
av_plot_enrichment <- function(obj,
                               style           = c("bar", "volcano", "threshold_scan"),
                               group_by        = "output_type",
                               fdr_threshold   = 0.05,
                               top_n           = 20L,
                               label_top_n     = 15L,
                               highlight       = NULL,
                               highlight_color = "#FF6600",
                               thresholds      = seq(0.5, 0.95, 0.05),
                               scan_top_n      = NULL,
                               key             = "enrichment") {
  validate_AlphaVarSet(obj)
  style <- match.arg(style)

  switch(style,
    bar = .av_enrich_bar(obj, fdr_threshold = fdr_threshold, top_n = top_n,
                         key = key),
    volcano = .av_enrich_volcano(obj, label_top_n = label_top_n, highlight = highlight,
                                 highlight_color = highlight_color,
                                 fdr_threshold = fdr_threshold, key = key),
    threshold_scan = .av_enrich_scan(obj, thresholds = thresholds,
                                     group_by = group_by, top_n = scan_top_n)
  )
}
