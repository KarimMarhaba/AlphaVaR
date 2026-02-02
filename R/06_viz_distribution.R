#' Plot Score Distributions (Ridge Plot)
#'
#' Creates a ridge plot (joyplot) of variant scores per modality.
#' Automatically sorts modalities by median shift if \code{av_calc_enrichment} was run.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param abs_score Logical. If TRUE (default), uses absolute scores.
#' @return A ggplot object.
#' @importFrom ggplot2 ggplot aes labs theme_minimal geom_vline scale_fill_viridis_c
#' @importFrom ggridges geom_density_ridges_gradient
#' @importFrom dplyr mutate arrange
#' @importFrom forcats fct_reorder
#' @export
av_plot_ridges <- function(obj, abs_score = TRUE) {
  validate_AlphaVarSet(obj)
  
  dat <- obj$data
  
  # Prepare Data
  plot_dat <- dat %>%
    dplyr::mutate(val = if(abs_score) abs(score) else score)
  
  # Sorting Logic: Use Wilcoxon results if available
  subtitle_text <- "Sorted alphabetically"
  
  if (!is.null(obj$stats$wilcoxon)) {
    # Extract order from stats
    order_levels <- obj$stats$wilcoxon %>%
      dplyr::arrange(median_diff) %>%
      dplyr::pull(group)
    
    plot_dat$modality <- factor(plot_dat$modality, levels = order_levels)
    subtitle_text <- "Sorted by median shift (Wilcoxon)"
  }
  
  # Plot
  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = val, y = modality, fill = ggplot2::after_stat(x))) +
    ggridges::geom_density_ridges_gradient(scale = 2.0, rel_min_height = 0.01) +
    ggplot2::scale_fill_viridis_c(name = "Score", option = "magma") +
    ggplot2::labs(
      title = "Score Distributions by Modality",
      subtitle = subtitle_text,
      x = if(abs_score) "Absolute Score" else "Raw Score",
      y = NULL
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "right")
    
  return(p)
}

#' Plot Ranked Boxplots
#'
#' Displays boxplots of scores, sorted by median value or Wilcoxon shift.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param abs_score Logical. Use absolute scores?
#' @return A ggplot object.
#' @export
av_plot_ranking <- function(obj, abs_score = TRUE) {
  validate_AlphaVarSet(obj)
  dat <- obj$data
  
  plot_dat <- dat %>%
    dplyr::mutate(val = if(abs_score) abs(score) else score)
  
  # Default sorting by median if no stats present
  if (!is.null(obj$stats$wilcoxon)) {
    order_levels <- obj$stats$wilcoxon %>% dplyr::arrange(median_diff) %>% dplyr::pull(group)
    plot_dat$modality <- factor(plot_dat$modality, levels = order_levels)
  } else {
    plot_dat$modality <- forcats::fct_reorder(plot_dat$modality, plot_dat$val, .fun = median)
  }
  
  global_med <- median(plot_dat$val, na.rm = TRUE)
  
  ggplot2::ggplot(plot_dat, ggplot2::aes(x = modality, y = val, fill = modality)) +
    ggplot2::geom_boxplot(outlier.size = 0.3, alpha = 0.8, size = 0.4) +
    ggplot2::geom_hline(yintercept = global_med, linetype = "dashed", color = "firebrick") +
    ggplot2::scale_fill_viridis_d(option = "cividis") +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = "Effect Size Ranking",
      subtitle = "Red line = Global Median",
      x = NULL,
      y = if(abs_score) "Absolute Score" else "Raw Score"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "none")
}

#' Plot Cumulative Distribution (ECDF)
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param abs_score Logical.
#' @return A ggplot object.
#' @export
av_plot_ecdf <- function(obj, abs_score = TRUE) {
  validate_AlphaVarSet(obj)
  dat <- obj$data
  
  plot_dat <- dat %>%
    dplyr::mutate(val = if(abs_score) abs(score) else score)
  
  ggplot2::ggplot(plot_dat, ggplot2::aes(x = val, color = modality)) +
    ggplot2::stat_ecdf(geom = "step", linewidth = 0.8, alpha = 0.8) +
    ggplot2::scale_color_viridis_d() +
    ggplot2::labs(
      title = "Cumulative Score Distribution",
      x = if(abs_score) "Absolute Score" else "Raw Score",
      y = "Cumulative Probability",
      color = "Assay"
    ) +
    ggplot2::theme_minimal()
}


#' Plot Score Directionality
#'
#' Creates a visualization of raw scores (not absolute) to show the direction
#' of variant effects (Loss vs Gain). Uses a diverging color scale.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param facet_by Column to facet by (default "modality").
#' @param loss_color Color for loss-of-function effects (default "#B22222" red).
#' @param gain_color Color for gain-of-function effects (default "#2E8B57" green).
#'
#' @return A ggplot object.
#'
#' @details
#' This plot is useful for understanding the balance of activating vs repressing
#' effects in your dataset. Negative scores indicate loss/repression, positive
#' scores indicate gain/activation.
#'
#' @importFrom ggplot2 ggplot aes geom_histogram scale_fill_gradient2 facet_wrap
#'   labs theme_minimal theme geom_vline
#' @export
av_plot_directionality <- function(obj, facet_by = "modality",
                                   loss_color = "#B22222", gain_color = "#2E8B57") {
  validate_AlphaVarSet(obj)
  dat <- obj$data

  # Check facet column exists
  if (!facet_by %in% names(dat)) {
    stop(paste("Column", facet_by, "not found in data."))
  }

  # Calculate summary stats for subtitle
  n_loss <- sum(dat$score < 0, na.rm = TRUE)
  n_gain <- sum(dat$score > 0, na.rm = TRUE)
  pct_loss <- round(100 * n_loss / (n_loss + n_gain), 1)

  ggplot2::ggplot(dat, ggplot2::aes(x = score, fill = score)) +
    ggplot2::geom_histogram(bins = 50, color = "white", linewidth = 0.1) +
    ggplot2::scale_fill_gradient2(
      low = loss_color,
      mid = "grey90",
      high = gain_color,
      midpoint = 0,
      name = "Effect"
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "black", alpha = 0.5) +
    ggplot2::facet_wrap(~ .data[[facet_by]], scales = "free_y") +
    ggplot2::labs(
      title = "Effect Directionality Distribution",
      subtitle = paste0("Loss: ", n_loss, " (", pct_loss, "%) | Gain: ", n_gain,
                        " (", 100 - pct_loss, "%)"),
      x = "Raw Score (negative = Loss, positive = Gain)",
      y = "Count"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = "bottom",
      strip.text = ggplot2::element_text(face = "bold")
    )
}


#' Plot Group Comparison (Differential Analysis)
#'
#' Creates a publication-ready visualization of differential effects between
#' two groups. Requires \code{av_compare_groups()} to have been run first.
#'
#' @param obj An \code{AlphaVarSet} object with \code{$stats$comparison} populated.
#' @param label_top_n Integer. Number of top significant items to label (default 10).
#' @param plot_type Character. One of "boxplot" (default) or "ridges".
#' @param sig_threshold Numeric. P-adjusted threshold for significance (default 0.05).
#'
#' @return A ggplot object.
#'
#' @details
#' The plot shows score distributions side-by-side for the two groups,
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
#' obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")
#' av_plot_comparison(obj, label_top_n = 5)
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_boxplot geom_text facet_wrap labs
#'   theme_minimal theme scale_fill_viridis_d element_text coord_flip
#' @importFrom dplyr filter mutate arrange desc slice_head left_join case_when
#' @export
av_plot_comparison <- function(obj, label_top_n = 10, plot_type = c("boxplot", "ridges"),
                               sig_threshold = 0.05) {
  validate_AlphaVarSet(obj)
  plot_type <- match.arg(plot_type)

  # Check that comparison stats exist
  if (is.null(obj$stats$comparison) || nrow(obj$stats$comparison) == 0) {
    stop("No comparison statistics found. Run av_compare_groups() first.")
  }

  comp <- obj$stats$comparison
  params <- obj$stats$comparison_params

  group_by_col <- params$group_by
  compare_by_col <- params$compare_by
  abs_score <- params$abs_score

  # Get top significant items to highlight
  top_items <- comp |>
    dplyr::filter(p_adj < sig_threshold) |>
    dplyr::arrange(p_adj, dplyr::desc(abs(diff))) |>
    dplyr::slice_head(n = label_top_n)

  # Add significance stars
  top_items <- top_items |>
    dplyr::mutate(
      sig_label = dplyr::case_when(
        p_adj < 0.001 ~ "***",
        p_adj < 0.01 ~ "**",
        p_adj < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    )

  # Prepare data for plotting
  items_to_plot <- if (nrow(top_items) > 0) top_items$item else head(comp$item, label_top_n)

  plot_dat <- obj$data |>
    dplyr::filter(.data[[compare_by_col]] %in% items_to_plot) |>
    dplyr::mutate(
      val = if (abs_score) abs(score) else score,
      group = .data[[group_by_col]],
      item = .data[[compare_by_col]]
    ) |>
    dplyr::filter(!is.na(group), !is.na(item))

  # Merge significance info
  plot_dat <- plot_dat |>
    dplyr::left_join(
      top_items |> dplyr::select(item, sig_label, p_adj),
      by = "item"
    ) |>
    dplyr::mutate(
      sig_label = ifelse(is.na(sig_label), "ns", sig_label),
      item_label = paste0(item, " (", sig_label, ")")
    )

  # Order items by effect size
  item_order <- comp |>
    dplyr::filter(item %in% items_to_plot) |>
    dplyr::arrange(diff) |>
    dplyr::pull(item)

  plot_dat$item_label <- factor(
    plot_dat$item_label,
    levels = paste0(item_order, " (", 
                    sapply(item_order, function(i) {
                      lbl <- top_items$sig_label[top_items$item == i]
                      if (length(lbl) == 0) "ns" else lbl
                    }), ")")
  )

  # Build plot
  groups <- params$groups
  subtitle_text <- paste0(groups[1], " vs ", groups[2])

  if (plot_type == "boxplot") {
    p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = item_label, y = val, fill = group)) +
      ggplot2::geom_boxplot(alpha = 0.8, outlier.size = 0.5) +
      ggplot2::scale_fill_viridis_d(option = "plasma", begin = 0.2, end = 0.8) +
      ggplot2::coord_flip() +
      ggplot2::labs(
        title = "Differential Score Comparison",
        subtitle = subtitle_text,
        x = NULL,
        y = if (abs_score) "Absolute Score" else "Score",
        fill = "Group"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        legend.position = "bottom",
        axis.text.y = ggplot2::element_text(size = 9),
        plot.title = ggplot2::element_text(face = "bold")
      )
  } else {
    # Ridge plot version
    p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = val, y = item_label, fill = group)) +
      ggridges::geom_density_ridges(alpha = 0.7, scale = 1.5) +
      ggplot2::scale_fill_viridis_d(option = "plasma", begin = 0.2, end = 0.8) +
      ggplot2::labs(
        title = "Differential Score Distributions",
        subtitle = subtitle_text,
        x = if (abs_score) "Absolute Score" else "Score",
        y = NULL,
        fill = "Group"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_text(face = "bold")
      )
  }

  p
}