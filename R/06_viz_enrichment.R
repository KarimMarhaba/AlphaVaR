#' Plot Enrichment Volcano
#'
#' Visualizes Fisher's Exact Test results (Log2 Odds Ratio vs -Log10 FDR).
#' Requires \code{av_calc_enrichment()} to be run first.
#'
#' @param obj An \code{AlphaVarSet} object with computed stats.
#' @param label_top_n Number of top hits to label (default 10).
#' @param highlight Character vector of group names to highlight (optional).
#'   When provided, these groups are shown in a distinct color and labeled.
#' @param highlight_color Color for highlighted points (default "#FF6600").
#' @param fdr_threshold FDR cutoff for significance coloring (default 0.05).
#'
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("volcano")
#' @importFrom ggrepel geom_text_repel
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' av_plot_volcano(obj, label_top_n = 5)
av_plot_volcano <- function(obj, label_top_n = 10, highlight = NULL, 
                            highlight_color = "#FF6600", fdr_threshold = 0.05) {
  validate_AlphaVarSet(obj)
  
  # 1. Check if stats exist
  if (is.null(obj$stats$enrichment)) {
    stop("No enrichment statistics found. Please run av_calc_enrichment() first.")
  }
  
  res <- obj$stats$enrichment
  params <- obj$stats$params
  
  # Determine score mode label
  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  
  # 2. Classify for coloring and add hover text
  plot_dat <- res |>
    dplyr::mutate(
      class = dplyr::case_when(
        !is.null(highlight) & group %in% highlight ~ "Highlighted",
        p_adj < fdr_threshold & log2OR > 1 ~ "Enriched",
        p_adj < fdr_threshold & log2OR < -1 ~ "Depleted",
        TRUE ~ "NS"
      ),
      is_highlighted = !is.null(highlight) & group %in% highlight,
      # Hover text for plotly
      hover_text = paste0(
        group, "\n",
        "Log2 OR: ", round(log2OR, 2), "\n",
        "FDR: ", format(p_adj, digits = 3, scientific = TRUE), "\n",
        "N variants: ", n_obs
      )
    )
  
  # Determine label set
  if (!is.null(highlight)) {
    # Label highlighted groups
    label_dat <- plot_dat |> dplyr::filter(is_highlighted)
  } else {
    # Default: label top N by significance
    label_dat <- head(plot_dat, label_top_n)
  }
  
  # 3. Define colors
  color_values <- c(
    "Highlighted" = highlight_color,
    "Enriched" = "#B22222",
    "Depleted" = "#4682B4",
    "NS" = "grey80"
  )
  
  # 4. Plot
  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = log2OR, y = neg_log10_fdr, text = hover_text)) +
    ggplot2::geom_point(
      ggplot2::aes(color = class, size = n_obs, alpha = ifelse(is_highlighted, 1, 0.6))
    ) +
    ggrepel::geom_text_repel(
      data = label_dat, 
      ggplot2::aes(label = group), 
      size = 3,
      max.overlaps = 20,
      fontface = "bold"
    ) +
    ggplot2::scale_color_manual(values = color_values) +
    ggplot2::scale_alpha_identity() +
    ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dashed", alpha = 0.4) +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.4) +
    ggplot2::labs(
      title = paste0("Enrichment Volcano (Threshold: ", params$threshold, ")"),
      x = "Log2 Odds Ratio",
      y = "-Log10 FDR",
      color = "Status",
      size = "N Variants",
      caption = paste0("Metric: ", score_mode)
    ) +
    ggplot2::theme_minimal()
  
  # Add subtitle if highlighting
  if (!is.null(highlight)) {
    p <- p + ggplot2::labs(subtitle = paste("Highlighted:", paste(highlight, collapse = ", ")))
  }
  
  p
}


#' Plot Hybrid Score Comparison (Quantile vs Raw)
#'
#' Creates a scatterplot comparing quantile scores (Y-axis) against raw scores
#' (X-axis). This reveals "super-extreme" variants that are compressed at the
#' quantile cap (±0.99999) but have varying magnitudes in raw score space.
#'
#' @param obj An \code{AlphaVarSet} object with both \code{score} (quantile) and
#'   \code{raw_score} columns.
#' @param color_by Column name for coloring points (default NULL for no coloring).
#' @param highlight_extreme Logical. If TRUE (default), highlights points at
#'   quantile saturation (|score| > 0.99).
#' @param extreme_color Color for extreme quantile variants (default "#E41A1C").
#' @param max_points Maximum points to plot (default 10000). Samples if exceeded.
#'
#' @return A ggplot object.
#'
#' @details
#' The quantile score from AlphaGenome saturates at ±0.999990, making it
#' impossible to distinguish between "strong" and "catastrophic" variants.
#' The raw score (log-fold-change) is unbounded and reveals the true magnitude.
#'
#' This plot is essential for identifying high-impact variants that are
#' "hidden" in the saturated region of the quantile distribution.
#'
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' av_plot_score_hybrid(obj)
#' av_plot_score_hybrid(obj, color_by = "modality")
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_hex geom_vline geom_hline
#'   scale_color_viridis_d scale_fill_viridis_c labs theme_minimal annotate
#' @eval AlphaVaR:::av_doc_plot_info("score_hybrid")
#' @export
av_plot_score_hybrid <- function(obj, color_by = NULL, highlight_extreme = TRUE,
                                  extreme_color = "#E41A1C", max_points = 10000) {
  validate_AlphaVarSet(obj)
  
  dat <- obj$data
  
  # Check that both score types exist
  if (!"raw_score" %in% names(dat)) {
    stop(
      "Cannot create hybrid plot: 'raw_score' column not found in data.\n",
      "This plot requires both 'score' (quantile) and 'raw_score' columns."
    )
  }
  
  if (!"score" %in% names(dat)) {
    stop("Cannot create hybrid plot: 'score' (quantile) column not found in data.")
  }
  
  # Prepare data
  plot_dat <- dat |>
    dplyr::filter(!is.na(score), !is.na(raw_score)) |>
    dplyr::mutate(
      is_extreme = abs(score) > 0.99
    )
  
  # Sample if too many points
  n_total <- nrow(plot_dat)
  sampled <- FALSE
  if (n_total > max_points) {
    set.seed(42)
    plot_dat <- plot_dat[sample(seq_len(n_total), max_points), ]
    sampled <- TRUE
  }
  
  # Count extremes for subtitle
  n_extreme <- sum(plot_dat$is_extreme)
  pct_extreme <- round(100 * n_extreme / nrow(plot_dat), 1)
  
  # Base plot
  if (!is.null(color_by) && color_by %in% names(plot_dat)) {
    # Colored by grouping variable
    p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = score)) +
      ggplot2::geom_point(
        ggplot2::aes(color = .data[[color_by]]),
        alpha = 0.6, size = 1
      ) +
      ggplot2::scale_color_viridis_d()
  } else {
    # Use hex binning for density if no color_by
    if (nrow(plot_dat) > 1000) {
      p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = score)) +
        ggplot2::geom_hex(bins = 50) +
        ggplot2::scale_fill_viridis_c(name = "Count", option = "plasma")
    } else {
      p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = score)) +
        ggplot2::geom_point(alpha = 0.5, size = 1.5, color = "steelblue")
    }
  }
  
  # Add reference lines at saturation thresholds
  p <- p +
    ggplot2::geom_hline(yintercept = c(-0.99, 0.99), linetype = "dashed", 
                        color = extreme_color, alpha = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.3)
  
  # Highlight extreme variants if requested
  if (highlight_extreme && n_extreme > 0) {
    extreme_dat <- plot_dat |> dplyr::filter(is_extreme)
    p <- p +
      ggplot2::geom_point(
        data = extreme_dat,
        ggplot2::aes(x = raw_score, y = score),
        color = extreme_color, alpha = 0.7, size = 1.2, shape = 1
      )
  }
  
  # Labels and theme
  sample_note <- if (sampled) paste0(" | Showing ", scales::comma(max_points), " of ", scales::comma(n_total)) else ""
  
  p <- p +
    ggplot2::labs(
      title = "Hybrid Score Comparison: Quantile vs Raw",
      subtitle = paste0(
        "Extreme (|quantile| > 0.99): ", n_extreme, " variants (", pct_extreme, "%)",
        " | Dashed lines = saturation threshold",
        sample_note
      ),
      x = "Raw Score (Effect Magnitude)",
      y = "Quantile Score (Rank-based)"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "right"
    )
  
  p
}