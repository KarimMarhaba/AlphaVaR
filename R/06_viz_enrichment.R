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
#' @importFrom ggrepel geom_text_repel
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores.csv", package = "AlphaVaR")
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
  
  # 2. Classify for coloring
  plot_dat <- res %>%
    dplyr::mutate(
      class = dplyr::case_when(
        !is.null(highlight) & group %in% highlight ~ "Highlighted",
        p_adj < fdr_threshold & log2OR > 1 ~ "Enriched",
        p_adj < fdr_threshold & log2OR < -1 ~ "Depleted",
        TRUE ~ "NS"
      ),
      is_highlighted = !is.null(highlight) & group %in% highlight
    )
  
  # Determine label set
  if (!is.null(highlight)) {
    # Label highlighted groups
    label_dat <- plot_dat %>% dplyr::filter(is_highlighted)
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
  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = log2OR, y = neg_log10_fdr)) +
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
      size = "N Variants"
    ) +
    ggplot2::theme_minimal()
  
  # Add subtitle if highlighting

if (!is.null(highlight)) {
    p <- p + ggplot2::labs(subtitle = paste("Highlighted:", paste(highlight, collapse = ", ")))
  }
  
  p
}