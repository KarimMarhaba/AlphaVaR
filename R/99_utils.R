#' AlphaVariantR Utilities
#' 
#' Common utility functions and imports.
#'
#' @name imports
#' @keywords internal
#' @importFrom dplyr %>%
#' @importFrom ragg agg_png
#' @importFrom utils head modifyList
NULL


#' AlphaVaR Publication Theme
#'
#' Centralized ggplot2 theme for all \code{av_plot_*} functions.
#' Ensures consistent, publication-ready styling across the package
#' (high-contrast black text, clean grids, bold titles).
#'
#' @param base_size Numeric. Base font size (default 13).
#' @param base_family Character. Font family (default "sans", maps to Arial/Helvetica).
#' @return A \code{ggplot2::theme} object.
#' @keywords internal
#' @importFrom ggplot2 theme_minimal theme element_text element_line
#'   element_blank margin
av_theme_alpha <- function(base_size = 13, base_family = "sans") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      # --- Text: high-contrast black ---
      text                = ggplot2::element_text(color = "#000000"),
      axis.text           = ggplot2::element_text(color = "#000000", size = base_size - 1),
      axis.title          = ggplot2::element_text(color = "#000000", size = base_size, face = "plain"),
      plot.title          = ggplot2::element_text(face = "bold", size = base_size + 2, color = "#000000"),
      plot.subtitle       = ggplot2::element_text(color = "grey30", size = base_size - 1),
      plot.caption        = ggplot2::element_text(color = "grey40", size = base_size - 3),
      legend.title        = ggplot2::element_text(face = "bold", size = base_size - 1),
      legend.text         = ggplot2::element_text(size = base_size - 2),
      strip.text          = ggplot2::element_text(face = "bold", size = base_size - 1, color = "#000000"),
      # --- Grids: light major, no minor ---
      panel.grid.major    = ggplot2::element_line(color = "#eeeeee", linewidth = 0.4),
      panel.grid.minor    = ggplot2::element_blank(),
      # --- Legend ---
      legend.position     = "bottom",
      # --- Spacing ---
      plot.margin         = ggplot2::margin(10, 10, 10, 10)
    )
}

#' Get Active Score Column Name
#'
#' Internal helper that returns the active score column from meta.
#' Falls back to "score" for legacy objects or when not set.
#'
#' @param obj An AlphaVarSet object.
#' @return Character: the column name to use for score calculations.
#' @keywords internal
get_sc <- function(obj) {
  active <- obj$meta$active_score
  if (is.null(active) || !nzchar(active)) {
    return("score")
  }
  return(active)
}