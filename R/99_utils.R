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
#' All aesthetic elements (text sizes, margins, legend key size) scale
#' proportionally via \code{scale_factor}, enabling responsive rendering
#' in Shiny without breaking the "AlphaVaR Look".
#'
#' @param base_size Numeric. Base font size (default 13).
#' @param base_family Character. Font family (default "sans", maps to Arial/Helvetica).
#' @param scale_factor Numeric. Global scaling multiplier (default 1).
#'   Values < 1 shrink all elements proportionally for narrow containers.
#' @return A \code{ggplot2::theme} object.
#' @export
#' @importFrom ggplot2 theme_minimal theme element_text element_line
#'   element_blank margin unit
av_theme_alpha <- function(base_size = 13, base_family = "sans", scale_factor = 1) {
  # Apply scale_factor to base_size for proportional scaling
  s <- base_size * scale_factor
  m <- round(10 * scale_factor)  # margin scaling

  ggplot2::theme_minimal(base_size = s, base_family = base_family) +
    ggplot2::theme(
      # --- Text: high-contrast black, scaled ---
      text                = ggplot2::element_text(color = "#000000"),
      axis.text           = ggplot2::element_text(color = "#000000", size = s - 1),
      axis.title          = ggplot2::element_text(color = "#000000", size = s, face = "plain"),
      plot.title          = ggplot2::element_text(face = "bold", size = s + 2, color = "#000000"),
      plot.subtitle       = ggplot2::element_text(color = "grey30", size = s - 1),
      plot.caption        = ggplot2::element_text(color = "grey40", size = s - 3),
      legend.title        = ggplot2::element_text(face = "bold", size = s - 1),
      legend.text         = ggplot2::element_text(size = s - 2),
      strip.text          = ggplot2::element_text(face = "bold", size = s - 1, color = "#000000"),
      # --- Grids: light major, no minor ---
      panel.grid.major    = ggplot2::element_line(color = "#eeeeee", linewidth = 0.4),
      panel.grid.minor    = ggplot2::element_blank(),
      # --- Legend: scaled key size ---
      legend.position     = "bottom",
      legend.key.size     = ggplot2::unit(s * 1.2, "pt"),
      # --- Spacing: scaled margins ---
      plot.margin         = ggplot2::margin(m, m, m, m)
    )
}


# ===========================================================================
# Internal Helper: Data-Driven Height Estimation
# ===========================================================================

#' Estimate Required Plot Height Based on Data Density
#'
#' Calculates the pixel height a plot needs based on the number of
#' tracks (e.g., modalities, genes) in the data. Used by the Shiny app
#' to set dynamic \code{height} in \code{renderPlot()}.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param base_height Integer. Minimum height in pixels (default 400).
#' @param per_element Integer. Additional pixels per track/element (default 120).
#' @param count_col Character. Column to count unique elements from.
#'   Default \code{"modality"}.
#' @return Integer. Estimated height in pixels.
#' @keywords internal
.av_estimate_height <- function(obj, base_height = 400L, per_element = 120L,
                                count_col = "modality") {
  if (is.null(obj) || !inherits(obj, "AlphaVarSet")) {
    return(as.integer(base_height))
  }

  n_elements <- if (count_col %in% names(obj$data)) {
    dplyr::n_distinct(obj$data[[count_col]], na.rm = TRUE)
  } else {
    0L
  }

  as.integer(base_height + n_elements * per_element)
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