#' AlphaVariantR Utilities
#' 
#' Common utility functions and imports.
#'
#' @name imports
#' @keywords internal
#' @importFrom dplyr %>%
#' @importFrom ragg agg_png
#' @importFrom plotly ggplotly plotly_empty renderPlotly layout
#' @importFrom utils head modifyList
NULL


#' AlphaVaR Publication Theme
#'
#' Centralized ggplot2 theme for all \code{av_plot_*} functions.
#' Ensures consistent, publication-ready styling across the package
#' (high-contrast black text, clean grids, bold titles).
#'
#' Scaling is controlled via the R option \code{av_scale_factor}
#' (set by \code{render_av_plot()} in Shiny). Outside Shiny the option
#' defaults to 1.0, so reports and console use remain unaffected.
#' The explicit \code{scale_factor} parameter is kept for backward
#' compatibility but is overridden when the option is set.
#'
#' @param base_size Numeric. Base font size (default 13).
#' @param base_family Character. Font family (default "sans", maps to Arial/Helvetica).
#' @param scale_factor Numeric. Legacy scaling multiplier (default 1).
#'   Ignored when the \code{av_scale_factor} option is set.
#' @return A \code{ggplot2::theme} object.
#' @export
#' @importFrom ggplot2 theme_minimal theme element_text element_line
#'   element_blank margin unit
av_theme_alpha <- function(base_size = 13, base_family = "sans", scale_factor = 1) {
  # Option takes precedence over explicit parameter (Context Pattern)
  sf <- getOption("av_scale_factor", default = scale_factor)

  # Apply scale_factor to base_size for proportional scaling
  s <- base_size * sf
  m <- round(10 * sf)  # margin scaling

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
      # --- Facet spacing: minimum 4pt, scales up to 8pt ---
      panel.spacing       = ggplot2::unit(4 + 4 * sf, "pt"),
      # --- Legend: scaled key size & spacing ---
      legend.position     = "bottom",
      legend.key.size     = ggplot2::unit(s * 1.2, "pt"),
      legend.spacing.y    = ggplot2::unit(m * 0.5, "pt"),
      # --- Spacing: scaled margins ---
      plot.margin         = ggplot2::margin(m, m, m, m)
    )
}


# ===========================================================================
# Internal Helper: Context-Aware Label Scaling
# ===========================================================================

#' Scale a text size by the active \code{av_scale_factor} option
#'
#' Used inside \code{geom_text()}, \code{geom_label()}, and
#' \code{ggplot2::annotate()} to keep label sizes proportional to the
#' rendering context (Shiny container width vs. static report).
#'
#' @param base Numeric. The "design-time" size (default 3).
#' @return Numeric. \code{base * getOption("av_scale_factor", 1)}.
#' @keywords internal
.av_scaled_size <- function(base = 3) {
  base * getOption("av_scale_factor", default = 1)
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
#' @export
#' @keywords internal
.av_estimate_height <- function(obj, base_height = 450L, per_element = 120L,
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
#' For new-contract objects this is one of \code{"quantile_score"} or
#' \code{"raw_score"}.
#'
#' @param obj An AlphaVarSet object.
#' @return Character: the column name to use for score calculations.
#' @keywords internal
get_sc <- function(obj) {
  active <- obj$meta$active_score
  if (is.null(active) || !nzchar(active)) {
    rlang::abort(
      "AlphaVarSet has no meta$active_score. Construct via av_import_csv() or AlphaVarSet()."
    )
  }
  active
}


# ===========================================================================
# Shiny Render Wrappers: Context-Aware Scaling Engine
# ===========================================================================

#' Render a ggplot with Context-Aware Scaling (Shiny only)
#'
#' Drop-in replacement for \code{shiny::renderPlot()} that automatically
#' detects container width, computes a scale factor, and injects it via
#' \code{withr::with_options()} so that \code{av_theme_alpha()} and
#' \code{.av_scaled_size()} respond without any signature changes.
#'
#' @param output_id Character. The Shiny output id (e.g. \code{"dashboard_interval"}).
#'   Used to query \code{session$clientData} for the rendered width.
#' @param expr An expression producing a ggplot object. Captured via
#'   \code{substitute()}; evaluated inside the scoped options context.
#' @param height Height specification. Either a fixed integer (pixels),
#'   a function returning an integer (for reactive/dynamic height), or
#'   \code{NULL} for the default of 500px.
#' @return A \code{shiny::renderPlot()} output.
#' @export
#' @keywords internal
render_av_plot <- function(output_id, expr, height = NULL) {
  expr_q <- substitute(expr)
  caller_env <- parent.frame()

  height_val <- if (is.function(height)) {
    height
  } else if (is.numeric(height)) {
    as.integer(height)
  } else {
    500L
  }

  shiny::renderPlot(
    {
      session <- shiny::getDefaultReactiveDomain()
      w <- if (!is.null(session)) {
        session$clientData[[paste0("output_", output_id, "_width")]]
      } else {
        NULL
      }
      sf <- if (is.null(w) || w == 0) 0.85 else min(1, w / 1000)

      withr::with_options(
        list(av_scale_factor = sf),
        eval(expr_q, envir = caller_env)
      )
    },
    height = height_val,
    res = 144
  )
}


#' Render a plotly with Context-Aware Scaling (Shiny only)
#'
#' Drop-in replacement for \code{plotly::renderPlotly()} that injects the
#' \code{av_scale_factor} option before evaluating the expression.
#'
#' @param output_id Character. The Shiny output id.
#' @param expr An expression producing a plotly object.
#' @return A \code{plotly::renderPlotly()} output.
#' @export
#' @keywords internal
render_av_plotly <- function(output_id, expr) {
  expr_q <- substitute(expr)
  caller_env <- parent.frame()

  plotly::renderPlotly({
    session <- shiny::getDefaultReactiveDomain()
    w <- if (!is.null(session)) {
      session$clientData[[paste0("output_", output_id, "_width")]]
    } else {
      NULL
    }
    sf <- if (is.null(w) || w == 0) 0.85 else min(1, w / 1000)

    withr::with_options(
      list(av_scale_factor = sf),
      eval(expr_q, envir = caller_env)
    )
  })
}


# ── Plotly-Bridge: expression() → HTML axis labels ───────────────────────────

# Internal lookup: deparsed R expression → HTML equivalent
# Keys must match deparse(label[[1]]) for expression objects
.av_axis_label_map <- list(

  "-log[10](p[adj])" = "-log<sub>10</sub>(p<sub>adj</sub>)"

)


#' Finalize a ggplot for plotly rendering with mathematical axis labels
#'
#' Converts a ggplot to a plotly object and replaces any \code{expression()}
#' axis labels with their HTML equivalents using an internal lookup table.
#' This ensures mathematical notation renders correctly in both static (PDF)
#' and interactive (Shiny/plotly) contexts.
#'
#' @param p A \code{ggplot} object.
#' @param tooltip Character vector of aesthetics for plotly tooltips
#'   (default \code{"text"}).
#' @return A \code{plotly} object with HTML-formatted axis labels.
#' @export
#' @keywords internal
av_finalize_plotly <- function(p, tooltip = "text") {
  # Convert ggplot → plotly

  pp <- plotly::ggplotly(p, tooltip = tooltip)

  # Helper: resolve a ggplot label to an HTML override (or NULL)
  .resolve_label <- function(label) {
    if (is.null(label)) return(NULL)
    key <- if (is.expression(label)) deparse(label[[1]]) else as.character(label)
    .av_axis_label_map[[key]]
  }

  html_x <- .resolve_label(p$labels$x)
  html_y <- .resolve_label(p$labels$y)

  if (!is.null(html_x)) {
    pp <- plotly::layout(pp, xaxis = list(title = list(text = html_x)))
  }
  if (!is.null(html_y)) {
    pp <- plotly::layout(pp, yaxis = list(title = list(text = html_y)))
  }

  pp
}