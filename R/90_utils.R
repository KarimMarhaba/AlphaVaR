#' AlphaVariantR Utilities
#'
#' Common utility functions and imports.
#'
#' @name imports
#' @keywords internal
#' @importFrom ragg agg_png
#' @importFrom plotly ggplotly plotly_empty renderPlotly layout
#' @importFrom utils head modifyList
NULL


# Shared palette for evidence-tier visualisations (plots, Shiny badges, reports).
# Kept here so a palette change is a single-file edit.
.av_tier_colors <- c(
  "Tier 1 (Direct)" = "#18BC9C",
  "Tier 2 (Distal)" = "#E74C3C"
)


# Package-wide default quantile-score hit threshold. 0.95 = top-5% rarity tail.
# Single definition so the significance gate stays consistent across
# av_summarize, av_calc_specificity, av_prioritize, av_element_summary and
# av_calc_enrichment; every consumer keeps a parameter to override it per call.
.AV_Q_DEFAULT <- 0.95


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
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#'
#' # Every av_plot_* function already carries the theme. Adding it a second
#' # time is how a figure panel gets a smaller base size than the default.
#' p <- av_plot_distribution(obj, style = "density", group_by = "output_type")
#' p_small <- p + av_theme_alpha(base_size = 10)
#' p_small$theme$axis.title$size
#'
#' # The option wins over the arguments, which is the hook render_av_plot()
#' # uses to shrink a plot for a narrow Shiny column.
#' withr::with_options(
#'   list(av_scale_factor = 0.6),
#'   av_theme_alpha()$text$size
#' )
#' @export
#' @importFrom ggplot2 theme_minimal theme element_text element_line
#' @importFrom ggplot2 element_blank margin unit
av_theme_alpha <- function(base_size = 13, base_family = "sans", scale_factor = 1) {
  # Option takes precedence over explicit parameter
  sf <- getOption("av_scale_factor", default = scale_factor)

  s <- base_size * sf
  m <- round(10 * sf)

  ggplot2::theme_minimal(base_size = s, base_family = base_family) +
    ggplot2::theme(
      text                = ggplot2::element_text(color = "#000000"),
      axis.text           = ggplot2::element_text(color = "#000000", size = s - 1),
      axis.title          = ggplot2::element_text(color = "#000000", size = s, face = "plain"),
      plot.title          = ggplot2::element_text(face = "bold", size = s + 2, color = "#000000"),
      plot.subtitle       = ggplot2::element_text(color = "grey30", size = s - 1),
      plot.caption        = ggplot2::element_text(color = "grey40", size = s - 3),
      legend.title        = ggplot2::element_text(face = "bold", size = s - 1),
      legend.text         = ggplot2::element_text(size = s - 2),
      strip.text          = ggplot2::element_text(face = "bold", size = s - 1, color = "#000000"),
      panel.grid.major    = ggplot2::element_line(color = "#eeeeee", linewidth = 0.4),
      panel.grid.minor    = ggplot2::element_blank(),
      # Facet spacing range: 4 pt headless, up to 8 pt at full Shiny width.
      panel.spacing       = ggplot2::unit(4 + 4 * sf, "pt"),
      legend.position     = "bottom",
      legend.key.size     = ggplot2::unit(s * 1.2, "pt"),
      legend.spacing.y    = ggplot2::unit(m * 0.5, "pt"),
      plot.margin         = ggplot2::margin(m, m, m, m)
    )
}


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


#' Append "(n=N)" to discrete scale labels
#'
#' Builds the per-element "element (n=N)" labels used on grouping axes, colour /
#' fill legends, and facet strips so every grouped plot reports the sample size
#' behind each element. Returns a named vector so it matches by name in
#' \code{ggplot2::scale_*_discrete(labels = ...)} regardless of break order.
#'
#' @param elements Character vector of element names, in the desired label order.
#' @param counts Named numeric vector of per-element counts. Names must cover
#'   \code{elements}; an element absent from \code{counts} is labelled \code{n=0}.
#' @param sep Separator between the element name and the count. Default
#'   \code{" "}; pass \code{"\n"} for facet strips where vertical space is tight.
#' @return A named character vector keyed by \code{elements}.
#' @keywords internal
#' @noRd
.av_n_labels <- function(elements, counts, sep = " ") {
  n <- counts[as.character(elements)]
  n[is.na(n)] <- 0
  # trim = TRUE: format() otherwise pads every count to a common width, which
  # leaves stray leading spaces inside the "(n=...)" label.
  stats::setNames(
    paste0(elements, sep, "(n=", format(as.integer(n), big.mark = ",", trim = TRUE), ")"),
    elements
  )
}


#' Estimate Required Plot Height Based on Data Density
#'
#' Calculates the pixel height a plot needs based on the number of
#' tracks (e.g., modalities, genes) in the data. Used by the Shiny app
#' to set dynamic \code{height} in \code{renderPlot()}.
#'
#' @param obj An \code{AlphaVarSet} object. Anything else returns
#'   \code{base_height} unchanged, so a not-yet-loaded Shiny input is safe.
#' @param base_height Integer. Minimum height in pixels (default 450).
#' @param per_element Integer. Additional pixels per track/element (default 120).
#' @param count_col Character. Column to count unique elements from.
#'   Default \code{"output_type"}.
#' @return Integer. Estimated height in pixels.
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#'
#' # 11 AlphaGenome modalities in this export, so a facet-per-modality panel
#' # needs far more vertical room than the 450 px floor.
#' .av_estimate_height(obj)
#'
#' # The same call keyed on the two scored alleles instead.
#' .av_estimate_height(obj, base_height = 200L, per_element = 150L,
#'                     count_col = "variant_id")
#' @export
#' @keywords internal
.av_estimate_height <- function(obj, base_height = 450L, per_element = 120L, count_col = "output_type") {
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


# Reference container width at which scale_factor reaches 1.0.
# 1000 px matches the default Shiny dashboard column width.
.AV_DESIGN_WIDTH_PX <- 1000L

# Headless / pre-clientData fallback for static reports and console use.
.AV_HEADLESS_SF <- 0.85

#' Compute the active Shiny scale factor for a given output
#'
#' Internal helper shared by \code{render_av_plot()} and
#' \code{render_av_plotly()}: queries \code{session$clientData} for the
#' rendered width and maps it onto the \code{av_scale_factor} option.
#'
#' @param output_id Character. The Shiny output id.
#' @return Numeric in (0, 1]: the scale factor to inject via
#'   \code{withr::with_options(list(av_scale_factor = ...))}.
#' @keywords internal
.av_compute_sf <- function(output_id) {
  session <- shiny::getDefaultReactiveDomain()
  # clientData is reactive: reading it unisolated inside a render expression makes
  # every plot recompute once the browser reports its real width, and again on each
  # resize. shiny::renderPlot isolates the same value for this reason.
  w <- if (!is.null(session)) {
    shiny::isolate(session$clientData[[paste0("output_", output_id, "_width")]])
  } else {
    NULL
  }
  if (is.null(w) || w == 0) .AV_HEADLESS_SF else min(1, w / .AV_DESIGN_WIDTH_PX)
}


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
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#'
#' # In a Shiny server the result is assigned to output$dashboard_density.
#' # The plot expression is captured unevaluated and only runs once Shiny
#' # renders the output, with av_scale_factor set from the container width.
#' renderer <- render_av_plot(
#'   "dashboard_density",
#'   av_plot_distribution(obj, style = "density", group_by = "output_type"),
#'   height = .av_estimate_height(obj, base_height = 200L, per_element = 150L)
#' )
#' class(renderer)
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
      withr::with_options(
        list(av_scale_factor = .av_compute_sf(output_id)),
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
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#'
#' # Interactive counterpart of render_av_plot(): pair it with
#' # av_finalize_plotly() so expression() axis labels survive the conversion.
#' renderer <- render_av_plotly(
#'   "dashboard_ecdf",
#'   av_finalize_plotly(av_plot_distribution(obj, style = "ecdf"))
#' )
#' class(renderer)
#' @export
#' @keywords internal
render_av_plotly <- function(output_id, expr) {
  expr_q <- substitute(expr)
  caller_env <- parent.frame()

  plotly::renderPlotly({
    withr::with_options(
      list(av_scale_factor = .av_compute_sf(output_id)),
      eval(expr_q, envir = caller_env)
    )
  })
}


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
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file) |>
#'   av_calc_enrichment(group_by = "output_type")
#'
#' p <- av_plot_enrichment(obj, style = "bar")
#'
#' # plotmath renders correctly in PDF but arrives as literal text in plotly.
#' p$labels$x
#'
#' pp <- av_finalize_plotly(p)
#' plotly::plotly_build(pp)$x$layout$xaxis$title$text
#' @export
#' @keywords internal
av_finalize_plotly <- function(p, tooltip = "text") {
  pp <- plotly::ggplotly(p, tooltip = tooltip)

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
