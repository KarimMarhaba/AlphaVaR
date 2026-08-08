# Figure export for Shiny plot cards.
# UI side lives in av_ui_plot_card() (R/01_metadata.R); both sides derive their
# widget ids from av_export_input_ids() so no extra argument has to be threaded
# through the app.

# Two-column journals typeset a figure at about 8.5 cm (one column) or about 17 cm
# (full width); 16 x 12 cm fits the full-width slot without downscaling, and 300 dpi
# is the usual raster floor for print submission.
.AV_EXPORT_DEFAULTS <- list(
  width_cm  = 16,
  height_cm = 12,
  dpi       = 300,
  format    = "png"
)

# Server-side bounds, mirroring the min/max of the numericInputs. The browser
# does not enforce those, so a typed 10000 would reach ggsave(): past 127 cm it
# aborts on its own 50-inch guard, and well before that the raster device is
# asked for a buffer of several gigabytes. Out-of-range input is clamped, and
# the confirmation notification reports the geometry actually written.
.AV_EXPORT_LIMITS <- list(
  width_cm  = c(2, 50),
  height_cm = c(2, 50),
  dpi       = c(72, 1200)
)


#' Widget IDs for the Figure Export Controls of a Plot Card
#'
#' Derives the input and output ids of the export block that
#' \code{av_ui_plot_card()} renders for a given plot output. UI and server call
#' this helper instead of pasting id strings, so a rename stays local.
#'
#' @param output_id Character. The Shiny output id of the plot
#'   (e.g. \code{"dashboard_ecdf"}).
#'
#' @return A named list of character ids: \code{width}, \code{height},
#'   \code{dpi}, \code{format} (input ids) and \code{download} (output id of
#'   the download button).
#' @export
#' @keywords internal
#' @examples
#' av_export_input_ids("dashboard_ecdf")
av_export_input_ids <- function(output_id) {
  list(
    width    = paste0(output_id, "_export_width"),
    height   = paste0(output_id, "_export_height"),
    dpi      = paste0(output_id, "_export_dpi"),
    format   = paste0(output_id, "_export_format"),
    download = paste0(output_id, "_export_download")
  )
}


# numericInput yields NA while the user is clearing the field, and selectInput is
# NULL before the card is first rendered. Both must fall back, not abort the export.
.av_export_num <- function(value, fallback, limits) {
  if (length(value) != 1 || !is.numeric(value) || is.na(value)) {
    return(fallback)
  }
  min(max(value, limits[1]), limits[2])
}

.av_export_chr <- function(value, fallback, allowed) {
  ok <- length(value) == 1 && is.character(value) && value %in% allowed
  if (ok) value else fallback
}


#' Attach a Publication-Ready Figure Download to a Plot Card
#'
#' Registers the \code{downloadHandler} that serves the export block rendered by
#' \code{av_ui_plot_card(export = TRUE)}. Width, height, resolution and file
#' format are read from that block; the figure itself is written with
#' \code{ggplot2::ggsave()} using \code{ragg::agg_png} (better antialiasing than
#' \code{grDevices::png}) or \code{grDevices::cairo_pdf} (embeds the font
#' outlines, so the PDF renders identically off-machine).
#'
#' @details
#' \code{plot_builder} must be a plain \code{function()}, not a
#' \code{shiny::reactive()}. Export re-evaluates it with
#' \code{av_scale_factor = 1} so the print figure is not typeset at the browser
#' container's scale; a reactive that the card already rendered is still valid
#' at that moment and hands back its cached, browser-scaled build, which silently
#' ships a figure with on-screen typography (half-size text on a narrow card).
#'
#' It must return the \strong{ggplot} object, never a plotly widget. For cards
#' rendered via \code{render_av_plotly()} the ggplot is otherwise consumed inside
#' the render expression, so hoist it into its own function and feed both
#' consumers from there:
#'
#' \preformatted{
#' p_dir <- function() av_plot_distribution(rv$obj, style = "directionality")
#' output$dashboard_directionality <- render_av_plotly(
#'   "dashboard_directionality", av_finalize_plotly(p_dir())
#' )
#' av_server_plot_download("dashboard_directionality", p_dir, input, output)
#' }
#'
#' Passing a plotly object raises an error naming the card, since a widget
#' carries no ggplot layer stack that \code{ggsave()} could re-render.
#'
#' @param output_id Character. The Shiny output id of the plot card
#'   (e.g. \code{"dashboard_ecdf"}). Must match the \code{output_id} given to
#'   \code{av_ui_plot_card()}.
#' @param plot_builder A zero-argument function returning the \code{ggplot}
#'   object to export. Not a \code{shiny::reactive()}: see Details.
#' @param input The Shiny \code{input} object.
#' @param output The Shiny \code{output} object.
#' @param session The Shiny session (default: the current reactive domain).
#'   Used to confirm the written geometry via \code{shiny::showNotification()}.
#' @param file_label Character. Stem of the downloaded file name
#'   (default: \code{output_id}). The date is appended automatically.
#'
#' @return The \code{output} object, invisibly. Called for the side effect of
#'   registering \code{<output_id>_export_download}.
#' @export
#' @importFrom grDevices cairo_pdf
#' @examples
#' if (interactive()) {
#'   server <- function(input, output, session) {
#'     obj <- av_import_csv(
#'       system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#'     )
#'     p_ecdf <- function() av_plot_distribution(obj, style = "ecdf")
#'     output$dashboard_ecdf <- render_av_plot("dashboard_ecdf", p_ecdf())
#'     av_server_plot_download("dashboard_ecdf", p_ecdf, input, output)
#'   }
#' }
av_server_plot_download <- function(output_id,
                                    plot_builder,
                                    input,
                                    output,
                                    session = shiny::getDefaultReactiveDomain(),
                                    file_label = output_id) {

  ids <- av_export_input_ids(output_id)
  formats <- c("png", "pdf")

  output[[ids$download]] <- shiny::downloadHandler(
    filename = function() {
      fmt <- .av_export_chr(input[[ids$format]], .AV_EXPORT_DEFAULTS$format, formats)
      paste0("AlphaVaR_", file_label, "_", format(Sys.Date(), "%Y-%m-%d"), ".", fmt)
    },
    content = function(file) {
      p <- withr::with_options(
        list(av_scale_factor = 1),
        plot_builder()
      )

      if (inherits(p, "plotly") || inherits(p, "htmlwidget")) {
        stop(
          "Card '", output_id, "' passed a plotly widget to av_server_plot_download(). ",
          "Pass the underlying ggplot object instead (see ?av_server_plot_download)."
        )
      }
      if (!inherits(p, "ggplot")) {
        stop("Card '", output_id, "' produced no ggplot object to export.")
      }

      fmt    <- .av_export_chr(input[[ids$format]], .AV_EXPORT_DEFAULTS$format, formats)
      width  <- .av_export_num(input[[ids$width]],  .AV_EXPORT_DEFAULTS$width_cm,
                               .AV_EXPORT_LIMITS$width_cm)
      height <- .av_export_num(input[[ids$height]], .AV_EXPORT_DEFAULTS$height_cm,
                               .AV_EXPORT_LIMITS$height_cm)
      dpi    <- .av_export_num(input[[ids$dpi]],    .AV_EXPORT_DEFAULTS$dpi,
                               .AV_EXPORT_LIMITS$dpi)

      device <- if (fmt == "pdf") grDevices::cairo_pdf else ragg::agg_png

      ggplot2::ggsave(
        filename = file,
        plot     = p,
        device   = device,
        width    = width,
        height   = height,
        units    = "cm",
        dpi      = dpi,
        bg       = "white"
      )

      shiny::showNotification(
        paste0("Exported ", width, " x ", height, " cm at ", dpi, " dpi (", fmt, ")."),
        duration = 4,
        session = session
      )
    }
  )

  invisible(output)
}
