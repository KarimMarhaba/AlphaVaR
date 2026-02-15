#' Explore AlphaGenome Variant Scores
#'
#' The main entry point for AlphaVaR analysis. Imports a CSV file from AlphaGenome,
#' computes enrichment statistics, and launches an interactive Shiny explorer.
#'
#' @param file Path to an AlphaGenome variant scores CSV file.
#' @param col_map Optional named list to map CSV columns to internal names.
#'   See \code{\link{av_import_csv}} for details.
#' @return This function does not return; it interrupts R execution to run the app.
#' @export
#' @examples
#' \dontrun{
#' # Standard workflow
#' library(AlphaVaR)
#' av_explore("variant_scores.csv")
#' }
#' @importFrom shiny runApp shinyOptions
#' @importFrom bslib bs_theme
av_explore <- function(file, col_map = list()) {
  # Import data
  message("Importing data...")
  obj <- av_import_csv(file, col_map = col_map)

  # Compute statistics
  message("Computing enrichment statistics...")
  obj <- av_calc_enrichment(obj, run_wilcoxon = FALSE)

  # Launch app
  message("Launching explorer...")
  av_run_shiny(obj)
}


#' Launch AlphaVaR Interactive Explorer
#'
#' Launches a local Shiny application to visualize and explore variant scores interactively.
#' This is a lower-level function; most users should use \code{\link{av_explore}} instead.
#'
#' @param obj Optional. An \code{AlphaVarSet} object to pre-load into the app.
#'   If NULL (default), users must upload a CSV file through the UI.
#' @return This function does not return; it interrupts R execution to run the app.
#' @export
#' @examples
#' \dontrun{
#' # Launch empty app (upload via UI)
#' av_run_shiny()
#'
#' # Launch with pre-loaded data
#' obj <- av_import_csv("my_data.csv")
#' av_run_shiny(obj)
#' }
#' @importFrom shiny runApp shinyOptions
#' @importFrom tools file_path_sans_ext
av_run_shiny <- function(obj = NULL) {
  # Validate object if provided
  if (!is.null(obj)) {
    validate_AlphaVarSet(obj)
    # Store object in shiny options for the app to access
    shiny::shinyOptions(alphavar_preload = obj)
  } else {
    shiny::shinyOptions(alphavar_preload = NULL)
  }

  # Try installed package location first
  app_dir <- system.file("shiny", "AlphaVaR", package = "AlphaVaR")

  # Fallback for devtools::load_all() development mode
  if (app_dir == "" || !dir.exists(app_dir)) {
    # Check if running from source directory
    dev_path <- file.path(getwd(), "inst", "shiny", "AlphaVaR")
    if (dir.exists(dev_path)) {
      app_dir <- dev_path
    }
  }

  if (app_dir == "" || !dir.exists(app_dir)) {
    stop("Could not find the Shiny app directory. Try re-installing the package.")
  }

  # Use ragg backend for high-quality anti-aliased rendering
  options(shiny.useragg = TRUE)

  shiny::runApp(app_dir, display.mode = "normal")
}