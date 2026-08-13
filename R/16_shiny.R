#' Explore AlphaGenome Variant Scores
#'
#' The main entry point for AlphaVaR analysis. Imports a CSV file from AlphaGenome,
#' computes enrichment statistics, and launches an interactive Shiny explorer.
#'
#' @param file Path to an AlphaGenome variant scores CSV file.
#' @param max_upload_mb Numeric. Maximum file upload size in megabytes (default 500).
#'   Passed through to \code{\link{av_run_shiny}}.
#' @return This function does not return; it interrupts R execution to run the app.
#' @export
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#'
#' # The two preparation steps av_explore() performs before it hands the object
#' # to the app:
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' print(obj)
#'
#' # The launch itself starts a Shiny server and blocks the session.
#' if (interactive()) {
#'   av_explore(example_file)
#'
#'   av_explore(example_file, max_upload_mb = 1000)
#' }
#' @importFrom shiny runApp shinyOptions
av_explore <- function(file, max_upload_mb = 500) {
  message("Importing data...")
  obj <- av_import_csv(file)

  message("Computing enrichment statistics...")
  obj <- av_calc_enrichment(obj)

  message("Launching explorer...")
  av_run_shiny(obj, max_upload_mb = max_upload_mb)
}


#' Launch AlphaVaR Interactive Explorer
#'
#' Launches a local Shiny application to visualize and explore variant scores interactively.
#' This is a lower-level function; most users should use \code{\link{av_explore}} instead.
#'
#' @param obj Optional. An \code{AlphaVarSet} object to pre-load into the app.
#'   If NULL (default), users must upload a CSV file through the UI.
#' @param max_upload_mb Numeric. Maximum file upload size in megabytes (default 500).
#'   This sets \code{shiny.maxRequestSize} for the session and restores the original
#'   value when the function exits.
#' @return This function does not return; it interrupts R execution to run the app.
#' @export
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#'
#' # Pre-computing enrichment before the launch means the Dashboard and the
#' # Single-Group Enrichment tab render without a recalculation wait.
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' print(head(obj$stats$comparisons$enrichment$fisher_tidy, 3))
#'
#' # runApp() blocks the session until the browser window is closed.
#' if (interactive()) {
#'   av_run_shiny(obj)
#'
#'   av_run_shiny()
#'
#'   av_run_shiny(obj, max_upload_mb = 1000)
#' }
#' @importFrom shiny runApp shinyOptions
av_run_shiny <- function(obj = NULL, max_upload_mb = 500) {
  if (!is.numeric(max_upload_mb) || length(max_upload_mb) != 1 ||
      max_upload_mb <= 0) {
    stop("`max_upload_mb` must be a positive number.", call. = FALSE)
  }

  if (!is.null(obj)) {
    validate_AlphaVarSet(obj)
    shiny::shinyOptions(alphavar_preload = obj)
  } else {
    shiny::shinyOptions(alphavar_preload = NULL)
  }

  old_max <- getOption("shiny.maxRequestSize")
  options(shiny.maxRequestSize = max_upload_mb * 1024^2)
  on.exit(options(shiny.maxRequestSize = old_max))

  # Try installed package location first
  app_dir <- system.file("shiny", "AlphaVaR", package = "AlphaVaR")

  # Fallback for devtools::load_all() development mode
  if (app_dir == "" || !dir.exists(app_dir)) {
    dev_path <- file.path(getwd(), "inst", "shiny", "AlphaVaR")
    if (dir.exists(dev_path)) {
      app_dir <- dev_path
    }
  }

  if (app_dir == "" || !dir.exists(app_dir)) {
    stop("Could not find the Shiny app directory. Try re-installing the package.")
  }

  # Anti-aliased rendering for plot output
  options(shiny.useragg = TRUE)

  shiny::runApp(app_dir, display.mode = "normal")
}
