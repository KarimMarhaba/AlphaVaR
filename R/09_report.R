#' Create Analysis Report
#'
#' Generates a comprehensive HTML report from an \code{AlphaVarSet} object.
#'
#' The \code{custom_template} parameter supports three modes:
#' \describe{
#'   \item{NULL (default)}{Uses the legacy static \code{report_master.Rmd} and
#'     auto-computes enrichment stats if missing.}
#'   \item{YAML file (.yaml / .yml)}{Loads an \code{AlphaVarReportSpec} and
#'     renders via the modular engine (\code{report_modular.Rmd}). Missing
#'     stats cause a hard error — no auto-computation.}
#'   \item{Rmd file (.Rmd / .rmd)}{Legacy fallback — uses the raw Rmd directly.}
#' }
#'
#' You may also pass an \code{AlphaVarReportSpec} object directly.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param output_file Path where the HTML file should be saved.
#' @param open Logical. Open the file in browser after creating?
#' @param custom_template Path to a YAML template, an Rmd file, or an
#'   \code{AlphaVarReportSpec} object. \code{NULL} uses the legacy report.
#' @param top_n_genes Integer. Number of top genes for the Gene Deep-Dive
#'   in legacy mode (default 5). Ignored when using a YAML/spec template.
#'
#' @return The path to the created file (invisibly).
#' @importFrom rmarkdown render
#' @importFrom tools file_path_as_absolute
#' @export
av_create_report <- function(obj, output_file = "AlphaVariant_Report.html", open = TRUE, custom_template = NULL, top_n_genes = 5) {
  validate_AlphaVarSet(obj)

  use_modular <- FALSE
  spec <- NULL

  if (inherits(custom_template, "AlphaVarReportSpec")) {
    # Direct spec object passed
    spec <- custom_template
    validate_report_spec(spec)
    use_modular <- TRUE

  } else if (is.character(custom_template) && length(custom_template) == 1L) {
    ext <- tolower(tools::file_ext(custom_template))
    if (ext %in% c("yaml", "yml")) {
      # YAML template file
      spec <- av_report_load_template(custom_template)
      use_modular <- TRUE
    }
    # else: .Rmd or other extension falls through to legacy path below
  }

  if (use_modular) {
    template_path <- .locate_modular_template()

    if (template_path == "" || !file.exists(template_path)) {
      stop("Modular report template (report_modular.Rmd) not found. ",
           "Try reinstalling the package.")
    }

    message(paste("Rendering modular report to:", output_file))

    rmarkdown::render(
      input = template_path,
      output_file = basename(output_file),
      output_dir = dirname(output_file),
      params = list(obj = obj, spec = spec),
      quiet = TRUE
    )

  } else {
    if (is.null(obj$stats$comparisons[["enrichment"]])) {
      message("Enrichment statistics not found. Computing now (defaults)...")
      obj <- av_calc_enrichment(obj)
    }
    if (is.null(obj$stats$comparisons[["shift"]])) {
      message("Distribution-shift statistics not found. Computing now (defaults)...")
      obj <- av_calc_shift(obj)
    }

    template_path <- .locate_legacy_template(custom_template)

    if (template_path == "" || !file.exists(template_path)) {
      stop("Report template not found. Try reinstalling the package ",
           "or providing 'custom_template'.")
    }

    message(paste("Rendering report to:", output_file))

    rmarkdown::render(
      input = template_path,
      output_file = basename(output_file),
      output_dir = dirname(output_file),
      params = list(obj = obj, top_n_genes = top_n_genes),
      quiet = TRUE
    )
  }

  if (open) {
    if (interactive()) {
      utils::browseURL(output_file)
    } else {
      message("Report created. Open manually.")
    }
  }

  invisible(output_file)
}


#' Locate the modular Rmd template
#' @noRd
.locate_modular_template <- function() {
  path <- system.file("rmd", "report_modular.Rmd", package = "AlphaVaR")
  if (path == "") {
    candidates <- c(
      "inst/rmd/report_modular.Rmd",
      "../../inst/rmd/report_modular.Rmd"
    )
    found <- Filter(file.exists, candidates)
    if (length(found) > 0L) path <- found[1L]
  }
  path
}


#' Locate the legacy (static) Rmd template
#' @param custom_template Path provided by user, or NULL.
#' @noRd
.locate_legacy_template <- function(custom_template = NULL) {
  if (!is.null(custom_template)) return(custom_template)

  path <- system.file("rmd", "report_master.Rmd", package = "AlphaVaR")
  if (path == "") {
    candidates <- c(
      "inst/rmd/report_master.Rmd",
      "../../inst/rmd/report_master.Rmd"
    )
    found <- Filter(file.exists, candidates)
    if (length(found) > 0L) path <- found[1L]
  }
  path
}

#' Export HTML Report as PDF
#'
#' Converts the interactive HTML report into a static PDF file using headless Chrome.
#' This ensures that the layout matches the HTML view exactly.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param output_file Character string. Path to the output PDF file.
#' @param open Logical. If \code{TRUE}, opens the PDF after creation. Default is \code{TRUE}.
#' @param ... Additional arguments passed to \code{av_create_report} or internal rendering.
#'
#' @details
#' This function requires the \code{pagedown} package and a strictly local installation
#' of Chrome or Chromium. It generates a temporary HTML report first, then prints it to PDF.
#'
#' @return The path to the generated PDF file (invisibly).
#' @export
#'
#' @examples
#' \dontrun{
#'   my_data <- av_import_csv("variants.csv")
#'   av_export_pdf(my_data, "report.pdf")
#' }
av_export_pdf <- function(obj, output_file, open = TRUE, ...) {
  if (!requireNamespace("pagedown", quietly = TRUE)) {
    stop("Package 'pagedown' is required for PDF export. Please install it using install.packages('pagedown').")
  }

  if (!grepl("\\.pdf$", output_file, ignore.case = TRUE)) {
    warning("output_file does not end with .pdf. Appending extension.")
    output_file <- paste0(output_file, ".pdf")
  }

  message("Generating intermediate HTML report...")

  temp_html <- tempfile(fileext = ".html")

  av_create_report(obj, output_file = temp_html, open = FALSE, ...)

  message("Converting HTML to PDF via pagedown (this requires Chrome/Chromium)...")

  tryCatch({
    pagedown::chrome_print(input = temp_html, output = output_file)
  }, error = function(e) {
    stop("PDF conversion failed. Ensure Chrome is installed. Error: ", e$message)
  })

  if (file.exists(temp_html)) {
    unlink(temp_html)
  }

  message("PDF Report successfully created: ", output_file)

  if (open) {
    utils::browseURL(output_file)
  }

  invisible(output_file)
}
