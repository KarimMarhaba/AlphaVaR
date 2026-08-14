#' Create Analysis Report
#'
#' Generates a comprehensive HTML report from an \code{AlphaVarSet} object.
#'
#' The \code{custom_template} parameter supports four modes:
#' \describe{
#'   \item{NULL (default)}{Builds the report from the default spec
#'     (\code{av_report_template_default()}, which has \code{auto_compute = TRUE}).
#'     Missing enrichment stats are computed automatically, so no prior call to
#'     \code{av_calc_*()} is required. A non-NULL \code{top_n_genes} overrides
#'     every \code{gene_deep_dive} block.}
#'   \item{AlphaVarReportSpec object}{Validates the spec and renders via the
#'     modular engine (\code{report_modular.Rmd}). Missing stats cause a hard
#'     error unless the spec carries \code{auto_compute = TRUE}.}
#'   \item{YAML file (.yaml / .yml)}{Loads an \code{AlphaVarReportSpec} from
#'     disk and renders via the modular engine. The same
#'     auto-compute/hard-error contract applies.}
#'   \item{Rmd file (.Rmd / .rmd)}{Renders the supplied Rmd directly with
#'     \code{params = list(obj = obj, top_n_genes = top_n_genes)}. No spec
#'     validation is performed.}
#' }
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param output_file Path where the HTML file should be saved.
#' @param open Logical. Open the file in the browser after creating? Only
#'   takes effect in an interactive session.
#' @param custom_template One of: \code{NULL} (default spec); an
#'   \code{AlphaVarReportSpec} object; a path to a \code{.yaml}/\code{.yml}
#'   spec file; or a path to a \code{.Rmd}/\code{.rmd} file for direct
#'   rendering. See Details for the behaviour of each mode.
#' @param top_n_genes Integer, or \code{NULL} (default) to keep the number of
#'   genes the template itself declares. A number overrides every
#'   \code{gene_deep_dive} block. Passed as-is for \code{.Rmd} passthrough;
#'   ignored for spec/YAML templates.
#'
#' @return The path to the created file (invisibly).
#' @importFrom rmarkdown render
#' @importFrom tools file_path_as_absolute
#'
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # The NULL default renders av_report_template_default(), whose
#' # auto_compute = TRUE computes every stat a block needs during the render.
#' spec <- av_report_template_default()
#' length(spec$blocks)
#'
#' # open = FALSE leaves the browser closed, and tempdir() keeps the figure
#' # directory knitr creates out of the working directory.
#' report_path <- av_create_report(
#'   obj,
#'   output_file = file.path(tempdir(), "bcl11a_report.html"),
#'   open = FALSE
#' )
#' file.exists(report_path)
#' @export
av_create_report <- function(obj, output_file = "AlphaVariant_Report.html",
                              open = TRUE, custom_template = NULL, top_n_genes = NULL) {
  validate_AlphaVarSet(obj)

  if (inherits(custom_template, "AlphaVarReportSpec")) {
    spec <- custom_template
    validate_report_spec(spec)
    .render_modular(obj, spec, output_file)

  } else if (is.character(custom_template) && length(custom_template) == 1L) {
    ext <- tolower(tools::file_ext(custom_template))

    if (ext %in% c("yaml", "yml")) {
      spec <- av_report_load_template(custom_template)
      .render_modular(obj, spec, output_file)

    } else {
      message(paste("Rendering report to:", output_file))
      rmarkdown::render(
        input      = custom_template,
        output_file = basename(output_file),
        output_dir  = dirname(output_file),
        params      = list(obj = obj, top_n_genes = top_n_genes),
        quiet       = TRUE
      )
    }

  } else {
    spec <- av_report_template_default()
    # Only override when the caller asked for it. With a numeric default this
    # silently overwrote whatever the template declared, so the template could
    # never set the value at all.
    if (!is.null(top_n_genes)) spec <- .inject_top_n_genes(spec, top_n_genes)
    .render_modular(obj, spec, output_file)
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


#' Inject top_n_genes into all gene_deep_dive blocks of a spec
#' @noRd
.inject_top_n_genes <- function(spec, top_n_genes) {
  spec$blocks <- lapply(spec$blocks, function(blk) {
    if (identical(blk$block_id, "gene_deep_dive")) {
      blk$params <- blk$params %||% list()
      blk$params$top_n_genes <- as.integer(top_n_genes)
    }
    blk
  })
  spec
}


#' Route a spec through the modular Rmd engine
#' @noRd
.render_modular <- function(obj, spec, output_file) {
  template_path <- .locate_modular_template()

  if (template_path == "" || !file.exists(template_path)) {
    stop("Modular report template (report_modular.Rmd) not found. ",
         "Try reinstalling the package.")
  }

  message(paste("Rendering modular report to:", output_file))

  # The template lives in the installed library, which is read-only on system
  # installations; without this rmarkdown writes its intermediates next to it.
  intermediates <- tempfile("avreport")
  dir.create(intermediates)
  on.exit(unlink(intermediates, recursive = TRUE), add = TRUE)

  rmarkdown::render(
    input             = template_path,
    output_file       = basename(output_file),
    output_dir        = dirname(output_file),
    intermediates_dir = intermediates,
    params            = list(obj = obj, spec = spec),
    quiet             = TRUE
  )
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' print(obj)
#'
#' # PDF export prints the HTML report through a headless Chrome binary, which
#' # is absent on check machines, so the call runs interactively only.
#' if (interactive() && requireNamespace("pagedown", quietly = TRUE)) {
#'   pdf_path <- file.path(tempdir(), "bcl11a_report.pdf")
#'   av_export_pdf(obj, output_file = pdf_path, open = FALSE)
#'   file.exists(pdf_path)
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
