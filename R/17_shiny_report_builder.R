#' Report Builder UI
#'
#' Generates the UI for the modular report builder tab.
#' Called once in the app UI definition.
#'
#' @return A \code{shiny::tagList} suitable for embedding in a
#'   \code{bslib::nav_panel()}.
#' @examples
#' ui <- av_ui_report_builder()
#' class(ui)
#'
#' # The tab is two divs: a toolbar and the container the server fills with
#' # one card per report block.
#' vapply(ui, function(tag) tag$name, character(1))
#'
#' # These IDs are the contract with av_server_report_builder(): the toolbar
#' # inputs it observes plus the "rb_block_list" output it renders into.
#' html <- as.character(ui)
#' unique(regmatches(html, gregexpr("rb_[a-z_]+", html))[[1]])
#' @export
av_ui_report_builder <- function() {
  shiny::tagList(
    # --- Toolbar ---
    shiny::div(
      class = "d-flex justify-content-between align-items-center p-3 border-bottom mb-3",
      shiny::h5("Report Builder", class = "mb-0"),
      shiny::div(
        shiny::actionButton(
          "rb_add_block", "Add Block",
          icon = shiny::icon("plus"),
          class = "btn-outline-primary btn-sm me-2"
        ),
        shiny::downloadButton(
          "rb_download_report", "Generate Report",
          class = "btn-success btn-sm me-2"
        ),
        shiny::downloadButton(
          "rb_save_yaml", "Save Template",
          class = "btn-outline-secondary btn-sm me-2"
        ),
        shiny::fileInput(
          "rb_load_yaml", NULL,
          accept = c(".yaml", ".yml"),
          buttonLabel = "Load Template",
          placeholder = "No file selected",
          width = "220px"
        )
      )
    ),
    # --- Block List ---
    shiny::div(
      class = "p-2",
      shiny::uiOutput("rb_block_list")
    )
  )
}


#' Convert a registry parameter to a Shiny input widget
#'
#' @param input_id Unique Shiny input ID.
#' @param param_name Human-readable parameter name.
#' @param param_spec Registry param spec (list with type, default).
#' @param current_value The current value from the spec (NOT registry default).
#' @param block_id The block_id (needed for special-case logic).
#' @return A Shiny input tag.
#' @noRd
.param_to_shiny_input <- function(input_id, param_name, param_spec, current_value, block_id) {
  label <- gsub("_", " ", param_name)
  label <- paste0(toupper(substr(label, 1, 1)), substr(label, 2, nchar(label)))

  # Resolve value: use current_value from spec, fall back to registry default

  val <- if (!is.null(current_value)) current_value else param_spec$default

  switch(param_spec$type,
    numeric = shiny::numericInput(
      inputId = input_id,
      label = label,
      value = if (is.null(val)) NA_real_ else as.numeric(val),
      step = 0.01
    ),
    integer = shiny::numericInput(
      inputId = input_id,
      label = label,
      value = if (is.null(val)) NA_integer_ else as.integer(val),
      step = 1L
    ),
    logical = shiny::checkboxInput(
      inputId = input_id,
      label = label,
      value = if (is.null(val)) FALSE else as.logical(val)
    ),
    character = {
      # Special case: text_markdown content -> textAreaInput
      if (block_id == "text_markdown" && param_name == "content") {
        shiny::textAreaInput(
          inputId = input_id,
          label = label,
          value = if (is.null(val)) "" else as.character(val),
          rows = 5
        )
      } else {
        shiny::textInput(
          inputId = input_id,
          label = label,
          value = if (is.null(val)) "" else as.character(val)
        )
      }
    },
    # Fallback: text input
    shiny::textInput(
      inputId = input_id,
      label = label,
      value = if (is.null(val)) "" else as.character(val)
    )
  )
}



#' Render a single block as a bslib card
#'
#' @param block A block list (block_id, params, title).
#' @param index Integer position in the spec.
#' @param n_blocks Total number of blocks (for disabling move buttons).
#' @param registry The full block registry.
#' @param ns A namespace function (e.g., \code{session$ns}). Defaults to
#'   \code{identity} (no namespacing).
#' @return A bslib::card tag.
#' @noRd
.render_block_card <- function(block, index, n_blocks, registry, ns = identity) {
  reg_entry <- registry[[block$block_id]]

  label <- if (!is.null(block$title)) {
    block$title
  } else if (!is.null(reg_entry)) {
    reg_entry$label
  } else {
    block$block_id
  }

  # --- Action Buttons ---
  btn_up <- if (index == 1L) {
    shiny::tags$button(
      id = ns(paste0("rb_up_", index)),
      type = "button",
      class = "btn btn-outline-secondary btn-sm py-0 px-1 action-button",
      disabled = "disabled",
      shiny::icon("arrow-up")
    )
  } else {
    shiny::actionButton(
      inputId = ns(paste0("rb_up_", index)),
      label = NULL,
      icon = shiny::icon("arrow-up"),
      class = "btn-outline-secondary btn-sm py-0 px-1"
    )
  }

  btn_down <- if (index == n_blocks) {
    shiny::tags$button(
      id = ns(paste0("rb_down_", index)),
      type = "button",
      class = "btn btn-outline-secondary btn-sm py-0 px-1 action-button",
      disabled = "disabled",
      shiny::icon("arrow-down")
    )
  } else {
    shiny::actionButton(
      inputId = ns(paste0("rb_down_", index)),
      label = NULL,
      icon = shiny::icon("arrow-down"),
      class = "btn-outline-secondary btn-sm py-0 px-1"
    )
  }

  btn_delete <- shiny::actionButton(
    inputId = ns(paste0("rb_del_", index)),
    label = NULL,
    icon = shiny::icon("xmark"),
    class = "btn-outline-danger btn-sm py-0 px-1"
  )

  # Type badge
  type_label <- if (!is.null(reg_entry)) reg_entry$type else "?"
  type_badge <- shiny::span(
    class = "badge bg-secondary me-2",
    type_label
  )

  header <- bslib::card_header(
    class = "py-2",
    shiny::div(
      class = "d-flex justify-content-between align-items-center",
      shiny::div(
        shiny::span(
          class = "fw-bold me-1",
          paste0("#", index)
        ),
        type_badge,
        label
      ),
      shiny::div(
        class = "d-flex gap-1",
        btn_up, btn_down, btn_delete
      )
    )
  )

  # --- Parameter Inputs ---
  param_inputs <- list()
  if (!is.null(reg_entry) && length(reg_entry$params) > 0L) {
    param_names <- names(reg_entry$params)
    for (pname in param_names) {
      input_id <- ns(paste0("rb_param_", index, "_", pname))
      current_val <- block$params[[pname]]  # from spec, NOT registry
      param_inputs[[pname]] <- .param_to_shiny_input(
        input_id   = input_id,
        param_name = pname,
        param_spec = reg_entry$params[[pname]],
        current_value = current_val,
        block_id   = block$block_id
      )
    }
  }

  body_content <- if (length(param_inputs) > 0L) {
    bslib::card_body(
      class = "py-2 px-3",
      bslib::layout_column_wrap(
        width = 1 / min(length(param_inputs), 3L),
        !!!param_inputs
      )
    )
  } else {
    bslib::card_body(
      class = "py-1 px-3 text-muted fst-italic",
      "No configurable parameters."
    )
  }

  bslib::card(
    header,
    body_content,
    class = "mb-2"
  )
}



#' Report Builder Server Logic
#'
#' Must be called inside the main Shiny server function.
#' Manages the reactive \code{AlphaVarReportSpec} and wires up all
#' block controls, parameter sync, and export handlers.
#'
#' @param input,output,session Standard Shiny server arguments.
#' @param current_obj A \code{reactiveVal} holding the current
#'   \code{AlphaVarSet} object.
#' @return Invisibly, a list with the single element \code{current_spec}: the
#'   \code{reactiveVal} holding the live \code{AlphaVarReportSpec}. Called for
#'   its side effects, which register the block observers, the download
#'   handlers and the YAML load handler on \code{input}/\code{output}.
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#'
#' server <- function(input, output, session) {
#'   rb <- av_server_report_builder(
#'     input, output, session,
#'     current_obj = shiny::reactiveVal(obj)
#'   )
#' }
#'
#' # shiny::testServer() drives the real observers without a browser. The
#' # builder starts from av_report_template_default(); the modal flow appends
#' # the selected block to that live spec.
#' shiny::testServer(server, {
#'   n_before <- length(rb$current_spec()$blocks)
#'   session$setInputs(
#'     rb_add_block = 1,
#'     rb_new_block_id = "plot_volcano",
#'     rb_confirm_add = 1
#'   )
#'   spec <- rb$current_spec()
#'   print(c(before = n_before, after = length(spec$blocks)))
#'   print(spec$blocks[[length(spec$blocks)]]$block_id)
#' })
#' @export
av_server_report_builder <- function(input, output, session, current_obj) {

  # --- Source of Truth ---
  current_spec <- shiny::reactiveVal(av_report_template_default())

  # --- Observer Garbage Collection ---
  # This holds a plain list (NOT a reactiveVal) to avoid creating a reactive

  # dependency inside renderUI (which would cause an infinite loop).
  dynamic_observers <- list()

  .destroy_observers <- function() {
    for (ob in dynamic_observers) {
      tryCatch(ob$destroy(), error = function(e) NULL)
    }
    dynamic_observers <<- list()
  }

  # --- Render Block List ---
  output$rb_block_list <- shiny::renderUI({

    # Destroy old observers before re-rendering
    .destroy_observers()

    spec <- current_spec()
    registry <- av_report_registry()
    n_blocks <- length(spec$blocks)

    if (n_blocks == 0L) {
      return(shiny::div(
        class = "text-center text-muted py-5",
        shiny::icon("inbox", class = "fa-3x mb-3"),
        shiny::p("No blocks. Click 'Add Block' to start building your report.")
      ))
    }

    # Build card UI for each block
    cards <- lapply(seq_len(n_blocks), function(i) {
      .render_block_card(spec$blocks[[i]], i, n_blocks, registry,
                         ns = session$ns)
    })

    # Wire up observers for each block
    new_observers <- list()

    for (i in seq_len(n_blocks)) {
      local({
        idx <- i
        blk <- spec$blocks[[idx]]
        reg_entry <- registry[[blk$block_id]]

        # --- Move Up ---
        up_id <- paste0("rb_up_", idx)
        obs_up <- shiny::observeEvent(input[[up_id]], {
          s <- current_spec()
          if (idx > 1L) {
            tmp <- s$blocks[[idx - 1L]]
            s$blocks[[idx - 1L]] <- s$blocks[[idx]]
            s$blocks[[idx]] <- tmp
            current_spec(s)
          }
        }, ignoreInit = TRUE)

        # --- Move Down ---
        down_id <- paste0("rb_down_", idx)
        obs_down <- shiny::observeEvent(input[[down_id]], {
          s <- current_spec()
          n <- length(s$blocks)
          if (idx < n) {
            tmp <- s$blocks[[idx + 1L]]
            s$blocks[[idx + 1L]] <- s$blocks[[idx]]
            s$blocks[[idx]] <- tmp
            current_spec(s)
          }
        }, ignoreInit = TRUE)

        # --- Delete ---
        del_id <- paste0("rb_del_", idx)
        obs_del <- shiny::observeEvent(input[[del_id]], {
          s <- current_spec()
          s$blocks <- s$blocks[-idx]
          current_spec(s)
        }, ignoreInit = TRUE)

        new_observers[[paste0("up_", idx)]] <<- obs_up
        new_observers[[paste0("down_", idx)]] <<- obs_down
        new_observers[[paste0("del_", idx)]] <<- obs_del

        # --- Parameter Observers ---
        if (!is.null(reg_entry) && length(reg_entry$params) > 0L) {
          param_names <- names(reg_entry$params)
          for (pn in param_names) {
            local({
              param_name <- pn
              param_idx <- idx
              param_type <- reg_entry$params[[param_name]]$type
              param_id <- paste0("rb_param_", param_idx, "_", param_name)

              obs_param <- shiny::observeEvent(input[[param_id]], {
                new_val <- input[[param_id]]

                # Coerce to correct type
                coerced <- switch(param_type,
                  numeric   = as.numeric(new_val),
                  integer   = as.integer(new_val),
                  logical   = as.logical(new_val),
                  character = as.character(new_val),
                  new_val
                )

                # Handle NA / empty string -> NULL for optional params
                if (is.character(coerced) && length(coerced) == 1L &&
                    nchar(trimws(coerced)) == 0L) {
                  coerced <- NULL
                }
                if (is.numeric(coerced) && length(coerced) == 1L &&
                    is.na(coerced)) {
                  coerced <- NULL
                }

                s <- current_spec()
                old_val <- s$blocks[[param_idx]]$params[[param_name]]
                if (identical(coerced, old_val)) return()

                if (is.null(s$blocks[[param_idx]]$params)) {
                  s$blocks[[param_idx]]$params <- list()
                }
                s$blocks[[param_idx]]$params[[param_name]] <- coerced
                current_spec(s)
              }, ignoreInit = TRUE)

              new_observers[[paste0("param_", param_idx, "_",
                                    param_name)]] <<- obs_param
            })
          }
        }
      })
    }

    dynamic_observers <<- new_observers

    shiny::tagList(cards)
  })


  # --- Add Block Modal ---
  shiny::observeEvent(input$rb_add_block, {
    registry <- av_report_registry()
    choices <- stats::setNames(names(registry), vapply(
      registry, function(r) paste0("[", r$type, "] ", r$label),
      character(1)
    ))

    shiny::showModal(shiny::modalDialog(
      title = "Add a Report Block",
      shiny::selectInput(
        session$ns("rb_new_block_id"), "Select Block Type:",
        choices = choices,
        selected = "section_header"
      ),
      footer = shiny::tagList(
        shiny::modalButton("Cancel"),
        shiny::actionButton(session$ns("rb_confirm_add"), "Add",
                            class = "btn-primary")
      )
    ))
  })

  shiny::observeEvent(input$rb_confirm_add, {
    block_id <- input$rb_new_block_id
    shiny::removeModal()

    if (!is.null(block_id) && nchar(block_id) > 0L) {
      s <- current_spec()
      s <- av_report_add_block(s, block_id)
      current_spec(s)
    }
  })


  # --- Download Report ---
  output$rb_download_report <- shiny::downloadHandler(
    filename = function() {
      paste0("AlphaVaR_Report_", Sys.Date(), ".html")
    },
    content = function(file) {
      obj <- current_obj()
      shiny::req(obj)
      spec <- current_spec()

      shiny::withProgress(message = "Generating report...", {
        av_create_report(
          obj,
          output_file = file,
          open = FALSE,
          custom_template = spec
        )
      })
    }
  )


  # --- Save YAML ---
  output$rb_save_yaml <- shiny::downloadHandler(
    filename = function() {
      paste0("AlphaVaR_template_", Sys.Date(), ".yaml")
    },
    content = function(file) {
      spec <- current_spec()
      av_report_save_template(spec, file)
    }
  )


  # --- Load YAML ---
  shiny::observeEvent(input$rb_load_yaml, {
    file_info <- input$rb_load_yaml
    shiny::req(file_info)

    tryCatch({
      loaded <- av_report_load_template(file_info$datapath)
      current_spec(loaded)
      shiny::showNotification("Template loaded successfully.",
                              type = "message")
    }, error = function(e) {
      shiny::showNotification(
        paste("Failed to load template:", conditionMessage(e)),
        type = "error", duration = 8
      )
    })
  })


  # Return reactive for testing / external access
  invisible(list(
    current_spec = current_spec
  ))
}
