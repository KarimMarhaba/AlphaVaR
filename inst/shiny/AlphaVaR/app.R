# AlphaVaR Shiny Explorer
library(shiny)
library(dplyr)
library(ggplot2)
library(DT)
library(plotly)
library(AlphaVaR)

ui <- fluidPage(
  tags$head(
    tags$style(HTML("
      .filter-card { background: #f8f9fa; border: 1px solid #dee2e6; border-radius: 5px; padding: 10px; margin-bottom: 10px; }
      .filter-card .remove-btn { float: right; color: #dc3545; cursor: pointer; }
      .qc-section { background: #e9ecef; padding: 15px; border-radius: 5px; margin-bottom: 20px; }
      .breadcrumb-bar { background: #d1ecf1; padding: 10px 15px; border-radius: 5px; margin-bottom: 15px; font-family: monospace; }
    "))
  ),
  titlePanel("AlphaVaR Explorer"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Filter Builder"),
      p("Add filters to drill down.", style = "color: #666; font-size: 12px;"),
      uiOutput("filter_cards_ui"),
      actionButton("add_filter_btn", "+ Add Filter", class = "btn-outline-primary btn-sm", style = "width: 100%; margin-bottom: 15px;"),
      hr(),
      fluidRow(
        column(6, actionButton("apply_filters", "Apply", class = "btn-success", style = "width: 100%;")),
        column(6, actionButton("reset_filters", "Reset", class = "btn-warning", style = "width: 100%;"))
      ),
      hr(),
      downloadButton("download_data", "Download Filtered Data", style = "width: 100%;")
    ),
    mainPanel(
      width = 9,
      div(class = "breadcrumb-bar", strong("Analysis Path: "), textOutput("breadcrumbs", inline = TRUE)),
      div(class = "qc-section",
          h4("Quality Control Summary"),
          fluidRow(column(5, DTOutput("qc_table")), column(7, plotOutput("qc_plot", height = "250px")))
      ),
      tabsetPanel(
        id = "main_tabs",
        tabPanel("Distributions", br(),
                 fluidRow(
                   column(6, h5("Score Distribution"), plotOutput("ridge_plot", height = "400px")),
                   column(6, h5("ECDF"), plotOutput("ecdf_plot", height = "400px"))
                 )),
        tabPanel("Enrichment", br(),
                 h5("Statistical Enrichment"),
                 p(textOutput("enrichment_scope"), style = "color: #666; font-style: italic;"),
                 fluidRow(column(6, DTOutput("enrichment_table")), column(6, plotlyOutput("volcano_plot", height = "400px")))),
        tabPanel("Gene Burden", br(),
                 h5("Top Affected Genes"),
                 fluidRow(column(6, plotOutput("gene_bar_plot", height = "400px")), column(6, DTOutput("gene_table")))),
        tabPanel("Data Table", br(), DTOutput("data_table"))
      )
    )
  )
)

server <- function(input, output, session) {
  original_obj <- reactiveVal(NULL)
  current_obj <- reactiveVal(NULL)
  filters <- reactiveVal(list())
  filter_counter <- reactiveVal(0)

  observe({
    preload <- getShinyOption("alphavar_preload")
    if (!is.null(preload) && is.null(original_obj())) {
      original_obj(preload)
      current_obj(preload)
    }
  })

  available_columns <- reactive({
    obj <- original_obj()
    if (is.null(obj)) return(character(0))
    cols <- names(obj$data)
    categorical <- cols[sapply(obj$data, function(x) is.character(x) || is.factor(x))]
    setNames(categorical, gsub("_", " ", tools::toTitleCase(categorical)))
  })

  observeEvent(input$add_filter_btn, {
    current_filters <- filters()
    counter <- filter_counter() + 1
    filter_counter(counter)
    new_filter <- list(id = paste0("filter_", counter), column = NULL, type = "top_n", n = 10, method = "max", value = NULL, threshold = 0.5)
    filters(c(current_filters, list(new_filter)))
  })

  observeEvent(input$remove_filter, {
    filter_id <- input$remove_filter
    current_filters <- filters()
    filters(current_filters[sapply(current_filters, function(f) f$id != filter_id)])
  })

  output$filter_cards_ui <- renderUI({
    current_filters <- filters()
    cols <- available_columns()
    if (length(current_filters) == 0) return(p("No filters added.", style = "color: #999;"))
    lapply(current_filters, function(f) {
      div(class = "filter-card", id = f$id,
          tags$span(class = "remove-btn", actionLink(paste0("remove_", f$id), icon("times"),
                    onclick = sprintf("Shiny.setInputValue('remove_filter', '%s', {priority: 'event'})", f$id))),
          selectInput(paste0(f$id, "_column"), "Column:", choices = c("Select..." = "", cols), selected = f$column, width = "100%"),
          selectInput(paste0(f$id, "_type"), "Filter Type:",
                      choices = c("Top N" = "top_n", "Specific Value" = "specific", "Score Threshold" = "threshold"),
                      selected = f$type, width = "100%"),
          conditionalPanel(sprintf("input['%s_type'] == 'top_n'", f$id),
                           fluidRow(column(6, numericInput(paste0(f$id, "_n"), "N:", value = f$n, min = 1, max = 1000, width = "100%")),
                                    column(6, selectInput(paste0(f$id, "_method"), "Method:",
                                                          choices = c("Max" = "max", "Mean" = "mean", "Sum" = "sum", "Hits" = "count_hits"),
                                                          selected = f$method, width = "100%")))),
          conditionalPanel(sprintf("input['%s_type'] == 'specific'", f$id), uiOutput(paste0(f$id, "_value_ui"))),
          conditionalPanel(sprintf("input['%s_type'] == 'threshold'", f$id),
                           numericInput(paste0(f$id, "_threshold"), "Min Score:", value = f$threshold, min = 0, max = 1, step = 0.05, width = "100%"))
      )
    })
  })

  observe({
    current_filters <- filters()
    obj <- current_obj()
    lapply(current_filters, function(f) {
      output[[paste0(f$id, "_value_ui")]] <- renderUI({
        col_input <- input[[paste0(f$id, "_column")]]
        if (is.null(col_input) || col_input == "" || is.null(obj)) return(NULL)
        if (!col_input %in% names(obj$data)) return(NULL)
        values <- sort(unique(obj$data[[col_input]])[!is.na(unique(obj$data[[col_input]]))])
        selectInput(paste0(f$id, "_value"), "Value:", choices = values, width = "100%")
      })
    })
  })

  observeEvent(input$apply_filters, {
    obj <- original_obj()
    req(obj)
    current_filters <- filters()
    for (f in current_filters) {
      col <- input[[paste0(f$id, "_column")]]
      type <- input[[paste0(f$id, "_type")]]
      if (is.null(col) || col == "") next
      tryCatch({
        if (type == "top_n") {
          n <- input[[paste0(f$id, "_n")]] %||% 10
          method <- input[[paste0(f$id, "_method")]] %||% "max"
          obj <- av_get_top(obj, n = n, group_by = col, method = method)
        } else if (type == "specific") {
          val <- input[[paste0(f$id, "_value")]]
          if (!is.null(val)) obj <- av_subset(obj, .data[[col]] == val, .description = paste0(col, " = ", val))
        } else if (type == "threshold") {
          thresh <- input[[paste0(f$id, "_threshold")]] %||% 0.5
          obj <- av_subset(obj, abs(score) >= thresh, .description = paste0("score >= ", thresh))
        }
      }, error = function(e) showNotification(paste("Filter error:", e$message), type = "error"))
    }
    if (nrow(obj$data) > 0) obj <- tryCatch(av_calc_enrichment(obj, run_wilcoxon = FALSE), error = function(e) obj)
    current_obj(obj)
    showNotification(paste("Filters applied. Rows:", nrow(obj$data)), type = "message")
  })

  observeEvent(input$reset_filters, {
    filters(list())
    filter_counter(0)
    current_obj(original_obj())
    showNotification("Filters reset.", type = "message")
  })

  output$breadcrumbs <- renderText({
    obj <- current_obj()
    if (is.null(obj)) return("No data loaded")
    history <- obj$meta$filter_history
    if (is.null(history) || length(history) == 0) return(paste0("All Data (", format(nrow(obj$data), big.mark = ","), ")"))
    crumbs <- paste0("All Data (", format(history[[1]]$n_before, big.mark = ","), ")")
    for (step in history) crumbs <- paste0(crumbs, " -> ", step$description, " (", format(step$n_after, big.mark = ","), ")")
    crumbs
  })

  output$qc_table <- renderDT({
    obj <- current_obj(); req(obj)
    datatable(av_qc_summary(obj), colnames = c("Metric", "Value"), options = list(dom = "t", pageLength = 10), rownames = FALSE)
  })

  output$qc_plot <- renderPlot({
    obj <- current_obj(); req(obj, nrow(obj$data) > 0)
    tryCatch(av_plot_qc_dist(obj), error = function(e) { plot.new(); text(0.5, 0.5, "Error") })
  })

  output$ridge_plot <- renderPlot({
    obj <- current_obj(); req(obj, nrow(obj$data) > 0)
    tryCatch(av_plot_ridges(obj), error = function(e) { plot.new(); text(0.5, 0.5, e$message) })
  })

  output$ecdf_plot <- renderPlot({
    obj <- current_obj(); req(obj, nrow(obj$data) > 0)
    tryCatch(av_plot_ecdf(obj, abs_score = TRUE), error = function(e) { plot.new(); text(0.5, 0.5, e$message) })
  })

  output$enrichment_scope <- renderText({
    obj <- current_obj(); if (is.null(obj)) return("")
    history <- obj$meta$filter_history
    if (is.null(history) || length(history) == 0) "Statistics on full dataset." else paste0("Subset: ", tail(history, 1)[[1]]$description)
  })

  output$enrichment_table <- renderDT({
    obj <- current_obj(); req(obj, !is.null(obj$stats$enrichment))
    datatable(obj$stats$enrichment, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE)
  })

  output$volcano_plot <- renderPlotly({
    obj <- current_obj(); req(obj, !is.null(obj$stats$enrichment))
    tryCatch(ggplotly(av_plot_volcano(obj)), error = function(e) plotly_empty())
  })

  output$gene_bar_plot <- renderPlot({
    obj <- current_obj(); req(obj, nrow(obj$data) > 0, "gene" %in% names(obj$data))
    tryCatch({
      genes <- av_aggregate_genes(obj, method = "max")
      ggplot(head(genes, 20), aes(x = reorder(gene, gene_score), y = gene_score)) +
        geom_col(fill = "steelblue") + coord_flip() +
        labs(title = "Top 20 Genes", x = NULL, y = "Max Score") + theme_minimal()
    }, error = function(e) { plot.new(); text(0.5, 0.5, e$message) })
  })

  output$gene_table <- renderDT({
    obj <- current_obj(); req(obj, nrow(obj$data) > 0, "gene" %in% names(obj$data))
    tryCatch(datatable(av_aggregate_genes(obj, method = "max"), options = list(pageLength = 10), rownames = FALSE), error = function(e) NULL)
  })

  output$data_table <- renderDT({
    obj <- current_obj(); req(obj)
    datatable(obj$data, options = list(pageLength = 25, scrollX = TRUE), rownames = FALSE, filter = "top")
  })

  output$download_data <- downloadHandler(
    filename = function() paste0("alphavar_filtered_", Sys.Date(), ".csv"),
    content = function(file) { obj <- current_obj(); write.csv(obj$data, file, row.names = FALSE) }
  )
}

shinyApp(ui = ui, server = server)
