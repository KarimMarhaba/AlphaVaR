# AlphaVaR Enterprise Shiny Explorer
# STRICT: NO calculation logic - only av_* function calls

library(shiny)
library(bslib)
library(DT)
library(plotly)
library(AlphaVaR)

# ============================================================================
# UI - Modern bslib Layout (Bootstrap 5)
# ============================================================================
ui <- page_sidebar(

  title = "AlphaVaR Explorer",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#2C3E50",
    secondary = "#18BC9C",
    success = "#18BC9C",
    info = "#3498DB",
    warning = "#F39C12",
    danger = "#E74C3C"
  ),
  
  # --- Sidebar: Filter Builder ---
  sidebar = sidebar(
    width = 320,
    title = "Filter Builder",
    
    # File Upload (only if no preloaded object)
    conditionalPanel(
      condition = "output.needs_upload",
      card(
        card_header("Data Import", class = "bg-primary text-white"),
        fileInput("csv_file", "Upload CSV", accept = ".csv"),
        helpText("Upload your AlphaGenome variant scores CSV.")
      )
    ),
    
    # Dynamic Filter Cards
    card(
      card_header("Active Filters", class = "bg-secondary text-white"),
      uiOutput("filter_cards_ui"),
      actionButton("add_filter_btn", "+ Add Filter", 
                   class = "btn-outline-primary btn-sm w-100 mt-2")
    ),
    
    # Apply / Reset Buttons
    layout_column_wrap(
      width = 1/2,
      actionButton("apply_filters", "Apply", class = "btn-success w-100"),
      actionButton("reset_filters", "Reset", class = "btn-warning w-100")
    ),
    
    hr(),
    
    # Download
    downloadButton("download_data", "Download Filtered CSV", class = "w-100")
  ),
  
  # --- Main Content ---
  # Breadcrumb Bar (Analysis Path)
  card(
    class = "mb-3",
    card_body(
      class = "py-2",
      tags$div(
        class = "d-flex align-items-center",
        tags$strong("Analysis Path: ", class = "me-2"),
        tags$code(textOutput("breadcrumbs", inline = TRUE), 
                  style = "font-size: 0.9em; background: #e9ecef; padding: 2px 8px; border-radius: 4px;")
      )
    )
  ),
  
  # Tabbed Content
  navset_card_tab(
    id = "main_tabs",
    
    # --- Tab 1: Dashboard (Home) ---
    nav_panel(
      title = "Dashboard",
      icon = icon("gauge-high"),
      
      # Value Boxes Row
      layout_column_wrap(
        width = 1/4,
        fill = FALSE,
        value_box(
          title = "Total Variants",
          value = textOutput("vb_variants"),
          showcase = icon("dna"),
          theme = "primary"
        ),
        value_box(
          title = "Genes",
          value = textOutput("vb_genes"),
          showcase = icon("sitemap"),
          theme = "secondary"
        ),
        value_box(
          title = "Modalities",
          value = textOutput("vb_modalities"),
          showcase = icon("layer-group"),
          theme = "info"
        ),
        value_box(
          title = "Mean Score",
          value = textOutput("vb_mean_score"),
          showcase = icon("chart-line"),
          theme = "success"
        )
      ),
      
      # Global Plots
      layout_column_wrap(
        width = 1/2,
        card(
          card_header("Cumulative Distribution (ECDF)"),
          plotOutput("dashboard_ecdf", height = "350px")
        ),
        card(
          card_header("Effect Directionality"),
          plotOutput("dashboard_directionality", height = "350px")
        )
      )
    ),
    
    # --- Tab 2: Deep Dive (Distributions) ---
    nav_panel(
      title = "Deep Dive",
      icon = icon("chart-area"),
      
      layout_column_wrap(
        width = 1/2,
        card(
          card_header("Score Distributions (Ridge Plot)"),
          plotOutput("ridge_plot", height = "500px")
        ),
        card(
          card_header("Enrichment Volcano"),
          plotlyOutput("volcano_plot", height = "500px")
        )
      )
    ),
    
    # --- Tab 3: Genomic View ---
    nav_panel(
      title = "Genomic View",
      icon = icon("dna"),
      
      card(
        card_header("Gene Locus Visualization"),
        layout_sidebar(
          sidebar = sidebar(
            width = 250,
            open = TRUE,
            selectInput("gene_select", "Select Gene:", choices = NULL),
            helpText("Genes are sorted by burden score (highest first).")
          ),
          plotOutput("locus_plot", height = "600px")
        )
      )
    ),
    
    # --- Tab 4: Data Explorer ---
    nav_panel(
      title = "Data Explorer",
      icon = icon("table"),
      
      card(
        card_header("Variant Data Table"),
        DTOutput("data_table")
      )
    ),
    
    # --- Tab 5: Report Generator ---
    nav_panel(
      title = "Report",
      icon = icon("file-pdf"),
      
      card(
        card_header("Generate Analysis Report", class = "bg-primary text-white"),
        card_body(
          layout_column_wrap(
            width = 1/2,
            div(
              h5("Report Configuration"),
              sliderInput("report_top_n", "Top N Genes for Deep-Dive:", 
                          min = 1, max = 20, value = 5, step = 1),
              checkboxInput("report_open", "Open report after generation", value = TRUE)
            ),
            div(
              h5("Current Data Summary"),
              verbatimTextOutput("report_summary")
            )
          ),
          hr(),
          downloadButton("download_report", "Generate HTML Report", 
                         class = "btn-success btn-lg w-100")
        )
      )
    )
  )
)

# ============================================================================
# SERVER - Strict: Only av_* function calls, NO dplyr/calculation logic
# ============================================================================
server <- function(input, output, session) {
  
  # --- Reactive Values ---
  original_obj <- reactiveVal(NULL)
  current_obj <- reactiveVal(NULL)
  filters <- reactiveVal(list())
  filter_counter <- reactiveVal(0)
  
  # --- Initialize from preload ---
  observe({
    preload <- getShinyOption("alphavar_preload")
    if (!is.null(preload) && is.null(original_obj())) {
      original_obj(preload)
      current_obj(preload)
    }
  })
  
  # --- File Upload Handler ---
  observeEvent(input$csv_file, {
    req(input$csv_file)
    tryCatch({
      obj <- av_import_csv(input$csv_file$datapath)
      obj <- av_calc_enrichment(obj, run_wilcoxon = FALSE)
      original_obj(obj)
      current_obj(obj)
      showNotification("Data imported successfully!", type = "message")
    }, error = function(e) {
      showNotification(paste("Import error:", e$message), type = "error")
    })
  })
  
  # --- Output: Needs Upload ---
  output$needs_upload <- reactive({
    is.null(original_obj())
  })
  outputOptions(output, "needs_upload", suspendWhenHidden = FALSE)
  
  # --- Available Columns for Filtering ---
  available_columns <- reactive({
    obj <- original_obj()
    if (is.null(obj)) return(character(0))
    
    col_names <- names(obj$data)
    # Detect categorical columns (character or factor)
    categorical <- col_names[vapply(obj$data, function(x) {
      is.character(x) || is.factor(x)
    }, logical(1))]
    
    setNames(categorical, gsub("_", " ", tools::toTitleCase(categorical)))
  })
  
  # --- Filter Builder: Add Filter ---
  observeEvent(input$add_filter_btn, {
    current_filters <- filters()
    counter <- filter_counter() + 1
    filter_counter(counter)
    
    new_filter <- list(
      id = paste0("filter_", counter),
      column = NULL,
      type = "top_n",
      n = 10,
      method = "max",
      value = NULL,
      threshold = 0.5
    )
    filters(c(current_filters, list(new_filter)))
  })
  
  # --- Filter Builder: Remove Filter ---
  observeEvent(input$remove_filter, {
    filter_id <- input$remove_filter
    current_filters <- filters()
    filters(current_filters[vapply(current_filters, function(f) f$id != filter_id, logical(1))])
  })
  
  # --- Filter Cards UI ---
  output$filter_cards_ui <- renderUI({
    current_filters <- filters()
    cols <- available_columns()
    
    if (length(current_filters) == 0) {
      return(tags$p("No filters added.", class = "text-muted"))
    }
    
    lapply(current_filters, function(f) {
      tags$div(
        class = "card mb-2",
        tags$div(
          class = "card-body p-2",
          tags$div(
            class = "d-flex justify-content-between align-items-start mb-2",
            tags$small(class = "text-muted", paste0("Filter #", gsub("filter_", "", f$id))),
            actionLink(
              paste0("remove_", f$id), 
              icon("times"), 
              class = "text-danger",
              onclick = sprintf("Shiny.setInputValue('remove_filter', '%s', {priority: 'event'})", f$id)
            )
          ),
          selectInput(
            paste0(f$id, "_column"), 
            "Column:", 
            choices = c("Select..." = "", cols), 
            selected = f$column, 
            width = "100%"
          ),
          selectInput(
            paste0(f$id, "_type"), 
            "Filter Type:",
            choices = c(
              "Top N" = "top_n", 
              "Specific Value" = "specific", 
              "Score Threshold" = "threshold"
            ),
            selected = f$type, 
            width = "100%"
          ),
          conditionalPanel(
            sprintf("input['%s_type'] == 'top_n'", f$id),
            layout_column_wrap(
              width = 1/2,
              numericInput(paste0(f$id, "_n"), "N:", value = f$n, min = 1, max = 1000, width = "100%"),
              selectInput(
                paste0(f$id, "_method"), 
                "Method:",
                choices = c("Max" = "max", "Mean" = "mean", "Sum" = "sum", "Hits" = "count_hits"),
                selected = f$method, 
                width = "100%"
              )
            )
          ),
          conditionalPanel(
            sprintf("input['%s_type'] == 'specific'", f$id),
            uiOutput(paste0(f$id, "_value_ui"))
          ),
          conditionalPanel(
            sprintf("input['%s_type'] == 'threshold'", f$id),
            numericInput(
              paste0(f$id, "_threshold"), 
              "Min Absolute Score:", 
              value = f$threshold, 
              min = 0, 
              max = 1, 
              step = 0.05, 
              width = "100%"
            )
          )
        )
      )
    })
  })
  
  # --- Dynamic Value UI for "Specific Value" Filter ---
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
  
  # --- Apply Filters ---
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
          n <- input[[paste0(f$id, "_n")]]
          if (is.null(n)) n <- 10
          method <- input[[paste0(f$id, "_method")]]
          if (is.null(method)) method <- "max"
          obj <- av_get_top(obj, n = n, group_by = col, method = method)
          
        } else if (type == "specific") {
          val <- input[[paste0(f$id, "_value")]]
          if (!is.null(val)) {
            obj <- av_subset(obj, .data[[col]] == val, .description = paste0(col, " = ", val))
          }
          
        } else if (type == "threshold") {
          thresh <- input[[paste0(f$id, "_threshold")]]
          if (is.null(thresh)) thresh <- 0.5
          obj <- av_subset(obj, abs(score) >= thresh, .description = paste0("score >= ", thresh))
        }
      }, error = function(e) {
        showNotification(paste("Filter error:", e$message), type = "error")
      })
    }
    
    # Recalculate enrichment on filtered data (using av_* function)
    if (nrow(obj$data) > 0) {
      obj <- tryCatch(
        av_calc_enrichment(obj, run_wilcoxon = FALSE),
        error = function(e) obj
      )
    }
    
    current_obj(obj)
    showNotification(paste("Filters applied. Rows:", nrow(obj$data)), type = "message")
  })
  
  # --- Reset Filters ---
  observeEvent(input$reset_filters, {
    filters(list())
    filter_counter(0)
    current_obj(original_obj())
    showNotification("Filters reset.", type = "message")
  })
  
  # --- Breadcrumbs ---
  output$breadcrumbs <- renderText({
    obj <- current_obj()
    if (is.null(obj)) return("No data loaded")
    
    history <- obj$meta$filter_history
    if (is.null(history) || length(history) == 0) {
      return(paste0("All Data (", format(nrow(obj$data), big.mark = ","), ")"))
    }
    
    crumbs <- paste0("All Data (", format(history[[1]]$n_before, big.mark = ","), ")")
    for (step in history) {
      crumbs <- paste0(crumbs, " -> ", step$description, " (", format(step$n_after, big.mark = ","), ")")
    }
    crumbs
  })
  
  # =========================================================================
  # Tab 1: DASHBOARD - Value Boxes and Global Plots
  # =========================================================================
  
  # QC Summary (cached)
  qc_data <- reactive({
    obj <- current_obj()
    req(obj)
    av_qc_summary(obj)
  })
  
  output$vb_variants <- renderText({
    qc <- qc_data()
    format(as.numeric(qc$value[qc$metric == "n_variants"]), big.mark = ",")
  })
  
  output$vb_genes <- renderText({
    qc <- qc_data()
    val <- qc$value[qc$metric == "n_genes"]
    if (length(val) == 0 || is.na(val)) return("N/A")
    format(as.numeric(val), big.mark = ",")
  })
  
  output$vb_modalities <- renderText({
    qc <- qc_data()
    val <- qc$value[qc$metric == "n_modalities"]
    if (length(val) == 0 || is.na(val)) return("N/A")
    as.character(val)
  })
  
  output$vb_mean_score <- renderText({
    qc <- qc_data()
    val <- qc$value[qc$metric == "mean_score"]
    if (length(val) == 0 || is.na(val)) return("N/A")
    round(as.numeric(val), 3)
  })
  
  output$dashboard_ecdf <- renderPlot({
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)
    tryCatch(
      av_plot_ecdf(obj, abs_score = TRUE),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Error:", e$message), col = "red")
      }
    )
  })
  
  output$dashboard_directionality <- renderPlot({
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)
    
    # Check if modality column exists
    facet_col <- if ("modality" %in% names(obj$data)) "modality" else NULL
    
    tryCatch({
      if (!is.null(facet_col)) {
        av_plot_directionality(obj, facet_by = facet_col)
      } else {
        # Fallback: simple histogram without faceting
        av_plot_qc_dist(obj, type = "histogram")
      }
    }, error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error:", e$message), col = "red")
    })
  })
  
  # =========================================================================
  # Tab 2: DEEP DIVE - Ridge Plot & Volcano
  # =========================================================================
  
  output$ridge_plot <- renderPlot({
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)
    tryCatch(
      av_plot_ridges(obj, abs_score = TRUE),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Error:", e$message), col = "red")
      }
    )
  })
  
  output$volcano_plot <- renderPlotly({
    obj <- current_obj()
    req(obj, !is.null(obj$stats$enrichment))
    tryCatch(
      plotly::ggplotly(av_plot_volcano(obj)),
      error = function(e) plotly::plotly_empty()
    )
  })
  
  # =========================================================================
  # Tab 3: GENOMIC VIEW - Locus Plot
  # =========================================================================
  
  # Update gene selector based on data
  observe({
    obj <- current_obj()
    req(obj, "gene" %in% names(obj$data))
    
    # Get genes sorted by burden (using av_aggregate_genes)
    genes <- tryCatch({
      agg <- av_aggregate_genes(obj, method = "max")
      agg$gene
    }, error = function(e) {
      unique(obj$data$gene)
    })
    
    updateSelectInput(session, "gene_select", choices = genes)
  })
  
  output$locus_plot <- renderPlot({
    obj <- current_obj()
    gene <- input$gene_select
    
    req(obj, gene, "coords" %in% names(obj$data))
    
    tryCatch(
      av_plot_locus(obj, gene_name = gene),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Error:", e$message), col = "red")
      }
    )
  })
  
  # =========================================================================
  # Tab 4: DATA EXPLORER
  # =========================================================================
  
  output$data_table <- renderDT({
    obj <- current_obj()
    req(obj)
    
    DT::datatable(
      obj$data,
      options = list(
        pageLength = 25,
        scrollX = TRUE,
        dom = "Bfrtip",
        buttons = c("copy", "csv", "excel")
      ),
      rownames = FALSE,
      filter = "top",
      class = "compact stripe hover"
    )
  })
  
  # =========================================================================
  # Tab 5: REPORT GENERATOR
  # =========================================================================
  
  output$report_summary <- renderPrint({
    obj <- current_obj()
    req(obj)
    
    cat("Current Dataset:\n")
    cat("- Variants:", nrow(obj$data), "\n")
    cat("- Filter steps:", length(obj$meta$filter_history), "\n")
    cat("- Statistics computed:", !is.null(obj$stats$enrichment), "\n")
  })
  
  output$download_report <- downloadHandler(
    filename = function() {
      paste0("AlphaVaR_Report_", Sys.Date(), ".html")
    },
    content = function(file) {
      obj <- current_obj()
      req(obj)
      
      top_n <- input$report_top_n
      
      withProgress(message = "Generating report...", {
        av_create_report(
          obj,
          output_file = file,
          open = FALSE,
          top_n_genes = top_n
        )
      })
    }
  )
  
  # =========================================================================
  # DOWNLOADS
  # =========================================================================
  
  output$download_data <- downloadHandler(
    filename = function() {
      paste0("alphavar_filtered_", Sys.Date(), ".csv")
    },
    content = function(file) {
      obj <- current_obj()
      req(obj)
      write.csv(obj$data, file, row.names = FALSE)
    }
  )
}

# ============================================================================
# RUN APP
# ============================================================================
shinyApp(ui = ui, server = server)
