# AlphaVaR Enterprise Shiny Explorer
# STRICT: NO calculation logic - only av_* function calls

library(shiny)
library(bslib)
library(DT)
library(plotly)
library(shinyjs)
library(rlang)
# Load AlphaVaR only if not already loaded (e.g. via devtools::load_all()).
# This prevents overwriting the dev namespace with the stale installed version.
if (!isNamespaceLoaded("AlphaVaR")) {
  library(AlphaVaR)
}

# ============================================================================
# UI - Modern bslib Layout (Bootstrap 5)
# ============================================================================
ui <- page_sidebar(

  title = "AlphaVaR Explorer: Interactive Analysis of AlphaGenome Variant Effect Predictions",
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
  fillable = FALSE,

  # --- Busy indicators for all recalculating outputs (bslib native) ---
  useBusyIndicators(),

  # --- shinyjs for dynamic CSS class toggling (A3 visual confirmation) ---
  shinyjs::useShinyjs(),

  # --- TASK_33: Global CSS Fixes ---
  tags$head(tags$style(HTML("
    /* Sidebar help icons: white on dark card headers */
    .sidebar .card-header .btn-link {
      color: white !important;
    }
    /* bslib busy spinners: white on Dashboard value boxes */
    .bslib-value-box {
      --shiny-spinner-color: white;
    }
  "))),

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
    
    # TASK_10: Global Score Switcher
    card(
      card_header(
        class = "bg-info text-white",
        tags$div(
          class = "d-flex align-items-center",
          tags$span("Score Metric"),
          av_ui_help_popover("ui_score_switcher")
        )
      ),
      selectInput(
        "metric_type",
        "Active Score:",
        choices = c(
          "Quantile Score (Rarity)" = "quantile",
          "Raw Score (Magnitude)" = "raw"
        ),
        selected = "quantile"
      )
    ),
    
    hr(),
    
    # Dynamic Filter Cards
    card(
      card_header(
        class = "bg-secondary text-white",
        tags$div(
          class = "d-flex align-items-center",
          tags$span("Active Filters"),
          av_ui_help_popover("ui_filter_builder")
        )
      ),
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
    downloadButton("download_data", "Download Filtered CSV", class = "w-100"),

    hr(),

    # --- Cohort Builder ---
    bslib::card(
      bslib::card_header(
        class = "bg-primary text-white",
        tags$div(
          class = "d-flex align-items-center",
          tags$span(icon("tags"), " Cohort Builder"),
          av_ui_help_popover("ui_cohort_builder")
        )
      ),
      bslib::card_body(
        class = "p-2",
        textInput("cohort_name", "Cohort Name",
                  placeholder = "e.g., Brain_High_ATAC"),
        radioButtons("cohort_scope", "Tagging Scope",
                     choices = c("Exact Rows Only"       = "rows",
                                 "All Rows for Variant"  = "variants"),
                     inline = TRUE),
        actionButton("save_cohort_btn", "Tag Current Data",
                     icon = icon("tags"),
                     class = "btn-success w-100"),
        actionButton("reset_cohort_btn", "Reset Cohorts",
                     icon = icon("trash"),
                     class = "btn-outline-danger w-100 mt-2"),
        uiOutput("cohort_summary")
      )
    )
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
      value = "dashboard",
      icon = icon("gauge-high"),
      
      av_ui_tab_intro("tab_dashboard"),
      
      # Value Boxes Row
      layout_column_wrap(
        width = 1/5,
        fill = FALSE,
        value_box(
          title = "Total Entries",
          value = textOutput("vb_entries"),
          showcase = icon("table"),
          theme = "primary"
        ),
        value_box(
          title = "Unique Variants",
          value = textOutput("vb_variants"),
          showcase = icon("dna"),
          theme = "purple"
        ),
        value_box(
          title = "Genes",
          value = textOutput("vb_genes"),
          showcase = icon("sitemap"),
          theme = "orange"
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
      
      # --- QC Zone: Technical Health ---
      tags$h6(class = "text-muted mt-3 mb-2", icon("stethoscope"), " Quality Control"),
      layout_column_wrap(
        width = 1/2,
        av_ui_plot_card(
          output_id = "dashboard_ecdf",
          plot_id = "ecdf",
          height = "450px",
          output_type = "plotly",
          sidebar = sidebar(
            width = 220,
            open = FALSE,
            position = "right",
            selectInput("ecdf_group_by", "Group by:", choices = NULL),
            checkboxGroupInput("ecdf_filter_groups", "Show groups:", choices = NULL),
            actionButton("ecdf_select_all", "Select All", class = "btn-sm btn-outline-secondary mb-1"),
            actionButton("ecdf_select_none", "Select None", class = "btn-sm btn-outline-secondary")
          )
        ),
        av_ui_plot_card(
          output_id = "dashboard_saturation",
          plot_id = "score_hybrid",
          height = "450px"
        )
      ),
      
      # --- Biology Zone: Biological Signal ---
      tags$h6(class = "text-muted mt-3 mb-2", icon("dna"), " Biological Signal"),
      layout_column_wrap(
        width = 1/2,
        av_ui_plot_card(
          output_id = "dashboard_interval",
          plot_id = "interval",
          height = "450px"
        ),
        av_ui_plot_card(
          output_id = "dashboard_directionality",
          plot_id = "directionality",
          output_type = "plotly",
          height = "auto",
          max_height = "550px",
          sidebar = sidebar(
            width = 220,
            open = FALSE,
            position = "right",
            selectInput("dir_facet_by", "Facet by:", choices = NULL),
            checkboxGroupInput("dir_filter_groups", "Show groups:", choices = NULL),
            actionButton("dir_select_all", "Select All", class = "btn-sm btn-outline-secondary mb-1"),
            actionButton("dir_select_none", "Select None", class = "btn-sm btn-outline-secondary")
          )
        )
      )
    ),
    
    # --- Tab 2: Biological Landscape (TASK_14) ---
    nav_panel(
      title = "Biological Landscape",
      value = "landscape",
      icon = icon("map"),
      
      av_ui_tab_intro("tab_landscape"),
      
      # Annotation Guard
      conditionalPanel(
        condition = "!output.has_annotation",
        card(
          card_body(
            class = "text-center py-5",
            tags$h5(class = "text-muted", icon("triangle-exclamation"), " No Annotation Data"),
            tags$p("Run ", tags$code("av_annotate_genes(obj)"), " first to annotate variants with genomic context."),
            tags$p(class = "text-muted", "The Biological Landscape tab requires columns: ",
                   tags$code("region_type"), ", ", tags$code("dist_to_tss"), "."),
            # B1: In-app annotation trigger
            actionButton("run_annotation", "Annotate Variants",
                         icon = icon("dna"), class = "btn-primary mt-3")
          )
        )
      ),
      
      conditionalPanel(
        condition = "output.has_annotation",
        
        # Row 1: Region + TSS
        layout_column_wrap(
          width = 1/2,
          av_ui_plot_card(
            output_id = "landscape_region",
            plot_id = "annotation_region",
            height = "420px"
          ),
          av_ui_plot_card(
            output_id = "landscape_tss",
            plot_id = "annotation_tss",
            height = "420px"
          )
        ),
        
        # Row 2: Custom regions
        av_ui_plot_card(
          output_id = "landscape_custom",
          plot_id = "annotation_custom",
          height = "380px"
        )
      )
    ),
    
    # --- Tab 2b: Causal Prioritization (TASK_shiny_tab_prioritization) ---
    nav_panel(
      title = "Causal Prioritization",
      value = "prioritization",
      icon = icon("bullseye"),
      
      av_ui_tab_intro("tab_prioritization"),
      
      layout_sidebar(
        sidebar = sidebar(
          width = 300,
          open = TRUE,
          title = tags$div(
            class = "d-flex align-items-center",
            tags$span("Prioritization Settings"),
            av_ui_help_popover("ui_prio_settings")
          ),
          
          actionButton("run_prioritization",
                       "Run Full Prioritization Pipeline",
                       class = "btn-primary w-100 mb-3",
                       icon = icon("play")),
          helpText(
            "Runs: Regulatory Impact \u2192 Specificity \u2192",
            "Target Mapping \u2192 Multi-Criteria Prioritization.",
            "Heavy computation \u2014 click once."
          )
        ),
        
        # --- Guard: No prioritization yet ---
        conditionalPanel(
          condition = "!output.has_prioritization",
          card(
            card_body(
              class = "text-center py-5",
              tags$h5(class = "text-muted",
                      icon("triangle-exclamation"),
                      " No Prioritization Data"),
              tags$p("Click ",
                     tags$strong("Run Full Prioritization Pipeline"),
                     " in the sidebar to compute causal evidence scores."),
              tags$p(class = "text-muted small",
                     "This runs: av_summarize (per variant) \u2192 ",
                     "av_calc_specificity \u2192 av_map_targets \u2192 ",
                     "av_prioritize.")
            )
          )
        ),
        
        # --- Results (shown when prioritization is available) ---
        conditionalPanel(
          condition = "output.has_prioritization",
          
          # Row 1: Value Boxes
          layout_column_wrap(
            width = 1/4,
            fill = FALSE,
            value_box(
              title = "Top Variant",
              value = textOutput("vb_top_variant"),
              showcase = icon("crosshairs"),
              theme = "primary"
            ),
            value_box(
              title = "Target Gene",
              value = textOutput("vb_target_gene"),
              showcase = icon("dna"),
              theme = "success"
            ),
            value_box(
              title = "Top Tissue",
              value = textOutput("vb_top_tissue"),
              showcase = icon("heart-pulse"),
              theme = "info"
            ),
            value_box(
              title = "Pareto Front",
              value = textOutput("vb_pareto_count"),
              showcase = icon("award"),
              theme = "warning"
            )
          ),
          
          # Row 2: Visualizations (side-by-side)
          layout_column_wrap(
            width = 1/2,
            card(
              card_header("Pleiotropy vs. Impact"),
              card_body(
                plotly::plotlyOutput("prio_pleiotropy_scatter",
                                    height = "420px")
              )
            ),
            card(
              card_header("Tissue Enrichment (Fisher)"),
              card_body(
                plotly::plotlyOutput("prio_tissue_enrichment_bar",
                                    height = "420px")
              )
            )
          ),
          
          # Row 3: Data Table
          card(
            card_header("Variant Prioritization Table"),
            card_body(
              DT::DTOutput("prio_summary_table")
            )
          )
        )
      )
    ),
    
    # --- Tab 3: Single-Group Enrichment (formerly Deep Dive) ---
    nav_panel(
      title = "Single-Group Enrichment",
      value = "enrichment",
      icon = icon("chart-area"),
      
      av_ui_tab_intro("tab_enrichment"),
      
      layout_column_wrap(
        width = 1/2,
        av_ui_plot_card(
          output_id = "ridge_plot",
          plot_id = "ridges",
          # Static: ggridges' gradient fill expands to ~9000 plotly traces and takes
          # over four minutes to build. Rendered as an image it takes half a second
          # and keeps the gradient.
          output_type = "plot",
          height = "500px",
          sidebar = sidebar(
            width = 220,
            open = FALSE,
            position = "right",
            selectInput("ridge_group_by", "Group by:", choices = NULL),
            checkboxGroupInput("ridge_filter_groups", "Show groups:", choices = NULL),
            actionButton("ridge_select_all", "Select All", class = "btn-sm btn-outline-secondary mb-1"),
            actionButton("ridge_select_none", "Select None", class = "btn-sm btn-outline-secondary")
          )
        ),
        av_ui_plot_card(
          output_id = "volcano_plot",
          plot_id = "volcano",
          height = "500px",
          output_type = "plotly",
          sidebar = sidebar(
            width = 220,
            open = FALSE,
            position = "right",
            selectInput("volcano_group_by", "Group by:", choices = NULL),
            checkboxGroupInput("volcano_filter_groups", "Show groups:", choices = NULL),
            actionButton("volcano_select_all", "Select All", class = "btn-sm btn-outline-secondary mb-1"),
            actionButton("volcano_select_none", "Select None", class = "btn-sm btn-outline-secondary"),
            hr(),
            # 0.95 is the package-wide hit definition (top 5% of the quantile
            # distribution) used by av_calc_enrichment(), av_summarize(),
            # av_calc_specificity() and av_map_targets(). Keeping the app on the
            # same value makes in-app results reproducible outside the app.
            sliderInput("volcano_threshold", "Score Threshold:",
                        min = 0, max = 1, value = 0.95, step = 0.05),
            sliderInput("volcano_fdr", "FDR Cutoff:",
                        min = 0.01, max = 0.2, value = 0.05, step = 0.01),
            helpText("Threshold: quantile-score cutoff that defines a",
                     "'high-scoring' variant for the Fisher test. Default 0.95",
                     "matches the scripted pipeline; the value in use is printed",
                     "in the plot title of both enrichment cards.",
                     "Both cards require the quantile score: raw_score is",
                     "unbounded and has no defensible absolute hit threshold.")
          )
        )
      ),

      # Enrichment Bar Chart (TASK_17) — primary enrichment summary
      av_ui_plot_card(
        output_id = "enrichment_bar_plot",
        plot_id = "enrichment_bar",
        height = "500px",
        output_type = "plotly"
      ),

      # Group Comparison Boxplot (TASK_11)
      av_ui_plot_card(
        output_id = "bp_plot",
        plot_id = "ranking",
        output_type = "plotly",
        height = "500px",
        sidebar = sidebar(
          width = 250,
          open = FALSE,
          position = "right",
          selectInput("bp_group", "Group by:",
                      choices = NULL),
          selectizeInput("bp_filter", "Filter groups:",
                         choices = NULL, multiple = TRUE,
                         options = list(placeholder = "All groups shown")),
          radioButtons("bp_orient", "Orientation:",
                       choices = c("Horizontal" = "horizontal",
                                   "Vertical" = "vertical"),
                       inline = TRUE),
          checkboxInput("bp_jitter", "Show data points", value = FALSE),
          checkboxInput("bp_abs_score", "Absolute scores", value = TRUE)
        )
      )
    ),
    
    # --- Tab 3b: Group Comparison (Differential Analysis, Phase A) ---
    nav_panel(
      title = "Group Comparison",
      value = "comparison",
      icon = icon("chart-column"),
      
      av_ui_tab_intro("tab_comparison"),
      
      layout_sidebar(
        sidebar = sidebar(
          width = 300,
          open = TRUE,
          title = tags$div(
            class = "d-flex align-items-center",
            tags$span("Analysis Settings"),
            av_ui_help_popover("ui_comp_settings")
          ),
          
          selectInput("comp_mode", "Analysis Mode",
            choices = c(
              "All vs All (Pairwise)" = "pairwise",
              "Compare vs. Reference" = "reference",
              "Top N Intersection" = "intersection"
            )
          ),
          selectInput("comp_group_by", "Split Data By (Groups)",
            choices = NULL
          ),
          selectInput("comp_item_by", "Compare Items (e.g., genes)",
            choices = NULL
          ),
          # Conditional: only visible when mode == "reference"
          conditionalPanel(
            condition = "input.comp_mode == 'reference'",
            selectInput("comp_ref_level", "Reference Level",
              choices = NULL
            )
          ),
          # Min n — hidden in intersection mode
          conditionalPanel(
            condition = "input.comp_mode != 'intersection'",
            numericInput("comp_min_n", "Min. items per group",
              value = 5, min = 2, max = 50
            )
          ),
          # Top N — only shown in intersection mode
          conditionalPanel(
            condition = "input.comp_mode == 'intersection'",
            numericInput("comp_top_n", "Top N per group",
              value = 50, min = 5, max = 500
            )
          ),
          checkboxInput("comp_abs_score", "Use Absolute Scores",
            value = TRUE
          ),
          actionButton("comp_run_btn", "Run Analysis",
            class = "btn-primary w-100", icon = icon("play")
          )
        ),
        
        # Main panel: warnings + dynamic content
        uiOutput("comp_stale_warning"),
        uiOutput("comp_dropped_info"),
        uiOutput("comp_empty_state"),
        uiOutput("comp_main_content")
      )
    ),
    
    # --- Tab 3: Genomic View (Gene Impact Dashboard, TASK_18) ---
    nav_panel(
      title = "Genomic View",
      value = "genomic_view",
      icon = icon("dna"),
      
      av_ui_tab_intro("tab_genomic_view"),
      
      # Warning shown when gene annotation is not available
      conditionalPanel(
        condition = "!output.has_genes",
        tags$div(
          class = "alert alert-warning m-4",
          icon("triangle-exclamation"),
          tags$strong(" No gene mapping available."),
          tags$p(
            "Please run gene annotation first.",
            "Navigate to the ", tags$em("Biological Landscape"),
            " tab and click ", tags$strong("Annotate Variants"),
            " to compute genomic annotations."
          )
        )
      ),
      
      # Main content shown only when gene data exists
      conditionalPanel(
        condition = "output.has_genes",
        layout_sidebar(
          sidebar = sidebar(
            width = 280,
            open = TRUE,
            title = "Gene Selection",
            selectInput("gene_select", "Select Gene:", choices = NULL),
            helpText("Genes are sorted by gene impact score (highest first)."),
            hr(),
            tags$h6("Gene Leaderboard", class = "text-muted"),
            DTOutput("gene_leaderboard", height = "350px")
          ),
          
          # Panel A: Locus Plot (dynamic height like Directionality, TASK_24/25)
          av_ui_plot_card(
            output_id = "locus_plot",
            plot_id = "locus",
            height = "auto",
            max_height = "800px"
          ),
          
          # Panel B: Gene vs Background Density
          av_ui_plot_card(
            output_id = "gene_vs_bg_plot",
            plot_id = "gene_vs_background",
            output_type = "plotly",
            height = "350px"
          )
        )
      )
    ),
    
    # --- Tab 5: Data Explorer ---
    nav_panel(
      title = "Data Explorer",
      value = "data_explorer",
      icon = icon("table"),
      
      av_ui_tab_intro("tab_data_explorer"),
      
      card(
        card_header("Variant Data Table"),
        card_body(
          DTOutput("data_table")
        )
      )
    ),
    
    # --- Tab 7: Report Builder (Phase B - TASK_24) ---
    nav_panel(
      title = "Report",
      value = "report",
      icon = icon("file-pdf"),
      av_ui_tab_intro("tab_report"),
      av_ui_report_builder()
    ),
    
    # (end of nav_panels)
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
  filter_trigger <- reactiveVal(0)  # increment to force filter re-application
  prioritization_base <- reactiveVal(NULL)      # TASK_prio: Stage 1 cache

  tissue_enrichment_res <- reactiveVal(NULL)     # TASK_prio: isolated tissue enrichment

  # TASK_shiny_fixes A2: Cache enrichment for both score types → instant switch
  enrichment_cache <- reactiveValues(quantile = NULL, raw = NULL)

  .cache_score_type <- function(obj) {
    if ((obj$meta$active_score %||% "quantile_score") == "raw_score") "raw" else "quantile"
  }

  # Helper: pre-compute enrichment for both score types and populate cache.
  # `obj` should already have enrichment for its current active score.
  .populate_enrichment_cache <- function(obj) {
    current_type <- .cache_score_type(obj)
    other_type   <- if (current_type == "quantile") "raw" else "quantile"

    # Store enriched object for current score type
    enrichment_cache[[current_type]] <- obj

    # Compute for the other score type (if raw_score column exists)
    if ("raw_score" %in% names(obj$data)) {
      tryCatch({
        other_obj <- av_set_active_score(obj, score_type = other_type)
        other_obj <- av_calc_enrichment(other_obj)
        enrichment_cache[[other_type]] <- other_obj
      }, error = function(e) {
        enrichment_cache[[other_type]] <- NULL
      })
    }
  }

  # Helper for objects carrying stats beyond enrichment (prioritization, targets,
  # specificity). Pre-warming the sibling score type would mean rerunning that whole
  # pipeline, and av_set_active_score() clears $stats anyway. So the sibling entry is
  # dropped and recomputed lazily on switch; keeping the stale one silently discarded
  # every prioritization result the moment the user changed the score.
  .refresh_enrichment_cache <- function(obj) {
    current_type <- .cache_score_type(obj)
    enrichment_cache[[current_type]] <- obj
    enrichment_cache[[if (current_type == "quantile") "raw" else "quantile"]] <- NULL
  }

  # --- Filter Application Helper (reusable for apply_filters + cohort save) ---
  .apply_filters_to_base <- function() {
    obj <- original_obj()
    req(obj)
    current_filters <- filters()
    for (f in current_filters) {
      col  <- input[[paste0(f$id, "_column")]]
      type <- input[[paste0(f$id, "_type")]]
      if (is.null(col) || col == "") next
      tryCatch({
        if (type == "top_n") {
          n      <- input[[paste0(f$id, "_n")]]      %||% 10L
          method <- input[[paste0(f$id, "_method")]] %||% "max"
          obj <- av_get_top(obj, n = n, group_by = col, method = method)
        } else if (type == "specific") {
          val <- input[[paste0(f$id, "_value")]]
          if (!is.null(val))
            obj <- av_subset(obj, .data[[col]] == val,
                             .description = paste0(col, " = ", val))
        } else if (type == "threshold") {
          # Same hit definition as the rest of the package (top 5% quantile rarity).
          thresh <- input[[paste0(f$id, "_threshold")]] %||% 0.95
          score_col <- get_sc(obj)
          obj <- av_subset(obj, abs(.data[[score_col]]) >= thresh,
                           .description = paste0("|", score_col, "| >= ", thresh))
        }
      }, error = function(e) {
        showNotification(paste("Filter error:", e$message), type = "error")
      })
    }
    if (nrow(obj$data) > 0) {
      obj <- tryCatch(av_calc_enrichment(obj),
                      error = function(e) obj)
    }
    current_obj(obj)
    # A2: Invalidate and repopulate enrichment cache after filter changes
    .populate_enrichment_cache(obj)
  }
  
  # --- Debounced Inputs (Performance: prevent reactive cascades) ---
  volcano_threshold_d <- shiny::debounce(
    shiny::reactive(input$volcano_threshold), millis = 300
  )
  volcano_fdr_d <- shiny::debounce(
    shiny::reactive(input$volcano_fdr), millis = 300
  )
  
  # --- TASK_10: Score Switcher Observer (A2: uses enrichment cache) ---
  observeEvent(input$metric_type, {
    obj <- current_obj()
    req(obj)
    
    score_type <- input$metric_type
    
    tryCatch({
      # A2: Try to swap from pre-computed cache first (instant)
      cached <- enrichment_cache[[score_type]]
      if (!is.null(cached)) {
        current_obj(cached)
      } else {
        # Fallback: compute synchronously if cache miss
        obj <- av_set_active_score(obj, score_type = score_type)
        if (nrow(obj$data) > 0) {
          obj <- av_calc_enrichment(obj)
        }
        current_obj(obj)
        # Store in cache for next time
        enrichment_cache[[score_type]] <- obj
      }
      
      score_label <- if (score_type == "quantile") "Quantile Score" else "Raw Score"
      showNotification(
        paste0("Switched to ", score_label, "."),
        type = "message"
      )
    }, error = function(e) {
      showNotification(paste("Score switch error:", e$message), type = "error")
    })
  })
  
  # --- Initialize from preload ---
  observe({
    preload <- getShinyOption("alphavar_preload")
    if (!is.null(preload) && is.null(original_obj())) {
      # Calculate enrichment if not already present
      if (is.null(preload$stats$comparisons[["enrichment"]])) {
        preload <- tryCatch(
          av_calc_enrichment(preload),
          error = function(e) preload
        )
      }
      original_obj(preload)
      current_obj(preload)
      # A2: Pre-compute enrichment for both score types
      .populate_enrichment_cache(preload)
    }
  })
  
  # --- File Upload Handler ---
  observeEvent(input$csv_file, {
    req(input$csv_file)
    tryCatch({
      obj <- av_import_csv(input$csv_file$datapath)
      obj <- av_calc_enrichment(obj)
      original_obj(obj)
      current_obj(obj)
      # A2: Pre-compute enrichment for both score types
      .populate_enrichment_cache(obj)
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
      threshold = 0.95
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
      # Preserve current input values if they exist (prevents reset on re-render)
      current_column <- isolate(input[[paste0(f$id, "_column")]]) %||% f$column
      current_type <- isolate(input[[paste0(f$id, "_type")]]) %||% f$type
      current_n <- isolate(input[[paste0(f$id, "_n")]]) %||% f$n
      current_method <- isolate(input[[paste0(f$id, "_method")]]) %||% f$method
      current_threshold <- isolate(input[[paste0(f$id, "_threshold")]]) %||% f$threshold
      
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
            selected = current_column, 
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
            selected = current_type, 
            width = "100%"
          ),
          conditionalPanel(
            sprintf("input['%s_type'] == 'top_n'", f$id),
            layout_column_wrap(
              width = 1/2,
              numericInput(paste0(f$id, "_n"), "N:", value = current_n, min = 1, max = 1000, width = "100%"),
              selectInput(
                paste0(f$id, "_method"), 
                "Method:",
                choices = c("Max" = "max", "Mean" = "mean", "Sum" = "sum", "Hits" = "count_hits"),
                selected = current_method, 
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
              value = current_threshold, 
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
    req(original_obj())
    .apply_filters_to_base()
    showNotification(paste("Filters applied. Rows:", nrow(current_obj()$data)),
                     type = "message")
  })

  # Rehydration: re-apply filters whenever filter_trigger increments
  observeEvent(filter_trigger(), {
    req(original_obj(), filter_trigger() > 0)
    .apply_filters_to_base()
  })

  # --- Reset Filters ---
  observeEvent(input$reset_filters, {
    filters(list())
    filter_counter(0)
    current_obj(original_obj())
    showNotification("Filters reset.", type = "message")
  })

  # --- Cohort Builder: Save ---
  observeEvent(input$save_cohort_btn, {
    req(input$cohort_name, original_obj(), current_obj())
    cohort_nm <- trimws(input$cohort_name)
    if (nchar(cohort_nm) == 0) {
      showNotification("Cohort name cannot be empty.", type = "error")
      return()
    }
    tryCatch({
      updated <- av_tag_cohort(
        obj          = original_obj(),
        filtered_obj = current_obj(),
        cohort_name  = cohort_nm,
        scope        = input$cohort_scope
      )
      overwritten <- attr(updated, "cohort_overwrite_count") %||% 0L
      original_obj(updated)
      filter_trigger(filter_trigger() + 1L)  # trigger rehydration
      if (overwritten > 0) {
        showNotification(
          paste0("Cohort '", cohort_nm, "' saved. ",
                 overwritten, " row(s) were reassigned from a previous cohort."),
          type = "warning", duration = 6
        )
      } else {
        n_tagged <- sum(updated$data[["custom_cohort"]] == cohort_nm,
                        na.rm = TRUE)
        showNotification(
          paste0("Cohort '", cohort_nm, "' saved (", n_tagged, " rows tagged)."),
          type = "message"
        )
      }
    }, error = function(e) {
      showNotification(paste("Cohort error:", e$message), type = "error")
    })
  })

  # --- Cohort Builder: Reset ---
  observeEvent(input$reset_cohort_btn, {
    base <- original_obj()
    req(base)
    if ("custom_cohort" %in% names(base$data)) {
      base$data[["custom_cohort"]] <- NULL
      base$stats <- list()
      original_obj(base)
      filter_trigger(filter_trigger() + 1L)
      showNotification("All cohorts reset.", type = "message")
    } else {
      showNotification("No cohorts to reset.", type = "warning")
    }
  })

  # --- Cohort Summary UI ---
  output$cohort_summary <- renderUI({
    base <- original_obj()
    req(base)
    if (!"custom_cohort" %in% names(base$data)) return(NULL)
    tbl <- sort(table(base$data[["custom_cohort"]]), decreasing = TRUE)
    rows <- lapply(names(tbl), function(nm) {
      tags$tr(
        tags$td(tags$code(nm, style = "font-size:0.8em")),
        tags$td(class = "text-end", tbl[[nm]])
      )
    })
    tags$div(
      class = "mt-3",
      tags$table(
        class = "table table-sm table-borderless mb-0",
        style = "font-size:0.85em",
        tags$thead(tags$tr(
          tags$th("Cohort"), tags$th(class = "text-end", "Rows")
        )),
        tags$tbody(rows)
      )
    )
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
    av_overview_summary(obj)
  })
  
  output$vb_entries <- renderText({
    qc  <- qc_data()
    row <- qc$summary[qc$summary$field == "entries", ]
    if (nrow(row) == 0L) return("N/A")
    format(as.integer(row$n_unique[[1L]]), big.mark = ",")
  })

  output$vb_variants <- renderText({
    obj <- current_obj()
    req(obj)
    if (!"variant_id" %in% names(obj$data)) return("N/A")
    n_unique <- dplyr::n_distinct(obj$data$variant_id, na.rm = TRUE)
    format(n_unique, big.mark = ",")
  })

  output$vb_genes <- renderText({
    qc  <- qc_data()
    row <- qc$summary[qc$summary$field == "gene_name", ]
    if (nrow(row) == 0L || row$n_unique[[1L]] == 0L) return("N/A")
    format(as.integer(row$n_unique[[1L]]), big.mark = ",")
  })

  output$vb_modalities <- renderText({
    qc  <- qc_data()
    row <- qc$summary[qc$summary$field == "output_type", ]
    if (nrow(row) == 0L) return("N/A")
    as.character(as.integer(row$n_unique[[1L]]))
  })

  output$vb_mean_score <- renderText({
    qc <- qc_data()
    if (is.na(qc$mean_score)) return("N/A")
    round(qc$mean_score, 3L)
  })
  
  # --- Interval Plot (UCSC-style genome browser view) ---
  p_dashboard_interval <- function() {
    obj <- current_obj()
    # Same column requirement the card body reports on screen: the export must
    # stay silent here rather than hand ggsave an error.
    req(obj, nrow(obj$data) > 0,
        all(c("scored_interval", "variant_id") %in% names(obj$data)))

    txdb <- if (requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
      TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    } else {
      NULL
    }
    av_plot_interval(obj, txdb = txdb, show_all_transcripts = FALSE)
  }

  output$dashboard_interval <- render_av_plot("dashboard_interval", {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    if (!all(c("scored_interval", "variant_id") %in% names(obj$data))) {
      plot.new()
      text(0.5, 0.5, "Interval view requires 'scored_interval' and 'variant_id' columns",
           col = "grey50", cex = 1.1)
      return()
    }

    tryCatch(p_dashboard_interval(), error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error:", e$message), col = "red")
    })
  })

  av_server_plot_download("dashboard_interval", p_dashboard_interval, input, output, session)

  # --- TASK_10: Saturation QC Plot ---
  p_dashboard_saturation <- function() {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0,
        all(c("quantile_score", "raw_score") %in% names(obj$data)))
    av_plot_distribution(obj, style = "calibration")
  }

  output$dashboard_saturation <- render_av_plot("dashboard_saturation", {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    if (!all(c("quantile_score", "raw_score") %in% names(obj$data))) {
      plot.new()
      text(0.5, 0.5,
           "Saturation check requires both 'quantile_score' and 'raw_score' columns.",
           col = "grey50", cex = 1.1)
      return()
    }

    tryCatch(p_dashboard_saturation(), error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error:", e$message), col = "red")
    })
  })

  av_server_plot_download("dashboard_saturation", p_dashboard_saturation, input, output, session)

  # --- Available Categorical Columns for Plot Grouping ---
  categorical_columns <- reactive({
    obj <- current_obj()
    if (is.null(obj)) return(character(0))
    
    col_names <- names(obj$data)
    categorical <- col_names[vapply(obj$data, function(x) {
      is.character(x) || is.factor(x)
    }, logical(1))]
    
    categorical
  })
  
  # --- ECDF Plot Controls ---
  observe({
    cols <- categorical_columns()
    req(length(cols) > 0)
    
    # Set default to modality if available
    default_col <- if ("output_type" %in% cols) "output_type" else cols[1]
    updateSelectInput(session, "ecdf_group_by", choices = cols, selected = default_col)
  })
  
  observe({
    obj <- current_obj()
    col <- input$ecdf_group_by
    req(obj, col, col %in% names(obj$data))
    
    groups <- sort(unique(obj$data[[col]]))
    groups <- groups[!is.na(groups)]
    
    # Select all by default, but limit to first 20 for performance
    selected <- if (length(groups) <= 20) groups else groups[seq_len(20)]
    
    updateCheckboxGroupInput(session, "ecdf_filter_groups", 
                             choices = groups, selected = selected)
  })
  
  observeEvent(input$ecdf_select_all, {
    obj <- current_obj()
    col <- input$ecdf_group_by
    req(obj, col, col %in% names(obj$data))
    groups <- sort(unique(obj$data[[col]]))
    groups <- groups[!is.na(groups)]
    updateCheckboxGroupInput(session, "ecdf_filter_groups", selected = groups)
  })
  
  observeEvent(input$ecdf_select_none, {
    updateCheckboxGroupInput(session, "ecdf_filter_groups", selected = character(0))
  })
  
  p_dashboard_ecdf <- function() {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    group_by <- input$ecdf_group_by
    # Inputs are still empty on the first flush, before the observers above fire.
    if (is.null(group_by) || group_by == "") {
      group_by <- if ("output_type" %in% names(obj$data)) "output_type" else names(obj$data)[1]
    }
    filter_groups <- input$ecdf_filter_groups
    if (length(filter_groups) == 0) filter_groups <- NULL

    av_plot_distribution(obj, style = "ecdf", abs_score = TRUE,
                         group_by = group_by, filter_groups = filter_groups)
  }

  output$dashboard_ecdf <- render_av_plotly("dashboard_ecdf", {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    tryCatch(
      plotly::ggplotly(p_dashboard_ecdf(), tooltip = "all") |>
        plotly::layout(
          margin = list(b = 80),
          legend = list(orientation = "h", y = -0.25, yanchor = "top")
        ),
      error = function(e) {
        plotly::plotly_empty() |>
          plotly::layout(title = paste("Error:", e$message))
      }
    )
  })

  av_server_plot_download("dashboard_ecdf", p_dashboard_ecdf, input, output, session)

  # --- Directionality Plot Controls ---
  observe({
    cols <- categorical_columns()
    req(length(cols) > 0)
    default_col <- if ("output_type" %in% cols) "output_type" else cols[1]
    updateSelectInput(session, "dir_facet_by", choices = cols, selected = default_col)
  })
  
  observe({
    obj <- current_obj()
    col <- input$dir_facet_by
    req(obj, col, col %in% names(obj$data))
    
    groups <- sort(unique(obj$data[[col]]))
    groups <- groups[!is.na(groups)]
    selected <- if (length(groups) <= 20) groups else groups[seq_len(20)]
    updateCheckboxGroupInput(session, "dir_filter_groups", 
                             choices = groups, selected = selected)
  })
  
  observeEvent(input$dir_select_all, {
    obj <- current_obj()
    col <- input$dir_facet_by
    req(obj, col, col %in% names(obj$data))
    groups <- sort(unique(obj$data[[col]]))
    groups <- groups[!is.na(groups)]
    updateCheckboxGroupInput(session, "dir_filter_groups", selected = groups)
  })
  
  observeEvent(input$dir_select_none, {
    updateCheckboxGroupInput(session, "dir_filter_groups", selected = character(0))
  })
  
  p_dashboard_directionality <- function() {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    facet_by <- input$dir_facet_by
    if (is.null(facet_by) || facet_by == "") {
      facet_by <- if ("output_type" %in% names(obj$data)) "output_type" else names(obj$data)[1]
    }
    filter_groups <- input$dir_filter_groups
    if (length(filter_groups) == 0) filter_groups <- NULL

    av_plot_distribution(obj, style = "directionality",
                         group_by = facet_by, filter_groups = filter_groups)
  }

  output$dashboard_directionality <- render_av_plotly("dashboard_directionality", {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    tryCatch(
      av_finalize_plotly(p_dashboard_directionality()),
      error = function(e) {
        plotly::plotly_empty() |>
          plotly::layout(title = list(text = paste("Error:", e$message)))
      }
    )
  })

  av_server_plot_download("dashboard_directionality", p_dashboard_directionality,
                          input, output, session)

  # =========================================================================
  # Tab 2: BIOLOGICAL LANDSCAPE (TASK_14)
  # =========================================================================
  
  # Output flag: does annotation data exist?
  output$has_annotation <- reactive({
    obj <- current_obj()
    if (is.null(obj)) return(FALSE)
    "region_type" %in% names(obj$data) && "dist_to_tss" %in% names(obj$data)
  })
  outputOptions(output, "has_annotation", suspendWhenHidden = FALSE)
  
  # B1: In-app annotation trigger

  observeEvent(input$run_annotation, {
    obj <- current_obj()
    req(obj)
    withProgress(message = "Annotating variants (Bioconductor)...", {
      incProgress(0.1, detail = "Loading gene models...")
      tryCatch({
        obj <- av_annotate_genes(obj)
        current_obj(obj)
        # Update enrichment cache with annotated object
        .populate_enrichment_cache(obj)
        showNotification("Annotation complete!", type = "message", duration = 6)
      }, error = function(e) {
        showNotification(paste("Annotation error:", e$message),
                         type = "error", duration = 10)
      })
    })
  })
  
  # Output flag: does gene mapping exist? (for Genomic View tab guard)
  output$has_genes <- reactive({
    obj <- current_obj()
    if (is.null(obj)) return(FALSE)
    "gene_name" %in% names(obj$data)
  })
  outputOptions(output, "has_genes", suspendWhenHidden = FALSE)
  
  p_landscape_region <- function() {
    obj <- current_obj()
    req(obj, "region_type" %in% names(obj$data))
    av_plot_annotation(obj, type = "region")
  }

  output$landscape_region <- render_av_plot("landscape_region", {
    req(input$main_tabs == "landscape")
    obj <- current_obj()
    req(obj, "region_type" %in% names(obj$data))
    tryCatch(p_landscape_region(), error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error:", e$message), col = "red")
    })
  })

  av_server_plot_download("landscape_region", p_landscape_region, input, output, session)

  p_landscape_tss <- function() {
    obj <- current_obj()
    req(obj, "dist_to_tss" %in% names(obj$data))
    av_plot_annotation(obj, type = "tss")
  }

  output$landscape_tss <- render_av_plot("landscape_tss", {
    req(input$main_tabs == "landscape")
    obj <- current_obj()
    req(obj, "dist_to_tss" %in% names(obj$data))
    tryCatch(p_landscape_tss(), error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error:", e$message), col = "red")
    })
  })

  av_server_plot_download("landscape_tss", p_landscape_tss, input, output, session)

  p_landscape_custom <- function() {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)
    av_plot_annotation(obj, type = "custom")
  }

  output$landscape_custom <- render_av_plot("landscape_custom", {
    req(input$main_tabs == "landscape")
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)
    tryCatch(p_landscape_custom(), error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error:", e$message), col = "red")
    })
  })

  av_server_plot_download("landscape_custom", p_landscape_custom, input, output, session)

  # =========================================================================
  # Tab 2b: CAUSAL PRIORITIZATION (TASK_shiny_tab_prioritization)
  # =========================================================================
  
  # --- Guard Flag ---
  output$has_prioritization <- reactive({
    obj <- current_obj()
    if (is.null(obj)) return(FALSE)
    pr <- obj$stats$prioritization[["variant_id"]]
    !is.null(pr) && "priority_rank" %in% names(pr)
  })
  outputOptions(output, "has_prioritization", suspendWhenHidden = FALSE)
  
  # --- Stage 0: Staleness — reset when filters change ---
  observeEvent(filter_trigger(), {
    if (filter_trigger() > 0) {
      prioritization_base(NULL)
      tissue_enrichment_res(NULL)
    }
  }, priority = -1)
  
  observeEvent(input$apply_filters, {
    prioritization_base(NULL)
    tissue_enrichment_res(NULL)
  }, priority = -1)
  
  observeEvent(input$reset_filters, {
    prioritization_base(NULL)
    tissue_enrichment_res(NULL)
  }, priority = -1)
  
  # --- Stage 1: Heavy pipeline (Button click) ---

  observeEvent(input$run_prioritization, {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)
    
    # A3: Reset visual confirmation from previous run
    shinyjs::removeClass("run_prioritization", "btn-success")
    
    # Pre-flight check: required columns
    required_cols <- c("variant_id", "biosample_name")
    missing_cols <- setdiff(required_cols, names(obj$data))
    if (length(missing_cols) > 0) {
      showNotification(
        paste("Cannot run pipeline: missing column(s):",
              paste(missing_cols, collapse = ", ")),
        type = "error", duration = 10
      )
      return()
    }
    
    shiny::withProgress(message = "Running prioritization pipeline...", {
      tryCatch({
        # Step 1: Regulatory impact summary
        shiny::incProgress(0.1, detail = "Regulatory impact...")
        obj <- av_summarize(obj, group_by = "variant_id",
                            balance_by = "output_type", lead_by = "output_type")
        
        # Step 2: Tissue specificity
        shiny::incProgress(0.2, detail = "Specificity analysis...")
        obj <- av_calc_specificity(obj)
        
        # Step 3: Gene annotation (only if missing)
        if (!"dist_to_tss" %in% names(obj$data)) {
          shiny::incProgress(0.3, detail = "Annotating genes (Bioconductor)...")
          obj <- av_annotate_genes(obj)
        }

        # Step 3b: Target-gene mapping (two-tier V2G annotation)
        shiny::incProgress(0.4, detail = "Mapping target genes...")
        obj <- av_map_targets(obj)

        # Step 4: State Isolation — tissue enrichment in a temp copy
        shiny::incProgress(0.6, detail = "Tissue enrichment...")
        temp_obj <- av_calc_enrichment(obj, group_by = "biosample_name")
        tissue_enrichment_res(
          temp_obj$stats$comparisons[["enrichment"]]
        )
        # Do NOT overwrite obj — keep global modality enrichment intact
        
        # Save the prepared base
        shiny::incProgress(0.8, detail = "Caching base...")
        prioritization_base(obj)
        
        shiny::incProgress(0.9, detail = "Done.")
        showNotification("Prioritization pipeline complete!",
                         type = "message", duration = 8)
        # A3: Persistent visual confirmation — button turns green
        shinyjs::addClass("run_prioritization", "btn-success")
      }, error = function(e) {
        showNotification(paste("Pipeline error:", e$message),
                         type = "error", duration = 10)
      })
    })
  })
  
  # --- Stage 2: Fast prioritization (reactive on cached base) ---

  observe({
    base <- prioritization_base()
    req(base)

    tryCatch({
      res <- av_prioritize(base)
      current_obj(res)
      .refresh_enrichment_cache(res)
    }, error = function(e) {
      showNotification(paste("Prioritization error:", e$message),
                       type = "error", duration = 8)
    })
  })
  
  # --- Value Boxes ---
  .prio_summary <- reactive({
    obj <- current_obj()
    req(obj)
    pr <- obj$stats$prioritization[["variant_id"]]
    req(pr, "priority_rank" %in% names(pr))
    pr
  })

  # Prioritization table joined with the winning tissue for display
  # (top tissue lives in obj$stats$specificity[["biosample_name"]]).
  .prio_summary_full <- reactive({
    obj <- current_obj()
    req(obj)
    pr <- .prio_summary()
    spec_bio <- obj$stats$specificity[["biosample_name"]]
    if (!is.null(spec_bio)) {
      sb <- spec_bio[, intersect(c("variant_id", "top_element"),
                                 names(spec_bio)), drop = FALSE]
      names(sb)[names(sb) == "top_element"] <- "top_tissue"
      pr <- dplyr::left_join(pr, sb, by = "variant_id")
    }
    pr
  })
  
  output$vb_top_variant <- renderText({
    pr <- .prio_summary()
    top <- pr[which.max(pr[["priority_rank"]]), ]
    as.character(top[["variant_id"]])
  })

  output$vb_target_gene <- renderText({
    pr <- .prio_summary()
    if (!"target_gene" %in% names(pr)) return("N/A")
    top <- pr[which.max(pr[["priority_rank"]]), ]
    gene <- as.character(top[["target_gene"]])
    if (is.na(gene)) gene <- "N/A"
    tier <- as.character(top[["evidence_tier"]])
    tier_short <- if (isTRUE(grepl("Tier 1", tier))) "[T1]" else "[T2]"
    paste(gene, tier_short)
  })

  output$vb_top_tissue <- renderText({
    pr <- .prio_summary_full()
    top <- pr[which.max(pr[["priority_rank"]]), ]
    if ("top_tissue" %in% names(top)) as.character(top[["top_tissue"]]) else "N/A"
  })

  output$vb_pareto_count <- renderText({
    pr <- .prio_summary()
    if ("is_pareto" %in% names(pr)) {
      as.character(sum(pr[["is_pareto"]], na.rm = TRUE))
    } else {
      "N/A"
    }
  })
  
  # --- Pleiotropy Scatter ---
  output$prio_pleiotropy_scatter <- render_av_plotly(
    "prio_pleiotropy_scatter", {
    req(input$main_tabs == "prioritization")
    pr <- .prio_summary_full()
    req("spec_tau" %in% names(pr), "max_abs_score" %in% names(pr))

    plot_df <- pr[!is.na(pr[["spec_tau"]]), ]
    req(nrow(plot_df) > 0)

    if (!"target_gene" %in% names(plot_df)) plot_df[["target_gene"]] <- NA_character_
    plot_df[["Pareto front"]] <- ifelse(plot_df[["is_pareto"]],
                                        "Non-dominated", "Dominated")

    p <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(
        x     = .data[["spec_tau"]],
        y     = .data[["max_abs_score"]],
        text  = paste0(
          "Variant: ", .data[["variant_id"]],
          "\nTarget: ", .data[["target_gene"]],
          "\nPriority: ", round(.data[["priority_rank"]], 3)
        )
      )
    ) +
      ggplot2::geom_point(
        ggplot2::aes(color = .data[["Pareto front"]]),
        alpha = 0.7,
        size = 3
      ) +
      ggplot2::scale_color_manual(
        values = c("Non-dominated" = "#2C7FB8", "Dominated" = "#95A5A6")
      ) +
      ggplot2::labs(
        x     = "Tissue Specificity (Tau)",
        y     = "Max Absolute Score",
        color = "Pareto front"
      ) +
      av_theme_alpha()
    
    plotly::ggplotly(p, tooltip = "text") |>
      plotly::layout(
        legend = list(orientation = "h", y = -0.15, yanchor = "top")
      )
  })
  
  # --- Tissue Enrichment Bar Chart ---
  output$prio_tissue_enrichment_bar <- render_av_plotly(
    "prio_tissue_enrichment_bar", {
    req(input$main_tabs == "prioritization")
    enr <- tissue_enrichment_res()
    req(enr, !is.null(enr$fisher_tidy))
    
    fisher_df <- enr$fisher_tidy
    req(nrow(fisher_df) > 0)
    
    # Prepare: -log10 p_adj, top 20
    fisher_df[["neg_log10_padj"]] <- -log10(
      pmax(fisher_df[["p_adj"]], 1e-300)
    )
    fisher_df <- fisher_df[order(fisher_df[["neg_log10_padj"]],
                                 decreasing = TRUE), ]
    fisher_df <- utils::head(fisher_df, 20)
    fisher_df[["group"]] <- factor(fisher_df[["group"]],
                                   levels = rev(fisher_df[["group"]]))
    
    sig_threshold <- -log10(0.05)
    
    p <- ggplot2::ggplot(
      fisher_df,
      ggplot2::aes(
        x = .data[["neg_log10_padj"]],
        y = .data[["group"]]
      )
    ) +
      ggplot2::geom_col(
        ggplot2::aes(
          fill = .data[["neg_log10_padj"]] > sig_threshold
        ),
        show.legend = FALSE
      ) +
      ggplot2::scale_fill_manual(
        values = c("TRUE" = "#E74C3C", "FALSE" = "#95A5A6")
      ) +
      ggplot2::geom_vline(xintercept = sig_threshold,
                          linetype = "dashed", color = "grey40") +
      ggplot2::labs(
        x = expression(-log[10](p[adj])),
        y = NULL,
        # The hit definition is a package default here, not a widget: printing it
        # keeps this card as readable as the enrichment cards, which carry it in
        # their plot title.
        title = paste0("Hit definition: ", enr$params$score_col,
                       " \u2265 ", enr$params$threshold)
      ) +
      av_theme_alpha()
    
    plotly::ggplotly(p) |>
      plotly::layout(
        margin = list(l = 150)
      )
  })
  
  # --- Variant Summary Data Table ---
  output$prio_summary_table <- DT::renderDT({
    req(input$main_tabs == "prioritization")
    pr <- .prio_summary_full()
    req(nrow(pr) > 0)

    # Select display columns
    display_cols <- c("variant_id", "priority_rank", "is_pareto",
                      "target_gene", "evidence_tier", "max_abs_score",
                      "spec_tau", "n_sig_tracks", "top_tissue")
    available <- display_cols[display_cols %in% names(pr)]
    display_df <- pr[, available, drop = FALSE]

    # Round numeric columns
    num_cols <- names(display_df)[vapply(display_df, is.numeric, logical(1))]
    for (nc in num_cols) {
      display_df[[nc]] <- round(display_df[[nc]], 4)
    }

    dt <- DT::datatable(
      display_df,
      selection = "single",
      rownames  = FALSE,
      options   = list(
        scrollX    = TRUE,
        pageLength = 25,
        order      = list(list(
          which(available == "priority_rank") - 1L, "desc"
        ))
      ),
      class = "compact stripe hover"
    )
    if ("evidence_tier" %in% names(display_df)) {
      dt <- dt |>
        DT::formatStyle(
          "evidence_tier",
          backgroundColor = DT::styleEqual(
            c("Tier 1 (Direct)", "Tier 2 (Distal)"),
            c("#d4edda", "#f8d7da")
          )
        )
    }
    dt
  })
  
  # =========================================================================
  # Tab 3: SINGLE-GROUP ENRICHMENT (formerly Deep Dive) - Ridge Plot & Volcano
  # =========================================================================
  
  # --- Ridge Plot Controls ---
  observe({
    cols <- categorical_columns()
    req(length(cols) > 0)
    default_col <- if ("output_type" %in% cols) "output_type" else cols[1]
    updateSelectInput(session, "ridge_group_by", choices = cols, selected = default_col)
  })
  
  observe({
    obj <- current_obj()
    col <- input$ridge_group_by
    req(obj, col, col %in% names(obj$data))
    
    groups <- sort(unique(obj$data[[col]]))
    groups <- groups[!is.na(groups)]
    selected <- if (length(groups) <= 20) groups else groups[seq_len(20)]
    updateCheckboxGroupInput(session, "ridge_filter_groups", 
                             choices = groups, selected = selected)
  })
  
  observeEvent(input$ridge_select_all, {
    obj <- current_obj()
    col <- input$ridge_group_by
    req(obj, col, col %in% names(obj$data))
    groups <- sort(unique(obj$data[[col]]))
    groups <- groups[!is.na(groups)]
    updateCheckboxGroupInput(session, "ridge_filter_groups", selected = groups)
  })
  
  observeEvent(input$ridge_select_none, {
    updateCheckboxGroupInput(session, "ridge_filter_groups", selected = character(0))
  })
  
  p_ridge <- function() {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    group_by <- input$ridge_group_by
    if (is.null(group_by) || group_by == "") {
      group_by <- if ("output_type" %in% names(obj$data)) "output_type" else names(obj$data)[1]
    }
    filter_groups <- input$ridge_filter_groups
    if (length(filter_groups) == 0) filter_groups <- NULL

    suppressMessages(av_plot_distribution(obj, style = "ridges", abs_score = TRUE,
                                          group_by = group_by, filter_groups = filter_groups))
  }

  output$ridge_plot <- render_av_plot("ridge_plot", {
    req(input$main_tabs == "enrichment")
    p_ridge()
  }, height = 500L)

  av_server_plot_download("ridge_plot", p_ridge, input, output, session)

  # --- Volcano Plot Controls ---
  # Update group_by dropdown
  observe({
    cols <- categorical_columns()
    req(length(cols) > 0)
    default_col <- if ("output_type" %in% cols) "output_type" else cols[1]
    updateSelectInput(session, "volcano_group_by", choices = cols, selected = default_col)
  })
  
  # Update checkbox group when column changes
  observe({
    obj <- current_obj()
    group_by <- input$volcano_group_by
    req(obj, group_by, group_by %in% names(obj$data))
    
    groups <- sort(unique(obj$data[[group_by]]))
    groups <- groups[!is.na(groups)]
    updateCheckboxGroupInput(session, "volcano_filter_groups", 
                             choices = groups, selected = groups)
  })
  
  # Select All / Select None buttons
  observeEvent(input$volcano_select_all, {
    obj <- current_obj()
    group_by <- input$volcano_group_by
    req(obj, group_by)
    groups <- sort(unique(obj$data[[group_by]]))
    groups <- groups[!is.na(groups)]
    updateCheckboxGroupInput(session, "volcano_filter_groups", selected = groups)
  })
  
  observeEvent(input$volcano_select_none, {
    updateCheckboxGroupInput(session, "volcano_filter_groups", selected = character(0))
  })
  
  # Reactive: Recalculate enrichment when threshold or group_by changes
  volcano_enrichment_obj <- reactive({
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)
    
    threshold <- volcano_threshold_d()
    # Same package-wide hit definition as the slider default it stands in for.
    if (is.null(threshold)) threshold <- 0.95

    group_by <- input$volcano_group_by
    if (is.null(group_by) || group_by == "") group_by <- "output_type"
    
    # Recalculate enrichment with new threshold and group_by
    tryCatch(
      av_calc_enrichment(obj, group_by = group_by, threshold = threshold),
      error = function(e) obj
    )
  })
  
  # Enrichment results restricted to the groups ticked in the volcano sidebar.
  volcano_enrichment_shown <- reactive({
    obj <- volcano_enrichment_obj()
    req(obj, !is.null(obj$stats$comparisons[["enrichment"]]))

    selected_groups <- input$volcano_filter_groups
    if (length(selected_groups) > 0) {
      obj$stats$comparisons[["enrichment"]]$fisher_tidy <-
        obj$stats$comparisons[["enrichment"]]$fisher_tidy |>
        dplyr::filter(group %in% selected_groups)
    }
    obj
  })

  # The threshold slider is bounded to 0..1, which only defines a hit on the
  # quantile scale. raw_score is unbounded (|raw_score| reaches ~16,000), so any
  # slider value would be an arbitrary hit definition: block the Fisher cards
  # instead of drawing a number that cannot be reproduced from the package.
  .enrichment_score_ok <- function(obj) identical(get_sc(obj), "quantile_score")

  .enrichment_score_msg <- paste(
    "Fisher enrichment is defined on quantile_score.",
    "Switch the score mode in the sidebar."
  )

  p_volcano <- function() {
    obj <- volcano_enrichment_shown()
    req(.enrichment_score_ok(obj))
    req(nrow(obj$stats$comparisons[["enrichment"]]$fisher_tidy) > 0)

    fdr_cutoff <- volcano_fdr_d()
    if (is.null(fdr_cutoff)) fdr_cutoff <- 0.05

    av_plot_enrichment(obj, style = "volcano", fdr_threshold = fdr_cutoff)
  }

  output$volcano_plot <- render_av_plotly("volcano_plot", {
    req(input$main_tabs == "enrichment")
    obj <- volcano_enrichment_shown()
    if (!.enrichment_score_ok(obj)) {
      return(plotly::plotly_empty() |>
               plotly::layout(title = .enrichment_score_msg))
    }

    fisher_tidy <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
    if (is.null(fisher_tidy) || nrow(fisher_tidy) == 0) {
      return(plotly::plotly_empty() |>
               plotly::layout(title = "No groups selected"))
    }

    tryCatch(
      av_finalize_plotly(p_volcano()),
      error = function(e) plotly::plotly_empty()
    )
  })

  av_server_plot_download("volcano_plot", p_volcano, input, output, session)

  # --- Enrichment Bar Chart (TASK_17) ---
  p_enrichment_bar <- function() {
    obj <- volcano_enrichment_obj()
    req(obj, .enrichment_score_ok(obj), !is.null(obj$stats$comparisons[["enrichment"]]))
    av_plot_enrichment(obj, style = "bar")
  }

  output$enrichment_bar_plot <- render_av_plotly("enrichment_bar_plot", {
    req(input$main_tabs == "enrichment")
    obj <- volcano_enrichment_obj()
    req(obj, !is.null(obj$stats$comparisons[["enrichment"]]))
    if (!.enrichment_score_ok(obj)) {
      return(plotly::plotly_empty() |>
               plotly::layout(title = .enrichment_score_msg))
    }

    fisher_tidy <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
    if (is.null(fisher_tidy) || nrow(fisher_tidy) == 0) {
      return(plotly::plotly_empty() |>
               plotly::layout(title = "No enrichment data"))
    }

    tryCatch(
      av_finalize_plotly(p_enrichment_bar()),
      error = function(e) plotly::plotly_empty()
    )
  })

  av_server_plot_download("enrichment_bar_plot", p_enrichment_bar, input, output, session)

  # =========================================================================
  # Tab 3: SINGLE-GROUP ENRICHMENT - Boxplot (TASK_11)
  # =========================================================================

  # Update group_by dropdown for boxplot
  observe({
    cols <- categorical_columns()
    req(length(cols) > 0)
    default_col <- if ("output_type" %in% cols) "output_type" else cols[1]
    updateSelectInput(session, "bp_group", choices = cols, selected = default_col)
  })

  # Update filter choices when group column changes
  observe({
    obj <- current_obj()
    col <- input$bp_group
    req(obj, col, col %in% names(obj$data))

    groups <- sort(unique(obj$data[[col]]))
    groups <- groups[!is.na(groups)]
    updateSelectizeInput(session, "bp_filter", choices = groups, selected = NULL)
  })

  p_bp <- function() {
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    group_by <- input$bp_group
    if (is.null(group_by) || group_by == "") {
      group_by <- if ("output_type" %in% names(obj$data)) "output_type" else names(obj$data)[1]
    }
    filter_groups <- input$bp_filter
    if (length(filter_groups) == 0) filter_groups <- NULL

    av_plot_distribution(obj,
                         style = "boxplots",
                         abs_score = isTRUE(input$bp_abs_score),
                         group_by = group_by,
                         filter_groups = filter_groups,
                         orientation = input$bp_orient %||% "horizontal",
                         add_jitter = isTRUE(input$bp_jitter))
  }

  output$bp_plot <- render_av_plotly("bp_plot", {
    req(input$main_tabs == "enrichment")
    obj <- current_obj()
    req(obj, nrow(obj$data) > 0)

    tryCatch(
      av_finalize_plotly(p_bp()),
      error = function(e) {
        plotly::plotly_empty() |>
          plotly::layout(title = list(text = paste("Error:", e$message)))
      }
    )
  })

  av_server_plot_download("bp_plot", p_bp, input, output, session)

  # =========================================================================
  # Tab 3b: GROUP COMPARISON - Differential Analysis (Phase B)
  # =========================================================================

  # Reactive state for intersection results (separate from current_obj stats)
  current_intersection_res <- reactiveVal(NULL)

  # --- Dynamic input updates: populate dropdowns with categorical columns ---
  observe({
    obj <- current_obj()
    req(obj)
    cat_cols <- names(obj$data)[vapply(obj$data, function(x) {
      is.character(x) || is.factor(x)
    }, logical(1))]
    updateSelectInput(session, "comp_group_by", choices = cat_cols,
      selected = if ("output_type" %in% cat_cols) "output_type" else cat_cols[1])
    updateSelectInput(session, "comp_item_by", choices = cat_cols,
      selected = if ("gene_name" %in% cat_cols) "gene_name" else cat_cols[1])
  })

  # --- Update reference level choices when group_by changes ---
  observe({
    obj <- current_obj()
    req(obj, input$comp_group_by)
    if (input$comp_group_by %in% names(obj$data)) {
      lvls <- sort(unique(as.character(obj$data[[input$comp_group_by]])))
      lvls <- lvls[!is.na(lvls)]
      updateSelectInput(session, "comp_ref_level", choices = lvls)
    }
  })

  # --- Reset drill-down when mode changes ---
  observeEvent(input$comp_mode, {
    output$comp_drilldown_ui <- renderUI(NULL)
    current_intersection_res(NULL)
  }, ignoreInit = TRUE)

  # --- Helper: build comparison name from current inputs ---
  .comp_name <- reactive({
    req(input$comp_group_by, input$comp_item_by)
    if (input$comp_mode == "reference" && !is.null(input$comp_ref_level)) {
      paste0(input$comp_group_by, "_vs_", input$comp_ref_level,
             "_by_", input$comp_item_by)
    } else {
      paste0(input$comp_group_by, "_by_", input$comp_item_by)
    }
  })

  # --- Helper: get current comparison result (if exists) ---
  .comp_result <- reactive({
    obj <- current_obj()
    req(obj)
    cn <- .comp_name()
    obj$stats$comparisons[[cn]]
  })

  # --- Trigger: Run Analysis ---
  observeEvent(input$comp_run_btn, {
    obj <- current_obj()
    req(obj, input$comp_group_by, input$comp_item_by)

    # Reset drill-down and intersection state on each new run
    output$comp_drilldown_ui <- renderUI(NULL)
    current_intersection_res(NULL)

    mode <- input$comp_mode

    if (mode == "intersection") {
      shiny::withProgress(message = "Computing Top N Intersection...", {
        res_intersect <- tryCatch(
          av_get_intersection(
            obj,
            group_by   = input$comp_group_by,
            compare_by = input$comp_item_by,
            n          = input$comp_top_n,
            abs_score  = input$comp_abs_score
          ),
          error = function(e) {
            showNotification(
              paste("Intersection error:", e$message),
              type = "error", duration = 10
            )
            NULL
          }
        )
        current_intersection_res(res_intersect)
      })
      return()
    }

    shiny::withProgress(message = "Calculating differential stats...", {
      updated_obj <- tryCatch({
        if (mode == "pairwise") {
          av_compare_groups(
            obj,
            group_by   = input$comp_group_by,
            compare_by = input$comp_item_by,
            abs_score  = input$comp_abs_score,
            min_n      = input$comp_min_n
          )
        } else if (mode == "reference") {
          req(input$comp_ref_level)
          av_compare_against_reference(
            obj,
            group_by        = input$comp_group_by,
            compare_by      = input$comp_item_by,
            reference_level = input$comp_ref_level,
            abs_score       = input$comp_abs_score,
            min_n           = input$comp_min_n
          )
        }
      }, error = function(e) {
        showNotification(
          paste("Analysis error:", e$message),
          type = "error", duration = 10
        )
        NULL
      })

      if (!is.null(updated_obj)) {
        current_obj(updated_obj)
      }
    })
  })

  # --- Empty State (mode-aware) ---
  output$comp_empty_state <- renderUI({
    req(input$main_tabs == "comparison")
    mode <- input$comp_mode
    if (mode == "intersection") {
      res <- current_intersection_res()
      if (is.null(res)) {
        tags$div(
          class = "text-center text-muted py-5",
          icon("circle-nodes", class = "fa-3x mb-3"),
          tags$p("Select grouping columns and click",
                 tags$strong("Run Analysis"), "to compute Top N Intersection."),
          tags$p(class = "small",
                 "Shows which items appear across all groups (shared) and which are group-specific (unique).")
        )
      }
    } else {
      res <- .comp_result()
      if (is.null(res)) {
        tags$div(
          class = "text-center text-muted py-5",
          icon("chart-column", class = "fa-3x mb-3"),
          tags$p("Select analysis parameters and click",
                 tags$strong("Run Analysis"), "to begin."),
          tags$p(class = "small",
                 "Supports Pairwise (All vs All) and Reference-based comparisons.")
        )
      } else if (nrow(res$results_tidy) == 0) {
        # A result with zero rows means every group fell below min_n. Without this
        # branch the whole panel stays blank and the reason never reaches the user.
        tags$div(
          class = "text-center text-muted py-5",
          icon("filter-circle-xmark", class = "fa-3x mb-3"),
          tags$p("No group reached the minimum sample size",
                 tags$strong(paste0("(min_n = ", res$params$min_n, ")")), "."),
          tags$p(class = "small",
                 "Lower 'Min. items per group' or choose a coarser item column.")
        )
      }
    }
  })

  # --- Stale Warning ---
  output$comp_stale_warning <- renderUI({
    req(input$main_tabs == "comparison")
    obj <- current_obj()
    req(obj)
    res <- .comp_result()
    req(res)
    active_score <- get_sc(obj)
    stored_score <- res$params$score_col
    if (!is.null(stored_score) && stored_score != active_score) {
      tags$div(
        class = "alert alert-warning d-flex align-items-center",
        role = "alert",
        icon("triangle-exclamation", class = "me-2"),
        tags$div(
          tags$strong("Score mode changed."),
          "Results were computed on", tags$code(stored_score),
          "but active score is", tags$code(active_score), ".",
          "Click", tags$strong("Run Analysis"), "to update."
        )
      )
    }
  })

  # --- Dropped Groups Info ---
  output$comp_dropped_info <- renderUI({
    req(input$main_tabs == "comparison")
    res <- .comp_result()
    req(res)
    dropped <- res$dropped_groups
    if (length(dropped) > 0) {
      n_items <- length(dropped)
      n_total_drops <- sum(vapply(dropped, length, integer(1)))
      tags$div(
        class = "alert alert-info",
        role = "alert",
        icon("circle-info", class = "me-2"),
        paste0(n_items, " item(s) had groups dropped due to insufficient ",
               "sample size (n < ", res$params$min_n, "). ",
               n_total_drops, " group(s) excluded in total.")
      )
    }
  })

  # --- DT Rendering ---
  output$comp_results_table <- DT::renderDT({
    req(input$main_tabs == "comparison")
    res <- .comp_result()
    req(res)
    tidy <- res$results_tidy
    req(nrow(tidy) > 0)

    # Check staleness — hide table if stale
    obj <- current_obj()
    req(obj)
    active_score <- get_sc(obj)
    stored_score <- res$params$score_col
    if (!is.null(stored_score) && stored_score != active_score) {
      return(NULL)
    }

    # Determine which columns to hide (by 0-indexed position)
    all_cols <- names(tidy)
    hide_cols <- c("method", "effect_type", "epsilon_sq", "kw_p")
    hide_idx <- which(all_cols %in% hide_cols) - 1L  # 0-indexed

    DT::datatable(
      tidy,
      selection = "single",
      rownames = FALSE,
      options = list(
        scrollX = TRUE,
        pageLength = 25,
        order = list(list(which(all_cols == "p_adj") - 1L, "asc")),
        columnDefs = list(
          list(visible = FALSE, targets = as.list(hide_idx))
        )
      )
    ) |>
      DT::formatSignif(columns = c("p_val", "p_adj", "median_diff", "effect_size"),
                        digits = 4)
  })

  # --- Dynamic Main Content (switches between table/drilldown and intersection) ---
  output$comp_main_content <- renderUI({
    req(input$main_tabs == "comparison")
    mode <- input$comp_mode
    if (mode == "intersection") {
      res <- current_intersection_res()
      req(res)
      # Build one card per group for unique elements + one shared card
      group_cards <- lapply(res$groups, function(g) {
        unique_items <- res$unique_per_group[[g]]
        bslib::card(
          bslib::card_header(
            tags$span(icon("tag"), paste("Unique to:", g))
          ),
          bslib::card_body(
            if (length(unique_items) == 0) {
              tags$p(class = "text-muted small", "No unique top items.")
            } else {
              tags$ul(lapply(unique_items, tags$li))
            }
          )
        )
      })
      tagList(
        bslib::card(
          class = "border-success",
          bslib::card_header(
            class = "bg-success text-white",
            tags$span(icon("circle-check"),
                      paste0("Shared Elements (all ", length(res$groups),
                             " groups) — ", length(res$shared), " items"))
          ),
          bslib::card_body(
            if (length(res$shared) == 0) {
              tags$p(class = "text-muted small", "No items shared across all groups.")
            } else {
              tags$ul(lapply(res$shared, tags$li))
            }
          )
        ),
        bslib::layout_column_wrap(
          width = 1 / min(length(res$groups), 3),
          !!!group_cards
        )
      )
    } else {
      # Pairwise / reference: show DT + drilldown placeholder
      tagList(
        bslib::card(DT::DTOutput("comp_results_table")),
        uiOutput("comp_drilldown_ui")
      )
    }
  })

  # --- Drill-Down: row click → inline boxplot ---
  observeEvent(input$comp_results_table_rows_selected, {
    row_idx <- input$comp_results_table_rows_selected
    req(length(row_idx) > 0)

    res <- .comp_result()
    req(res)
    tidy <- res$results_tidy
    req(nrow(tidy) > 0)

    selected_item <- tidy$item[row_idx]
    req(!is.na(selected_item))

    group_col <- input$comp_group_by
    score_col <- get_sc(current_obj())
    use_abs   <- isTRUE(input$comp_abs_score)

    # Build temporary plot object — no av_subset() to avoid NSE issues
    tmp_obj <- current_obj()
    tmp_obj$data  <- tmp_obj$data[tmp_obj$data[[input$comp_item_by]] == selected_item, ]
    tmp_obj$stats <- list()

    # Plot data prep
    plot_df <- tmp_obj$data
    plot_df$.y_val <- if (use_abs) abs(plot_df[[score_col]]) else plot_df[[score_col]]

    y_label <- if (use_abs) paste0("|", score_col, "|") else score_col

    output$comp_drilldown_ui <- renderUI({
      bslib::card(
        bslib::card_header(
          tags$span(icon("chart-bar"),
                    paste("Score Distribution:", selected_item))
        ),
        plotOutput("comp_drilldown_plot", height = "350px")
      )
    })

    output$comp_drilldown_plot <- render_av_plot(
      "comp_drilldown_plot",
      ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = .data[[group_col]], y = .y_val,
                     fill = .data[[group_col]])
      ) +
        ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
        ggplot2::labs(
          x = group_col,
          y = y_label,
          title = NULL
        ) +
        av_theme_alpha() +
        ggplot2::theme(legend.position = "none"),
      height = 350L
    )
  })

  # =========================================================================
  # Tab 3: GENOMIC VIEW - Gene Impact Dashboard (TASK_18)
  # =========================================================================
  
  # --- Gene Impact Summary (cached reactive) ---
  gene_impact_data <- reactive({
    obj <- current_obj()
    req(obj, "gene_name" %in% names(obj$data))
    res <- tryCatch(
      av_element_summary(
        obj, element = "gene_name",
        balance_by = if ("output_type" %in% names(obj$data)) "output_type" else NULL,
        tests = "enrichment"
      ),
      error = function(e) NULL
    )
    # Tracks without a gene assignment collapse into a gene_name = NA row. It is
    # not a gene, and selecting it breaks the locus and target cards.
    if (!is.null(res)) res <- res[!is.na(res$gene_name), , drop = FALSE]
    res
  })
  
  # Update gene selector from impact data (sorted by max_abs_score)
  observe({
    # Without this guard the observer pulls gene_impact_data() on every filter change,
    # forcing a Fisher sweep over all genes even while the tab is closed.
    req(input$main_tabs == "genomic_view")
    impact <- gene_impact_data()
    req(impact, nrow(impact) > 0)
    updateSelectInput(session, "gene_select", choices = impact$gene_name)
  })
  
  # --- Gene Leaderboard (DT in sidebar) ---
  output$gene_leaderboard <- DT::renderDT({
    req(input$main_tabs == "genomic_view")
    impact <- gene_impact_data()
    req(impact, nrow(impact) > 0)
    
    display_df <- utils::head(impact, 20)
    display_df <- display_df[, c("gene_name", "max_abs_score", "n_variants", "fisher_q")]
    display_df$max_abs_score <- round(display_df$max_abs_score, 3)
    display_df$fisher_q <- ifelse(is.na(display_df$fisher_q), "N/A",
                                  formatC(display_df$fisher_q, format = "e", digits = 1))
    
    DT::datatable(
      display_df,
      selection = "single",
      colnames = c("Gene", "Max Score", "# Var", "p(adj)"),
      extensions = "FixedHeader",
      options = list(
        paging = FALSE,
        dom = "t",
        scrollY = "400px",
        scrollX = TRUE,
        fixedHeader = TRUE,
        ordering = FALSE
      ),
      rownames = FALSE,
      class = "compact stripe"
    )
  })
  
  # --- Sync: Leaderboard click -> gene selector ---
  observeEvent(input$gene_leaderboard_rows_selected, {
    impact <- gene_impact_data()
    req(impact)
    
    selected_row <- input$gene_leaderboard_rows_selected
    if (length(selected_row) > 0 && selected_row <= nrow(impact)) {
      selected_gene <- impact$gene_name[selected_row]
      updateSelectInput(session, "gene_select", selected = selected_gene)
    }
  })
  
  # --- Locus Plot (dynamic height, ncol=1 facets by modality) ---
  p_locus <- function() {
    obj <- current_obj()
    gene <- input$gene_select
    req(obj, gene, "gene_name" %in% names(obj$data))
    av_plot_locus(obj, gene_name = gene)
  }

  output$locus_plot <- render_av_plot("locus_plot", {
    req(input$main_tabs == "genomic_view")
    obj <- current_obj()
    req(obj, input$gene_select, "gene_name" %in% names(obj$data))

    tryCatch(p_locus(), error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error:", e$message), col = "red")
    })
  }, height = function() {
    obj <- current_obj()
    # ncol=1 facets → each modality needs its own row (~150px each)
    .av_estimate_height(obj, base_height = 200L, per_element = 150L,
                        count_col = "output_type")
  })

  av_server_plot_download("locus_plot", p_locus, input, output, session)

  # --- Gene vs Background Density Plot (TASK_18) ---
  p_gene_vs_bg <- function() {
    obj <- current_obj()
    gene <- input$gene_select
    req(obj, gene, "gene_name" %in% names(obj$data))

    obj <- av_compare_target(obj, target_col = "gene_name", target_value = gene)
    av_plot_target(obj, target_col = "gene_name", target_value = gene,
                   style = "density")
  }

  output$gene_vs_bg_plot <- render_av_plotly("gene_vs_bg_plot", {
    req(input$main_tabs == "genomic_view")
    obj <- current_obj()
    req(obj, input$gene_select, "gene_name" %in% names(obj$data))

    tryCatch(
      av_finalize_plotly(p_gene_vs_bg()),
      error = function(e) {
        plotly::plotly_empty() |>
          plotly::layout(title = list(text = paste("Error:", e$message)))
      }
    )
  })

  av_server_plot_download("gene_vs_bg_plot", p_gene_vs_bg, input, output, session)

  # =========================================================================
  # Tab 5: DATA EXPLORER
  # =========================================================================
  
  output$data_table <- renderDT({
    req(input$main_tabs == "data_explorer")
    obj <- current_obj()
    req(obj)
    
    display_data <- obj$data
    
    DT::datatable(
      display_data,
      extensions = "Buttons",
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
  # Tab 7: REPORT BUILDER (Phase B - TASK_24)
  # =========================================================================

  rb <- av_server_report_builder(input, output, session, current_obj)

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
