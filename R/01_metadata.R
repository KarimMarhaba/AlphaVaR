# R/00_metadata.R
# Single Source of Truth for ALL help texts: plots, tabs, and UI elements.
# Used by:
#   - Shiny App: av_ui_plot_card() / av_ui_help_popover() render popovers
#   - Roxygen:   @eval AlphaVaR:::av_doc_plot_info("id") / av_doc_help_info("id")
#   - pkgdown:   Same Roxygen-generated .Rd content

# Registry: av_plot_info

#' Plot Metadata Registry
#'
#' Internal named list containing metadata for all \code{av_plot_*} functions.
#' Each entry has \code{title}, \code{desc}, and \code{interpretation}.
#' This is the single source of truth for plot help texts.
#'
#' @keywords internal
av_plot_info <- list(

  # --- Distribution Plots (06_viz_distribution.R) ---

  distribution = list(
    title = "Score Distributions",
    styles = c(
      density        = "Density",
      ecdf           = "Cumulative (ECDF)",
      directionality = "Directionality",
      ridges         = "Ridges",
      boxplots       = "Ranked Boxplots",
      calibration    = "Raw vs Quantile"
    ),
    desc = paste(
      "Single-score distribution views over the raw data, stratified by a",
      "grouping column. Density and ridges show distribution shape; the ECDF",
      "shows cumulative behaviour; ranked boxplots order groups by median with a",
      "global-median reference; directionality shows the signed loss/gain",
      "balance; calibration plots raw against quantile score to expose",
      "saturation."
    ),
    interpretation = paste(
      "Groups shifted to the right (or above the global-median line) carry",
      "systematically higher impact scores; broad shapes mean heterogeneous",
      "effects. In directionality, a skew towards negative values is repressive",
      "and positive is activating. In calibration, points stacked at the",
      "saturation band (|quantile| > 0.99) but spread horizontally mark variants",
      "where the raw score, not the quantile, carries the magnitude."
    )
  ),

  comparison = list(
    title = "Differential Score Comparison",
    styles = c(
      effect_size = "Effect-size forest",
      boxplots    = "Boxplots",
      ridges      = "Ridges"
    ),
    desc = paste(
      "Differential effects across groups for the top affected items (genes,",
      "regions). The default effect_size style is a lollipop forest of per-item",
      "median differences; boxplots and ridges show the underlying score",
      "distributions side by side. Significance stars indicate Benjamini-Hochberg",
      "adjusted p-values from Wilcoxon or Kruskal-Wallis tests."
    ),
    interpretation = paste(
      "Items labeled with *** (p < 0.001) show the strongest differential",
      "effects between groups. A large median difference combined with",
      "high significance suggests biologically meaningful group-specific",
      "regulation. Items with 'ns' (not significant) show no evidence of",
      "differential effects at the given sample size."
    )
  ),

  target = list(
    title = "Target vs Background",
    styles = c(
      violin  = "Violin",
      ecdf    = "Cumulative (ECDF)",
      density = "Density"
    ),
    desc = paste(
      "Compares the score distribution of a target group (a logical region",
      "column, a gene, or any single categorical element) against the background",
      "of all other variants. The violin shows medians and spread, the ECDF",
      "shows cumulative ranking, and the density shows distributional overlap.",
      "A cached Wilcoxon one-vs-rest p-value is annotated."
    ),
    interpretation = paste(
      "A significant p-value with a higher target median indicates the target",
      "group carries stronger predicted effects than background, supporting its",
      "functional relevance. The violin width and density shape reveal whether",
      "the signal comes from many moderate variants or a few extreme ones."
    )
  ),

  enrichment = list(
    title = "Enrichment Analysis",
    styles = c(
      bar            = "Significance Bars",
      volcano        = "Volcano (effect vs. significance)",
      threshold_scan = "Threshold Sensitivity"
    ),
    desc = paste(
      "Fisher's-Exact-Test enrichment across groups, shown three ways.",
      "Bars rank groups by -log10(adj. P), coloured by enrichment direction.",
      "The volcano plots Log2 Odds Ratio against -log10(adj. P) with point",
      "size for group size. The threshold scan sweeps the hit/non-hit quantile",
      "cutoff and traces each group's log2(OR)."
    ),
    interpretation = paste(
      "Bars/points beyond the significance line are enriched or depleted",
      "(red = more high-scoring variants than expected, blue = fewer). In the",
      "volcano, large points have more statistical power; labelled points are",
      "the top hits. In the threshold scan, flat trajectories indicate",
      "threshold-robust enrichment, while steeply rising or falling curves mean",
      "the signal depends on where the cutoff is placed."
    )
  ),

  locus = list(
    title = "Genomic Locus View",
    desc = paste(
      "Manhattan-style visualization of variants along genomic coordinates",
      "for a specific gene. Lollipop-style markers show variant positions",
      "and their maximum absolute score. Faceted by modality or grouping",
      "variable."
    ),
    interpretation = paste(
      "Tall lollipops indicate variants with high predicted impact at that",
      "genomic position. Clusters of high-scoring variants may indicate",
      "regulatory hotspots. Differences between facets (modalities) reveal",
      "tissue-specific effects at the same genomic position. Large points",
      "indicate multiple scored entries at that position."
    )
  ),

  interval = list(
    title = "Scored Genomic Interval",
    desc = paste(
      "UCSC Genome Browser-style visualization showing the scored genomic",
      "interval with transcript models and variant positions. Tracks from",
      "bottom to top: scored interval, gene annotations, variant markers."
    ),
    interpretation = paste(
      "This view provides genomic context for the scored region. Variant",
      "markers (red diamonds) show the exact positions of scored variants",
      "relative to gene structures (exons, introns, UTRs). Variants falling",
      "within exons may affect protein coding; variants in promoters or UTRs",
      "may affect gene regulation. Strand arrows indicate transcription",
      "direction."
    )
  ),

  # --- Annotation Plots (09_plots_annotation.R) ---

  annotation_region = list(
    title = "Genomic Region Distribution",
    desc = paste(
      "Horizontal bar chart showing how many variants fall into each genomic",
      "region type (CDS, 5'UTR, 3'UTR, Intron, Promoter, Intergenic).",
      "Classification follows a winner-takes-all hierarchy."
    ),
    interpretation = paste(
      "The distribution reflects the genomic context of scored variants.",
      "A high proportion of intronic/intergenic variants is typical for",
      "regulatory scores. Enrichment in CDS or UTR regions compared to",
      "genomic background may indicate protein-coding or post-transcriptional",
      "regulatory effects. Compare to the expected genome-wide distribution",
      "(~1-2% CDS, ~25% intronic, ~45% intergenic) to identify deviations."
    )
  ),

  annotation_tss = list(
    title = "Distance to Nearest TSS",
    desc = paste(
      "Density plot showing the distribution of distances from each variant",
      "to the nearest Transcription Start Site (TSS). Uses a symmetric",
      "log10 scale to accommodate both proximal and distal variants."
    ),
    interpretation = paste(
      "A peak near zero indicates many variants close to TSSs (promoter",
      "region). The percentage of variants within +/-2 kb is reported in",
      "the subtitle. Regulatory variants often cluster near TSSs, so a",
      "high proportion of proximal variants suggests promoter-centric",
      "regulation. A bimodal distribution may indicate both promoter-proximal",
      "and distal enhancer effects."
    )
  ),

  annotation_custom = list(
    title = "Custom Region Overlap",
    desc = paste(
      "Bar chart showing the number of variants overlapping with user-defined",
      "custom regions (e.g., HARs, enhancers, TFBS peaks). Regions are",
      "auto-detected from boolean is_*/in_* columns."
    ),
    interpretation = paste(
      "The count and percentage show what fraction of all scored variants",
      "falls within each custom region. A high overlap rate with a specific",
      "region class (e.g., HARs) suggests that the scored interval may be",
      "functionally relevant in the context of that annotation. Use",
      "av_plot_target() to test whether scores differ inside vs.",
      "outside these regions."
    )
  ),

  # --- QC Plots (02_qc.R) ---

  specificity = list(
    title = "Variant Specificity",
    styles = c(
      impact    = "Impact vs. Specificity (scatter)",
      tau       = "Tau bars per element",
      top_element = "Dominant element frequency (consensus)"
    ),
    desc = paste(
      "Specificity views built on Tau (Yanai et al. 2005). The impact style is a",
      "scatter of maximum absolute impact (y) against specificity (x) per",
      "variant, coloured by evidence tier, with the top variants labelled. The",
      "tau style draws Tau as a bar per unit, showing how concentrated",
      "each unit is across the chosen variable. The top_element style counts how",
      "often each variable element is the strongest (winner) across units, a",
      "descriptive consensus summary."
    ),
    interpretation = paste(
      "In the impact scatter, variants in the upper-right quadrant (high impact,",
      "high specificity) have strong, element-selective regulatory effects, prime",
      "candidates for context-specific causal variants; the upper-left (high",
      "impact, low specificity) shows broad effects spread across elements. Green",
      "points (Tier 1) have direct gene-score evidence, red points (Tier 2) rely",
      "on proximity-based target-gene assignment. In the tau bars, tall bars are",
      "units whose signal is restricted to few elements. In top_element, the",
      "longest bar is the element that dominates most units; a flat profile means",
      "no single element dominates."
    )
  ),

  priority = list(
    title = "Variant Prioritization",
    desc = paste(
      "Ranked bar chart of the top variants by priority_rank, the mean",
      "percentile across the selected criteria (strength, specificity,",
      "evidence breadth). Bars on the Pareto front are highlighted."
    ),
    interpretation = paste(
      "priority_rank is a transparent equal-weighted rank, not a calibrated",
      "score: it orders variants, it does not quantify effect. Pareto-highlighted",
      "variants are the defensible shortlist: no other variant beats them on",
      "every criterion at once. The subtitle reports how many of the total",
      "variants are shown."
    )
  )
)


# Getter: av_get_plot_info

#' Get Plot Metadata from Registry
#'
#' Safe getter that returns metadata for a given plot ID. Returns a
#' sensible fallback if the ID is not found.
#'
#' @param plot_id Character. The ID of the plot in \code{av_plot_info}.
#' @return A list with \code{title}, \code{desc}, and \code{interpretation}.
#' @keywords internal
av_get_plot_info <- function(plot_id) {
  # Handle NULL or empty

  if (is.null(plot_id) || !nzchar(plot_id)) {
    return(list(
      title = "Plot",
      desc = "No description available.",
      interpretation = "No interpretation guide available for this plot."
    ))
  }

  info <- av_plot_info[[plot_id]]

  if (is.null(info)) {
    return(list(
      title = "Plot",
      desc = "No description available for this plot type.",
      interpretation = "No interpretation guide available for this plot."
    ))
  }

  info
}


# Roxygen Generator: av_doc_plot_info()

#' Generate Roxygen @section from Plot Registry
#'
#' Returns a character vector suitable for \code{@eval} in Roxygen headers.
#' When called as \code{@eval AlphaVaR:::av_doc_plot_info("id")}, it writes
#' the interpretation text as a static \code{@section} into the .Rd file.
#'
#' @param plot_id Character. The ID of the plot in \code{av_plot_info}.
#' @return Character vector of Roxygen-formatted lines.
#' @keywords internal
av_doc_plot_info <- function(plot_id) {
  info <- av_plot_info[[plot_id]]

  if (is.null(info)) {
    return("@section Interpretation: No interpretation guide available for this plot.")
  }

  c(
    "@section Interpretation:",
    info$interpretation
  )
}


# UI Helper: av_ui_plot_header()

#' Create a Card Header with Help Popover
#'
#' Generates a \code{bslib::card_header()} with the plot title and a "?"
#' popover containing description and interpretation from \code{av_plot_info}.
#' Useful when \code{av_ui_plot_card()} cannot be used due to custom card
#' structure (e.g., conditionalPanel inside body).
#'
#' @param plot_id Character. The ID in \code{av_plot_info} for metadata.
#'
#' @return A \code{bslib::card_header()} shiny.tag.
#'
#' @examples
#' # Title and popover text are read from av_plot_info, so a card header cannot
#' # drift away from the documentation of the plot it sits on.
#' header <- av_ui_plot_header("enrichment")
#' class(header)
#' grepl("Enrichment Analysis", as.character(header), fixed = TRUE)
#'
#' @export
#' @keywords internal
av_ui_plot_header <- function(plot_id) {
  info <- av_get_plot_info(plot_id)

  help_icon <- bslib::popover(
    shiny::tags$button(
      type = "button",
      class = "btn btn-link btn-sm p-0 ms-2",
      style = "font-size: 1.1em; color: #6c757d; vertical-align: middle;",
      shiny::icon("circle-question")
    ),
    shiny::tags$div(
      shiny::tags$h6("Description", class = "fw-bold mb-1"),
      shiny::tags$p(info$desc, class = "mb-2", style = "font-size: 0.9em;"),
      shiny::tags$h6("Interpretation Guide", class = "fw-bold mb-1"),
      shiny::tags$p(info$interpretation, class = "mb-0", style = "font-size: 0.9em;")
    ),
    title = info$title,
    placement = "auto"
  )

  bslib::card_header(
    shiny::tags$div(
      class = "d-flex align-items-center",
      shiny::tags$span(info$title),
      help_icon
    )
  )
}


# UI Wrapper: av_ui_plot_card()

#' Create a Plot Card with Help Popover for Shiny
#'
#' Wraps a plot output in a \code{bslib::card()} with a help icon in the
#' header. Clicking the icon shows a popover with the plot's description
#' and interpretation from \code{av_plot_info}.
#'
#' @param output_id Character. The Shiny output ID for the plot.
#' @param plot_id Character. The ID in \code{av_plot_info} for metadata.
#' @param height Character. CSS height for the plot output (default "400px").
#' @param max_height Character or NULL. CSS max-height for the card container.
#'   When set, the card becomes scrollable if content exceeds this height.
#' @param output_type Character. Either "plot" (default) for
#'   \code{shiny::plotOutput} or "plotly" for \code{plotly::plotlyOutput}.
#' @param full_screen Logical. Enable fullscreen toggle on the card (default TRUE).
#' @param footer Optional. A \code{shiny::tags} element to add as card footer.
#' @param sidebar Optional. A \code{bslib::sidebar()} element for plot controls.
#' @param export Logical. Append a collapsed figure-export block (size, dpi,
#'   format, download button) to the card footer (default TRUE). The matching
#'   server handler is \code{av_server_plot_download(output_id, ...)}; without
#'   it the download button stays dead.
#'
#' @return A \code{bslib::card()} shiny.tag.
#'
#' @examples
#' # The card wraps shiny::plotOutput("dashboard_ecdf") and takes its header,
#' # description and interpretation from the "distribution" registry entry.
#' card <- av_ui_plot_card("dashboard_ecdf", plot_id = "distribution",
#'                         height = "300px")
#' class(card)
#' grepl("dashboard_ecdf", as.character(card), fixed = TRUE)
#'
#' # Drop the export block when no av_server_plot_download() handler exists,
#' # otherwise the card shows a download button that never responds.
#' plain <- av_ui_plot_card("dashboard_ecdf", "distribution", export = FALSE)
#' grepl("Export figure", as.character(plain), fixed = TRUE)
#'
#' @export
#' @keywords internal
#' @importFrom bslib card card_header card_body card_footer popover layout_sidebar
#' @importFrom shiny plotOutput tags tagList icon
av_ui_plot_card <- function(output_id,
                            plot_id,
                            height = "400px",
                            max_height = NULL,
                            output_type = c("plot", "plotly"),
                            full_screen = TRUE,
                            footer = NULL,
                            sidebar = NULL,
                            export = TRUE) {

  output_type <- match.arg(output_type)

  # Reuse av_ui_plot_header() for DRY
  header <- av_ui_plot_header(plot_id)

  # Build plot output element
  plot_output <- if (output_type == "plotly") {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      shiny::tags$p("plotly package required", class = "text-muted")
    } else {
      plotly::plotlyOutput(output_id, height = height)
    }
  } else {
    shiny::plotOutput(output_id, height = height)
  }

  # Assemble card body (with optional sidebar for controls)
  body_content <- if (!is.null(sidebar)) {
    bslib::layout_sidebar(
      sidebar = sidebar,
      plot_output
    )
  } else {
    bslib::card_body(plot_output)
  }

  # Build card components
  card_parts <- list(header, body_content, full_screen = full_screen)

  # Add max_height for scrollable cards
  if (!is.null(max_height)) {
    card_parts[["max_height"]] <- max_height
  }

  footer_content <- if (export) {
    shiny::tagList(footer, av_ui_export_panel(output_id))
  } else {
    footer
  }

  if (!is.null(footer_content)) {
    card_parts <- c(card_parts, list(bslib::card_footer(footer_content)))
  }

  do.call(bslib::card, card_parts)
}


# UI Helper: av_ui_export_panel()

#' Create the Collapsed Figure-Export Block of a Plot Card
#'
#' Renders the geometry controls (width and height in cm, resolution in dpi,
#' file format) plus the download button that
#' \code{av_server_plot_download()} serves. Collapsed by default so the card
#' keeps its plotting area. Widget ids come from
#' \code{av_export_input_ids(output_id)}.
#'
#' @param output_id Character. The Shiny output id of the plot.
#'
#' @return A \code{bslib::accordion()} shiny.tag.
#' @export
#' @keywords internal
#' @importFrom bslib accordion accordion_panel
#' @importFrom shiny numericInput selectInput downloadButton tags icon
#' @examples
#' av_ui_export_panel("dashboard_ecdf")
av_ui_export_panel <- function(output_id) {
  ids <- av_export_input_ids(output_id)
  defaults <- .AV_EXPORT_DEFAULTS

  bslib::accordion(
    open = FALSE,
    class = "av-export-accordion",
    bslib::accordion_panel(
      title = "Export figure",
      icon = shiny::icon("download"),
      shiny::tags$div(
        class = "row g-2",
        shiny::tags$div(
          class = "col-6",
          shiny::numericInput(ids$width, "Width (cm)", value = defaults$width_cm,
                              min = 2, max = 50, step = 0.5, width = "100%")
        ),
        shiny::tags$div(
          class = "col-6",
          shiny::numericInput(ids$height, "Height (cm)", value = defaults$height_cm,
                              min = 2, max = 50, step = 0.5, width = "100%")
        ),
        shiny::tags$div(
          class = "col-6",
          shiny::numericInput(ids$dpi, "Resolution (dpi)", value = defaults$dpi,
                              min = 72, max = 1200, step = 50, width = "100%")
        ),
        shiny::tags$div(
          class = "col-6",
          shiny::selectInput(ids$format, "Format",
                             choices = c(PNG = "png", PDF = "pdf"),
                             selected = defaults$format, width = "100%")
        )
      ),
      shiny::downloadButton(ids$download, "Download figure",
                            class = "btn-sm btn-outline-primary w-100")
    )
  )
}


# Registry: av_help_info (Non-Plot Elements)

#' Help Metadata Registry for Tabs and UI Elements
#'
#' Internal named list containing metadata for Shiny tabs, sidebar elements,
#' and other non-plot UI components. Each entry has \code{title} and
#' \code{desc} (and optionally \code{detail}). This is the single source of
#' truth for help texts displayed via \code{av_ui_help_popover()} and
#' written to .Rd files via \code{av_doc_help_info()}.
#'
#' @keywords internal
av_help_info <- list(


  # --- Tabs ---

  tab_dashboard = list(
    title = "Dashboard",
    desc = paste(
      "Overview of your variant dataset. Value boxes summarize key metrics",
      "(total entries, unique variants, genes, modalities, mean score).",
      "The QC zone shows cumulative score distributions and saturation",
      "diagnostics. The biology zone shows the scored genomic interval",
      "and effect directionality across groups."
    )
  ),

  tab_landscape = list(
    title = "Biological Landscape",
    desc = paste(
      "Genomic annotation overview showing the distribution of variants",
      "across functional regions (CDS, UTR, intron, promoter, intergenic),",
      "their distance to the nearest TSS, and overlap with custom annotations.",
      "Requires gene annotation via av_annotate_genes() before use."
    )
  ),

  tab_prioritization = list(
    title = "Causal Prioritization",
    desc = paste(
      "Two-stage pipeline for identifying causal variants. Stage 1 computes",
      "regulatory impact, pleiotropy, and gene annotation (button-triggered).",
      "Stage 2 scores variants using a simple or expert method with",
      "adjustable weights. Results include the AlphaVaR Index, target gene",
      "assignment, and evidence tier classification."
    )
  ),

  tab_enrichment = list(
    title = "Single-Group Enrichment",
    desc = paste(
      "Explores enrichment of high-impact variants within individual groups",
      "(tissues, modalities). Shows score distributions as ridge plots,",
      "Fisher's Exact Test results as volcano and bar charts, and effect",
      "size rankings as boxplots. Use the sidebar controls to switch",
      "grouping variables and select specific groups."
    )
  ),

  tab_comparison = list(
    title = "Group Comparison",
    desc = paste(
      "Differential analysis comparing variant scores across groups. Three",
      "modes: Pairwise (all-vs-all Wilcoxon/Kruskal-Wallis), Reference",
      "(many-to-one against a baseline), and Intersection (shared top-N",
      "items). Select grouping and comparison variables, then run the",
      "analysis to see BH-adjusted results."
    )
  ),

  tab_genomic_view = list(
    title = "Genomic View",
    desc = paste(
      "Gene-level impact dashboard. The leaderboard ranks genes by maximum",
      "quantile score and enrichment significance. Selecting a gene shows",
      "its locus plot (variant positions along genomic coordinates) and a",
      "density comparison against the locus background. Requires gene",
      "annotation."
    )
  ),

  tab_data_explorer = list(
    title = "Data Explorer",
    desc = paste(
      "Interactive data table of all variants in the current filtered",
      "dataset. Supports column-level search, sorting, and CSV/Excel",
      "export via the buttons above the table."
    )
  ),

  tab_report = list(
    title = "Report Builder",
    desc = paste(
      "Build custom analysis reports by selecting, reordering, and",
      "configuring report blocks. Save templates as YAML for reuse,",
      "or generate an HTML report from the current configuration.",
      "Each block maps to an av_* function with adjustable parameters."
    )
  ),


  # --- Sidebar UI Elements ---

  ui_score_switcher = list(
    title = "Score Metric",
    desc = paste(
      "Switch between Quantile Score (statistical rarity, bounded 0-1)",
      "and Raw Score (predicted physical magnitude, unbounded). Switching",
      "clears all cached statistics and triggers recalculation. Use the",
      "Hybrid Score plot on the Dashboard to compare both metrics."
    )
  ),

  ui_filter_builder = list(
    title = "Filter Builder",
    desc = paste(
      "Chain multiple filters to drill down into your data. Each filter",
      "can select Top N entries by a grouping column, match a specific",
      "value, or apply a score threshold. Filters are applied sequentially",
      "(pipeline). The analysis path breadcrumbs above the main panel",
      "track your filter history."
    )
  ),

  ui_cohort_builder = list(
    title = "Cohort Builder",
    desc = paste(
      "Tag the current filtered data as a named cohort. 'Exact Rows Only'",
      "tags only the currently visible rows; 'All Rows for Variant' tags",
      "all rows sharing the same variant IDs. Tagged cohorts appear as a",
      "new column that can be used for group comparisons."
    )
  ),


  # --- Sidebar Settings Panels (TASK_33) ---

  ui_comp_settings = list(
    title = "Group Comparison Settings",
    desc = paste(
      "Configure differential analysis between groups. Three modes:",
      "Pairwise tests all groups against each other (Wilcoxon/Kruskal-Wallis),",
      "Reference compares each group against a chosen baseline,",
      "and Intersection finds shared top-N items across groups.",
      "Select a grouping variable to define groups and a comparison",
      "variable (e.g., gene) to test for differential effects.",
      "P-values are adjusted with Benjamini-Hochberg correction."
    )
  ),

  ui_prio_settings = list(
    title = "Causal Prioritization Settings",
    desc = paste(
      "Two-stage causal variant identification pipeline.",
      "Stage 1 (button-triggered): computes regulatory impact, pleiotropy,",
      "gene annotation, and tissue-level enrichment.",
      "Stage 2 (reactive): scores variants using either Simple",
      "(data-driven, no tuning) or Custom Weights (interactive sliders",
      "for region, modality, and biosample weights).",
      "Results include the AlphaVaR Index, target gene assignment,",
      "and evidence tier classification."
    )
  )
)


# Getter: av_get_help_info

#' Get Help Metadata from Registry
#'
#' Safe getter that returns metadata for a given help ID. Returns a
#' sensible fallback if the ID is not found.
#'
#' @param help_id Character. The ID of the element in \code{av_help_info}.
#' @return A list with \code{title} and \code{desc}.
#' @keywords internal
av_get_help_info <- function(help_id) {
  if (is.null(help_id) || !nzchar(help_id)) {
    return(list(
      title = "Help",
      desc = "No description available."
    ))
  }

  info <- av_help_info[[help_id]]

  if (is.null(info)) {
    return(list(
      title = "Help",
      desc = "No description available for this element."
    ))
  }

  info
}


# Roxygen Generator: av_doc_help_info()

#' Generate Roxygen @@section from Help Registry
#'
#' Returns a character vector suitable for \code{@@eval} in Roxygen headers.
#' When called as \code{@@eval AlphaVaR:::av_doc_help_info("id")}, it writes
#' the description text as a static \code{@@section} into the .Rd file.
#'
#' @param help_id Character. The ID of the element in \code{av_help_info}.
#' @return Character vector of Roxygen-formatted lines.
#' @keywords internal
av_doc_help_info <- function(help_id) {
  info <- av_help_info[[help_id]]

  if (is.null(info)) {
    return("@section Description: No description available for this element.")
  }

  c(
    paste0("@section ", info$title, ":"),
    info$desc
  )
}


# UI Helper: av_ui_help_popover()

#' Create a Standalone Help Popover Icon
#'
#' Generates a "?" icon button wrapped in a \code{bslib::popover} that
#' displays title and description from \code{av_help_info}. Use this for
#' sidebar elements, tab headers, and other non-plot UI components where
#' \code{av_ui_plot_card()} is not appropriate.
#'
#' @param help_id Character. The ID in \code{av_help_info} for metadata.
#'
#' @return A \code{bslib::popover} shiny.tag.
#'
#' @examples
#' # Attach next to a sidebar control to explain it from the av_help_info entry.
#' pop <- av_ui_help_popover("ui_score_switcher")
#' class(pop)
#' grepl("Quantile Score", as.character(pop), fixed = TRUE)
#'
#' @export
#' @keywords internal
#' @importFrom bslib popover
#' @importFrom shiny tags icon
av_ui_help_popover <- function(help_id) {
  info <- av_get_help_info(help_id)

  bslib::popover(
    shiny::tags$button(
      type = "button",
      class = "btn btn-link btn-sm p-0 ms-2",
      style = "font-size: 1.0em; color: #6c757d; vertical-align: middle;",
      shiny::icon("circle-question")
    ),
    shiny::tags$div(
      shiny::tags$p(info$desc, class = "mb-0", style = "font-size: 0.9em;")
    ),
    title = info$title,
    placement = "auto"
  )
}


# UI Helper: av_ui_tab_intro()

#' Create a Tab Introduction Text Block
#'
#' Generates a small descriptive text block to be placed at the top of a
#' Shiny tab panel. Pulls text from \code{av_help_info}.
#'
#' @param help_id Character. The ID in \code{av_help_info} (e.g.,
#'   \code{"tab_dashboard"}).
#'
#' @return A \code{shiny::tags$div} element.
#'
#' @examples
#' intro <- av_ui_tab_intro("tab_dashboard")
#' class(intro)
#' as.character(intro)
#'
#' # An unregistered id falls back to placeholder text, so a tab still renders.
#' as.character(av_ui_tab_intro("not_a_registered_id"))
#'
#' @export
#' @keywords internal
#' @importFrom shiny tags icon
av_ui_tab_intro <- function(help_id) {
  info <- av_get_help_info(help_id)

  shiny::tags$div(
    class = "mb-3 text-muted",
    style = "font-size: 0.9em;",
    shiny::icon("circle-info", class = "me-1"),
    info$desc
  )
}
