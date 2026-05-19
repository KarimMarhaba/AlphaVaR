# R/00_metadata.R
# Single Source of Truth for ALL help texts — plots, tabs, and UI elements.
# Used by:
#   - Shiny App: av_ui_plot_card() / av_ui_help_popover() render popovers
#   - Roxygen:   @eval AlphaVaR:::av_doc_plot_info("id") / av_doc_help_info("id")
#   - pkgdown:   Same Roxygen-generated .Rd content

# ===========================================================================
# Registry: av_plot_info
# ===========================================================================

#' Plot Metadata Registry
#'
#' Internal named list containing metadata for all \code{av_plot_*} functions.
#' Each entry has \code{title}, \code{desc}, and \code{interpretation}.
#' This is the single source of truth for plot help texts.
#'
#' @keywords internal
av_plot_info <- list(

  # --- Distribution Plots (06_viz_distribution.R) ---

  ridges = list(
    title = "Score Distributions",
    desc = paste(
      "Ridge plot showing the probability density of variant effect scores",
      "for each group (e.g., tissue or modality) as stacked ridgelines.",
      "Groups are sorted by median score to reveal systematic shifts."
    ),
    interpretation = paste(
      "Groups shifted to the right have systematically higher impact scores.",
      "A broad distribution indicates heterogeneous effects within a group,",
      "while a narrow peak suggests consistent behavior. If the fill gradient",
      "intensifies towards the right, there is an enrichment of high-impact",
      "variants in that group."
    )
  ),

  ranking = list(
    title = "Effect Size Ranking",
    desc = paste(
      "Boxplot displaying variant effect scores per group, sorted by",
      "median value. A global median reference line (red dashed) allows",
      "comparison of each group against the overall dataset."
    ),
    interpretation = paste(
      "Groups above the red reference line have above-average impact scores.",
      "The box spans the interquartile range (IQR, 25th-75th percentile).",
      "Whiskers extend to 1.5x IQR. Outliers beyond whiskers represent",
      "individual extreme variants. A compressed box with many outliers",
      "suggests a skewed distribution with a few high-impact variants."
    )
  ),

  ecdf = list(
    title = "Cumulative Score Distribution",
    desc = paste(
      "Empirical Cumulative Distribution Function (ECDF) showing the",
      "proportion of variants at or below each score value. Each curve",
      "represents one group (e.g., tissue, modality)."
    ),
    interpretation = paste(
      "A curve shifted to the right indicates that group has systematically",
      "higher scores. The vertical separation between curves at any score",
      "threshold shows the difference in proportion of variants exceeding",
      "that threshold. Crossing curves suggest non-uniform effects across",
      "the score range."
    )
  ),

  directionality = list(
    title = "Effect Directionality Distribution",
    desc = paste(
      "Histogram of raw scores (not absolute) showing the balance between",
      "loss-of-function (negative, red) and gain-of-function (positive, green)",
      "effects. Faceted by group to compare directional patterns."
    ),
    interpretation = paste(
      "A symmetric distribution centered around zero suggests balanced",
      "regulatory effects. A skew towards negative values indicates",
      "predominantly repressive effects (loss of chromatin accessibility,",
      "reduced expression). A skew towards positive values indicates",
      "predominantly activating effects. Tissue-specific asymmetry may",
      "reveal lineage-specific regulatory logic."
    )
  ),

  comparison = list(
    title = "Differential Score Comparison",
    desc = paste(
      "Side-by-side boxplots comparing variant effect scores between two",
      "or more groups for the top differentially affected items (genes,",
      "regions). Significance stars indicate Benjamini-Hochberg adjusted",
      "p-values from Wilcoxon or Kruskal-Wallis tests."
    ),
    interpretation = paste(
      "Items labeled with *** (p < 0.001) show the strongest differential",
      "effects between groups. A large median difference combined with",
      "high significance suggests biologically meaningful group-specific",
      "regulation. Items with 'ns' (not significant) show no evidence of",
      "differential effects at the given sample size."
    )
  ),

  prioritization = list(
    title = "Region Prioritization Analysis",
    desc = paste(
      "Compares the distribution of variant scores inside vs. outside an",
      "annotated genomic region (e.g., HARs, enhancers). Displays either",
      "a violin plot or ECDF with a Wilcoxon p-value annotation."
    ),
    interpretation = paste(
      "A significant p-value (< 0.05) with higher median inside the region",
      "suggests that variants in the annotated region have stronger predicted",
      "effects than background. This supports functional relevance of the",
      "region. The violin width shows the density of variants at each score",
      "level, revealing whether the signal comes from many moderate variants",
      "or a few extreme ones."
    )
  ),

  threshold_scan = list(
    title = "Enrichment Threshold Sensitivity",
    desc = paste(
      "Iterates Fisher enrichment over a sequence of quantile-score thresholds",
      "and plots the log2(OR) trajectory per group. Each line shows how a",
      "group's enrichment signal moves as the hit/non-hit cutoff shifts."
    ),
    interpretation = paste(
      "Flat trajectories indicate threshold-robust enrichment: the group is",
      "consistently over- or under-represented across stringency levels.",
      "Steeply rising or falling curves indicate that the enrichment depends",
      "on where the cutoff is placed, and any single-threshold result for that",
      "group should be reported with the sensitivity caveat. Lines crossing",
      "y = 0 flip from enrichment to depletion (or vice versa) as the cutoff",
      "changes."
    )
  ),

  drilldown = list(
    title = "Drill-Down Plot",
    desc = paste(
      "Filters the dataset to one level of an outer grouping (e.g., one",
      "output_type) and re-runs a distribution plot with a finer inner",
      "grouping (e.g., biosample_name)."
    ),
    interpretation = paste(
      "Use to inspect the composition of a single category seen in a",
      "top-level plot. A loss/gain imbalance, score-distribution shift, or",
      "outlier sub-group visible at the inner grouping localises the signal",
      "that the outer plot only shows in aggregate."
    )
  ),

  # --- Enrichment Plots (06_viz_enrichment.R) ---

  volcano = list(
    title = "Enrichment Volcano Plot",
    desc = paste(
      "Visualizes Fisher's Exact Test results for each group. X-axis shows",
      "the Log2 Odds Ratio (effect size), Y-axis shows -log10(adj. P-value)",
      "(statistical significance). Point size reflects the number of",
      "variants per group. Color encodes direction (Enriched/Depleted)",
      "gated by significance threshold."
    ),
    interpretation = paste(
      "Points above the dashed horizontal line are statistically significant",
      "(adj. P < threshold). Red points (Enriched) have more high-scoring",
      "variants than expected; blue points (Depleted) have fewer. Grey points",
      "are not significant. Large points represent groups with many variants,",
      "increasing statistical power. Labeled points are the top hits."
    )
  ),

  enrichment_bar = list(
    title = "Enrichment Significance",
    desc = paste(
      "Horizontal bar chart ranking all groups (e.g., tissues, modalities)",
      "by their enrichment significance from Fisher's Exact Test.",
      "Bar length shows -log10(adj. P-value). Color encodes direction:",
      "red = enriched for high-scoring variants, blue = depleted."
    ),
    interpretation = paste(
      "Bars extending beyond the dashed vertical line are statistically",
      "significant (adj. P < threshold). Longer bars indicate stronger",
      "statistical evidence. Red bars represent groups with more high-impact",
      "variants than expected by chance; blue bars have fewer. This plot is",
      "the primary tool for identifying which tissues or assays show the",
      "strongest enrichment signal."
    )
  ),

  score_hybrid = list(
    title = "Hybrid Score Comparison",
    desc = paste(
      "Scatterplot comparing quantile scores (Y-axis, bounded) against raw",
      "scores (X-axis, unbounded). Reveals saturation artifacts where the",
      "quantile score plateaus but raw scores continue to diverge."
    ),
    interpretation = paste(
      "Points clustered at the top (quantile ~ 1.0) but spread horizontally",
      "indicate saturation: the quantile score cannot distinguish between",
      "strong and extremely strong effects. Red-highlighted points are in",
      "the saturation zone (|quantile| > 0.99). For these variants, the raw",
      "score is more informative. A tight diagonal relationship suggests",
      "that quantile scores are sufficient for ranking."
    )
  ),

  # --- Genome Plots (07_viz_genome.R) ---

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
      "av_plot_prioritization() to test whether scores differ inside vs.",
      "outside these regions."
    )
  ),

  # --- QC Plots (02_qc.R) ---

  qc_dist = list(
    title = "Score Distribution",
    desc = paste(
      "QC histogram or density plot of the active score distribution across",
      "all entries. The plot reflects the currently active score mode",
      "(quantile or raw). Used for quality control to identify artifacts,",
      "batch effects, or unexpected distributional patterns."
    ),
    interpretation = paste(
      "A roughly symmetric distribution centered near zero is expected for",
      "most genomic assays. Heavy tails indicate the presence of extreme",
      "variants. A bimodal distribution may suggest batch effects or mixed",
      "data sources. Peaks at the boundaries (0 or 1 for quantile scores)",
      "indicate saturation and warrant investigation with the hybrid score",
      "plot."
    )
  ),

  gene_vs_background = list(
    title = "Gene vs Locus Background",
    desc = paste(
      "Density overlay comparing the score distribution of a selected gene",
      "against all other variants in the dataset (locus background).",
      "The Fisher enrichment p-value is annotated in the plot area."
    ),
    interpretation = paste(
      "If the gene's distribution (colored) is shifted to the right of the",
      "background (gray), this gene harbors variants with systematically",
      "higher impact scores than the locus average. A significant p-value",
      "(adj. P < 0.05) confirms that this enrichment is unlikely due to",
      "chance. A broad gene distribution with a long right tail suggests",
      "a few extreme variants driving the signal."
    )
  ),

  # --- Causal Prioritization Plots (06_viz_causal_prioritization.R) ---

  pleiotropy_impact = list(
    title = "Variant Impact vs. Tissue Pleiotropy",
    desc = paste(
      "Scatter plot comparing the maximum absolute regulatory impact score",
      "(y-axis) against the pleiotropy index (Coefficient of Variation of",
      "tissue-level scores, x-axis) for each variant, coloured by evidence",
      "tier. Top variants by AlphaVaR Index are labelled."
    ),
    interpretation = paste(
      "Variants in the upper-left quadrant (high impact, low pleiotropy) have",
      "strong, tissue-specific regulatory effects — prime candidates for",
      "context-specific causal variants. Variants in the upper-right quadrant",
      "(high impact, high pleiotropy) show broad systemic effects across many",
      "tissues. Green points (Tier 1) have direct gene-score evidence;",
      "red points (Tier 2) rely on proximity-based target gene assignment."
    )
  ),

  tissue_enrichment = list(
    title = "Tissue Enrichment by Biosample",
    desc = paste(
      "Horizontal bar chart ranking the top 20 tissues/biosamples by their",
      "enrichment significance from Fisher's Exact Test (BH-adjusted p-value).",
      "Bars extending beyond the dashed line are statistically significant.",
      "Red bars = enriched for high-scoring variants; grey bars = not significant."
    ),
    interpretation = paste(
      "Significantly enriched tissues are those in which variants show",
      "systematically higher regulatory impact than expected by chance.",
      "A strong signal in a specific tissue type (e.g., brain cortex) can",
      "help narrow down the causal tissue context for the variant. Short,",
      "grey bars indicate tissues with no detectable enrichment at the",
      "given sample size."
    )
  )
)


# ===========================================================================
# Getter: av_get_plot_info()
# ===========================================================================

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


# ===========================================================================
# Roxygen Generator: av_doc_plot_info()
# ===========================================================================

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


# ===========================================================================
# UI Helper: av_ui_plot_header()
# ===========================================================================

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


# ===========================================================================
# UI Wrapper: av_ui_plot_card()
# ===========================================================================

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
#'
#' @return A \code{bslib::card()} shiny.tag.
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
                            sidebar = NULL) {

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

  # Add footer if provided
  if (!is.null(footer)) {
    card_parts <- c(card_parts, list(bslib::card_footer(footer)))
  }

  do.call(bslib::card, card_parts)
}


# ===========================================================================
# Registry: av_help_info (Non-Plot Elements)
# ===========================================================================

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


# ===========================================================================
# Getter: av_get_help_info()
# ===========================================================================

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


# ===========================================================================
# Roxygen Generator: av_doc_help_info()
# ===========================================================================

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


# ===========================================================================
# UI Helper: av_ui_help_popover()
# ===========================================================================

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


# ===========================================================================
# UI Helper: av_ui_tab_intro()
# ===========================================================================

#' Create a Tab Introduction Text Block
#'
#' Generates a small descriptive text block to be placed at the top of a
#' Shiny tab panel. Pulls text from \code{av_help_info}.
#'
#' @param help_id Character. The ID in \code{av_help_info} (e.g.,
#'   \code{"tab_dashboard"}).
#'
#' @return A \code{shiny::tags$div} element.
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
