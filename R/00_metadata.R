# R/00_metadata.R
# TASK_14: Plot Metadata Registry & UI Help System
# Single Source of Truth for plot descriptions and interpretations.
# Used by:
#   - Shiny App: av_ui_plot_card() renders popover with info
#   - Roxygen:   @eval AlphaVaR:::av_doc_plot_info("id") writes @section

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
    title = "Score Distributions (Ridge Plot)",
    desc = paste(
      "Shows the probability density of variant effect scores for each group",
      "(e.g., tissue or modality) as stacked ridgelines. Groups are sorted",
      "by median score to reveal systematic shifts."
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
    title = "Effect Size Ranking (Boxplot)",
    desc = paste(
      "Displays boxplots of variant effect scores per group, sorted by",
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
    title = "Cumulative Score Distribution (ECDF)",
    desc = paste(
      "Empirical Cumulative Distribution Function showing the proportion",
      "of variants at or below each score value. Each curve represents",
      "one group (e.g., tissue, modality)."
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
    title = "Enrichment Significance (Bar Chart)",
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
    title = "Hybrid Score Comparison (Quantile vs Raw)",
    desc = paste(
      "Scatterplot of quantile scores (Y-axis, bounded) against raw scores",
      "(X-axis, unbounded). Reveals saturation artifacts where the quantile",
      "score plateaus but raw scores continue to diverge."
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
    title = "Genomic Locus View (Manhattan-style)",
    desc = paste(
      "Visualizes variants along genomic coordinates for a specific gene.",
      "Lollipop-style markers show variant positions and their maximum",
      "absolute score. Faceted by modality or grouping variable."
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
    title = "Scored Genomic Interval (Browser View)",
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

  # --- Mechanism Plots (14_mechanism.R) ---

  mechanism_pathway = list(
    title = "Pathway Enrichment Dotplot",
    desc = paste(
      "Dotplot of Gene Ontology (GO) or KEGG enrichment results. Y-axis",
      "shows pathway descriptions, X-axis shows the gene ratio (fraction",
      "of pathway genes in the high-impact set). Color encodes FDR,",
      "size encodes gene count."
    ),
    interpretation = paste(
      "Pathways with large, dark-red dots are the most significant and",
      "represent biological processes enriched among high-impact genes.",
      "The gene ratio indicates what fraction of a pathway's genes carry",
      "high-impact variants. Clustering of related terms (e.g., multiple",
      "neuronal pathways) strengthens the biological signal. Small,",
      "blue dots are less significant and should be interpreted cautiously."
    )
  ),

  mechanism_motif = list(
    title = "TF Motif Disruption Analysis",
    desc = paste(
      "Bar chart of transcription factor (TF) motifs ranked by the number",
      "of variants that disrupt or enhance their binding. Color indicates",
      "whether variants predominantly disrupt (red) or enhance (green)",
      "the predicted TF binding."
    ),
    interpretation = paste(
      "Motifs with many disrupted variants suggest that high-impact variants",
      "may be breaking TF binding sites, potentially altering gene regulation.",
      "Enhanced motifs may create novel binding sites. The TF names (from",
      "JASPAR) can be cross-referenced with known regulatory networks to",
      "identify candidate master regulators affected by the scored variants."
    )
  ),

  # --- QC Plots (02_qc.R) ---

  qc_dist = list(
    title = "Score Distribution (QC)",
    desc = paste(
      "Histogram or density plot of the raw score distribution across all",
      "variants. Used for quality control to identify artifacts, batch",
      "effects, or unexpected distributional patterns."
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

  # --- Validation Plots (08_validation.R) ---

  benchmark_scatter = list(
    title = "Benchmark Scatterplot",
    desc = paste(
      "Scatterplot comparing AlphaGenome scores (X-axis) against an external",
      "metric (Y-axis, e.g., CADD, PhyloP). Shows correlation statistics",
      "and optional quadrant lines for discordance analysis."
    ),
    interpretation = paste(
      "A positive correlation (rho > 0) indicates agreement between",
      "AlphaGenome and the external method. Points in the upper-right",
      "(consensus high) are validated high-impact variants. Points in the",
      "lower-left (consensus low) are likely benign. Novelty candidates",
      "(high AlphaGenome, low external) may represent predictions unique",
      "to AlphaGenome's deep learning approach."
    )
  ),

  compare_venn = list(
    title = "Top Hits Venn Diagram",
    desc = paste(
      "Two-circle Venn diagram showing the overlap of top-ranked variants",
      "between AlphaGenome and an external scoring method."
    ),
    interpretation = paste(
      "The overlap fraction indicates how well the two methods agree on",
      "the most important variants. A high overlap validates AlphaGenome's",
      "predictions. Variants unique to AlphaGenome ('AlphaVaR Only') are",
      "potential novelty candidates that merit further investigation."
    )
  ),

  # --- Clinical Validation Plots (12_clinical_validation.R) ---

  clinvar_roc = list(
    title = "ROC Curve: AlphaGenome vs ClinVar",
    desc = paste(
      "Receiver Operating Characteristic (ROC) curve evaluating how well",
      "the active AlphaGenome score predicts ClinVar pathogenicity.",
      "The Area Under the Curve (AUC) quantifies overall discriminatory",
      "performance, with 95% confidence intervals from DeLong's method."
    ),
    interpretation = paste(
      "AUC = 1.0 indicates perfect discrimination between pathogenic and",
      "non-pathogenic variants. AUC = 0.5 equals random chance. An AUC",
      "> 0.7 is generally considered acceptable, > 0.8 good, and > 0.9",
      "excellent. The curve above the diagonal shows that the score has",
      "predictive power. The steeper the initial rise, the better the",
      "model identifies pathogenic variants at low false-positive rates."
    )
  ),

  clinvar_dist = list(
    title = "Score Distribution by Clinical Significance",
    desc = paste(
      "Violin + boxplot overlay comparing variant effect score distributions",
      "across ClinVar clinical significance categories (Pathogenic, VUS,",
      "Benign). A Wilcoxon rank-sum p-value tests whether pathogenic",
      "variants have significantly higher scores than benign ones."
    ),
    interpretation = paste(
      "If AlphaGenome scores are clinically meaningful, pathogenic variants",
      "should cluster at higher scores than benign variants. VUS (Variants",
      "of Uncertain Significance) are expected to fall between the two,",
      "with some overlapping the pathogenic distribution -- these are",
      "potential reclassification candidates. A significant Wilcoxon p-value",
      "confirms that the score separation is statistically robust."
    )
  ),

  clinvar_mismatch = list(
    title = "Discovery Plot: AlphaGenome vs ClinVar Mismatch",
    desc = paste(
      "Scatter plot of raw score vs quantile score highlighting 'high",
      "interest' variants -- those with high AlphaGenome scores that are",
      "NOT classified as pathogenic in ClinVar. These represent potential",
      "novel discoveries where the deep learning model sees risk that",
      "clinical databases have not yet captured."
    ),
    interpretation = paste(
      "Red points in the upper-right quadrant are the most interesting:",
      "both quantile and raw scores are high, yet ClinVar does not classify",
      "them as pathogenic. These variants warrant experimental validation.",
      "Gene labels on the top discovery variants indicate which genes are",
      "most affected. If discovery variants cluster in known disease genes,",
      "this strengthens the case for clinical follow-up."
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
