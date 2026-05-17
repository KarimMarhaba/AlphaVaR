# ==============================================================================
# AlphaVaR: Workflow Demonstration
# Purpose: Analysis, Annotation, and Reporting of AlphaGenome Variant Scores
# ==============================================================================

library(AlphaVaR)
library(dplyr) 

# --- SETUP --------------------------------------------------------------------
# Define input path (Adjust this path to your local data)
input_file <- "home/karim/Downloads/variant_scores.csv"

if(!file.exists(input_file)) stop("Input file not found. Please check the path.")

# ==============================================================================
# PHASE 1: DATA INGESTION & QUALITY CONTROL
# Goal: Ensure data integrity before statistical processing.
# ==============================================================================

# 1. Import raw data (Colnames are mapped automatically via defaults or col_map)
av_set <- av_import_csv(input_file)

# 2. QC Summary: Check for missing values and dataset dimensions
print(av_qc_summary(av_set))

# 3. Inspect raw score distribution to identify potential artifacts/skew
av_plot_qc_dist(av_set, type = "histogram")


# ==============================================================================
# PHASE 2: STATISTICAL CORE & VISUALIZATION
# Goal: Compute enrichment (Burden) and distribution shifts (Wilcoxon).
# ==============================================================================

# 1. Calculate statistics
#    - Fisher's Exact Test: Enrichment of high-impact variants (Burden)
#    - Wilcoxon Rank Sum Test: Global distribution shift vs. background
av_set <- av_calc_enrichment(av_set, group_by = "output_type")

# 2. Volcano Plot: Visualizing Significance vs. Effect Size (Log2OR)
av_plot_volcano(av_set, label_top_n = 5)

# 3. Ridge Plot: Comparative view of score distributions across tissues
#    Note: Automatically sorts by Wilcoxon median shift if stats are present
av_plot_ridges(av_set)


# ==============================================================================
# PHASE 3: BIOLOGICAL ANNOTATION & GENE PRIORITIZATION
# Goal: Map genomic coordinates to biological features (Genes/TSS).
# ==============================================================================

# 1. Annotate variants with nearest gene and distance to TSS
av_set <- av_annotate_genes(av_set)

# 2. Gene Aggregation: Identify genes with highest cumulative burden
#    Method 'sum' is used to capture total mutational load per gene
gene_ranks <- av_aggregate_genes(av_set, method = "sum")
print(head(gene_ranks))

# 3. Locus Visualization (Drill-down)
#    Visualizes variant scores spatially for the top-ranked gene
top_gene <- gene_ranks$gene_name[1]
av_plot_locus(av_set, gene_name = top_gene, flank_bp = 500)


# ==============================================================================
# PHASE 4: REPORTING & ACCESSIBILITY
# Goal: Generate reproducible outputs for clinical review.
# ==============================================================================

# 1. Generate Static PDF Report (Reproducible audit trail)
#    Uses headless Chrome to render the full HTML report to PDF
av_export_pdf(av_set, output_file = "Analysis_Report.pdf", open = TRUE)

# 2. Export Browser Track (e.g., for UCSC/IGV)
#    Converts scores to BedGraph format for external visualization
av_export_browser_track(av_set, output_file = "scores.bedgraph")


# ==============================================================================
# APPENDIX: PIPELINE AUTOMATION & INTERACTIVE MODE
# ==============================================================================

# A. One-line Pipeline execution (Lazy Evaluation)
#    'av_create_report' will automatically compute stats if missing.
#
  av_import_csv(input_file) %>%
   av_annotate_genes() %>%
   av_create_report(output_file = "Auto_Report.html")

# B. Launch Interactive Dashboard (Shiny)
#    For data exploration without coding
# av_run_shiny()
