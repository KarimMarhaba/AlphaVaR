# TASK: Scientific Research API Extension (Nature Methods Standard)

## STRATEGIC CONTEXT
We are refining the AlphaVaR core to provide "publication-ready" evidence for gene-specific impacts. Following architectural review, we will implement dedicated "Service Functions" instead of modifying low-level aggregation logic.

## ARCHITECTURAL CONSTRAINTS
- Follow `PROCEDURE.instructions.md`.
- STRICT Namespace Discipline: Use `package::function` for all calls.
- NO logic in `app.R`.

## CORE TASKS

### 1. Renaming & Terminology (Global)
- Replace all instances of "burden" with "Gene Impact" or "V2G Impact" in labels, documentation, and `R/04_gene_analysis.R`.

### 2. New Logic Layer: Research Summary (R/04_gene_analysis.R)
- **Implement `av_gene_impact_summary(obj, ...)`**: 
    - This function must serve as the primary "Leaderboard" engine.
    - It combines `av_aggregate_genes()` with `av_calc_enrichment(group_by = "gene")`.
    - It returns a joined tibble with: `gene`, `max_quantile`, `mean_raw`, `p_adj`, and a boolean `is_significant`.
    - It must NOT modify the original `obj` to avoid unexpected side effects.

### 3. New Viz Layer: Enrichment Density (R/06_viz_distribution.R)
- **Implement `av_plot_gene_enrichment(obj, gene_name)`**:
    - Create a Density Overlay Plot.
    - Layer 1: The distribution of all variants in the 1Mb locus (Background, gray/muted).
    - Layer 2: The distribution of variants belonging to `gene_name` (Highlighted color).
    - Statistical Annotation: Automatically add the P-value (from `av_gene_impact_summary`) to the plot.

### 4. Locus-Plot Refinement (R/07_viz_genome.R)
- Update `av_plot_locus()` subtitle: If filtered for a gene, display "Locus: [Gene Name]" instead of raw coordinates.

### 5. Shiny Dashboard Integration (app.R)
- Re-layout "Genomic View" Tab:
    - **Panel A (Sidebar/Top)**: Gene Leaderboard (Horizontal Barplot or DT) using `av_gene_impact_summary()`.
    - **Panel B (Center)**: The refined `av_plot_locus()`.
    - **Panel C (Bottom/Side)**: The new `av_plot_gene_enrichment()` for the selected gene.

## VERIFICATION
- Run `POST_TASK` according to `PROCEDURE.instructions.md`.
- Ensure all new functions are exported and documented.