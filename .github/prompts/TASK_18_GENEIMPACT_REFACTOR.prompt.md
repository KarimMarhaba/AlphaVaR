# TASK: Final Scientific Research API Implementation (AlphaVaR)

## STRATEGIC CONTEXT
We are finalizing the AlphaVaR core for publication. This task creates a high-level Research API that integrates statistical evidence with genomic context, ensuring the "Robustness" requested by the supervisor.

## ARCHITECTURAL CONSTRAINTS
- Follow `PROCEDURE.instructions.md`.
- STRICT Namespace Discipline: Use `package::function` everywhere.
- NO logic in `app.R`.

## CORE TASKS

### 1. Terminology Refactoring
- Rename all "burden" references to "Gene Impact" / "V2G Impact" in `R/04_gene_analysis.R`, documentation, and `app.R` labels.

### 2. Research Logic: `av_gene_impact_summary()` (R/04_gene_analysis.R)
- Create `av_gene_impact_summary(obj)`.
- **Logic**: Join results from `av_aggregate_genes()` and `av_calc_enrichment(group_by = "gene")`.
- **Data Contract**: Return a tibble with: `gene`, `max_quantile`, `mean_raw`, `p_adj`, `is_significant`.
- **Hybrid Scoring Fallback**: If `raw_score` is missing in the data, set `mean_raw = NA_real_` (do not fail).

### 3. Viz Layer: `av_plot_gene_vs_background()` (R/06_viz_distribution.R)
- Create a density overlay plot.
- **Background**: All variants in the 1Mb locus (muted gray).
- **Foreground**: Variants of the selected gene (highlighted color).
- **Annotation**: Display the p-adj value from Task 2 in the plot area.

### 4. Locus View Refinement (R/07_viz_genome.R)
- Clean `av_plot_locus()` subtitle: Use "Locus: [Gene Name]" instead of raw coordinates when filtered.

### 5. Shiny Layout Update (app.R)
- Transform "Genomic View" tab into a 3-panel dashboard:
    - **Panel A (Top/Left)**: Gene Leaderboard (Horizontal bar chart or DT) via `av_gene_impact_summary()`.
    - **Panel B (Right)**: `av_plot_locus()`.
    - **Panel C (Bottom)**: `av_plot_gene_vs_background()`.

## VERIFICATION
- `devtools::check()` must pass.
- Export all new functions.
- Run `POST_TASK` according to `PROCEDURE.instructions.md`.