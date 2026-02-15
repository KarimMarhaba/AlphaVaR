---
mode: agent
---
### TASK: Refactor `av_plot_volcano` & Implement `av_plot_enrichment_bar` (Nature Methods Standard)

**Context:**
Our current Enrichment-Visualizations need to meet the 'Oxford/Nature Standard'. Supervisor feedback indicated issues with clarity, axis labeling, and color logic. We need to introduce a Bar-Plot as the primary summary tool while fixing the Volcano Plot for outlier detection.

**Step 0: Audit (Avoid Redundancy)**
- Scan `R/` for any existing bar-chart functions (e.g., `av_plot_stats`, `av_plot_distribution`). 
- If a bar plot for enrichment significance already exists, refactor it instead of creating a new one. Ensure it doesn't duplicate the informational value of existing plots.

**Step 1: Refactor `av_plot_volcano()`**
- **Title Logic:** Must explicitly state: "Enrichment Volcano (Quantile Score ≥ {threshold})". Use dynamic glue-strings for the threshold value.
- **Color & Significance Logic:** - Color = Direction: Use `log2OR > 0` (Enriched) vs `log2OR < 0` (Depleted).
    - Significance Gating: Points with `padj > fdr_threshold` must be Gray (NS). 
    - REMOVE any hardcoded `|log2OR| > 1` filters for color; use only the P-value for significance gating.
- **Labeling:** Implement `ggrepel` with a `top_n` filter (default 15). Use `max.overlaps = Inf` but only for the top candidates.
- **Axes:** Y-Axis must be `-log10(adj. P-value)`.

**Step 2: Implement `av_plot_enrichment_bar()`**
- **Format:** Horizontal bar chart (Tissues/Modalities on Y-axis, -log10(padj) on X-axis).
- **Sorting:** Strictly sorted by significance (-log10 padj).
- **Visual Cues:** Add a vertical dashed line at `-log10(0.05)`.
- **Color:** Use the same Enriched/Depleted color scheme as the Volcano Plot.
- **Interactive:** Ensure a `text` aesthetic is present for Plotly tooltips (incl. Modality, OR, padj).

**Step 3: Architectural Integration & Registry**
- **Registry:** Add `enrichment_bar` to the `av_plot_info` registry (or the respective registry file) so the Shiny UI can auto-detect it.
- **Shiny:** Add a new card/tab in the Deep-Dive section for the Bar-Plot.
- **Report:** Update `report_master.Rmd` to use the Bar-Plot as the default enrichment visualization instead of the Volcano.
- **Consistency Check:** Ensure all plots use the global theme and color palettes defined in recent commits/`ARCHITECTURE.md`.

**Constraints:**
- Use `get_sc(obj)` for score access.
- Namespace discipline: Always `package::function`.
- No logic in `app.R` or Rmd.

**Reference:** Adhere to `PROCEDURE.instructions.md`. Run `POST_TASK` including `devtools::check()` and the creation of a verification-Rmd.