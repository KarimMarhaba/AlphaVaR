---
mode: agent
---
### TASK: Implement Genomic Landscape Visualization in Shiny App

**Context:** We need to visualize the results of the annotation step (Phase 05) in the AlphaVaR Shiny App. The goal is to provide a descriptive overview of the genomic context of all variants in the `AlphaVarSet`.

**Requirements:**
1. **New Plotting Function:** Create `R/09_plots_annotation.R`. Implement a function `av_plot_annotation(obj, type = c("region", "tss", "custom"))`.
   - `type = "region"`: A ggplot2 bar or pie chart showing the distribution of `region_type`. Use a clean, publication-ready color palette.
   - `type = "tss"`: A density plot of `dist_to_tss`. Use a log10 scale for the x-axis if appropriate, and handle the "strand-aware" distances correctly.
   - `type = "custom"`: A bar chart showing the count of variants that overlap with custom regions (from `av_annotate_regions`).

2. **Shiny Integration (app.R):**
   - Add a new `nav_panel` titled "Biological Landscape" (Position it after "Quality Control").
   - Create a layout with a sidebar for settings (e.g., selecting which annotation to plot) and a main area for the plots.
   - Use `card()` elements from `bslib` to wrap the plots.
   - Ensure the UI remains responsive and handles cases where no custom annotations are present.

3. **Strict Rules:**
   - NO calculation logic in `app.R`. All data preparation for the plots must happen inside `av_plot_annotation` or helper functions in `R/`.
   - Use `dplyr::select` to avoid conflicts.
   - Follow the Oxford/Nature styling (clean themes, high resolution, professional fonts).

**Goal:** The user should be able to answer "Where are my variants located?" and "How many overlap with my custom BED-defined regions?" within the app.

Please start by drafting the `av_plot_annotation` function and then update `app.R`.