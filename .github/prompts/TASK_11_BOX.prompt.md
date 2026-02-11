---
mode: agent
---
# TASK_11_BOX: Refactor `av_plot_ranking` for Dynamic Grouping & Orientation

## Context
The user wants to upgrade `av_plot_ranking` (in `R/06_viz_distribution.R`) to serve as a flexible "Boxplot Engine" for the Shiny App (Deep Dive Tab).
It must support dynamic grouping, filtering, and **customizable orientation** (horizontal/vertical).

## Instructions

### 1. Refactor Backend: `R/06_viz_distribution.R`
Modify `av_plot_ranking` to match this logic:

* **Signature:**
  `av_plot_ranking(obj, group_col, score_col = "active_score", filter_vals = NULL, orientation = "vertical", add_jitter = TRUE)`

* **Implementation Logic:**
    1.  **Data Prep:**
        * Filter `obj$data` to keep rows where `.data[[group_col]] %in% filter_vals` (if provided).
        * Ensure `group_col` is treated as a factor (for correct plotting).
    2.  **Plotting (ggplot2):**
        * Base: `ggplot(data, aes(x = .data[[group_col]], y = .data[[score_col]], fill = .data[[group_col]]))`.
        * Geoms: `geom_boxplot(outlier.shape = NA)` + `geom_jitter(...)` (if `add_jitter` is TRUE).
        * **Orientation:**
            * If `orientation == "horizontal"`, add `coord_flip()`.
            * (Alternatively, swap x/y aesthetics, but `coord_flip` is often safer for existing code).
    3.  **Styling:**
        * Use `theme_minimal()`.
        * If `orientation == "vertical"`, rotate x-axis labels if needed (`axis.text.x = element_text(angle = 45, ...)`).
        * Remove legend if it's redundant.

### 2. Update Frontend: `app.R` (Deep Dive Tab)
Add a "Group Comparison" card that uses this enhanced function:

* **UI Controls:**
    * `selectInput("bp_group", "Group By:", choices = c("gtex_tissue", "modality", "genomic_region", "gene_name"))`
    * `selectizeInput("bp_filter", "Filter Groups:", choices = NULL, multiple = TRUE)`
    * `radioButtons("bp_orient", "Orientation:", choices = c("Vertical" = "vertical", "Horizontal" = "horizontal"), inline = TRUE)`
    * `checkboxInput("bp_jitter", "Show Points", value = TRUE)`
* **Server Logic:**
    * **Observer:** Update `bp_filter` choices based on `bp_group` selection.
    * **Render:** Call `av_plot_ranking()` passing `input$bp_orient` and other inputs.

## Goal
A single, robust function that powers both the static reports (horizontal) and the interactive app (user choice).