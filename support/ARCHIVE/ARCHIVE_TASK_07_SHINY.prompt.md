---
mode: agent
---
# TASK_07_SHINY: Enterprise-Grade Interactive Dashboard

## 1. Context & Goal
To democratize `AlphaVaR` for clinicians and non-coders, we need a "No-Code" interface. This Shiny app must feel like a modern SaaS product (Oxford/INSEAD standard), not a clunky academic prototype. It serves as the visual front-end for the entire pipeline.

**Target Phase:** Phase 4: Deployment & Interoperability.

## 2. Technical Requirements (The "How")

### A. App Architecture (`inst/shiny/AlphaVaR/`)
* **Framework:** Use `bslib` for a clean, modern UI (`theme = bs_theme(version = 5)`).
* **Structure:** Single-file `app.R` or `ui.R`/`server.R` inside `inst/shiny/AlphaVaR/`.
* **Strict Separation:** The app must **NEVER** contain calculation logic. It only captures inputs and calls `av_*` functions.
    * *Bad:* `filtered <- data %>% filter(score > input$th)`
    * *Good:* `filtered <- av_subset(obj(), score > input$th)`

### B. The Reactive Logic Chain
Implement a unidirectional data flow to ensure consistency:
1.  **Ingest:** `reactiveVal` holding the base `AlphaVarSet`.
2.  **Filter (The Engine):**
    * Create a **Dynamic Filter Builder** in the sidebar.
    * User selects Column -> Condition -> Value.
    * Button "Apply Filters" triggers `av_subset()` and updates the *Current Object* reactive.
    * **Breadcrumbs:** Display `av_print_breadcrumbs(current_obj())` in the UI to track history.
3.  **Compute:** An `observeEvent` triggers `av_calc_enrichment()` whenever the *Current Object* changes.
4.  **Visualize:** Outputs (Plots/Tables) simply render the *Current Object*.

### C. UI Modules (Tabs)
Implement these specific views based on the existing Core functions:
1.  **Dashboard (Home):**
    * Value Boxes: `av_qc_summary()` metrics (Total Variants, Genes, Modalities).
    * Global Plots: `av_plot_ecdf()` and `av_plot_directionality()`.
2.  **Deep Dive (Distributions):**
    * `av_plot_ridges()` (faceted by modality).
    * `av_plot_volcano()` (interactive via `plotly::ggplotly` if possible, else static).
3.  **Genomic View:**
    * Select Gene (dropdown sorted by burden).
    * Render `av_plot_locus()`.
4.  **Data Explorer:**
    * `DT::datatable` of `obj$data`.
5.  **Report Generator:**
    * Configuration options (Checkboxes for sections, Slider for Top N Genes).
    * **Download Button:** Calls `av_create_report()` with the *Current Filtered Object*.

## 3. Implementation Steps
1.  **Infrastructure:** Create `R/11_shiny.R` function `av_run_shiny()` that locates the app in `inst/` and launches it.
2.  **Prototype UI:** Build the `bslib` sidebar layout with a file input (CSV) and the Filter Builder.
3.  **Server Logic:** Implement the "Ingest -> Filter -> Compute" reactive chain.
    * *Tip:* Use `shiny::validate(need(obj(), "Please upload data"))` to handle empty states gracefully.
4.  **Integration:** Wire up the `av_plot_*` functions to `renderPlot`. Use `height = 600` for readability.
5.  **Reporting:** Implement the `downloadHandler` to render the RMarkdown file on the server side using the *current* reactive object state.

## 4. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md`.
* [ ] **The "Internal Truth":** The app code contains **zero** `dplyr` pipes or statistical math; strictly function calls.
* [ ] **The "Visual Truth":** Launch the app.
    * Upload a dummy CSV.
    * Apply a filter (e.g., Score > 0.8).
    * Check if the "Breadcrumbs" UI updates.
    * Check if the Volcano Plot updates to reflect the subset.
* [ ] **The "Integrity Truth":** `av_run_shiny()` works from a clean R session. `devtools::check()` passes.

**Strategic Hint:** For the "Filter Builder", use `varSelectInput` (to pick columns from the uploaded object) and `uiOutput` (to render values based on the chosen column). This makes the UI completely agnostic to the input data schema (supporting TASK_01 flexibility).

**Next Action:** Initialize the Shiny directory and build the reactive core.