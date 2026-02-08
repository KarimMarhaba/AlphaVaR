# TASK_10_APP_POLISH: Finalizing the AlphaVaR Shiny App

## 1. Context & Goal
The current Shiny app (`inst/shiny/AlphaVaR/app.R`) provides a solid foundation but lacks the advanced scientific features developed in recent tasks. We need to integrate the **Global Score Switcher** (Task 09), the **Mechanism Analysis** (Task 06), and the **Saturation QC Plot** (Task 09) to make the app feature-complete for the "Oxford-Level" demo.

**Target Phase:** Phase 4: Deployment (Final Polish).

## 2. Technical Requirements (The "What")

### A. The Global Score Switcher (Sidebar)
* **Location:** Top of the Sidebar (above the Filter Builder).
* **UI:** A `selectInput("metric_type", ...)` allowing selection between "Quantile Score (Rarity)" and "Raw Score (Magnitude)".
* **Server Logic:**
    * Use an `observeEvent(input$metric_type)` to trigger `av_set_active_score(current_obj(), type)`.
    * **CRITICAL:** Updating the score type clears internal stats (`$stats`). The app must handle this gracefully (e.g., by resetting downstream plots or showing a notification "Stats cleared - Recalculation required").

### B. The Dashboard Saturation Plot (QC)
* **Location:** In the "Dashboard" tab.
* **UI:** Add a new `bslib::card()` titled "Score Saturation Check".
* **Layout:** Integrate this card into the existing `layout_columns()` or `accordion()`. Do not break the existing grid. It fits best alongside the `av_plot_ecdf` card.
* **Content:** Render the `av_plot_score_hybrid()` (Raw vs. Quantile) developed in Task 09.
* **Purpose:** Allows users to immediately see if their data suffers from quantile saturation (capping at 0.99999).

### C. The Mechanism Tab (New Module)
* **Location:** Add a new `nav_panel("Mechanism", ...)` to the main `navset_card_underline` (or equivalent main navigation container).
* **Content:**
    1.  **Pathway Analysis:** A `plotOutput` for `av_plot_mechanism(type="pathway")`.
    2.  **Motif Analysis:** A `plotOutput` for `av_plot_mechanism(type="motif")`.
* **Logic:**
    * **Lazy Execution:** Since these calculations are heavy, do **NOT** run them automatically.
    * **UI State:** Show an `actionButton("run_mechanism", "Run Mechanism Analysis")` initially.
    * **Server:** Only when clicked, call `av_calc_pathway_enrichment()` and `av_analyze_motifs()`, then update the `current_obj`.
    * **Dependency Guard:** Wrap execution in `tryCatch` or check `requireNamespace("clusterProfiler")`. If missing, render a nice text message instead of crashing.

## 3. Implementation Rules (The "How")
* **Strict Separation:** The `server` function must **ONLY** call `av_*` functions. No `dplyr` pipes, no `ggplot` code inside `app.R`.
* **Reactivity:** Ensure that `current_obj` (the reactiveVal) is updated correctly when the Score Switcher or Mechanism Button is used.
* **UX:** Use `shiny::withProgress` when running the Mechanism analysis.

## 4. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md`.
* [ ] **The "Switch Truth":** Changing the specific dropdown in the sidebar updates the Volcano Plot (e.g., axis labels change to "Raw Score").
* [ ] **The "Mechanism Truth":** A new Tab "Mechanism" exists. Clicking "Run" generates a Dotplot (if `clusterProfiler` is installed).
* [ ] **The "QC Truth":** The Dashboard shows the Saturation Plot alongside other QC metrics.
* [ ] **The "Integrity Truth":** The app launches without errors.

**Next Action:** Modify `inst/shiny/AlphaVaR/app.R` to implement these three features.