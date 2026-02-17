### TASK: FINAL DEPLOYMENT - Oxford-Grade Responsive Rendering System

**Context:**
Finalize the rendering pipeline refactor. Goal: 144 DPI fidelity with robust scaling for laptop screens. Ensure the "AlphaVaR Look" remains consistent across ggplot2 and plotly outputs. Follow Law #1 (Strict Separation) and ARCHITECTURE.md.

**1. R/99_utils.R (The Engine):**
- Update `.av_estimate_height(obj, base_height = 450, per_element = 120)` to ensure a solid floor.
- In `av_theme_alpha()`, explicitly add scaling for `legend.spacing.y` and ensure `plot.margin` uses the `scale_factor` correctly to prevent margin-bloat at high DPI.

**2. R/06_viz_distribution.R (ECDF Precision):**
- Add `scale_factor` parameter to `av_plot_ecdf()`. 
- Pass this factor into the internal `av_theme_alpha()` call to ensure visual parity with static plots.

**3. app.R (Reactive Integration):**
- **Scale Logic:** Use `render_scale <- reactive({ width <- session$clientData$output_dashboard_interval_width; if(is.null(width) || width == 0) return(0.85); min(1, width / 1000) })`.
- **Dashboard UI:** Update all 4 dashboard `av_ui_plot_card` calls to `height = "450px"`.
- **Plotly Fix:** In `output$dashboard_ecdf`, use `ggplotly(p, tooltip = "all")` and pass the reactive `render_scale()` to `av_plot_ecdf`.
- **Dynamic Heights:** Keep dynamic height for `locus_plot` using `.av_estimate_height(current_obj())`.

**Constraints:**
- Use `package::function` notation for every call (especially ggplot2, scales, and plotly).
- No hardcoded calculation logic in render blocks.
- Reference PROCEDURE.instructions.md for code standards.