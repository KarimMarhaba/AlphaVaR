---
mode: agent
---
<!-- STATUS: APPROVED -->
<!-- PHASE: IMPLEMENTATION -->

# TASK: Shiny App Loading Overlay & Deferred Enrichment Cache

## Objective
Add a professional full-screen loading overlay to the AlphaVaR Shiny app that provides visual feedback during initialization, and defer the alternate-score enrichment cache computation to first use (lazy evaluation) to reduce startup time by ~50%.

## Context & Motivation
The AlphaVaR Shiny Explorer currently has no visual loading state. When the app launches via `av_explore()` or `av_run_shiny()`, the full UI appears immediately with empty outputs while background initialization runs. This creates a poor user experience — the app appears frozen/broken for 2-10 seconds depending on data size. The `.populate_enrichment_cache()` function eagerly computes enrichment for both score types (quantile + raw) on init, doubling the startup cost unnecessarily since users start on quantile by default.

**Triggers**: Tasklist item TASK_30_SHINY_INIT. User feedback confirmed: Dashboard should render immediately with quantile enrichment; raw-score enrichment should be computed lazily on first score-switch.

## Already Completed (DO NOT re-implement)
- [x] `bslib::useBusyIndicators()` for ongoing plot recalculation spinners (TASK_shiny_fixes)
- [x] `shinyjs` integration for dynamic CSS toggling (TASK_shiny_fixes)
- [x] Enrichment cache infrastructure (`enrichment_cache` reactiveValues, `.populate_enrichment_cache()` helper)
- [x] Score-switch observer with fallback path for cache misses
- [x] Lazy tab rendering via `req(input$main_tabs == "value")` guards

## Requirements
1. **Loading Overlay**: A full-screen `div#loading-overlay` with CSS `position: fixed; z-index: 9999` covering the entire viewport. Contains a CSS-only rotating ring spinner (Bootstrap 5 / Material Design style) and dynamic status text. Matches the `bslib flatly` theme colors (`#2C3E50` primary, `#18BC9C` secondary).
2. **Dynamic Status Text**: `textOutput("loading_status")` inside the overlay updates during initialization to show what's happening (e.g., "Initializing AlphaVaR...", "Preparing dashboard..."). For CSV upload path: "Reading variant data...", "Computing statistics...", "Preparing dashboard...".
3. **Overlay Dismissal**: `shinyjs::hide("loading-overlay", anim = TRUE, animType = "fade")` called once `current_obj()` is populated and Dashboard data is ready.
4. **CSV Upload Coverage**: Same overlay shown during `observeEvent(input$csv_file)` processing (via `shinyjs::show("loading-overlay")`).
5. **Deferred Enrichment Cache**: Replace `.populate_enrichment_cache()` with a version that only caches the active score type on init. The alternate score type is computed lazily on first score-switch (the existing fallback path in the score-switch observer handles this). Remove the eager dual-computation from the init `observe()`, the file upload handler, the annotation handler, and the filter application helper.
6. **No new package dependencies** — uses existing `shinyjs` (already in Imports).

## Constraints
- **No calculation logic in app.R** — only `av_*` function calls for any computation
- **Namespace safety** — no new `@importFrom` needed; `shinyjs::hide/show` already imported
- **Hybrid scoring** — must work for both quantile and raw score modes
- **Backwards compatibility** — if `shinyjs` is somehow unavailable, app should still function (overlay just won't show)
- **bslib::useBusyIndicators()** remains the mechanism for ongoing recalculation feedback on individual outputs — the overlay is ONLY for first-load
- **Strict Namespace Discipline (Immutable):** You must explicitly declare the namespace for ALL external package functions. DO NOT use bare function calls, especially for UI elements. You must write `shinyjs::show()` and `shinyjs::hide()` instead of `show()` / `hide()`. The same applies to `bslib` or `shiny` native functions. This is a hard architectural law to prevent namespace collisions (e.g., with `AnnotationDbi`).

## Affected Files (estimated)

| File | Changes |
|---|---|
| `inst/shiny/AlphaVaR/app.R` | (1) Add `div#loading-overlay` with inline CSS + spinner to UI body (before `page_sidebar`). (2) Add `output$loading_status` renderText. (3) Modify init `observe()` to update status + hide overlay. (4) Modify `observeEvent(input$csv_file)` to show/hide overlay. (5) Replace `.populate_enrichment_cache()` calls with active-only caching. |

## Implementation Plan

### Sprint 1: Loading Overlay + Deferred Cache

**Item 1: UI Overlay**
- **Problem**: No visual feedback during app initialization
- **Solution**: Add a `tags$div(id = "loading-overlay", ...)` with inline CSS (position fixed, z-index 9999, white background, centered content) containing a CSS rotating ring spinner and `textOutput("loading_status")`. Place it as the first element inside the UI, before `page_sidebar()`.
- **Files**: `inst/shiny/AlphaVaR/app.R` (UI section)
- **Details**: The spinner is pure CSS (`@keyframes spin`, `border-radius: 50%`, `border-top` colored). The overlay covers the entire viewport. Text below spinner shows status.
- **Test**: Visual — launch app, verify overlay appears and fades out.

**Item 2: Server Init with Status Messages**
- **Problem**: Init `observe()` runs silently
- **Solution**: In the init `observe()` (which reads `getShinyOption("alphavar_preload")`):
  1. Set `output$loading_status <- renderText("Initializing AlphaVaR...")`
  2. Do the preload check and set `original_obj()` / `current_obj()`
  3. Cache only the active-score enriched object: `enrichment_cache[["quantile"]] <- preload` (no `.populate_enrichment_cache()`)
  4. Call `shinyjs::hide("loading-overlay", anim = TRUE, animType = "fade")`
- **Files**: `inst/shiny/AlphaVaR/app.R` (server section)
- **Test**: Launch with preloaded object, verify overlay shows briefly then fades.

**Item 3: CSV Upload Overlay**
- **Problem**: CSV upload has no visual feedback beyond shiny notification
- **Solution**: In `observeEvent(input$csv_file)`:
  1. Call `shinyjs::show("loading-overlay")`
  2. Update `output$loading_status` through the import process
  3. Only cache active score type
  4. Call `shinyjs::hide("loading-overlay", anim = TRUE, animType = "fade")`
- **Files**: `inst/shiny/AlphaVaR/app.R`
- **Test**: Upload CSV via UI, verify overlay shows during processing.

**Item 4: Deferred Enrichment Cache**
- **Problem**: `.populate_enrichment_cache()` eagerly computes enrichment for both score types, blocking for 2-5s
- **Solution**: Replace all `.populate_enrichment_cache(obj)` calls with direct active-score caching:
  ```r
  current_type <- if ((obj$meta$active_score %||% "score") == "raw_score") "raw" else "quantile"
  enrichment_cache[[current_type]] <- obj
  ```
  The alternate score type slot remains NULL. When the user switches scores, the existing score-switch observer detects the cache miss and computes synchronously (with `bslib` busy indicator showing automatically on affected outputs).
- **Affected call sites**: init `observe()`, `observeEvent(input$csv_file)`, `observeEvent(input$run_annotation)`, `.apply_filters_to_base()`
- **Files**: `inst/shiny/AlphaVaR/app.R`
- **Test**: Switch scores after app launch, verify it computes and caches correctly.

## Test Expectations
- No formal testthat tests (this is UI-only changes with no exported functions)
- Manual verification:
  1. `devtools::load_all()` → `av_explore("support/variant_scores_rs7764016(1).csv")` → overlay shows → Dashboard renders → overlay fades
  2. Score switch works (lazy computation fires on first switch)
  3. `devtools::check()` → 0E/0W/0N

## Execution Protocol
For each item:
1. Implement
2. `devtools::load_all()` + verify visually
3. `devtools::test()` — 100% pass
4. `devtools::check()` — 0E/0W/0N
5. Gate: `cat .github/prompts/TASK_30_SHINY_INIT.prompt.md`

After ALL items → Phase 3 (Completion Protocol from PROCEDURE.instructions.md)

## 🔴 THE CARDINAL RULE
> Every response MUST end with a `cat` gate command.
> Accept = continue. Skip = next phase.
