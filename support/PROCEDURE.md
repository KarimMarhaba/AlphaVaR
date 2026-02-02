# PROCEDURE: Development & Coding Standards

## System Integration
* **Strategic Alignment:** All code must serve the goals in `BIO_CONTEXT.md` (Elite University Standards) and the milestones in `PROJECT_CONTEXT_AG.md`.
* **Accountability:** Every completed task (one task meaning one TASK_**.md document) must be validated via `POST_TASK.md` before updating the `ARCHITECTURE.md`.
* **Knowledge Base:** Significant scientific changes must be recorded in `DECISION_LOG.md`.

## 1. Coding Style: "Bioinformatic Professional"
* **Paradigm:** Functional programming, Tidyverse-style (Pipes `%>%`, `dplyr`, `ggplot2`).
* **Naming:** Snake_case for functions (`av_plot_ridges`), clean and descriptive.
* **Redundancy:** Check `R/utils.R` and `R/globals.R` before implementing new helpers.

## 2. Test-Driven Development (TDD)
* No feature is complete without a `tests/testthat/` file.
* Run `devtools::test()` before every commit.

## 3. Small Feedback Loops
* Do not implement entire modules at once. 
* Implementation -> Test -> Doc -> Validation.

## 4. Anti-Patterns (The "Error Database")
* **Stale Stats:** Never plot `$stats` if `$data` has been filtered without re-running `av_calc_enrichment()`.
* **NSE Errors:** Always use `.data[[var]]` or `any_of()` when working with dynamic column names in `dplyr`.

## 5. Scientific Standards
* Use Benjamini-Hochberg (BH) for multiple testing correction by default.
* Always provide absolute AND raw (directional) score visualization options.

## 6. UI & Reporting Integrity
* **No Logic in UI:** The Shiny app (`inst/shiny/`) must NOT contain calculation logic. It only gathers user input and calls `av_*` functions.
* **Parameterization:** The Rmd template must be fully parameterized. Use `params$obj` and `params$config` to control the output.
* **Visual Consistency:** Plots generated in Shiny must be identical to those in the PDF/HTML reports by using the same underlying `av_plot_*` functions.