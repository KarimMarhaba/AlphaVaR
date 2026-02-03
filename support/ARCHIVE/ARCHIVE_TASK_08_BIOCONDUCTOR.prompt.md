---
mode: agent
---
# TASK_08_BIOCONDUCTOR: Documentation, Vignettes & Standardization

## 1. Context & Goal
To achieve "Elite-Level" status and potential publication in *Bioinformatics* or *Nature Methods*, `AlphaVaR` must comply with strictly rigorous software standards. We need to transition from "Functional Code" to a "Professional Software Product". This involves creating a narrative Vignette and cleaning up all code artifacts to meet Bioconductor guidelines.

**Target Phase:** Phase 4/5: Bioconductor Readiness.

## 2. Technical Requirements (The "How")

### A. The Vignette (`vignettes/AlphaVaR.Rmd`)
* **Objective:** Create a compelling "Long-Form" tutorial that tells the scientific story of the package.
* **Style:** Use `BiocStyle::html_document` (if available) or standard `rmarkdown::html_vignette`.
* **Content Structure:**
    1.  **Introduction:** What is AlphaGenome and why do we need `AlphaVaR`?
    2.  **Quick Start:** The 3-line workflow (`import` -> `explore`).
    3.  **Detailed Workflow:**
        * Loading data (use `system.file("extdata", ..., package="AlphaVaR")`).
        * QC & Filtering (`av_subset`).
        * Statistical Enrichment (`av_calc_enrichment`).
        * Visualization (show `av_plot_locus`, `av_plot_volcano`, `av_plot_comparison`).
    4.  **Advanced Analysis:** Briefly demonstrate the Mechanism/Motif analysis (guarded by `if(requireNamespace(...))`).
    5.  **Session Info:** Essential for reproducibility.
* **Constraint:** All code chunks must be runnable. Use a small subset of data included in `inst/extdata/`. For the Shiny app, use `eval=FALSE` to show the code without blocking the build.

### B. Documentation Polish (`man/` & `R/`)
* **Objective:** Every exported function must have complete `roxygen2` documentation.
* **Checklist:**
    1.  **@return:** Every function must describe exactly what it returns (e.g., "An object of class `AlphaVarSet` with updated `$stats` slot").
    2.  **@examples:** Every function needs an executable example.
        * *Strategy:* Load a toy dataset in the first line of the example.
        * *Heavy functions:* Use `\dontrun{}` for `av_annotate_clinvar` or `av_run_shiny`.
    3.  **@export:** Ensure internal helpers are NOT exported (no `@export` tag), but all S3 methods (like `print.AlphaVarSet`) are.

### C. Syntax Standardization (The "Bioc Check")
* **Objective:** Eliminate coding practices forbidden by Bioconductor.
* **Rules:**
    1.  **No `T`/`F`:** Replace all instances of `T` with `TRUE` and `F` with `FALSE`.
    2.  **Safe Sequences:** Replace `1:length(x)` or `1:nrow(x)` with `seq_along(x)` or `seq_len(nrow(x))`.
    3.  **Class Checks:** Replace `class(x) == "foo"` with `is(x, "foo")` or `inherits(x, "foo")`.
    4.  **Global State:** Ensure no function changes global options (`options()`, `par()`) without using `on.exit()` to restore them.

## 3. Implementation Steps
1.  **Data Prep:** Ensure a small, anonymized CSV (e.g., 100 rows) exists in `inst/extdata/example_scores.csv`.
2.  **Vignette:** Create `vignettes/AlphaVaR.Rmd`. Write the narrative first, then add the code chunks.
3.  **Code Scan:** Grep the codebase for `T`, `F`, `1:length`. Refactor immediately.
4.  **Documentation:** Run `devtools::document()`. Check `man/` files for missing sections.
5.  **Build Check:** Run `devtools::check()`. Address ALL "NOTES" related to documentation or imports.

## 4. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md`.
* [ ] **The "Internal Truth":** `grep " T " R/*.R` and `grep " F " R/*.R` return 0 hits.
* [ ] **The "Visual Truth":** The Vignette HTML is generated and looks professional (Table of Contents, clearly labeled plots).
* [ ] **The "Integrity Truth":** `devtools::check()` returns **0 Errors, 0 Warnings**. (Notes are acceptable only if related to "New submission").

**Strategic Hint:** For the Vignette, define a hidden setup chunk:
```r
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 6, fig.height = 4
)
```

This ensures the output looks clean and compact, matching rigorous academic papers.

**Next Action:** Generate the inst/extdata sample and write the Vignette.