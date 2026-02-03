---
mode: agent
---
# TASK_03_REPORT: Elite-Level Bachelor-Ready HTML Reporting

## 1. Context & Goal
Transform the existing HTML report into a professional, gene-centric exploration tool. The report must be "Bachelor-student-ready" (intuitive, visual, and self-explanatory) while maintaining scientific depth for high-impact publication.

**Target Phase:** Phase 2: Professional Reporting.

## 2. Report Structure (The "What")
Implement the following sections in strict chronological order within `inst/rmd/report_master.Rmd`:

1.  **Executive Summary (QC):**
    * Rename "Number of Variants" to **"Number of Entries"**.
    * Provide a summary table of metadata (Tissues, Modalities, Scorers).
2.  **Global Genomic Context:**
    * Display `av_plot_locus()` for the entire region at the top to provide immediate orientation.
3.  **Global Distribution (Quality Control):**
    * Display `av_plot_ecdf()` and the new `av_plot_directionality()` (raw scores) to show the overall effect landscape.
4.  **The "Gene Deep-Dive" (Dynamic Loop):**
    * Implement a loop for the **Top N Genes** (default N=5, ranked by burden/mean score).
    * For each Gene:
        * **Sub-Heading:** Gene Symbol & Coordinates.
        * **Local Distribution:** Boxplot/Ridge plot of absolute scores, faceted by modality.
        * **Local Volcano:** A volcano plot where variants of *this specific gene* are highlighted against the global background.
5.  **Interactive Variant Table:**
    * A searchable DT table with all flexible columns from TASK_01.

## 3. Implementation Logic (The "How")

### A. Modular RMarkdown Loop
Do not hardcode gene sections. Use a functional approach:
1.  Identify Top N genes using `av_aggregate_genes()` from the current `AlphaVarSet`.
2.  Use an R code chunk with `results='asis'` to iterate through these genes.
3.  **Inside the loop:**
    * Create a temporary subset using `av_subset(obj, gene == current_gene)`.
    * Run `av_calc_enrichment()` on the subset to get local p-values.
    * Render the plots and use `cat()` to print Markdown headers and the plots into the HTML stream.

### B. Visualization Enhancements
* **Volcano Logic:** Ensure the Volcano plot function can accept a "highlight" argument (e.g., a vector of variant IDs) to distinguish local gene variants from the global set.
* **Directionality:** Ensure `av_plot_directionality()` uses a diverging color scale (Red for Loss, Green/Blue for Gain).

### C. Aesthetic Standards
* Use `bslib` for a modern, clean HTML UI.
* All plots must use a consistent `theme_minimal()` or `theme_pub()` with increased font sizes for readability.

## 4. Technical Constraints
* **Lazy Stats:** The report must trigger `av_calc_enrichment` for each subset within the loop to ensure statistical validity for the "Gene-specific" sections.
* **Memory:** Use `knitr::knit_child()` or a clean loop to avoid memory bloat when generating many plots.

## 5. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md` for verification.
* [ ] **The "Internal Truth":** The `.Rmd` file uses a programmatic loop, not copy-pasted sections.
* [ ] **The "Visual Truth":** Render a test report. Check if:
    * The first section says "Number of Entries".
    * The ECDF plot is visible at the top.
    * There are 5 distinct sections for the top 5 genes, each with its own plots.
* [ ] **The "Integrity Truth":** `devtools::check()` remains at 0 Errors/Warnings/Notes.

**Next Action:** Refactor `inst/rmd/report_master.Rmd` and update `av_create_report()` to handle the new modularity.