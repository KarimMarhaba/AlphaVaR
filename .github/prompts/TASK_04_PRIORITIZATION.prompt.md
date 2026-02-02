---
mode: agent
---
# TASK_04_PRIORITIZATION: Genomic Region Annotation & Enrichment

## 1. Context & Goal
To increase the scientific impact and clinical utility of `AlphaVaR`, we need a generic way to prioritize variants based on their location in specific genomic regions (e.g., HARs, enhancers, conserved elements). Instead of hardcoding HARs, we will implement a flexible BED-file annotation engine.

**Target Phase:** Phase 3: Scientific Deep Dive.

## 2. Technical Requirements & Logic (The "How")

### A. Genomic Overlap Engine (`av_annotate_bed`)
* **Objective:** Annotate variants in `obj$data` based on overlap with a user-provided BED file.
* **Logic:**
    1. **Parser:** Load a BED file (3 or 4 columns) into a `GRanges` object. Use `rtracklayer::import()` or a robust `read.table` approach.
    2. **Coordinate Handling:** Convert the `AlphaVarSet` coordinates (e.g., "chr1:100-200") from `$data` into a `GRanges` object. Ensure 1-based coordinate consistency.
    3. **Overlap:** Use `GenomicRanges::findOverlaps()` or `%over%` to identify which variants fall within the BED regions.
    4. **Annotation:** Add a new logical column to `$data` named `is_[label]` (where `[label]` is a user-defined string, e.g., "is_HAR").
* **Constraint:** This must be vectorized. Do not use loops to check overlaps.

### B. Statistical Prioritization (`av_calc_region_enrichment`)
* **Objective:** Compare the impact of variants *inside* vs. *outside* the annotated regions.
* **Logic:**
    1. Group variants by the new logical column (e.g., `is_HAR`).
    2. Run the established `av_calc_enrichment` and `wilcoxon` tests to see if variants within the BED regions have significantly higher AlphaGenome scores than the background.
    3. Store results in `obj$stats$prioritization`.

### C. Visual Proof: `av_plot_prioritization`
* **Objective:** Visualize the score distribution difference.
* **Requirements:**
    1. **Type:** A split Violin plot or cumulative distribution plot (ECDF) comparing "Inside Region" vs. "Outside Region".
    2. **Annotation:** Display the p-value from the Wilcoxon test directly on the plot.
    3. **Aesthetics:** High-contrast colors to distinguish prioritized variants.

## 3. Implementation Steps (TDD)
1. **Tests First:** Create `tests/testthat/test_prioritization.R`. 
    * Mock a small BED file and a small `AlphaVarSet`.
    * Verify that variants inside the coordinates are correctly flagged as `TRUE`.
2. **Implementation:** Update `R/05_annotation.R` (logic) and `R/06_viz_distributions.R` (plots).
3. **Dependency Check:** Ensure `GenomicRanges` and `rtracklayer` are correctly handled in `DESCRIPTION` (likely under `Imports`).

## 4. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md` for verification.
* [ ] **The "Internal Truth":** `str(obj$data)` shows a new logical column (e.g., `is_HAR`) after running `av_annotate_bed()`.
* [ ] **The "Logical Truth":** `devtools::test()` for prioritization passes 100%.
* [ ] **The "Visual Truth":** A Violin/ECDF plot is rendered in Positron, showing a significant score difference for variants within the provided BED regions.
* [ ] **The "Integrity Truth":** `devtools::check()` remains at 0 Errors/Warnings/Notes.

**Next Action:** Implement the BED-import and overlap logic. Update `@ARCHITECTURE.md` to include the new annotation column structure.