# TASK_02_COMPARISON: Group Comparison & Differential Analysis Engine

## 1. Context & Goal
To achieve "Elite-Level" impact for publications (Oxford/Cambridge standard), `AlphaVaR` must move beyond descriptive statistics. This task implements a robust differential analysis engine to compare variant effects across different biological or technical dimensions (e.g., "Tissue A vs. Tissue B" or "Modality X vs. Modality Y").

**Target Phase:** Phase 1 (Comparison Logic) & Phase 3 (Comparative Analysis).

## 2. Technical Requirements & Logical Blueprint
Refer to `@ARCHITECTURE.md` and `@PROCEDURE.md`. Use vectorized `dplyr` operations for performance.

### A. Core Statistical Engine: `av_compare_groups`
* **Objective:** Calculate differential scores between groups defined in any metadata column.
* **Algorithm Logic:**
    1. **Validation:** Ensure each group has a minimum sample size of **n >= 5** variants/entries. If n < 5, return a warning and skip the group.
    2. **Grouping:** Use `dplyr::group_by()` on the specified `group_by` column (e.g., "tissue").
    3. **Distribution Testing:** For each item (e.g., Gene), compare the distribution of `score` between groups using the **Wilcoxon-Mann-Whitney Test** (non-parametric, robust).
    4. **Effect Size:** Calculate the difference in Medians (or Log2 Fold Change if applicable).
    5. **Correction:** Apply **Benjamini-Hochberg (BH)** p-value adjustment across all tests performed within this call.
* **Storage:** Results must be stored in `obj$stats$comparison` as a tibble with columns: `item`, `group_A`, `group_B`, `median_A`, `median_B`, `diff`, `p_val`, `p_adj`.

### B. Intersection Analysis: `av_get_intersection`
* **Objective:** Identify shared and unique high-impact elements between groups.
* **Logic:**
    1. Extract the "Top N" (default n=50) variants/genes for Group A and Group B separately.
    2. Compute:
        * `shared`: Elements present in both Top N lists.
        * `unique_A`: Elements only in Group A's Top N.
        * `unique_B`: Elements only in Group B's Top N.
    3. Return a named list of character vectors.

### C. Publication-Ready Visualization: `av_plot_comparison`
* **Objective:** Create a visual proof of differential effects.
* **Requirements:**
    1. **Type:** Side-by-side Ridge Plots or Boxplots.
    2. **Highlighting:** Automatically label the Top N items showing the largest significant differences (`p_adj < 0.05`).
    3. **Annotation:** Add significance stars or `p_adj` values directly to the plot facets/labels.
    4. **Aesthetics:** Use `theme_minimal()` or a custom publication theme. Ensure color palettes are color-blind friendly (e.g., `scale_fill_viridis_d`).

## 3. Implementation Steps (TDD Workflow)
1. **Tests First (`tests/testthat/test_comparison.R`):**
    * Test that `av_compare_groups` correctly identifies a known difference in a synthetic dataset.
    * Test that `obj$stats$comparison` is populated correctly.
    * Test that the function handles `n < 5` gracefully.
2. **Logic Implementation:** Update/Create `R/10_comparison.R`. Focus on vectorized code—**avoid for-loops**.
3. **Visualization:** Add `av_plot_comparison` to `R/06_viz_distributions.R`.
4. **Consistency Check:** Ensure that `av_subset()` from TASK_01 still works and correctly clears the new `comparison` stats slot.

## 4. Hard Proof of Work (Evidence for @POST_TASK.md)
* **Internal:** Show `head(obj$stats$comparison)` showing significant `p_adj` values.
* **Logical:** Run `devtools::test()` and paste the results (100% pass required).
* **Visual:** Display a comparison plot in Positron showing a clear difference between two tissues (e.g., Brain vs. Heart) with significance labels.
* **Performance:** Confirm that a comparison of 100+ genes takes < 2 seconds.

**Next Action:** Initialize `test_comparison.R` and implement the core engine. Log statistical choices in `@DECISION_LOG.md`.