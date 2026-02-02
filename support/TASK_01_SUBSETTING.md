# TASK: Flexible Data Architecture & Subsetting Engine

## 1. Context & Goal
Current implementation of `AlphaVarSet` is too rigid. We need to move from a fixed-column schema to a flexible architecture that supports all AlphaGenome API outputs (e.g., `predict_variants`, `score_intervals`) while enabling dynamic drill-down analyses per Gene, Tissue, or Assay.

**Target Phase:** Phase 1: Architecture & Data Schema.

## 2. Technical Requirements
Refer to `@ARCHITECTURE.md` for the core object structure and `@PROCEDURE.md` for coding standards.

### A. Flexible Data Ingestion (Refactor `av_import_csv`)
* **Objective:** Store ALL columns from the input CSV in the `$data` slot.
* **Mapping:** Keep the standard mapping for `variant_id`, `score`, and `coords`, but do not discard other columns like `tissue`, `variant_scorer`, or `modality`.
* **Validation:** Update the internal validator to ensure that at least `variant_id` and `score` are present, but allow any number of additional metadata columns.

### B. The Subsetting Engine (`av_subset`)
* **Objective:** Implement a function `av_subset(obj, ...)` that acts as a wrapper for `dplyr::filter`.
* **Logic:** 1. Filter `obj$data` based on user-provided conditions.
    2. **Lazy Stats:** Crucially, set `obj$stats` to `NULL` after filtering to prevent stale global statistics from being used on local data.
    3. **Metadata:** Update `obj$meta$scope` with a string describing the filter applied (e.g., "Filtered by gene == 'NPAS3'").

### C. Generalized Statistics Interface
* **Refactor `av_calc_enrichment`:** Update the function to accept a `group_by` argument.
* **Flexibility:** The user must be able to calculate enrichment based on ANY column now stored in `$data` (e.g., `group_by = "tissue"` or `group_by = "variant_scorer"`).

## 3. Implementation Steps
1. **Tests First:** Create `tests/testthat/test_subsetting.R`. Define a test case where a dataset with custom columns is imported and then subsetted.
2. **Refactor Constructor:** Update the `AlphaVarSet` creator function to be column-agnostic.
3. **Implement `av_subset`:** Ensure it uses Tidy Evaluation (`...`) for seamless `dplyr` integration.
4. **Update Stats:** Ensure `av_calc_enrichment` handles small subsets (e.g., 0 variants in a group) without crashing.

## 4. Success Criteria
* [ ] `devtools::check()` passes with 0 Errors/Warnings/Notes.
* [ ] User can run `obj %>% av_subset(tissue == "Brain") %>% av_calc_enrichment(group_by = "gene")`.
* [ ] The `$stats` slot is verified empty (`NULL`) immediately after an `av_subset` call.
* [ ] All original columns from `variant_scores_rs7764016(1).csv` are accessible in `obj$data`.

**Next Step after completion:** Run `@POST_TASK.md`.