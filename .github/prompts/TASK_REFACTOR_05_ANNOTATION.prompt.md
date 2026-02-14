---
mode: agent
---
# TASK: Final High-Impact Integration of Comparison Engine & Annotation Refactoring

**STATUS: ✅ COMPLETED (2026-02-14)**

## 1. Context & Objective
We are finalizing the AlphaVaR core architecture. R/05_annotation.R becomes a pure labeling engine. R/10_comparison.R becomes the "Statistical Brain", implementing Oxford-standard group comparisons with full reproducibility.

## 2. Requirements for R/05_annotation.R (Cleanup)
- [x] **DELETE `av_calc_region_enrichment`** and all internal statistical/Wilcoxon logic.
- [x] Annotation functions ONLY add labels to `obj$data`.
- [x] `av_plot_prioritization` refactored: now accepts `region_col` directly and computes Wilcoxon inline (no pre-computed `$stats$prioritization` needed).
- [x] Documentation updated. Tests rewritten (19/19 pass).

## 3. Requirements for R/10_comparison.R

### A. Core Function: `av_compare_groups(obj, group_by, compare_by, abs_score, min_n)`
- [x] **Logic:** Binary → Wilcoxon-Mann-Whitney. N > 2 → Kruskal-Wallis + pairwise Wilcoxon (BH).
- [x] **Effect Sizes (Nature Standard):** Rank-Biserial Correlation (r) for each pairwise Wilcoxon. Epsilon-squared for Kruskal-Wallis omnibus.
- [x] **Robustness:** Minimum $n \ge 5$ per group; warning + skip for undersized groups.
- [x] **Scoring:** Uses active score via `get_sc(obj)`. User switches with `av_set_active_score()`.
- [x] **Storage:** `obj$stats$comparisons[[paste0(group_by, "_by_", compare_by)]]`.
- [x] **Output tibble columns:** `item`, `group_1`, `group_2`, `median_1`, `median_2`, `diff`, `p_val`, `p_adj`, `effect_size`, `effect_type`, `method`, `significance_stars`.

> **Design Decision:** "Hybrid Scoring" (computing both scores simultaneously) was rejected — it contradicts the `av_set_active_score()` smart-switch architecture. The user explicitly selects a score mode; all downstream functions respect it.

### B. Group Management: `av_recode_groups(obj, source_col, new_col, mapping)`
- [x] `mapping` is a named list. Unmatched values → NA.
- [x] Mapping stored in `obj$meta$group_definitions[[new_col]]` for reproducibility.
- [x] Tests cover: recoding, NA handling, error cases, integration with `av_compare_groups`.

### C. The Splitter: `av_as_subsets(obj, group_col)` — *Previously implemented*
- [x] Returns named list of valid `AlphaVarSet` objects.
- [x] Each sub-object clears `$stats`, inherits `$meta`, passes `validate_AlphaVarSet()`.

## 4. Technical Constraints — All met
- [x] `dplyr::` and `stats::` namespaces used explicitly.
- [x] `stats::p.adjust(method = "BH")` for all multiple testing.
- [x] Epsilon-squared: $\epsilon^2 = H / (N - 1)$ (robust, no external dependency).

## 5. Verification
- `devtools::check()` → **0 errors, 0 warnings, 0 notes**
- `devtools::test()` → **392 pass, 0 fail, 3 skips** (Chrome/motifmatchr)

## 6. User Workflow for "Region Enrichment"
```r
obj <- av_annotate_regions(obj, bed_file, label = "is_HAR")
obj <- av_compare_groups(obj, group_by = "is_HAR", compare_by = "gene")
# Or for a quick visual:
av_plot_prioritization(obj, region_col = "is_HAR")
```