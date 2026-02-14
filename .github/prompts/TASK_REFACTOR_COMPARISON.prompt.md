---
mode: agent
---
# TASK: Full Refactor of 10_comparison.R (Multi-Group Engine & Structural Splitting)

## 1. Context & Rationale
The current `10_comparison.R` is restricted to binary comparisons (n=2). To support complex genomic annotations (e.g., "HARs" vs. "Promoters" vs. "Enhancers"), we are transforming it into a high-performance N-group framework. This refactor must follow "Oxford/Nature Standards" for statistical rigor and S3 object integrity.

## 2. Technical Requirements

### A. Statistical Engine (`av_compare_groups`)
- **Multi-Group Logic:** Remove the 2-group hard limit. 
- **Inference Strategy:**
    - If groups = 2: Use `stats::wilcox.test`.
    - If groups > 2: Use `stats::kruskal.test` for global significance.
    - **Post-hoc:** Implement pairwise comparisons (Dunn-test or pairwise Wilcoxon) with mandatory Benjamini-Hochberg (BH/FDR) correction.
- **Score Handling:** Use the active score via `get_sc(obj)`. Allow an optional toggle to switch between `raw_score` and `quantile_score`.
- **Output Structure:** Store results in `obj$stats$comparisons[[comparison_name]]` as a list containing:
    - `method`: e.g., "Kruskal-Wallis + Pairwise Wilcoxon (BH)".
    - `global_p`: Global p-value.
    - `results_tidy`: A Tidy-Tibble with columns: `item`, `group_1`, `group_2`, `p_val`, `p_adj`, `method`, and `significance_stars`.

### B. Structural Splitting (`av_as_subsets`) - NEW
- **Function:** `av_as_subsets(obj, group_col)`
- **Logic:** Split the `AlphaVarSet` into a named list of valid `AlphaVarSet` objects based on the levels of `group_col`.
- **Integrity Laws:** Each sub-object MUST:
    1. Inherit all metadata from the parent.
    2. Update its `filter_history` (e.g., "Split by [group_col] == [level]").
    3. **Crucial:** Clear its `$stats` slot (preventing stale stats from the parent object).
    4. Pass `validate_AlphaVarSet()`.

### C. N-Group Set Theory (`av_get_intersection`)
- Refactor to handle $N$ groups. 
- **Logic:** Identify the "Global Intersection" (items present in the Top X/N of ALL groups) and provide a summary of unique elements per group.

## 3. Implementation Constraints & Standards
- **Namespace:** Strict use of `dplyr::`, `purrr::`, `tibble::`, and `stats::`. No `library()` calls.
- **Robustness:** If a group has $n < 5$, issue a warning via `rlang::warn` and exclude it from the statistical test.
- **Backwards Compatibility:** Comparisons with exactly 2 groups must remain functional and produce reproducible results.
- **TDD:** Update `tests/testthat/test_comparison.R` to verify that splitting an object with 3 groups returns a list of length 3 containing valid S3 `AlphaVarSet` classes.

## 4. Instructions for the AI
Prioritize functional robustness. Refer to `ARCHITECTURE.md` to ensure the new nested list structure in `obj$stats$comparisons` is consistent with the rest of the package. If Kruskal-Wallis is unsuitable due to heavy ties in the rank data, implement the most robust non-parametric alternative suitable for genomic score distributions.