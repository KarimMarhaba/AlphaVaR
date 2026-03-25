---
mode: agent
---
Role: Senior R Developer & Statistical Programmer
Context: We are refactoring the differential analysis engine `10_comparison.R` of the "AlphaVaR" package to meet the "Oxford/Nature Methods Standard". The file needs to handle millions of rows efficiently and strictly adhere to rigorous statistical practices.

Please completely refactor `10_comparison.R` by executing the following two sequential tasks. Strictly abide by our core architectural laws and refer to `PROCEDURE.instructions.md` for coding guidelines (e.g., strict namespace discipline like `dplyr::select`).

### TASK 1: Statistical Integrity, State Management & Many-to-One Testing
WHAT & WHY:
1.  **New Function for Many-to-One Testing:** Do NOT change the signature of `av_compare_groups()` (keep it strictly All-vs-All or 2-group). Instead, create a new exported function `av_compare_against_reference(obj, group_by, compare_by, reference_level, abs_score = TRUE, min_n = 5)`. This function must test all other groups *only* against the `reference_level` using pairwise Wilcoxon tests. The Benjamini-Hochberg (BH) correction must be applied globally across these $k-1$ comparisons per item. This is computationally and statistically crucial to maintain proper FDR control across multiple reference comparisons simultaneously.
2.  **Fix `global_p` for 2 Groups:** In `.compare_two_groups()`, the minimum of unadjusted p-values is currently saved as `global_p`. This is a fake omnibus test and statistically invalid. Set `global_p` to `NA_real_` for 2-group comparisons.
3.  **Scoped Metadata & Test Suite Updates:** Move the comparison parameters into the specific comparison list entry (`obj$stats$comparisons[[comp_name]]$params`) instead of overwriting `obj$stats$comparison_params` globally. *CRITICAL:* Update `av_plot_comparison()` to read from this new scoped path. Additionally, explicitly provide the required patch for `tests/testthat/test_comparison.R` to assert `comp$params` instead of the legacy global path so our build does not break.
4.  **Fix Effect Sizes:** Remove the `median()` calculation over Epsilon-squared across items; it is mathematically invalid (leave as `NA_real_`). In the documentation (`#'`), explicitly state the directionality of the Rank-Biserial `r` (e.g., "Positive r indicates group_1 is stochastically larger than group_2").
5.  **Type-Checks & Warnings:** Add `stopifnot(is.character(obj$data[[compare_by]]))` (or similar validation) to prevent fatal loops over continuous scores. Ensure `av_recode_groups()` explicitly issues a `rlang::warn()` if unmatched levels are coerced to NA.

### TASK 2: Performance (Pre-Splitting) & Thread-Safety
WHAT & WHY:
1.  **Pre-Split for Performance:** Both `.compare_two_groups()` and `.compare_n_groups()` currently subset the massive parent data frame inside every iteration (`dat[dat[[compare_by]] == item, ]`). This is an O(N*M) performance bottleneck. Refactor this to pre-split the data outside the loop using `base::split(dat, dat[[compare_by]])`, and then iterate over the resulting list via `lapply`.
2.  **Eradicate Superassignments (`<<-`):** Remove the `skipped <<- c(skipped, item)` anti-pattern. It breaks thread-safety. Use standard functional mapping to return skipped items and aggregate them safely.
3.  **Transparent Group Tracking (Consumer Driven):** If groups are dropped for specific items because they fail the `min_n` threshold, log this information cleanly in the scoped metadata (`obj$stats$comparisons[[comp_name]]$dropped_groups`). To ensure this isn't dead code, modify `av_plot_comparison()` so it consumes this metadata and automatically appends a plot caption (footnote) if groups were dropped (e.g., "Note: Some groups excluded for specific items due to insufficient sample size").

Output Requirement:
Provide the fully refactored `10_comparison.R` code, the necessary updates for `av_plot_comparison()`, and the explicit fix for the `test_comparison.R` file. Do not explain the code step-by-step; output the highly optimized, publication-ready implementation.