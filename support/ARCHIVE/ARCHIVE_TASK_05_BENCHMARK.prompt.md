---
mode: agent
---
# TASK_05_BENCHMARK: Cross-Method Validation & Novelty Detection

## 1. Context & Goal
To validate `AlphaVar` scientifically, we must benchmark AlphaGenome scores against established metrics (e.g., CADD, PhyloP, GERP++). The goal is twofold:
1. **Validation:** Show correlation where expected (proof of concept).
2. **Novelty:** Identify variants where AlphaGenome predicts high impact but traditional tools do not (potential novel regulatory candidates).

**Target Phase:** Phase 3: Cross-Score Benchmark.

## 2. Technical Requirements & Logic (The "How")
Refer to `@ARCHITECTURE.md` for existing validation stubs (`av_compare_scores`). We need to refine these into a robust benchmarking engine.

### A. The Comparator Engine (`av_benchmark_scores`)
* **Refactor `av_compare_scores`:** Rename or alias to `av_benchmark_scores` for clarity.
* **Input:** `AlphaVarSet` object and a `data.frame` containing external scores.
* **Logic:**
    1. **Join:** Perform an inner join on `variant_id` (primary) or `coords`. Use `dplyr::inner_join` for performance.
    2. **Correlation:** Calculate both **Spearman** (rank-based, preferred for non-linear scales) and **Pearson** coefficients.
    3. **Output:** Return a result list containing:
        * `$joined_data`: The merged tibble.
        * `$stats`: A named vector (rho, R, p_value, n_overlap).
        * `$metric_name`: Name of the external metric (e.g., "CADD").

### B. The Visualization (`av_plot_benchmark_scatter`)
* **Objective:** Create a publication-ready scatterplot comparing AlphaGenome vs. External Metric.
* **Enhancements:**
    1. **Density Handling:** If $N > 1000$, use `geom_hex()` or `geom_density_2d()` to avoid overplotting. If $N < 1000$, use `geom_point()`.
    2. **Annotation:** Add a text label in the corner displaying the Spearman Rho ($\rho$) and P-value.
    3. **Trend:** Add a linear regression line (`geom_smooth(method = "lm")`) or LOESS.

### C. Quadrant Analysis / Novelty Detection (`av_analyze_discordance`)
* **Objective:** Identify "AlphaGenome-Specific" hits.
* **Logic:**
    1. Define thresholds for "High" and "Low" for both scores (e.g., top 10% or absolute cutoffs).
    2. Classify variants into 4 Quadrants:
        * **Consensus High:** High Alpha / High External (Validation).
        * **Consensus Low:** Low Alpha / Low External (Benign).
        * **Novelty Candidate:** High Alpha / Low External (The "Gold" for your thesis).
        * **Missed:** Low Alpha / High External.
    3. **Output:** Return the joined data with a new categorical column `classification`.

## 3. Implementation Steps
1. **Tests First:** Create `tests/testthat/test_benchmark.R`.
    * Simulate a "CADD" dataframe with random correlations.
    * Test the join logic and quadrant classification.
2. **Refactor/Implement:** Update `R/08_validation.R`. Ensure it respects the flexible data structure from TASK_01.
3. **Visualization:** Polish `av_plot_benchmark_scatter` to use `theme_pub()` and proper axis labels.

## 4. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md`.
* [ ] **The "Internal Truth":** `av_benchmark_scores` returns a correlation coefficient > 0.0 (for synthetic positive data).
* [ ] **The "Visual Truth":** A scatterplot appears in Positron showing AlphaGenome vs. CADD.
    * Check: Is the Correlation ($\rho$) visible on the plot?
    * Check: Are "Novelty Candidates" distinguishable (e.g., by color or quadrant lines)?
* [ ] **The "Integrity Truth":** `devtools::check()` passes with 0 errors/warnings.

**Next Action:** Implement the benchmark engine. Update `@ARCHITECTURE.md` with the new function names.