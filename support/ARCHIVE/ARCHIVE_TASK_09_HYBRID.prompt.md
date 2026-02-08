# TASK_09_HYBRID: The "Smart Switch" Refactor (Quantile vs. Raw)

## 1. Context & Goal
To achieve clinical-grade precision and Oxford-level academic impact, `AlphaVar` must support both **Quantile Scores** and **Raw Scores**. We need to refactor the package to allow seamless toggling between these two metrics using a centralized "Active Score" pointer.

### 1.1 Domain Knowledge: Score Definitions
The AI must understand the difference between the two score types provided by AlphaGenome:
* **Quantile Score (`score`):**
    * **Definition:** Represents the rank of a variant within a background distribution.
    * **Scale:** Standardized between -1 and 1 (or 0 and 1).
    * **Limitation:** It **saturates at ±0.999990**. This "capping" makes it impossible to distinguish between a "strong" variant and a "catastrophic" variant.
* **Raw Score (`raw_score`):**
    * **Definition:** The direct output of the deep learning model (e.g., Log-Fold-Change).
    * **Scale:** Unbounded and variable across tracks.
    * **Value:** Essential for determining the **biological magnitude** of an effect.

## 2. Implementation: The "Smart Switch" Architecture
Instead of refactoring every function to accept a `score_type` argument, we will implement a state-based approach.

### A. The Internal Accessor (Infrastructure)
1.  **Update `AlphaVarSet` Constructor (`R/00_classes.R`):**
    * Add `active_score` to the `obj$meta` list (Default: `"score"`).
    * Update the Validator to check for the existence of `raw_score` in `$data` but make it optional.
2.  **Create The Switcher Function (`R/01_import.R` or `R/00_classes.R`):**
    * Implement `av_set_active_score(obj, score_type = c("quantile", "raw"))`.
    * **Logic:**
        * If `"raw"`, set `obj$meta$active_score <- "raw_score"`.
        * If `"quantile"`, set `obj$meta$active_score <- "score"`.
        * **CRITICAL:** Setting a new score type MUST trigger `obj$stats <- NULL`. Changing the metric invalidates previous enrichment statistics.
3.  **Create Internal Helper (`R/99_utils.R`):**
    * Implement a non-exported helper `get_sc(obj)`.
    * **Robust Logic:** It returns `obj$meta$active_score`. IF that field is NULL (legacy objects), it must default to return `"score"`.

### B. Global Refactoring (The Find & Replace)
Perform a global update in `R/` to make functions agnostic to the specific column name.
* **Pattern:** Replace explicit references to `.data$score` or `abs(score)` with dynamic NSE (Non-Standard Evaluation).
* **Implementation:** Use `.data[[get_sc(obj)]]` inside `dplyr` verbs.
    * *Before:* `filter(abs(score) > 0.5)`
    * *After:* `filter(abs(.data[[get_sc(obj)]]) > 0.5)`
* **Scope:** Check `av_calc_enrichment`, `av_subset`, `av_get_top`, `av_plot_ridges`, `av_plot_ranking`.

## 3. Visualization Update (The Hybrid Plot)
Update `av_plot_volcano()` to visualize the relationship between the two scores if available.
* **Hybrid Mode:** If `raw_score` exists in `$data`:
    * Create a **Scatterplot** (not an overlay).
    * **X-Axis:** Plot `raw_score` (Effect Magnitude).
    * **Y-Axis:** Plot `score` (Quantile/Significance) or `-log10(p_adj)`.
    * **Goal:** This reveals the "super-extreme" variants that are compressed at the top of the Y-axis (Quantile cap) but spread out on the X-axis.

## 4. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md`.
* [ ] **The "Internal Truth":** `av_set_active_score(obj, "raw")` changes the metadata AND clears `$stats`.
* [ ] **The "Calculation Truth":** Running `av_calc_enrichment()` after switching to "raw" produces different p-values/means than in "quantile" mode.
* [ ] **The "Visual Truth":** A Volcano Plot is rendered showing Raw Score on X and Quantile on Y (Hybrid view).