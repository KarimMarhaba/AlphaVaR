# PACKAGE ARCHITECTURE: AlphaVaR (R Package)

## 1. Project Overview
**AlphaVaR** is an R package designed to analyze, visualize, and report variant effect scores derived from AlphaGenome (deep learning model).
**Goal:** Transform raw CSV outputs (variant scores) into biological insights (gene burden, tissue enrichment, genomic context).
**Status:** Functional and in development. Aiming for high-impact publication.

### Workflow Pipeline
1.  **Ingest:** `av_import_csv()` reads raw data -> creates `AlphaVarSet`.
2.  **Process:** `av_calc_enrichment()` adds stats -> `av_annotate_*` adds biology.
3.  **Explore:** `av_subset()` / `av_get_top()` enable dynamic drill-down with filter history tracking.
4.  **Output:** User generates insights via `av_create_report()`, `av_explore()` / `av_run_shiny()`, or plots.

### Recommended Entry Point
```r
library(AlphaVaR)
av_explore("variant_scores.csv")  # One-liner: import -> stats -> interactive app
```
## . Interface Architecture (Unified Usage)

### A. Professional Console (R/Positron)
* Direct access to all `av_*` functions for custom pipelines.
* Support for `magrittr` pipes for flexible data exploration.

### B. Shiny Explorer (Interactive UI)
* **Modular UI:** Each tab corresponds to a Phase (02-07).
* **Code-Sync:** Every interactive setting in Shiny (e.g., threshold slider) maps directly to a function argument in the Core.
* **Report Builder (TASK_24, Phase B):** Interactive block builder in Tab 7. Users configure, reorder, save, and render `AlphaVarReportSpec` templates. Architecture: `renderUI` + Observer Garbage Collection (`$destroy()` cycle). Source of Truth: `current_spec` reactiveVal. See `R/11_shiny_report_builder.R`.
* **Lazy Rendering (TASK_miscellaneous_3):** All non-Dashboard render blocks have `req(input$main_tabs == "value")` guards. This prevents computation on hidden tabs. All `nav_panel()` calls use explicit `value` parameters for tab identity.
* **Plot Help System (TASK_14):** Every plot card has a "?" popover with description and interpretation guide.
* **Causal Prioritization Tab (TASK_shiny_tab_prioritization):** Tab 2b ("Causal Prioritization") — a two-stage reactive pipeline for causal variant identification.
    * **Tab position:** Inserted between "Biological Landscape" (Tab 2) and "Single-Group Enrichment" (Tab 3).
    * **Stage 1 (Heavy — Button-triggered):** `observeEvent(input$run_prioritization)` runs the full 4-step pipeline: `av_summarize_regulatory_impact()` → `av_calc_pleiotropy()` → `av_annotate_genes()` (skipped if `dist_to_tss` already present) → tissue enrichment via `av_calc_enrichment(group_by = "biosample_name")`.
        * Tissue enrichment stored in standalone `reactiveVal` `tissue_enrichment_res` (NOT written to `obj$stats`) to avoid overwriting the global modality enrichment in `current_obj()`.
        * Pipeline result cached in standalone `reactiveVal` `prioritization_base` — the pre-scored `AlphaVarSet`.
    * **Stage 2 (Fast — Reactive on slider/method change):** `observe()` on `prioritization_base()` + debounced `prio_inputs_d` (300 ms) calls `av_score_evidence(method = "simple"|"expert")` and writes the final scored object to `current_obj()`.
    * **Guard Panel:** `output$has_prioritization` (a `reactive()` checking for `alphavar_index` in `$stats$summary[["variant_id"]]`, exposed via `outputOptions(..., suspendWhenHidden = FALSE)`) drives a `conditionalPanel` that shows a placeholder until the pipeline has run.
    * **Staleness Reset:** `prioritization_base` and `tissue_enrichment_res` are reset to `NULL` on `filter_trigger()`, `input$apply_filters`, and `input$reset_filters` (all at `priority = -1` to fire after filter logic).
    * **UI Outputs:** 4 value boxes (top variant, target gene + tier badge, top tissue, Tier 1 count), Pleiotropy scatter (plotly), Tissue enrichment bar (plotly), Evidence ranking DT (`alphavar_index`, `evidence_tier`, `target_gene`, `pleiotropy_index`, `top_tissue`).
    * **Expert Mode:** `conditionalPanel(condition = "input.prio_method == 'expert'")` reveals 10 sliders for region/modality/biosample weights, wired to `av_score_evidence(method = "expert", region_weights = ..., modality_weights = ..., biosample_weights = ...)` in Stage 2.
    * **Registry:** `av_plot_info` in `R/00_metadata.R` — named list with 19 entries (title, desc, interpretation).
    * **Help Registry:** `av_help_info` in `R/00_metadata.R` — named list with 11 entries (title, desc) for tabs and sidebar elements. Getter: `av_get_help_info(id)`. UI widgets: `av_ui_help_popover(id)` (standalone "?" popover), `av_ui_tab_intro(id)` (descriptive text block at tab top). Roxygen: `@eval AlphaVaR:::av_doc_help_info(id)`.
    * **UI Wrapper:** `av_ui_plot_card(output_id, plot_id, ...)` generates `bslib::card()` with `bslib::popover()` header.
    * **Header-only:** `av_ui_plot_header(plot_id)` for cards with custom body (e.g., conditionalPanels).
    * **Roxygen Sync:** `@eval AlphaVaR:::av_doc_plot_info("id")` in plot function headers writes `@section Interpretation:` into .Rd files — same text as the Shiny popover (Single Source of Truth).

### C. Reporting Engine (RMarkdown)
* **Standard Report:** Pre-configured call to `av_create_report(obj)` (legacy engine with `report_master.Rmd`).
* **Modular Report (TASK_24):** User builds an `AlphaVarReportSpec` via console API (`av_report_template_default()`, `av_report_add_block()`, etc.) or loads from YAML. `av_create_report(obj, custom_template = spec)` renders via the modular engine (`report_modular.Rmd`). Blocks are defined in a registry (`av_report_registry()`).
* **Custom/Individual Report:** Parameterized rendering. Shiny (or the R-User) passes a `config` list to the Rmd, which then conditionally includes specific analyses.


## 3. Core Data Structure (The "Contract")
The package relies on a central S3 class object: `AlphaVarSet`.
All analysis functions take this object as input and return it.

### Class: `AlphaVarSet`
Constructed via `R/00_classes.R` (structure/validation) and `R/01_import.R` (population).
It includes a custom S3 `print` method for console summaries.

* **`$data` (tibble):** The main data storage.
    * **Default Mapping (CSV Header -> Internal Name):**
        * `"quantile_score"` -> `score` (num)
        * `"output_type"` -> `modality` (fct, TASK_PERF)
        * `"variant_id"` -> `variant_id` (chr)
        * `"gene_name"` -> `gene` (chr, optional)
        * `"scored_interval"` -> `coords` (chr, optional)
    * **Strictly Required Columns (by `validate_AlphaVarSet`):**
        * `variant_id` (chr): Unique ID.
        * `score` (num): The numeric effect score.
    * **Optional Standard Columns (Populated by Import if present):**
        * `modality` (fct): The assay or tissue type. *(Now optional as of TASK_01, factor as of TASK_PERF)*
        * `gene` (chr): Target gene name.
        * `coords` (chr): Genomic interval string.
    * **Flexible Architecture :**
        * **ALL columns from the input CSV are preserved in `$data`.**
        * Users can filter/group by ANY column (e.g., `tissue`, `biosample_name`, `variant_scorer`).
        * `av_calc_enrichment(group_by = "any_column")` supports arbitrary grouping.
    * **In-Memory Compression (TASK_PERF):** The following low-cardinality metadata columns are automatically converted to R `factor` during import to reduce RAM footprint: `modality`, `track_name`, `biosample_name`, `biosample_type`, `ontology_curie`, `data_source`, `variant_scorer`. Only columns actually present in the CSV are converted.
    * **Annotation Columns (created by `av_annotate_*`):**
        * `nearest_gene` (chr): Entrez ID of the nearest gene.
        * `gene_symbol` (chr): HGNC symbol resolved via `org.Hs.eg.db`. Falls back to Entrez ID if unavailable. **(TASK_13)**
        * `dist_to_tss` (num): Strand-aware distance to the exact 1-bp TSS coordinate (+ strand: gene start; - strand: gene end). **(TASK_13)**
        * `region_type` (chr): Hierarchical classification (winner-takes-all): `"cds"` > `"5utr"` > `"3utr"` > `"intron"` > `"promoter"` > `"intergenic"`. **(TASK_13)**
        * *Dynamic columns:* Boolean flags for custom regions (e.g., `is_HAR`, `in_peak`).

* **`$stats` (list):** Storage for computed statistics to enable caching.
    * ~~`$enrichment`~~: **MIGRATED (TASK_correct_3_10)** — Fisher's Exact Test results now stored at `$stats$comparisons[["enrichment"]]`. Direct `$stats$enrichment` is no longer populated.
    * `$wilcoxon`: Result of Wilcoxon Rank Sum Test.
    * `$comparisons` (named list): Results of `av_compare_groups()` / `av_compare_against_reference()`. Each entry is named `"<group_by>_by_<compare_by>"` (all-vs-all) or `"<group_by>_vs_<ref>_by_<compare_by>"` (many-to-one) and contains: **(TASK_GROUP_REFACTOR)**
        * `method` (chr): Statistical method used (e.g., "Wilcoxon-Mann-Whitney (BH)", "Kruskal-Wallis + Pairwise Wilcoxon (BH)", "Many-to-One Wilcoxon vs <ref> (BH)").
        * `global_p` (num): Minimum Kruskal-Wallis p-value across items (3+ groups). `NA_real_` for 2-group or many-to-one comparisons (no valid omnibus).
        * `results_tidy` (tibble): Pairwise results with columns: `item`, `group_1`, `group_2`, `median_1`, `median_2`, `diff`, `p_val`, `p_adj`, `effect_size` (rank-biserial r), `effect_type`, `method`, `significance_stars`. KW items additionally have `kw_p` and `epsilon_sq`.
        * `params` (list): Scoped parameters for THIS comparison: `group_by`, `compare_by`, `groups`, `abs_score`, `min_n` (and `reference_level` for many-to-one).
        * `dropped_groups` (named list): Items (keyed by item name) → character vectors of groups excluded due to `n < min_n`. Empty list if none.
    * `$region_comparisons` (named list): Results of `.compute_region_comparison()`. Each entry is named by the region column (e.g., `"is_HAR"`) and contains `list(method, p_value, effect_size, effect_type, median_inside, median_outside, n_inside, n_outside)`. **(TASK_REFACTOR_05)**
    * `$params`: Parameters used for calculation.

    * `$summary` (named list): Results of `av_summarize()` / `av_summarize_regulatory_impact()`. **(NEW — TASK_regulatory_impact)**
        * Each entry is keyed by the `group_by` column used (e.g., `"variant_id"`, `"modality"`).
        * Each entry is a tibble with one row per group, containing: `max_abs_score`, `n_tracks`, `n_tissues`, `n_sig_tracks`, `direction_sign`, `direction_consistency`, `lead_category` (chr, only if `lead_by` specified), `mean_score` (balanced if `balance_by`), `median_score` (balanced if `balance_by`).
        * **Balance-bypass contract:** `max_abs_score`, `n_sig_tracks`, and `lead_category` always reflect the raw unbalanced data. Only `mean_score` and `median_score` are affected by `balance_by`.
        * **Pleiotropy columns (appended by `av_calc_pleiotropy`):** `pleiotropy_index` (numeric, CV = sd/mean of tissue scores; `NA` for single-tissue variants), `top_tissue` (character, `biosample_name` with highest absolute score). **(TASK_pleiotropy)**
        * **Evidence columns (appended by `av_score_evidence`):** **(TASK_target_gene_mapping, UPGRADED — TASK_6_pillar)**
            * `target_gene` (chr): The identified causal target gene name (Tier 1 = highest-scoring AlphaGenome gene; Tier 2 = nearest gene by TSS).
            * `n_target_genes` (int): Number of qualifying Tier 1 gene candidates. 0 for Tier 2 variants.
            * `evidence_tier` (chr): `"Tier 1 (Direct)"` or `"Tier 2 (Distal)"`.
            * `distance_to_tss` (num): Distance from variant to TSS (bp). Real value for both tiers.
            * `alphavar_index` (num): Final causal priority score. Formula depends on `method` parameter:
                * **Simple:** `max_abs_score × confidence_modifier [× decay_factor for Tier 2]`.
                * **Expert:** `max_abs_score × region_weight [× modality_weight × biosample_weight × decay_factor for Tier 2]`.
            * `confidence_modifier` (num): `n_sig_tracks / n_tracks`. **Only present when `method = "simple"`.**
            * `weight_region` (num): Applied region type weight. **Only present when `method = "expert"`.**
            * `weight_modality` (num): Applied modality weight (`NA` for Tier 1). **Only present when `method = "expert"`.**
            * `weight_biosample` (num): Applied biosample type weight (`NA` for Tier 1). **Only present when `method = "expert"`.**
        * **Sorting:** After `av_score_evidence()`, the summary table is sorted descending by `alphavar_index`.
    * **CRITICAL:** Stats are cleared (set to `list()`) by `av_subset()` and `av_get_top()` to prevent stale statistics on subsets.
* **`$meta` (list):** Metadata like filename, import timestamp, mapping used.
    * `$active_score` (chr): The currently active score column - `"score"` (quantile) or `"raw_score"` (directional). Default: `"score"`. **(TASK_09)**
    * `$filter_history` (list): Breadcrumb trail of applied filters (populated by `av_subset`/`av_get_top`).
        * Each entry contains: `step`, `description`, `n_before`, `n_after`, `timestamp`.

## 4. File Architecture & Key Functions
The package follows a strict modular structure in the `R/` directory.

### Infrastructure & Classes
* **`R/00_classes.R`**:
    * `AlphaVarSet(data, meta)`: Constructor helper that ensures valid structure.
    * `validate_AlphaVarSet(x)`: Enforces schema integrity (checks for required columns and numeric scores).
    * `print.AlphaVarSet(x)`: S3 method to display variant counts, modalities, and source metadata in the console.
    * `av_set_active_score(obj, score_type = c("quantile", "raw"))`: **(TASK_09)**
        * Switches between quantile (`score`) and raw (`raw_score`) modes.
        * **Critical Behavior:** Clears `$stats` to prevent stale statistics calculated on previous score column.
        * **Mapping:** `"quantile"` → `"score"`, `"raw"` → `"raw_score"`.
        * **Validation:** Throws error if `raw_score` column not present when switching to raw mode.

### Data Ingestion
* **`R/01_import.R`**:
    * `av_import_csv(file, col_map = list(), sep = ",")`: 
        * **Flexible Architecture (TASK_01):** Preserves ALL columns from the input CSV.
        * Merges user `col_map` with defaults using `utils::modifyList`.
        * Only `variant_id` and `score` are mandatory; `modality`, `gene`, `coords` are optional.
        * **Default Mapping includes `raw_score`** for Smart Switch support (TASK_09).
        * Safely converts `score` and `raw_score` to numeric (warns on NAs).
        * **In-Memory Compression (TASK_PERF):** After rename, converts low-cardinality metadata columns (`modality`, `track_name`, `biosample_name`, `biosample_type`, `ontology_curie`, `data_source`, `variant_scorer`) to `factor`. Uses `dplyr::across(any_of(...), factor)` for safe handling of absent columns.
        * Stores metadata: filename, timestamp (`imported_at`), and mapping used (`col_map_used`).

### Quality Control
* **`R/02_qc.R`**:
    * `av_qc_summary(obj)`: Returns basic metrics (variant count, modalities, genes, mean score, missing values) as a tibble to verify import health.
    * `av_plot_qc_dist(obj, type = "histogram")`: Visualizes raw score distribution (histogram or density) to spot artifacts or skew.

### Statistical Helpers (Shared Utilities)
* **`R/utils_stats.R`**: **(NEW — TASK_correct_3_10)**
    * Centralized statistical helper functions shared by `R/03_core_stats.R` and `R/10_comparison.R`. Eliminates code duplication.
    * `.safe_wilcox(x, y, ...)`: Safe wrapper around `stats::wilcox.test()`. Returns `list(p_value, statistic)` on success, `list(p_value = NA_real_, statistic = NA_real_)` on failure (insufficient data, ties, etc.). Suppresses "cannot compute exact p-value with ties" warnings.
    * `.calc_rank_biserial(u_stat, n1, n2)`: Computes rank-biserial correlation r = 1 − 2U/(n₁·n₂). Returns `NA_real_` if either group size is 0.
    * `.p_to_stars(p)`: Converts numeric p-values to significance stars: `***` (< 0.001), `**` (< 0.01), `*` (< 0.05), `ns` (≥ 0.05), `""` (NA).
    * `.empty_comparison_tidy()`: Returns a zero-row tibble with the canonical `results_tidy` column schema (item, group_1, group_2, median_1, median_2, diff, p_val, p_adj, effect_size, effect_type, method, significance_stars). Used for graceful empty returns.

### Statistics (The Engine)
* **`R/03_core_stats.R`**:
    * `av_calc_enrichment(obj, group_by = "modality", threshold = 0.5, run_wilcoxon = TRUE, abs_score = TRUE)`: **(Updated — TASK_correct_3_10)**
        * **Flexible Grouping (TASK_01):** `group_by` accepts ANY column name in `$data` (e.g., `"tissue"`, `"biosample_name"`, `"variant_scorer"`).
        * **`abs_score` parameter (TASK_correct_3_10):** When `TRUE` (default), uses `abs(score) >= threshold` for enrichment classification. When `FALSE`, uses raw directional score.
        * **Fisher's Exact Test:** Computes enrichment of high scores vs background. Uses `lapply()` pattern over groups. Includes Haldane correction for Log2 Odds Ratio to handle zeros.
        * **Wilcoxon Rank Sum:** Compares distribution of one group vs. all others (Group vs Rest). Delegates to `.safe_wilcox()` from `R/utils_stats.R`. Includes safety checks (requires >= 5 obs).
        * **Empty Data Handling:** Returns empty tibbles with warning if data has 0 rows (graceful degradation after aggressive subsetting).
        * **`score_col` in params:** Stores the active score column name (`get_sc(obj)`) in `$stats$params$score_col` for downstream reproducibility.
        * Stores results in `$stats$comparisons[["enrichment"]]` (enrichment tibble), `$stats$wilcoxon` (Wilcoxon tibble), and `$stats$params`. **(Storage path migrated from `$stats$enrichment` — TASK_correct_3_10)**

### Group Comparison Engine (Multi-Group, TASK_REFACTOR_COMPARISON)
* **`R/10_comparison.R`**:
    * `av_compare_groups(obj, group_by, compare_by, abs_score = TRUE, min_n = 5)`: **(TASK_GROUP_REFACTOR)**
        * **Multi-Group Engine:** Supports N ≥ 2 groups (no upper limit).
        * **Inference Strategy (Auto-Dispatch):**
            * If groups = 2: `stats::wilcox.test` (Wilcoxon-Mann-Whitney).
            * If groups > 2: `stats::kruskal.test` (omnibus) + pairwise `wilcox.test` (post-hoc).
        * **Correction:** Benjamini-Hochberg FDR adjustment across all pairwise tests.
        * **Safety:** Skips items with < `min_n` observations per group (default 5). Issues `rlang::warn`. Rejects numeric `compare_by` with `stop()`.
        * **Performance:** Pre-splits data via `split()` for O(N) instead of O(N×M) subsetting. No superassignment (`<<-`); functional return pattern.
        * **Output:** Stores results in `obj$stats$comparisons[[comparison_name]]` as a list:
            * `method` (chr): e.g., "Kruskal-Wallis + Pairwise Wilcoxon (BH)" or "Wilcoxon-Mann-Whitney (BH)".
            * `global_p` (num): Minimum Kruskal-Wallis p-value across items (3+ groups). **`NA_real_` for 2-group** (no valid omnibus concept).
            * `results_tidy` (tibble): Columns: `item`, `group_1`, `group_2`, `median_1`, `median_2`, `diff`, `p_val`, `p_adj`, `effect_size` (rank-biserial r), `effect_type`, `method`, `significance_stars`. KW items additionally have `kw_p` and `epsilon_sq` (per-item, not global median).
            * `params` (list): **Scoped** parameters for THIS comparison: `group_by`, `compare_by`, `groups`, `abs_score`, `min_n`, `score_col`. No longer at global `obj$stats$comparison_params`. **(score_col added — TASK_grouping_ui Phase A)**
            * `dropped_groups` (named list): Item → character vector of groups excluded due to `n < min_n`.
        * **Effect Sizes:**
            * **Rank-Biserial Correlation** (r = 1 − 2U/(n₁·n₂)) for each pairwise Wilcoxon test. Positive r → group_1 stochastically larger. Bounded −1 to 1.
            * **Epsilon-squared** (ε² = H/(N−1)) per-item in `results_tidy` for Kruskal-Wallis comparisons.
        * **Comparison Name Convention:** `paste0(group_by, "_by_", compare_by)` (e.g., `"biosample_type_by_gene"`).
    * `av_compare_against_reference(obj, group_by, compare_by, reference_level, abs_score = TRUE, min_n = 5)`: **(NEW — TASK_GROUP_REFACTOR)**
        * **Many-to-One Testing:** Tests each non-reference group against a single reference level using pairwise Wilcoxon tests with BH correction.
        * **Use Case:** Targeted biological hypotheses (e.g., "Is each region type enriched compared to intergenic?"). Tests only k−1 comparisons per item instead of k(k−1)/2, maximizing power under BH.
        * **Output:** Same structure as `av_compare_groups()`. Comparison named `"<group_by>_vs_<reference_level>_by_<compare_by>"`. `params$reference_level` stores the reference. `params$score_col` stores the active score column. **(score_col added — TASK_grouping_ui Phase A)**
        * **Safety:** Validates `reference_level` exists in the data. Rejects numeric `compare_by`.
    * `av_recode_groups(obj, source_col, new_col, mapping)`: **(TASK_REFACTOR_05, updated TASK_GROUP_REFACTOR)**
        * Recodes categorical group labels into broader biological categories.
        * **Use Case:** e.g., merging 5 biosample types into 2 classes ("in_vivo" vs "in_vitro") for cleaner 2-group comparisons.
        * **Mapping:** Named list (`list(in_vitro = c("cell_line", ...), in_vivo = c("tissue", ...))`). Unmatched levels become `NA` **with `rlang::warn()`** listing the unmatched values.
        * **Metadata:** Stores mapping in `obj$meta$group_definitions[[new_col]]` for reproducibility.
        * **Integration:** Output column can be directly passed to `av_compare_groups(compare_by = new_col)`.
    * `av_as_subsets(obj, group_col)`: **(NEW)**
        * Splits an `AlphaVarSet` into a named list of valid sub-objects by `group_col` levels.
        * **Integrity Laws:** Each sub-object:
            1. Inherits all metadata from parent (including `active_score`).
            2. Appends filter history entry: "Split by [group_col] == [level]".
            3. Clears `$stats` slot (preventing stale statistics).
            4. Passes `validate_AlphaVarSet()`.
    * `av_get_intersection(obj, group_by, compare_by, n = 50, abs_score = TRUE)`:
        * **N-Group Set Theory:** Identifies global intersection (items in Top N of ALL groups).
        * **Output:** Named list with `shared`, `unique_per_group` (named list), `top_per_group` (named list), `n`.
        * **Backwards Compatibility:** 2-group calls still produce `unique_A`/`unique_B`/`top_A`/`top_B` aliases.
    * `av_tag_cohort(obj, filtered_obj, cohort_name, col_name = "custom_cohort", bg_label = "Unassigned", scope = c("rows", "variants"))`: **(NEW — TASK_cohort_builder)**
        * **Cohort Builder Engine:** Tags rows of `obj` with `cohort_name` based on the subset captured in `filtered_obj`.
        * **`scope = "variants"`:** Collects `unique(filtered_obj$data$variant_id)` and tags ALL rows in `obj` with matching `variant_id` via `%in%`. Supports variant-level group definitions independent of modality.
        * **`scope = "rows"`:** Builds a composite key from `variant_id` + `modality` + any other shared character/factor columns, then uses `dplyr::semi_join()` for exact row matching. Supports genuine modality-specific tagging (e.g., "High ATAC only").
        * **Column Initialisation:** If `col_name` column absent, initialises entire column with `bg_label` ("Unassigned") as character type before tagging.
        * **Overwrite Tracking:** Counts rows where label is overwritten (prior non-bg value → new cohort name). Stores count in `attr(result, "cohort_overwrite_count")` (integer). Zero for fresh background rows.
        * **Side Effects:** Clears `$stats` slot (stale on group structure change). Appends one entry to `$meta$filter_history` with description "Tagged N rows as 'cohort_name'".
        * **Input Validation:** Errors if `cohort_name` is empty or whitespace-only (after trimming).
        * **Use Case:** Define complex multi-filter groups (e.g., "ATAC > 0.8 AND brain tissue") and materialise them as a named column. The column can then be passed to `av_compare_groups(group_by = "custom_cohort")` for differential analysis.
    * `av_plot_comparison(obj, label_top_n = 10, plot_type = "boxplot", sig_threshold = 0.05, comparison_name = NULL)`:
        * Publication-ready visualization of differential effects.
        * **Features:** Side-by-side boxplots/ridges, significance stars (*/**/***), color-blind friendly palette.
        * **Pre-requisite:** Requires `av_compare_groups()` results in `$stats$comparisons`.
        * **comparison_name:** If NULL, uses the first available comparison.

### Gene Analysis
* **`R/04_gene_analysis.R`**:
    * `av_aggregate_genes(obj, method = "max", threshold = 0.5)`: 
        * Aggregates variant scores per gene using absolute values.
        * Supports methods: `"max"` (single highest impact), `"mean"` (average impact), `"sum"` (total impact), and `"count_hits"` (count of variants >= threshold).
    * `av_gene_impact_summary(obj, threshold = 0.5, fdr_cutoff = 0.05)`: **(TASK_18)**
        * Wrapper that joins `av_aggregate_genes(method = "max")` with `av_calc_enrichment(group_by = "gene")` into a single leaderboard tibble.
        * **Columns:** `gene`, `max_quantile`, `mean_raw` (NA if raw_score absent), `n_variants`, `p_adj`, `is_significant`.
        * **No-Mutation Guarantee:** Operates on a temporary copy — does NOT modify `obj$stats`.
        * **Use Case:** Powers the Shiny gene leaderboard (DT) in the Genomic View tab.
    * `av_get_variants_in_gene(obj, gene_name)`: Drill-down accessor that returns all variants for a specific gene, sorted by absolute score (descending).

### Dynamic Exploration Engine 
* **`R/13_exploration.R`**:
    * `av_subset(obj, ..., .description = NULL)`:
        * Wrapper around `dplyr::filter()` for subsetting `AlphaVarSet` objects.
        * **Key Behavior:** Clears `$stats` to prevent stale statistics on subsets.
        * **Breadcrumbs:** Appends filter step to `$meta$filter_history` for analysis tracking.
        * **Auto-description:** If `.description` is NULL, auto-generates from filter expression.
    * `av_get_top(obj, n = 10, by = "score", group_by = NULL, method = "max", threshold = 0.5)`:
        * Smart ranking function for top entries or groups.
        * **Modes:** 
            * `group_by = NULL`: Returns top N individual entries by absolute score.
            * `group_by = "gene"`: Aggregates via `av_aggregate_genes()`, returns entries from top N genes.
            * `group_by = <column>`: Aggregates by any categorical column.
        * **Aggregation Methods:** `"max"`, `"mean"`, `"sum"`, `"count_hits"` (same as `av_aggregate_genes`).
        * **Clears stats and updates filter history** (same behavior as `av_subset`).
    * `av_get_filter_history(obj)`: Returns filter breadcrumbs as a tibble (step, description, n_before, n_after, timestamp).
    * `av_print_breadcrumbs(obj)`: Prints human-readable analysis path to console.
        * **Example output:** `All Data (43,952) -> Brain (12,000) -> Top 10 genes (850)`

### Biological Annotation 
* **`R/05_annotation.R`**:
    * `av_annotate_genes(obj, txdb_package, promoter_upstream = 2000, promoter_downstream = 200)`: **(TASK_13: Refactored)**
        * Maps variants to nearest gene using `GenomicFeatures` (TxDb).
        * **Gene Symbol Resolution:** Adds `gene_symbol` column (HGNC symbols via `org.Hs.eg.db`). Falls back to Entrez ID if package unavailable.
        * **Strand-Aware TSS Distance:** Calculates `dist_to_tss` from the exact 1-bp TSS coordinate (+ strand: gene start; - strand: gene end).
        * **Hierarchical Region Classification (winner-takes-all):** `cds` > `5utr` > `3utr` > `intron` > `promoter` > `intergenic`.
        * **Outputs:** Adds `nearest_gene` (Entrez ID), `gene_symbol`, `dist_to_tss` (numeric), and `region_type`.
        * **Performance:** Vectorized coordinate parsing via `stringr::str_split_fixed()`.
        * **Robustness:** `keepStandardChromosomes()` filters non-standard scaffolds. Feature extraction wrapped in `tryCatch` via `.safe_extract_features()`.
    * `av_annotate_regions(obj, regions, label)`: 
        * Flags variants overlapping with external regions.
        * Inputs: `GRanges` object or path to BED file (requires `rtracklayer`).
        * **Output:** Adds a boolean column named via `label` (e.g., `is_HAR`).
    * ~~`av_calc_region_enrichment`~~: **REMOVED** (TASK_REFACTOR_05). Region enrichment is now handled via `av_compare_groups()` + `av_plot_prioritization(region_col = ...)` inline Wilcoxon.

### Annotation Visualization (TASK_14)
* **`R/09_plots_annotation.R`**:
    * `av_plot_annotation(obj, type = c("region", "tss", "custom"))`: **(TASK_14)**
        * Publication-ready visualization of genomic annotation landscape.
        * **`type = "region"`:** Horizontal bar chart of `region_type` distribution (6-level hierarchy). Nature-style color palette. Shows counts and percentages.
        * **`type = "tss"`:** Density plot of `dist_to_tss` with symmetric log10 x-axis (`scales::pseudo_log_trans`). Red dashed TSS reference line. Reports proximal variant count (±2 kb).
        * **`type = "custom"`:** Bar chart of overlap counts for all boolean `is_*`/`in_*` columns (auto-detected). Graceful fallback with informative message when no custom annotations present.
        * **Pre-requisite:** Requires `av_annotate_genes()` output for `"region"` and `"tss"` types; `av_annotate_regions()` output for `"custom"` type.
        * **Shiny Integration:** "Biological Landscape" tab (position 2, after Dashboard) with three cards.


### Visualization & Exports 
* **`R/06_viz_distributions.R`**:
    * `av_plot_ridges(obj, abs_score = TRUE, group_by = "modality", filter_groups = NULL)`: Ridge plot (joyplot). 
        * **Flexible Grouping:** `group_by` accepts any categorical column; `filter_groups` limits display to selected groups.
        * **Smart feature:** Automatically sorts by median shift if Wilcoxon stats exist.
    * `av_plot_ranking(obj, abs_score = TRUE, group_by = "modality", filter_groups = NULL, orientation = "horizontal", add_jitter = FALSE)`: Boxplots ranked by effect size. **(TASK_11 Refactor)**
        * **Flexible Grouping:** Same `group_by`/`filter_groups` parameters as other viz functions.
        * **Orientation:** `"horizontal"` (default, `coord_flip`) or `"vertical"` (rotated x-labels).
        * **Jitter Overlay:** `add_jitter = TRUE` overlays data points; suppresses boxplot outliers to avoid duplication.
        * Includes a global median reference line.
        * Powers both Shiny Deep Dive tab and Report Gene Deep-Dive boxplots.
    * `av_plot_ecdf(obj, abs_score = TRUE, group_by = "modality", filter_groups = NULL)`: Cumulative distribution function (ECDF). **(TASK_15 Upgrade, TASK_16 Polish)**
        * **Flexible Grouping:** `group_by` accepts any categorical column (e.g., `"gene"`, `"tissue"`).
        * **Selective Display:** `filter_groups` limits curves to specified groups.
        * **Plotly-Interactive (Shiny):** Rendered via `plotly::ggplotly()` with `tooltip = c("colour", "x", "y")` and `hovermode = "closest"`. No `text` aesthetic in ggplot (causes ghost hover points with `stat_ecdf`).
        * **Shiny Controls:** X-axis minimum slider (`sliderInput`, 0–1, step 0.05) for zooming into the high-score region via `plotly::layout(xaxis = list(range = ...))`.
        * **Theme:** `av_theme_alpha(base_size = 14)` for larger fonts in interactive context.
    * `av_plot_directionality(obj, facet_by = "modality", filter_groups = NULL, loss_color, gain_color)`: **(TASK_03)** Histogram of raw scores with diverging color scale (red = Loss, green = Gain) to visualize effect directionality balance.
        * **Selective Display:** `filter_groups` limits facets to specified groups.
    * `av_plot_prioritization(obj, region_col, plot_type = "violin", abs_score = TRUE, show_pvalue = TRUE)`: **(TASK_04, Refactored TASK_REFACTOR_05)**
        * Visualizes score distribution inside vs outside annotated regions.
        * **Plot Types:** Violin plot (default) or ECDF.
        * **Features:** Displays Wilcoxon p-value, median comparison, significance stars.
        * **Stats Source:** Reads from `$stats$region_comparisons[[region_col]]` (computed by `.compute_region_comparison()` in `R/10_comparison.R`). Auto-computes if missing.
        * **Pattern:** Consistent with all other viz functions — no calculation logic in viz files.
    * `av_plot_gene_vs_background(obj, gene_name, abs_score = TRUE, threshold = 0.5, gene_color, bg_color)`: **(TASK_18)**
        * Density overlay comparing a single gene's score distribution against all other variants (locus background).
        * **P-Value Annotation:** Fetches Fisher enrichment p-value from `av_gene_impact_summary()` and annotates it as a label in the plot area.
        * **Use Case:** Paired with `av_plot_locus()` in the Shiny Genomic View tab for gene-level context.
* **`R/06_viz_enrichment.R`**:
    * `av_plot_volcano(obj, label_top_n = 15, highlight = NULL, highlight_color, fdr_threshold = 0.05)`: Visualizes Fisher test results (Log2OR vs -log10 adj. P-value). **(TASK_17: Refactored)**
        * **Color Logic:** Significance gating via `p_adj < fdr_threshold` only. Direction via `log2OR` sign (>0 = Enriched, <0 = Depleted). No `|log2OR| > 1` gate.
        * **Title:** Explicitly states score mode and threshold: *"Enrichment Volcano (Quantile Score ≥ 0.5)"*.
        * **Y-Axis:** `-log10(p_adj)` (not "FDR"). Caption states BH correction method.
        * **Labels:** Top 15 by significance via `ggrepel` (`max.overlaps = 20`, `force = 2`).
        * **(TASK_03) Highlight feature:** Optional `highlight` parameter accepts a vector of group names to emphasize in distinct color.
        * **Pre-requisite:** Requires `av_calc_enrichment` results in `$stats`.
    * `av_plot_enrichment_bar(obj, fdr_threshold = 0.05, top_n = 20)`: **(TASK_17: New)**
        * **Primary enrichment summary:** Horizontal bar chart of `-log10(p_adj)` sorted by significance.
        * **Color:** Enriched (red) vs Depleted (blue) via `log2OR` sign. Consistent palette with volcano.
        * **Visual Cues:** Vertical dashed significance line at `-log10(fdr_threshold)`.
        * **`top_n` parameter:** Limits display to top N most significant groups (default 20).
        * **Plotly-Ready:** Embeds `text` aesthetic for hover info (group, OR, p_adj, N).
        * **Pre-requisite:** Requires `av_calc_enrichment` results in `$stats`.
    * `av_plot_score_hybrid(obj, sat_threshold = 0.99, title = NULL)`: **(TASK_09)**
        * **Diagnostic Scatterplot:** X-axis = raw_score (unbounded), Y-axis = quantile score (bounded).
        * **Saturation Highlighting:** Points with `abs(score) > sat_threshold` are flagged as "At Saturation" (red).
        * **Use Case:** Reveals saturation artifacts where quantile scores plateau but raw scores diverge.
        * **Dependencies:** Requires both `score` and `raw_score` columns in `$data`.
* **`R/07_viz_genome.R`**:
    * `parse_coords(coord_vec)`: Internal helper to parse coordinate strings with optional strand (format: `chr:start-end` or `chr:start-end:strand`).
    * `parse_variant_position(variant_id_vec)`: Internal helper to extract genomic position from variant_id (format: `chr:position:ref>alt`).
    * `av_plot_locus(obj, gene_name, flank_bp = 0, color_by = "modality")`:
        * Visualizes spatial distribution of variants along the genome ("Lollipop" or Manhattan-style track).
        * **Mechanism:** Parses `variant_id` (format: `chr6:125749643:T>A`) to extract genomic position, filters by gene, aggregates scores per position/modality, and facets plots.
        * **Requirement:** The `variant_id` column must be in `chr:position:ref>alt` format.
    * `av_plot_interval(obj, txdb = NULL, show_genes = TRUE, title = NULL)`:
        * **UCSC-style genome browser view** of the scored genomic interval.
        * **Tracks:** (1) Scored Interval bar, (2) Transcript annotations (longest per gene), (3) Variant markers with score coloring.
        * **Gene Annotations:** Optional TxDb integration (`TxDb.Hsapiens.UCSC.hg38.knownGene`) for transcript overlays.
        * **Gene Symbols:** Converts Entrez IDs to symbols via `org.Hs.eg.db` (with fallback to Entrez ID).
        * **Variant Display:** Parses `variant_id` to extract positions, colors by absolute score, labels with allele change.
        * **Label Legibility (TASK_16):** Uses `ggrepel::geom_text_repel()` for variant allele labels — zero overlap in dense regions.
        * **Automatic Interval Detection:** Extracts scored region from `$data$coords` column.
* **`R/10_exports.R`**:
    * `av_export_browser_track(obj, output_file, track_name = "AlphaVaR_Scores", description, color)`: 
        * Exports variant scores to **BedGraph format** for UCSC Genome Browser or IGV.
        * **Process:** Parses `coords` string to extract chrom/start/end, generates a custom track header (visibility, color), and writes tab-separated values.
* **`R/11_shiny.R`**:
    * `av_explore(file, col_map = list())`: **Main entry point for interactive analysis.**
        * **Workflow:** Imports CSV -> computes enrichment stats -> launches Shiny app.
        * **Usage:** `av_explore("variant_scores.csv")` (one-liner for full workflow).
    * `av_run_shiny(obj = NULL)`: Launches the interactive Shiny dashboard ("AlphaVaR Explorer").
        * **Pre-loaded mode:** Pass an `AlphaVarSet` object to skip file upload.
        * **Location:** Runs the app bundle stored in `inst/shiny/AlphaVaR`.
        * **Framework:** Modern `bslib` Bootstrap 5 interface (TASK_07).
        * **Strict Separation:** Server contains ONLY `av_*` function calls, zero calculation logic.
        * **Reactive Chain:** Ingest → Filter (av_subset/av_get_top) → Compute (av_calc_enrichment) → Visualize.
        * **Rendering (TASK_16, TASK_21):** `options(shiny.useragg = TRUE)` in `av_run_shiny()` enables `ragg` backend globally. All plots rendered via `render_av_plot()` / `render_av_plotly()` wrappers (see *Context-Aware Scaling Engine* in Utilities). No manual `renderPlot(res=...)` or external theme additions in app.R.
        * **App Layout (7 Tabs - TASK_14, TASK_28, TASK_grouping_ui):**
            1. **Dashboard:** Value Boxes (Total Entries, Unique Variants, Genes, Modalities, Mean Score) + `av_plot_interval()` + `av_plot_ecdf()` + `av_plot_score_hybrid()` (TASK_10, **plotly** via `render_av_plotly` + `av_finalize_plotly`, TASK_PERF) + `av_plot_directionality()` (**plotly** — TASK_shiny_fixes).
            2. **Biological Landscape (TASK_14):** `av_plot_annotation(type = "region")` + `av_plot_annotation(type = "tss")` + `av_plot_annotation(type = "custom")`. Guarded by `has_annotation` flag. Requires `av_annotate_genes()` output. **(TASK_shiny_fixes):** In-app `actionButton("run_annotation")` with `withProgress()` added inside the guard panel — users can trigger annotation without returning to the console.
            3. **Single-Group Enrichment (renamed from "Deep Dive" — TASK_grouping_ui Phase A):** `av_plot_ridges()` (**plotly** — TASK_shiny_fixes) + interactive `av_plot_volcano()` (plotly) + `av_plot_enrichment_bar()` (plotly, TASK_17) + `av_plot_ranking()` Group Comparison Boxplot (**plotly** — TASK_shiny_fixes, TASK_11). **Debounced Inputs (TASK_PERF):** `volcano_threshold` and `volcano_fdr` sliders debounced at 300 ms via `shiny::debounce()` to prevent redundant reactive chain re-fires during drag.
            4. **Genomic View (TASK_18):** 3-panel dashboard: sidebar with gene selector + `DT::datatable` gene leaderboard (from `av_gene_impact_summary()`), main area with `av_plot_locus()` + `av_plot_gene_vs_background()` density overlay (**plotly** — TASK_shiny_fixes). Leaderboard click syncs gene selector.
            5. **Data Explorer:** `DT::datatable` with filter and export buttons.
            6. **Report Builder (TASK_24 Phase B):** Interactive block builder powered by `av_server_report_builder()`. Users can add/remove/reorder blocks, configure parameters, save/load YAML templates, and generate HTML reports. See `R/11_shiny_report_builder.R`.
            7. **Group Comparison (TASK_grouping_ui Phase A + Phase B):** Multi-mode differential analysis dashboard.
                * **Sidebar Controls:** Mode selector (`selectInput`: Pairwise / Reference / Intersection), `group_by` dropdown (dynamic — categorical columns with 2+ levels), `compare_by` / `item_by` dropdown (dynamic — categorical columns), conditional `ref_level` selector (visible only in Reference mode), `min_n` numeric input (default 5), `abs_score` checkbox.
                * **Pairwise Mode:** Calls `av_compare_groups()`. Displays results as `DT::datatable` with BH-adjusted p-values, effect sizes, and significance stars.
                * **Reference Mode:** Calls `av_compare_against_reference()`. Same DT output, filtered to comparisons against `reference_level`.
                * **Intersection Mode (Phase B):** `numericInput("comp_top_n")` for top-N threshold. Calls `av_get_intersection()`. Displays shared items (green card) + per-group unique items (individual cards) via `bslib::layout_column_wrap()`. `current_intersection_res` reactiveVal stores results.
                * **Drill-Down (Phase B):** Row click on DT table → inline boxplot via `render_av_plot()`. Direct data filter (base R subsetting, no `av_subset()` NSE) for plot subset. Displayed below the DT table.
                * **Staleness Warning:** Detects when `group_by`/`compare_by` inputs change after computation. Displays `"Results may be stale"` alert until re-run.
                * **Dropped Groups Alert:** Shows warning when groups are excluded due to `n < min_n`.
                * **`comp_main_content` renderUI:** Routes between DT+drill-down view (pairwise/reference) and card grid view (intersection) based on selected mode.
        * **Sidebar (Filter Builder):**
            * **Global Score Switcher (TASK_10):** Dropdown at top for Quantile ↔ Raw score toggle via `av_set_active_score()`.
            * Dynamic filter cards with add/remove functionality.
            * Column selector: Auto-detects categorical columns from data.
            * Filter types: Top N / Specific Value / Score Threshold.
            * Aggregation methods: Max, Mean, Sum, Hit Count.
            * Filters chain sequentially via `av_subset()` / `av_get_top()`.
            * **Persistent UI:** Filter card values are preserved when adding new filters.
            * **Cohort Builder Card (TASK_cohort_builder):** Below the Download button.
                * `textInput("cohort_name")`: User-defined cohort label.
                * `radioButtons("cohort_scope", choices = c("Exact Rows Only" = "rows", "All Rows for Variant" = "variants"))`: Scope selector.
                * `actionButton("save_cohort_btn", "Tag Current Data")`: Calls `av_tag_cohort(original_obj(), current_obj(), ...)`, updates `original_obj()`, increments `filter_trigger()`.
                * `actionButton("reset_cohort_btn", "Reset Cohorts")`: Removes `custom_cohort` column from `original_obj()`, increments `filter_trigger()`.
                * `uiOutput("cohort_summary")`: Live row-count table per cohort label.
                * **Rehydration Pattern:** `filter_trigger <- reactiveVal(0)` — incrementing triggers `observeEvent(filter_trigger())` which calls `.apply_filters_to_base()` to re-apply the current filter chain on top of the mutated `original_obj()`.
                * **Helper:** `.apply_filters_to_base()` — extracted server-side helper containing the filter application logic, shared by both `observeEvent(input$apply_filters)` and `observeEvent(filter_trigger())`.
        * **Interactive Plot Controls:**
            * Each distribution plot has a collapsible sidebar with:
              - **Group By dropdown:** Select any categorical column for grouping/coloring.
              - **Checkbox group:** Select which groups/curves to display.
              - **Select All / Select None buttons** for quick selection.
            * Applies to: ECDF, Directionality, Ridge plots, Volcano plot.
            * **Volcano Plot Controls:** Additional sliders for Score Threshold (recalculates enrichment) and FDR Cutoff (significance coloring).
        * **Breadcrumbs:** Displays analysis path (e.g., "All Data (500) -> Brain (100) -> Top 10 genes (50)").
        * **On-demand stats:** `av_calc_enrichment()` runs automatically after each filter.

### Shiny Report Builder (`R/11_shiny_report_builder.R`) -- TASK_24 Phase B
* **`av_ui_report_builder()`:** Generates the Tab 7 UI. Contains toolbar (Add Block, Generate Report, Save/Load YAML) and a `uiOutput("rb_block_list")` container for dynamically rendered block cards.
* **`av_server_report_builder(input, output, session, current_obj)`:** Wired directly into the main server function (no `moduleServer`). Manages:
    * **`current_spec` reactiveVal:** Single source of truth (`AlphaVarReportSpec`). Initialized with `av_report_template_default()`.
    * **`renderUI("rb_block_list")`:** Re-renders all block cards from `current_spec()`. Each block is a `bslib::card()` with label, type badge, Move Up/Down/Delete buttons, and parameter inputs.
    * **Observer Garbage Collection:** `dynamic_observers` reactiveVal tracks all dynamically created `observeEvent` handles. Before each re-render, all existing observers are `$destroy()`'d to prevent memory leaks.
    * **Parameter Sync:** Each parameter input has an `observeEvent(..., ignoreInit = TRUE)` that writes the value back to `current_spec()` immediately.
    * **Block Actions:** Move Up/Down swap adjacent blocks in `current_spec()$blocks`. Delete removes by index. Add opens a modal populated from `av_report_registry()`.
    * **Export:** `downloadHandler` calls `av_create_report(obj, output_file, open = FALSE, custom_template = current_spec())`.
    * **YAML Save/Load:** `downloadHandler` for save, `fileInput` + `observeEvent` for load (with `tryCatch` error handling and notification).
* **`.param_to_shiny_input(input_id, param_name, param_spec, current_value, block_id)`:** Maps registry param types to Shiny widgets: `numeric` -> `numericInput()`, `integer` -> `numericInput(step=1)`, `logical` -> `checkboxInput()`, `character` -> `textInput()` (exception: `text_markdown` `content` -> `textAreaInput(rows=5)`).
* **`.render_block_card(block, index, n_blocks, registry, ns)`:** Renders a single block as a `bslib::card()` with namespaced input IDs via `ns()`. Disables Up button for first block and Down button for last block.


### Prioritization Engine (TASK_regulatory_impact)
* **`R/15_prioritization.R`**: **(NEW)**
    * `av_summarize(obj, group_by, balance_by = NULL, lead_by = NULL, q_threshold = 0.95)`:
        * **Generic aggregation engine** — groups by any column and computes a full battery of summary metrics.
        * **Compute-All Policy:** Always computes all metrics simultaneously (no `method` toggle).
        * **Two-Path Architecture:**
            * *Bypass path* (unaffected by `balance_by`): `max_abs_score`, `n_tracks`, `n_tissues`, `n_sig_tracks`, `direction_sign`, `direction_consistency`, `lead_category`.
            * *Balance-sensitive path* (two-step aggregation): `mean_score`, `median_score`.
        * **`balance_by` logic:** If provided, first aggregates within `c(group_by, balance_by)`, then aggregates across balance categories. Corrects for track-imbalance (e.g., CHIP_HISTONE having 15× more tracks than CAGE).
        * **`lead_by`:** If provided, identifies the category (from this column) that produced the single track with the highest absolute score. Returned as character via `as.character()` (factor-safe).
        * **Direction metrics:** `direction_sign` (+1 or −1) and `direction_consistency` (0.5–1.0) computed from `raw_score`. Gracefully returns `NA` if `raw_score` is absent.
        * **Storage:** `obj$stats$summary[[group_by]]` (tibble, one row per group).
        * **Return:** Updated `AlphaVarSet` object.
    * `av_summarize_regulatory_impact(obj, q_threshold = 0.95)`:
        * **Medical wrapper** for variant-level causal prioritization.
        * Calls `av_summarize(group_by = "variant_id", balance_by = "modality", lead_by = "modality", q_threshold = q_threshold)`.
        * **Biological question answered:** "Which variant is causal, via which modality, in which tissues, and what is the direction of effect?"
        * **Return:** Updated `AlphaVarSet` object with results in `obj$stats$summary[["variant_id"]]`.

### Pleiotropy & Tissue Mapping (TASK_pleiotropy)
* **`R/16_pleiotropy.R`**: **(NEW)**
    * `av_calc_pleiotropy(obj)`:
        * Calculates the **Coefficient of Variation (CV)** of tissue-level max absolute scores to quantify whether a variant acts systemically (low CV) or is tissue-specific (high CV).
        * **Prerequisites:** `obj$stats$summary[["variant_id"]]` must exist (run `av_summarize_regulatory_impact` first). Column `biosample_name` must be present.
        * **Algorithm:** (1) Private `dplyr` aggregation: `group_by(variant_id, biosample_name) |> summarize(tissue_score = max(abs(score)))`. (2) `group_by(variant_id) |> summarize(pleiotropy_index = sd/mean, top_tissue = biosample_name[which.max])`.
        * **Output:** Appends `pleiotropy_index` (numeric, `NA` for single-tissue) and `top_tissue` (character, factor-safe via `as.character()`) to `obj$stats$summary[["variant_id"]]` via `left_join`.
        * **Design choice:** Does NOT call `av_summarize()` internally — the intermediate tissue aggregation is a private computation (multi-column `group_by` is not supported by the engine, and `max()` is a bypass metric where `balance_by` is meaningless).
        * **Return:** Updated `AlphaVarSet` object.

* **`R/17_evidence.R`**: **(NEW — TASK_target_gene_mapping, UPGRADED — TASK_6_pillar)**
    * `av_score_evidence(obj, method = c("simple", "expert"), q_threshold = 0.95, decay_half_life = 50000, gene_types = c("protein_coding", "lncRNA"), region_weights, modality_weights, biosample_weights)`:
        * Implements the **Hybrid Target Gene Algorithm** to identify the most likely causal target gene per variant and compute the final `alphavar_index` using one of two scoring methods.
        * **Prerequisites:** `obj$stats$summary[["variant_id"]]` must exist (run `av_summarize_regulatory_impact` + `av_calc_pleiotropy` first). Column `dist_to_tss` must be present (from `av_annotate_genes()`).
        * **Tier 1 (Direct Link):** Filters `obj$data` for tracks with `abs(score) >= q_threshold`, non-NA `gene`, and qualifying `gene_type`. Ranks genes by `mean(abs(score))`. `decay_factor = 1.0`.
        * **Tier 2 (Proximity Fallback):** If no Tier 1 genes found, uses `gene_symbol` (fallback: `nearest_gene`) from annotation data. Applies exponential decay: `decay_factor = exp(-log(2) * dist / half_life)`.
        * **Dual-Method AlphaVaR Index (TASK_6_pillar):**
            * **Simple (default):** Data-driven 3-factor model for publications.
                * Tier 1: `max_abs_score × confidence_modifier`
                * Tier 2: `max_abs_score × confidence_modifier × decay_factor`
                * `confidence_modifier = n_sig_tracks / n_tracks` (guard: 0 when `n_tracks == 0`).
                * Transparency column: `confidence_modifier`.
            * **Expert:** Heuristic-weighted model for Shiny UI / interactive exploration.
                * Tier 1: `max_abs_score × region_weight` (modality/biosample = `NA_real_`).
                * Tier 2: `max_abs_score × biosample_weight × modality_weight × region_weight × decay_factor`.
                * Transparency columns: `weight_region`, `weight_modality`, `weight_biosample`.
                * Weight lookups: `region_type` from `obj$data`, `lead_category` from summary, `top_tissue` → `biosample_type` via reverse lookup in `obj$data`.
                * All weights have `"default"` fallback keys for unknown values.
        * **Default Weights (Expert):**
            * `region_weights`: promoter=1.0, cds=0.9, 5utr=0.9, 3utr=0.9, intron=0.7, intergenic=0.4, default=0.5.
            * `modality_weights`: PROCAP=1.0, CAGE=1.0, ATAC=0.8, CHIP_HISTONE=0.8, CHIP_TF=0.5, default=0.7.
            * `biosample_weights`: tissue=1.0, primary_cell=0.9, in_vitro_differentiated_cells=0.8, cell_line=0.6, organoid=0.7, default=0.5.
        * **Output:** Appends columns to `obj$stats$summary[["variant_id"]]` via `left_join`:
            * Both methods: `target_gene`, `n_target_genes`, `evidence_tier`, `distance_to_tss`, `alphavar_index`.
            * Simple only: `confidence_modifier`.
            * Expert only: `weight_region`, `weight_modality`, `weight_biosample`.
        * Sorts descending by `alphavar_index`.
        * **Hybrid Scoring:** Uses `get_sc(obj)` for threshold and ranking (respects raw/quantile mode).
        * **Internal Helpers:** `.extract_variant_evidence()`, `.try_tier1()`, `.try_tier2()`, `.extract_variant_dist()`, `.compute_index_simple()`, `.compute_index_expert()`, `.extract_variant_value()`, `.lookup_weight()`, `.lookup_biosample_type()`.
        * **Return:** Updated `AlphaVarSet` object.
    * `av_get_weight_categories(obj)`: **(NEW — TASK_shiny_fixes)**
        * **Data-driven weight discovery:** Inspects `obj$data` columns (`region_type`, `modality`, `biosample_type`) and returns a named list of discovered categories with default weights for each.
        * **Return:** `list(region = list(...), modality = list(...), biosample = list(...))` — each sub-list is a named numeric vector (category name → default weight).
        * **Default Weights Source:** Internal `.default_evidence_weights` named list. Known categories get their configured default; unknown categories get `0.5`.
        * **Use Case:** Powers the dynamic `renderUI` expert slider panel in the Shiny Prioritization tab. Ensures sliders adapt to whatever categories are present in the user's CSV — no hardcoded slider assumptions.
    * `.default_evidence_weights`: **(NEW — TASK_shiny_fixes)**
        * Internal (non-exported) named list consolidating all default weight values used by both `av_score_evidence(method = "expert")` and `av_get_weight_categories()`. Single source of truth for default heuristic weights.


### Reporting

#### Dispatch Layer (`R/09_report.R`)
* `av_create_report(obj, output_file, open = TRUE, custom_template = NULL, top_n_genes = 5)`:
    * **Type Detection (TASK_24):** The `custom_template` argument now accepts three types:
        1. **`AlphaVarReportSpec` object** -> Modular engine (`report_modular.Rmd`).
        2. **`.yaml` / `.yml` file path** -> Loads spec via `av_report_load_template()`, then modular engine.
        3. **`.Rmd` file path** -> Legacy engine (direct `rmarkdown::render()`).
        4. **`NULL` (default)** -> Legacy engine with `report_master.Rmd` + auto-compute of missing stats.
    * **Legacy path:** Unchanged. Auto-detects `report_master.Rmd` in package installation or dev directories. Automatically calculates statistics (`av_calc_enrichment`) if missing.
    * **Modular path:** Passes `obj` + `AlphaVarReportSpec` to `report_modular.Rmd`. Does NOT auto-compute stats (hard error on missing stats -- user must run `av_calc_enrichment()` etc. first).
    * **Filter History Support:** Displays breadcrumb trail and statistical scope notices when reporting on subsets.
    * **(TASK_03) Gene Deep-Dive:** `top_n_genes` parameter controls the number of genes analyzed in detail.
    * **Internal Helpers:** `.locate_modular_template()`, `.locate_legacy_template()` (both search installed package and dev directories).
* `av_export_pdf(obj, output_file, open = TRUE)`:
    * Converts the HTML report to a static PDF using headless Chrome.
    * **Dependency:** Requires `pagedown` and a local Chrome/Chromium installation.
    * **Workflow:** Generates a temporary HTML via `av_create_report()`, prints to PDF, and cleans up.

#### Modular Report Builder Backend (`R/09_report_builder.R`) — TASK_24
* **Block Registry** (`av_report_registry()`):
    * Returns a named list of 25+ block types. Each entry has: `type` (one of `"section"`, `"text"`, `"plot"`, `"table"`, `"composite"`), `function_name` (the `av_*` function to call, or `NULL` for section/text), `label`, `params` (named list with `type`/`default`), and `requires_stats` (character vector of dot-path stat checks, e.g., `"comparisons.enrichment"`).
    * **Block IDs:** `section_header`, `text_markdown`, `summary_qc`, `plot_qc_dist`, `plot_ridges`, `plot_ranking`, `plot_ecdf`, `plot_directionality`, `plot_score_hybrid`, `plot_volcano`, `plot_enrichment_bar`, `table_enrichment`, `plot_interval`, `plot_locus`, `plot_annotation_region`, `plot_annotation_tss`, `plot_annotation_custom`, `table_gene_impact`, `plot_gene_vs_background`, `plot_comparison`, `plot_prioritization`, `table_variant_data`, `gene_deep_dive`.
* **`AlphaVarReportSpec` S3 Class:**
    * Constructor: `new_report_spec(title, blocks)` (internal). Class vector: `c("AlphaVarReportSpec", "list")`.
    * Validator: `validate_report_spec(spec)` -- checks all `block_id` values exist in registry, params are lists.
    * Print method: `print.AlphaVarReportSpec()` -- shows block count and type summary.
* **Console API:**
    * `av_report_template_default()` -- Returns spec mirroring legacy `report_master.Rmd` structure.
    * `av_report_add_block(spec, block_id, params, title, position)` -- Inserts block at `position` or appends.
    * `av_report_remove_block(spec, position)` -- Removes block by integer index.
    * `av_report_save_template(spec, file)` -- Exports to YAML via `yaml::write_yaml()`.
    * `av_report_load_template(file)` -- Imports YAML, validates against registry, returns `AlphaVarReportSpec`.
* **Rendering Internals (non-exported):**
    * `.check_required_stats(obj, block_id, requires_stats)` -- Traverses dot-paths (e.g., `"comparisons.enrichment"` -> `obj$stats$comparisons[["enrichment"]]`). Aborts with `rlang::abort()` if missing.
    * `.render_block_rmd(block, block_index, registry)` -- Generates an Rmd text string for a single block (unique chunk labels via `block_index`).
    * `.build_function_call_code()`, `.build_enrichment_table_code()`, `.build_variant_table_code()`, `.build_gene_deep_dive_rmd()` -- Internal code generators for complex block types.

#### Legacy Report Template (`inst/rmd/report_master.Rmd`)
* **Status:** Preserved unchanged for backward compatibility.
* **Structure:**
    1. **Executive Summary (QC):** "Number of Entries" terminology, metadata table, QC distribution.
    2. **Global Genomic Context:** `av_plot_locus()` for top gene at the top.
    3. **Global Score Distributions:** ECDF + Directionality Plot (Loss/Gain) + Ridge Plot.
    4. **Gene Deep-Dive (Dynamic Loop):** Top N genes with local boxplots, ridge plots, highlighted volcano, variant tables.
    5. **Statistical Enrichment:** Fisher table + `av_plot_enrichment_bar()` (primary, TASK_17) + interactive volcano (secondary).
    6. **Gene Burden Analysis:** Top 20 bar chart + full table.
    7. **Interactive Variant Table:** Searchable DT with flexible columns.
    8. **Appendix: Filter History:** Breadcrumb table.
* **Section numbering:** Fixed section numbers (no conditional numbering).
* **Technical Features:**
    * Programmatic gene loop using `results='asis'` (not copy-pasted sections).
    * `theme_pub()` custom theme for consistent styling (delegates to `AlphaVaR:::av_theme_alpha()` as of TASK_15).
    * `top_n_genes` parameter (default 5) for modularity.

#### Modular Report Template (`inst/rmd/report_modular.Rmd`) — TASK_24
* **Params:** `obj` (AlphaVarSet), `spec` (AlphaVarReportSpec).
* **Reproducibility Header:** Active score type, data dimensions, filter history breadcrumbs, template info (block count + types), generation timestamp.
* **Block Rendering Loop:** Iterates over `spec$blocks`, calls `.check_required_stats()` (hard error on missing stats), then `.render_block_rmd()`, then `knitr::knit_child(text = ...)` for dynamic insertion.
* **Design Principle:** No auto-compute of statistics. If a block requires `comparisons.enrichment` and it is missing, the render aborts with a clear error message directing the user to call the appropriate `av_calc_*()` function.

### Example Data (`inst/extdata/`) 
* **`example_scores_adjusted.csv`:** 100-row dataset for vignettes and `@examples`.
    * 30 genes (neurodevelopmental: NPAS3, FOXP2, SHANK3, CHD8, etc.)
    * 4 modalities (ATAC-seq, H3K27ac, DNase-seq, H3K4me3)
    * Realistic score distribution (-0.78 to +0.85)
    * Valid genomic coordinates for `av_plot_locus()` compatibility.

### Vignette (`vignettes/AlphaVaR.Rmd`) 
* **Format:** `rmarkdown::html_vignette` with TOC.
* **Structure:**
    1. **Introduction:** What is AlphaGenome? Why AlphaVaR?
    2. **Quick Start:** 3-line workflow (`import` -> `explore`).
    3. **Detailed Workflow:** Import → QC → Enrichment → Visualization → Gene Burden → Locus.
    4. **Dynamic Exploration:** `av_subset()`, `av_get_top()`, breadcrumbs.
    5. **Reporting:** `av_create_report()`, `av_export_pdf()`.
    6. **Advanced Features:** Comparison and annotation (with `eval=FALSE` guards).
    7. **Session Info.**
* **Bioconductor Compliance:**
    * All chunks executable (uses `system.file()` for example data).
    * Heavy functions guarded with `eval=FALSE` or `\dontrun{}`.
    * No T/F shortcuts, safe sequences throughout.

### Utilities
* **`R/globals.R`**: 
    * Registers variable names (e.g., `variant_id`, `score`, `gene`, `raw_score`, `active_score`) used in non-standard evaluation (NSE) to prevent false positives ("no visible binding") during R CMD Check.
* **`R/99_utils.R`**: 
    * Central import hub (especially for the magrittr pipe `%>%` via `dplyr`) to ensure operators are available package-wide without namespace collisions.
    * `get_sc(obj)`: **(TASK_09)** Internal helper to retrieve the active score column name from `obj$meta$active_score`. Falls back to `"score"` for legacy objects or when not set.
    * `av_theme_alpha(base_size = 13, base_family = "sans", scale_factor = 1)`: **(TASK_15, TASK_16, TASK_21 Refactored)** Internal centralized ggplot2 theme for publication-quality plots (Nature Methods standard).
        * **Context-Aware Scaling (TASK_21):** Reads `sf <- getOption("av_scale_factor", default = scale_factor)`. When called inside `render_av_plot()`, the option is set automatically via `withr::with_options()` — no external `+ av_theme_alpha()` needed.
        * **Scaled Elements:** `base_size * sf`, margins scaled by `sf`, `panel.spacing = unit(4 + 4 * sf, "pt")` for responsive facet gaps.
        * **Typography:** All text forced to `#000000` (black), axis text = `base_size - 1`. `base_family = "sans"` ensures consistent cross-platform rendering.
        * **Title:** Bold face, `base_size + 2`.
        * **Grid:** Major gridlines in `#eeeeee`, minor grids removed (`element_blank()`).
        * **Legend:** Bottom position, horizontal layout.
        * **Usage:** Applied by ALL `av_plot_*` functions (not exported; internal only).

#### Context-Aware Scaling Engine (TASK_21)
*Solves the "Double-Theme Bug" from TASK_19 where external `+ av_theme_alpha(scale_factor=sf)` layered on top of internal theme calls crushed plots on small screens.*

* **Architecture Pattern:** "Context Pattern" — scale factor flows via R option (`av_scale_factor`), injected at render time by `withr::with_options()`. Plot functions are unaware of scaling; the theme reads it transparently.
* **`render_av_plot(output_id, expr, height = NULL)`:** Shiny render wrapper for ggplot2.
    * Captures caller environment via `parent.frame()` and expression via `substitute(expr)`.
    * Detects container width from `session$clientData$output_{id}_width`.
    * Computes `sf <- min(1, w / 1000)` (scale factor capped at 1.0).
    * Evaluates expression inside `withr::with_options(list(av_scale_factor = sf), { eval(expr_q, envir = caller_env) })`.
    * Renders at `res = 144` (ragg backend) for crisp output.
    * `height` parameter: integer (fixed px), function (reactive), or NULL (auto via `.av_estimate_height()`).
* **`render_av_plotly(output_id, expr)`:** Same pattern for plotly outputs. No height/res parameters (plotly handles its own sizing).
* **`.av_scaled_size(base)`:** `base * getOption("av_scale_factor", 1)`. Used in `geom_text()`, `annotate()`, and `ggrepel::geom_text_repel()` calls across all viz files to scale text proportionally.
* **`.av_estimate_height(obj, base_height, per_element, count_col)`:** Calculates dynamic render height from data dimensions (e.g., number of unique facets × per_element + base_height).
* **Dependency:** `withr` added to `Imports` in DESCRIPTION.
* **Files Modified:** `R/99_utils.R`, `R/06_viz_distribution.R`, `R/06_viz_enrichment.R`, `R/07_viz_genome.R`, `R/09_plots_annotation.R`, `inst/shiny/AlphaVaR/app.R`.
* **Legacy Code Removed from app.R (TASK_21):**
    * `container_width_raw`, `container_width`, `debounce`, `render_scale` reactive chain.
    * All `sf <- render_scale()` calls in render blocks.
    * All `+ av_theme_alpha(scale_factor = ...)` external theme additions.
    * All `renderPlot(..., res = 144)` → replaced by `render_av_plot()`.
    * `scale_factor = sf` argument from `av_plot_ecdf()` call.

#### Plotly-Bridge: Mathematical Axis Labels (TASK_26b)
*Solves the "Empty Axis" bug where R `expression()` labels (e.g., `expression(-log[10](p[adj]))`) render correctly in static PDF/PNG but are silently dropped by `plotly::ggplotly()`.*

* **`.av_axis_label_map`:** Internal (unexported) named list mapping `deparse()`-d R expression strings to their HTML equivalents.
    * Key example: `"-log[10](p[adj])"` → `"-log<sub>10</sub>(p<sub>adj</sub>)"`.
* **`av_finalize_plotly(p, tooltip = "text")`:** Bridge helper.
    * Converts ggplot `p` to plotly via `plotly::ggplotly(p, tooltip)`.
    * Inspects `p$labels$x` and `p$labels$y` — if `is.expression()`, uses `deparse(label[[1]])` to extract the key.
    * Looks up key in `.av_axis_label_map`; on match, overrides the axis title via `plotly::layout()` with HTML markup.
    * Returns the finalized plotly object.
* **Dual-Rendering Contract:**
    * **Static (PDF/Report):** Plot functions use `expression()` → LaTeX-quality math via R graphics device.
    * **Interactive (Shiny):** `av_finalize_plotly()` replaces expression labels with HTML subscripts.
* **Affected Plots:** `av_plot_volcano()` (Y-axis), `av_plot_enrichment_bar()` (X-axis), `av_plot_score_hybrid()` (TASK_PERF).
* **app.R Pattern:** `render_av_plotly("id", { av_finalize_plotly(av_plot_foo(obj)) })` — no HTML in app.R.

### UI Components (TASK_14, TASK_25)
* **`R/00_metadata.R`:**
    * `av_ui_plot_card(output_id, plot_id, ..., max_height = NULL)`: **(TASK_25)** Generates `bslib::card()` with popover help header.
        * **`max_height`:** Optional CSS value (e.g., `"550px"`) passed to `bslib::card(max_height = ...)`. Adds an internal scrollbar when content exceeds the limit — prevents "Empty Neighbor" syndrome where dynamically-sized cards push adjacent cards off-screen.

### Genomic Locus Visualization (TASK_26)
* **`.av_get_gene_coords(gene_name)`** (`R/07_viz_genome.R`): Internal helper (not exported, `@noRd`).
    * **Pipeline:** Symbol → Entrez ID (`AnnotationDbi::mapIds(org.Hs.eg.db)`) → GRanges (`GenomicFeatures::genes(TxDb.Hsapiens.UCSC.hg38.knownGene)`).
    * **Return:** `list(chrom, start, end)` on success, `NULL` on failure (missing packages, unknown gene).
    * **Safety:** `requireNamespace()` guard for all three Bioconductor packages; `tryCatch()` wraps entire lookup.
* **`av_plot_locus()` "Honest Subtitle"** (`R/07_viz_genome.R`):
    * Calls `.av_get_gene_coords()` to obtain biological gene boundaries.
    * **IF SUCCESS:** Subtitle = `"chr:start-end (N variants)"`, x-axis limits = gene coords ± 10% padding (min 1 kb).
    * **IF FAIL:** Subtitle = `"Gene Locus: [gene] (coordinates unavailable, N variants)"`, x-axis limits = variant range ± `flank_bp`.
* **Gene Leaderboard (DT)** (`app.R`):
    * `paging = FALSE`, `fixedHeader = TRUE`, `scrollY = "400px"` — all genes visible without pagination, synced header on scroll.

### Causal Prioritization Reactive Architecture (TASK_shiny_tab_prioritization)
*Two-stage reactive design separating heavy Bioconductor computation from fast scoring updates.*

* **`prioritization_base` (`reactiveVal`):** Caches the `AlphaVarSet` after Stage 1 (regulatory impact + pleiotropy + gene annotation). This is the "frozen" base for Stage 2 scoring. Decoupling it from `current_obj()` prevents the expensive pipeline from re-running on every slider change.
* **`tissue_enrichment_res` (`reactiveVal`):** Stores the enrichment tibble from `av_calc_enrichment(group_by = "biosample_name")`, computed on a **temporary copy** (`temp_obj`) and extracted directly — never written to the main `obj$stats`. This is the State Isolation Contract: tissue enrichment must not overwrite the global modality enrichment cached in `current_obj()`.
* **Staleness Invalidation:** Both `reactiveVal`s are set to `NULL` whenever the user's filter state changes (via `filter_trigger()`, `apply_filters`, or `reset_filters`), each with `priority = -1` to guarantee execution after the filter application logic. This prevents a scored result from a previous filter state from silently persisting.
* **`output$has_prioritization` guard:** A `reactive()` checking `"alphavar_index" %in% names(obj$stats$summary[["variant_id"]])`, surfaced via `outputOptions(..., suspendWhenHidden = FALSE)`. Required because `conditionalPanel` in the UI evaluates a JavaScript expression referencing a server-side output — `suspendWhenHidden = FALSE` keeps the reactive alive even when the panel is hidden.
* **Stage 2 debounce:** Expert-mode sliders are bundled into `prio_inputs_d <- shiny::debounce(reactive({...}), millis = 300)` to prevent `av_score_evidence()` from firing on every incremental slider tick.
    * **Expert Method Label (TASK_shiny_fixes):** Renamed from `"Expert (Heuristic Weights)"` → `"Custom Weights (Interactive)"` for clarity.
    * **Dynamic Expert Sliders (TASK_shiny_fixes):** The hardcoded 10-slider block was replaced with `renderUI("prio_expert_sliders")` that calls `av_get_weight_categories(current_obj())` to discover available categories from the data. Sliders are generated per-category with `min=0, max=2.0, step=0.05`. Input IDs follow the pattern `prio_w_{category_key}`. The `prio_inputs_d` reactive and Stage 2 `av_score_evidence()` call dynamically collect and build weight lists from whatever sliders exist.

### Shiny UX Infrastructure (TASK_shiny_fixes)
*Performance, feedback, and caching improvements to the Shiny app.*

* **`bslib::useBusyIndicators()`:** Added to the UI body (single line). Since the app uses `bslib::page_sidebar()`, this automatically provides pulse/spinner indicators on ALL recalculating outputs (plots, tables, plotly). No per-output wrapper needed. Replaces any need for `shinycssloaders`.
* **`shinyjs` Integration:** `shinyjs` added to `DESCRIPTION` Imports. `useShinyjs()` in UI. Used for:
    * `addClass("run_prioritization", "btn-success")` after successful pipeline completion — persistent green button as visual "done" signal.
    * `removeClass("run_prioritization", "btn-success")` at the start of the next pipeline run — clears the signal.
    * `@importFrom shinyjs useShinyjs addClass removeClass` in `R/11_shiny.R`.
* **Enrichment Cache (Score-Switch Optimization):**
    * **Problem:** `av_set_active_score()` clears ALL `$stats`. Switching scores required a full `av_calc_enrichment()` recompute (2-5s UI freeze).
    * **Solution:** `enrichment_cache <- reactiveValues(quantile = NULL, raw = NULL)` stores **complete pre-enriched `AlphaVarSet` objects** for each score type.
    * **`.populate_enrichment_cache(obj)`:** Server-side helper that computes enrichment for both score types and stores the full objects in the cache. Called on: initial preload, CSV upload, filter application, and score switch (fallback only).
    * **Score switch observer:** Reads from cache first. If cache hit, swaps the entire pre-enriched object in ~0ms. If cache miss (should not happen normally), falls back to synchronous compute.
    * **Cache invalidation:** Cache is repopulated on every filter change and upload — ensures cached objects always reflect the current filter state.
* **Notification Duration:** Prioritization pipeline completion notification increased to `duration = 8` (was default ~5) for better visibility.
* **Annotation Button (TASK_shiny_fixes):** `actionButton("run_annotation", "Annotate Variants", icon = icon("dna"))` added inside the Biological Landscape guard `conditionalPanel`. Server `observeEvent` wraps `av_annotate_genes()` in `withProgress()` + `tryCatch()`.

* **Core:** `dplyr`, `ggplot2`, `readr`, `rlang`, `stringr`, `tibble`, `tidyr`, `withr`
* **Viz & App:** `ggridges`, `ggrepel`, `plotly` (interactive hover & tooltips), `ragg` (high-res rendering), `shiny`, `shinyjs` (visual feedback — addClass/removeClass), `bslib` (Bootstrap 5 UI, native busy indicators)
* **Bioinformatics:**
    * *Imports:* `GenomicRanges`, `GenomicFeatures`, `IRanges`, `S4Vectors`, `methods`
    * *Suggests:* `TxDb.Hsapiens.UCSC.hg38.knownGene`, `rtracklayer` (for BED import), `org.Hs.eg.db` (for gene symbol resolution)
* **Reporting:** `rmarkdown`, `DT`, `pagedown` (for PDF export), `yaml` (for modular report template serialization, TASK_24)
* **Dev:** `testthat`, `devtools`, `roxygen2`, `lobstr` (memory profiling, Suggests)

## 6. Development Guidelines
1.  **Strict TDD:** Every new feature must have a corresponding test in `tests/testthat/`.
2.  **No Namespace Pollution:** Never use `library()` in functions. Use `package::function()` or `@importFrom`.
3.  **Stability:** The `AlphaVarSet` structure is the source of truth.
4.  **R CMD Check:** Must pass with 0 Errors, 0 Warnings. Notes acceptable only for "New submission".
5.  **Bioconductor Style (TASK_08):**
    * No `T`/`F` shortcuts - always `TRUE`/`FALSE`.
    * Safe sequences: `seq_along(x)` instead of `1:length(x)`.
    * Class checks: `inherits(x, "class")` instead of `class(x) == "class"`.
    * Every exported function needs `@return` and `@examples`.

```