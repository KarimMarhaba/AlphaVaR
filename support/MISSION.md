# MISSION: AlphaVaR

## 1. Strategy

### Vision
R package bridging Deep Learning (AlphaGenome) → Clinical Application (Neuropsychiatry/HARs).
**Masterpiece** for Dr. med. thesis: 100% robust, publication-ready, scientifically groundbreaking.

### Papers
1. **The Tool** – AlphaVaR: Making AlphaGenome accessible for non-bioinformaticians
2. **The Biology** – HAR analysis using AlphaGenome scores
3. **The Clinic** – Linking HAR-AlphaGenome insights to neuropsychiatric disorders

### Career Target
- Medical Master: Cambridge

---

## 2. Context: The AlphaGenome Engine
* **What it is:** A state-of-the-art Deep Learning model by **Google DeepMind** (published *Nature*, 2026) for sequence-based variant effect prediction.
* **Input:** It processes very long DNA sequences (up to 1 Megabase context) to capture distal regulatory interactions.
* **Mechanism:** Unlike older models, it unifies 11 different genomic modalities into a single framework. It predicts how a specific variant alters:
    * **Chromatin State:** DNA accessibility (ATAC/DNase), Histone modifications, and 3D Genome folding (Contact maps).
    * **Gene Regulation:** Transcription Factor binding, Splicing patterns, and Gene expression levels (CAGE/RNA-seq).
* **Output:** Massive CSV tables containing thousands of "tracks" per variant. It provides:
    * *Raw Scores:* The predicted physical change (e.g., log-fold change in expression).
    * *Quantile Scores:* The statistical rarity of this change compared to the rest of the genome.
* **The Challenge:** The raw output is high-dimensional, noisy, and difficult to interpret manually. **AlphaVaR** was built to solve this interpretation bottleneck.

## 3. AlphaVaR Capabilities (Feature Specification)
*A complete "Operating System" for AlphaGenome data, structured by analysis modules.*

### A. Core Foundation (The Engine)
* **Object-Oriented Design (`00_classes`):** Uses the S3 `AlphaVarSet` class to ensure data integrity, linking metadata, scores, and annotation slots in a single validated object.
* **Universal Import (`01_import`):** Robust ingestion of raw CSVs with automated column mapping, standardization of tissue names, and memory-efficient loading.
* **Dynamic Subsetting (`13_exploration`):** sophisticated "drill-down" engine (`av_subset`, `av_get_top`) allowing users to filter millions of rows by any attribute (Gene, Locus, Modality) while tracking filter history.
* **Export & Interoperability (`10_exports`):** Functions to export clean datasets, formatted tables for publications, or serialized objects for sharing between collaborators.

### B. Quality Control
* **Technical QC (`02_qc`):** Automated health checks for data distribution, identifying missing values, batch effects, or "saturation artifacts" (Ceiling Effect detection).

### C. Statistical Analytics
* **Enrichment Engine (`03_core_stats`):** A battery of statistical tests (Fisher’s Exact, Wilcoxon Rank-Sum) to determine if specific tissues, genes, or regions are significantly enriched for high-impact variants.
* **Group Comparison (`10_comparison`):** Differential analysis module to contrast two subsets (e.g., "Brain vs. Liver" or "Promoter vs. Enhancer") and identify driver features.
* **Gene Impact Analysis (`04_gene_analysis`):** Aggregates variant-level scores into gene-level indices to identify high-impact genes where functionally relevant variants cluster. Includes gene leaderboard with enrichment p-values (TASK_18).

### D. Genomic Annotation
* **Genomic Context (`05_annotation`):** Maps variants to their genomic coordinates (Promoters, Introns, Exons) using `TxDb` and `OrgDb` references.

### E. Advanced Visualization
* **Distributional Logic (`06_viz_distribution`):** Ridge plots and Box-Whisker plots (with jitter/stats) to visualize score spreads and identify outliers across tissues.
* **Enrichment Plots (`06_viz_enrichment`):** Volcano plots and Dot plots to visualize statistical significance versus effect size.
* **Locus Zoom (`07_viz_genome`):** "Manhattan-style" genomic tracks that plot variants along the chromosome, aligned with gene structures and regulatory domains.

### F. Interactive & Reporting Interface
* **The Dashboard (`11_shiny`):** A production-grade Shiny application featuring:
    * **Global Switcher:** Toggle between Quantile and Raw scores instantly.
    * **Deep Dive Tab:** Interactive filtering and plotting.
* **Automated Reporting (`09_report`):** A "One-Click" Report Builder that compiles the current analysis state into a fully reproducible PDF or HTML document for the thesis.

---

## 4. Roadmap

### Sprint 1: The Foundation (Core Integrity)
1. **Unify Score Extraction:** Finalize `av_get_scores()` and `get_sc()` to handle `raw` and `quantile` scores efficiently. [DONE]
2. **Namespace Discipline:** Implement `AnnotationDbi` logic in all `R/` functions for gene mapping (strictly avoiding `library()` calls). [DO_NOT]
3. **Terminology Standardization:** System-wide correction of "Entries" vs. "Variants" for scientific precision. [DONE]
4. **Statistical Engine Refactoring:** Decouple grouping and statistical logic into `R/av_group.R` and `R/av_stats.R`. [DONE]
5. **Performance Optimization:** Optimize memory management and loading times (vectorization over loops). [DONE]
6. **Architectural Audit:** AI-driven check of all core files against `ARCHITECTURE.md` and `MISSION.md`. [NEEDS_TEXT_PREPARATION]

### Sprint 2: The Interpretation Layer (Pouria’s Focus)
7. **Evidence Scoring System:** Implement `av_score_evidence()` combining AlphaGenome, TSS distance, and conservation scores. [DO_NOT]
8. **Tissue Enrichment:** Develop `av_enrich_tissue()` for automated track aggregation (supporting Cardio, Neuro, and Crohn's sets). [DONE]
9. **Causal Gene Prioritization:** Create weighted priority scores based on TSS distance and predicted impact. [DONE]
10. **Pleiotropy Index:** Implement variance-based metrics across tissues (Systemic vs. Specific impact). [DONE]
11. **Regulatory Impact Module:** Consensus-scoring to identify the most likely lead causal variant. [DONE]
12. **Model Compatibility:** Validate `av_*` functions across various AlphaGenome scoring models and track versions. [NEEDS_EXAMPLE_DATASETS]

### Sprint 3: UI/UX & Reporting (The Facade)
13. **Reactive Calculation Logic:** Implement on-the-fly calculation vs. placeholders for missing results in Shiny/Reports. [TO_DO]
14. **Grouping Integration:** Expose the refactored statistical engine in the Shiny UI and Reports. [DONE]
15. **Oxford-Standard Reporting:** Overhaul the General Report Template for a high-impact aesthetic. [DONE]
16. **Modular Report Builder:** Enable user-defined selection of analysis modules in the Shiny interface. [DONE]
17. **Interactive Visualization:** Convert all static plots to `plotly` or `highcharter`. [IN_PROGRESS — ECDF, Volcano, Enrichment Bar, Score Hybrid, Directionality, Ridges, Boxplot, Gene vs BG now plotly in Shiny]
18. **Genomic Locus Optimization:** Compact design for Locus View including gene information on hover. [POSSIBLE]
19. **Hybrid Plot Validation:** Fix X-axis saturation logic in `av_plot_comparison()` to ensure accuracy. [DONE]
20. **Comparative Validation View:** Integrate external scores (PhyloP/CADD) in Shiny and Reports. [DO_NOT]
21. **Dashboard Polish:** Add tooltips and functional triggers to header buttons. [POSSIBLE]
22. **User Support System:** Integrate Help Tab, and a Bug Reporting button. [POSSIBLE]

### Sprint 4: Scientific Launch
23. **Documentation:** Generate a comprehensive `pkgdown` site for the R package. 
24. **AI-Assisted Interpretation:** Integrate experimental LLM-based plot and results analysis. [DO_NOT]
25. **Data Infrastructure:** Create `inst/extdata` sample sets and run final simulations for CAD, Schizophrenia, and Crohn’s disease.
26. **Manuscript 1.0:** Draft the primary publication focusing on the tool and interpretation layer.
---


## 5. Decision Log (Scientific & Strategic)
*Only critical scientific or architectural decisions. Implementation details are omitted.*

* **2026-03-30: Shiny App Fixes — UX, Performance & Plotly Migration (TASK_shiny_fixes)**
    * *Decision 1:* Used `bslib::useBusyIndicators()` (native bslib approach) instead of `shinycssloaders`.
    * *Reason:* The app already uses `bslib::page_sidebar()`. A single-line addition provides automatic pulse/spinner indicators for ALL recalculating outputs. Zero new dependencies, zero per-output wrapping. `shinycssloaders` would add a dependency for functionality that bslib provides natively.
    * *Decision 2:* Enrichment cache stores **complete pre-enriched `AlphaVarSet` objects** per score type (not just enrichment tibbles).
    * *Reason:* `av_set_active_score()` clears ALL `$stats` (by design — prevents stale statistics). Caching only the enrichment tibble would require reconstructing the stats slot. Caching the full object allows instant swap on score switch (~0ms vs 2-5s).
    * *Decision 3:* Expert mode sliders made fully data-driven via `av_get_weight_categories(obj)` + `renderUI()` instead of hardcoded `sliderInput` blocks.
    * *Reason:* Different AlphaGenome CSVs may have different region types, modalities, and biosample types. Hardcoded sliders would show irrelevant categories or miss new ones. The data-driven approach inspects `obj$data` columns and generates sliders only for categories actually present. Unknown categories receive a default weight of 0.5.
    * *Decision 4:* Converted 4 static plots to plotly (`dashboard_directionality`, `ridge_plot`, `bp_plot`, `gene_vs_bg_plot`) while keeping error handlers consistent (using `plotly::plotly_empty() |> plotly::layout()` instead of `plot.new(); text()`).
    * *Reason:* Interactive hover tooltips significantly improve exploration for the directionality histogram (faceted — users need per-bar details), ridge plot (density overlaps), boxplot (outlier identification), and gene vs background (density comparison). The `plotly_empty()` error handler pattern ensures error messages render correctly in plotly outputs (base R `plot.new()` would fail silently in a `plotlyOutput` container).
    * *Decision 5:* Added `shinyjs` as a new dependency for `addClass`/`removeClass` on the prioritization button.
    * *Reason:* Native Shiny has no mechanism to toggle CSS classes on existing elements. `shinyjs` is a lightweight dependency (already widely used in the Shiny ecosystem) that enables persistent visual feedback (green "btn-success" class) after pipeline completion — a feature users explicitly requested.

* **2026-03-28: Modular Report Builder -- Phase B Shiny UI (TASK_24)**
    * *Decision 1:* Used `renderUI` + Observer Garbage Collection instead of `insertUI`/`removeUI` or the `sortable` package.
    * *Reason:* `renderUI` guarantees DOM-state consistency -- the entire block list is re-rendered from `current_spec()` on every mutation. `insertUI`/`removeUI` would require complex state tracking and orphaned observer cleanup. `sortable` adds a JS dependency and cannot be tested with `testServer`.
    * *Decision 2:* `testServer()` cannot be used with the `renderUI` + dynamic observer pattern (causes infinite reactive invalidation loop). All tests written as pure function unit tests instead.
    * *Reason:* `testServer` drives reactive graphs synchronously. When `renderUI` reads `current_spec()` and creates observers that write to `current_spec()`, the synchronous flush creates an infinite loop. Pure function tests cover 100% of the mutation logic without this issue.
    * *Decision 3:* `av_server_report_builder()` called directly in the main server function (no `moduleServer()`).
    * *Reason:* The existing `app.R` (2300+ lines) uses zero modules. Introducing `moduleServer` for one tab while 6 others remain monolithic creates architectural inconsistency. Direct function call with `input`/`output`/`session` pass-through is consistent with the existing pattern.

* **2026-03-28: Modular Report Builder -- Phase A Backend Engine (TASK_24)**
    * *Decision 1:* Introduced a Block Registry pattern (`av_report_registry()`) as a central declarative schema for all report blocks, rather than hardcoding block behavior into the Rmd template.
    * *Reason:* A registry enables validation, introspection, and future UI generation (Phase B) from a single source of truth. Adding new block types requires only a registry entry, not Rmd template modification.
    * *Decision 2:* Hard error on missing stats in the modular engine (no auto-compute), unlike the legacy engine which auto-calls `av_calc_enrichment()`.
    * *Reason:* Auto-compute in a modular context is dangerous -- the user may have customized their block order and the auto-compute would silently use default parameters. Explicit is better than implicit for reproducible science. The error message directs the user to the exact `av_*()` function they need to call.
    * *Decision 3:* `AlphaVarReportSpec` implemented as an S3 class (plain list with class attribute) rather than S4/R6.
    * *Reason:* Consistent with the existing `AlphaVarSet` S3 pattern. YAML serialization is trivial for plain lists. S4 would add unnecessary complexity for a declarative spec object with no mutable state.
    * *Decision 4:* `yaml` package added to Imports for template serialization.
    * *Reason:* YAML is human-readable and diff-friendly (unlike RDS), enabling version control of report templates. The `yaml` package is lightweight and has no transitive dependencies.
    * *Decision 5:* Legacy `report_master.Rmd` and `av_create_report(custom_template = NULL)` behavior preserved unchanged.
    * *Reason:* Zero breaking changes. Existing user scripts, vignettes, and Shiny report download all continue working. The modular engine activates only when explicitly invoked via `AlphaVarReportSpec` or `.yaml` file.

* **2026-03-27: Dual-Method AlphaVaR Index (TASK_6_pillar)**
    * *Decision 1:* Introduced `method = c("simple", "expert")` parameter to `av_score_evidence()` instead of a single formula.
    * *Reason:* The two use cases have fundamentally different requirements: publications demand a reproducible data-driven formula with no subjective weights ("simple"), while Shiny exploration benefits from user-tunable heuristic weights for hypothesis generation ("expert"). A single formula would force either scientific compromise or UI complexity.
    * *Decision 2:* Simple mode formula: `max_abs_score × (n_sig_tracks / n_tracks) × decay_factor`.
    * *Reason:* `confidence_modifier = n_sig_tracks / n_tracks` is a pure data-driven signal-to-noise ratio. A variant that triggers 9,000 / 10,000 tracks at threshold is more robustly causal than one triggering 1 / 1 track. No heuristic assumptions. Publication-defensible.
    * *Decision 3:* Expert mode applies weights in a specific hierarchy: Tier 1 uses only `region_weight` (modality/biosample = `NA_real_`); Tier 2 uses all three (`region_weight × modality_weight × biosample_weight × decay_factor`).
    * *Reason:* For Tier 1 variants, direct gene evidence supersedes modality/biosample considerations — the molecular signal is unambiguous. Applying modality/biosample weights to Tier 1 would artificially discount strong signals based on context rather than evidence quality.
    * *Decision 4:* Weights keyed with underscore-formatted biosample_type strings (e.g., `"primary_cell"`, not `"primary cell"`).
    * *Reason:* `biosample_type` is stored as a factor with underscore-formatted levels (per TASK_PERF in-memory compression). Using space-formatted keys would cause 100% cache-misses, falling through to the `"default"` weight for every lookup.
    * *Decision 5:* Transparency columns stored per-method: `confidence_modifier` (simple only), `weight_region`/`weight_modality`/`weight_biosample` (expert only).
    * *Reason:* Storing the weight decomposition enables downstream debugging and future ML calibration (e.g., "which weight had the most influence on ranking?"). Method-exclusivity prevents column confusion when users switch methods and compare summaries.

* **2026-03-26: Pleiotropy Index & Tissue Mapping (TASK_pleiotropy_and_tissue_mapping)**
    * *Decision 1:* Used private `dplyr` aggregation inside `av_calc_pleiotropy()` instead of calling `av_summarize(group_by = c("variant_id", "biosample_name"))`.
    * *Reason:* `av_summarize()` accepts only a single `group_by` string. Extending it to multi-column grouping would add complexity for a niche use case. The intermediate tissue aggregation is a private implementation detail, not a reusable summary. Additionally, the metric used (`max(abs(score))`) is a bypass-class metric where `balance_by` is meaningless.
    * *Decision 2:* Pleiotropy Index defined as `CV = sd(tissue_scores) / mean(tissue_scores)`. Single-tissue variants return `NA_real_`.
    * *Reason:* CV is the standard statistical measure for relative variability, directly interpretable by clinicians. `NA` for single-tissue is mathematically correct (undefined variability) — setting to `0` would falsely imply "perfectly systemic." High CV = tissue-specific; Low CV = systemic/pleiotropic.
    * *Decision 3:* Results appended to existing `obj$stats$summary[["variant_id"]]` via `left_join`, not stored in a separate slot.
    * *Reason:* The variant summary table is the single source of truth for variant-level metrics. Fragmenting into separate slots would force downstream consumers (Shiny, reports) to join multiple tables. The `left_join` pattern preserves the flat, query-friendly tibble contract.

* **2026-03-26: Prioritization Engine — av_summarize (TASK_regulatory_impact)**
    * *Decision 1:* Implemented `av_summarize()` as a generic backend engine (not coupled to `variant_id` or `modality`) with an optional `balance_by` two-step weighted aggregation.
    * *Reason:* Real AlphaGenome data has severe track-imbalance — CHIP_HISTONE has ~15,000 tracks vs CAGE ~500. A naive mean over all tracks is dominated by whichever modality has the most tracks, not by biological signal strength. The two-step aggregation (mean within each balance category → mean across categories) gives each modality equal voice, matching the biological intent.
    * *Decision 2:* `max_abs_score`, `n_sig_tracks`, and `lead_category` bypass `balance_by` smoothing and always reflect absolute raw-track values.
    * *Reason:* These metrics answer "what is the single strongest signal?" — a question that must not be smoothed. The maximum is a global property; balancing would lower it artificially. `n_sig_tracks` is a raw count for clinical reporting (e.g., "9,488 tracks exceed the 95th percentile").
    * *Decision 3:* Did NOT refactor `av_aggregate_genes()`. New engine lives in `R/15_prioritization.R`.
    * *Reason:* `av_aggregate_genes()` serves a different biological purpose (gene-level absolute burden). Refactoring it would break `av_gene_impact_summary()`, `av_get_top()` return schema, and existing downstream API.
    * *Decision 4:* `lead_category` extracted via `slice_max()` and cast to `as.character()`.
    * *Reason:* `modality` is a factor column (TASK_PERF in-memory compression). During grouped extraction, factor levels can lose their mapping. Explicit `as.character()` ensures predictable string output regardless of factor encoding.
    * *Decision 5:* `direction_consistency` gracefully returns `NA` when `raw_score` is absent.
    * *Reason:* Not all AlphaGenome exports include raw scores. Hard failure would break pipelines for users with quantile-only data. The `NA` fallback allows downstream consumers to `filter(!is.na(direction_consistency))` for directional analyses.

* **2026-03-26: Group Comparison Interactive Drill-Down (TASK_phase_b)**
    * *Decision 1:* Drill-down via DT row click → inline boxplot rendered with `render_av_plot()`, using direct base R data filtering (not `av_subset()`) for the plot subset.
    * *Reason:* `av_subset()` triggers NSE evaluation and filter history mutation — inappropriate for transient UI drill-downs that should not alter the analysis state. Direct `dplyr::filter()` on a temporary copy keeps the reactive graph clean.
    * *Decision 2:* Intersection mode displays shared items in a single green card + per-group unique items in individual cards via `bslib::layout_column_wrap()`.
    * *Reason:* The visual distinction between "globally shared" and "group-unique" items is the core scientific insight of set-theoretic analysis. Color-coding (green = shared) provides immediate biological interpretability.
    * *Decision 3:* `comp_main_content` as a `renderUI` router switching between DT+drill-down (pairwise/reference) and card-grid (intersection) views.
    * *Reason:* The three comparison modes have fundamentally different output types (tabular vs. set-theoretic). A single output area that switches layout via `renderUI` is cleaner than three hidden/shown output blocks.
    * *Decision 4:* `current_intersection_res` as a standalone `reactiveVal` (not embedded in `$stats`).
    * *Reason:* Intersection results are ephemeral UI state, not persistent analysis output. Storing them in `$stats` would pollute the data object with transient display metadata.

* **2026-03-25: Group Comparison UI (TASK_grouping_ui Phase A)**
    * *Decision 1:* Renamed "Deep Dive" tab → "Single-Group Enrichment" and created a new "Group Comparison" tab (Tab 9).
    * *Reason:* "Deep Dive" conflated two distinct analytical paradigms: single-group enrichment (Fisher's test — "Is this group enriched?") and multi-group comparison (Wilcoxon/KW — "Do these groups differ?"). Splitting them clarifies the statistical intent for the user.
    * *Decision 2:* Three-mode architecture (Pairwise / Reference / Intersection) via `selectInput` in sidebar.
    * *Reason:* Each mode answers a distinct biological question: (1) all-vs-all systematic screen, (2) targeted enrichment against a neutral baseline, (3) shared high-impact features across groups. A unified tab with mode switching avoids tab proliferation while maintaining clear intent.
    * *Decision 3:* Added `score_col` to `params` in `av_compare_groups()` and `av_compare_against_reference()`.
    * *Reason:* The active score column (`get_sc(obj)`) can change between quantile and raw mode. Without recording which score was used, stored comparison results are ambiguous — a reviewer cannot determine if effect sizes reflect quantile or raw magnitudes.
    * *Decision 4:* Staleness warning UI pattern — detect when `group_by`/`compare_by` inputs diverge from stored `params` and display alert.
    * *Reason:* Users frequently adjust dropdowns without re-running the analysis. Without explicit staleness detection, the DT table silently shows results for a previous configuration — a reproducibility hazard.

* **2026-03-25: Clean Sweep Stats Refactoring (TASK_correct_3_10)**
    * *Decision 1:* Created `R/utils_stats.R` with 4 centralized helpers (`.safe_wilcox`, `.calc_rank_biserial`, `.p_to_stars`, `.empty_comparison_tidy`) shared by `R/03_core_stats.R` and `R/10_comparison.R`.
    * *Reason:* Both files had independent, slightly divergent implementations of Wilcoxon testing and rank-biserial calculation. Duplication violated DRY and risked inconsistent p-values between enrichment and comparison outputs. Centralization ensures identical statistical behavior.
    * *Decision 2:* Migrated enrichment storage from `$stats$enrichment` → `$stats$comparisons[["enrichment"]]`.
    * *Reason:* The old `$stats$enrichment` path was a legacy artifact from before the `$stats$comparisons` named-list architecture (TASK_GROUP_REFACTOR). Unifying all statistical results under `$stats$comparisons` simplifies downstream consumers — they no longer need to check two different paths. 7+ downstream files (viz, gene, report, shiny, vignette) were patched.
    * *Decision 3:* Added `abs_score` parameter to `av_calc_enrichment()`.
    * *Reason:* The enrichment engine always used `abs(score) >= threshold`, ignoring directionality. For directional analyses (e.g., gain-of-function enrichment), users need the option to use signed scores directly. Consistent with `av_compare_groups(abs_score = ...)`.
    * *Decision 4:* Removed 4 redundant helper functions from `R/10_comparison.R` (moved to `R/utils_stats.R`). Fixed Kruskal-Wallis formula to use correct `score ~ group` specification.
    * *Reason:* The KW formula had an incorrect variable reference in edge cases. Consolidating helpers made the bug visible and fixable in one place.

* **2026-03-26: Cohort Builder Module (TASK_cohort_builder)**
    * *Decision 1:* Introduced `av_tag_cohort(obj, filtered_obj, cohort_name, col_name, bg_label, scope)` as a new export in `R/10_comparison.R`.
    * *Reason:* Users need to define complex multi-filter groups (e.g., "ATAC > 0.8 AND RNAseq > 0.9") for differential analysis. The existing `av_compare_groups()` only works on existing columns — it cannot compose groups defined by multi-step filtering chains. `av_tag_cohort()` bridges this gap by materialising the result of any filter chain into a persistent column.
    * *Decision 2:* Two-scope architecture: `scope = "variants"` (tags all rows for matched `variant_id`s via `%in%`) vs. `scope = "rows"` (tags only exact rows via composite key `dplyr::semi_join`).
    * *Reason:* The `$data` tibble is long-format — one row per variant–modality. `scope = "variants"` supports the common case of defining variant-level groups regardless of modality. `scope = "rows"` supports genuine modality-specific labelling (e.g., "High ATAC only"), which is essential for cross-modality differential analysis.
    * *Decision 3:* Overwrite count tracked via `attr(result, "cohort_overwrite_count")` (integer).
    * *Reason:* Silent reassignment of rows from one cohort to another is a data integrity risk. The attribute surfaces this to the user (and Shiny server) without adding noise to `$meta` or `$stats`.
    * *Decision 4:* `$stats` is cleared on every `av_tag_cohort()` call.
    * *Reason:* Any stored comparison result is now stale — the group structure of the data has changed. Consistent with `av_subset()` / `av_get_top()` behavior.
    * *Decision 5:* Shiny rehydration via `filter_trigger <- reactiveVal(0)` (increment pattern) rather than direct mutation of `current_obj()`.
    * *Reason:* `av_tag_cohort()` modifies `original_obj()` (the unfiltered base). The existing filter chain must be re-applied on top. Incrementing a `reactiveVal` triggers the existing `observeEvent(filter_trigger())` handler cleanly, without duplicating the filter application logic.

* **2026-03-25: Group Comparison Refactor (TASK_GROUP_REFACTOR)**
    * *Decision 1:* `global_p` set to `NA_real_` for 2-group comparisons (was: min of unadjusted p-values).
    * *Reason:* There is no valid omnibus concept for a 2-group Wilcoxon test. The old approach fabricated a "global p" by taking min of individual item p-values, which is not a legitimate statistical summary. Reviewers would correctly flag this as p-hacking.
    * *Decision 2:* Scoped comparison parameters inside `comp_entry$params` instead of global `obj$stats$comparison_params`.
    * *Reason:* The old global path was overwritten on every call to `av_compare_groups()`, silently destroying metadata of previous comparisons. Scoping ensures each comparison entry is self-contained — critical when running multiple comparisons (e.g., by tissue AND by modality).
    * *Decision 3:* Per-item `epsilon_sq` in `results_tidy` instead of global `median(epsilon_squared)`.
    * *Reason:* Median of epsilon-squared values across items is statistically meaningless — each ε² measures within-item variance explained, and aggregating across heterogeneous items has no valid interpretation. Per-item values let the user inspect and filter correctly.
    * *Decision 4:* Created `av_compare_against_reference()` for Many-to-One testing.
    * *Reason:* When the biological question targets enrichment relative to a neutral baseline (e.g., intergenic), testing all k(k−1)/2 pairs inflates the multiple testing burden. Many-to-One tests only k−1 comparisons per item, maximizing power under BH correction.
    * *Decision 5:* Added `rlang::warn()` in `av_recode_groups()` for unmatched values set to NA.
    * *Reason:* Silent NA coercion is a data integrity risk. Users must be explicitly informed when their mapping is incomplete.
    * *Decision 6:* Pre-split data via `split()` and functional return pattern (no `<<-`).
    * *Reason:* Superassignment (`<<-`) mutates enclosing environments and is inherently thread-unsafe. Pre-splitting reduces inner-loop subsetting from O(N×M) to O(N). Both changes improve robustness for concurrent/future parallel execution.
* **2026-02-17: Context-Aware Scaling Engine (TASK_21/22/24/25)**
    * *Decision 1:* Replaced TASK_19's "external theme" approach with a "Context Pattern" — scale factor injected as an R option (`av_scale_factor`) via `withr::with_options()` at render time. Plot functions remain unaware of scaling.
    * *Reason:* TASK_15 added `av_theme_alpha()` internally to all `av_plot_*()`. TASK_19 added external `+ av_theme_alpha(scale_factor=sf)` in app.R on top → **Double-Theme Bug**. Two theme layers + res=144 = crushed canvas on laptops. The Context Pattern eliminates this class of bugs: theme reads the option transparently, no external theme additions possible.
    * *Decision 2:* Created `render_av_plot()` / `render_av_plotly()` wrappers using `substitute()` + `parent.frame()` + `withr::with_options()` to capture and evaluate plot expressions with scaling context.
    * *Reason:* `substitute()` + `parent.frame()` is the standard R pattern for non-standard evaluation wrappers. It allows app.R to write `render_av_plot("id", av_plot_foo(obj))` naturally — the expression is captured unevaluated and executed inside the scaled context.
    * *Decision 3:* Introduced `.av_scaled_size(base)` helper for all `geom_text()`, `annotate()`, and `ggrepel::geom_text_repel()` size arguments across all viz files.
    * *Reason:* Font sizes in geom layers are independent of `theme()` base_size. Without `.av_scaled_size()`, text annotations remain at fixed size even as the rest of the plot scales down — creating illegible overlapping labels on small screens.
    * *Decision 4:* Added `max_height` parameter to `av_ui_plot_card()` (default NULL, set to `"550px"` for directionality).
    * *Reason:* Dynamic render heights (`height = "auto"`) cause "Empty Neighbor" syndrome — a tall card pushes adjacent cards off-screen. `max_height` with internal scrollbar keeps the layout stable.
    * *Rejected Alternative:* DPI-based scaling (lowering `res` for small screens). Rejected because it produces blurry text — the correct approach is to scale font sizes and margins while keeping DPI constant at 144.
* **2026-02-16: Gene Impact Refactor & Genomic View Dashboard (TASK_18)**
    * *Decision 1:* Renamed all "Burden" terminology → "Impact" throughout the package (code, docs, Shiny, reports).
    * *Reason:* Supervisor feedback — "Burden" conflicts with established rare-variant burden tests (SKAT, CAST) in statistical genetics. "Impact" is neutral and accurately describes what the scores represent.
    * *Decision 2:* Created `av_gene_impact_summary()` as a NEW wrapper function (not modifying `av_aggregate_genes()`).
    * *Reason:* Composability > modification. `av_aggregate_genes()` remains a pure aggregation primitive. The new wrapper joins it with `av_calc_enrichment(group_by = "gene")` without mutating the original object (no-mutation guarantee via temporary copy).
    * *Decision 3:* Created `av_plot_gene_vs_background()` as a 2-group density overlay (not reusing `av_plot_ridges()`).
    * *Reason:* A ridge plot is optimized for N-group comparison; a 2-group density overlay (foreground + gray background) is the correct idiom for single-gene vs. locus comparison. Annotated p-value directly in the plot area.
    * *Decision 4:* Redesigned Shiny "Genomic View" tab from single locus plot → 3-panel dashboard (leaderboard DT + locus plot + gene vs background density).
    * *Reason:* Supervisor's key feedback — "no way to know which gene has highest quantile scores." The DT leaderboard (sorted by `max_quantile`) with click-sync to the gene selector directly addresses this.
* **2026-02-15: Plot Help System (TASK_14)**
    * *Decision:* Central metadata registry (`av_plot_info`) as Single Source of Truth for all plot descriptions and interpretation guides. Consumed by Shiny popovers (`av_ui_plot_card`) and R documentation (`@eval` Roxygen tag) simultaneously.
    * *Reason:* Avoids duplication of help text across app.R, Roxygen headers, and reports. Ensures that the Shiny popover and `?av_plot_volcano` show identical interpretation guidance.
    * *Rejected Alternatives:* `\Sexpr` (chicken-and-egg problem, CRAN-incompatible), SYNC-markers (fragile, manual process). `@eval` is evaluated at `devtools::document()` time via `pkgload::load_all()` — no runtime overhead.
* **2026-02-15: High-Resolution Annotation Refactoring (TASK_13)**
    * *Decision 1:* Expanded `region_type` from 3-level (`promoter`, `gene_body`, `intergenic`) to 6-level hierarchical classification (`cds` > `5utr` > `3utr` > `intron` > `promoter` > `intergenic`).
    * *Reason:* `gene_body` is too coarse for publication. A variant in a coding exon (CDS) has fundamentally different functional impact than one in an intron. Fine-grained classification enables precise variant prioritization.
    * *Decision 2:* Added `gene_symbol` column via `org.Hs.eg.db` Entrez→HGNC mapping with graceful fallback.
    * *Reason:* Entrez IDs are opaque to clinicians. HGNC symbols (e.g., "FOXP2") are the standard in clinical reporting. Keeping `nearest_gene` as Entrez ID preserves `clusterProfiler` compatibility.
    * *Decision 3:* TSS distance now calculated from exact 1-bp TSS coordinate with strand awareness (+ strand: start, - strand: end).
    * *Reason:* Previous implementation measured distance to the promoter *region*, not the TSS *point*. For minus-strand genes, the old approach could be off by the entire gene length.
    * *Breaking Change:* `region_type` value `"gene_body"` no longer exists. Updated `av_recode_groups()` example accordingly. Downstream code referencing `"gene_body"` must use `"intron"`, `"cds"`, `"5utr"`, or `"3utr"`.
* **2026-02-15: Viz Consistency Refactor**
    * *Decision:* Moved Wilcoxon from `av_plot_prioritization()` (viz file) to `.compute_region_comparison()` (R/10_comparison.R). Stats cached in `$stats$region_comparisons[[region_col]]`, auto-computed on first call.
    * *Reason:* Coding standard requires no calculation logic in viz functions. All other plot functions (`av_plot_volcano`, `av_plot_comparison`, `av_plot_mechanism`) read from `$stats` — `av_plot_prioritization` was the only exception.
* **2026-02-14: Annotation Refactoring & Effect Sizes (TASK_REFACTOR_05)**
    * *Decision 1:* Deleted `av_calc_region_enrichment()` — region enrichment is now handled by `.compute_region_comparison()` in `R/10_comparison.R` (the Statistical Brain). `av_plot_prioritization()` reads from `$stats$region_comparisons`.
    * *Reason:* Eliminates redundant statistical logic scattered across modules. Single source of truth for all group comparisons.
    * *Decision 2:* Added Rank-Biserial Correlation (r) and Epsilon-squared (ε²) as effect sizes to `av_compare_groups()`.
    * *Reason:* P-values alone are insufficient for large-N genomic data (everything becomes "significant"). Effect sizes quantify practical importance.
    * *Decision 3:* Added `av_recode_groups()` for mapping N categories → 2 groups.
    * *Reason:* Real datasets have 5+ biosample types but biological questions often require binary comparisons (in_vivo vs in_vitro).
* **2026-02-14: Multi-Group Statistical Engine (TASK_REFACTOR_COMPARISON)**
    * *Decision:* Kruskal-Wallis omnibus test + pairwise Wilcoxon post-hoc for N > 2 groups. Auto-dispatch to plain Wilcoxon for N = 2.
    * *Reason:* Binary comparisons are insufficient for real-world genomic datasets (e.g., 5 biosample types, 11 modalities). Kruskal-Wallis is the standard non-parametric omnibus test for ranked data. BH correction across ALL pairwise tests ensures Type I error control.
    * *Structural Change:* `$stats$comparison` (flat tibble) → `$stats$comparisons[[name]]` (nested named list). Enables storing multiple comparisons simultaneously (e.g., by biosample AND by modality).
* **2026-02-08: Hybrid Scoring Strategy**
    * *Decision:* We strictly use BOTH `quantile_score` (rank) and `raw_score` (magnitude).
    * *Reason:* Deep Learning scores often saturate at the top end (Quantile > 0.99). Relying only on ranks hides the true physical impact of extreme variants. The "Saturation Plot" was introduced to monitor this.
* **2026-02-07: Statistical Rigor**
    * *Decision:* Default to Benjamini-Hochberg (FDR) for all enrichment P-values.
    * *Reason:* We test thousands of tissue/variant combinations. Uncorrected P-values would lead to massive Type I errors.
* **2026-02-05: Strict Separation of Concerns**
    * *Decision:* The Shiny App (`app.R`) must contain NO calculation logic. It may only call `av_*` functions from the package.
    * *Reason:* Ensures that the interactive analysis is mathematically identical to the static report/console analysis. Critical for reproducibility.
```