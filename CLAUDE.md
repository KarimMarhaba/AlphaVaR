# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

```r
# Load all functions (use after any R/ file edit, before testing)
devtools::load_all()

# Run all tests
devtools::test()

# Run a single test file
devtools::test(filter = "stats")        # runs test_stats.R
devtools::test(filter = "comparison")   # runs test_comparison.R

# Package check (must pass 0 Errors, 0 Warnings)
devtools::check()

# Rebuild documentation (after @param/@return/@export changes)
devtools::document()

# Launch the Shiny app interactively
devtools::load_all(); av_run_shiny()

# One-liner: import CSV and open Shiny
devtools::load_all(); av_explore("path/to/scores.csv")
```

```bash
# Full verification (test suite + R CMD check, ~15 min) — the one command that
# replaces the devtools::test/check steps removed from the pre-commit hook.
# Exit 0 = green, 1 = tests red, 2 = check errors, 3 = check warnings.
tools/check_full.sh          # both stages
tools/check_full.sh --tests  # test suite only (~4 min)
tools/check_full.sh --check  # R CMD check only (~11 min)
```

Run `tools/check_full.sh` before pushing and before any release. The pre-commit
hook no longer runs these; it only covers the fast checks (README sync, lintr as
a warning, AI patterns, roxygen sync, package size). Measured after the change:
0.03 s for a commit without R files, 28 s for a commit with one.

An optional pre-push safety net exists but is deliberately not installed:
`tools/hooks/pre-push` runs the test suite before a push and refuses a red one.
Install with `cp tools/hooks/pre-push .git/hooks/pre-push && chmod +x .git/hooks/pre-push`.

Two hook details worth knowing: step 3 runs `devtools::document()` and stages the
regenerated `man/`+`NAMESPACE` into the same commit instead of rejecting it, so a
roxygen drift never blocks; and `AV_FULL=1 git commit ...` runs
`tools/check_full.sh` as part of that one commit when you do want the long check.

## Project Context

AlphaVaR is an R package for a Dr. med. thesis targeting high-impact publication (three planned papers: the tool, HAR biology, clinical neuropsychiatric application). Publication quality is non-negotiable — every function must be scientifically defensible.

**AlphaGenome** (Google DeepMind, *Nature* 2026) predicts variant effects across 11 genomic modalities (ATAC, DNase, H3K marks, CAGE, splicing, contact maps) at single-base resolution. It outputs massive CSVs with thousands of tracks per variant: `raw_score` (physical change, directional) and `quantile_score` (statistical rarity). AlphaVaR transforms these into biological insights.

Real AlphaGenome CSVs always have the same column schema. Example data is at `inst/extdata/`.

## Architecture

### The Central Object: `AlphaVarSet` (S3)

All functions follow the same contract: accept an `AlphaVarSet`, return an updated one. Never modify in place.

```
obj$data   — tibble of variant scores + all original CSV columns
obj$stats  — named list of computed results (cleared on data change; see below)
obj$meta   — metadata (filename, filter_history, active_score)
```

The active score column is retrieved via `get_sc(obj)` — never hardcode `"score"`.

### `$stats` Storage Paths

Canonical write locations for every analysis function. Downstream plots and reports read from these paths.

| Path | Writer |
|---|---|
| `$stats$comparisons[[key]]` | `av_calc_enrichment(key = "enrichment")` (Fisher one-vs-rest). The key defaults to `enrichment`; a second enrichment over another column (e.g. `group_by = "biosample_name"`) needs its own key, otherwise it overwrites the first. `av_plot_enrichment(key =)` and the report blocks address the slot through the same argument |
| `$stats$comparisons[[<name>]]` | `av_compare_groups()`, `av_compare_against_reference()` (item-stratified pairwise/reference) |
| `$stats$comparisons[[<key>]]` | `av_compare_target()` (single level vs rest) and `av_calc_shift()` (sweep all levels vs rest) — shared one-vs-rest engine. `<key>` is `paste0(target_col, "_vs_rest")` (logical), `paste0(target_col, "=", target_value)` (single categorical level), or `paste0(group_by, "_vs_rest")` (sweep) |
| `$stats$summary[[<group_by>]]` | `av_summarize()` (variant-level recipe: `group_by="variant_id", balance_by="output_type", lead_by="output_type"`), extended by `av_score_evidence()` |
| `$stats$specificity[[<across>]]` | `av_calc_specificity(per, across)` (Tau per Yanai 2005 + n_active; parametrized over two variables — `per` = the unit summarised (default `variant_id`) and `across` = the variable analysed, e.g. `biosample_name`, `output_type`). Output table is keyed by `per`. Self-contained: never merged into `$stats$summary` |
| `$stats$prioritization[["variant_id"]]` | `av_prioritize()` (multi-criteria variant ranking: per-criterion `pct_rank_*`, `priority_rank` = mean percentile, `is_pareto` non-dominance). Harvests `av_element_summary()` read-only; transparent replacement for the retired `alphavar_index` scalar. Merges `target_gene`/`evidence_tier` from `$stats$targets` when present |
| `$stats$targets[["variant_id"]]` | `av_map_targets()` (two-tier V2G annotation: `target_gene`, `all_target_genes`, `supporting_tfs`, `supporting_marks`, `n_target_genes`, `evidence_tier`, `distance_to_tss`). Descriptive layer split out of the retired `av_score_evidence`; `distance_to_tss` is informative, not a decay multiplier) |
| `$stats$params` | `av_calc_enrichment()` (global parameters, including active `score_col`) |

The retired path `$stats$enrichment` (Fisher, pre-March-2026) is no longer populated. Any code that still reads it is a defect. Likewise `$stats$target_comparisons` (pre-June-2026): `av_compare_target()` now writes to `$stats$comparisons`, and `av_compare_regions()` was removed (`av_compare_target()` on a logical column is the direct replacement).

### `$stats` Invalidation

`$stats` is reset to `list()` on any change to the data basis or active score. Plots and reports must run *after* the relevant `av_calc_*()` call.

| Function | Trigger |
|---|---|
| `av_subset()` | Row-level filter changes the data basis |
| `av_get_top()` | Top-N selection changes the data basis |
| `av_as_subsets()` | Each sub-object is reconstructed; child objects do not inherit parent stats |
| `av_tag_cohort()` | Cohort assignment changes group structure |
| `av_set_active_score()` | Score column switch (only fires on actual change) |

`av_create_report(obj)` (NULL dispatch) auto-computes missing stats via `auto_compute = TRUE` on the default spec; user-built or loaded specs hard-error on missing stats unless their spec explicitly carries `auto_compute = TRUE`.

Registry entries (`av_report_registry()`) may carry three optional fields that steer the render loop: `requires_cols` (data columns the block cannot render without; a block whose columns the dataset lacks is skipped with a printed note instead of aborting the report), `compute_params` (parameters that configure the auto-computation but are not arguments of the backing function; stripped before the call), and `<param>` placeholders inside `requires_stats` / `requires_cols`, resolved against the block's own parameters. `.ensure_block_stats()` dispatches on the first path segment: `comparisons.<key>` → `av_calc_enrichment()`, `specificity.<across>` → `av_calc_specificity()`, `targets.variant_id` → `av_map_targets()`.

### Comparison Naming & Schema

Keys in `$stats$comparisons`:

- All-vs-all pairwise: `<group_by>_by_<compare_by>` (e.g. `biosample_type_by_gene`)
- Many-to-one reference: `<group_by>_vs_<reference_level>_by_<compare_by>`
- Fisher enrichment: `enrichment` by default, or whatever `av_calc_enrichment(key =)` names
- One-vs-rest single level (`av_compare_target`): `<col>_vs_rest` (logical) or `<col>=<value>` (categorical)
- One-vs-rest sweep (`av_calc_shift`): `<group_by>_vs_rest`

The one-vs-rest entries (`av_compare_target`, `av_calc_shift`) carry a distinct `results_tidy` schema (one row per tested level): `group`, `n_group`, `n_rest`, `median_group`, `median_rest`, `median_diff`, `p_val`, `p_adj`, `effect_size`, `effect_type` (`rank_biserial_r`, or `matched_rank_biserial_r` when paired), `method`, `significance_stars`. The wrapper also carries `global_p` (omnibus) and `global_effect` / `global_effect_type` (`epsilon_sq` for Kruskal-Wallis, `kendall_w` for Friedman, else `NA`).

Optional `balance_by` collapses each arm to one value per `per` unit (default `"variant_id"`, the `(per, across)` unit from `paper/package_concept.md`; never hardcode `variant_id`) via a two-step weighted mean, removing track imbalance and pseudo-replication. The test model is then dispatched by whether a `per` unit straddles several levels of the tested column: **no straddle** (e.g. `is_HAR`, `gene_name`) → independent-samples Mann-Whitney per level + Kruskal-Wallis omnibus on the balanced units; **straddle** (e.g. `output_type`, `biosample_name`) → paired Wilcoxon signed-rank per level + Friedman omnibus blocked by `per`. `per`, `balance_by` and the tested column must be three different columns. When `balance_by` is NULL the raw track-level Mann-Whitney/KW path runs unchanged.

Each entry is a named list:

```
list(
  method         = <chr>,    # "Wilcoxon-Mann-Whitney (BH)",
                             # "Kruskal-Wallis + Pairwise Wilcoxon (BH)",
                             # "Many-to-One Wilcoxon vs <ref> (BH)"
  global_p       = <num>,    # NA_real_ when no valid omnibus exists
  results_tidy   = <tbl>,    # Pairwise results (see ?av_compare_groups)
  params         = <list>,   # group_by, compare_by, groups, abs_score, min_n, score_col
                             # plus reference_level for many-to-one
  dropped_groups = <list>    # item -> chr vector of groups excluded due to n < min_n
)
```

**`global_p = NA_real_` convention:** Two-group Wilcoxon and many-to-one reference comparisons have no valid omnibus. Setting `global_p` to `min(p_val)` would be an implicit selection step and inflate type I error. Use `NA_real_` instead. Enforced uniformly in `av_compare_groups()` and `av_compare_against_reference()`.

### Balance-Bypass Contract (`av_summarize`)

`balance_by` applies a two-step weighted mean (within each level, then across levels) to correct severe track imbalance: `CHIP_HISTONE` contributes ~30× more tracks than `CAGE` in standard AlphaGenome outputs.

Not every summary column is balanced:

| Bypass (always unbalanced) | Balanced (affected by `balance_by`) |
|---|---|
| `max_abs_score`, `n_sig_tracks`, `lead_category` | `mean_score`, `median_score` |

Bypass-class answers *what is the strongest single signal?* — smoothing would attenuate it. Balanced-class answers *what is the typical signal?* — here imbalance must be corrected, otherwise the dominant modality drives the value irrespective of biological strength.

Evidence columns appended to `$stats$summary[["variant_id"]]` by `av_score_evidence()` are documented in that function reference. Specificity (Tau, `top_element`, `n_active`, `n_elements`) lives separately in `$stats$specificity[[<across>]]` and is never merged into the summary; `av_score_evidence(method = "weighted")` reads `top_element` from `$stats$specificity[["biosample_name"]]`.

### File Layout (`R/`)

| File(s) | Responsibility |
|---|---|
| `00_classes.R` | S3 constructor, validator, print method; active-score accessors (`av_set_active_score()`, `av_get_scores()`) |
| `01_metadata.R` | `av_plot_info`, `av_help_info` registries; UI widget factories |
| `02_import.R` | `av_import_csv()` — preserves AlphaGenome canonical column names, factor compression |
| `03_overview.R` | `av_overview_summary()` → `AlphaVarOverview` class, `av_overview_breakdown()` (data overview; formerly `02_qc.R`) |
| `04_annotation.R` | `av_annotate_genes()` (TxDb), `av_annotate_regions()` (BED/GRanges) |
| `05_inferential.R` | **Type A — inferential localization tests** (all BH, all → `$stats$comparisons`): `av_calc_enrichment()` (Fisher one-vs-rest); `av_compare_groups()`, `av_compare_against_reference()` (item-stratified); `av_compare_target()`, `av_calc_shift()` (one-vs-rest, shared engine) |
| `06_summarize.R` | `av_summarize()` — generic per-group aggregation engine (Type B substrate) |
| `07_specificity.R` | `av_calc_specificity()` — Tau tissue/variable specificity (Type B, descriptive metric, no test) |
| `08_evidence.R` | `av_score_evidence()`, `av_get_weight_categories()` (AlphaVaR Index, Type C) |
| `09_element_summary.R` | `av_element_summary()` — per-element assembler (read-only; harvests `av_summarize` + Fisher/Wilcoxon one-vs-rest + Tau) |
| `10_dataops.R` | `av_subset()`, `av_get_top()`, filter history/breadcrumbs; cohort/grouping tools (`av_as_subsets()`, `av_tag_cohort()`, `av_recode_groups()`, `av_get_intersection()`) |
| `11_viz_statistical.R` | `av_plot_distribution()`, `av_plot_comparison()`, `av_plot_target()`, `av_plot_enrichment()` |
| `12_viz_causal.R` | `av_plot_specificity()`, `av_plot_index()` |
| `13_viz_genome.R` | `av_plot_locus()`, `av_plot_interval()`, `av_plot_annotation()` (region/tss/custom) |
| `14_report.R` | `av_create_report()` unified dispatch (NULL/spec/YAML/Rmd), `av_export_pdf()` |
| `15_report_builder.R` | `AlphaVarReportSpec` class, block registry, console API |
| `16_shiny.R` | `av_run_shiny()`, `av_explore()` |
| `17_shiny_report_builder.R` | Report Builder tab UI + server logic |
| `90_utils.R` | `get_sc()`, `av_theme_alpha()`, `render_av_plot()`, `render_av_plotly()`, `av_finalize_plotly()` |
| `91_utils_stats.R` | `.safe_wilcox()`, `.calc_rank_biserial()`, `.p_to_stars()`, `.calc_tau()`, `.balanced_unit_means()`, one-vs-rest test helpers |
| `globals.R` | NSE variable declarations for R CMD Check |

### Shiny App (`inst/shiny/AlphaVaR/app.R`)

8 tabs: Dashboard → Biological Landscape → Causal Prioritization → Single-Group Enrichment → Group Comparison → Genomic View → Data Explorer → Report.

**Strict separation:** `app.R` contains zero calculation logic — only `av_*` function calls. All plotting goes through `render_av_plot()` / `render_av_plotly()` wrappers (never raw `renderPlot`). Interactive plots use `av_finalize_plotly()` to translate R `expression()` axis labels to HTML for plotly.

Stats are recomputed after every filter via the enrichment cache (`enrichment_cache` reactiveVal stores pre-enriched objects for both score types to avoid UI freezes on score switching).

### Causal Prioritization Pipeline (Shiny Tab 2b)

Two-stage reactive design:
- **Stage 1** (button-triggered, slow): `av_summarize()` (per-variant recipe) → `av_calc_specificity()` → `av_annotate_genes()` → tissue enrichment on a **temporary copy** (never written to `obj$stats`). Cached in `prioritization_base` reactiveVal.
- **Stage 2** (reactive on slider, fast): `av_score_evidence()` on cached base. Debounced 300 ms.

Both reactiveVals reset to `NULL` on any filter change (`priority = -1`).

### Reporting Engine

`av_create_report(obj, custom_template = ...)` dispatches on `custom_template`:

| `custom_template` | spec source | `auto_compute` | engine |
|---|---|---|---|
| `NULL` | `av_report_template_default()` | **TRUE** | `report_modular.Rmd` |
| `AlphaVarReportSpec` | the object | per spec (default FALSE) | `report_modular.Rmd` |
| `.yaml`/`.yml` path | `av_report_load_template()` | per spec (default FALSE) | `report_modular.Rmd` |
| `.Rmd`/`.rmd` path | n/a | n/a | render that Rmd directly |

`report_modular.Rmd` is the only rendering template. When `auto_compute = TRUE` on the spec, the engine calls `.ensure_block_stats()` per block before rendering; when `FALSE`, it hard-errors on missing stats.

### Context-Aware Plot Scaling

`render_av_plot()` injects `av_scale_factor` via `withr::with_options()`. Plot functions read it through `av_theme_alpha()` transparently — never add `+ av_theme_alpha(scale_factor = ...)` externally in `app.R`.

## Coding Standards

### Style & Safety
- **Namespace:** Always `dplyr::select()` etc. — AnnotationDbi conflicts with generic names like `select`. Never `library()` inside functions.
- **Dynamic columns:** `.data[[var]]` or `any_of()` — never string-index with `$` on user-supplied column names.
- **Active score:** Always `get_sc(obj)` — never hardcode `"score"`.
- **Stats storage path:** Fisher enrichment lives at `obj$stats$comparisons[["enrichment"]]`, not `obj$stats$enrichment`.
- **Pipes:** Native `|>` in new code (not `%>%`).
- **Sequences:** `seq_along(x)` not `1:length(x)`. Class checks: `inherits(x, "class")` not `class(x) == "class"`. Never `T`/`F`.
- **Output:** `message()` / `warning()` in functions — never `cat()`.
- **Iteration:** `vapply()` over `sapply()` (safer with length-0 inputs).
- **Global variables:** Add new NSE column names to `R/globals.R` before use.

### CRAN / Bioconductor Requirements
- Every exported function: `@param`, `@return`, and a runnable `@examples` block.
- `devtools::check()` → 0 errors, 0 warnings; notes require justification in `cran-comments.md`.
- BiocCheck: all REQUIRED checks must pass; package size ≤ 10 MB.

### Scientific Defaults
- Multiple testing: Benjamini-Hochberg (BH) everywhere.
- Provide both absolute (`abs_score = TRUE`) and directional raw-score paths.
- Minimum n ≥ 5 for any statistical test; document effect sizes alongside p-values.

### Test and Example Data

Everything runs on the shipped AlphaGenome export. No fixture invents a vocabulary
the parser will never see, and no `@examples` block hides behind `\dontrun{}` with a
fictional path.

`tests/testthat/helper-realdata.R` is auto-loaded by testthat and is the only
sanctioned source of category values:

| Helper | Use |
|---|---|
| `av_test_obj()` | The real CSV as an `AlphaVarSet` (2,676 rows, cached per session). Default choice for behaviour, contract and plotting tests. |
| `av_test_data()` / `av_test_path()` | The raw tibble / its path. Both error loudly if the file is missing, never skip. |
| `av_real(column, n)` | Real values of any schema column, sorted and therefore deterministic. |
| `av_test_fixture(modalities, n_per_group, scores, raw_scores)` | Controlled fixture with real category values and hand-set scores, for arithmetic that must stay verifiable by hand. Rejects invented modalities. |

Rules:

- The 11 real `output_type` values are `ATAC`, `CAGE`, `CHIP_HISTONE`, `CHIP_TF`,
  `CONTACT_MAPS`, `DNASE`, `PROCAP`, `RNA_SEQ`, `SPLICE_JUNCTIONS`,
  `SPLICE_SITE_USAGE`, `SPLICE_SITES`. Not `"CHIP"`, not `"DNase"`, not `"H3K27ac"`
  (that is a `histone_mark` value, never a modality).
- A deliberately off-schema column, to prove AlphaVaR accepts user-supplied ones, is
  named `user_*` so it cannot be mistaken for a real field.
- **No unseeded randomness.** Use the real data, else a deterministic sequence.
  `withr::local_seed()` only where neither works, with a comment saying why.
- **No `skip_if` on the example CSV.** It always ships; a guard there converts a
  packaging defect into a silent pass. Guards for genuinely optional things
  (Suggests packages, a Chrome binary) stay.
- Examples gate only on a hard technical reason: `if (interactive())` when the call
  blocks the session (Shiny), `if (requireNamespace(...))` for a heavy Suggests
  dependency. Writing a file is not a reason; write to `tempfile()` and let it run.
  Whatever stays gated still uses the real CSV inside the gate.

### Anti-Patterns
- **Stale stats:** Never plot or report `$stats` after filtering without recalculating.
- **Column hallucination:** Verify column names against actual AlphaGenome CSVs (`inst/extdata/`) or `av_import_csv()` before writing code.
- **Breaking changes silently:** When modifying an existing function, search the entire project for callers and update them (`grep -r "function_name" R/ inst/ tests/`).
- **Logic in app.R or Rmd:** Calculation belongs in `av_*` functions, never inline in `app.R` or report templates.

### R-File Authoring Checklist

Apply these while writing or refactoring, not as a post-hoc audit.

**Scientific correctness:**
- BH for multiple testing; n ≥ 5 guard before any test.
- Report **both raw and adjusted p-values** in every results tibble. Never return adjusted only.
- Every results tibble / summary table includes an **n column** (`n`, `n_obs`, `n_tracks`, or `n_variants`). Never report a statistic without its sample size.
- NA handling is **explicit**. If filtering drops rows, emit `rlang::warn()` with `n_before` / `n_after`. Never silently drop.
- Pair p-values with **effect sizes**: Fisher results carry `log2OR`; Wilcoxon results carry `effect_size` (rank-biserial r); Kruskal-Wallis carries `epsilon_sq`.
- **Haldane correction (0.5 offset)** only when a contingency cell is zero. Check first, correct conditionally, comment the reason on the line.
- Hardcoded thresholds (`q_threshold = 0.95`, `decay_half_life = 50000`, `min_n = 5`) get a one-line rationale comment at the first occurrence in a function. Not on every reuse.
- Randomness needs a `seed = NULL` parameter and documentation of why a seed is taken. No silent stochasticity.
- When aggregating multi-track / multi-tissue data, flag potential **pseudo-replication** in a comment. Use the `balance_by` parameter where the engine supports it (`av_summarize`).

**Anti-hallucination / non-AI-sounding code:**
- **Comments answer "why", never "what".** A function should read without comments. Delete restatements: `# Loop through variants`, `# Calculate the mean`, `# Check if x is null`.
- **No hedging or self-praise.** Strike `# Note:`, `# Important:`, `# It's worth noting`, `# This elegantly`, `# Production-ready`, `# Robustly handles`. If a caveat is real, write it as a plain sentence.
- **No em-dashes (`—`) in R comments.** Use a period or a colon.
- **No first-person plural.** `# We then aggregate` → `# Aggregate` or delete.
- **No section dividers** (`# ==========`, `# --- helpers ---`). Functions and roxygen headers are the boundaries.
- **No `return()` at the end of a function.** R returns the last expression. Use `return()` only for early exits.
- **No redundant defensive checks.** `if (is.null(x) || length(x) == 0 || all(is.na(x)))` everywhere is an AI tell. Trust internal invariants; validate only at user-facing entry points (exported functions, file I/O).
- **No `tryCatch()` around safe operations.** Use it only when a specific named exception is realistic (e.g., a Suggests Bioconductor package not installed).
- **No redundant coercions.** `as.character(x)` when `x` is already character is dead weight.
- **No unused parameters.** If the signature has `verbose = TRUE`, the body must use it. Half-implemented args are an AI fingerprint.
- **Namespace integrity:** every `pkg::fun` must actually exist in `pkg`. When uncertain (especially with `AnnotationDbi` vs `org.Hs.eg.db`), grep the installed package before writing the call.
- **No magic numbers in mid-function bodies.** Name them at the top of the function (`q_threshold <- 0.95`) with a rationale, or pass them as parameters.

### Red Teaming Feature Requests

When the user proposes a feature, idea, or change — *before implementing* — respond first with:
1. **Hidden assumptions** in the proposal (what is being taken for granted?).
2. **Edge cases** that might break it (empty data, single variant, all-NA scores, single-modality input, single-biosample variant).
3. **Cheaper alternatives** if any exist (extend `av_summarize()` or `av_compare_groups()` instead of a new function?).
4. **Interaction with existing contracts** (`$stats` clearing on subsetting, `get_sc()` active-score, factor compression on import).

Only then propose an implementation. Apply this at idea time, not code-review time.

## Supporting Documents

| Document                                           | Purpose                                                                   |
| ----------------------------------------------------| ---------------------------------------------------------------------------|
| `support/admin/tasklist.md`                        | Active and completed task queue                                           |
| `support/admin/MISSION.md`                         | Paper roadmap and scientific decision log. Consult only when paper scope or a past decision is relevant — not a day-to-day reference. |
| `support/ARCHIVE/`                                 | Completed task prompts and history logs                                   |

## Projektgedächtnis (Index)

| Document | Purpose |
| --- | --- |
| `DECISIONS.md` | Append-only, datiert: gesetzte Entscheidungen/Erkenntnisse (Paket-Ebene). |
| `ROADMAP.md`   | Lebend: aktueller Fokus, nächste Schritte, offene Fragen. |