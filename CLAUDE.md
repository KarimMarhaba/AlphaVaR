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

## Project Context

AlphaVaR is an R package for a Dr. med. thesis targeting high-impact publication (three planned papers: the tool, HAR biology, clinical neuropsychiatric application). Publication quality is non-negotiable — every function must be scientifically defensible.

**AlphaGenome** (Google DeepMind, *Nature* 2026) predicts variant effects across 11 genomic modalities (ATAC, DNase, H3K marks, CAGE, splicing, contact maps) at single-base resolution. It outputs massive CSVs with thousands of tracks per variant: `raw_score` (physical change, directional) and `quantile_score` (statistical rarity). AlphaVaR transforms these into biological insights.

Real AlphaGenome CSVs always have the same column schema. Example data is at `inst/extdata/`.

## Architecture

### The Central Object: `AlphaVarSet` (S3)

All functions follow the same contract: accept an `AlphaVarSet`, return an updated one. Never modify in place.

```
obj$data   — tibble of variant scores + all original CSV columns
obj$stats  — named list of computed results (cleared by av_subset/av_get_top)
obj$meta   — metadata (filename, filter_history, active_score)
```

The active score column is retrieved via `get_sc(obj)` — never hardcode `"score"`. Stats are stale after any subsetting; `av_subset()` and `av_get_top()` clear `obj$stats` automatically.

### File Layout (`R/`)

| File(s) | Responsibility |
|---|---|
| `00_classes.R` | S3 constructor, validator, print method |
| `00_metadata.R` | `av_plot_info`, `av_help_info` registries; UI widget factories |
| `01_import.R` | `av_import_csv()` — preserves AlphaGenome canonical column names, factor compression |
| `02_qc.R` | `av_qc_summary()` → `AlphaVarQC` class; `av_plot_qc_dist()` |
| `03_core_stats.R` | `av_calc_enrichment()` — Fisher + Wilcoxon; stores at `$stats$comparisons[["enrichment"]]` |
| `04_gene_analysis.R` | `av_aggregate_genes()`, `av_gene_impact_summary()` |
| `05_annotation.R` | `av_annotate_genes()` (TxDb), `av_annotate_regions()` (BED/GRanges) |
| `06_viz_*.R` | All `av_plot_*` functions (distribution, enrichment, causal prioritization) |
| `07_viz_genome.R` | `av_plot_locus()`, `av_plot_interval()` |
| `09_report.R` | `av_create_report()` dispatch layer (legacy vs. modular) |
| `09_report_builder.R` | `AlphaVarReportSpec` class, block registry, console API |
| `09_plots_annotation.R` | `av_plot_annotation()` (region/tss/custom) |
| `10_comparison.R` | `av_compare_groups()`, `av_compare_against_reference()`, cohort tools |
| `10_exports.R` | `av_export_browser_track()` (BedGraph) |
| `11_shiny.R` | `av_run_shiny()`, `av_explore()`, full Shiny server |
| `11_shiny_report_builder.R` | Report Builder tab server logic |
| `13_exploration.R` | `av_subset()`, `av_get_top()`, filter history/breadcrumbs |
| `15_prioritization.R` | `av_summarize()`, `av_summarize_regulatory_impact()` |
| `16_pleiotropy.R` | `av_calc_pleiotropy()` |
| `17_evidence.R` | `av_score_evidence()`, `av_get_weight_categories()` |
| `99_utils.R` | `get_sc()`, `av_theme_alpha()`, `render_av_plot()`, `render_av_plotly()` |
| `utils_stats.R` | `.safe_wilcox()`, `.calc_rank_biserial()`, `.p_to_stars()` |
| `globals.R` | NSE variable declarations for R CMD Check |

### Shiny App (`inst/shiny/AlphaVaR/app.R`)

8 tabs: Dashboard → Biological Landscape → Causal Prioritization → Single-Group Enrichment → Group Comparison → Genomic View → Data Explorer → Report.

**Strict separation:** `app.R` contains zero calculation logic — only `av_*` function calls. All plotting goes through `render_av_plot()` / `render_av_plotly()` wrappers (never raw `renderPlot`). Interactive plots use `av_finalize_plotly()` to translate R `expression()` axis labels to HTML for plotly.

Stats are recomputed after every filter via the enrichment cache (`enrichment_cache` reactiveVal stores pre-enriched objects for both score types to avoid UI freezes on score switching).

### Causal Prioritization Pipeline (Shiny Tab 2b)

Two-stage reactive design:
- **Stage 1** (button-triggered, slow): `av_summarize_regulatory_impact()` → `av_calc_pleiotropy()` → `av_annotate_genes()` → tissue enrichment on a **temporary copy** (never written to `obj$stats`). Cached in `prioritization_base` reactiveVal.
- **Stage 2** (reactive on slider, fast): `av_score_evidence()` on cached base. Debounced 300 ms.

Both reactiveVals reset to `NULL` on any filter change (`priority = -1`).

### Reporting Engine

`av_create_report(obj, custom_template = ...)` dispatches on template type:
- `NULL` → legacy `report_master.Rmd` (auto-computes missing stats)
- `AlphaVarReportSpec` or `.yaml` → modular `report_modular.Rmd` (hard error on missing stats — user must run `av_calc_*()` first)
- `.Rmd` path → direct render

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

### Anti-Patterns
- **Stale stats:** Never plot or report `$stats` after filtering without recalculating.
- **Column hallucination:** Verify column names against `support/admin/ARCHITECTURE.md` before writing code.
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
| `support/admin/ARCHITECTURE.md`                    | Canonical architecture reference — **update after any structural change** |
| `support/admin/MISSION.md`                         | Project vision, paper roadmap, decision log                               |
| `support/ARCHIVE/`                                 | Completed task prompts and history logs                                   |