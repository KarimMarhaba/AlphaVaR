# Master Plan — Report Engine Unification (`hew/report-engine`)

> **Frozen direction, not a contract.** Written up-front by `/hew:design` (opus, read-only architect).
> Per-step plans fine-tune their slice; this file is NOT edited as steps run.
>
> **Worktree:** all work happens in `/home/karim/Documents/AlphaVaR-report-engine` (branch
> `hew/report-engine`, off `master`). Never touch `/home/karim/Documents/AlphaVaR` (parallel paper branch).

## 1. Current-state findings

### How the report system works today

**Dispatch (`R/14_report.R`).** `av_create_report(obj, output_file, open, custom_template = NULL, top_n_genes = 5)` branches on `custom_template`:
- `AlphaVarReportSpec` object → `use_modular = TRUE`, validates, renders `report_modular.Rmd` with `params = list(obj, spec)`.
- character `.yaml`/`.yml` → `av_report_load_template()` → spec → modular engine.
- Anything else character (`.Rmd`) or `NULL` → falls through to the **legacy** branch: auto-computes enrichment if missing (`av_calc_enrichment(obj)`), locates `report_master.Rmd` (or the literal `custom_template` path), renders with `params = list(obj, top_n_genes)`.

Two template locators: `.locate_modular_template()` and `.locate_legacy_template(custom_template)`. `av_export_pdf()` calls `av_create_report(..., open = FALSE)` via a temp HTML; it must keep working unchanged.

**Spec engine (`R/15_report_builder.R`).** `av_report_registry()` returns 26 block definitions (block_id → `type`, `function_name`, `label`, `params` with per-param `type`+`default`, `requires_stats`). Console API: `new_report_spec` (internal), `av_report_template_default`, `av_report_add_block`, `av_report_remove_block`, `validate_report_spec`, `av_report_save_template`/`load_template`, `print.AlphaVarReportSpec`. The Rmd-string generation (`.render_block_rmd`, `.build_function_call_code`, `.build_enrichment_table_code`, `.build_variant_table_code`, `.build_gene_deep_dive_rmd`) lives here too. `.check_required_stats()` walks dot-paths in `requires_stats`.

**Modular engine (`inst/rmd/report_modular.Rmd`).** Reproducibility header, then a `render-blocks` chunk that, per block, calls `.check_required_stats()` (HARD ERROR on missing) then `knit_child()` on `.render_block_rmd()`. Section-divider comments inside chunks at lines ~40, ~82 — TASK_28 targets.

**Static engine (`inst/rmd/report_master.Rmd`).** 7 tabset sections. Auto-computes inline: `av_calc_enrichment(obj)` (~line 273) and tissue enrichment (~414), `av_compare_target` (~210), `av_summarize` for locus/gene picks. This is the zero-setup behavior that must be preserved.

**Shiny (`R/17_shiny_report_builder.R`).** `av_ui_report_builder()` + `av_server_report_builder(input, output, session, current_obj)`; wired in `app.R` at ~672 and ~2509. Source of truth `current_spec <- reactiveVal(av_report_template_default())`. Generate calls `av_create_report(obj, ..., custom_template = spec)`. Section-divider banners — TASK_28 targets if touched. Uses `.param_to_shiny_input`, `.render_block_card`.

**Tests.** `test_report.R` (locates `report_master.Rmd`), `test_report_builder.R` (registry schema, spec class, validate, add/remove, YAML roundtrip, `.check_required_stats`, `.render_block_rmd`, 4 `av_create_report` integration tests incl. "legacy mode" using `report_master.Rmd` and "modular hard-errors on missing stats"), `test_shiny_report_builder.R` (helper + spec-mutation tests, no `testServer`).

### Stale registry references (the audit)

block_id → problem → correct call:

1. **`plot_comparison`** → param `plot_type = "boxplot"`. Backing `av_plot_comparison(obj, label_top_n, style = c("effect_size","boxplots","ridges"), sig_threshold, comparison_name)` has **no `plot_type`**, and `"boxplot"` is not a valid style (would be `"boxplots"`). FIX: replace `plot_type` with `style` (default `"effect_size"`). Also `requires_stats = character(0)` is wrong → set `"comparisons"`.
2. **`plot_interval`** → param `show_genes`. `av_plot_interval()` has **no `show_genes`** (real args: `show_all_transcripts`, `txdb`, `label_genes`). FIX: replace with `show_all_transcripts` (logical, default FALSE).
3. **`plot_gene_vs_background`, `plot_prioritization`, `plot_target_vs_background`** → back onto `av_plot_target(obj, target_col, target_value=TRUE, style=c("violin","ecdf","density"), ...)` which hard-stops without the matching `comparisons` key. FIX: set `requires_stats = "comparisons"` for all three.
4. **`table_gene_impact`** default-spec block passes `method = "max"` — `av_element_summary()` has **no `method`** param → unused-argument error. FIX: remove `method` from the default-spec `table_gene_impact` block params.
5. **`summary_qc`** → `av_overview_summary` exists (renamed from `av_qc_*`) — OK; label "QC" cosmetic.
6. **`gene_deep_dive`** → `.build_gene_deep_dive_rmd` hardcodes `balance_by="output_type"`; guard on `output_type` presence (mirror master.Rmd `has_balance`).
7. **Distribution/enrichment plot blocks** (`plot_ridges`, `plot_ranking`, `plot_ecdf`, `plot_directionality`, `plot_score_hybrid`, `plot_volcano`, `plot_enrichment_bar`, `plot_threshold_scan`) → all styles exist — OK.
8. **`table_enrichment`** reads `comparisons[["enrichment"]]$fisher_tidy` — OK.
9. **`table_variant_data`** — OK.
10. **`plot_locus`** → `gene_name` default NULL; only used in custom specs — OK with note.

Net broken: `plot_comparison` (plot_type + requires_stats), `plot_interval` (show_genes), `table_gene_impact` default `method`, three `plot_target` blocks missing `requires_stats`. The one that breaks the **default-spec standard report** under the unified engine is the `table_gene_impact method="max"` override.

### `validate_report_spec()` gap (TASK_24)
Only checks `is.list(params)`. No per-param type check → `list(level="high")` for integer `level` passes. Add per-param type validation.

## 2. Target architecture

### One engine, default-spec-as-standard-report
- `report_modular.Rmd` is the only rendering template. `report_master.Rmd` is deleted.
- `av_report_template_default()` is the standard-report structure (already mirrors master). It is the spec used when `custom_template = NULL`. After audit fix #4 it renders zero-setup.

### Dispatch table (final `av_create_report`)
| `custom_template` | spec source | `auto_compute` | engine |
|---|---|---|---|
| `NULL` | `av_report_template_default()` | **TRUE** | `report_modular.Rmd` |
| `AlphaVarReportSpec` | the object | **FALSE** | `report_modular.Rmd` |
| `.yaml`/`.yml` | `av_report_load_template()` | **FALSE** | `report_modular.Rmd` |
| `.Rmd`/`.rmd` path | n/a | n/a | render that Rmd directly (passthrough) |

`top_n_genes` stays: when `custom_template = NULL`, inject into the default spec's `gene_deep_dive` block params before rendering. Ignored for non-NULL templates (documented).

### Auto-compute signalling (the tricky part)
Add an **`auto_compute` logical field on the spec** (`new_report_spec(..., auto_compute = FALSE)`, set `TRUE` only in `av_report_template_default()`). Keeps modular Rmd `params` unchanged (`list(obj, spec)`); YAML round-trips intent; default FALSE preserves hard-error for user/loaded specs.

Mechanism in `report_modular.Rmd` `render-blocks` loop, per block:
```
auto <- isTRUE(params$spec$auto_compute)
if (auto) {
  params$obj <- AlphaVaR:::.ensure_block_stats(params$obj, bid, reg$requires_stats)
} else {
  AlphaVaR:::.check_required_stats(params$obj, bid, reg$requires_stats)
}
```
New internal `.ensure_block_stats(obj, block_id, requires_stats)` in `R/15_report_builder.R`: if `"comparisons.enrichment" %in% requires_stats && is.null(obj$stats$comparisons[["enrichment"]])` → `av_calc_enrichment(obj)`; return obj. Reassign `params$obj` so later blocks see computed stats. Reproduces master.Rmd's ensure-enrichment chunk. The default spec's stats-requiring blocks (`table_enrichment`, `plot_enrichment_bar`, `plot_volcano`) need only `comparisons.enrichment` → fully satisfies zero-setup.

### What gets deleted
- `inst/rmd/report_master.Rmd`.
- `.locate_legacy_template()` and the legacy branch of `av_create_report()`.
- The `.Rmd` passthrough stays but becomes an explicit branch, not the fall-through default.

## 3. Cross-cutting decisions

- **Spec schema:** add `auto_compute` (logical, default FALSE) to `new_report_spec` + YAML serialize/load (`raw$auto_compute %||% FALSE`). Round-trip preserved.
- **`av_report_template_default()`:** pass `auto_compute = TRUE`; remove `method="max"` from `table_gene_impact`; keep all other blocks.
- **Registry repairs:** audit #1–#3, #6.
- **`validate_report_spec()` per-param typing (TASK_24):** for each supplied param present in registry, coerce-check vs `type` (integer/numeric → `is.numeric`; logical → `is.logical`; character → `is.character`; allow NULL). Unknown param name → error. Precise message (block index, block_id, param, expected vs got). Keep `is.list` guard.
- **Backward-compat:** all exported names unchanged. `av_create_report(obj)` still zero-setup. `top_n_genes` honored. `.Rmd` passthrough kept. Existing YAML (no `auto_compute`) loads FALSE → strict (= today's modular). Only behavior change: NULL-template now flows through `report_modular.Rmd`, structurally equivalent output.
- **TASK_28 dividers:** remove banners in every touched file (`R/14_report.R`, `R/15_report_builder.R`, `R/17_shiny_report_builder.R`, `inst/rmd/report_modular.Rmd`).
- **Test strategy:** repoint `test_report.R` to the unified NULL path (zero-setup proof); replace the legacy-mode test with an `.Rmd`-passthrough test; keep the hard-error test (FALSE spec) and add an auto_compute-renders test (TRUE spec); add `validate_report_spec` type-failure tests; add `.ensure_block_stats` unit test.
- **Globals:** no new NSE columns expected; confirm no `R/globals.R` change.
- **Docs:** update `vignettes/AlphaVaR.Rmd` reporting section, CLAUDE.md "Reporting Engine" + invalidation note, record TASK_13 reversal. `devtools::document()` after roxygen changes.

## 4. Risks

- **Auto-compute env-reassignment in the Rmd** is the load-bearing trick. Reassign `params$obj` before `knit_child`; child reads `params$obj` fresh. Prove with a zero-setup integration test that the enrichment table has rows (grep HTML).
- **Shiny tab:** initial template now `auto_compute=TRUE` → Shiny-built reports auto-compute (more forgiving, acceptable). Loaded YAML → FALSE (strict, matches console). Leave as-is.
- **YAML round-trip of `auto_compute`:** test explicitly (`identical`).
- **Existing user `.yaml`** → FALSE → no regression.
- **Deleting `report_master.Rmd`** breaks `test_report.R` + the legacy test → update them in the same step (no red intermediate).
- **`av_export_pdf`** now uses default-spec modular path → still HTML→PDF; smoke-verify.
- **`plot_comparison` style default** changes output for prior users; correctness fix (only style valid for one-vs-rest tidies); note in DoD.

## 5. Steps in build order

Each step leaves the package green (tests + check). TDD: tests within the same step.

### Step 1 — Audit-repair the block registry + default spec (no engine change yet)
Goal: every registry block points at an existing function/style/param; default spec renderable. Files: `R/15_report_builder.R`, `tests/testthat/test_report_builder.R`. Fixes per audit #1–#4, #6; remove dividers. DoD: new registry assertions pass; suite green; check clean.

### Step 2 — `validate_report_spec()` per-param type checking (TASK_24)
Files: `R/15_report_builder.R`, `tests/testthat/test_report_builder.R`. DoD: mistype + unknown-param errors; default spec + YAML round-trip still pass.

### Step 3 — Add `auto_compute` field + `.ensure_block_stats` (additive)
Files: `R/15_report_builder.R`, `tests/testthat/test_report_builder.R`. DoD: defaults FALSE / TRUE in default template; YAML round-trips; helper computes/no-ops; engine unchanged this step.

### Step 4 — Wire `report_modular.Rmd` to honor `auto_compute`
Files: `inst/rmd/report_modular.Rmd`, `tests/testthat/test_report_builder.R`. DoD: TRUE spec renders on fresh obj (enrichment present); FALSE spec still hard-errors; dividers gone.

### Step 5 — Unify dispatch; delete `report_master.Rmd` + `.locate_legacy_template`
Files: `R/14_report.R`, delete `inst/rmd/report_master.Rmd`, `tests/testthat/test_report.R`, `tests/testthat/test_report_builder.R`; `devtools::document()`. NULL→default spec (auto_compute) with `top_n_genes` injection; `.Rmd` passthrough; spec/YAML→modular. Keystone, atomic with tests. DoD: `grep report_master` only historical; NULL path renders with enrichment; passthrough + YAML + direct-spec tests pass; document() no drift; check clean.

### Step 6 — Align Shiny Builder + docs to the unified engine (touch-only)
Files: `R/17_shiny_report_builder.R` (remove dividers, verify generate path), `CLAUDE.md`, `vignettes/AlphaVaR.Rmd`, `tests/testthat/test_shiny_report_builder.R`. No UX redesign (TASK_16 deferred). DoD: Shiny helper tests pass; no dividers remain; docs describe unified engine; check clean (vignette builds).

### Compact ordered step list

```json
[
  {"n": 1, "title": "Audit-repair the block registry and default spec", "hints": "Master-plan sec 1+3. Files: R/15_report_builder.R (av_report_registry, av_report_template_default, .build_gene_deep_dive_rmd), tests/testthat/test_report_builder.R. plot_comparison(plot_type->style, requires_stats='comparisons'), plot_interval(show_genes->show_all_transcripts), three plot_target blocks(requires_stats='comparisons'), remove method='max' from default table_gene_impact, guard gene-deep-dive balance_by; remove dividers."},
  {"n": 2, "title": "Per-parameter type checking in validate_report_spec (TASK_24)", "hints": "Master-plan sec 3. Files: R/15_report_builder.R (validate_report_spec), tests/testthat/test_report_builder.R. Check each supplied param vs registry type; error on mistype + unknown name; allow NULL; keep is.list guard."},
  {"n": 3, "title": "Add auto_compute field + .ensure_block_stats helper (additive)", "hints": "Master-plan sec 2. Files: R/15_report_builder.R (new_report_spec, av_report_template_default, av_report_save/load_template, new .ensure_block_stats), tests/testthat/test_report_builder.R. auto_compute default FALSE, TRUE in default template, YAML round-trips; .ensure_block_stats computes enrichment when comparisons.enrichment required and absent."},
  {"n": 4, "title": "Wire report_modular.Rmd to honor auto_compute", "hints": "Master-plan sec 2. Files: inst/rmd/report_modular.Rmd, tests/testthat/test_report_builder.R. Branch isTRUE(spec$auto_compute): .ensure_block_stats + reassign params$obj, else .check_required_stats; remove dividers; integration test proves fresh-obj volcano renders and hard-error path still errors."},
  {"n": 5, "title": "Unify dispatch; delete report_master.Rmd and .locate_legacy_template", "hints": "Master-plan sec 2+3. Files: R/14_report.R, delete inst/rmd/report_master.Rmd, tests/testthat/test_report.R, tests/testthat/test_report_builder.R; run devtools::document(). NULL->default spec(auto_compute) with top_n_genes injection; .Rmd passthrough kept; spec/YAML->modular. Update roxygen. Keystone, atomic with tests."},
  {"n": 6, "title": "Align Shiny Builder and docs to the unified engine", "hints": "Master-plan sec 3+4. Files: R/17_shiny_report_builder.R (remove dividers, verify generate path), CLAUDE.md (Reporting Engine + invalidation note), vignettes/AlphaVaR.Rmd, tests/testthat/test_shiny_report_builder.R. Touch-only; no UX redesign (TASK_16 deferred)."}
]
```

### Critical Files
- /home/karim/Documents/AlphaVaR-report-engine/R/15_report_builder.R
- /home/karim/Documents/AlphaVaR-report-engine/R/14_report.R
- /home/karim/Documents/AlphaVaR-report-engine/inst/rmd/report_modular.Rmd
- /home/karim/Documents/AlphaVaR-report-engine/R/17_shiny_report_builder.R
- /home/karim/Documents/AlphaVaR-report-engine/tests/testthat/test_report_builder.R
