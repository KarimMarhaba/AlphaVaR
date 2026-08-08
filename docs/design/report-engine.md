# Design Note — Report Engine Unification

**Slug:** `report-engine`
**Tier:** feature
**Branch:** `hew/report-engine` (worktree off `master`, isolated from the parallel paper work)
**Date:** 2026-06-15

## Problem

`TASK_13` originally proposed deleting the modular report builder
(`R/15_report_builder.R`, `R/17_shiny_report_builder.R`, `AlphaVarReportSpec`, the
YAML block registry, the Shiny Report-Builder tab) and keeping only the static
`report_master.Rmd`. The user has **reversed that decision**: the ability to assemble
a custom report must stay. AlphaVaR needs *both* a standard report and a
user-composable custom report, usable by bioinformaticians **and** non-technical users.

Two complications:

1. The modular system was designed before the large package consolidation (19→9 plots,
   `av_calc_shift` reintegration, `av_element_summary`, `av_qc_*`→`av_overview_*`,
   nomenclature `level`→`element`). The 28-block registry references functions/styles
   that are partly stale and must be audited block-by-block against the current API.
2. There are currently **two** rendering paths — `report_master.Rmd` (static, the
   standard report, auto-computes missing stats) and `report_modular.Rmd` (the block
   engine). That duplicates the report structure in two places.

## Decision

**One spec-based engine. The standard report is just a default spec.**

- `report_modular.Rmd` becomes the **single** rendering engine.
- `report_master.Rmd` is **retired as a separate static template**. Its section
  structure becomes the built-in default spec returned by `av_report_template_default()`
  (which already mirrors it). The standard report is therefore an *editable starting
  point* for custom assembly — standard and custom share one code path. Maximally DRY.
- The **custom report is the same spec object**, authored through three surfaces of one
  mechanism (not three mechanisms):
  - Shiny Report-Builder tab (add/remove/reorder blocks, per-block parameter widgets) —
    the non-technical path.
  - Console API (`av_report_add_block()` etc.) — the bioinformatician path.
  - YAML save/load — the serialization/sharing/versioning bridge between the two.
- The **custom `.Rmd` passthrough stays** as a thin (~2-line) dispatch branch in
  `av_create_report()`: if `custom_template` is an `.Rmd` path, render it directly.
  Near-zero cost, full power-user escape hatch, does not touch the spec engine.

### Resulting dispatch (`av_create_report(obj, custom_template = ...)`)

| `custom_template` | Path |
|---|---|
| `NULL` (default) | default spec → `report_modular.Rmd` (the **standard report**) |
| `AlphaVarReportSpec` or `.yaml`/`.yml` | user spec → `report_modular.Rmd` (**custom report**) |
| `.Rmd` path | render that Rmd directly (**power-user passthrough**) |

The legacy "auto-compute missing stats" behavior of `report_master.Rmd` must be preserved
for the **default-spec standard report** so that `av_create_report(obj)` still works on a
fresh object without the user calling `av_calc_*()` first. This is the one behavioral
contract that the engine unification must not break: the standard report stays
zero-setup; explicitly user-built specs keep the hard-error-on-missing-stats contract.

## Scope

In scope:
- Unify to one engine + default spec; retire `report_master.Rmd`.
- Audit + repair all block types in the registry against the current package API.
- Preserve zero-setup behavior for the standard report (auto-compute where the default
  spec needs stats).
- Fix `validate_report_spec()` per-parameter type checking (TASK_24).
- Remove section dividers in touched report files (TASK_28, blocks pre-commit hook).
- Update tests (`test_report.R`, `test_report_builder.R`, `test_shiny_report_builder.R`),
  vignette, CLAUDE.md report sections, and `tasklist.md` (record TASK_13 reversal).
- Keep the Shiny Report-Builder tab *working* against the unified engine (no breakage).

Explicitly deferred (separate undertaking):
- Shiny report-tab UX redesign and the broader Shiny adaptation to the reworked package
  (TASK_16). Here the Shiny report logic is touched only enough not to break.

## Open questions

None. Design is settled.
