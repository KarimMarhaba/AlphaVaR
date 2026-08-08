# Step 1 Plan — Audit-repair the block registry and default spec

> Frozen. Written before implementation. Do not edit.

## Goal

Fix every stale registry entry in `av_report_registry()` and the default spec in
`av_report_template_default()` so that every block references a function/param/style
that actually exists in the current API. Remove section-divider banners from touched
files per TASK_28.

## Files touched

- `R/15_report_builder.R` — registry, default spec, `.build_gene_deep_dive_rmd`
- `tests/testthat/test_report_builder.R` — new assertions, remove banners

## Specific changes

### Registry repairs

1. **`plot_comparison`**
   - Rename param key `plot_type` → `style` with default `"effect_size"`.
   - Set `requires_stats = "comparisons"` (was `character(0)`).

2. **`plot_interval`**
   - Rename param key `show_genes` → `show_all_transcripts`, type `logical`, default `FALSE`.

3. **`plot_prioritization`** and **`plot_target_vs_background`**
   - Set `requires_stats = "comparisons"` (was `character(0)`).
   - Note: `plot_gene_vs_background` already has `requires_stats = "comparisons"` — leave it.

### Default spec repair

4. **`table_gene_impact` block in `av_report_template_default()`**
   - Remove `method = "max"` from the `params` list; `av_element_summary()` has no `method` param.

### `.build_gene_deep_dive_rmd` guard

5. Guard `balance_by = "output_type"` on `output_type` column presence, mirroring
   `report_master.Rmd` line 140 (`has_balance`). Generated Rmd must check at render time:
   ```r
   has_balance <- "output_type" %in% names(params$obj$data)
   balance_arg <- if (has_balance) "output_type" else NULL
   ```
   The `av_summarize()` call uses `balance_arg` instead of the hard-coded string.
   Also: because `method` was removed from default spec, the `rank_col` switch should
   default to `"max_abs_score"` unconditionally (or read from params$method if supplied,
   but the default template no longer sets it).

### Section-divider removal (TASK_28)

6. Remove `# ===` and `# ---` banner lines from `tests/testthat/test_report_builder.R`.
   In `R/15_report_builder.R`, only brief inline category comments (e.g. `# layout blocks`)
   are present — leave them intact.

## TDD order

1. Write new tests first in `tests/testthat/test_report_builder.R` (separate commit).
2. Confirm RED (suite fails due to wrong registry values).
3. Implement fixes in `R/15_report_builder.R`.
4. Confirm GREEN; commit implementation.

## Definition of Done

- `plot_comparison` registry: param key is `style` (default `"effect_size"`),
  `requires_stats = "comparisons"`.
- `plot_interval` registry: param key is `show_all_transcripts` (logical, default FALSE).
- `plot_prioritization` registry: `requires_stats = "comparisons"`.
- `plot_target_vs_background` registry: `requires_stats = "comparisons"`.
- `av_report_template_default()` `table_gene_impact` block: no `method` key in params.
- `.build_gene_deep_dive_rmd` guards `balance_by` on `output_type` presence.
- Section-divider banners removed from `test_report_builder.R`; none exist in `R/15_report_builder.R`.
- `validate_report_spec(av_report_template_default())` passes.
- `devtools::test(filter = "report_builder")` exits green.
