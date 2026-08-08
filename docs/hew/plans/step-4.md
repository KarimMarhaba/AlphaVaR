# Step 4 — Wire `report_modular.Rmd` to honor `auto_compute`

> Frozen plan. Single source of truth for this step.

## Goal

Teach `report_modular.Rmd` to branch on `isTRUE(params$spec$auto_compute)`:
- **TRUE path:** call `.ensure_block_stats(params$obj, bid, reg$requires_stats)` and
  reassign `params$obj` before `knit_child` — so later blocks in the same loop see the
  freshly computed stats.
- **FALSE path:** call `.check_required_stats(params$obj, bid, reg$requires_stats)` as
  before (hard error on missing stats).

Simultaneously remove two section-divider comments that TASK_28 targets (STYLE rule:
no `# -----` banners in touched files).

## Files

| File | Change |
|---|---|
| `inst/rmd/report_modular.Rmd` | Branch on `auto_compute`; reassign `params$obj`; remove dividers |
| `tests/testthat/test_report_builder.R` | Add integration tests (auto_compute TRUE + FALSE) |

No `R/*.R` files are touched in this step. The helpers (`.ensure_block_stats`,
`.check_required_stats`) were added in step 3.

## Definition of Done

1. The `render-blocks` chunk branches on `isTRUE(params$spec$auto_compute)`.
2. `params$obj` is reassigned with the return value of `.ensure_block_stats` before
   `knit_child` is called.
3. The two divider comments (`# ----- Reproducibility Header -----` and
   `# ----- Dynamic Block Rendering Engine -----`) are removed.
4. Integration test (auto_compute = TRUE): a spec containing `section_header` +
   `table_enrichment` + `plot_volcano` rendered on a fresh `.mock_obj(with_enrichment=FALSE)`
   produces an HTML file, and `grepl('fisher_tidy|Enrichment', html_text)` is TRUE.
5. Integration test (auto_compute = FALSE): a spec containing `plot_volcano` rendered on a
   fresh `.mock_obj(with_enrichment=FALSE)` fires `expect_error(..., 'requires')`.
6. All pre-existing tests in `test_report_builder.R` and `test_report.R` pass without modification.
7. No `R/*.R` files are touched.
8. TDD: tests written and committed (RED) before implementation (GREEN).

## Implementation Notes

- The `render-blocks` chunk uses `environment()` as the `envir` for `knit_child`. After
  reassigning `params$obj <- AlphaVaR:::.ensure_block_stats(...)`, the updated `params`
  list is visible to subsequent iterations of the for-loop because `params` lives in the
  chunk's local environment.
- The `auto_compute` integration test should `skip_if_not_installed` for rmarkdown/DT/yaml
  and `skip` if pandoc is unavailable, matching the pattern of existing integration tests.
- The hard-error integration test (auto_compute = FALSE) already exists as
  "modular engine hard-errors on missing stats" with `auto_compute` defaulting to FALSE.
  Add a complementary test that explicitly sets `auto_compute = FALSE` and verify it still
  errors — or verify the existing test still covers this after the Rmd change.
- The new auto_compute = TRUE integration test must verify HTML content (grep), not just
  file existence, to prove `.ensure_block_stats` actually ran.
