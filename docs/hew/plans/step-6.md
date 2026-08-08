# Step 6 — Align Shiny Builder and docs to the unified engine

> Frozen plan — do not edit while implementing.

## Goal

Touch-only step: remove the section-divider banners from
`R/17_shiny_report_builder.R`, verify the generate and init paths are
correct, update `CLAUDE.md` to describe the unified dispatch, and add a
new paragraph to `vignettes/AlphaVaR.Rmd`. Add three new tests to
`tests/testthat/test_shiny_report_builder.R` covering `auto_compute`
semantics (default TRUE, YAML roundtrip, and user-spec FALSE).

No UX redesign (TASK_16 deferred). No new exported functions.

## Files changed

| File | Action |
|---|---|
| `R/17_shiny_report_builder.R` | Remove `# ===` and `# ---` section-divider banners |
| `CLAUDE.md` | Update Reporting Engine section + $stats invalidation trailing sentence |
| `vignettes/AlphaVaR.Rmd` | Add reporting paragraph (zero-setup, custom spec, Shiny builder) |
| `tests/testthat/test_shiny_report_builder.R` | Add three new tests for auto_compute semantics |

## DoD (from master plan Step 6 + step-instructions)

1. TDD: tests written first (separate test-commit), red -> green captured.
2. `R/17_shiny_report_builder.R`: all `# ===` and `# ---` section-divider banners removed.
3. `R/17_shiny_report_builder.R`: generate path still calls
   `av_create_report(obj, output_file=file, open=FALSE, custom_template=spec)`.
4. `R/17_shiny_report_builder.R`: `current_spec` still initialises to
   `av_report_template_default()`.
5. `CLAUDE.md` $stats Invalidation trailing sentence updated to unified contract.
6. `CLAUDE.md` Reporting Engine section rewritten for unified dispatch; no
   mention of `report_master.Rmd` or "legacy".
7. `vignettes/AlphaVaR.Rmd` existing `av_create_report(obj, ...)` example
   remains valid and `eval=FALSE`.
8. `vignettes/AlphaVaR.Rmd` new paragraph explains zero-setup, custom spec,
   and Shiny Report Builder.
9. Test: `'default template carries auto_compute = TRUE'`.
10. Test: `'YAML roundtrip in Shiny context preserves auto_compute = TRUE'`.
11. Test: `'spec saved from Shiny then loaded has auto_compute = FALSE when
    original auto_compute was FALSE'`.
12. `devtools::test(filter='shiny_report_builder')` green after impl commit.
13. `devtools::test(filter='report')` and `devtools::test(filter='report_builder')`
    still green (no regressions).
14. `grep -r 'report_master' R/ inst/ tests/ vignettes/` returns no hits.
15. `grep -r 'legacy engine' CLAUDE.md` returns no hits after doc update.
