# Step 5 — Unify dispatch; delete `report_master.Rmd` and `.locate_legacy_template`

> Frozen plan — do not edit while implementing.

## Goal

Collapse the two-branch dispatch in `av_create_report()` into four explicit, clean cases.
Delete `report_master.Rmd` and `.locate_legacy_template()`. Update roxygen. The zero-setup
`av_create_report(obj)` contract must stay intact via the default spec's `auto_compute = TRUE`.

## Files changed

| File | Action |
|---|---|
| `R/14_report.R` | Rewrite dispatch; delete `.locate_legacy_template`; update roxygen |
| `inst/rmd/report_master.Rmd` | Delete from repository |
| `tests/testthat/test_report.R` | Rewrite: NULL-path zero-setup + .Rmd passthrough |
| `tests/testthat/test_report_builder.R` | Replace legacy-mode test with .Rmd-passthrough |

## New dispatch logic

```
custom_template == NULL
  -> spec <- av_report_template_default()
  -> inject top_n_genes into gene_deep_dive params
  -> render report_modular.Rmd with params(obj, spec)

inherits(custom_template, "AlphaVarReportSpec")
  -> validate_report_spec(spec)
  -> render report_modular.Rmd with params(obj, spec)

is.character(custom_template) && ext %in% c("yaml","yml")
  -> av_report_load_template(custom_template) -> spec
  -> render report_modular.Rmd with params(obj, spec)

is.character(custom_template) && ext %in% c("rmd","r")  (passthrough)
  -> rmarkdown::render(custom_template, params=list(obj=obj, top_n_genes=top_n_genes))
```

## DoD (from master plan, section 2 + step-instructions)

1. TDD: tests first (separate test-commit), red -> green captured.
2. NULL path: `av_report_template_default()`, inject `top_n_genes`, route to `.locate_modular_template()` + `rmarkdown::render()`. No `av_calc_enrichment()` call remains in `R/14_report.R`.
3. `AlphaVarReportSpec` path: `validate_report_spec(spec)`, modular engine.
4. `.yaml`/`.yml` path: `av_report_load_template()` -> validate -> modular engine.
5. `.Rmd`/`.rmd` path: render supplied path directly, `params = list(obj=obj, top_n_genes=top_n_genes)`.
6. `.locate_legacy_template()` deleted. Legacy else-branch deleted. `use_modular` flag removed.
7. `inst/rmd/report_master.Rmd` deleted from repo.
8. Roxygen updated: four modes; no 'legacy'/'report_master.Rmd' references.
9. `devtools::document()` run; NAMESPACE + man/av_create_report.Rd updated.
10. `grep -r 'report_master' R/ tests/ inst/` returns zero hits.
11. `test_report.R` rewritten: (a) NULL zero-setup test — fresh obj, enrichment in HTML; (b) .Rmd passthrough test.
12. `test_report_builder.R` legacy-mode test (lines 531-556) -> .Rmd passthrough integration test.
13. Pre-existing green tests in `test_report_builder.R` remain green.
14. `av_export_pdf()` unchanged (delegates to `av_create_report`).
15. No section-divider comments in `R/14_report.R`.
