# Step 3 — Add `auto_compute` field + `.ensure_block_stats` helper (additive)

> Frozen plan. Do not edit after commit.

## Goal

Extend `new_report_spec` with an `auto_compute` logical field (default `FALSE`).
Set `auto_compute = TRUE` in `av_report_template_default()`. Round-trip through
YAML. Add the internal `.ensure_block_stats(obj, block_id, requires_stats)`
helper that auto-runs `av_calc_enrichment` when the enrichment key is required
but absent. Engine wiring (step 4) reads this flag; here we only build and test
the building blocks.

## Files

- `R/15_report_builder.R` — `new_report_spec`, `av_report_template_default`,
  `av_report_save_template`, `av_report_load_template`, new `.ensure_block_stats`
- `tests/testthat/test_report_builder.R` — new assertions in a "Step-3" block

## Definition of Done (mirrors orchestrator DoD)

1. `new_report_spec()` accepts `auto_compute` (default `FALSE`); stored as
   `spec$auto_compute`.
2. `av_report_template_default()` returns spec with `auto_compute == TRUE`.
3. `av_report_save_template` + `av_report_load_template` round-trip
   `auto_compute = TRUE` via YAML (`identical`).
4. `av_report_load_template` sets `auto_compute = raw$auto_compute %||% FALSE`
   when the key is absent (no error).
5. `.ensure_block_stats(obj, bid, requires_stats)` returns `obj` unchanged when
   `requires_stats` does not contain `"comparisons.enrichment"`.
6. `.ensure_block_stats` returns `obj` unchanged when
   `"comparisons.enrichment" %in% requires_stats` but enrichment is already
   non-NULL.
7. `.ensure_block_stats(obj, bid, "comparisons.enrichment")` calls
   `av_calc_enrichment(obj)` when enrichment is NULL; returned object has
   non-NULL `$stats$comparisons[["enrichment"]]`.
8. `.ensure_block_stats` is `@noRd` (internal); accessible via `:::` in tests.
9. `validate_report_spec()` still passes on `av_report_template_default()` —
   `auto_compute` is a top-level field, the block-param loop is unaffected.
10. All pre-existing tests in `test_report_builder.R` continue to pass without
    modification.
11. TDD: tests written first (separate test-commit), red → green captured.

## Implementation notes

- `new_report_spec(title, blocks, auto_compute = FALSE)` — add the parameter
  and store it in `spec$auto_compute`.
- `av_report_template_default()` passes `auto_compute = TRUE`.
- `av_report_save_template` / `av_report_load_template`: the `plain <-
  unclass(spec)` already serialises `auto_compute`; load side adds
  `auto_compute = raw$auto_compute %||% FALSE`.
- `.ensure_block_stats(obj, block_id, requires_stats)`: if
  `"comparisons.enrichment" %in% requires_stats &&
  is.null(obj$stats$comparisons[["enrichment"]])` then `obj <-
  av_calc_enrichment(obj)`. Return `obj`. `@noRd`.
- `validate_report_spec()` iterates `spec$blocks`; `auto_compute` is not a
  block field and is never touched by the validator — no change required.
