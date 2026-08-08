# Step 2 Plan — Per-parameter type checking in validate_report_spec (TASK_24)

> Frozen. Written before implementation. Do not edit.

## Goal

Extend `validate_report_spec()` in `R/15_report_builder.R` to validate each
supplied (non-NULL) parameter value against the type declared in the registry.
Unknown param names also error. NULL values are always accepted (NULL = "use
default" convention). No other behaviour changes.

## Files touched

- `R/15_report_builder.R` — `validate_report_spec()` body
- `tests/testthat/test_report_builder.R` — new type-check assertions

## Specific changes

### `validate_report_spec()` extension

Within the existing per-block loop, after the `!is.list(blk$params)` guard,
add a second inner loop over the names of `blk$params`:

1. **Unknown param name** — if a param name is not in `registry[[bid]]$params`,
   abort with a message that includes: block index `i`, `block_id`, and the
   unknown param name.

2. **Type mismatch** — for each supplied param value that is **not** NULL:
   - Retrieve `declared_type <- registry[[bid]]$params[[pname]]$type`.
   - Map declared type to a check function:
     - `"integer"` or `"numeric"` → `is.numeric`
     - `"logical"` → `is.logical`
     - `"character"` → `is.character`
   - If the check fails, abort with a message that includes: block index `i`,
     `block_id`, param name, declared type, and `class(value)`.

3. **NULL is always accepted** — skip the type check when the supplied value is
   `NULL`, regardless of declared type.

4. **No check for params not in `reg$params`** — already handled by the
   unknown-name guard above (which fires first).

Implementation sketch (placed just after the existing `!is.list(blk$params)` guard):

```r
if (!is.null(blk$params)) {
  reg_params <- registry[[blk$block_id]]$params
  for (pname in names(blk$params)) {
    if (!pname %in% names(reg_params)) {
      rlang::abort(paste0(
        "Block ", i, " ('", blk$block_id, "'): unknown param '", pname, "'."
      ))
    }
    val <- blk$params[[pname]]
    if (!is.null(val)) {
      dtype <- reg_params[[pname]]$type
      ok <- switch(dtype,
        integer   = is.numeric(val),
        numeric   = is.numeric(val),
        logical   = is.logical(val),
        character = is.character(val),
        TRUE  # unknown type: skip
      )
      if (!ok) {
        rlang::abort(paste0(
          "Block ", i, " ('", blk$block_id, "'): param '", pname,
          "' declared type '", dtype, "' but got class '",
          paste(class(val), collapse = "/"), "'."
        ))
      }
    }
  }
}
```

### What does NOT change

- The outer class/title/blocks-is.list checks remain intact.
- `is.list(blk$params)` guard (non-list params error) remains.
- All existing tests continue to pass unmodified.

## TDD order

1. Write new test cases in `tests/testthat/test_report_builder.R`
   (unknown param name; wrong type integer instead of character; wrong type
   character instead of logical; NULL accepted for typed param; default spec +
   YAML roundtrip still pass). Commit as `test(step-2): validate_report_spec
   per-param type checking (RED)`.
2. Run tests — confirm they fail (RED).
3. Implement the change in `validate_report_spec()`. Commit as
   `refactor(report): validate_report_spec per-param type checking (step-2)`.
4. Run tests — confirm GREEN.

## Definition of Done

1. `validate_report_spec()` errors when a block supplies a param name not
   present in the registry entry — error message contains block index,
   block_id, and the unknown param name.
2. `validate_report_spec()` errors when a supplied non-NULL param value fails
   its declared type check (`integer`/`numeric` → `is.numeric`; `logical` →
   `is.logical`; `character` → `is.character`) — error message contains block
   index, block_id, param name, declared type, and `class()`.
3. `validate_report_spec()` accepts NULL for any param regardless of declared
   type.
4. `validate_report_spec()` still passes on `av_report_template_default()`
   without error.
5. `validate_report_spec()` still passes on a round-tripped YAML spec
   (`av_report_save_template` → `av_report_load_template`) without error.
6. All pre-existing `validate_report_spec` tests (non-spec object, missing
   block_id, invalid block_id, non-list params) continue to pass unchanged.
7. TDD: tests written first (separate test-commit before impl), meaningfully
   cover the change, red→green captured.
