# Contract tests run on the shipped AlphaGenome file (av_test_obj(), 2676 rows).
# They assert schema, storage paths and key naming, none of which depend on
# hand-set numbers, so there is nothing to gain from a synthetic table and
# everything to lose: the previous fixture crossed invented biosample names
# ("Brain", "Heart", "Liver") with gene_name, a pairing AlphaGenome never emits.
#
# The stratification used below is biosample_type x output_type. gene_name is
# deliberately not the compare_by column: in real output it is populated only for
# the gene-linked modalities (RNA_SEQ, SPLICE_*), so crossing it with output_type
# leaves most cells below the min_n = 5 guard.


test_that("AlphaVarSet structural invariant", {
  obj <- av_test_obj()
  expect_s3_class(obj, "AlphaVarSet")
  expect_s3_class(obj$data, "tbl_df")
  expect_type(obj$stats, "list")
  expect_type(obj$meta, "list")
  expect_true("active_score" %in% names(obj$meta))
  expect_true(obj$meta$active_score %in% c("quantile_score", "raw_score"))
})


test_that("comparison results carry raw and adjusted p-values plus effect size", {
  obj <- av_test_obj()
  # Both warnings are contract-mandated on this file: 4 rows carry NA metadata,
  # and CONTACT_MAPS/SPLICE_SITES fall under min_n = 5. Asserting them keeps the
  # NA-reporting requirement under test instead of letting it drift.
  res <- NULL
  expect_warning(
    expect_warning(
      res <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "output_type"),
      "Dropped 4 of 2676 rows"
    ),
    "insufficient sample size"
  )
  comp <- res$stats$comparisons[[1L]]

  required <- c("p_val", "p_adj", "n_1", "n_2", "effect_size", "method")
  missing <- setdiff(required, names(comp$results_tidy))
  expect_true(
    length(missing) == 0L,
    info = paste("missing required cols:", paste(missing, collapse = ", "))
  )
  expect_true(all(c("method", "global_p", "results_tidy", "params") %in% names(comp)))
})


test_that("av_compare_against_reference results carry adjusted p plus effect size", {
  obj <- av_test_obj()
  res <- NULL
  expect_warning(
    expect_warning(
      res <- av_compare_against_reference(
        obj,
        group_by = "biosample_type",
        reference_level = "cell_line",
        compare_by = "output_type"
      ),
      "Dropped 4 of 2676 rows"
    ),
    "reference group n < 5"
  )
  comp <- res$stats$comparisons[[1L]]
  required <- c("p_val", "p_adj", "n_1", "n_2", "effect_size", "method")
  missing <- setdiff(required, names(comp$results_tidy))
  expect_true(
    length(missing) == 0L,
    info = paste("missing required cols:", paste(missing, collapse = ", "))
  )
})


test_that("Fisher enrichment results carry log2OR, raw and adjusted p", {
  obj <- av_test_obj()
  res <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
  fish <- res$stats$comparisons[["enrichment"]]
  required <- c("group", "n_obs", "n_hits", "log2OR", "p_raw", "p_adj")
  missing <- setdiff(required, names(fish$fisher_tidy))
  expect_true(
    length(missing) == 0L,
    info = paste("missing required cols:", paste(missing, collapse = ", "))
  )
})


test_that("comparison keys follow naming convention", {
  obj <- av_test_obj()
  # The NA-drop and min_n warnings these two emit are asserted in the tests
  # above; here only the key names are under test.
  obj <- suppressWarnings(av_compare_groups(obj, group_by = "biosample_type", compare_by = "output_type"))
  obj <- suppressWarnings(av_compare_against_reference(obj, group_by = "biosample_type", reference_level = "cell_line", compare_by = "output_type"))
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  key_re <- "^([a-z_]+)_by_([a-z_]+)$|^([a-z_]+)_vs_([A-Za-z0-9_]+)_by_([a-z_]+)$|^enrichment$"
  keys <- names(obj$stats$comparisons)
  bad <- keys[!grepl(key_re, keys)]
  expect_true(
    length(bad) == 0L,
    info = paste("keys violating naming convention:", paste(bad, collapse = ", "))
  )
})


test_that("retired stats path \\$stats\\$enrichment is not written by any av_calc_* function", {
  obj <- av_test_obj()
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
  expect_false(
    "enrichment" %in% names(obj$stats),
    info = "enrichment must live under $stats$comparisons[[\"enrichment\"]], not $stats$enrichment"
  )
})


test_that("retired multiplicative-AVI columns are never written to \\$stats", {
  obj <- av_test_obj()
  obj <- av_map_targets(obj)
  obj <- suppressWarnings(av_prioritize(obj))

  retired <- c("alphavar_index", "confidence_modifier", "decay_factor",
               "weight_region", "weight_modality", "weight_biosample")
  all_cols <- unlist(lapply(obj$stats, function(slot) {
    if (is.list(slot)) unlist(lapply(slot, names)) else names(slot)
  }), use.names = FALSE)
  expect_false(
    any(retired %in% all_cols),
    info = "the retired composite AVI columns must never reappear in $stats"
  )
})


test_that("get_sc returns the active score column name", {
  obj <- av_test_obj()
  expect_equal(get_sc(obj), "quantile_score")
  obj2 <- av_set_active_score(obj, "raw")
  expect_equal(get_sc(obj2), "raw_score")
})
