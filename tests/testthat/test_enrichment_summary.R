test_that("av_table_enrichment_summary joins fisher and shift on group", {
  dat <- dplyr::tibble(
    variant_id = 1:60,
    quantile_score = c(rep(0.1, 20), rep(0.5, 20), rep(0.9, 20)),
    output_type = c(rep("ModA", 20), rep("ModB", 20), rep("ModC", 20))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
  obj <- av_calc_shift(obj, group_by = "output_type")

  tbl <- av_table_enrichment_summary(obj)

  expect_true(all(c("group", "n_obs", "n_hits", "or", "log2OR",
                    "fisher_p_adj", "fisher_neg_log10_fdr",
                    "n_group", "n_rest", "median_diff",
                    "wilcox_effect_size", "wilcox_p_adj",
                    "significance_stars") %in% names(tbl)))
  expect_equal(nrow(tbl), 3L)
  expect_true(all(c("ModA", "ModB", "ModC") %in% tbl$group))
})


test_that("av_table_enrichment_summary errors when enrichment slot missing", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_shift(obj)
  expect_error(av_table_enrichment_summary(obj), "Enrichment slot missing")
})


test_that("av_table_enrichment_summary errors when shift slot missing", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj)
  expect_error(av_table_enrichment_summary(obj), "Shift slot missing")
})


test_that("av_table_enrichment_summary errors on group_by mismatch", {
  dat <- dplyr::tibble(
    variant_id = 1:60,
    quantile_score = runif(60),
    output_type = rep(c("ModA", "ModB", "ModC"), each = 20),
    tissue = rep(c("T1", "T2"), 30)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, group_by = "output_type")
  obj <- av_calc_shift(obj, group_by = "tissue")
  expect_error(av_table_enrichment_summary(obj), "Mismatched group_by")
})
