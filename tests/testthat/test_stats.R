test_that("QC summary works", {
  # Mock Data
  dat <- dplyr::tibble(
    variant_id = 1:10,
    score = c(rep(0.1, 5), rep(0.9, 5)), # 5 Low, 5 High
    modality = c(rep("A", 5), rep("B", 5)),
    gene = "G1"
  )
  obj <- AlphaVarSet(dat)
  
  qc <- av_qc_summary(obj)
  expect_equal(qc$n_entries, 10)    # Total rows (entries)
  expect_equal(qc$n_variants, 10)   # Legacy column preserved
  expect_equal(qc$mean_score, 0.5)
})

test_that("Enrichment calculation works", {
  # Create a scenario where Modality B is clearly enriched (all 0.9)
  # Modality A is depleted (all 0.1)
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = c(rep(0.1, 10), rep(0.9, 10)),
    modality = c(rep("ModA", 10), rep("ModB", 10))
  )
  obj <- AlphaVarSet(dat)

  # Run Stats
  obj <- av_calc_enrichment(obj, threshold = 0.5)

  # Check new unified structure
  expect_true("comparisons" %in% names(obj$stats))
  expect_true("enrichment" %in% names(obj$stats$comparisons))
  enrich <- obj$stats$comparisons[["enrichment"]]
  expect_true("fisher_tidy" %in% names(enrich))
  expect_true("results_tidy" %in% names(enrich))
  expect_true("params" %in% names(enrich))

  # Check Logic: ModB should have high Log2OR (positive)
  res <- enrich$fisher_tidy
  mod_b <- res[res$group == "ModB", ]
  mod_a <- res[res$group == "ModA", ]

  expect_gt(mod_b$log2OR, 0) # Should be positive
  expect_lt(mod_a$log2OR, 0) # Should be negative

  # Wilcoxon check: effect_size and significance_stars must be present
  w_res <- enrich$results_tidy
  expect_true("effect_size" %in% names(w_res))
  expect_true("significance_stars" %in% names(w_res))
  diff_b <- w_res[w_res$group == "ModB", ]$median_diff
  expect_gt(diff_b, 0)
})

test_that("av_calc_enrichment respects abs_score parameter", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = c(rep(-0.9, 10), rep(0.3, 10)),
    modality = c(rep("ModA", 10), rep("ModB", 10))
  )
  obj <- AlphaVarSet(dat)

  # abs_score = TRUE: ModA has high absolute scores
  obj_abs <- av_calc_enrichment(obj, threshold = 0.5, abs_score = TRUE)
  w_abs <- obj_abs$stats$comparisons[["enrichment"]]$results_tidy

  # abs_score = FALSE: ModA has negative raw scores (low rank)
  obj_raw <- av_calc_enrichment(obj, threshold = 0.5, abs_score = FALSE)
  w_raw <- obj_raw$stats$comparisons[["enrichment"]]$results_tidy

  # With abs_score, ModA should have positive median_diff (higher absolute values)
  expect_gt(w_abs[w_abs$group == "ModA", ]$median_diff, 0)
  # Without abs_score, ModA should have negative median_diff (negative raw scores)
  expect_lt(w_raw[w_raw$group == "ModA", ]$median_diff, 0)
})