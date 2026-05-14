test_that("av_qc_summary returns AlphaVarQC with overview/numeric/categorical components", {
  dat <- dplyr::tibble(
    variant_id = 1:10,
    score      = c(rep(0.1, 5), rep(0.9, 5)),
    modality   = c(rep("A", 5), rep("B", 5)),
    gene       = "G1"
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj)

  expect_s3_class(qc, "AlphaVarQC")
  expect_named(qc, c("overview", "numeric", "categorical"))

  # overview: 1-row wide tibble
  expect_equal(nrow(qc$overview), 1L)
  expect_equal(qc$overview$n_entries,    10L)
  expect_equal(qc$overview$n_variants,   10L)
  expect_equal(qc$overview$n_modalities,  2L)
  expect_equal(qc$overview$n_genes,       1L)
  expect_equal(qc$overview$mean_score,    0.5)
  expect_equal(qc$overview$score_col,     "score")

  # numeric: one row per numeric column; all stat columns present
  expect_true("column" %in% names(qc$numeric))
  expect_true(all(c("mean", "median", "mode", "iqr", "min", "max", "range", "sd", "n_missing")
                  %in% names(qc$numeric)))
  score_row <- qc$numeric[qc$numeric$column == "score", ]
  expect_equal(score_row$min,       0.1)
  expect_equal(score_row$max,       0.9)
  expect_equal(score_row$n_missing, 0L)

  # categorical: one row per non-numeric column
  expect_true(all(c("column", "n_unique", "n_missing", "n_empty") %in% names(qc$categorical)))
  mod_row <- qc$categorical[qc$categorical$column == "modality", ]
  expect_equal(mod_row$n_unique,  2L)
  expect_equal(mod_row$n_missing, 0L)
})

test_that("av_qc_summary: n_variants counts distinct variant_ids, not rows", {
  dat <- dplyr::tibble(
    variant_id = rep(paste0("v", 1:5), 2),
    score      = runif(10)
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj)
  expect_equal(qc$overview$n_variants, 5L)
  expect_equal(qc$overview$n_entries,  10L)
})

test_that("av_qc_summary uses active score column via get_sc()", {
  dat <- dplyr::tibble(
    variant_id = 1:4,
    score      = c(0.1, 0.2, 0.3, 0.4),
    raw_score  = c(10, 20, 30, 40)
  )
  obj_q <- AlphaVarSet(dat)
  obj_r <- av_set_active_score(obj_q, "raw")

  qc_q <- av_qc_summary(obj_q)
  qc_r <- av_qc_summary(obj_r)

  expect_equal(qc_q$overview$mean_score, mean(c(0.1, 0.2, 0.3, 0.4)))
  expect_equal(qc_r$overview$mean_score, mean(c(10,  20,  30,  40)))
  expect_equal(qc_q$overview$score_col, "score")
  expect_equal(qc_r$overview$score_col, "raw_score")
})

test_that("av_qc_summary: n_missing and n_empty are counted separately", {
  dat <- dplyr::tibble(
    variant_id = 1:5,
    score      = c(1, 2, NA, 4, 5),
    label      = c("A", NA, "", "  ", "B")
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj)

  expect_equal(qc$numeric[qc$numeric$column == "score", ]$n_missing, 1L)

  lbl <- qc$categorical[qc$categorical$column == "label", ]
  expect_equal(lbl$n_missing, 1L)
  expect_equal(lbl$n_empty,   2L)
})

test_that("av_qc_breakdown returns per-level frequency table", {
  dat <- dplyr::tibble(
    variant_id = 1:6,
    score      = runif(6),
    modality   = c("A", "A", "B", NA, "", "B")
  )
  obj <- AlphaVarSet(dat)
  bd  <- av_qc_breakdown(obj, "modality")

  expect_true(all(c("level", "count", "percent") %in% names(bd)))
  expect_true("(missing)" %in% bd$level)
  expect_true("(empty)"   %in% bd$level)
  expect_equal(sum(bd$percent), 100, tolerance = 1e-9)
})

test_that("av_qc_breakdown errors on unknown column", {
  dat <- dplyr::tibble(variant_id = 1:3, score = runif(3))
  obj <- AlphaVarSet(dat)
  expect_error(av_qc_breakdown(obj, "nonexistent"), "not found")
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