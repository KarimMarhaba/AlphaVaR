test_that("av_qc_summary returns AlphaVarQC with correct structure", {
  dat <- dplyr::tibble(
    variant_id = 1:10,
    quantile_score      = c(rep(0.1, 5), rep(0.9, 5)),
    output_type   = c(rep("A", 5), rep("B", 5)),
    gene_name       = "G1"
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj)

  expect_s3_class(qc, "AlphaVarQC")
  expect_named(qc, c("summary", "score_col", "mean_score", "breakdowns"))

  # $summary: tibble with correct columns (absolute + relative)
  expect_true(is.data.frame(qc$summary))
  expect_equal(names(qc$summary),
               c("field", "n_unique", "pct_unique", "n_missing", "pct_missing",
                 "n_empty", "pct_empty"))

  # entries row
  entries <- qc$summary[qc$summary$field == "entries", ]
  expect_equal(nrow(entries), 1L)
  expect_equal(entries$n_unique[[1L]],  10L)
  expect_equal(entries$n_missing[[1L]], 0L)
  expect_equal(entries$n_empty[[1L]],   0L)

  # variant_id row: 10 distinct (all unique)
  vid <- qc$summary[qc$summary$field == "variant_id", ]
  expect_equal(vid$n_unique[[1L]], 10L)

  # output_type row: 2 distinct values
  mod <- qc$summary[qc$summary$field == "output_type", ]
  expect_equal(mod$n_unique[[1L]], 2L)
  expect_equal(mod$n_missing[[1L]], 0L)

  # gene_name row: 1 distinct value
  gn <- qc$summary[qc$summary$field == "gene_name", ]
  expect_equal(gn$n_unique[[1L]], 1L)

  # scalar slots
  expect_equal(qc$score_col,  "quantile_score")
  expect_equal(qc$mean_score, 0.5)
  expect_true(is.list(qc$breakdowns))
})

test_that("av_qc_summary: variant_id n_unique counts distinct values, not rows", {
  dat <- dplyr::tibble(
    variant_id = rep(paste0("v", 1:5), 2),
    quantile_score      = runif(10)
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj)

  vid     <- qc$summary[qc$summary$field == "variant_id", ]
  entries <- qc$summary[qc$summary$field == "entries", ]
  expect_equal(vid$n_unique[[1L]],     5L)
  expect_equal(entries$n_unique[[1L]], 10L)
})

test_that("av_qc_summary uses active quantile_score column via get_sc()", {
  dat <- dplyr::tibble(
    variant_id = 1:4,
    quantile_score      = c(0.1, 0.2, 0.3, 0.4),
    raw_score  = c(10, 20, 30, 40)
  )
  obj_q <- AlphaVarSet(dat)
  obj_r <- av_set_active_score(obj_q, "raw")

  qc_q <- av_qc_summary(obj_q)
  qc_r <- av_qc_summary(obj_r)

  expect_equal(qc_q$mean_score, mean(c(0.1, 0.2, 0.3, 0.4)))
  expect_equal(qc_r$mean_score, mean(c(10,  20,  30,  40)))
  expect_equal(qc_q$score_col, "quantile_score")
  expect_equal(qc_r$score_col, "raw_score")
})

test_that("av_qc_summary: n_missing and n_empty counted separately for tracked fields", {
  dat <- dplyr::tibble(
    variant_id = 1:5,
    quantile_score      = c(1, 2, NA, 4, 5),
    output_type   = c("A", NA, "", "  ", "B")
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj)

  mod <- qc$summary[qc$summary$field == "output_type", ]
  expect_equal(mod$n_missing[[1L]], 1L)
  expect_equal(mod$n_empty[[1L]],   2L)
})

test_that("av_qc_summary: extra_cols werden beruecksichtigt", {
  dat <- dplyr::tibble(
    variant_id = 1:4,
    quantile_score      = runif(4),
    custom_col = c("X", "Y", NA, "X")
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj, extra_cols = "custom_col")

  expect_true("custom_col" %in% qc$summary$field)
  cc <- qc$summary[qc$summary$field == "custom_col", ]
  expect_equal(cc$n_unique[[1L]],  2L)
  expect_equal(cc$n_missing[[1L]], 1L)
})

test_that("av_qc_summary: pct_missing und pct_empty korrekt berechnet", {
  dat <- dplyr::tibble(
    variant_id = 1:5,
    quantile_score      = runif(5),
    output_type   = c("A", NA, "", "  ", "B")
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_qc_summary(obj)

  mod <- qc$summary[qc$summary$field == "output_type", ]
  expect_equal(mod$pct_missing[[1L]], 20)   # 1/5 * 100
  expect_equal(mod$pct_empty[[1L]],   40)   # 2/5 * 100

  entries <- qc$summary[qc$summary$field == "entries", ]
  expect_equal(entries$pct_unique[[1L]],  100)
  expect_equal(entries$pct_missing[[1L]],   0)
  expect_equal(entries$pct_empty[[1L]],     0)
})

test_that("av_qc_breakdown extended=TRUE haengt Score-Statistiken an", {
  dat <- dplyr::tibble(
    variant_id = 1:6,
    quantile_score      = c(0.1, 0.2, 0.8, 0.9, 0.5, 0.6),
    output_type   = c("A", "A", "B", "B", "A", "B")
  )
  obj <- AlphaVarSet(dat)
  bd  <- suppressWarnings(av_qc_breakdown(obj, "output_type", extended = TRUE))

  expect_true(all(c("mean", "median", "mode", "iqr", "min", "max", "range", "sd")
                  %in% names(bd)))
  a_row <- bd[bd$level == "A", ]
  expect_equal(a_row$mean[[1L]], mean(c(0.1, 0.2, 0.5)), tolerance = 1e-9)
})

test_that("av_qc_breakdown extended=TRUE gibt Warning aus", {
  dat <- dplyr::tibble(variant_id = 1:3, quantile_score = runif(3), output_type = c("A", "A", "B"))
  obj <- AlphaVarSet(dat)
  expect_warning(av_qc_breakdown(obj, "output_type", extended = TRUE), "aggregated")
})

test_that("av_qc_breakdown returns per-level frequency table", {
  dat <- dplyr::tibble(
    variant_id = 1:6,
    quantile_score      = runif(6),
    output_type   = c("A", "A", "B", NA, "", "B")
  )
  obj <- AlphaVarSet(dat)
  bd  <- av_qc_breakdown(obj, "output_type")

  expect_true(all(c("level", "count", "percent") %in% names(bd)))
  expect_true("(missing)" %in% bd$level)
  expect_true("(empty)"   %in% bd$level)
  expect_equal(sum(bd$percent), 100, tolerance = 1e-9)
})

test_that("av_qc_breakdown errors on unknown column", {
  dat <- dplyr::tibble(variant_id = 1:3, quantile_score = runif(3))
  obj <- AlphaVarSet(dat)
  expect_error(av_qc_breakdown(obj, "nonexistent"), "not found")
})

test_that("Enrichment calculation works", {
  # Create a scenario where Modality B is clearly enriched (all 0.9)
  # Modality A is depleted (all 0.1)
  dat <- dplyr::tibble(
    variant_id = 1:20,
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = c(rep("ModA", 10), rep("ModB", 10))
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
    quantile_score = c(rep(-0.9, 10), rep(0.3, 10)),
    output_type = c(rep("ModA", 10), rep("ModB", 10))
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
