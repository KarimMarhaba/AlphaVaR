# Tests for av_overview_summary(), av_overview_breakdown() and
# av_calc_enrichment().
#
# Category values come from the shipped example file (av_real()); scores are
# hand-set or a fixed sequence so every expectation is computable on paper and
# identical on every run.

test_that("av_overview_summary returns AlphaVarOverview with correct structure", {
  dat <- dplyr::tibble(
    # The example locus carries two alleles at one position, so 10 rows hold
    # 2 distinct variant_ids.
    variant_id     = rep(av_real("variant_id"), each = 5),
    quantile_score = c(rep(0.1, 5), rep(0.9, 5)),
    output_type    = c(rep("ATAC", 5), rep("CHIP_HISTONE", 5)),
    gene_name      = "BCL11A"
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_overview_summary(obj)

  expect_s3_class(qc, "AlphaVarOverview")
  expect_named(qc, c("summary", "score_col", "mean_score", "median_score",
                     "balance_by", "breakdowns"))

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

  # variant_id row: 2 distinct alleles across the 10 rows
  vid <- qc$summary[qc$summary$field == "variant_id", ]
  expect_equal(vid$n_unique[[1L]], 2L)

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

test_that("av_overview_summary: variant_id n_unique counts distinct values, not rows", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), 5),
    quantile_score = seq(0.05, 0.95, length.out = 10)
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_overview_summary(obj)

  vid     <- qc$summary[qc$summary$field == "variant_id", ]
  entries <- qc$summary[qc$summary$field == "entries", ]
  expect_equal(vid$n_unique[[1L]],     2L)
  expect_equal(entries$n_unique[[1L]], 10L)
})

test_that("av_overview_summary uses active quantile_score column via get_sc()", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 2),
    quantile_score = c(0.1, 0.2, 0.3, 0.4),
    raw_score      = c(10, 20, 30, 40)
  )
  obj_q <- AlphaVarSet(dat)
  obj_r <- av_set_active_score(obj_q, "raw")

  qc_q <- av_overview_summary(obj_q)
  qc_r <- av_overview_summary(obj_r)

  expect_equal(qc_q$mean_score, mean(c(0.1, 0.2, 0.3, 0.4)))
  expect_equal(qc_r$mean_score, mean(c(10,  20,  30,  40)))
  expect_equal(qc_q$score_col, "quantile_score")
  expect_equal(qc_r$score_col, "raw_score")
})

test_that("av_overview_summary: n_missing and n_empty counted separately for tracked fields", {
  dat <- dplyr::tibble(
    variant_id     = rep_len(av_real("variant_id"), 5),
    quantile_score = c(1, 2, NA, 4, 5),
    output_type    = c("ATAC", NA, "", "  ", "DNASE")
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_overview_summary(obj)

  mod <- qc$summary[qc$summary$field == "output_type", ]
  expect_equal(mod$n_missing[[1L]], 1L)
  expect_equal(mod$n_empty[[1L]],   2L)
})

test_that("av_overview_summary: extra_cols werden beruecksichtigt", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 2),
    quantile_score = seq(0.05, 0.95, length.out = 4),
    # biosample_type is a real schema column outside the default tracked set,
    # so it only shows up when requested via extra_cols.
    biosample_type = c("cell_line", "tissue", NA, "cell_line")
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_overview_summary(obj, extra_cols = "biosample_type")

  expect_true("biosample_type" %in% qc$summary$field)
  cc <- qc$summary[qc$summary$field == "biosample_type", ]
  expect_equal(cc$n_unique[[1L]],  2L)
  expect_equal(cc$n_missing[[1L]], 1L)
})

test_that("av_overview_summary: pct_missing und pct_empty korrekt berechnet", {
  dat <- dplyr::tibble(
    variant_id     = rep_len(av_real("variant_id"), 5),
    quantile_score = seq(0.05, 0.95, length.out = 5),
    output_type    = c("ATAC", NA, "", "  ", "DNASE")
  )
  obj <- AlphaVarSet(dat)
  qc  <- av_overview_summary(obj)

  mod <- qc$summary[qc$summary$field == "output_type", ]
  expect_equal(mod$pct_missing[[1L]], 20)   # 1/5 * 100
  expect_equal(mod$pct_empty[[1L]],   40)   # 2/5 * 100

  entries <- qc$summary[qc$summary$field == "entries", ]
  expect_equal(entries$pct_unique[[1L]],  100)
  expect_equal(entries$pct_missing[[1L]],   0)
  expect_equal(entries$pct_empty[[1L]],     0)
})

test_that("av_overview_breakdown extended=TRUE haengt Score-Statistiken an", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 3),
    quantile_score = c(0.1, 0.2, 0.8, 0.9, 0.5, 0.6),
    output_type    = c("ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE", "ATAC", "CHIP_HISTONE")
  )
  obj <- AlphaVarSet(dat)
  bd  <- suppressWarnings(av_overview_breakdown(obj, "output_type", extended = TRUE))

  expect_true(all(c("mean", "median", "mode", "iqr", "min", "max", "range", "sd")
                  %in% names(bd)))
  atac_row <- bd[bd$element == "ATAC", ]
  expect_equal(atac_row$mean[[1L]], mean(c(0.1, 0.2, 0.5)), tolerance = 1e-9)
})

test_that("av_overview_breakdown extended=TRUE gibt Warning aus", {
  dat <- dplyr::tibble(
    variant_id     = rep_len(av_real("variant_id"), 3),
    quantile_score = seq(0.05, 0.95, length.out = 3),
    output_type    = c("ATAC", "ATAC", "CHIP_HISTONE")
  )
  obj <- AlphaVarSet(dat)
  expect_warning(av_overview_breakdown(obj, "output_type", extended = TRUE), "aggregated")
})

test_that("av_overview_breakdown returns per-level frequency table", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 3),
    quantile_score = seq(0.05, 0.95, length.out = 6),
    output_type    = c("ATAC", "ATAC", "CHIP_HISTONE", NA, "", "CHIP_HISTONE")
  )
  obj <- AlphaVarSet(dat)
  bd  <- av_overview_breakdown(obj, "output_type")

  expect_true(all(c("element", "count", "percent") %in% names(bd)))
  expect_true("(missing)" %in% bd$element)
  expect_true("(empty)"   %in% bd$element)
  expect_equal(sum(bd$percent), 100, tolerance = 1e-9)
})

test_that("av_overview_breakdown errors on unknown column", {
  dat <- dplyr::tibble(
    variant_id     = rep_len(av_real("variant_id"), 3),
    quantile_score = seq(0.05, 0.95, length.out = 3)
  )
  obj <- AlphaVarSet(dat)
  expect_error(av_overview_breakdown(obj, "nonexistent"), "not found")
})

test_that("av_overview_summary reports median_score and balanced label", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 3),
    quantile_score = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.9),
    output_type    = c("ATAC", "ATAC", "ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE")
  )
  obj <- AlphaVarSet(dat)

  qc_raw <- av_overview_summary(obj)
  expect_null(qc_raw$balance_by)
  expect_equal(qc_raw$mean_score,   mean(dat$quantile_score))
  expect_equal(qc_raw$median_score, stats::median(dat$quantile_score))

  # Balanced: ATAC mean = 0.25, CHIP_HISTONE mean = 0.7 -> across-element mean =
  # 0.475, which differs from the row-weighted unbalanced mean (ATAC dominates
  # with 4 rows).
  qc_bal <- av_overview_summary(obj, balance_by = "output_type")
  expect_equal(qc_bal$balance_by, "output_type")
  expect_equal(qc_bal$mean_score, mean(c(0.25, 0.7)))
  expect_false(isTRUE(all.equal(qc_bal$mean_score, qc_raw$mean_score)))
})

test_that("av_overview_summary validates balance_by", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 2),
    quantile_score = seq(0.05, 0.95, length.out = 4),
    output_type    = "ATAC"
  )
  obj <- AlphaVarSet(dat)
  expect_error(av_overview_summary(obj, balance_by = "nonexistent"), "Available columns")
  expect_error(av_overview_summary(obj, balance_by = "quantile_score"), "must differ")
})

test_that("av_overview_breakdown scores='both' returns raw and quantile columns", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 3),
    quantile_score = c(0.1, 0.2, 0.8, 0.9, 0.5, 0.6),
    raw_score      = c(1, 2, 8, 9, 5, 6),
    output_type    = c("ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE", "ATAC", "CHIP_HISTONE")
  )
  obj <- AlphaVarSet(dat)
  bd  <- suppressWarnings(av_overview_breakdown(obj, "output_type", extended = TRUE, scores = "both"))

  expect_true(all(c("mean_raw", "median_raw", "sd_raw",
                    "mean_quantile", "median_quantile", "sd_quantile") %in% names(bd)))
  atac_row <- bd[bd$element == "ATAC", ]
  expect_equal(atac_row$mean_raw[[1L]],      mean(c(1, 2, 5)),       tolerance = 1e-9)
  expect_equal(atac_row$mean_quantile[[1L]], mean(c(0.1, 0.2, 0.5)), tolerance = 1e-9)
})

test_that("av_overview_breakdown scores='both' warns and falls back when a score column is missing", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 2),
    quantile_score = c(0.1, 0.2, 0.8, 0.9),
    output_type    = c("ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE")
  )
  obj <- AlphaVarSet(dat)
  ws  <- testthat::capture_warnings(
    bd <- av_overview_breakdown(obj, "output_type", extended = TRUE, scores = "both")
  )
  expect_match(ws, "raw_score", all = FALSE)
  # Keeps the one present score, suffixed; no raw_* columns.
  expect_true(all(c("mean_quantile", "median_quantile", "sd_quantile") %in% names(bd)))
  expect_false(any(grepl("_raw$", names(bd))))
})

test_that("av_calc_enrichment computes Fisher-only results", {
  dat <- dplyr::tibble(
    variant_id     = rep_len(av_real("variant_id"), 20),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type    = c(rep("ATAC", 10), rep("CHIP_TF", 10))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, threshold = 0.5)

  expect_true("comparisons" %in% names(obj$stats))
  expect_true("enrichment" %in% names(obj$stats$comparisons))
  enrich <- obj$stats$comparisons[["enrichment"]]
  expect_true("fisher_tidy" %in% names(enrich))
  expect_false("results_tidy" %in% names(enrich))
  expect_true("params" %in% names(enrich))
  expect_true(all(c("p_raw", "p_adj", "log2OR", "or", "n_obs", "n_hits")
                  %in% names(enrich$fisher_tidy)))

  res <- enrich$fisher_tidy
  expect_gt(res[res$group == "CHIP_TF", ]$log2OR, 0)
  expect_lt(res[res$group == "ATAC", ]$log2OR, 0)
})

test_that("av_calc_enrichment default threshold is score-aware", {
  dat <- dplyr::tibble(
    variant_id     = rep_len(av_real("variant_id"), 20),
    quantile_score = c(rep(0.10, 10), rep(0.995, 10)),
    raw_score      = c(rep(-0.2, 10), rep(3.0, 10)),
    output_type    = c(rep("ATAC", 10), rep("CHIP_TF", 10))
  )
  obj <- AlphaVarSet(dat)  # active score defaults to quantile_score

  # quantile_score: top-5% default (.AV_Q_DEFAULT = 0.95)
  obj_q <- av_calc_enrichment(obj, group_by = "output_type")
  expect_equal(obj_q$stats$comparisons[["enrichment"]]$params$threshold, 0.95)

  # raw_score: no defensible default -> 0.5 fallback + warning.
  # rlib_warning_verbosity = "verbose" defeats the .frequency = "once" guard.
  obj_raw <- av_set_active_score(obj, "raw")
  withr::local_options(rlib_warning_verbosity = "verbose")
  expect_warning(
    obj_r <- av_calc_enrichment(obj_raw, group_by = "output_type"),
    "no defensible default"
  )
  expect_equal(obj_r$stats$comparisons[["enrichment"]]$params$threshold, 0.5)

  # An explicit threshold is always honored and emits no warning.
  expect_no_warning(
    obj_e <- av_calc_enrichment(obj_raw, group_by = "output_type", threshold = 1.5)
  )
  expect_equal(obj_e$stats$comparisons[["enrichment"]]$params$threshold, 1.5)
})


test_that("av_calc_enrichment keeps two enrichments side by side under distinct keys", {
  obj <- av_test_obj()

  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.95)
  # The example file carries four rows without a biosample_name; the NA-drop
  # warning is asserted in the import tests, not here.
  obj <- suppressWarnings(
    av_calc_enrichment(obj, group_by = "biosample_name", threshold = 0.95,
                       key = "enrichment_by_biosample")
  )

  expect_true(all(c("enrichment", "enrichment_by_biosample")
                  %in% names(obj$stats$comparisons)))
  expect_equal(obj$stats$comparisons[["enrichment"]]$params$group_by, "output_type")
  expect_equal(obj$stats$comparisons[["enrichment_by_biosample"]]$params$group_by,
               "biosample_name")

  by_type <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
  by_bio  <- obj$stats$comparisons[["enrichment_by_biosample"]]$fisher_tidy
  expect_true(all(as.character(by_type$group) %in% av_real("output_type")))
  expect_gt(nrow(by_bio), nrow(by_type))
})

test_that("av_calc_enrichment writes to 'enrichment' when no key is given", {
  obj <- av_calc_enrichment(av_test_obj(), group_by = "output_type",
                            threshold = 0.95)
  expect_identical(names(obj$stats$comparisons), "enrichment")
})

test_that("av_calc_enrichment rejects an unusable key", {
  obj <- av_test_obj()
  expect_error(av_calc_enrichment(obj, threshold = 0.95, key = ""),
               "single non-empty character")
  expect_error(av_calc_enrichment(obj, threshold = 0.95, key = c("a", "b")),
               "single non-empty character")
})
