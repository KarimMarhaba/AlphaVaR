# Tests for TASK_09: Score Switching (Quantile vs Raw)
#
# Every fixture draws its vocabulary from the shipped AlphaGenome example:
# real output_type modalities (ATAC, CHIP_HISTONE, ...), the two real
# rs1427407 alleles, real gene symbols. Scores are hand-set through
# av_test_fixture() where an assertion depends on their exact values, so no
# test here depends on an unseeded random draw.

# --- av_get_scores() accessor --------------------------------------------------

test_that("av_get_scores returns quantile scores by default", {
  obj <- av_test_fixture(
    modalities = c("ATAC", "CHIP_TF", "CAGE"),
    scores     = c(-0.5, 0.8, 0.3),
    raw_scores = c(-2.1, 4.5, 1.0),
    variants   = av_real("variant_id")[1]
  )

  result <- av_get_scores(obj)
  expect_equal(result, c(-0.5, 0.8, 0.3))
  expect_true(is.numeric(result))
  expect_length(result, 3L)
})

test_that("av_get_scores returns raw scores after switching", {
  obj <- av_test_fixture(
    modalities = c("ATAC", "CHIP_TF"),
    scores     = c(-0.5, 0.8),
    raw_scores = c(-2.1, 4.5),
    variants   = av_real("variant_id")[1]
  )
  obj <- av_set_active_score(obj, "raw")

  expect_equal(av_get_scores(obj), c(-2.1, 4.5))
})

test_that("av_get_scores errors on invalid object", {
  expect_error(av_get_scores(list(data = 1)), "not of class")
})

test_that("av_get_scores errors when active column is missing", {
  obj <- av_test_fixture(
    modalities = "ATAC",
    scores     = 0.5,
    variants   = av_real("variant_id")[1]
  )

  obj$meta$active_score <- "raw_score"

  expect_error(av_get_scores(obj), "raw_score")
})

# --- Constructor & get_sc() ----------------------------------------------------

test_that("AlphaVarSet constructor defaults active_score to 'quantile_score'", {
  test_data <- tibble::tibble(
    variant_id     = av_real("variant_id"),
    output_type    = c("ATAC", "CHIP_HISTONE"),
    quantile_score = c(-0.5, 0.8)
  )

  obj <- AlphaVarSet(test_data, meta = list(filename = basename(av_test_path())))

  expect_equal(obj$meta$active_score, "quantile_score")
})

test_that("get_sc returns active_score from meta", {
  test_data <- tibble::tibble(
    variant_id     = av_real("variant_id"),
    output_type    = c("ATAC", "CHIP_HISTONE"),
    quantile_score = c(-0.5, 0.8),
    raw_score      = c(-0.3, 0.6)
  )

  obj <- AlphaVarSet(test_data, meta = list(filename = basename(av_test_path())))

  expect_equal(get_sc(obj), "quantile_score")

  obj$meta$active_score <- "raw_score"
  expect_equal(get_sc(obj), "raw_score")
})

test_that("get_sc errors when meta$active_score is unset", {
  test_data <- tibble::tibble(
    variant_id     = av_real("variant_id"),
    output_type    = c("ATAC", "CHIP_HISTONE"),
    quantile_score = c(-0.5, 0.8)
  )

  obj <- AlphaVarSet(test_data, meta = list(filename = basename(av_test_path())))
  obj$meta$active_score <- NULL

  expect_error(get_sc(obj), "meta\\$active_score")
})

test_that("av_set_active_score switches to raw mode", {
  obj <- av_test_fixture(
    modalities = c("ATAC", "CHIP_HISTONE"),
    scores     = c(-0.5, 0.8),
    raw_scores = c(-0.3, 0.6),
    variants   = av_real("variant_id")[1]
  )

  obj <- av_set_active_score(obj, "raw")

  expect_equal(obj$meta$active_score, "raw_score")
})

test_that("av_set_active_score switches back to quantile mode", {
  obj <- av_test_fixture(
    modalities = c("ATAC", "CHIP_HISTONE"),
    scores     = c(-0.5, 0.8),
    raw_scores = c(-0.3, 0.6),
    variants   = av_real("variant_id")[1]
  )
  obj$meta$active_score <- "raw_score"

  obj <- av_set_active_score(obj, "quantile")

  expect_equal(obj$meta$active_score, "quantile_score")
})

test_that("av_set_active_score clears stats when switching", {
  # Three tracks per modality, so both Fisher arms are populated.
  obj <- av_test_fixture(
    modalities  = c("ATAC", "CHIP_HISTONE"),
    n_per_group = 3L,
    scores      = c(-0.2, -0.6, -0.4, 0.3, 0.7, 0.5),
    raw_scores  = c(-0.1, -0.4, -0.3, 0.2, 0.5, 0.4),
    variants    = av_real("variant_id")[1]
  )

  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.3)
  expect_true(length(obj$stats) > 0)

  obj <- av_set_active_score(obj, "raw")

  expect_equal(length(obj$stats), 0)
})

test_that("av_set_active_score errors when raw_score missing", {
  obj <- av_test_fixture(
    modalities = c("ATAC", "CHIP_HISTONE"),
    scores     = c(-0.5, 0.8),
    variants   = av_real("variant_id")[1]
  )

  expect_error(
    av_set_active_score(obj, "raw"),
    "raw_score.*not found"
  )
})

test_that("av_set_active_score does not clear stats when mode unchanged", {
  obj <- av_test_fixture(
    modalities  = c("ATAC", "CHIP_HISTONE"),
    n_per_group = 3L,
    scores      = c(-0.2, -0.6, -0.4, 0.3, 0.7, 0.5),
    raw_scores  = c(-0.1, -0.4, -0.3, 0.2, 0.5, 0.4),
    variants    = av_real("variant_id")[1]
  )
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.3)

  n_stats_before <- length(obj$stats)

  obj <- av_set_active_score(obj, "quantile")

  expect_equal(length(obj$stats), n_stats_before)
})

test_that("av_calc_enrichment uses active quantile_score column", {
  # Scores chosen so the two score columns disagree on which modality is
  # enriched: on |quantile| >= 0.5 ATAC has 2/5 hits and CHIP_HISTONE 3/5,
  # on |raw| >= 5 it is 3/5 versus 1/5.
  obj <- av_test_fixture(
    modalities  = c("ATAC", "CHIP_HISTONE"),
    n_per_group = 5L,
    scores      = c(-0.2, -0.6, -0.4, -0.8, -0.1, 0.3, 0.7, 0.5, 0.9, 0.2),
    raw_scores  = c(-5, -10, -3, -15, -1, 1, 2, 4, 8, 0.5),
    variants    = av_real("variant_id")[1]
  )

  obj_q <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  obj <- av_set_active_score(obj, "raw")
  obj_r <- av_calc_enrichment(obj, group_by = "output_type", threshold = 5)

  expect_false(identical(
    obj_q$stats$comparisons[["enrichment"]]$fisher_tidy,
    obj_r$stats$comparisons[["enrichment"]]$fisher_tidy
  ))

  expect_equal(obj_q$stats$comparisons[["enrichment"]]$fisher_tidy$n_hits, c(2L, 3L))
  expect_equal(obj_r$stats$comparisons[["enrichment"]]$fisher_tidy$n_hits, c(3L, 1L))

  expect_equal(obj_q$stats$comparisons[["enrichment"]]$params$score_col, "quantile_score")
  expect_equal(obj_r$stats$comparisons[["enrichment"]]$params$score_col, "raw_score")
})

test_that("av_import_csv imports raw_score when present", {
  obj <- av_import_csv(av_test_path(), verbose = FALSE)

  expect_true("raw_score" %in% names(obj$data))
  expect_equal(obj$meta$active_score, "quantile_score")
})

test_that("av_get_top by gene_name uses active score column", {
  obj <- av_test_obj()

  sum_q <- av_summarize(obj, group_by = "gene_name")$stats$summary[["gene_name"]]

  obj_r <- av_set_active_score(obj, "raw")
  sum_r <- av_summarize(obj_r, group_by = "gene_name")$stats$summary[["gene_name"]]

  expect_equal(sum_q$gene_name, sum_r$gene_name)
  expect_false(identical(sum_q$max_abs_score, sum_r$max_abs_score))
})

test_that("av_plot_distribution calibration requires both score columns", {
  obj <- av_test_fixture(
    modalities = c("ATAC", "CHIP_HISTONE"),
    scores     = c(-0.5, 0.8),
    variants   = av_real("variant_id")[1]
  )

  expect_error(
    av_plot_distribution(obj, style = "calibration"),
    "requires both"
  )
})

test_that("av_plot_distribution calibration creates plot with both scores", {
  obj <- av_test_obj()

  p <- av_plot_distribution(obj, style = "calibration")

  expect_s3_class(p, "gg")
  expect_equal(p$labels$x, "Raw Score (Effect Magnitude)")
  expect_equal(p$labels$y, "Quantile Score (Rank-based)")
})

test_that("av_plot_distribution calibration plots by group", {
  obj <- av_test_obj()

  p <- av_plot_distribution(obj, style = "calibration", group_by = "output_type")

  expect_s3_class(p, "gg")
  # One colour per modality present in the example file.
  drawn <- ggplot2::ggplot_build(p)$data[[1]]
  expect_equal(
    length(unique(drawn$colour)),
    length(unique(as.character(obj$data$output_type)))
  )
})

test_that("av_plot_distribution (ridges) uses active quantile_score column", {
  obj <- av_test_obj()

  p1 <- av_plot_distribution(obj, style = "ridges", group_by = "output_type")
  expect_s3_class(p1, "gg")

  obj <- av_set_active_score(obj, "raw")
  p2 <- av_plot_distribution(obj, style = "ridges", group_by = "output_type")
  expect_s3_class(p2, "gg")
})
