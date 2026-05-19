test_that("av_calc_shift writes the canonical schema to the shift slot", {
  dat <- dplyr::tibble(
    variant_id = 1:60,
    quantile_score = c(rep(0.1, 20), rep(0.5, 20), rep(0.9, 20)),
    output_type = c(rep("ModA", 20), rep("ModB", 20), rep("ModC", 20))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_shift(obj, group_by = "output_type")

  shift <- obj$stats$comparisons[["shift"]]
  expect_true(!is.null(shift))
  expect_true(all(c("method", "global_p", "results_tidy", "params") %in% names(shift)))

  res <- shift$results_tidy
  expect_true(all(c("group", "n_group", "n_rest", "median_diff",
                    "p_val", "p_adj", "effect_size", "effect_type",
                    "significance_stars") %in% names(res)))

  expect_equal(shift$params$score_col, "quantile_score")
  expect_equal(shift$params$group_by, "output_type")
  expect_true(shift$params$abs_score)
})


test_that("av_calc_shift omnibus=TRUE stores Kruskal-Wallis p in global_p", {
  dat <- dplyr::tibble(
    variant_id = 1:60,
    quantile_score = c(rep(0.1, 20), rep(0.5, 20), rep(0.9, 20)),
    output_type = c(rep("ModA", 20), rep("ModB", 20), rep("ModC", 20))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_shift(obj, omnibus = TRUE)

  shift <- obj$stats$comparisons[["shift"]]
  expect_false(is.na(shift$global_p))
  expect_lt(shift$global_p, 0.05)
  expect_match(shift$method, "Kruskal-Wallis")
})


test_that("av_calc_shift omnibus=FALSE leaves global_p as NA", {
  dat <- dplyr::tibble(
    variant_id = 1:30,
    quantile_score = c(rep(0.1, 10), rep(0.5, 10), rep(0.9, 10)),
    output_type = c(rep("A", 10), rep("B", 10), rep("C", 10))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_shift(obj, omnibus = FALSE)
  expect_true(is.na(obj$stats$comparisons[["shift"]]$global_p))
  expect_false(grepl("Kruskal-Wallis", obj$stats$comparisons[["shift"]]$method))
})


test_that("av_calc_shift skips groups below min_n", {
  dat <- dplyr::tibble(
    variant_id = 1:23,
    quantile_score = c(runif(10, 0.7, 1), runif(10, 0, 0.3), runif(3, 0.4, 0.6)),
    output_type = c(rep("Big1", 10), rep("Big2", 10), rep("Tiny", 3))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_shift(obj, group_by = "output_type", min_n = 5L)

  res <- obj$stats$comparisons[["shift"]]$results_tidy
  expect_false("Tiny" %in% res$group)
})


test_that("av_calc_shift respects abs_score", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    quantile_score = c(rep(-0.9, 10), rep(0.3, 10)),
    output_type = c(rep("ModA", 10), rep("ModB", 10))
  )
  obj <- AlphaVarSet(dat)

  obj_abs <- av_calc_shift(obj, abs_score = TRUE)
  w_abs <- obj_abs$stats$comparisons[["shift"]]$results_tidy
  expect_gt(w_abs[w_abs$group == "ModA", ]$median_diff, 0)

  obj_raw <- av_calc_shift(obj, abs_score = FALSE)
  w_raw <- obj_raw$stats$comparisons[["shift"]]$results_tidy
  expect_lt(w_raw[w_raw$group == "ModA", ]$median_diff, 0)
})


test_that("av_calc_shift returns the empty schema on empty data", {
  dat <- dplyr::tibble(
    variant_id = integer(),
    quantile_score = numeric(),
    output_type = character()
  )
  obj <- AlphaVarSet(dat)
  obj <- suppressWarnings(av_calc_shift(obj))

  res <- obj$stats$comparisons[["shift"]]$results_tidy
  expect_equal(nrow(res), 0L)
  expect_true(all(c("group", "n_group", "n_rest", "median_diff",
                    "p_val", "p_adj", "effect_size", "effect_type",
                    "significance_stars") %in% names(res)))
})
