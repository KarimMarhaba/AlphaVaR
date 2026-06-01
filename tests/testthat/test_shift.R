# Tests for av_calc_shift(): the all-level one-vs-rest sweep, plus its shared
# engine with av_compare_target() and the balance_by correction.

.shift_mock_obj <- function() {
  set.seed(42)
  mods <- c("CAGE", "ATAC", "CHIP_HISTONE")
  rows <- lapply(seq_len(20), function(i) {
    vid  <- sprintf("chr1:%d:A>C", i)
    gene <- if (i <= 10) "GENE_A" else "GENE_B"
    dplyr::bind_rows(lapply(mods, function(m) {
      # CHIP_HISTONE deliberately over-represented to exercise balance_by.
      k <- if (m == "CHIP_HISTONE") 8L else 2L
      tibble::tibble(
        variant_id     = vid,
        gene_name      = gene,
        output_type    = m,
        biosample_name = sample(c("K562", "HepG2"), k, replace = TRUE),
        quantile_score = stats::rnorm(k, mean = if (m == "CAGE") 0.6 else 0.3, sd = 0.15),
        raw_score      = stats::rnorm(k)
      )
    }))
  })
  new_AlphaVarSet(dplyr::bind_rows(rows),
                  meta = list(active_score = "quantile_score"))
}

test_that("av_calc_shift sweeps every level with BH correction", {
  obj <- suppressWarnings(av_calc_shift(.shift_mock_obj(), group_by = "output_type"))
  row <- obj$stats$comparisons[["output_type_vs_rest"]]$results_tidy

  expect_setequal(row$group, c("CAGE", "ATAC", "CHIP_HISTONE"))
  expect_true(all(row$p_adj >= row$p_val - 1e-12))
  expect_true(all(c("n_group", "n_rest", "effect_size", "median_diff") %in% names(row)))
})

test_that("av_calc_shift adds a Kruskal-Wallis omnibus for >= 3 levels", {
  obj <- suppressWarnings(av_calc_shift(.shift_mock_obj(), group_by = "output_type"))
  rc <- obj$stats$comparisons[["output_type_vs_rest"]]

  expect_false(is.na(rc$global_p))
  expect_match(rc$method, "Kruskal-Wallis")
})

test_that("av_calc_shift gives NA omnibus for a 2-level column", {
  obj <- suppressWarnings(av_calc_shift(.shift_mock_obj(), group_by = "gene_name"))
  rc <- obj$stats$comparisons[["gene_name_vs_rest"]]

  expect_true(is.na(rc$global_p))
  expect_equal(rc$method, "Wilcoxon One-vs-Rest (BH)")
})

test_that("av_compare_target equals the matching av_calc_shift row (shared engine)", {
  m  <- .shift_mock_obj()
  t1 <- av_compare_target(m, target_col = "gene_name", target_value = "GENE_A")
  s1 <- suppressWarnings(av_calc_shift(m, group_by = "gene_name"))

  row_t <- t1$stats$comparisons[["gene_name=GENE_A"]]$results_tidy
  row_s <- s1$stats$comparisons[["gene_name_vs_rest"]]$results_tidy
  row_s <- row_s[row_s$group == "GENE_A", ]

  expect_equal(row_t$p_val, row_s$p_val)
  expect_equal(row_t$effect_size, row_s$effect_size)
  expect_equal(row_t$median_diff, row_s$median_diff)
})

test_that("balance_by collapses each arm to variant-level units", {
  m   <- .shift_mock_obj()
  bal <- suppressWarnings(
    av_calc_shift(m, group_by = "output_type", balance_by = "biosample_name")
  )
  rb <- bal$stats$comparisons[["output_type_vs_rest"]]$results_tidy

  # Every variant carries all three modalities, so each level's two arms each
  # collapse to one value per variant (20 in, 20 out) rather than track counts.
  expect_true(all(rb$n_group == 20L & rb$n_rest == 20L))
  expect_match(rb$method[1], "balanced by biosample_name")
})

test_that("av_calc_shift errors on a single-level column", {
  m <- .shift_mock_obj()
  m$data$constcol <- "only"
  expect_error(av_calc_shift(m, group_by = "constcol"), "at least 2 levels")
})

test_that("av_calc_shift rejects balance_by equal to group_by", {
  expect_error(
    av_calc_shift(.shift_mock_obj(), group_by = "output_type",
                  balance_by = "output_type"),
    "must differ"
  )
})
