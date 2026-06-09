# Tests for av_calc_shift(): the all-level one-vs-rest sweep, plus its shared
# engine with av_compare_target() and the balance_by correction.

.shift_mock_obj <- function() {
  set.seed(42)
  mods <- c("CAGE", "ATAC", "CHIP_HISTONE")
  rows <- lapply(seq_len(20), function(i) {
    vid  <- sprintf("chr1:%d:A>C", i)
    gene <- if (i <= 10) "GENE_A" else "GENE_B"
    # region_class: 3 levels, one per variant (no straddle); locus_block: 7
    # multi-variant blocks (straddle output_type) -> per != variant_id anchor.
    rclass <- c("promoter", "enhancer", "intergenic")[((i - 1L) %% 3L) + 1L]
    lblock <- sprintf("L%d", ((i - 1L) %/% 3L) + 1L)
    dplyr::bind_rows(lapply(mods, function(m) {
      # CHIP_HISTONE deliberately over-represented to exercise balance_by.
      k <- if (m == "CHIP_HISTONE") 8L else 2L
      tibble::tibble(
        variant_id     = vid,
        gene_name      = gene,
        region_class   = rclass,
        locus_block    = lblock,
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
  expect_error(av_calc_shift(m, group_by = "constcol"), "at least 2 elements")
})

test_that("av_calc_shift rejects balance_by equal to group_by", {
  expect_error(
    av_calc_shift(.shift_mock_obj(), group_by = "output_type",
                  balance_by = "output_type"),
    "different columns"
  )
})

# --- Option B: repeated-measures dispatch (balanced path) ---

test_that("balanced dispatch picks the model from straddle structure", {
  m <- .shift_mock_obj()
  # output_type: each variant has all modalities -> straddle -> paired
  straddle <- suppressWarnings(
    av_calc_shift(m, group_by = "output_type", balance_by = "biosample_name")
  )$stats$comparisons[["output_type_vs_rest"]]$results_tidy
  expect_equal(unique(straddle$effect_type), "matched_rank_biserial_r")
  expect_match(straddle$method[1], "signed-rank")

  # region_class: one level per variant -> no straddle -> independent
  indep <- suppressWarnings(
    av_calc_shift(m, group_by = "region_class", balance_by = "output_type")
  )$stats$comparisons[["region_class_vs_rest"]]$results_tidy
  expect_equal(unique(indep$effect_type), "rank_biserial_r")
  expect_match(indep$method[1], "Mann-Whitney")
})

test_that("paired test is more powerful than the wrong unpaired test", {
  # Each unit's in-arm = out-arm + constant + small noise => strong positive
  # within-unit correlation, where unpaired loses power.
  mock <- withr::with_seed(11, {
    dplyr::bind_rows(lapply(seq_len(30), function(i) {
      base_i <- stats::rnorm(1, 0.3, 0.2)
      tibble::tibble(
        variant_id     = sprintf("v%d", i),
        output_type    = c("CAGE", "ATAC"),
        biosample_name = "K562",
        quantile_score = c(base_i + 0.15 + stats::rnorm(1, 0, 0.02), base_i),
        raw_score      = 0
      )
    }))
  })
  obj <- new_AlphaVarSet(mock, meta = list(active_score = "quantile_score"))
  engine <- suppressWarnings(
    av_calc_shift(obj, group_by = "output_type", balance_by = "biosample_name")
  )$stats$comparisons[["output_type_vs_rest"]]$results_tidy
  paired_p <- engine$p_val[engine$group == "CAGE"]

  cage <- mock$quantile_score[mock$output_type == "CAGE"]
  rest <- mock$quantile_score[mock$output_type != "CAGE"]
  unpaired_p <- stats::wilcox.test(cage, rest, exact = FALSE)$p.value

  expect_match(engine$method[1], "signed-rank")
  expect_lt(paired_p, unpaired_p)
})

test_that("straddle sweep uses a Friedman omnibus with Kendall's W", {
  rc <- suppressWarnings(
    av_calc_shift(.shift_mock_obj(), group_by = "output_type",
                  balance_by = "biosample_name")
  )$stats$comparisons[["output_type_vs_rest"]]
  expect_match(rc$method, "Friedman")
  expect_false(is.na(rc$global_p))
  expect_equal(rc$global_effect_type, "kendall_w")
  expect_true(rc$global_effect >= 0 && rc$global_effect <= 1)
})

test_that("2-level straddle has no Friedman omnibus", {
  m <- .shift_mock_obj()
  m$data <- m$data[m$data$output_type %in% c("CAGE", "ATAC"), ]
  rc <- suppressWarnings(
    av_calc_shift(m, group_by = "output_type", balance_by = "biosample_name")
  )$stats$comparisons[["output_type_vs_rest"]]
  expect_true(is.na(rc$global_p))
  expect_match(rc$method, "signed-rank")
  expect_no_match(rc$method, "Friedman")
})

test_that("no-straddle balanced omnibus is balanced-KW, not track-KW", {
  m <- .shift_mock_obj()
  rc <- suppressWarnings(
    av_calc_shift(m, group_by = "region_class", balance_by = "output_type")
  )$stats$comparisons[["region_class_vs_rest"]]
  expect_equal(rc$global_effect_type, "epsilon_sq")

  # Manual balanced KW: one balanced value per variant, grouped by region_class.
  d <- m$data
  d$av <- abs(d$quantile_score)
  inner <- stats::aggregate(av ~ variant_id + output_type, d, mean)
  bal <- stats::aggregate(av ~ variant_id, inner, mean)
  lvl <- unique(d[, c("variant_id", "region_class")])
  bal <- merge(bal, lvl, by = "variant_id")
  kw_balanced <- stats::kruskal.test(bal$av, factor(bal$region_class))$p.value
  kw_track <- stats::kruskal.test(d$av, factor(d$region_class))$p.value

  expect_equal(rc$global_p, kw_balanced)
  expect_false(isTRUE(all.equal(rc$global_p, kw_track)))
})

test_that("paired row schema: n_group == n_rest == n_pairs, median_diff is paired", {
  rc <- suppressWarnings(
    av_calc_shift(.shift_mock_obj(), group_by = "output_type",
                  balance_by = "biosample_name")
  )$stats$comparisons[["output_type_vs_rest"]]$results_tidy
  expect_true(all(rc$n_group == rc$n_rest))
  expect_true(all(rc$n_group == 20L))
  expect_true(all(names(.empty_ovr_tidy()) %in% names(rc)))
})

test_that("per is not variant-locked: blocks over a non-variant unit", {
  m <- .shift_mock_obj()
  # locus_block has 7 multi-variant blocks that straddle output_type.
  rc <- suppressWarnings(
    av_calc_shift(m, group_by = "output_type", balance_by = "biosample_name",
                  per = "locus_block")
  )$stats$comparisons[["output_type_vs_rest"]]
  expect_equal(rc$params$per, "locus_block")
  expect_match(rc$results_tidy$method[1], "paired by locus_block")
  expect_true(all(rc$results_tidy$n_group == 7L))  # 7 locus blocks

  # Default per = variant_id reproduces the committed behaviour.
  a <- suppressWarnings(av_calc_shift(m, group_by = "output_type",
                                      balance_by = "biosample_name"))
  b <- suppressWarnings(av_calc_shift(m, group_by = "output_type",
                                      balance_by = "biosample_name",
                                      per = "variant_id"))
  expect_equal(a$stats$comparisons[["output_type_vs_rest"]]$results_tidy$p_val,
               b$stats$comparisons[["output_type_vs_rest"]]$results_tidy$p_val)
})

test_that("av_calc_shift rejects per equal to balance_by or group_by", {
  expect_error(
    av_calc_shift(.shift_mock_obj(), group_by = "output_type",
                  balance_by = "biosample_name", per = "biosample_name"),
    "different columns"
  )
})
