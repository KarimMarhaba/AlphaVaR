make_dim_obj <- function(with_raw_score = TRUE) {
  dat <- dplyr::tibble(
    variant_id = paste0("chr1:", 100 + seq_len(20), ":A>T"),
    quantile_score = c(
      0.95, 0.88, 0.72, 0.60, 0.55,
      0.45, 0.40, 0.35, 0.30, 0.25,
      0.15, 0.12, 0.10, 0.08, 0.05,
      0.90, 0.10, 0.50, 0.20, 0.70
    ),
    output_type = rep(c("ATAC", "H3K27ac"), 10),
    biosample_name = rep(c("K562", "liver"), each = 10),
    gene_name = rep(c("GeneA", "GeneB", "GeneC", "GeneD"), each = 5),
    scored_interval = "chr1:100-200"
  )
  if (with_raw_score) dat$raw_score <- dat$quantile_score * 2 - 1
  AlphaVarSet(dat)
}

descriptive_cols <- c("max_abs_score", "mean_score", "median_score", "n_tracks",
                      "n_variants", "n_tissues", "n_sig_tracks", "direction_sign",
                      "direction_consistency")

test_that("descriptive block is always present, one row per level", {
  obj <- make_dim_obj()
  res <- av_dimension_summary(obj, element = "output_type", tests = character(0))

  expect_s3_class(res, "tbl_df")
  expect_equal(nrow(res), 2L)                       # ATAC + H3K27ac
  expect_equal(names(res)[1], "output_type")
  expect_true(all(descriptive_cols %in% names(res)))
  expect_false(any(grepl("^fisher_|^wilcox_|^spec_", names(res))))
})

test_that("enrichment block adds the fisher_* columns", {
  obj <- make_dim_obj()
  res <- av_dimension_summary(obj, element = "output_type", tests = "enrichment")

  expect_true(all(c("fisher_n_hits", "fisher_log2OR", "fisher_or",
                    "fisher_p_raw", "fisher_q", "fisher_sig") %in% names(res)))
  expect_type(res$fisher_sig, "logical")
})

test_that("shift block adds the wilcox_* columns", {
  obj <- make_dim_obj()
  res <- av_dimension_summary(obj, element = "output_type", tests = "shift")

  expect_true(all(c("wilcox_median_diff", "wilcox_r", "wilcox_q",
                    "wilcox_sig") %in% names(res)))
  expect_type(res$wilcox_sig, "logical")
})

test_that("enrichment + shift compose without column collision", {
  obj <- make_dim_obj()
  res <- av_dimension_summary(obj, element = "output_type",
                              tests = c("enrichment", "shift"))

  expect_false(any(duplicated(names(res))))
})

test_that("specificity block adds Tau columns", {
  obj <- make_dim_obj()
  res <- av_dimension_summary(obj, element = "output_type",
                              specificity_across = "biosample_name",
                              tests = "specificity")

  expect_true(all(c("spec_tau", "spec_n_active", "spec_top_level") %in% names(res)))
})

test_that("significance flags are effect-size gated, not p-only", {
  obj <- make_dim_obj()
  # An impossible effect floor must zero out every flag regardless of q.
  res <- av_dimension_summary(obj, element = "output_type",
                              tests = c("enrichment", "shift"),
                              log2or_floor = Inf, r_floor = Inf)
  expect_false(any(res$fisher_sig, na.rm = TRUE))
  expect_false(any(res$wilcox_sig, na.rm = TRUE))
})

test_that("the function never writes to the caller's stats", {
  obj <- make_dim_obj()
  original <- obj$stats

  av_dimension_summary(obj, element = "output_type",
                       tests = c("enrichment", "shift"))
  av_dimension_summary(obj, element = "output_type",
                       specificity_across = "biosample_name",
                       tests = c("enrichment", "shift", "specificity"))

  expect_identical(obj$stats, original)
})

test_that("rows are sorted by max_abs_score descending", {
  obj <- make_dim_obj()
  res <- suppressWarnings(
    av_dimension_summary(obj, element = "gene_name", tests = "enrichment"))
  expect_false(is.unsorted(rev(res$max_abs_score)))
})

test_that("a sub-parameter element triggers an advisory warning", {
  obj <- make_dim_obj()
  expect_warning(
    av_dimension_summary(obj, element = "gene_name", tests = "enrichment"),
    "sub-parameter"
  )
})

test_that("gene-level call reproduces the legacy balanced summary", {
  obj <- make_dim_obj(with_raw_score = TRUE)
  res <- suppressWarnings(
    av_dimension_summary(obj, element = "gene_name",
                         balance_by = "output_type", tests = "enrichment"))

  expect_equal(res$gene_name[1], "GeneA")
  expect_equal(res$max_abs_score[1], 0.95)
  gene_a <- res[res$gene_name == "GeneA", ]
  # GeneA: ATAC = (0.95, 0.72, 0.55), H3K27ac = (0.88, 0.60); balanced = 0.74.
  expect_equal(gene_a$mean_score, 0.74, tolerance = 1e-6)
  expect_true(all(res$n_variants == 5L))
})

test_that("max_abs_score follows the active score (HSS)", {
  obj_q <- make_dim_obj(with_raw_score = TRUE)
  obj_r <- av_set_active_score(obj_q, score_type = "raw")

  res_q <- suppressWarnings(
    av_dimension_summary(obj_q, element = "gene_name", tests = "enrichment"))
  res_r <- suppressWarnings(
    av_dimension_summary(obj_r, element = "gene_name", tests = "enrichment"))

  expect_false(identical(res_q$max_abs_score, res_r$max_abs_score))
})

test_that("a single-level element drops one-vs-rest with a warning", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(6)),
    quantile_score = c(0.9, 0.2, 0.8, 0.3, 0.7, 0.4),
    output_type = "ATAC",
    gene_name = rep(c("GeneA", "GeneB"), each = 3)
  )
  obj <- AlphaVarSet(dat)

  expect_warning(
    res <- av_dimension_summary(obj, element = "output_type",
                                tests = c("enrichment", "shift")),
    "level"
  )
  expect_false(any(grepl("^fisher_|^wilcox_", names(res))))
  expect_true(all(descriptive_cols %in% names(res)))
})

test_that("specificity_across must differ from element", {
  obj <- make_dim_obj()
  expect_error(
    av_dimension_summary(obj, element = "output_type",
                         specificity_across = "output_type",
                         tests = "specificity"),
    "differ"
  )
})

test_that("element, balance_by and per must be distinct for shift", {
  obj <- make_dim_obj()
  expect_error(
    av_dimension_summary(obj, element = "output_type",
                         balance_by = "output_type", tests = "shift"),
    "different"
  )
})

test_that("errors on missing element column and unknown test name", {
  obj <- make_dim_obj()
  expect_error(av_dimension_summary(obj, element = "not_a_column"), "not found")
  expect_error(av_dimension_summary(obj, element = "output_type",
                                    tests = "bogus"), "Unknown tests")
})
