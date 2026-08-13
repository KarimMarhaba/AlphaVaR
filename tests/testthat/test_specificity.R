# Tests for av_calc_specificity() (Tau, Yanai et al. 2005)

# Local reference implementation of Tau for expected values.
.expect_tau <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 2L) return(NA_real_)
  mx <- max(x)
  if (mx == 0) return(NA_real_)
  sum(1 - x / mx) / (length(x) - 1)
}

#' Controlled AlphaVarSet with real vocabulary: 2 real variants x 3 real
#' biosamples x 2 real modalities. Scores stay hand-set so Tau is verifiable.
#'   Variant 1: t1=0.90, t2=0.89, t3=0.85 -> low Tau (broad)
#'   Variant 2: t1=0.95, t2=0.30, t3=0.20 -> high Tau (specific)
.create_specificity_mock <- function() {
  variants <- av_real("variant_id")
  tissues  <- av_real("biosample_name", n = 3)

  mock_data <- tibble::tibble(
    variant_id = rep(variants, each = 6),
    quantile_score = c(
      0.90, 0.88,   # Var 1, tissue 1: ATAC, CHIP_TF
      0.87, 0.89,   # Var 1, tissue 2
      0.85, 0.84,   # Var 1, tissue 3
      0.95, 0.92,   # Var 2, tissue 1
      0.30, 0.25,   # Var 2, tissue 2
      0.20, 0.15    # Var 2, tissue 3
    ),
    output_type = factor(rep(c("ATAC", "CHIP_TF"), 6),
                         levels = c("ATAC", "CHIP_TF")),
    biosample_name = factor(rep(rep(tissues, each = 2), 2), levels = tissues)
  )

  new_AlphaVarSet(
    data = mock_data,
    meta = list(
      filename = basename(av_test_path()),
      active_score = "quantile_score",
      filter_history = list()
    )
  )
}

.create_specificity_mock_single <- function() {
  mock_data <- tibble::tibble(
    variant_id = rep(av_real("variant_id")[1], 2),
    quantile_score = c(0.80, 0.75),
    output_type = factor(c("ATAC", "CHIP_TF")),
    biosample_name = factor(rep(av_real("biosample_name", n = 1), 2))
  )

  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
}

# Guards -------------------------------------------------------------------

test_that("av_calc_specificity errors when the across column is absent", {
  obj <- .create_specificity_mock()
  expect_error(av_calc_specificity(obj, across = "nonexistent_col"),
               "nonexistent_col")
})

test_that("av_calc_specificity does not require the variant summary", {
  obj <- .create_specificity_mock()
  res <- av_calc_specificity(obj)
  expect_false(is.null(res$stats$specificity[["biosample_name"]]))
})

# Tau ----------------------------------------------------------------------

test_that("specificity (Tau) is computed correctly", {
  variants <- av_real("variant_id")
  d <- av_calc_specificity(.create_specificity_mock())$stats$specificity[["biosample_name"]]

  tau_a <- .expect_tau(c(0.90, 0.89, 0.85))
  tau_b <- .expect_tau(c(0.95, 0.30, 0.20))

  expect_equal(d$specificity[d$variant_id == variants[1]], tau_a, tolerance = 1e-6)
  expect_equal(d$specificity[d$variant_id == variants[2]], tau_b, tolerance = 1e-6)

  # Variant 2 is more element-specific (higher Tau)
  expect_gt(d$specificity[d$variant_id == variants[2]],
            d$specificity[d$variant_id == variants[1]])
})

test_that("specificity is bounded in [0, 1]", {
  d <- av_calc_specificity(.create_specificity_mock())$stats$specificity[["biosample_name"]]
  expect_true(all(d$specificity >= 0 & d$specificity <= 1, na.rm = TRUE))
})

test_that("specificity is NA for single-element variants", {
  d <- av_calc_specificity(.create_specificity_mock_single())$stats$specificity[["biosample_name"]]
  expect_true(is.na(d$specificity[d$variant_id == av_real("variant_id")[1]]))
})

# Top element --------------------------------------------------------------

test_that("top_element identifies the highest-scoring element", {
  variants <- av_real("variant_id")
  tissues  <- av_real("biosample_name", n = 3)
  d <- av_calc_specificity(.create_specificity_mock())$stats$specificity[["biosample_name"]]
  expect_equal(d$top_element[d$variant_id == variants[1]], tissues[1])
  expect_equal(d$top_element[d$variant_id == variants[2]], tissues[1])
  expect_type(d$top_element, "character")
})

# Detail table -------------------------------------------------------------

test_that("detail table has the expected schema and one row per variant", {
  d <- av_calc_specificity(.create_specificity_mock())$stats$specificity[["biosample_name"]]
  expect_s3_class(d, "tbl_df")
  expect_setequal(names(d), c("variant_id", "specificity", "n_elements", "top_element"))
  expect_equal(nrow(d), 2L)
})

test_that("av_calc_specificity returns an AlphaVarSet", {
  expect_s3_class(av_calc_specificity(.create_specificity_mock()), "AlphaVarSet")
})

# Generalized variable ----------------------------------------------------

test_that("across = 'output_type' writes its own detail table", {
  res <- av_calc_specificity(.create_specificity_mock(), across = "output_type")
  d <- res$stats$specificity[["output_type"]]
  expect_setequal(names(d), c("variant_id", "specificity", "n_elements", "top_element"))
  expect_equal(d$n_elements, c(2L, 2L))
})

# metric -------------------------------------------------------------------

test_that("metric controls which statistics appear in the detail table", {
  obj <- .create_specificity_mock()

  d_tau <- av_calc_specificity(obj, metric = "tau")$stats$specificity[["biosample_name"]]
  expect_true("specificity" %in% names(d_tau))
  expect_false("n_active" %in% names(d_tau))

  d_na <- av_calc_specificity(obj, metric = "n_active")$stats$specificity[["biosample_name"]]
  expect_true("n_active" %in% names(d_na))
  expect_false("specificity" %in% names(d_na))

  d_both <- av_calc_specificity(obj, metric = "both")$stats$specificity[["biosample_name"]]
  expect_true(all(c("specificity", "n_active") %in% names(d_both)))
})

test_that("n_active counts elements reaching q_threshold", {
  variants <- av_real("variant_id")
  # q_threshold pinned to 0.95 (fixture maxima straddle 0.95), independent of the default.
  d <- av_calc_specificity(.create_specificity_mock(), metric = "n_active", q_threshold = 0.95)$stats$specificity[["biosample_name"]]
  # Var 1 biosample maxima (0.90, 0.89, 0.85): none >= 0.95
  expect_equal(d$n_active[d$variant_id == variants[1]], 0L)
  # Var 2 biosample maxima (0.95, 0.30, 0.20): only tissue 1 (0.95) >= 0.95
  expect_equal(d$n_active[d$variant_id == variants[2]], 1L)
})

# Active score -------------------------------------------------------------

test_that("av_calc_specificity warns and respects active raw_score via get_sc()", {
  variants <- av_real("variant_id")
  tissues  <- av_real("biosample_name", n = 3)
  obj <- .create_specificity_mock()
  obj$data$raw_score <- c(
    -3.0, -2.5, -1.0, -0.5, -4.0, -3.8,   # Var 1
    1.0, 0.5, 2.0, 1.8, 0.3, 0.2          # Var 2
  )
  obj$meta$active_score <- "raw_score"

  expect_warning(res <- av_calc_specificity(obj), "raw_score")
  d <- res$stats$specificity[["biosample_name"]]

  # Var 1 raw maxima: t1=3.0, t2=1.0, t3=4.0 -> top is tissue 3
  expect_equal(d$top_element[d$variant_id == variants[1]], tissues[3])
  expect_equal(d$specificity[d$variant_id == variants[1]],
               .expect_tau(c(3.0, 1.0, 4.0)), tolerance = 1e-6)
})

# Idempotency --------------------------------------------------------------

test_that("re-running overwrites the detail table cleanly", {
  obj <- .create_specificity_mock()
  res <- av_calc_specificity(av_calc_specificity(obj))
  d <- res$stats$specificity[["biosample_name"]]
  expect_equal(nrow(d), 2L)
  expect_false(any(grepl("\\.x$|\\.y$", names(d))))
})

# `per` parameter ---------------------------------------------------------------

test_that("av_calc_specificity errors when per is not in data", {
  obj <- .create_specificity_mock()
  expect_error(av_calc_specificity(obj, per = "nonexistent_col"),
               "nonexistent_col")
})

test_that("av_calc_specificity errors when per equals across", {
  obj <- .create_specificity_mock()
  expect_error(
    av_calc_specificity(obj, across = "biosample_name",
                        per = "biosample_name"),
    "must be different"
  )
})

test_that("per = 'output_type' produces a detail table keyed by output_type", {
  obj <- .create_specificity_mock()
  res <- av_calc_specificity(obj, across = "biosample_name",
                             per = "output_type")
  d <- res$stats$specificity[["biosample_name"]]
  # Output is keyed by output_type (the per value), not variant_id
  expect_equal(names(d)[1], "output_type")
  expect_setequal(d$output_type, c("ATAC", "CHIP_TF"))
  expect_equal(nrow(d), 2L)
})

test_that("per = 'output_type' Tau values match a hand-computed reference", {
  # Per-modality biosample Tau: pool BOTH variants within each modality, then
  # compute Tau across biosamples.
  # ATAC biosample maxima across (var 1 + var 2):
  #   t1 max(0.90, 0.95) = 0.95
  #   t2 max(0.87, 0.30) = 0.87
  #   t3 max(0.85, 0.20) = 0.85
  # CHIP_TF biosample maxima:
  #   t1 max(0.88, 0.92) = 0.92
  #   t2 max(0.89, 0.25) = 0.89
  #   t3 max(0.84, 0.15) = 0.84
  obj <- .create_specificity_mock()
  res <- av_calc_specificity(obj, across = "biosample_name",
                             per = "output_type")
  d <- res$stats$specificity[["biosample_name"]]

  tau_atac <- .expect_tau(c(0.95, 0.87, 0.85))
  tau_chip <- .expect_tau(c(0.92, 0.89, 0.84))

  expect_equal(d$specificity[d$output_type == "ATAC"], tau_atac,
               tolerance = 1e-6)
  expect_equal(d$specificity[d$output_type == "CHIP_TF"], tau_chip,
               tolerance = 1e-6)
})

# av_plot_specificity: style = "tau" -------------------------------------

test_that("style = 'tau' returns a ggplot with a bar layer", {
  obj <- av_calc_specificity(.create_specificity_mock())
  p <- av_plot_specificity(obj, style = "tau")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
})

test_that("style = 'tau' errors when the specificity slot is missing", {
  obj <- .create_specificity_mock()
  expect_error(av_plot_specificity(obj, style = "tau"),
               "av_calc_specificity")
})

test_that("style = 'tau' respects top_n", {
  obj <- av_calc_specificity(.create_specificity_mock())
  p <- av_plot_specificity(obj, style = "tau", top_n = 1L)
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$data[[1]]), 1L)
})

test_that("style = 'tau' drops NA-Tau anchors with a warning", {
  variants <- av_real("variant_id")
  tissues  <- av_real("biosample_name", n = 3)
  mixed <- tibble::tibble(
    variant_id     = c(rep(variants[1], 3), variants[2]),
    quantile_score = c(0.90, 0.30, 0.20, 0.80),
    output_type    = factor(rep("ATAC", 4)),
    biosample_name = factor(c(tissues, tissues[1]), levels = tissues)
  )
  obj <- new_AlphaVarSet(
    data = mixed,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
  obj <- av_calc_specificity(obj)
  expect_warning(p <- av_plot_specificity(obj, style = "tau"),
                 "NA specificity")
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1]]), 1L)
})

test_that("style = 'tau' errors when every anchor has NA specificity", {
  obj <- av_calc_specificity(.create_specificity_mock_single())
  expect_error(av_plot_specificity(obj, style = "tau"),
               "non-NA specificity")
})

test_that("style = 'tau' is generic over per (derives the anchor column)", {
  obj <- av_calc_specificity(.create_specificity_mock(), per = "output_type")
  p <- av_plot_specificity(obj, style = "tau")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
})

# av_plot_specificity: style = "top_element" -------------------------------

# The winner-frequency plot needs three units so that one element wins twice and
# another once. The shipped file carries only two variant_ids, so the unit here
# is output_type: ATAC and CHIP_TF peak in tissue 1, CAGE peaks in tissue 2.
.create_top_element_mock <- function() {
  tissues <- av_real("biosample_name", n = 3)
  mock_data <- tibble::tibble(
    variant_id     = rep(av_real("variant_id")[1], 9),
    quantile_score = c(0.90, 0.30, 0.20,
                       0.95, 0.20, 0.10,
                       0.20, 0.90, 0.10),
    output_type    = factor(rep(c("ATAC", "CHIP_TF", "CAGE"), each = 3),
                            levels = c("ATAC", "CHIP_TF", "CAGE")),
    biosample_name = factor(rep(tissues, 3), levels = tissues)
  )
  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
}

test_that("style = 'top_element' counts winner frequency across anchors", {
  obj <- av_calc_specificity(.create_top_element_mock(), per = "output_type")
  p <- av_plot_specificity(obj, style = "top_element")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
  vals <- ggplot2::ggplot_build(p)$data[[1]]
  # x is the win count: tissue 1 wins for ATAC and CHIP_TF, tissue 2 for CAGE.
  expect_setequal(vals$x, c(1, 2))
})

test_that("style = 'top_element' errors when the specificity slot is missing", {
  obj <- .create_top_element_mock()
  expect_error(av_plot_specificity(obj, style = "top_element"),
               "av_calc_specificity")
})

test_that("style = 'top_element' respects top_n", {
  obj <- av_calc_specificity(.create_top_element_mock(), per = "output_type")
  p <- av_plot_specificity(obj, style = "top_element", top_n = 1L)
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1]]), 1L)
})

# av_plot_specificity: style = "impact" (default, unchanged) -------------

test_that("style = 'impact' errors when the prioritization is missing", {
  obj <- av_calc_specificity(.create_specificity_mock())
  expect_error(av_plot_specificity(obj, style = "impact"),
               "Prioritization not found")
})

test_that("style = 'impact' draws the Pareto scatter from injected stats", {
  obj <- av_calc_specificity(.create_specificity_mock())
  obj$stats$prioritization[["variant_id"]] <- tibble::tibble(
    variant_id    = av_real("variant_id"),
    max_abs_score = c(0.90, 0.95),
    priority_rank = c(0.50, 0.80),
    is_pareto     = c(TRUE, TRUE),
    target_gene   = av_real("gene_name", n = 2)
  )
  p <- av_plot_specificity(obj, style = "impact")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomPoint"))
})

test_that("av_plot_specificity rejects an unknown style", {
  obj <- av_calc_specificity(.create_specificity_mock())
  expect_error(av_plot_specificity(obj, style = "bogus"))
})
