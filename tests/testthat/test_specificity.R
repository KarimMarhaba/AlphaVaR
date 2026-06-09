# Tests for av_calc_specificity() (Tau, Yanai et al. 2005)

# Local reference implementation of Tau for expected values.
.expect_tau <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 2L) return(NA_real_)
  mx <- max(x)
  if (mx == 0) return(NA_real_)
  sum(1 - x / mx) / (length(x) - 1)
}

#' Mock AlphaVarSet: 2 variants x 3 tissues x 2 modalities.
#'   Variant A: Brain=0.90, Liver=0.89, Heart=0.85 -> low Tau (broad)
#'   Variant B: Brain=0.95, Liver=0.30, Heart=0.20 -> high Tau (specific)
.create_specificity_mock <- function() {
  mock_data <- tibble::tibble(
    variant_id = c(rep("var_A", 6), rep("var_B", 6)),
    quantile_score = c(
      0.90, 0.88,   # Var A, Brain: ATAC, CHIP
      0.87, 0.89,   # Var A, Liver
      0.85, 0.84,   # Var A, Heart
      0.95, 0.92,   # Var B, Brain
      0.30, 0.25,   # Var B, Liver
      0.20, 0.15    # Var B, Heart
    ),
    output_type = factor(rep(c("ATAC", "CHIP"), 6)),
    biosample_name = factor(c(
      "Brain", "Brain", "Liver", "Liver", "Heart", "Heart",
      "Brain", "Brain", "Liver", "Liver", "Heart", "Heart"
    ))
  )

  new_AlphaVarSet(
    data = mock_data,
    meta = list(
      filename = "mock_specificity.csv",
      active_score = "quantile_score",
      filter_history = list()
    )
  )
}

.create_specificity_mock_single <- function() {
  mock_data <- tibble::tibble(
    variant_id = c("var_X", "var_X"),
    quantile_score = c(0.80, 0.75),
    output_type = factor(c("ATAC", "CHIP")),
    biosample_name = factor(c("Brain", "Brain"))
  )

  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = "mock.csv", active_score = "quantile_score",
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
  d <- av_calc_specificity(.create_specificity_mock())$stats$specificity[["biosample_name"]]

  tau_a <- .expect_tau(c(0.90, 0.89, 0.85))
  tau_b <- .expect_tau(c(0.95, 0.30, 0.20))

  expect_equal(d$specificity[d$variant_id == "var_A"], tau_a, tolerance = 1e-6)
  expect_equal(d$specificity[d$variant_id == "var_B"], tau_b, tolerance = 1e-6)

  # Variant B is more level-specific (higher Tau)
  expect_gt(d$specificity[d$variant_id == "var_B"],
            d$specificity[d$variant_id == "var_A"])
})

test_that("specificity is bounded in [0, 1]", {
  d <- av_calc_specificity(.create_specificity_mock())$stats$specificity[["biosample_name"]]
  expect_true(all(d$specificity >= 0 & d$specificity <= 1, na.rm = TRUE))
})

test_that("specificity is NA for single-level variants", {
  d <- av_calc_specificity(.create_specificity_mock_single())$stats$specificity[["biosample_name"]]
  expect_true(is.na(d$specificity[d$variant_id == "var_X"]))
})

# Top level ----------------------------------------------------------------

test_that("top_element identifies the highest-scoring level", {
  d <- av_calc_specificity(.create_specificity_mock())$stats$specificity[["biosample_name"]]
  expect_equal(d$top_element[d$variant_id == "var_A"], "Brain")
  expect_equal(d$top_element[d$variant_id == "var_B"], "Brain")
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

test_that("n_active counts levels reaching q_threshold", {
  # q_threshold pinned to 0.95 (fixture maxima straddle 0.95), independent of the default.
  d <- av_calc_specificity(.create_specificity_mock(), metric = "n_active", q_threshold = 0.95)$stats$specificity[["biosample_name"]]
  # Var A tissue maxima (0.90, 0.89, 0.85): none >= 0.95
  expect_equal(d$n_active[d$variant_id == "var_A"], 0L)
  # Var B tissue maxima (0.95, 0.30, 0.20): only Brain (0.95) >= 0.95
  expect_equal(d$n_active[d$variant_id == "var_B"], 1L)
})

# Active score -------------------------------------------------------------

test_that("av_calc_specificity warns and respects active raw_score via get_sc()", {
  obj <- .create_specificity_mock()
  obj$data$raw_score <- c(
    -3.0, -2.5, -1.0, -0.5, -4.0, -3.8,   # Var A
    1.0, 0.5, 2.0, 1.8, 0.3, 0.2          # Var B
  )
  obj$meta$active_score <- "raw_score"

  expect_warning(res <- av_calc_specificity(obj), "raw_score")
  d <- res$stats$specificity[["biosample_name"]]

  # Var A raw tissue maxima: Brain=3.0, Liver=1.0, Heart=4.0 -> top Heart
  expect_equal(d$top_element[d$variant_id == "var_A"], "Heart")
  expect_equal(d$specificity[d$variant_id == "var_A"],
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
  expect_setequal(d$output_type, c("ATAC", "CHIP"))
  expect_equal(nrow(d), 2L)
})

test_that("per = 'output_type' Tau values match a hand-computed reference", {
  # Per-modality tissue Tau: pool BOTH variants within each modality, then
  # compute Tau across biosamples.
  # ATAC tissue maxima across (var_A + var_B):
  #   Brain max(0.90, 0.95) = 0.95
  #   Liver max(0.87, 0.30) = 0.87
  #   Heart max(0.85, 0.20) = 0.85
  # CHIP tissue maxima:
  #   Brain max(0.88, 0.92) = 0.92
  #   Liver max(0.89, 0.25) = 0.89
  #   Heart max(0.84, 0.15) = 0.84
  obj <- .create_specificity_mock()
  res <- av_calc_specificity(obj, across = "biosample_name",
                             per = "output_type")
  d <- res$stats$specificity[["biosample_name"]]

  tau_atac <- .expect_tau(c(0.95, 0.87, 0.85))
  tau_chip <- .expect_tau(c(0.92, 0.89, 0.84))

  expect_equal(d$specificity[d$output_type == "ATAC"], tau_atac,
               tolerance = 1e-6)
  expect_equal(d$specificity[d$output_type == "CHIP"], tau_chip,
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
  mixed <- tibble::tibble(
    variant_id     = c("var_multi", "var_multi", "var_multi", "var_single"),
    quantile_score = c(0.90, 0.30, 0.20, 0.80),
    output_type    = factor(rep("ATAC", 4)),
    biosample_name = factor(c("Brain", "Liver", "Heart", "Brain"))
  )
  obj <- new_AlphaVarSet(
    data = mixed,
    meta = list(filename = "m.csv", active_score = "quantile_score",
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

# v1, v2 peak in Brain; v3 peaks in Liver -> Brain wins twice, Liver once.
.create_top_element_mock <- function() {
  mock_data <- tibble::tibble(
    variant_id     = c(rep("v1", 3), rep("v2", 3), rep("v3", 3)),
    quantile_score = c(0.90, 0.30, 0.20,
                       0.95, 0.20, 0.10,
                       0.20, 0.90, 0.10),
    output_type    = factor(rep("ATAC", 9)),
    biosample_name = factor(rep(c("Brain", "Liver", "Heart"), 3))
  )
  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = "mock.csv", active_score = "quantile_score",
                filter_history = list())
  )
}

test_that("style = 'top_element' counts winner frequency across anchors", {
  obj <- av_calc_specificity(.create_top_element_mock())
  p <- av_plot_specificity(obj, style = "top_element")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
  vals <- ggplot2::ggplot_build(p)$data[[1]]
  expect_setequal(vals$x, c(1, 2))
})

test_that("style = 'top_element' errors when the specificity slot is missing", {
  obj <- .create_top_element_mock()
  expect_error(av_plot_specificity(obj, style = "top_element"),
               "av_calc_specificity")
})

test_that("style = 'top_element' respects top_n", {
  obj <- av_calc_specificity(.create_top_element_mock())
  p <- av_plot_specificity(obj, style = "top_element", top_n = 1L)
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1]]), 1L)
})

# av_plot_specificity: style = "impact" (default, unchanged) -------------

test_that("style = 'impact' errors when the variant summary is missing", {
  obj <- av_calc_specificity(.create_specificity_mock())
  expect_error(av_plot_specificity(obj, style = "impact"),
               "Variant summary not found")
})

test_that("style = 'impact' draws the tier scatter from injected stats", {
  obj <- av_calc_specificity(.create_specificity_mock())
  obj$stats$summary[["variant_id"]] <- tibble::tibble(
    variant_id     = c("var_A", "var_B"),
    max_abs_score  = c(0.90, 0.95),
    evidence_tier  = c("Tier 1 (Direct)", "Tier 2 (Distal)"),
    target_gene    = c("GENE1", "GENE2"),
    alphavar_index = c(0.50, 0.80)
  )
  p <- av_plot_specificity(obj, style = "impact")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomPoint"))
})

test_that("av_plot_specificity rejects an unknown style", {
  obj <- av_calc_specificity(.create_specificity_mock())
  expect_error(av_plot_specificity(obj, style = "bogus"))
})
