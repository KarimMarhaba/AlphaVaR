# Tests for av_calc_pleiotropy()
# TASK: Pleiotropy Index & Tissue Mapping

# ===========================================================================
# Test Fixtures
# ===========================================================================

#' Create a mock AlphaVarSet with known tissue scores for pleiotropy testing.
#' 2 variants × 3 tissues × 2 modalities:
#'   Variant A: Brain=0.90, Liver=0.88, Heart=0.85 → low CV (systemic)
#'   Variant B: Brain=0.95, Liver=0.30, Heart=0.20 → high CV (tissue-specific)
.create_pleiotropy_mock <- function() {
  mock_data <- tibble::tibble(
    variant_id = c(
      # Variant A: 6 rows (3 tissues × 2 modalities)
      rep("var_A", 6),
      # Variant B: 6 rows
      rep("var_B", 6)
    ),
    score = c(
      # Var A, Brain: ATAC=0.90, CHIP=0.88
      0.90, 0.88,
      # Var A, Liver: ATAC=0.87, CHIP=0.89
      0.87, 0.89,
      # Var A, Heart: ATAC=0.85, CHIP=0.84
      0.85, 0.84,
      # Var B, Brain: ATAC=0.95, CHIP=0.92
      0.95, 0.92,
      # Var B, Liver: ATAC=0.30, CHIP=0.25
      0.30, 0.25,
      # Var B, Heart: ATAC=0.20, CHIP=0.15
      0.20, 0.15
    ),
    modality = factor(rep(c("ATAC", "CHIP"), 6)),
    biosample_name = factor(c(
      "Brain", "Brain", "Liver", "Liver", "Heart", "Heart",
      "Brain", "Brain", "Liver", "Liver", "Heart", "Heart"
    ))
  )

  obj <- structure(
    list(
      data = mock_data,
      stats = list(),
      meta = list(
        filename = "mock_pleiotropy.csv",
        active_score = "score",
        filter_history = list()
      )
    ),
    class = "AlphaVarSet"
  )

  # Pre-populate the variant summary (simulating av_summarize_regulatory_impact)
  obj$stats$summary <- list()
  obj$stats$summary[["variant_id"]] <- tibble::tibble(
    variant_id = c("var_A", "var_B"),
    max_abs_score = c(0.90, 0.95),
    n_tracks = c(6L, 6L)
  )

  obj
}

#' Mock with only 1 tissue for a variant (edge case)
.create_pleiotropy_mock_single_tissue <- function() {
  mock_data <- tibble::tibble(
    variant_id = c("var_X", "var_X"),
    score = c(0.80, 0.75),
    modality = factor(c("ATAC", "CHIP")),
    biosample_name = factor(c("Brain", "Brain"))
  )

  obj <- structure(
    list(
      data = mock_data,
      stats = list(summary = list(
        variant_id = tibble::tibble(
          variant_id = "var_X",
          max_abs_score = 0.80
        )
      )),
      meta = list(filename = "mock.csv", active_score = "score",
                  filter_history = list())
    ),
    class = "AlphaVarSet"
  )
  obj
}

# ===========================================================================
# Guards
# ===========================================================================

test_that("av_calc_pleiotropy errors when variant summary is missing", {
  obj <- .create_pleiotropy_mock()
  obj$stats$summary <- list()  # wipe

  expect_error(av_calc_pleiotropy(obj), "summary.*not found|Run.*av_summarize")
})

test_that("av_calc_pleiotropy errors when biosample_name is absent", {
  obj <- .create_pleiotropy_mock()
  obj$data$biosample_name <- NULL

  expect_error(av_calc_pleiotropy(obj), "biosample_name")
})

# ===========================================================================
# Pleiotropy Index
# ===========================================================================

test_that("pleiotropy_index calculates sd/mean correctly", {
  obj <- .create_pleiotropy_mock()
  res <- av_calc_pleiotropy(obj)
  tbl <- res$stats$summary[["variant_id"]]

  # Variant A tissue scores: max(abs) per tissue
  # Brain: max(0.90, 0.88) = 0.90
  # Liver: max(0.87, 0.89) = 0.89
  # Heart: max(0.85, 0.84) = 0.85
  scores_a <- c(0.90, 0.89, 0.85)
  expected_cv_a <- sd(scores_a) / mean(scores_a)

  # Variant B tissue scores:
  # Brain: max(0.95, 0.92) = 0.95
  # Liver: max(0.30, 0.25) = 0.30
  # Heart: max(0.20, 0.15) = 0.20
  scores_b <- c(0.95, 0.30, 0.20)
  expected_cv_b <- sd(scores_b) / mean(scores_b)

  row_a <- tbl[tbl$variant_id == "var_A", ]
  row_b <- tbl[tbl$variant_id == "var_B", ]

  expect_equal(row_a$pleiotropy_index, expected_cv_a, tolerance = 1e-6)
  expect_equal(row_b$pleiotropy_index, expected_cv_b, tolerance = 1e-6)

  # Variant B should be more tissue-specific (higher CV)
  expect_true(row_b$pleiotropy_index > row_a$pleiotropy_index)
})

test_that("pleiotropy_index is NA for single-tissue variants", {
  obj <- .create_pleiotropy_mock_single_tissue()
  res <- av_calc_pleiotropy(obj)
  tbl <- res$stats$summary[["variant_id"]]

  expect_true(is.na(tbl$pleiotropy_index[tbl$variant_id == "var_X"]))
})

# ===========================================================================
# Top Tissue
# ===========================================================================

test_that("top_tissue identifies the correct highest-scoring tissue", {
  obj <- .create_pleiotropy_mock()
  res <- av_calc_pleiotropy(obj)
  tbl <- res$stats$summary[["variant_id"]]

  # Variant A: Brain (0.90) > Liver (0.89) > Heart (0.85)
  expect_equal(tbl$top_tissue[tbl$variant_id == "var_A"], "Brain")
  # Variant B: Brain (0.95) > Liver (0.30) > Heart (0.20)
  expect_equal(tbl$top_tissue[tbl$variant_id == "var_B"], "Brain")
})

test_that("top_tissue is character type (not factor)", {
  obj <- .create_pleiotropy_mock()
  res <- av_calc_pleiotropy(obj)
  tbl <- res$stats$summary[["variant_id"]]

  expect_type(tbl$top_tissue, "character")
})

# ===========================================================================
# Merge into existing summary
# ===========================================================================

test_that("new columns are joined into existing variant summary", {
  obj <- .create_pleiotropy_mock()
  res <- av_calc_pleiotropy(obj)
  tbl <- res$stats$summary[["variant_id"]]

  # Original columns still present
  expect_true("max_abs_score" %in% names(tbl))
  expect_true("n_tracks" %in% names(tbl))

  # New columns added
  expect_true("pleiotropy_index" %in% names(tbl))
  expect_true("top_tissue" %in% names(tbl))
})

test_that("merge does not duplicate rows", {
  obj <- .create_pleiotropy_mock()
  n_before <- nrow(obj$stats$summary[["variant_id"]])
  res <- av_calc_pleiotropy(obj)
  n_after <- nrow(res$stats$summary[["variant_id"]])

  expect_equal(n_before, n_after)
})

test_that("av_calc_pleiotropy returns an AlphaVarSet", {
  obj <- .create_pleiotropy_mock()
  res <- av_calc_pleiotropy(obj)

  expect_s3_class(res, "AlphaVarSet")
})

# ===========================================================================
# Active score (get_sc) integration
# ===========================================================================

test_that("av_calc_pleiotropy respects active score via get_sc()", {
  obj <- .create_pleiotropy_mock()
  # Add a raw_score column with different values
  obj$data$raw_score <- c(
    # Var A: Brain=-3, -2.5, Liver=-1, -0.5, Heart=-4, -3.8
    -3.0, -2.5, -1.0, -0.5, -4.0, -3.8,
    # Var B
    1.0, 0.5, 2.0, 1.8, 0.3, 0.2
  )
  obj$meta$active_score <- "raw_score"

  res <- av_calc_pleiotropy(obj)
  tbl <- res$stats$summary[["variant_id"]]

  # Var A raw tissue scores (max abs):
  # Brain: max(3.0, 2.5) = 3.0, Liver: max(1.0, 0.5) = 1.0, Heart: max(4.0, 3.8) = 4.0
  # Top tissue should be Heart (highest abs raw score)
  expect_equal(tbl$top_tissue[tbl$variant_id == "var_A"], "Heart")

  scores_a <- c(3.0, 1.0, 4.0)
  expect_equal(tbl$pleiotropy_index[tbl$variant_id == "var_A"],
               sd(scores_a) / mean(scores_a), tolerance = 1e-6)
})
