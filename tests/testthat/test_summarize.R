# Tests for av_summarize()

# Fixtures -----------------------------------------------------------------

#' Controlled table with hand-set scores but real AlphaGenome vocabulary.
#'
#' 2 real variants x 3 real modalities, with INTENTIONAL track imbalance:
#'   ATAC:    1 track per variant (sparse)
#'   CHIP_TF: 4 tracks per variant (dense)
#'   CAGE:    1 track per variant (sparse)
#' Total: 6 tracks per variant. The imbalance is the point of the fixture: it is
#' exactly what balance_by has to correct. Scores stay hand-set so every
#' expectation below is computable on paper; only the category values are drawn
#' from the shipped file.
.create_summarize_mock <- function(include_raw = TRUE) {
  variants <- av_real("variant_id")
  tissues  <- av_real("biosample_name", n = 5)

  mock_data <- tibble::tibble(
    variant_id = rep(variants, each = 6),
    quantile_score = c(
      # Variant 1: ATAC=0.98, CHIP_TF=0.40,0.42,0.44,0.46, CAGE=0.80
      0.98, 0.40, 0.42, 0.44, 0.46, 0.80,
      # Variant 2: ATAC=0.50, CHIP_TF=0.90,0.91,0.92,0.93, CAGE=0.60
      0.50, 0.90, 0.91, 0.92, 0.93, 0.60
    ),
    output_type = factor(
      rep(c("ATAC", "CHIP_TF", "CHIP_TF", "CHIP_TF", "CHIP_TF", "CAGE"), 2),
      levels = c("ATAC", "CHIP_TF", "CAGE")
    ),
    # 5 distinct biosamples over 6 tracks per variant; the repeat is what makes
    # n_tissues (5) differ from n_tracks (6).
    biosample_name = factor(
      c(tissues[c(1, 2, 3, 4, 5, 1)], tissues[c(2, 1, 4, 5, 3, 1)]),
      levels = tissues
    )
  )

  if (include_raw) {
    mock_data$raw_score <- c(
      # Variant 1: 5 negative, 1 positive -> dominant sign = -1, prop = 5/6
      -3.5, -1.2, -0.8, -1.5, -0.9, 0.3,
      # Variant 2: all positive -> dominant sign = +1, prop = 6/6 = 1.0
      1.0, 2.5, 2.8, 3.0, 2.9, 1.5
    )
  }

  new_AlphaVarSet(
    data = mock_data,
    meta = list(
      filename = basename(av_test_path()),
      active_score = "quantile_score",
      filter_history = list()
    )
  )
}

#' Real data stripped down to the two required columns (edge case: no
#' biosample_name, so n_tissues cannot be computed).
.create_summarize_obj_no_biosample <- function() {
  new_AlphaVarSet(
    data = dplyr::select(av_test_data(),
                         dplyr::all_of(c("variant_id", "quantile_score"))),
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
}

# av_summarize: Basic Functionality -----------------------------------------

test_that("av_summarize returns an AlphaVarSet with summary in $stats", {
  res <- av_summarize(av_test_obj(), group_by = "variant_id")

  expect_s3_class(res, "AlphaVarSet")
  expect_true("summary" %in% names(res$stats))
  expect_true("variant_id" %in% names(res$stats$summary))
  expect_s3_class(res$stats$summary[["variant_id"]], "tbl_df")
})

test_that("av_summarize groups correctly by variant_id", {
  res <- av_summarize(av_test_obj(), group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  # The shipped file carries exactly the two rs1427407 alleles.
  expect_equal(nrow(tbl), 2)
  expect_true(all(av_real("variant_id") %in% tbl$variant_id))
})

test_that("av_summarize computes max_abs_score correctly", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()
  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  row_a <- tbl[tbl$variant_id == variants[1], ]
  row_b <- tbl[tbl$variant_id == variants[2], ]

  # Variant 1 max abs: max(0.98, 0.40, 0.42, 0.44, 0.46, 0.80) = 0.98
  expect_equal(row_a$max_abs_score, 0.98)
  # Variant 2 max abs: max(0.50, 0.90, 0.91, 0.92, 0.93, 0.60) = 0.93
  expect_equal(row_b$max_abs_score, 0.93)
})

test_that("av_summarize computes n_tracks correctly", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()
  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  # Both variants have 6 tracks each
  expect_equal(tbl$n_tracks[tbl$variant_id == variants[1]], 6L)
  expect_equal(tbl$n_tracks[tbl$variant_id == variants[2]], 6L)
})

test_that("av_summarize computes n_tissues correctly", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()
  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  row_a <- tbl[tbl$variant_id == variants[1], ]
  # Variant 1 biosamples: tissues 1,2,3,4,5,1 -> 5 unique
  expect_equal(row_a$n_tissues, 5L)
})

test_that("av_summarize returns NA for n_tissues when biosample_name absent", {
  obj <- .create_summarize_obj_no_biosample()
  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  expect_true(all(is.na(tbl$n_tissues)))
})

test_that("av_summarize computes n_sig_tracks with q_threshold", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()
  # threshold = 0.90 -> Variant 1: quantile_score >= 0.90 -> only 0.98 -> 1
  # Variant 2: 0.90, 0.91, 0.92, 0.93 -> 4
  res <- av_summarize(obj, group_by = "variant_id", q_threshold = 0.90)
  tbl <- res$stats$summary[["variant_id"]]

  expect_equal(tbl$n_sig_tracks[tbl$variant_id == variants[1]], 1L)
  expect_equal(tbl$n_sig_tracks[tbl$variant_id == variants[2]], 4L)
})

# av_summarize: Direction Consistency ---------------------------------------

test_that("direction_consistency computes correct proportion and sign", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock(include_raw = TRUE)
  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  row_a <- tbl[tbl$variant_id == variants[1], ]
  row_b <- tbl[tbl$variant_id == variants[2], ]

  # Variant 1: 5 negative, 1 positive -> dominant = -1, proportion = 5/6
  expect_equal(row_a$direction_sign, -1)
  expect_equal(row_a$direction_consistency, 5 / 6, tolerance = 1e-6)

  # Variant 2: 6 positive, 0 negative -> dominant = +1, proportion = 1.0
  expect_equal(row_b$direction_sign, 1)
  expect_equal(row_b$direction_consistency, 1.0)
})

test_that("direction_consistency returns NA when raw_score is missing", {
  obj <- .create_summarize_mock(include_raw = FALSE)
  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  expect_true(all(is.na(tbl$direction_consistency)))
  expect_true(all(is.na(tbl$direction_sign)))
})

test_that("direction_sign is NA when positive and negative track counts tie", {
  mock_data <- tibble::tibble(
    variant_id = rep(av_real("variant_id")[1], 6),
    quantile_score = rep(0.5, 6),
    raw_score = c(1, 1, 1, -1, -1, -1)
  )
  obj <- new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
  res <- av_summarize(obj, group_by = "variant_id")
  row <- res$stats$summary[["variant_id"]]

  expect_true(is.na(row$direction_sign))
  expect_equal(row$direction_consistency, 0.5)
})

test_that("direction_sign is NA when raw_score has no signed values", {
  mock_data <- tibble::tibble(
    variant_id = rep(av_real("variant_id")[1], 4),
    quantile_score = c(0.3, 0.4, 0.5, 0.6),
    raw_score = c(0, 0, 0, 0)
  )
  obj <- new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
  res <- av_summarize(obj, group_by = "variant_id")
  row <- res$stats$summary[["variant_id"]]

  expect_true(is.na(row$direction_sign))
  expect_true(is.na(row$direction_consistency))
})

# av_summarize: lead_by parameter -------------------------------------------

test_that("lead_category identifies correct output_type for max track", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()
  res <- av_summarize(obj, group_by = "variant_id", lead_by = "output_type")
  tbl <- res$stats$summary[["variant_id"]]

  # Variant 1 max = 0.98 is in ATAC
  expect_equal(
    tbl$lead_category[tbl$variant_id == variants[1]],
    "ATAC"
  )
  # Variant 2 max = 0.93 is in CHIP_TF
  expect_equal(
    tbl$lead_category[tbl$variant_id == variants[2]],
    "CHIP_TF"
  )
})

test_that("lead_category is character (not factor)", {
  res <- av_summarize(av_test_obj(), group_by = "variant_id",
                      lead_by = "output_type")
  tbl <- res$stats$summary[["variant_id"]]

  expect_type(tbl$lead_category, "character")
})

test_that("lead_category is NULL column when lead_by not specified", {
  obj <- .create_summarize_mock()
  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  expect_false("lead_category" %in% names(tbl))
})

# av_summarize: balance_by logic (THE CRITICAL TEST) ------------------------

test_that("balance_by equalizes sparse vs dense modalities for mean_score", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()

  # Without balance_by: CHIP_TF (4 tracks) dominates the mean
  res_naive <- av_summarize(obj, group_by = "variant_id")
  tbl_naive <- res_naive$stats$summary[["variant_id"]]

  # With balance_by: each output_type gets equal weight
  res_balanced <- av_summarize(obj, group_by = "variant_id",
                               balance_by = "output_type")
  tbl_balanced <- res_balanced$stats$summary[["variant_id"]]

  # For Variant 1:
  # Naive mean = mean(0.98, 0.40, 0.42, 0.44, 0.46, 0.80) = 0.5833...
  # Balanced: ATAC mean=0.98, CHIP_TF mean=mean(0.40,0.42,0.44,0.46)=0.43,
  #           CAGE mean=0.80 -> balanced mean = mean(0.98, 0.43, 0.80) = 0.7367
  row_a_naive <- tbl_naive[tbl_naive$variant_id == variants[1], ]
  row_a_balanced <- tbl_balanced[tbl_balanced$variant_id == variants[1], ]

  expect_equal(row_a_naive$mean_score,
               mean(c(0.98, 0.40, 0.42, 0.44, 0.46, 0.80)),
               tolerance = 1e-6)
  expect_equal(row_a_balanced$mean_score,
               mean(c(0.98, mean(c(0.40, 0.42, 0.44, 0.46)), 0.80)),
               tolerance = 1e-6)

  # Balanced mean should be higher because ATAC (sparse, high) gets more weight
  expect_true(row_a_balanced$mean_score > row_a_naive$mean_score)
})

test_that("balance_by does NOT affect max_abs_score", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()

  res_naive <- av_summarize(obj, group_by = "variant_id")
  res_balanced <- av_summarize(obj, group_by = "variant_id",
                               balance_by = "output_type")

  tbl_n <- res_naive$stats$summary[["variant_id"]]
  tbl_b <- res_balanced$stats$summary[["variant_id"]]

  # max must be identical regardless of balance_by
  expect_equal(
    tbl_n$max_abs_score[tbl_n$variant_id == variants[1]],
    tbl_b$max_abs_score[tbl_b$variant_id == variants[1]]
  )
})

test_that("balance_by does NOT affect n_sig_tracks", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()

  res_naive <- av_summarize(obj, group_by = "variant_id", q_threshold = 0.90)
  res_balanced <- av_summarize(obj, group_by = "variant_id",
                               balance_by = "output_type", q_threshold = 0.90)

  tbl_n <- res_naive$stats$summary[["variant_id"]]
  tbl_b <- res_balanced$stats$summary[["variant_id"]]

  # n_sig_tracks must be identical (raw count, not balanced)
  expect_equal(
    tbl_n$n_sig_tracks[tbl_n$variant_id == variants[2]],
    tbl_b$n_sig_tracks[tbl_b$variant_id == variants[2]]
  )
})

test_that("balance_by does NOT affect lead_category", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock()

  res_balanced <- av_summarize(obj, group_by = "variant_id",
                               balance_by = "output_type", lead_by = "output_type")
  tbl <- res_balanced$stats$summary[["variant_id"]]

  # lead_category should still reflect the single max track, not balanced
  expect_equal(
    tbl$lead_category[tbl$variant_id == variants[1]],
    "ATAC"
  )
})

# av_summarize: Edge cases --------------------------------------------------

test_that("av_summarize errors on missing group_by column", {
  expect_error(av_summarize(av_test_obj(), group_by = "nonexistent"), "not found")
})

test_that("av_summarize errors on missing balance_by column", {
  expect_error(
    av_summarize(av_test_obj(), group_by = "variant_id", balance_by = "nonexistent"),
    "not found"
  )
})

test_that("av_summarize works with different group_by columns", {
  obj <- .create_summarize_mock()
  res <- av_summarize(obj, group_by = "output_type")
  tbl <- res$stats$summary[["output_type"]]

  expect_equal(nrow(tbl), 3)  # ATAC, CHIP_TF, CAGE
  expect_true("output_type" %in% names(tbl))
})

test_that("av_summarize respects active quantile_score via get_sc()", {
  variants <- av_real("variant_id")
  obj <- .create_summarize_mock(include_raw = TRUE)
  obj$meta$active_score <- "raw_score"

  res <- av_summarize(obj, group_by = "variant_id")
  tbl <- res$stats$summary[["variant_id"]]

  # Variant 1 raw scores: -3.5, -1.2, -0.8, -1.5, -0.9, 0.3
  # max abs = 3.5
  row_a <- tbl[tbl$variant_id == variants[1], ]
  expect_equal(row_a$max_abs_score, 3.5)
})

# Canonical per-variant prioritization recipe (ex av_summarize_regulatory_impact):
# av_summarize grouped by variant_id, balanced and led by output_type.
test_that("per-variant recipe summarizes one row per variant with lead_category", {
  obj <- av_test_obj()
  res <- av_summarize(obj, group_by = "variant_id",
                      balance_by = "output_type", lead_by = "output_type")
  tbl <- res$stats$summary[["variant_id"]]

  expect_s3_class(res, "AlphaVarSet")
  expect_equal(nrow(tbl), length(unique(obj$data$variant_id)))
  expect_true("lead_category" %in% names(tbl))
  expect_type(tbl$lead_category, "character")
})
