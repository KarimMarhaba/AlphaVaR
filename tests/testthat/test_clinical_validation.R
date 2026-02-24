# ===========================================================================
# Tests for R/12_clinical_validation.R
# TASK_27: Clinical Validation Engine (Sprint B)
# ===========================================================================

# ---------------------------------------------------------------------------
# Helper: create a robust synthetic AlphaVarSet with clinical annotations
# ---------------------------------------------------------------------------
.create_validation_mock_data <- function(n = 100, seed = 42) {
  set.seed(seed)


  # --- Generate realistic clinical categories ---
  # 20% pathogenic, 15% VUS, 10% benign-labeled, 55% no ClinVar
  category <- sample(
    c("Pathogenic", "Likely_pathogenic", "Benign", "Uncertain_significance", NA_character_),
    n,
    replace = TRUE,
    prob = c(0.10, 0.10, 0.10, 0.15, 0.55)
  )

  # Scores: pathogenic variants get HIGHER scores on average
  scores <- numeric(n)
  for (i in seq_len(n)) {
    if (!is.na(category[i]) && category[i] %in% c("Pathogenic", "Likely_pathogenic")) {
      scores[i] <- stats::rbeta(1, shape1 = 5, shape2 = 2)  # skewed high
    } else if (!is.na(category[i]) && category[i] == "Benign") {
      scores[i] <- stats::rbeta(1, shape1 = 2, shape2 = 5)  # skewed low
    } else {
      scores[i] <- stats::rbeta(1, shape1 = 2, shape2 = 2)  # moderate
    }
  }

  # ACMG-aligned classification (same logic as av_annotate_clinvar)
  is_pathogenic <- !is.na(category) &
    (category %in% c("Pathogenic", "Likely_pathogenic"))
  is_vus <- !is.na(category) & category == "Uncertain_significance"
  is_high_interest <- (scores > 0.95) & !is_pathogenic

  d <- tibble::tibble(
    variant_id              = paste0("var_", seq_len(n)),
    score                   = scores,
    raw_score               = (scores - 0.5) * 2,
    modality                = sample(c("ATAC", "H3K27ac", "DNase"), n, replace = TRUE),
    gene                    = sample(c("FOXP2", "SHANK3", "NPAS3", "CHD8", "NRXN1"), n, replace = TRUE),
    coords                  = paste0("chr1:", seq_len(n) * 100, "-", seq_len(n) * 100),
    clinical_significance   = category,
    clinvar_id              = ifelse(!is.na(category), paste0("RCV", seq_len(n)), NA_character_),
    clinvar_trait            = ifelse(!is.na(category), "TestTrait", NA_character_),
    is_pathogenic           = is_pathogenic,
    is_vus                  = is_vus,
    is_high_interest        = is_high_interest
  )

  structure(
    list(
      data  = d,
      stats = list(),
      meta  = list(active_score = "score")
    ),
    class = "AlphaVarSet"
  )
}

# --- Variant without gene column ---
.create_mock_no_gene <- function(n = 50, seed = 42) {
  obj <- .create_validation_mock_data(n = n, seed = seed)
  obj$data$gene <- NULL
  obj
}

# --- Variant without clinical annotations ---
.create_mock_no_clinical <- function() {
  d <- tibble::tibble(
    variant_id = paste0("v", 1:10),
    score      = seq(0.1, 1, by = 0.1),
    modality   = "ATAC"
  )
  structure(
    list(data = d, stats = list(), meta = list(active_score = "score")),
    class = "AlphaVarSet"
  )
}

# ===========================================================================
# 1. av_calc_clinical_validation() – The Statistical Brain
# ===========================================================================

test_that("av_calc_clinical_validation rejects non-AlphaVarSet input", {
  expect_error(av_calc_clinical_validation(list()), "AlphaVarSet")
})

test_that("av_calc_clinical_validation errors without clinical columns", {
  obj <- .create_mock_no_clinical()
  expect_error(av_calc_clinical_validation(obj), "is_pathogenic")
})

test_that("av_calc_clinical_validation computes ROC and stores stats", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  res <- av_calc_clinical_validation(obj)

  # ROC stats stored

  expect_true("clinical_validation" %in% names(res$stats))
  expect_true("roc" %in% names(res$stats$clinical_validation))

  roc_stats <- res$stats$clinical_validation$roc
  expect_true("auc" %in% names(roc_stats))
  expect_true("ci_lower" %in% names(roc_stats))
  expect_true("ci_upper" %in% names(roc_stats))

  # AUC should be between 0 and 1
  expect_gte(roc_stats$auc, 0)
  expect_lte(roc_stats$auc, 1)

  # Pathogenic scores are designed to be higher → AUC > 0.5
  expect_gt(roc_stats$auc, 0.5)
})

test_that("av_calc_clinical_validation computes Wilcoxon for Path vs Benign", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  res <- av_calc_clinical_validation(obj)

  expect_true("wilcoxon" %in% names(res$stats$clinical_validation))
  wilcox <- res$stats$clinical_validation$wilcoxon
  expect_true("p_value" %in% names(wilcox))
  expect_true("median_pathogenic" %in% names(wilcox))
  expect_true("median_benign" %in% names(wilcox))
})

test_that("av_calc_clinical_validation computes summary counts", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  res <- av_calc_clinical_validation(obj)

  expect_true("summary" %in% names(res$stats$clinical_validation))
  summary_tbl <- res$stats$clinical_validation$summary
  expect_s3_class(summary_tbl, "tbl_df")
  expect_true(all(c("n_pathogenic", "n_vus", "n_high_interest", "n_total") %in%
                    colnames(summary_tbl)))
})

test_that("av_calc_clinical_validation respects get_sc (Smart Switch)", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)

  # Default: quantile score
  res_q <- av_calc_clinical_validation(obj)

  # Make raw_score non-monotonically related to score so AUC differs
  set.seed(99)
  obj$data$raw_score <- stats::rnorm(nrow(obj$data))
  obj$meta$active_score <- "raw_score"
  res_r <- av_calc_clinical_validation(obj)

  # AUCs should differ (different underlying predictor)
  expect_false(identical(res_q$stats$clinical_validation$roc$auc,
                         res_r$stats$clinical_validation$roc$auc))
})

test_that("av_calc_clinical_validation with group_by produces per-group summary", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 200, seed = 123)
  res <- av_calc_clinical_validation(obj, group_by = "modality")

  summary_tbl <- res$stats$clinical_validation$summary
  # Should have a grouping column
  expect_true("group" %in% colnames(summary_tbl))
  # Should have >1 row (one per modality)
  expect_gt(nrow(summary_tbl), 1L)
})

test_that("av_calc_clinical_validation stops with 0 pathogenic variants", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 50)
  # Remove all pathogenic labels
  obj$data$is_pathogenic <- FALSE
  expect_error(av_calc_clinical_validation(obj), "pathogenic")
})

# ===========================================================================
# 2. av_clinvar_summary() – Accessor
# ===========================================================================

test_that("av_clinvar_summary returns summary tibble", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  result <- av_clinvar_summary(obj)
  expect_s3_class(result, "tbl_df")
  expect_true(all(c("n_pathogenic", "n_vus", "n_high_interest") %in%
                    colnames(result)))
})

test_that("av_clinvar_summary auto-computes if stats missing", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  # Stats slot is empty
  expect_length(obj$stats, 0L)
  result <- av_clinvar_summary(obj)
  expect_s3_class(result, "tbl_df")
})

test_that("av_clinvar_summary returns pre-computed stats without re-calculating", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  obj <- av_calc_clinical_validation(obj)
  # Should return directly from stats
  result <- av_clinvar_summary(obj)
  expect_identical(result, obj$stats$clinical_validation$summary)
})

test_that("av_clinvar_summary errors gracefully without clinical columns", {
  obj <- .create_mock_no_clinical()
  expect_error(av_clinvar_summary(obj), "clinical")
})

# ===========================================================================
# 3. av_plot_clinvar_roc() – Pure Viz
# ===========================================================================

test_that("av_plot_clinvar_roc returns a ggplot", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  obj <- av_calc_clinical_validation(obj)
  p <- av_plot_clinvar_roc(obj)
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_clinvar_roc auto-computes if stats missing", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  p <- av_plot_clinvar_roc(obj)
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_clinvar_roc errors without clinical columns", {
  obj <- .create_mock_no_clinical()
  expect_error(av_plot_clinvar_roc(obj))
})

# ===========================================================================
# 4. av_plot_clinvar_dist() – Pure Viz
# ===========================================================================

test_that("av_plot_clinvar_dist returns a ggplot", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  obj <- av_calc_clinical_validation(obj)
  p <- av_plot_clinvar_dist(obj)
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_clinvar_dist auto-computes if stats missing", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  p <- av_plot_clinvar_dist(obj)
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_clinvar_dist respects Smart Switch", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  obj$meta$active_score <- "raw_score"
  p <- av_plot_clinvar_dist(obj)
  expect_s3_class(p, "ggplot")
  # Y-axis label should reflect raw score
  expect_true(grepl("Raw", p$labels$y, ignore.case = TRUE))
})

# ===========================================================================
# 5. av_plot_clinvar_mismatch() – Pure Viz
# ===========================================================================

test_that("av_plot_clinvar_mismatch returns a ggplot", {
  skip_if_not_installed("pROC")
  obj <- .create_validation_mock_data(n = 100)
  p <- av_plot_clinvar_mismatch(obj)
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_clinvar_mismatch works without gene column (Guard)", {
  skip_if_not_installed("pROC")
  obj <- .create_mock_no_gene(n = 100)
  p <- av_plot_clinvar_mismatch(obj)
  expect_s3_class(p, "ggplot")
  # Subtitle should indicate genes are unavailable
  expect_true(grepl("gene|unavailable|not available", p$labels$subtitle,
                     ignore.case = TRUE))
})

test_that("av_plot_clinvar_mismatch requires is_high_interest column", {
  obj <- .create_mock_no_clinical()
  expect_error(av_plot_clinvar_mismatch(obj), "is_high_interest")
})

test_that("av_plot_clinvar_mismatch requires both score and raw_score", {
  obj <- .create_validation_mock_data(n = 50)
  obj$data$raw_score <- NULL
  expect_error(av_plot_clinvar_mismatch(obj), "raw_score")
})
