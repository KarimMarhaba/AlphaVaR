# Tests for av_score_evidence()
# TASK_EVIDENCE_REFACTOR: dual-method causal evidence scoring with
# quantile-gatekeeper / raw-impact, multi-category evidence
# classification, and idempotent merges.

# ===========================================================================
# Test Fixtures
# ===========================================================================

# These fixtures are calibrated to a 0.95 evidence gate, pinned explicitly on
# the calls below so these tests verify evidence LOGIC (tiering, aggregation,
# weighting) independent of the package default (.AV_Q_DEFAULT).

#' Create a mock AlphaVarSet with known gene_name scores for evidence testing.
#'
#' 2 variants:
#'   var_TIER1: Has RNA_SEQ tracks with gene_name annotations → Tier 1
#'   var_TIER2: Only ATAC tracks, no gene_name annotations → Tier 2
.create_evidence_mock <- function() {
  mock_data <- tibble::tibble(
    variant_id = c(
      rep("var_TIER1", 8),
      rep("var_TIER2", 4)
    ),
    quantile_score = c(
      0.98, 0.96, 0.94,
      0.80, 0.75, 0.70,
      0.99, 0.97,
      0.90, 0.88, 0.85, 0.80
    ),
    gene_name = c(
      "GeneA", "GeneA", "GeneA",
      "GeneB", "GeneB", "GeneB",
      NA_character_, NA_character_,
      NA_character_, NA_character_, NA_character_, NA_character_
    ),
    gene_type = c(
      rep("protein_coding", 6),
      NA_character_, NA_character_,
      NA_character_, NA_character_, NA_character_, NA_character_
    ),
    output_type = factor(c(
      rep("RNA_SEQ", 6), "ATAC", "ATAC",
      "ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE"
    )),
    dist_to_tss = c(
      rep(15000, 8),
      rep(120000, 4)
    ),
    nearest_gene = c(
      rep("12345", 8),
      rep("67890", 4)
    ),
    gene_symbol = c(
      rep("NearGene1", 8),
      rep("NearGene2", 4)
    ),
    region_type = c(
      rep("cds", 8),
      rep("intergenic", 4)
    ),
    biosample_name = c(
      "Brain", "Heart", "Liver", "Brain", "Heart", "Liver", "Brain", "Heart",
      "Kidney", "Kidney", "Spleen", "Spleen"
    ),
    biosample_type = factor(c(
      rep("tissue", 6), "primary_cell", "primary_cell",
      "cell_line", "cell_line", "tissue", "tissue"
    )),
    scored_interval = c(
      rep("chr1:100-100", 8),
      rep("chr2:200-200", 4)
    )
  )

  obj <- new_AlphaVarSet(
    data = mock_data,
    meta = list(
      filename = "mock_evidence.csv",
      active_score = "quantile_score",
      filter_history = list()
    )
  )

  obj$stats$summary <- list()
  obj$stats$summary[["variant_id"]] <- tibble::tibble(
    variant_id = c("var_TIER1", "var_TIER2"),
    max_abs_score = c(0.99, 0.90),
    n_tracks = c(8L, 4L),
    n_sig_tracks = c(4L, 2L),
    direction_consistency = c(0.7, 0.8),
    lead_category = c("ATAC", "CHIP_HISTONE")
  )

  # Tissue specificity now lives in its own slot; weighted scoring reads
  # top_element from here (per av_calc_specificity(across = "biosample_name")).
  obj$stats$specificity <- list()
  obj$stats$specificity[["biosample_name"]] <- tibble::tibble(
    variant_id = c("var_TIER1", "var_TIER2"),
    specificity = c(0.02, 0.05),
    n_elements = c(3L, 2L),
    top_element = c("Brain", "Kidney")
  )

  obj
}

.create_evidence_mock_no_annotation <- function() {
  mock_data <- tibble::tibble(
    variant_id = "var_X",
    quantile_score = 0.95,
    output_type = factor("ATAC"),
    gene_name = NA_character_,
    gene_type = NA_character_,
    scored_interval = "chr3:300-300"
  )

  obj <- new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = "mock.csv", active_score = "quantile_score",
                filter_history = list())
  )
  obj$stats$summary <- list(
    variant_id = tibble::tibble(
      variant_id = "var_X",
      max_abs_score = 0.95,
      n_tracks = 1L,
      n_sig_tracks = 1L
    )
  )
  obj
}

.create_evidence_mock_gene_types <- function() {
  mock_data <- tibble::tibble(
    variant_id = rep("var_MIXED", 6),
    quantile_score = c(0.98, 0.97, 0.96, 0.99, 0.95, 0.50),
    gene_name = c("ProtGene", "ProtGene", "ProtGene",
             "LncGene", "LncGene", "PseudoGene"),
    gene_type = c("protein_coding", "protein_coding", "protein_coding",
                  "lncRNA", "lncRNA", "processed_pseudogene"),
    output_type = factor(rep("RNA_SEQ", 6)),
    dist_to_tss = rep(5000, 6),
    nearest_gene = rep("111", 6),
    gene_symbol = rep("NearbyGene", 6),
    region_type = rep("promoter", 6),
    biosample_name = rep("Brain", 6),
    biosample_type = factor(rep("tissue", 6)),
    scored_interval = rep("chr5:500-500", 6)
  )

  obj <- new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = "mock.csv", active_score = "quantile_score",
                filter_history = list())
  )
  obj$stats$summary <- list(
    variant_id = tibble::tibble(
      variant_id = "var_MIXED",
      max_abs_score = 0.99,
      n_tracks = 6L,
      n_sig_tracks = 5L,
      lead_category = "RNA_SEQ",
      top_tissue = "Brain"
    )
  )
  obj
}


# ===========================================================================
# Guards
# ===========================================================================

test_that("av_score_evidence errors when variant summary is missing", {
  obj <- .create_evidence_mock()
  obj$stats$summary <- list()

  expect_error(av_score_evidence(obj), "summary.*not found|Run.*av_summarize")
})

test_that("av_score_evidence errors when dist_to_tss column is absent", {
  obj <- .create_evidence_mock_no_annotation()

  expect_error(av_score_evidence(obj), "dist_to_tss|av_annotate_genes")
})

test_that("av_score_evidence errors on non-AlphaVarSet input", {
  expect_error(av_score_evidence(list()), "AlphaVarSet")
})

test_that("weighted method errors when av_calc_specificity has not run", {
  obj <- .create_evidence_mock()
  obj$stats$specificity <- list()  # tissue specificity not computed

  expect_error(av_score_evidence(obj, method = "weighted", q_threshold = 0.95),
               "av_calc_specificity")
})

test_that("av_score_evidence warns when quantile_score column is absent", {
  obj <- .create_evidence_mock()
  obj$data$quantile_score <- NULL
  obj$data$raw_score <- runif(nrow(obj$data), 0.5, 5)
  obj$meta$active_score <- "raw_score"

  expect_warning(av_score_evidence(obj, method = "data_driven", q_threshold = 0.95),
                 "quantile_score.*not found")
})

# ===========================================================================
# Tier 1: Direct Gene Link
# ===========================================================================

test_that("Tier 1 correctly identifies target gene_name by mean(abs(quantile_score))", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  expect_equal(row_t1$target_gene, "GeneA")
  expect_equal(row_t1$evidence_tier, "Tier 1 (Direct)")
})

test_that("Tier 1 n_target_genes reflects number of qualifying genes", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  # Only GeneA passes the q_threshold (0.98 and 0.96).
  expect_equal(row_t1$n_target_genes, 1L)
})

test_that("Tier 1 distance_to_tss is extracted from real data (not hardcoded)", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$distance_to_tss, 15000)
})

test_that("all_target_genes lists all qualifying Tier 1 genes pipe-separated", {
  obj <- .create_evidence_mock()
  # Bump GeneB's two top tracks to qualify
  geneb_idx <- which(!is.na(obj$data$gene_name) & obj$data$gene_name == "GeneB")
  obj$data$quantile_score[geneb_idx[1:2]] <- c(0.97, 0.96)

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]
  row <- tbl[tbl$variant_id == "var_TIER1", ]

  expect_equal(row$all_target_genes, "GeneA|GeneB")
  expect_true(row$target_gene %in% c("GeneA", "GeneB"))
})

# ===========================================================================
# Tier 2: Proximity Fallback
# ===========================================================================

test_that("Tier 2 correctly falls back to annotated gene_name", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$target_gene, "NearGene2")
  expect_equal(row_t2$evidence_tier, "Tier 2 (Distal)")
  expect_equal(row_t2$n_target_genes, 0L)
  expect_true(is.na(row_t2$all_target_genes))
})

test_that("Tier 2 applies exponential distance decay correctly", {
  obj <- .create_evidence_mock()
  half_life <- 50000
  res <- av_score_evidence(obj, method = "data_driven",
                           decay_half_life = half_life)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expected_decay <- exp(-log(2) * (120000 / half_life))
  expected_index <- 0.90 * 0.5 * expected_decay

  expect_equal(row_t2$alphavar_index, expected_index, tolerance = 1e-8)
  expect_equal(row_t2$distance_to_tss, 120000)
  expect_equal(row_t2$decay_factor, expected_decay, tolerance = 1e-8)
})

test_that("Tier 2 prefers gene_symbol over nearest_gene", {
  obj <- .create_evidence_mock()
  obj$data$gene_symbol[obj$data$variant_id == "var_TIER2"] <- NA_character_

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$target_gene, "67890")
})

# ===========================================================================
# Data-Driven Mode: Confidence Modifier
# ===========================================================================

test_that("data_driven mode applies confidence_modifier to Tier 1", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  # Tier 1 decay_factor = 1.0; alphavar_index = max_abs_score * confidence_modifier
  expect_equal(row_t1$alphavar_index, 0.99 * 0.5, tolerance = 1e-8)
})

test_that("data_driven mode stores confidence_modifier column", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  expect_true("confidence_modifier" %in% names(tbl))

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$confidence_modifier, 4 / 8, tolerance = 1e-8)

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$confidence_modifier, 2 / 4, tolerance = 1e-8)
})

test_that("data_driven mode does not produce weight_* columns", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  expect_false("weight_biosample" %in% names(tbl))
  expect_false("weight_modality" %in% names(tbl))
  expect_false("weight_region" %in% names(tbl))
})

test_that("data_driven mode handles n_tracks == 0 gracefully", {
  obj <- .create_evidence_mock()
  obj$stats$summary[["variant_id"]]$n_tracks[1] <- 0L
  obj$stats$summary[["variant_id"]]$n_sig_tracks[1] <- 0L

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$confidence_modifier, 0)
  expect_equal(row_t1$alphavar_index, 0)
})

# ===========================================================================
# Weighted Mode: Weight Lookups
# ===========================================================================

test_that("weighted mode applies region_weight for Tier 1", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  # region_type = "cds" → 0.9; Tier 1 uses only region weight
  expect_equal(row_t1$alphavar_index, 0.99 * 0.9, tolerance = 1e-8)
})

test_that("weighted mode stores NA_real_ for bypassed Tier 1 weights", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  expect_equal(row_t1$weight_region, 0.9, tolerance = 1e-8)
  expect_true(is.na(row_t1$weight_modality))
  expect_true(is.na(row_t1$weight_biosample))
})

test_that("weighted mode applies all weights for Tier 2", {
  obj <- .create_evidence_mock()
  half_life <- 50000
  res <- av_score_evidence(obj, method = "weighted",
                           decay_half_life = half_life)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # region "intergenic" = 0.4, modality "CHIP_HISTONE" = 0.8,
  # biosample "cell_line" = 0.6 (top_tissue = "Kidney")
  expected_decay <- exp(-log(2) * (120000 / half_life))
  expected_index <- 0.90 * 0.6 * 0.8 * 0.4 * expected_decay

  expect_equal(row_t2$alphavar_index, expected_index, tolerance = 1e-8)
  expect_equal(row_t2$weight_region, 0.4, tolerance = 1e-8)
  expect_equal(row_t2$weight_modality, 0.8, tolerance = 1e-8)
  expect_equal(row_t2$weight_biosample, 0.6, tolerance = 1e-8)
})

test_that("weighted mode correctly extracts biosample_type from top_tissue", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_biosample, 0.6, tolerance = 1e-8)
})

test_that("weighted mode falls back to default when biosample_type is NA", {
  obj <- .create_evidence_mock()
  obj$stats$specificity[["biosample_name"]]$top_element[2] <- "UnknownTissue"

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_biosample, 0.5, tolerance = 1e-8)
})

test_that("weighted mode falls back to default for unknown region_type", {
  obj <- .create_evidence_mock()
  obj$data$region_type[obj$data$variant_id == "var_TIER2"] <- "unknown_region"

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_region, 0.5, tolerance = 1e-8)
})

test_that("weighted mode falls back to default for unknown lead_category", {
  obj <- .create_evidence_mock()
  obj$stats$summary[["variant_id"]]$lead_category[2] <- "UNKNOWN_MODALITY"

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_modality, 0.7, tolerance = 1e-8)
})

test_that("weighted mode does not produce confidence_modifier column", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  expect_false("confidence_modifier" %in% names(tbl))
})

test_that("weighted mode custom weights override defaults", {
  obj <- .create_evidence_mock()
  custom_rw <- list("cds" = 0.5, "default" = 0.1)
  res <- av_score_evidence(obj, method = "weighted", region_weights = custom_rw,
                           q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$alphavar_index, 0.99 * 0.5, tolerance = 1e-8)
  expect_equal(row_t1$weight_region, 0.5, tolerance = 1e-8)

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_region, 0.1, tolerance = 1e-8)
})

# ===========================================================================
# Decay Mathematics
# ===========================================================================

test_that("decay formula at distance=0 gives index = max_abs_score * modifier", {
  obj <- .create_evidence_mock()
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- 0

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$alphavar_index, 0.90 * 0.5, tolerance = 1e-8)
})

test_that("decay at half_life distance gives 50% reduction", {
  obj <- .create_evidence_mock()
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- 50000

  res <- av_score_evidence(obj, method = "data_driven",
                           decay_half_life = 50000)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$alphavar_index, 0.90 * 0.5 * 0.5, tolerance = 1e-8)
})

test_that("custom decay_half_life is respected", {
  obj <- .create_evidence_mock()

  res_short <- av_score_evidence(obj, method = "data_driven",
                                 decay_half_life = 1000)
  tbl_short <- res_short$stats$summary[["variant_id"]]
  idx_short <- tbl_short$alphavar_index[tbl_short$variant_id == "var_TIER2"]

  res_long <- av_score_evidence(obj, method = "data_driven",
                                decay_half_life = 1e8)
  tbl_long <- res_long$stats$summary[["variant_id"]]
  idx_long <- tbl_long$alphavar_index[tbl_long$variant_id == "var_TIER2"]

  expect_true(idx_long > idx_short)
})

# ===========================================================================
# Gene Types Filter
# ===========================================================================

test_that("gene_types parameter filters non-qualifying gene_name types", {
  obj <- .create_evidence_mock_gene_types()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row <- tbl[tbl$variant_id == "var_MIXED", ]
  expect_true(row$target_gene %in% c("LncGene", "ProtGene"))
  expect_equal(row$evidence_tier, "Tier 1 (Direct)")
})

test_that("restricting gene_types to protein_coding excludes lncRNA", {
  obj <- .create_evidence_mock_gene_types()
  res <- av_score_evidence(obj, method = "data_driven",
                           gene_types = "protein_coding", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row <- tbl[tbl$variant_id == "var_MIXED", ]
  expect_equal(row$target_gene, "ProtGene")
})

# ===========================================================================
# Merge & Sorting
# ===========================================================================

test_that("new columns are merged into existing summary", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  expect_true(all(c("max_abs_score", "n_tracks", "lead_category") %in% names(tbl)))
  expect_true(all(c("target_gene", "all_target_genes",
                     "supporting_tfs", "supporting_marks",
                     "n_target_genes", "evidence_tier",
                     "distance_to_tss", "decay_factor",
                     "alphavar_index", "confidence_modifier") %in% names(tbl)))
})

test_that("merge does not duplicate rows", {
  obj <- .create_evidence_mock()
  n_before <- nrow(obj$stats$summary[["variant_id"]])
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  n_after <- nrow(res$stats$summary[["variant_id"]])

  expect_equal(n_before, n_after)
})

test_that("result is sorted descending by alphavar_index", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  expect_true(tbl$alphavar_index[1] >= tbl$alphavar_index[2])
})

test_that("av_score_evidence returns an AlphaVarSet", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  expect_s3_class(res, "AlphaVarSet")
})

# ===========================================================================
# Idempotency
# ===========================================================================

test_that("repeat calls do not duplicate evidence columns (.x/.y)", {
  obj <- .create_evidence_mock()
  res1 <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  res2 <- av_score_evidence(res1, method = "data_driven")

  cols <- names(res2$stats$summary[["variant_id"]])
  expect_false(any(grepl("\\.x$|\\.y$", cols)))
  expect_equal(sum(cols == "alphavar_index"), 1L)
  expect_equal(sum(cols == "target_gene"), 1L)
})

test_that("switching methods drops previous method's exclusive columns", {
  obj <- .create_evidence_mock()
  res_dd <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  res_w  <- av_score_evidence(res_dd, method = "weighted")

  cols <- names(res_w$stats$summary[["variant_id"]])
  expect_false("confidence_modifier" %in% cols)
  expect_true("weight_region" %in% cols)
})

# ===========================================================================
# Active Score Integration
# ===========================================================================

test_that("av_score_evidence uses quantile_score gatekeeper even when raw_score is active", {
  obj <- .create_evidence_mock()
  obj$data$raw_score <- c(
    -5.0, -4.8, -4.5,
    -2.0, -1.5, -1.0,
    -6.0, -5.5,
    3.0, 2.8, 2.5, 2.0
  )
  obj$meta$active_score <- "raw_score"

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  # Gatekeeper is quantile_score: only 0.98, 0.96 pass → GeneA only
  expect_equal(row_t1$target_gene, "GeneA")
  expect_equal(row_t1$evidence_tier, "Tier 1 (Direct)")
})

# ===========================================================================
# Multi-Category Evidence (TF / Histone)
# ===========================================================================

test_that("supporting_tfs is populated from qualifying CHIP_TF tracks", {
  obj <- .create_evidence_mock()
  obj$data$transcription_factor <- NA_character_
  # Mark the two ATAC tracks of var_TIER1 as CHIP_TF with TFs.
  is_atac_t1 <- obj$data$variant_id == "var_TIER1" &
    obj$data$output_type == "ATAC"
  obj$data$output_type <- as.character(obj$data$output_type)
  obj$data$output_type[is_atac_t1] <- "CHIP_TF"
  obj$data$output_type <- factor(obj$data$output_type)
  obj$data$transcription_factor[is_atac_t1] <- c("GATA1", "TAL1")

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  row <- res$stats$summary[["variant_id"]]
  row <- row[row$variant_id == "var_TIER1", ]

  expect_equal(row$supporting_tfs, "GATA1|TAL1")
})

test_that("supporting_marks is populated from qualifying CHIP_HISTONE tracks", {
  obj <- .create_evidence_mock()
  obj$data$histone_mark <- NA_character_
  # Bump var_TIER2 CHIP_HISTONE tracks past the gatekeeper and tag marks.
  is_hist_t2 <- obj$data$variant_id == "var_TIER2" &
    obj$data$output_type == "CHIP_HISTONE"
  obj$data$quantile_score[is_hist_t2] <- 0.97
  obj$data$histone_mark[is_hist_t2] <- c("H3K27ac", "H3K4me1")

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  row <- res$stats$summary[["variant_id"]]
  row <- row[row$variant_id == "var_TIER2", ]

  expect_equal(row$supporting_marks, "H3K27ac|H3K4me1")
})

# ===========================================================================
# Aggregation method
# ===========================================================================

test_that("agg_method = 'max' changes Tier 1 ranking under track outliers", {
  obj <- .create_evidence_mock()
  # GeneA: high mean (0.99); GeneB: lower mean but one extreme outlier.
  genea_idx <- which(!is.na(obj$data$gene_name) & obj$data$gene_name == "GeneA")
  geneb_idx <- which(!is.na(obj$data$gene_name) & obj$data$gene_name == "GeneB")
  obj$data$quantile_score[genea_idx] <- c(0.99, 0.99, 0.99)
  obj$data$quantile_score[geneb_idx] <- c(0.999, 0.97, 0.97)

  res_mean <- av_score_evidence(obj, method = "data_driven", agg_method = "mean",
                                q_threshold = 0.95)
  tbl_mean <- res_mean$stats$summary[["variant_id"]]
  res_max  <- av_score_evidence(obj, method = "data_driven", agg_method = "max",
                                q_threshold = 0.95)
  tbl_max  <- res_max$stats$summary[["variant_id"]]

  expect_equal(tbl_mean$target_gene[tbl_mean$variant_id == "var_TIER1"], "GeneA")
  expect_equal(tbl_max$target_gene[tbl_max$variant_id == "var_TIER1"], "GeneB")
})

# ===========================================================================
# Default-weight defaults from .default_evidence_weights
# ===========================================================================

test_that("SPLICE_JUNCTIONS gets its configured weight, not the fallback", {
  obj <- .create_evidence_mock()
  obj$stats$summary[["variant_id"]]$lead_category[2] <- "SPLICE_JUNCTIONS"

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$weight_modality, 0.8, tolerance = 1e-8)
})

test_that("CONTACT_MAPS gets its configured weight, not the fallback", {
  obj <- .create_evidence_mock()
  obj$stats$summary[["variant_id"]]$lead_category[2] <- "CONTACT_MAPS"

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$weight_modality, 0.7, tolerance = 1e-8)
})

# ===========================================================================
# Edge Cases
# ===========================================================================

test_that("variant with gene_column but all below threshold falls to Tier 2", {
  obj <- .create_evidence_mock()
  has_gene <- !is.na(obj$data$gene_name) & obj$data$variant_id == "var_TIER1"
  obj$data$quantile_score[has_gene] <- 0.50

  # Also clear the ATAC tracks below threshold so no Tier 1 path survives.
  is_atac_t1 <- obj$data$variant_id == "var_TIER1" &
    obj$data$output_type == "ATAC"
  obj$data$quantile_score[is_atac_t1] <- 0.50

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]
  row <- tbl[tbl$variant_id == "var_TIER1", ]

  expect_equal(row$evidence_tier, "Tier 2 (Distal)")
  expect_equal(row$target_gene, "NearGene1")
  expect_equal(row$n_target_genes, 0L)
})

test_that("variant with NA dist_to_tss gets NA alphavar_index for Tier 2", {
  obj <- .create_evidence_mock()
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- NA_real_

  res <- av_score_evidence(obj, method = "data_driven", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_true(is.na(row_t2$alphavar_index))
})

test_that("weighted mode with missing region_type column falls back to default", {
  obj <- .create_evidence_mock()
  obj$data$region_type <- NULL

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$weight_region, 0.5, tolerance = 1e-8)
})

test_that("weighted mode with missing biosample_type column falls back to default", {
  obj <- .create_evidence_mock()
  obj$data$biosample_type <- NULL

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_biosample, 0.5, tolerance = 1e-8)
})

test_that("method defaults to data_driven when not specified", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  expect_true("confidence_modifier" %in% names(tbl))
  expect_false("weight_region" %in% names(tbl))
})

test_that("weighted mode extracts biosample_type from factor column correctly", {
  obj <- .create_evidence_mock()
  expect_true(is.factor(obj$data$biosample_type))

  res <- av_score_evidence(obj, method = "weighted", q_threshold = 0.95)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_biosample, 0.6, tolerance = 1e-8)
})

# ===========================================================================
# av_get_weight_categories
# ===========================================================================

test_that("av_get_weight_categories returns region/modality/biosample slots", {
  obj <- .create_evidence_mock()
  cats <- av_get_weight_categories(obj)

  expect_named(cats, c("region", "modality", "biosample"))
  expect_true("cds" %in% names(cats$region))
  expect_true("ATAC" %in% names(cats$modality))
  expect_true("tissue" %in% names(cats$biosample))
})
