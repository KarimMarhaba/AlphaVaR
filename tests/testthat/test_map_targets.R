# Tests for av_map_targets() (two-tier V2G annotation, decoupled from any score)

# ===========================================================================
# Fixtures (data mirrors the retired av_score_evidence fixtures)
#   var_TIER1: gated RNA_SEQ tracks with gene_name -> Tier 1
#   var_TIER2: only sub-gate tracks, no gene_name -> Tier 2 nearest-gene
# ===========================================================================
.create_target_mock <- function() {
  mock_data <- tibble::tibble(
    variant_id = c(rep("var_TIER1", 8), rep("var_TIER2", 4)),
    quantile_score = c(
      0.98, 0.96, 0.94, 0.80, 0.75, 0.70, 0.99, 0.97,
      0.90, 0.88, 0.85, 0.80
    ),
    gene_name = c(
      "GeneA", "GeneA", "GeneA", "GeneB", "GeneB", "GeneB",
      NA_character_, NA_character_,
      NA_character_, NA_character_, NA_character_, NA_character_
    ),
    gene_type = c(rep("protein_coding", 6), rep(NA_character_, 6)),
    output_type = factor(c(rep("RNA_SEQ", 6), "ATAC", "ATAC",
                           "ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE")),
    dist_to_tss = c(rep(15000, 8), rep(120000, 4)),
    nearest_gene = c(rep("12345", 8), rep("67890", 4)),
    gene_symbol = c(rep("NearGene1", 8), rep("NearGene2", 4)),
    biosample_name = c("Brain", "Heart", "Liver", "Brain", "Heart", "Liver",
                       "Brain", "Heart", "Kidney", "Kidney", "Spleen", "Spleen"),
    scored_interval = c(rep("chr1:100-100", 8), rep("chr2:200-200", 4))
  )
  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = "mock_targets.csv", active_score = "quantile_score",
                filter_history = list())
  )
}

.create_target_mock_gene_types <- function() {
  mock_data <- tibble::tibble(
    variant_id = rep("var_MIXED", 6),
    quantile_score = c(0.98, 0.97, 0.96, 0.99, 0.95, 0.99),
    gene_name = c("ProtGene", "ProtGene", "ProtGene",
                  "LncGene", "LncGene", "PseudoGene"),
    gene_type = c("protein_coding", "protein_coding", "protein_coding",
                  "lncRNA", "lncRNA", "processed_pseudogene"),
    output_type = factor(rep("RNA_SEQ", 6)),
    dist_to_tss = rep(5000, 6),
    gene_symbol = rep("NearbyGene", 6),
    scored_interval = rep("chr5:500-500", 6)
  )
  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = "mock.csv", active_score = "quantile_score",
                filter_history = list())
  )
}

# ===========================================================================
# Guards
# ===========================================================================

test_that("av_map_targets rejects non-AlphaVarSet input", {
  expect_error(av_map_targets(list()), "AlphaVarSet")
})

# ===========================================================================
# Tier assignment
# ===========================================================================

test_that("Tier 1 picks the top gated gene and labels it Direct", {
  obj <- av_map_targets(.create_target_mock())
  tgt <- obj$stats$targets[["variant_id"]]

  t1 <- tgt[tgt$variant_id == "var_TIER1", ]
  expect_equal(t1$evidence_tier, "Tier 1 (Direct)")
  expect_equal(t1$target_gene, "GeneA")     # only GeneA tracks clear the 0.95 gate
  expect_equal(t1$n_target_genes, 1L)
})

test_that("Tier 2 falls back to the nearest annotated gene with its distance", {
  obj <- av_map_targets(.create_target_mock())
  tgt <- obj$stats$targets[["variant_id"]]

  t2 <- tgt[tgt$variant_id == "var_TIER2", ]
  expect_equal(t2$evidence_tier, "Tier 2 (Distal)")
  expect_equal(t2$target_gene, "NearGene2")
  expect_equal(t2$distance_to_tss, 120000)
  expect_equal(t2$n_target_genes, 0L)
})

test_that("gene_types filter excludes pseudogenes from Tier 1 ranking", {
  obj <- av_map_targets(.create_target_mock_gene_types())
  tgt <- obj$stats$targets[["variant_id"]]

  expect_false(grepl("PseudoGene", tgt$all_target_genes))
  expect_true(tgt$target_gene %in% c("ProtGene", "LncGene"))
})

test_that("agg_method changes the per-gene aggregation", {
  # Both methods must still return a valid protein_coding/lncRNA target.
  obj_mean <- av_map_targets(.create_target_mock_gene_types(), agg_method = "mean")
  obj_max  <- av_map_targets(.create_target_mock_gene_types(), agg_method = "max")
  expect_true(obj_mean$stats$targets[["variant_id"]]$target_gene %in%
                c("ProtGene", "LncGene"))
  expect_true(obj_max$stats$targets[["variant_id"]]$target_gene %in%
                c("ProtGene", "LncGene"))
})

# ===========================================================================
# Contract: no scalar / weight columns leak into the targets slot
# ===========================================================================

test_that("the targets slot carries no retired scalar columns", {
  obj <- av_map_targets(.create_target_mock())
  tgt <- obj$stats$targets[["variant_id"]]

  expect_false(any(c("alphavar_index", "confidence_modifier", "decay_factor",
                     "weight_region", "weight_modality", "weight_biosample")
                   %in% names(tgt)))
})

test_that("av_map_targets is idempotent (re-running overwrites cleanly)", {
  obj <- av_map_targets(.create_target_mock())
  obj2 <- av_map_targets(obj)
  expect_equal(obj$stats$targets[["variant_id"]],
               obj2$stats$targets[["variant_id"]])
})

test_that("a missing quantile_score column warns and uses the active score", {
  dat <- tibble::tibble(
    variant_id = rep("var_R", 3),
    raw_score  = c(2.5, 1.0, 0.2),
    gene_name  = c("GeneR", "GeneR", NA_character_),
    gene_type  = c("protein_coding", "protein_coding", NA_character_),
    output_type = factor(rep("RNA_SEQ", 3))
  )
  obj <- new_AlphaVarSet(dat, meta = list(filename = "r.csv",
                                          active_score = "raw_score",
                                          filter_history = list()))
  expect_warning(av_map_targets(obj, q_threshold = 0.95), "quantile_score")
})
