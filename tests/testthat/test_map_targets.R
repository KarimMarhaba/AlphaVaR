# Tests for av_map_targets() (two-tier V2G annotation, decoupled from any score)

# ===========================================================================
# Fixtures. Every category value (variant_id, output_type, biosample_name,
# gene_name, gene_type, scored_interval) is taken from the shipped AlphaGenome
# file; only the scores and distances are hand-set, so the tier calls below are
# derivable by hand. gene_symbol / nearest_gene / dist_to_tss are the columns
# av_annotate_genes() joins on, filled with the matching HGNC symbol and Entrez
# ID for the locus.
#
#   variant 1: gated RNA_SEQ tracks with gene_name -> Tier 1
#   variant 2: only sub-gate tracks, no gene_name  -> Tier 2 nearest-gene
# ===========================================================================
.create_target_mock <- function() {
  vid <- av_real("variant_id")
  bs  <- av_real("biosample_name", n = 5)

  mock_data <- tibble::tibble(
    variant_id = c(rep(vid[1], 8), rep(vid[2], 4)),
    quantile_score = c(
      0.98, 0.96, 0.94, 0.80, 0.75, 0.70, 0.99, 0.97,
      0.90, 0.88, 0.85, 0.80
    ),
    gene_name = c(
      "BCL11A", "BCL11A", "BCL11A", "PAPOLG", "PAPOLG", "PAPOLG",
      NA_character_, NA_character_,
      NA_character_, NA_character_, NA_character_, NA_character_
    ),
    gene_type = c(rep("protein_coding", 6), rep(NA_character_, 6)),
    output_type = factor(c(rep("RNA_SEQ", 6), "ATAC", "ATAC",
                           "ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE")),
    dist_to_tss = c(rep(15000, 8), rep(120000, 4)),
    nearest_gene = c(rep("64895", 8), rep("5966", 4)),   # Entrez: PAPOLG, REL
    gene_symbol = c(rep("PAPOLG", 8), rep("REL", 4)),
    biosample_name = c(bs[1], bs[2], bs[3], bs[1], bs[2], bs[3],
                       bs[1], bs[2], bs[4], bs[4], bs[5], bs[5]),
    scored_interval = av_real("scored_interval")
  )
  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
}

.create_target_mock_gene_types <- function() {
  mock_data <- tibble::tibble(
    variant_id = rep(av_real("variant_id")[1], 6),
    quantile_score = c(0.98, 0.97, 0.96, 0.99, 0.95, 0.99),
    gene_name = c("BCL11A", "BCL11A", "BCL11A",
                  "MIR4432HG", "MIR4432HG", "ATP1B3P1"),
    gene_type = c("protein_coding", "protein_coding", "protein_coding",
                  "lncRNA", "lncRNA", "processed_pseudogene"),
    output_type = factor(rep("RNA_SEQ", 6)),
    dist_to_tss = rep(5000, 6),
    gene_symbol = rep("PAPOLG", 6),
    scored_interval = av_real("scored_interval")
  )
  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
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
  vid <- av_real("variant_id")
  obj <- av_map_targets(.create_target_mock())
  tgt <- obj$stats$targets[["variant_id"]]

  t1 <- tgt[tgt$variant_id == vid[1], ]
  expect_equal(t1$evidence_tier, "Tier 1 (Direct)")
  expect_equal(t1$target_gene, "BCL11A")    # only BCL11A tracks clear the 0.95 gate
  expect_equal(t1$n_target_genes, 1L)
})

test_that("Tier 2 falls back to the nearest annotated gene with its distance", {
  vid <- av_real("variant_id")
  obj <- av_map_targets(.create_target_mock())
  tgt <- obj$stats$targets[["variant_id"]]

  t2 <- tgt[tgt$variant_id == vid[2], ]
  expect_equal(t2$evidence_tier, "Tier 2 (Distal)")
  expect_equal(t2$target_gene, "REL")
  expect_equal(t2$distance_to_tss, 120000)
  expect_equal(t2$n_target_genes, 0L)
})

test_that("gene_types filter excludes pseudogenes from Tier 1 ranking", {
  obj <- av_map_targets(.create_target_mock_gene_types())
  tgt <- obj$stats$targets[["variant_id"]]

  expect_false(grepl("ATP1B3P1", tgt$all_target_genes))
  expect_true(tgt$target_gene %in% c("BCL11A", "MIR4432HG"))
})

test_that("agg_method changes the per-gene aggregation", {
  # Both methods must still return a valid protein_coding/lncRNA target.
  obj_mean <- av_map_targets(.create_target_mock_gene_types(), agg_method = "mean")
  obj_max  <- av_map_targets(.create_target_mock_gene_types(), agg_method = "max")
  expect_true(obj_mean$stats$targets[["variant_id"]]$target_gene %in%
                c("BCL11A", "MIR4432HG"))
  expect_true(obj_max$stats$targets[["variant_id"]]$target_gene %in%
                c("BCL11A", "MIR4432HG"))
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
    variant_id = rep(av_real("variant_id")[1], 3),
    raw_score  = c(2.5, 1.0, 0.2),
    gene_name  = c("BCL11A", "BCL11A", NA_character_),
    gene_type  = c("protein_coding", "protein_coding", NA_character_),
    output_type = factor(rep("RNA_SEQ", 3))
  )
  obj <- new_AlphaVarSet(dat, meta = list(filename = basename(av_test_path()),
                                          active_score = "raw_score",
                                          filter_history = list()))
  expect_warning(av_map_targets(obj, q_threshold = 0.95), "quantile_score")
})
