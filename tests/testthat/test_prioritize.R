# Tests for av_prioritize() and the .pareto_front() helper

# ===========================================================================
# Fixture: 4 variants with a deliberate spread across the criteria
#   v1 strong & broad    (high max, high n_sig, low Tau)
#   v2 strong & specific (high max, low  n_sig, high Tau)
#   v3 weak & broad      (low everything)          -> dominated
#   v4 single biosample  (Tau undefined -> NA)     -> tests NA handling
#
# Category values come from the shipped AlphaGenome file (av_real), the scores
# are hand-set so the ranking above is derivable by eye.
# ===========================================================================

# The shipped example carries two variants at one locus. A four-way ranking
# needs four, so two more are minted at the same locus in the same
# chr:pos:REF>ALT format the importer produces.
.prioritize_variants <- function() {
  c(av_real("variant_id"), "chr2:60491121:C>T", "chr2:60492003:G>A")
}

.create_prioritize_mock <- function() {
  vid <- .prioritize_variants()
  bs  <- av_real("biosample_name", n = 4)

  mock_data <- tibble::tibble(
    variant_id = c(
      rep(vid[1], 4),
      rep(vid[2], 4),
      rep(vid[3], 4),
      rep(vid[4], 3)
    ),
    quantile_score = c(
      0.99, 0.98, 0.97, 0.96,   # v1: 4 hits, broad
      0.995, 0.50, 0.40, 0.30,  # v2: 1 hit, concentrated in one biosample
      0.50, 0.40, 0.45, 0.30,   # v3: 0 hits, broad low
      0.90, 0.80, 0.85          # v4: 0 hits, one biosample only
    ),
    raw_score = c(
      1.5, 1.2, 1.1, 1.0,
      2.0, 0.5, 0.4, 0.3,
      0.5, 0.4, 0.45, 0.3,
      0.9, 0.8, 0.85
    ),
    # Two CHIP_TF tracks against one ATAC and one CAGE keeps the track
    # imbalance the balance_by = "output_type" default has to correct.
    output_type = factor(c(
      "ATAC", "CHIP_TF", "CHIP_TF", "CAGE",
      "ATAC", "CHIP_TF", "CHIP_TF", "CAGE",
      "ATAC", "CHIP_TF", "CHIP_TF", "CAGE",
      "ATAC", "CHIP_TF", "CAGE"
    )),
    biosample_name = factor(c(
      bs[1], bs[2], bs[3], bs[4],
      bs[1], bs[1], bs[1], bs[2],
      bs[1], bs[2], bs[3], bs[4],
      bs[1], bs[1], bs[1]
    ))
  )

  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = basename(av_test_path()),
                active_score = "quantile_score",
                filter_history = list())
  )
}

# ===========================================================================
# .pareto_front(): dominance logic
# ===========================================================================

test_that(".pareto_front flags the trade-off front and drops dominated points", {
  # Four points on a 2-objective trade-off front plus one strictly dominated.
  df <- data.frame(a = c(1, 2, 3, 4, 1), b = c(4, 3, 2, 1, 1))
  expect_equal(.pareto_front(df), c(TRUE, TRUE, TRUE, TRUE, FALSE))
})

test_that(".pareto_front imputes NA to the column worst case", {
  # Row 1 has NA in column b; imputed to the observed min (1), so (5,3) dominates it.
  df <- data.frame(a = c(5, 5, 1), b = c(NA, 3, 1))
  expect_equal(.pareto_front(df), c(FALSE, TRUE, FALSE))
})

test_that(".pareto_front marks a single row as non-dominated", {
  expect_equal(.pareto_front(data.frame(a = 2, b = 5)), TRUE)
})

# ===========================================================================
# av_prioritize(): structure and contract
# ===========================================================================

test_that("av_prioritize writes a ranked table with the expected columns", {
  obj <- suppressWarnings(av_prioritize(.create_prioritize_mock()))

  expect_s3_class(obj, "AlphaVarSet")
  tbl <- obj$stats$prioritization[["variant_id"]]
  expect_false(is.null(tbl))
  expect_true(all(c("variant_id", "max_abs_score", "spec_tau", "n_sig_tracks",
                    "pct_rank_strength", "pct_rank_specificity",
                    "pct_rank_breadth", "priority_rank", "is_pareto")
                  %in% names(tbl)))
  expect_equal(nrow(tbl), 4L)
})

test_that("priority_rank is bounded in [0, 1] and sorted descending", {
  tbl <- suppressWarnings(av_prioritize(.create_prioritize_mock(), write = FALSE))

  pr <- tbl$priority_rank[!is.na(tbl$priority_rank)]
  expect_true(all(pr >= 0 & pr <= 1))
  expect_false(is.unsorted(rev(pr)))          # non-increasing top to bottom
})

test_that("is_pareto is logical and drops the strictly weak variant", {
  vid <- .prioritize_variants()
  tbl <- suppressWarnings(av_prioritize(.create_prioritize_mock(), write = FALSE))

  expect_type(tbl$is_pareto, "logical")
  expect_false(anyNA(tbl$is_pareto))
  expect_true(sum(tbl$is_pareto) < nrow(tbl))     # at least one dominated
  v3 <- tbl$is_pareto[tbl$variant_id == vid[3]]   # weak on every criterion
  expect_false(v3)
})

test_that("a variant with undefined Tau is still ranked on its other criteria", {
  vid <- .prioritize_variants()
  tbl <- suppressWarnings(av_prioritize(.create_prioritize_mock(), write = FALSE))

  v4 <- tbl[tbl$variant_id == vid[4], ]
  expect_true(is.na(v4$spec_tau))                # single biosample -> Tau undefined
  expect_true(is.na(v4$pct_rank_specificity))
  expect_false(is.na(v4$priority_rank))          # averaged over strength + breadth
})

test_that("write = FALSE returns a tibble and leaves obj$stats untouched", {
  obj <- .create_prioritize_mock()
  out <- suppressWarnings(av_prioritize(obj, write = FALSE))

  expect_s3_class(out, "tbl_df")
  expect_null(obj$stats$prioritization)
})

test_that("a single criterion makes priority_rank equal that criterion's percentile", {
  tbl <- suppressWarnings(
    av_prioritize(.create_prioritize_mock(), criteria = "strength", write = FALSE)
  )
  expect_false("spec_tau" %in% names(tbl))
  expect_equal(tbl$priority_rank, tbl$pct_rank_strength)
})

# ===========================================================================
# av_prioritize(): stats-invalidation contract
# ===========================================================================

test_that("subsetting clears the prioritization slot", {
  obj <- suppressWarnings(av_prioritize(.create_prioritize_mock()))
  expect_false(is.null(obj$stats$prioritization))

  obj2 <- av_subset(obj, quantile_score >= 0.9)
  expect_null(obj2$stats$prioritization)
})

# ===========================================================================
# av_map_targets(): decoupled two-tier V2G annotation
# ===========================================================================

test_that("av_map_targets writes a targets slot without any scalar columns", {
  obj <- av_map_targets(av_test_obj())

  tgt <- obj$stats$targets[["variant_id"]]
  expect_false(is.null(tgt))
  expect_true(all(c("variant_id", "target_gene", "all_target_genes",
                    "supporting_tfs", "supporting_marks", "n_target_genes",
                    "evidence_tier", "distance_to_tss") %in% names(tgt)))
  # The retired composite columns must never reappear here.
  expect_false(any(c("alphavar_index", "confidence_modifier", "decay_factor")
                   %in% names(tgt)))
})

test_that("av_map_targets assigns a Tier 1 gene from direct evidence", {
  obj <- av_map_targets(av_test_obj())
  tgt <- obj$stats$targets[["variant_id"]]

  direct <- tgt[tgt$evidence_tier == "Tier 1 (Direct)", ]
  expect_true(nrow(direct) >= 1)
  expect_true("BCL11A" %in% direct$target_gene)
})

test_that("av_prioritize surfaces target_gene only when av_map_targets has run", {
  obj <- av_test_obj()

  without <- suppressWarnings(av_prioritize(obj, write = FALSE))
  expect_false("target_gene" %in% names(without))

  obj <- av_map_targets(obj)
  withtg <- suppressWarnings(av_prioritize(obj, write = FALSE))
  expect_true(all(c("target_gene", "evidence_tier") %in% names(withtg)))
})

# ===========================================================================
# av_plot_priority(): ranked bar chart with Pareto highlight
# ===========================================================================

.make_priority_plot_obj <- function(n = 8L, with_pareto = TRUE) {
  dat <- dplyr::tibble(
    variant_id     = paste0("chr2:", 60490900 + seq_len(n), ":T>C"),
    quantile_score = seq(0.1, 0.9, length.out = n),
    output_type    = rep(c("ATAC", "CHIP_HISTONE"), length.out = n)
  )
  obj <- AlphaVarSet(dat)
  pr <- dplyr::tibble(
    variant_id    = dat$variant_id,
    max_abs_score = seq(0.9, 0.1, length.out = n),
    priority_rank = seq(1, 0, length.out = n)
  )
  if (with_pareto) {
    pr$is_pareto <- rep(c(TRUE, FALSE), length.out = n)
  }
  obj$stats$prioritization[["variant_id"]] <- pr
  obj
}

test_that("av_plot_priority returns a ggplot with a bar layer", {
  p <- av_plot_priority(.make_priority_plot_obj())
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
})

test_that("av_plot_priority respects top_n", {
  p <- av_plot_priority(.make_priority_plot_obj(n = 8L), top_n = 5L)
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$data[[1]]), 5L)
})

test_that("av_plot_priority highlights the Pareto front when present", {
  p <- av_plot_priority(.make_priority_plot_obj(with_pareto = TRUE))
  expect_true("fill" %in% names(p$mapping))
})

test_that("av_plot_priority drops the fill when show_pareto = FALSE", {
  p <- av_plot_priority(.make_priority_plot_obj(with_pareto = TRUE),
                        show_pareto = FALSE)
  expect_false("fill" %in% names(p$mapping))
})

test_that("av_plot_priority supports vertical orientation", {
  p <- av_plot_priority(.make_priority_plot_obj(), orientation = "vertical")
  expect_true(inherits(p$coordinates, "CoordFlip"))
})

test_that("av_plot_priority errors when the prioritization is absent", {
  obj <- AlphaVarSet(dplyr::tibble(
    variant_id     = paste0("chr2:", 60490900 + 1:6, ":T>C"),
    quantile_score = seq(0.1, 0.6, length.out = 6)
  ))
  expect_error(av_plot_priority(obj), "Prioritization not found")
})
