# Real AlphaGenome data for the test suite.
#
# Fixtures used to invent their own vocabulary, which drifted from what
# AlphaGenome actually emits: output_type "CHIP" (the real ones are CHIP_TF and
# CHIP_HISTONE), biosample_name "Brain"/"Liver" (real ones are ENCODE ontology
# terms), and a "tissue" column that does not exist in the schema at all. A test
# passing against a vocabulary the parser will never see proves nothing.
#
# Two levels are offered here:
#   av_test_obj()      the shipped example CSV, imported. For end-to-end behaviour.
#   av_test_fixture()  a small controlled table with hand-set scores, but drawing
#                      every category value from the real file. For arithmetic
#                      that must be verifiable by hand.

.av_test_cache <- new.env(parent = emptyenv())

#' Path to the shipped example data.
#'
#' Fails loudly rather than skipping: the file ships with the package, so its
#' absence is a packaging defect, not an environment quirk worth tolerating.
av_test_path <- function() {
  p <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
  if (!nzchar(p) || !file.exists(p)) {
    stop("Example data missing from inst/extdata/. The package is mis-built.", call. = FALSE)
  }
  p
}

#' The example CSV as an AlphaVarSet, imported once per test session.
av_test_obj <- function() {
  if (is.null(.av_test_cache$obj)) {
    .av_test_cache$obj <- av_import_csv(av_test_path(), verbose = FALSE)
  }
  .av_test_cache$obj
}

#' The raw example table, imported once per test session.
av_test_data <- function() {
  if (is.null(.av_test_cache$data)) {
    .av_test_cache$data <- av_test_obj()$data
  }
  .av_test_cache$data
}

#' Real category values, read from the shipped file rather than hardcoded.
#'
#' `n` caps how many values are returned for the wide variables. Values come back
#' sorted, so a fixture built from them is deterministic across runs.
av_real <- function(column, n = NULL) {
  d <- av_test_data()
  if (!column %in% names(d)) {
    stop("Column '", column, "' is not in the AlphaGenome schema. Available: ",
         paste(names(d), collapse = ", "), call. = FALSE)
  }
  vals <- sort(unique(as.character(d[[column]])))
  vals <- vals[!is.na(vals)]
  if (!is.null(n)) vals <- head(vals, n)
  vals
}

#' Controlled fixture with real vocabulary.
#'
#' Builds `n_per_group` rows for each supplied modality, for each variant, with
#' scores taken verbatim from `scores` so the caller can hand-compute the
#' expected result. Category columns are filled from the real file, so the table
#' is structurally indistinguishable from genuine AlphaGenome output.
#'
#' @param modalities character vector of real output_type values
#' @param n_per_group rows per (variant, modality) cell
#' @param scores numeric vector recycled across the rows; supply the exact values
#'   the assertion depends on
#' @param raw_scores optional numeric vector for raw_score; NULL omits the column
#' @param variants which real variant_ids to include
av_test_fixture <- function(modalities = c("ATAC", "CHIP_TF", "CAGE"),
                            n_per_group = 1L,
                            scores = NULL,
                            raw_scores = NULL,
                            variants = av_real("variant_id")) {
  unknown <- setdiff(modalities, av_real("output_type"))
  if (length(unknown)) {
    stop("Not real AlphaGenome modalities: ", paste(unknown, collapse = ", "),
         ". Use av_real('output_type') to see the valid set.", call. = FALSE)
  }

  grid <- expand.grid(
    rep_id      = seq_len(n_per_group),
    output_type = modalities,
    variant_id  = variants,
    stringsAsFactors = FALSE
  )
  n <- nrow(grid)

  samples <- av_real("biosample_name", n = max(n, 6L))
  types   <- av_real("biosample_type")

  tbl <- tibble::tibble(
    variant_id     = grid$variant_id,
    output_type    = factor(grid$output_type, levels = modalities),
    biosample_name = factor(rep_len(samples, n)),
    biosample_type = factor(rep_len(types, n), levels = types),
    quantile_score = if (is.null(scores)) seq(0.05, 0.95, length.out = n) else rep_len(scores, n)
  )
  if (!is.null(raw_scores)) tbl$raw_score <- rep_len(raw_scores, n)

  new_AlphaVarSet(
    data = tbl,
    meta = list(
      filename       = basename(av_test_path()),
      active_score   = "quantile_score",
      filter_history = list()
    )
  )
}
