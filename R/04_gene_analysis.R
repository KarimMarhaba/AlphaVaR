#' Get Variants for a Specific Gene
#'
#' Extracts all variants associated with a specific gene name.
#' Uses the active score column (quantile or raw) for sorting.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param gene_name Name of the gene to inspect (case sensitive).
#'
#' @return A tibble containing only variants for that gene.
#' @importFrom dplyr filter arrange desc
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' npas3_variants <- av_get_variants_in_gene(obj, "NPAS3")
#' npas3_variants
av_get_variants_in_gene <- function(obj, gene_name) {
  validate_AlphaVarSet(obj)
  dat <- obj$data

  if (!"gene_name" %in% names(dat)) stop("No 'gene_name' column found.")

  score_col <- get_sc(obj)
  target <- gene_name

  res <- dat |>
    dplyr::filter(.data$gene_name == .env$target) |>
    dplyr::mutate(.score_val = .data[[score_col]]) |>
    dplyr::arrange(dplyr::desc(abs(.score_val))) |>
    dplyr::select(-".score_val")

  if (nrow(res) == 0) {
    warning(paste("No variants found for gene:", gene_name))
  }

  res
}


#' Gene Impact Summary (Integrated Ranking)
#'
#' Creates a publication-ready gene ranking by combining per-gene aggregate
#' metrics with Fisher Exact enrichment evidence. Read-only: does not modify
#' the input object.
#'
#' Aggregation is delegated to \code{\link{av_summarize}} with
#' \code{group_by = "gene_name"} and \code{balance_by = "output_type"} (when
#' present) to correct for modality-track imbalance. Enrichment is computed via
#' \code{\link{av_calc_enrichment}} with \code{return_only = TRUE} so the
#' caller's \code{$stats} stays untouched.
#'
#' @param obj An \code{AlphaVarSet} object with a \code{gene_name} column.
#' @param threshold Numeric. Absolute-score threshold for Fisher's test
#'   (default 0.5).
#' @param fdr_cutoff Numeric. BH-adjusted p-value cutoff for the
#'   \code{is_significant} flag (default 0.05).
#'
#' @return A tibble with one row per gene, sorted by \code{max_score}
#'   descending. Columns:
#'   \describe{
#'     \item{gene_name}{Character.}
#'     \item{max_score}{Maximum absolute active score across the gene's tracks.}
#'     \item{mean_score}{Balanced mean of the active score (averaged within
#'       \code{output_type} first, then across modalities).}
#'     \item{median_score}{Balanced median of the active score.}
#'     \item{n_variants}{Number of distinct \code{variant_id} values mapped
#'       to the gene.}
#'     \item{n_tracks}{Total number of rows (tracks × variants) for the gene.}
#'     \item{n_sig_tracks}{Count of tracks with
#'       \code{abs(quantile_score) >= 0.95}.}
#'     \item{p_raw}{Raw Fisher p-value.}
#'     \item{p_adj}{BH-adjusted Fisher p-value.}
#'     \item{is_significant}{Logical, \code{p_adj < fdr_cutoff}.}
#'   }
#'
#' @importFrom dplyr left_join select rename mutate arrange desc
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' summary <- av_gene_impact_summary(obj)
#' head(summary, 10)
av_gene_impact_summary <- function(obj, threshold = 0.5, fdr_cutoff = 0.05) {
  validate_AlphaVarSet(obj)

  if (!"gene_name" %in% names(obj$data)) {
    stop("No 'gene_name' column found in data. Required for gene impact summary.")
  }

  has_balance <- "output_type" %in% names(obj$data)
  obj_sum <- av_summarize(
    obj,
    group_by   = "gene_name",
    balance_by = if (has_balance) "output_type" else NULL
  )
  gene_tbl <- obj_sum$stats$summary[["gene_name"]] |>
    dplyr::rename(max_score = max_abs_score)

  enrichment <- av_calc_enrichment(
    obj, group_by = "gene_name", threshold = threshold, return_only = TRUE
  )

  if (!is.null(enrichment) && nrow(enrichment) > 0) {
    enr_slim <- enrichment |>
      dplyr::select(gene_name = group, p_raw, p_adj)
    gene_tbl <- gene_tbl |> dplyr::left_join(enr_slim, by = "gene_name")
  } else {
    gene_tbl$p_raw <- NA_real_
    gene_tbl$p_adj <- NA_real_
  }

  gene_tbl |>
    dplyr::mutate(is_significant = !is.na(p_adj) & p_adj < fdr_cutoff) |>
    dplyr::arrange(dplyr::desc(max_score)) |>
    dplyr::select(gene_name, max_score, mean_score, median_score,
                  n_variants, n_tracks, n_sig_tracks,
                  p_raw, p_adj, is_significant)
}
