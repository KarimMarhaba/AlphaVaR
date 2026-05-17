#' Aggregate Scores by Gene
#'
#' Summarizes variant scores at the gene level to identify the most affected genes.
#' Uses the active score column (quantile or raw) set via av_set_active_score().
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param method Aggregation method: "max" (highest single score), "mean" (average impact), 
#'        "sum" (total impact), or "count_hits" (number of variants above threshold).
#' @param threshold Used only if method is "count_hits".
#'
#' @return A tibble with one row per gene, sorted by the aggregated score.
#' @importFrom dplyr group_by summarise arrange desc filter
#' @importFrom rlang arg_match
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' gene_impact <- av_aggregate_genes(obj, method = "max")
#' head(gene_impact, 10)
av_aggregate_genes <- function(obj, method = c("max", "mean", "sum", "count_hits"), threshold = 0.5) {
  validate_AlphaVarSet(obj)
  dat <- obj$data

  if (!"gene_name" %in% names(dat)) {
    stop("No 'gene_name' column found in data.")
  }

  method <- rlang::arg_match(method)
  score_col <- get_sc(obj)

  n_before <- nrow(dat)
  clean_dat <- dat |>
    dplyr::filter(!is.na(gene_name)) |>
    dplyr::mutate(.score_val = .data[[score_col]])
  n_dropped <- n_before - nrow(clean_dat)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      "av_aggregate_genes: dropped %d of %d rows with NA gene_name.",
      n_dropped, n_before
    ))
  }

  res <- clean_dat |>
    dplyr::group_by(gene_name)

  if (method == "max") {
    res <- res |>
      dplyr::summarise(
        gene_score = max(abs(.score_val), na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  } else if (method == "mean") {
    res <- res |>
      dplyr::summarise(
        gene_score = mean(abs(.score_val), na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  } else if (method == "sum") {
    res <- res |>
      dplyr::summarise(
        gene_score = sum(abs(.score_val), na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  } else if (method == "count_hits") {
    res <- res |>
      dplyr::summarise(
        gene_score = sum(abs(.score_val) >= threshold, na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  }

  res |>
    dplyr::arrange(dplyr::desc(gene_score))
}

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


# Gene Impact Summary

#' Gene Impact Summary (Integrated Ranking)
#'
#' Creates a publication-ready gene ranking by combining aggregated scores
#' with statistical enrichment evidence. This is a read-only function that
#' does NOT modify the input object.
#'
#' Internally calls \code{av_aggregate_genes()} for the max quantile score
#' and \code{av_calc_enrichment(group_by = "gene_name")} for Fisher's Exact Test
#' p-values. Results are joined into a single tibble.
#'
#' @param obj An \code{AlphaVarSet} object with a \code{gene} column.
#' @param threshold Numeric. Score threshold for Fisher's test (default 0.5).
#' @param fdr_cutoff Numeric. FDR threshold for \code{is_significant} flag
#'   (default 0.05).
#'
#' @return A tibble with columns: \code{gene}, \code{max_quantile},
#'   \code{mean_raw} (NA if raw_score unavailable), \code{n_variants},
#'   \code{p_adj}, and \code{is_significant}.
#'
#' @importFrom dplyr left_join group_by summarise filter mutate arrange desc select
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

  agg <- av_aggregate_genes(obj, method = "max")
  agg <- agg |>
    dplyr::rename(max_quantile = gene_score)

  has_raw <- "raw_score" %in% names(obj$data)
  if (has_raw) {
    raw_means <- obj$data |>
      dplyr::filter(!is.na(gene_name)) |>
      dplyr::group_by(gene_name) |>
      dplyr::summarise(
        mean_raw = mean(raw_score, na.rm = TRUE),
        .groups = "drop"
      )
    agg <- agg |>
      dplyr::left_join(raw_means, by = "gene_name")
  } else {
    agg$mean_raw <- NA_real_
  }

  tmp_obj <- obj
  tmp_obj$stats <- list()
  tmp_obj <- av_calc_enrichment(tmp_obj, group_by = "gene_name",
                                threshold = threshold, run_wilcoxon = FALSE)

  enrichment <- tmp_obj$stats$comparisons[["enrichment"]]$fisher_tidy
  if (!is.null(enrichment) && nrow(enrichment) > 0) {
    enr_slim <- enrichment |>
      dplyr::select(gene_name = group, p_adj)

    agg <- agg |>
      dplyr::left_join(enr_slim, by = "gene_name")
  } else {
    agg$p_adj <- NA_real_
  }

  agg |>
    dplyr::mutate(
      is_significant = !is.na(p_adj) & p_adj < fdr_cutoff
    ) |>
    dplyr::arrange(dplyr::desc(max_quantile)) |>
    dplyr::select(gene_name, max_quantile, mean_raw, n_variants, p_adj, is_significant)
}
