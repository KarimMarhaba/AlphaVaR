#' Aggregate Scores by Gene
#'
#' Summarizes variant scores at the gene level to identify the most affected genes.
#' Uses the active score column (quantile or raw) set via av_set_active_score().
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param method Aggregation method: "max" (highest single score), "mean" (average burden), 
#'        or "count_hits" (number of variants above threshold).
#' @param threshold Used only if method is "count_hits".
#'
#' @return A tibble with one row per gene, sorted by the aggregated score.
#' @importFrom dplyr group_by summarise arrange desc filter
#' @importFrom rlang arg_match
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' gene_burden <- av_aggregate_genes(obj, method = "max")
#' head(gene_burden, 10)
av_aggregate_genes <- function(obj, method = c("max", "mean", "sum", "count_hits"), threshold = 0.5) {
  validate_AlphaVarSet(obj)
  dat <- obj$data
  
  # Check if gene info exists
  if (!"gene" %in% names(dat)) {
    stop("No 'gene' column found in data. Did you map it correctly during import?")
  }
  
  method <- rlang::arg_match(method)
  
  # Get active score column
  score_col <- get_sc(obj)
  
  # Filter out NAs in gene names
  clean_dat <- dat %>%
    dplyr::filter(!is.na(gene)) %>%
    dplyr::mutate(.score_val = .data[[score_col]])
  
  # Aggregation Logic
  res <- clean_dat %>%
    dplyr::group_by(gene)
    
  if (method == "max") {
    res <- res %>% 
      dplyr::summarise(
        gene_score = max(abs(.score_val), na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  } else if (method == "mean") {
    res <- res %>% 
      dplyr::summarise(
        gene_score = mean(abs(.score_val), na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  } else if (method == "sum") {
    res <- res %>% 
      dplyr::summarise(
        gene_score = sum(abs(.score_val), na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  } else if (method == "count_hits") {
    res <- res %>% 
      dplyr::summarise(
        gene_score = sum(abs(.score_val) >= threshold, na.rm = TRUE),
        n_variants = dplyr::n(),
        .groups = "drop"
      )
  }
  
  # Final Formatting
  res <- res %>%
    dplyr::arrange(dplyr::desc(gene_score))
    
  return(res)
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
  
  if (!"gene" %in% names(dat)) stop("No 'gene' column found.")
  
  # Get active score column
  score_col <- get_sc(obj)
  
  res <- dat %>%
    dplyr::filter(gene == gene_name) %>%
    dplyr::mutate(.score_val = .data[[score_col]]) %>%
    dplyr::arrange(dplyr::desc(abs(.score_val))) %>%
    dplyr::select(-".score_val")
    
  if (nrow(res) == 0) {
    warning(paste("No variants found for gene:", gene_name))
  }
  
  return(res)
}