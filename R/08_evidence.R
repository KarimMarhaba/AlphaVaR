#' Extract target-gene evidence for a single variant.
#'
#' Gates tracks on \code{gatekeeper_col} (typically \code{quantile_score}),
#' classifies surviving tracks across the gene / TF / histone evidence
#' categories, and falls back to a distance-based Tier 2 call when no
#' qualifying gene_name evidence remains.
#'
#' @return A 1-row tibble with the evidence columns produced by
#'   \code{av_map_targets()}.
#' @noRd
.extract_variant_evidence <- function(var_data, vid, score_col, gatekeeper_col,
                                      q_threshold, gene_types, has_gene_type,
                                      agg_method, decay_half_life) {

  gate_vals <- var_data[[gatekeeper_col]]
  gated <- var_data[
    !is.na(gate_vals) & abs(gate_vals) >= q_threshold,
  ]

  ev <- .classify_evidence_targets(gated, score_col, gene_types,
                                   has_gene_type, agg_method)

  if (!is.null(ev$target_gene)) {
    dist_val <- .extract_variant_dist(var_data)
    return(tibble::tibble(
      variant_id       = vid,
      target_gene      = ev$target_gene,
      all_target_genes = ev$all_target_genes,
      supporting_tfs   = ev$supporting_tfs,
      supporting_marks = ev$supporting_marks,
      n_target_genes   = ev$n_target_genes,
      evidence_tier    = "Tier 1 (Direct)",
      distance_to_tss  = dist_val,
      decay_factor     = 1.0
    ))
  }

  tier2 <- .try_tier2(var_data, decay_half_life)

  tibble::tibble(
    variant_id       = vid,
    target_gene      = tier2$target_gene,
    all_target_genes = NA_character_,
    supporting_tfs   = ev$supporting_tfs,
    supporting_marks = ev$supporting_marks,
    n_target_genes   = 0L,
    evidence_tier    = "Tier 2 (Distal)",
    distance_to_tss  = tier2$distance_to_tss,
    decay_factor     = tier2$decay_factor
  )
}


#' Classify gated tracks into gene / TF / histone evidence categories.
#'
#' \code{gene_name}, \code{transcription_factor}, and \code{histone_mark} are
#' populated by disjoint modality groups in AlphaGenome output, so each
#' category is collected independently. Returns NULL \code{target_gene} when
#' no gene_name evidence survives — the caller then triggers Tier 2.
#'
#' @noRd
.classify_evidence_targets <- function(gated, score_col, gene_types,
                                       has_gene_type, agg_method) {
  result <- list(
    target_gene      = NULL,
    all_target_genes = NA_character_,
    supporting_tfs   = NA_character_,
    supporting_marks = NA_character_,
    n_target_genes   = 0L
  )

  if (nrow(gated) == 0) return(result)

  if ("gene_name" %in% names(gated)) {
    g_mask <- !is.na(gated[["gene_name"]]) &
      nzchar(trimws(as.character(gated[["gene_name"]])))
    g <- gated[g_mask, ]
    if (has_gene_type) {
      g <- g[!is.na(g[["gene_type"]]) & g[["gene_type"]] %in% gene_types, ]
    }
    if (nrow(g) > 0) {
      agg_fn <- switch(agg_method,
                       mean = mean,
                       median = stats::median,
                       max = max)
      # Tracks for one gene typically span multiple biosamples / replicates
      # and are not independent. Median / max are exposed via agg_method as
      # less pseudo-replication-prone alternatives to mean.
      ranked <- g |>
        dplyr::group_by(.data[["gene_name"]]) |>
        dplyr::summarize(
          gene_evidence_score = agg_fn(abs(.data[[score_col]])),
          .groups = "drop"
        ) |>
        dplyr::arrange(dplyr::desc(.data[["gene_evidence_score"]]))

      result$target_gene      <- as.character(ranked[["gene_name"]][1])
      result$all_target_genes <- paste(sort(as.character(ranked[["gene_name"]])),
                                       collapse = "|")
      result$n_target_genes   <- nrow(ranked)
    }
  }

  result$supporting_tfs   <- .collapse_unique(gated, "transcription_factor")
  result$supporting_marks <- .collapse_unique(gated, "histone_mark")

  result
}


#' Pipe-separated sorted unique values of a column, or NA if empty.
#' @noRd
.collapse_unique <- function(df, col_name) {
  if (!col_name %in% names(df)) return(NA_character_)
  vals <- stats::na.omit(as.character(df[[col_name]]))
  vals <- vals[nzchar(trimws(vals))]
  if (length(vals) == 0) return(NA_character_)
  paste(sort(unique(vals)), collapse = "|")
}


#' Tier 2 fallback: use annotated nearest gene plus distance decay.
#'
#' Decay uses \code{abs(dist_to_tss)} because the penalty represents the
#' magnitude of regulatory uncertainty regardless of upstream/downstream
#' direction. The directional value is preserved in \code{distance_to_tss}.
#'
#' @noRd
.try_tier2 <- function(var_data, decay_half_life) {

  target_gene <- NA_character_
  if ("gene_symbol" %in% names(var_data)) {
    vals <- stats::na.omit(unique(as.character(var_data[["gene_symbol"]])))
    if (length(vals) > 0) target_gene <- vals[1]
  }
  if (is.na(target_gene) && "nearest_gene" %in% names(var_data)) {
    vals <- stats::na.omit(unique(as.character(var_data[["nearest_gene"]])))
    if (length(vals) > 0) target_gene <- vals[1]
  }

  dist_val <- .extract_variant_dist(var_data)

  decay_factor <- if (is.na(dist_val)) {
    NA_real_
  } else {
    exp(-log(2) * (abs(dist_val) / decay_half_life))
  }

  list(
    target_gene     = target_gene,
    distance_to_tss = dist_val,
    decay_factor    = decay_factor
  )
}


#' Extract a single dist_to_tss value for a variant.
#'
#' \code{dist_to_tss} is broadcast across all tracks of one variant (same
#' genomic coordinate = same nearest gene), so the first non-NA value is
#' authoritative.
#'
#' @noRd
.extract_variant_dist <- function(var_data) {
  if (!"dist_to_tss" %in% names(var_data)) return(NA_real_)
  dists <- var_data[["dist_to_tss"]]
  non_na <- dists[!is.na(dists)]
  if (length(non_na) == 0) return(NA_real_)
  non_na[1]
}


#' Map Each Variant to a Target Gene (Two-Tier V2G Annotation)
#'
#' Assigns a target gene per variant without folding the result into any
#' composite score. Tier 1 (Direct): among tracks whose \code{quantile_score}
#' passes \code{q_threshold}, the highest-ranked gene-annotated
#' \code{gene_name} becomes the target. Tier 2 (Distal): when no gated gene
#' evidence remains, the nearest annotated gene (from \code{av_annotate_genes})
#' is used. CHIP_TF / CHIP_HISTONE tracks contribute their transcription-factor
#' and histone-mark annotations as parallel supporting evidence.
#'
#' This is the descriptive V2G layer split out of the retired
#' \code{av_score_evidence}; \code{distance_to_tss} is reported as information,
#' not applied as a distance-decay multiplier.
#'
#' @param obj An object of class \code{AlphaVarSet}. Tier 2 additionally needs
#'   \code{dist_to_tss} (from \code{av_annotate_genes}); without it the distal
#'   target and distance are \code{NA}.
#' @param q_threshold Numeric. Minimum \code{abs(quantile_score)} for a track to
#'   qualify as Tier 1 evidence (default 0.95).
#' @param gene_types Character vector. Gene biotypes eligible for Tier 1 ranking
#'   (default \code{c("protein_coding", "lncRNA")}).
#' @param agg_method Character. Per-gene aggregation across tracks: \code{"mean"}
#'   (default), \code{"median"}, or \code{"max"}.
#'
#' @return The updated \code{AlphaVarSet} with a table at
#'   \code{obj$stats$targets[["variant_id"]]}: \code{variant_id},
#'   \code{target_gene}, \code{all_target_genes}, \code{supporting_tfs},
#'   \code{supporting_marks}, \code{n_target_genes}, \code{evidence_tier},
#'   \code{distance_to_tss}.
#'
#' @seealso \code{\link{av_prioritize}}, \code{\link{av_annotate_genes}}
#' @importFrom dplyr group_by group_map bind_rows
#' @importFrom rlang .data
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_map_targets(obj)
#' obj$stats$targets[["variant_id"]]
av_map_targets <- function(obj,
                           q_threshold = .AV_Q_DEFAULT,
                           gene_types = c("protein_coding", "lncRNA"),
                           agg_method = c("mean", "median", "max")) {
  validate_AlphaVarSet(obj)
  agg_method <- match.arg(agg_method)

  active_score <- get_sc(obj)
  if ("quantile_score" %in% names(obj$data)) {
    gatekeeper_col <- "quantile_score"
  } else {
    gatekeeper_col <- active_score
    rlang::warn(paste0(
      "Column 'quantile_score' not found; using active score '", active_score,
      "' as Tier 1 gatekeeper. At q_threshold = ", q_threshold,
      " on a raw score, virtually all tracks may qualify."
    ))
  }
  has_gene_type <- "gene_type" %in% names(obj$data)

  targets <- obj$data |>
    dplyr::group_by(.data[["variant_id"]]) |>
    dplyr::group_map(~ .extract_variant_evidence(
      var_data        = .x,
      vid             = as.character(.y$variant_id),
      score_col       = active_score,
      gatekeeper_col  = gatekeeper_col,
      q_threshold     = q_threshold,
      gene_types      = gene_types,
      has_gene_type   = has_gene_type,
      agg_method      = agg_method,
      decay_half_life = 50000              # inert: shared helper computes a decay we drop
    )) |>
    dplyr::bind_rows()
  targets[["decay_factor"]] <- NULL        # distance-decay is retired; distance stays informative

  if (is.null(obj$stats$targets)) obj$stats$targets <- list()
  obj$stats$targets[["variant_id"]] <- tibble::as_tibble(targets)
  obj
}


#' Prioritize Variants by Transparent Multi-Criteria Ranking
#'
#' Ranks variants without collapsing incommensurable signals into a single
#' synthetic score. Each variant is placed on several independently defensible
#' axes (strength, specificity, evidence breadth), then summarised two ways: a
#' Pareto non-dominated flag (weight-free) and a mean percentile rank
#' (transparent equal weighting). Priority is not an intrinsic property of the
#' data; it depends on the chosen criteria, which are made explicit here rather
#' than hidden inside a learned model or a multiplicative constant.
#'
#' Criteria are harvested from \code{\link{av_element_summary}} with
#' \code{element = "variant_id"}, so no statistic is recomputed by hand:
#' \code{strength = max_abs_score}, \code{breadth = n_sig_tracks},
#' \code{specificity = spec_tau} (Tau across \code{specificity_across}),
#' \code{direction = direction_consistency}. All are oriented so higher is better.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param criteria Character vector, any of \code{"strength"},
#'   \code{"specificity"}, \code{"breadth"}, \code{"direction"}. Selects the axes
#'   entering \code{priority_rank} and the Pareto front. Default excludes
#'   \code{"direction"}, which is NA when \code{raw_score} is absent and spans
#'   only 0.5-1.0.
#' @param specificity_across Character. Variable Tau is measured across when
#'   \code{"specificity"} is requested (default \code{"biosample_name"}).
#' @param balance_by Character or \code{NULL}. Passed to
#'   \code{av_element_summary} to collapse track imbalance before aggregation
#'   (default \code{"output_type"}).
#' @param write Logical. If \code{TRUE} (default) the ranked table is stored in
#'   \code{obj$stats$prioritization[["variant_id"]]} and the updated
#'   \code{AlphaVarSet} is returned. If \code{FALSE} the ranked tibble is
#'   returned directly (a detached view).
#'
#' @return With \code{write = TRUE}, the updated \code{AlphaVarSet}; the table at
#'   \code{obj$stats$prioritization[["variant_id"]]} carries \code{variant_id},
#'   the selected raw criteria, one \code{pct_rank_*} per criterion,
#'   \code{priority_rank} (mean percentile across criteria, 0-1, sorted
#'   descending), and \code{is_pareto} (logical, non-dominated on the selected
#'   criteria). With \code{write = FALSE}, that tibble is returned directly.
#'
#' @details
#' \code{priority_rank} averages per-criterion percentile ranks with
#' \code{na.rm = TRUE}, so a variant missing Tau is still ranked on the criteria
#' it has. The Pareto flag imputes a missing criterion to that criterion's
#' minimum (worst case) so an absent signal cannot make a variant appear
#' non-dominated.
#'
#' @seealso \code{\link{av_element_summary}}
#' @importFrom dplyr percent_rank
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_prioritize(obj)
#' obj$stats$prioritization[["variant_id"]]
av_prioritize <- function(obj,
                          criteria = c("strength", "specificity", "breadth"),
                          specificity_across = "biosample_name",
                          balance_by = "output_type",
                          write = TRUE) {
  validate_AlphaVarSet(obj)

  crit_map <- c(strength    = "max_abs_score",
                breadth     = "n_sig_tracks",
                specificity = "spec_tau",
                direction   = "direction_consistency")
  criteria <- match.arg(criteria, choices = names(crit_map), several.ok = TRUE)

  tests_arg <- if ("specificity" %in% criteria) "specificity" else character(0)
  tbl <- av_element_summary(obj, element = "variant_id",
                            specificity_across = specificity_across,
                            balance_by = balance_by, tests = tests_arg)

  crit_cols <- crit_map[criteria]
  pr_names  <- paste0("pct_rank_", names(crit_cols))
  for (k in seq_along(crit_cols)) {
    tbl[[pr_names[k]]] <- dplyr::percent_rank(tbl[[crit_cols[[k]]]])
  }

  pr_mat <- as.matrix(tbl[, pr_names, drop = FALSE])
  priority <- rowMeans(pr_mat, na.rm = TRUE)
  priority[is.nan(priority)] <- NA_real_       # all-criteria-NA row, e.g. a single variant
  tbl$priority_rank <- priority
  tbl$is_pareto     <- .pareto_front(tbl[, unname(crit_cols), drop = FALSE])

  if (nrow(tbl) < 2L) {
    rlang::warn("av_prioritize: <2 variants; percentile ranks are undefined.")
  }

  keep   <- c("variant_id", unname(crit_cols), pr_names, "priority_rank", "is_pareto")
  result <- tibble::as_tibble(tbl[, keep, drop = FALSE])
  result <- result[order(-result$priority_rank), , drop = FALSE]

  # Surface the target-gene annotation when av_map_targets() has produced it.
  tgt <- obj$stats$targets[["variant_id"]]
  if (!is.null(tgt) && "target_gene" %in% names(tgt)) {
    tcols  <- intersect(c("variant_id", "target_gene", "evidence_tier"), names(tgt))
    result <- dplyr::left_join(result, tgt[, tcols, drop = FALSE], by = "variant_id")
  }

  if (!write) return(result)

  if (is.null(obj$stats$prioritization)) obj$stats$prioritization <- list()
  obj$stats$prioritization[["variant_id"]] <- result
  obj
}


#' Pareto non-dominated flag over criteria columns (higher is better).
#'
#' A row is non-dominated when no other row is >= on every criterion and > on at
#' least one. Missing values are imputed to the column minimum so an absent
#' signal cannot spuriously survive on the front. O(n^2 k); variant sets are
#' small enough that the pairwise scan is not a bottleneck.
#'
#' @noRd
.pareto_front <- function(crit_df) {
  mat <- as.matrix(crit_df)
  for (j in seq_len(ncol(mat))) {
    col <- mat[, j]
    if (anyNA(col)) {
      obs <- col[!is.na(col)]
      col[is.na(col)] <- if (length(obs) > 0) min(obs) else 0
      mat[, j] <- col
    }
  }
  k <- ncol(mat)
  vapply(seq_len(nrow(mat)), function(i) {
    others <- mat[-i, , drop = FALSE]
    ge <- rowSums(sweep(others, 2, mat[i, ], FUN = `>=`)) == k
    gt <- rowSums(sweep(others, 2, mat[i, ], FUN = `>`)) >= 1
    !any(ge & gt)
  }, logical(1))
}
