#' Score Causal Evidence and Map Target Genes
#'
#' For each variant, identifies the most likely causal target gene using a
#' hybrid two-tier algorithm and calculates the final \code{alphavar_index}
#' combining AlphaGenome impact scores with evidence-based weighting.
#'
#' Two scoring methods are available:
#'
#' \strong{data_driven (default):} A 3-factor model suitable for publications.
#' Uses \code{confidence_modifier = n_sig_tracks / n_tracks} together with the
#' distance decay; no heuristic weights are applied.
#'
#' \strong{weighted:} A heuristic-weighted model designed for interactive
#' exploration (Shiny UI). Applies user-tunable weights for genomic region,
#' modality, and biosample type. Requires \code{av_calc_specificity()} to have
#' been run.
#'
#' \strong{Tier 1 (Direct Link):} Tracks whose \code{quantile_score} satisfies
#' \code{abs(.) >= q_threshold} qualify as direct evidence. The highest-ranked
#' \code{gene_name} (aggregated over the active impact score) becomes the
#' target gene. Multiple qualifying genes are reported pipe-separated in
#' \code{all_target_genes}. CHIP_TF and CHIP_HISTONE tracks contribute their
#' \code{transcription_factor} / \code{histone_mark} annotations as parallel
#' evidence categories (\code{supporting_tfs}, \code{supporting_marks}).
#'
#' \strong{Tier 2 (Proximity Fallback):} When no directly-annotated tracks
#' pass the gate, the nearest gene from \code{av_annotate_genes()} is used
#' with an exponential distance decay penalty.
#'
#' @param obj An object of class \code{AlphaVarSet}. Requires
#'   \code{obj$stats$summary[["variant_id"]]} (from \code{\link{av_summarize}}
#'   with \code{group_by = "variant_id"}) and \code{dist_to_tss}
#'   in \code{obj$data} (from \code{av_annotate_genes()}). When
#'   \code{method = "weighted"}, also requires \code{lead_category} in that
#'   summary and tissue specificity in
#'   \code{obj$stats$specificity[["biosample_name"]]} (from
#'   \code{av_calc_specificity(across = "biosample_name")}).
#' @param method Character. Either \code{"data_driven"} (default) or
#'   \code{"weighted"}.
#' @param q_threshold Numeric. Minimum \code{abs(quantile_score)} for a track
#'   to qualify as Tier 1 evidence. Default 0.95 reflects the top 5 percent rarity
#'   tail; raise for stricter calls.
#' @param decay_half_life Numeric. Distance in base pairs at which the Tier 2
#'   penalty reduces the index to 50\%. Default 50000 bp matches typical
#'   enhancer-promoter contact ranges in human regulatory genomics.
#' @param gene_types Character vector. Gene biotypes to consider for Tier 1
#'   ranking (default: \code{c("protein_coding", "lncRNA")}).
#' @param agg_method Character. Per-gene aggregation across tracks:
#'   \code{"mean"} (default), \code{"median"} (robust to track outliers),
#'   or \code{"max"} (most aggressive call).
#' @param region_weights,modality_weights,biosample_weights Named lists with
#'   a \code{"default"} key. Only used when \code{method = "weighted"}. When
#'   \code{NULL}, defaults from \code{.default_evidence_weights} are applied.
#'
#' @return The updated \code{AlphaVarSet} with these columns appended to
#'   \code{obj$stats$summary[["variant_id"]]}:
#'   \describe{
#'     \item{target_gene}{Character. Highest-ranked Tier 1 gene, or the
#'       nearest annotated gene for Tier 2.}
#'     \item{all_target_genes}{Character. Pipe-separated list of all
#'       qualifying Tier 1 genes (NA for Tier 2).}
#'     \item{supporting_tfs}{Character. Pipe-separated TFs from qualifying
#'       CHIP_TF tracks (NA when absent).}
#'     \item{supporting_marks}{Character. Pipe-separated histone marks from
#'       qualifying CHIP_HISTONE tracks (NA when absent).}
#'     \item{n_target_genes}{Integer. Number of qualifying Tier 1 genes.}
#'     \item{evidence_tier}{Character. \code{"Tier 1 (Direct)"} or
#'       \code{"Tier 2 (Distal)"}.}
#'     \item{distance_to_tss}{Numeric. Distance from variant to nearest TSS.}
#'     \item{decay_factor}{Numeric. \code{1.0} for Tier 1 (no penalty applied
#'       since the link is direct); exponential decay for Tier 2.}
#'     \item{alphavar_index}{Numeric. Final prioritization score.}
#'     \item{confidence_modifier}{Numeric. Only when \code{method = "data_driven"}.}
#'     \item{weight_region, weight_modality, weight_biosample}{Numeric. Only
#'       when \code{method = "weighted"}. Modality and biosample weights are
#'       \code{NA} for Tier 1.}
#'   }
#'   Calling \code{av_score_evidence()} twice is safe: previously-written
#'   evidence columns are stripped before the merge.
#'
#' @references
#'   Region weights follow the regulatory-potential ordering of the ENCODE
#'   candidate cis-regulatory element registry (promoters and proximal
#'   elements highest, intergenic background lowest): The ENCODE Project
#'   Consortium, Moore, J.E. et al. (2020). Expanded encyclopaedias of DNA
#'   elements in the human and mouse genomes. \emph{Nature} 583, 699-710.
#'   Modality weights reflect the assay-specific predictive structure of
#'   AlphaGenome, with transcription-initiation assays (CAGE, PROCAP) tying a
#'   regulatory change most directly to expression: Avsec, Z. et al. (2026),
#'   \emph{Nature}. Biosample weights encode a physiological-relevance prior
#'   (primary tissue > primary cell > differentiated cells > organoid > cell
#'   line) and remain user-tunable via the Shiny interface.
#'
#' @importFrom dplyr group_by summarize arrange desc mutate left_join bind_rows if_else
#' @importFrom rlang .data
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_summarize(obj, group_by = "variant_id", balance_by = "output_type", lead_by = "output_type")
#' obj <- av_calc_specificity(obj)
#' obj <- av_annotate_genes(obj)
#'
#' obj <- av_score_evidence(obj, method = "data_driven")
#' obj <- av_score_evidence(obj, method = "weighted")
#' obj$stats$summary[["variant_id"]]
#' }
av_score_evidence <- function(obj,
                              method = c("data_driven", "weighted"),
                              q_threshold = .AV_Q_DEFAULT,
                              decay_half_life = 50000,
                              gene_types = c("protein_coding", "lncRNA"),
                              agg_method = c("mean", "median", "max"),
                              region_weights = NULL,
                              modality_weights = NULL,
                              biosample_weights = NULL) {

  validate_AlphaVarSet(obj)
  method <- match.arg(method)
  agg_method <- match.arg(agg_method)

  if (is.null(obj$stats$summary[["variant_id"]])) {
    stop(
      "Variant summary not found in obj$stats$summary[[\"variant_id\"]]. Run ",
      "av_summarize(obj, group_by = \"variant_id\", balance_by = \"output_type\", lead_by = \"output_type\") ",
      "first.",
      call. = FALSE
    )
  }

  if (!"dist_to_tss" %in% names(obj$data)) {
    stop(
      "Column 'dist_to_tss' not found in data. ",
      "Run av_annotate_genes(obj) first to compute TSS distances.",
      call. = FALSE
    )
  }

  summary_tbl <- obj$stats$summary[["variant_id"]]

  top_tissue_tbl <- NULL
  if (method == "weighted") {
    if (!"lead_category" %in% names(summary_tbl)) {
      stop(
        "method = 'weighted' requires 'lead_category' in the variant summary. Run ",
        "av_summarize(obj, group_by = \"variant_id\", balance_by = \"output_type\", lead_by = \"output_type\") ",
        "first.",
        call. = FALSE
      )
    }
    spec_bio <- obj$stats$specificity[["biosample_name"]]
    if (is.null(spec_bio) || !"top_element" %in% names(spec_bio)) {
      stop(
        "method = 'weighted' requires tissue specificity. ",
        "Run av_calc_specificity(obj, across = 'biosample_name') first.",
        call. = FALSE
      )
    }
    top_tissue_tbl <- data.frame(
      variant_id = spec_bio[["variant_id"]],
      top_tissue = spec_bio[["top_element"]],
      stringsAsFactors = FALSE
    )
  }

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

  if (is.null(region_weights))    region_weights    <- .default_evidence_weights$region
  if (is.null(modality_weights))  modality_weights  <- .default_evidence_weights$modality
  if (is.null(biosample_weights)) biosample_weights <- .default_evidence_weights$biosample

  produced_cols <- c(
    "target_gene", "all_target_genes", "supporting_tfs", "supporting_marks",
    "n_target_genes", "evidence_tier", "distance_to_tss", "decay_factor",
    "alphavar_index", "confidence_modifier",
    "weight_region", "weight_modality", "weight_biosample"
  )
  summary_tbl <- summary_tbl[, setdiff(names(summary_tbl), produced_cols),
                             drop = FALSE]

  has_gene_type <- "gene_type" %in% names(obj$data)

  evidence_tbl <- obj$data |>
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
      decay_half_life = decay_half_life
    )) |>
    dplyr::bind_rows()

  join_cols <- c("variant_id", "max_abs_score",
                 if (method == "data_driven") c("n_sig_tracks", "n_tracks"),
                 if (method == "weighted")    "lead_category")
  evidence_tbl <- dplyr::left_join(
    evidence_tbl,
    summary_tbl[, intersect(join_cols, names(summary_tbl)), drop = FALSE],
    by = "variant_id"
  )
  if (method == "weighted") {
    evidence_tbl <- dplyr::left_join(evidence_tbl, top_tissue_tbl,
                                     by = "variant_id")
  }

  if (method == "data_driven") {
    evidence_tbl <- .compute_index_data_driven(evidence_tbl)
  } else {
    evidence_tbl <- .compute_index_weighted(
      evidence_tbl, obj$data,
      region_weights, modality_weights, biosample_weights
    )
  }

  base_cols <- c("variant_id", "target_gene", "all_target_genes",
                 "supporting_tfs", "supporting_marks",
                 "n_target_genes", "evidence_tier",
                 "distance_to_tss", "decay_factor", "alphavar_index")
  out_cols <- if (method == "data_driven") {
    c(base_cols, "confidence_modifier")
  } else {
    c(base_cols, "weight_region", "weight_modality", "weight_biosample")
  }
  evidence_tbl <- evidence_tbl[, out_cols, drop = FALSE]

  obj$stats$summary[["variant_id"]] <- summary_tbl |>
    dplyr::left_join(evidence_tbl, by = "variant_id") |>
    dplyr::arrange(dplyr::desc(.data[["alphavar_index"]]))

  obj
}


#' Extract target-gene evidence for a single variant.
#'
#' Gates tracks on \code{gatekeeper_col} (typically \code{quantile_score}),
#' classifies surviving tracks across the gene / TF / histone evidence
#' categories, and falls back to a distance-based Tier 2 call when no
#' qualifying gene_name evidence remains.
#'
#' @return A 1-row tibble with the evidence columns produced by
#'   \code{av_score_evidence()}.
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


#' Compute alphavar_index using the data-driven method.
#'
#' With \code{n_tracks == 1}, \code{confidence_modifier} collapses to 1.0 by
#' construction; downstream code should not over-interpret single-track
#' variants on this basis alone.
#'
#' @noRd
.compute_index_data_driven <- function(evidence_tbl) {
  evidence_tbl |>
    dplyr::mutate(
      confidence_modifier = dplyr::if_else(
        .data[["n_tracks"]] == 0L,
        0,
        .data[["n_sig_tracks"]] / .data[["n_tracks"]]
      ),
      alphavar_index = .data[["max_abs_score"]] *
        .data[["confidence_modifier"]] *
        .data[["decay_factor"]]
    )
}


#' Compute alphavar_index using the weighted heuristic method.
#'
#' Tier 1 uses only the region weight (the link is direct, modality and
#' biosample identity add no information). Tier 2 applies all three weights
#' plus the distance decay. Pre-builds biosample and region lookups from
#' \code{full_data} so the per-variant section does no repeated table scans.
#'
#' @noRd
.compute_index_weighted <- function(evidence_tbl, full_data,
                                    region_weights, modality_weights,
                                    biosample_weights) {

  biosample_lookup <- .build_biosample_lookup(full_data)
  region_lookup    <- .build_variant_value_lookup(full_data, "region_type")

  vids <- as.character(evidence_tbl[["variant_id"]])
  rt_vec <- unname(vapply(vids, function(v) {
    val <- region_lookup[[v]]
    if (is.null(val)) NA_character_ else val
  }, character(1)))
  w_region <- unname(vapply(rt_vec, .lookup_weight, numeric(1), region_weights))

  is_t2 <- evidence_tbl[["evidence_tier"]] == "Tier 2 (Distal)"

  lc_vec <- as.character(evidence_tbl[["lead_category"]])
  mw_vec <- unname(vapply(lc_vec, .lookup_weight, numeric(1), modality_weights))
  w_modality <- ifelse(is_t2, mw_vec, NA_real_)

  tt_vec <- as.character(evidence_tbl[["top_tissue"]])
  bst_vec <- unname(vapply(tt_vec, function(t) {
    if (is.na(t) || !t %in% names(biosample_lookup)) return(NA_character_)
    biosample_lookup[[t]]
  }, character(1)))
  bw_vec <- unname(vapply(bst_vec, .lookup_weight, numeric(1), biosample_weights))
  w_biosample <- ifelse(is_t2, bw_vec, NA_real_)

  evidence_tbl[["weight_region"]]    <- w_region
  evidence_tbl[["weight_modality"]]  <- w_modality
  evidence_tbl[["weight_biosample"]] <- w_biosample

  evidence_tbl[["alphavar_index"]] <- ifelse(
    is_t2,
    evidence_tbl[["max_abs_score"]] * w_biosample * w_modality * w_region *
      evidence_tbl[["decay_factor"]],
    evidence_tbl[["max_abs_score"]] * w_region
  )

  evidence_tbl
}


#' Build a named character lookup biosample_name -> biosample_type.
#' @noRd
.build_biosample_lookup <- function(full_data) {
  if (!all(c("biosample_name", "biosample_type") %in% names(full_data))) {
    return(stats::setNames(character(0), character(0)))
  }
  bn <- as.character(full_data[["biosample_name"]])
  bt <- as.character(full_data[["biosample_type"]])
  keep <- !is.na(bn) & !is.na(bt)
  if (!any(keep)) return(stats::setNames(character(0), character(0)))
  pairs <- unique(data.frame(bn = bn[keep], bt = bt[keep],
                             stringsAsFactors = FALSE))
  stats::setNames(pairs$bt, pairs$bn)
}


#' Build a named lookup variant_id -> first non-NA value of \code{col_name}.
#' @noRd
.build_variant_value_lookup <- function(full_data, col_name) {
  if (!col_name %in% names(full_data)) return(list())
  parts <- split(as.character(full_data[[col_name]]),
                 as.character(full_data[["variant_id"]]))
  lapply(parts, function(v) {
    non_na <- v[!is.na(v)]
    if (length(non_na) == 0) NA_character_ else non_na[1]
  })
}


#' Look up a weight from a named list with default fallback.
#' @noRd
.lookup_weight <- function(key, weight_list) {
  if (is.na(key) || !key %in% names(weight_list)) {
    return(weight_list[["default"]])
  }
  weight_list[[key]]
}


#' Default weights for the weighted evidence-scoring method.
#'
#' Modality keys match the canonical AlphaGenome \code{output_type} values.
#' There is no aggregated \code{"SPLICE"} key: splicing is reported by
#' AlphaGenome as \code{SPLICE_JUNCTIONS}, \code{SPLICE_SITES}, and
#' \code{SPLICE_SITE_USAGE}. The weights encode an interpretation prior rather
#' than a measured calibration and are exposed for user adjustment in the
#' Shiny UI. The region, modality, and biosample orderings follow the
#' references documented on \code{av_score_evidence()}.
#'
#' @noRd
.default_evidence_weights <- list(
  region = list(
    promoter   = 1.0,
    cds        = 0.9,
    `5utr`     = 0.8,
    `3utr`     = 0.7,
    intron     = 0.7,
    intergenic = 0.4,
    default    = 0.5
  ),
  modality = list(
    PROCAP            = 1.0,
    CAGE              = 1.0,
    ATAC              = 0.8,
    DNASE             = 0.7,
    CHIP_HISTONE      = 0.8,
    CHIP_TF           = 0.5,
    RNA_SEQ           = 0.6,
    SPLICE_JUNCTIONS  = 0.8,
    SPLICE_SITES      = 0.8,
    SPLICE_SITE_USAGE = 0.8,
    CONTACT_MAPS      = 0.7,
    default           = 0.7
  ),
  biosample = list(
    tissue                        = 1.0,
    primary_cell                  = 0.9,
    in_vitro_differentiated_cells = 0.8,
    organoid                      = 0.7,
    cell_line                     = 0.6,
    default                       = 0.5
  )
)


#' Discover available weight categories from an AlphaVarSet.
#'
#' Inspects \code{obj$data} to determine which region types, modalities, and
#' biosample types are present and returns the matching default weights.
#' Categories without a default entry fall back to a neutral 0.5.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @return A named list with elements \code{region}, \code{modality}, and
#'   \code{biosample}; each is a named numeric vector.
#' @export
av_get_weight_categories <- function(obj) {
  validate_AlphaVarSet(obj)

  neutral <- 0.5
  data <- obj$data

  .collect <- function(col_name, defaults) {
    if (!col_name %in% names(data)) {
      return(stats::setNames(numeric(0), character(0)))
    }
    vals <- sort(unique(stats::na.omit(as.character(data[[col_name]]))))
    if (length(vals) == 0) return(stats::setNames(numeric(0), character(0)))
    vapply(vals, function(k) {
      w <- defaults[[k]]
      if (is.null(w)) neutral else w
    }, numeric(1))
  }

  list(
    region    = .collect("region_type",    .default_evidence_weights$region),
    modality  = .collect("output_type",    .default_evidence_weights$modality),
    biosample = .collect("biosample_type", .default_evidence_weights$biosample)
  )
}
