#' Per-Element Statistical Summary Across One Variable
#'
#' Assembles, for one chosen variable (\code{element}), a single table with one
#' row per element of that variable and every statistic the data can support for
#' it: descriptive aggregation, Fisher one-vs-rest enrichment, Wilcoxon
#' one-vs-rest distributional shift, and optionally Tau specificity. It is the
#' generic form of the retired \code{av_gene_impact_summary} and the retired
#' enrichment-shift table: any full-rank variable (\code{biosample_name},
#' \code{output_type}, \code{gene_name}, \code{variant_id}, ...) can be the
#' \code{element}.
#'
#' Read-only: each block is harvested from the relevant \code{av_calc_*} /
#' \code{av_summarize} call (via \code{return_only} or a discarded temporary
#' copy) and the caller's \code{obj$stats} is never written.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param element Character. The variable (metadata column) whose elements become the rows.
#' @param balance_by Character or \code{NULL}. Passed to \code{av_summarize} and
#'   \code{av_calc_shift} to collapse track imbalance to one value per
#'   \code{per} unit before aggregation/testing. Must differ from \code{element}
#'   and \code{per}.
#' @param per Character. The \code{per} unit for \code{balance_by} (default
#'   \code{"variant_id"}); ignored when \code{balance_by} is \code{NULL}.
#' @param specificity_across Character or \code{NULL}. The variable to measure
#'   Tau concentration across (e.g. \code{"output_type"} when
#'   \code{element = "biosample_name"}). Required when \code{"specificity"} is in
#'   \code{tests}; must differ from \code{element}.
#' @param tests Character vector, any of \code{"enrichment"}, \code{"shift"},
#'   \code{"specificity"}. Selects which stat blocks to compute. The descriptive
#'   block is always computed. Default \code{c("enrichment", "shift")}.
#' @param threshold Numeric or \code{NULL}. Absolute-score hit threshold for
#'   Fisher's test. \code{NULL} (default) inherits the score-aware default of
#'   \code{\link{av_calc_enrichment}} (0.95 for \code{quantile_score}, 0.5 with
#'   a warning for \code{raw_score}).
#' @param fdr_cutoff Numeric. BH-adjusted p-value cutoff for the significance
#'   flags (default 0.05).
#' @param log2or_floor Numeric. Effect-size floor for \code{fisher_sig}: an element
#'   is flagged only if \code{abs(fisher_log2OR) >= log2or_floor}. Default 1.0
#'   (a two-fold odds change), the conventional minimum meaningful enrichment.
#' @param r_floor Numeric. Effect-size floor for \code{wilcox_sig}: rank-biserial
#'   \code{abs(wilcox_r) >= r_floor}. Default 0.1, Cohen's "small" boundary.
#' @param min_n Integer. Minimum n per arm for the shift test (default 5).
#' @param q_threshold Numeric (0-1). Quantile threshold for \code{n_sig_tracks}
#'   and for \code{n_active} (default 0.95, top-5 percent rarity).
#'
#' @return A tibble, one row per element of \code{element}, sorted by
#'   \code{max_abs_score} descending. The first column is named after
#'   \code{element}. Blocks (present per \code{tests}):
#'   \describe{
#'     \item{descriptive (always)}{\code{max_abs_score}, \code{mean_score},
#'       \code{median_score}, \code{n_tracks}, \code{n_variants},
#'       \code{n_tissues}, \code{n_sig_tracks}, \code{direction_sign},
#'       \code{direction_consistency}.}
#'     \item{enrichment}{\code{fisher_n_hits}, \code{fisher_log2OR},
#'       \code{fisher_or}, \code{fisher_p_raw}, \code{fisher_q},
#'       \code{fisher_sig}.}
#'     \item{shift}{\code{wilcox_median_diff}, \code{wilcox_r}, \code{wilcox_q},
#'       \code{wilcox_sig}.}
#'     \item{specificity}{\code{spec_tau}, \code{spec_n_active},
#'       \code{spec_top_element}.}
#'   }
#'   The descriptive block is the join spine, so elements dropped by a test
#'   (NA score, or \code{n < min_n}) keep their row with \code{NA} in that block.
#'
#' @details
#' Magnitude (the descriptive block) and "stands out vs the rest" (the
#' enrichment/shift blocks) are orthogonal: a high \code{max_abs_score} does not
#' imply significance. The \code{*_sig} flags are effect-size gated, not
#' p-value alone, because at thousands of tracks every q-value collapses toward
#' zero. \code{spec_top_element} only hints where an element's signal concentrates; it
#' is not a tested conditional contrast (use \code{av_compare_groups} for that).
#'
#' The Fisher block (\code{fisher_*}) is always track-level; only the Wilcoxon
#' block (\code{wilcox_*}) honours \code{balance_by}. When \code{balance_by} is
#' set the two q-columns rest on different sample bases, so compare across blocks
#' via the effect-size columns (\code{fisher_log2OR}, \code{wilcox_r}), not the
#' q-values.
#'
#' @importFrom dplyr rename mutate select left_join arrange desc transmute all_of
#' @importFrom rlang warn sym
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_element_summary(obj, element = "output_type",
#'                      tests = c("enrichment", "shift"))
av_element_summary <- function(obj, element, balance_by = NULL,
                                 per = "variant_id", specificity_across = NULL,
                                 tests = c("enrichment", "shift"),
                                 threshold = NULL, fdr_cutoff = 0.05,
                                 log2or_floor = 1.0, r_floor = 0.1,
                                 min_n = 5L, q_threshold = .AV_Q_DEFAULT) {
  validate_AlphaVarSet(obj)

  allowed <- c("enrichment", "shift", "specificity")
  tests <- unique(tests)
  bad <- setdiff(tests, allowed)
  if (length(bad) > 0L) {
    stop("Unknown tests: ", paste(bad, collapse = ", "),
         ". Allowed: ", paste(allowed, collapse = ", "), ".")
  }
  if (!element %in% names(obj$data)) {
    stop("Column '", element, "' not found in data.")
  }

  lv <- unique(obj$data[[element]])
  n_lvl <- length(lv[!is.na(lv)])

  # Partial-rank columns are populated only inside one output_type; testing them
  # against a mixed-modality background mixes in structural NAs (package_concept
  # section IV). Advise a subset, do not block.
  sub_params <- c("transcription_factor", "histone_mark", "gene_name")
  if (element %in% sub_params && "output_type" %in% names(obj$data) &&
      length(unique(obj$data[["output_type"]][!is.na(obj$data[["output_type"]])])) > 1L) {
    rlang::warn(sprintf(
      paste0("'%s' is a modality sub-parameter; results mix structural NAs ",
             "across output_type. Consider av_subset() to the parent modality first."),
      element
    ))
  }

  # One-vs-rest needs a "rest" to compare against.
  if (n_lvl < 2L && any(c("enrichment", "shift") %in% tests)) {
    rlang::warn(sprintf(
      "Only %d element(s) in '%s'; one-vs-rest enrichment/shift skipped.",
      n_lvl, element
    ))
    tests <- setdiff(tests, c("enrichment", "shift"))
  }

  do_spec <- "specificity" %in% tests
  if (do_spec) {
    if (is.null(specificity_across)) {
      rlang::warn("'specificity' requested without 'specificity_across'; skipped.")
      do_spec <- FALSE
    } else if (specificity_across == element) {
      stop("'specificity_across' must differ from 'element'.")
    } else if (!specificity_across %in% names(obj$data)) {
      stop("Column '", specificity_across, "' not found in data.")
    }
  }

  if ("shift" %in% tests && !is.null(balance_by)) {
    if (!balance_by %in% names(obj$data)) {
      stop("Column '", balance_by, "' not found in data.")
    }
    if (!per %in% names(obj$data)) {
      stop("per column '", per, "' not found in data.")
    }
    if (balance_by == element || per == element || per == balance_by) {
      stop("element, balance_by and per must be three different columns.")
    }
  }

  obj_sum <- av_summarize(obj, group_by = element, balance_by = balance_by,
                          q_threshold = q_threshold)
  spine <- obj_sum$stats$summary[[element]]
  spine <- spine |>
    dplyr::rename(.elem = !!rlang::sym(element)) |>
    dplyr::mutate(.elem = as.character(.elem))

  if ("enrichment" %in% tests) {
    fisher_tidy <- if (is.null(threshold)) {
      av_calc_enrichment(obj, group_by = element, return_only = TRUE)
    } else {
      av_calc_enrichment(obj, group_by = element, threshold = threshold,
                         return_only = TRUE)
    }
    if (nrow(fisher_tidy) > 0L) {
      fisher_slim <- fisher_tidy |>
        dplyr::transmute(.elem = as.character(group),
                         fisher_n_hits = n_hits, fisher_log2OR = log2OR,
                         fisher_or = or, fisher_p_raw = p_raw, fisher_q = p_adj)
      spine <- dplyr::left_join(spine, fisher_slim, by = ".elem")
    } else {
      spine <- spine |>
        dplyr::mutate(fisher_n_hits = NA_integer_, fisher_log2OR = NA_real_,
                      fisher_or = NA_real_, fisher_p_raw = NA_real_,
                      fisher_q = NA_real_)
    }
    spine <- spine |>
      dplyr::mutate(fisher_sig = !is.na(fisher_q) & fisher_q < fdr_cutoff &
                      !is.na(fisher_log2OR) & abs(fisher_log2OR) >= log2or_floor)
  }

  if ("shift" %in% tests) {
    # av_calc_shift has no return_only; harvest from a discarded copy.
    tmp <- av_calc_shift(obj, group_by = element, abs_score = TRUE,
                         omnibus = FALSE, min_n = min_n,
                         balance_by = balance_by, per = per)
    shift_tidy <- tmp$stats$comparisons[[paste0(element, "_vs_rest")]]$results_tidy
    if (!is.null(shift_tidy) && nrow(shift_tidy) > 0L) {
      shift_slim <- shift_tidy |>
        dplyr::transmute(.elem = as.character(group),
                         wilcox_median_diff = median_diff,
                         wilcox_r = effect_size, wilcox_q = p_adj)
      spine <- dplyr::left_join(spine, shift_slim, by = ".elem")
    } else {
      spine <- spine |>
        dplyr::mutate(wilcox_median_diff = NA_real_, wilcox_r = NA_real_,
                      wilcox_q = NA_real_)
    }
    spine <- spine |>
      dplyr::mutate(wilcox_sig = !is.na(wilcox_q) & wilcox_q < fdr_cutoff &
                      !is.na(wilcox_r) & abs(wilcox_r) >= r_floor)
  }

  if (do_spec) {
    tmp_sp <- av_calc_specificity(obj, across = specificity_across,
                                  per = element, metric = "both",
                                  q_threshold = q_threshold)
    spec_slim <- tmp_sp$stats$specificity[[specificity_across]] |>
      dplyr::rename(.elem = !!rlang::sym(element)) |>
      dplyr::transmute(.elem = as.character(.elem), spec_tau = specificity,
                       spec_n_active = n_active, spec_top_element = top_element)
    spine <- dplyr::left_join(spine, spec_slim, by = ".elem")
  }

  desc_cols <- c("max_abs_score", "mean_score", "median_score", "n_tracks",
                 "n_variants", "n_tissues", "n_sig_tracks", "direction_sign",
                 "direction_consistency")
  col_order <- c(".elem", desc_cols)
  if ("enrichment" %in% tests) {
    col_order <- c(col_order, "fisher_n_hits", "fisher_log2OR", "fisher_or",
                   "fisher_p_raw", "fisher_q", "fisher_sig")
  }
  if ("shift" %in% tests) {
    col_order <- c(col_order, "wilcox_median_diff", "wilcox_r", "wilcox_q",
                   "wilcox_sig")
  }
  if (do_spec) {
    col_order <- c(col_order, "spec_tau", "spec_n_active", "spec_top_element")
  }

  result <- spine |>
    dplyr::arrange(dplyr::desc(max_abs_score)) |>
    dplyr::select(dplyr::all_of(col_order))
  names(result)[names(result) == ".elem"] <- element
  result
}
