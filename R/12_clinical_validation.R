# ===========================================================================
# R/12_clinical_validation.R
# TASK_27: Clinical Validation Engine (Sprint B)
#
# Statistical and visual validation layer for ClinVar-annotated data.
# Proves AlphaGenome's predictive performance against clinical evidence.
#
# Architecture:
#   av_calc_clinical_validation() -> Engine (computes ROC, Wilcoxon, summary)
#   av_clinvar_summary()          -> Accessor (returns pre-computed summary)
#   av_plot_clinvar_roc()         -> Pure Viz (ROC curve)
#   av_plot_clinvar_dist()        -> Pure Viz (score distribution by category)
#   av_plot_clinvar_mismatch()    -> Pure Viz (discovery scatter plot)
# ===========================================================================


# ===========================================================================
# 1. av_calc_clinical_validation() -- The Statistical Brain
# ===========================================================================

#' Compute Clinical Validation Statistics
#'
#' Runs the full clinical validation battery: ROC analysis (AUC with 95\% CI),
#' Wilcoxon rank-sum test (Pathogenic vs Benign), and aggregated summary
#' counts. Results are cached in \code{obj$stats$clinical_validation}.
#'
#' @param obj An \code{AlphaVarSet} object with clinical annotations
#'   from \code{av_annotate_clinvar()} (requires \code{is_pathogenic},
#'   \code{is_vus}, \code{is_high_interest} columns).
#' @param group_by Character or NULL. Column to group summary counts by.
#'   If NULL (default), auto-detects \code{"modality"} if present;
#'   otherwise produces a single global row.
#'
#' @return The modified \code{AlphaVarSet} with \code{$stats$clinical_validation}
#'   containing:
#'   \describe{
#'     \item{\code{$roc}}{List with \code{auc}, \code{ci_lower}, \code{ci_upper},
#'       \code{sensitivities}, \code{specificities}.}
#'     \item{\code{$wilcoxon}}{List with \code{p_value}, \code{median_pathogenic},
#'       \code{median_benign}, \code{n_pathogenic}, \code{n_benign}.}
#'     \item{\code{$summary}}{Tibble with counts: \code{n_pathogenic}, \code{n_vus},
#'       \code{n_high_interest}, \code{n_total} (and \code{group} if grouped).}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' obj <- av_annotate_clinvar(obj, vcf_file = "clinvar.vcf.gz")
#' obj <- av_calc_clinical_validation(obj)
#' obj$stats$clinical_validation$roc$auc
#' }
av_calc_clinical_validation <- function(obj, group_by = NULL) {

  # --- Validation ---
  if (!inherits(obj, "AlphaVarSet")) {
    stop("Input must be an AlphaVarSet object.", call. = FALSE)
  }

  required_cols <- c("is_pathogenic", "is_vus", "is_high_interest")
  missing_cols <- setdiff(required_cols, colnames(obj$data))
  if (length(missing_cols) > 0L) {
    stop(
      "Missing clinical columns: ",
      paste(missing_cols, collapse = ", "),
      ". Run av_annotate_clinvar() first.",
      call. = FALSE
    )
  }

  if (!requireNamespace("pROC", quietly = TRUE)) {
    stop(
      "Package 'pROC' is required for ROC analysis. ",
      "Install via install.packages('pROC').",
      call. = FALSE
    )
  }

  dat <- obj$data
  score_col <- get_sc(obj)

  # --- Guard: need at least 1 pathogenic + 1 non-pathogenic for ROC ---
  n_path <- sum(dat$is_pathogenic, na.rm = TRUE)
  n_non  <- sum(!dat$is_pathogenic, na.rm = TRUE)
  if (n_path == 0L) {
    stop(
      "No pathogenic variants found (is_pathogenic == TRUE). ",
      "Cannot compute ROC. Check ClinVar annotation.",
      call. = FALSE
    )
  }
  if (n_non == 0L) {
    stop(
      "All variants are pathogenic. Cannot compute ROC (needs both classes).",
      call. = FALSE
    )
  }

  # =========================================================================
  # A. ROC Analysis
  # =========================================================================
  roc_obj <- pROC::roc(
    response  = dat$is_pathogenic,
    predictor = dat[[score_col]],
    levels    = c(FALSE, TRUE),
    direction = "<",
    quiet     = TRUE
  )
  ci_obj <- pROC::ci.auc(roc_obj, conf.level = 0.95)

  roc_stats <- list(
    auc           = as.numeric(roc_obj$auc),
    ci_lower      = as.numeric(ci_obj[1]),
    ci_upper      = as.numeric(ci_obj[3]),
    sensitivities = roc_obj$sensitivities,
    specificities = roc_obj$specificities
  )

  # =========================================================================
  # B. Wilcoxon: Pathogenic vs Benign
  # =========================================================================
  # Identify "Benign" variants: clinical_significance contains Benign
  # and NOT pathogenic (already handled by is_pathogenic = FALSE)
  has_clin_sig <- "clinical_significance" %in% colnames(dat)

  if (has_clin_sig) {
    benign_mask <- !is.na(dat$clinical_significance) &
      stringr::str_detect(dat$clinical_significance, "(?i)Benign") &
      !dat$is_pathogenic

    scores_path   <- dat[[score_col]][dat$is_pathogenic]
    scores_benign <- dat[[score_col]][benign_mask]

    n_benign <- sum(benign_mask)
  } else {
    # Fallback: compare pathogenic vs everything else
    scores_path   <- dat[[score_col]][dat$is_pathogenic]
    scores_benign <- dat[[score_col]][!dat$is_pathogenic]
    n_benign      <- n_non
  }

  if (length(scores_path) >= 5L && length(scores_benign) >= 5L) {
    wt <- stats::wilcox.test(scores_path, scores_benign,
                              alternative = "greater", exact = FALSE)
    wilcox_stats <- list(
      p_value          = wt$p.value,
      median_pathogenic = stats::median(scores_path, na.rm = TRUE),
      median_benign     = stats::median(scores_benign, na.rm = TRUE),
      n_pathogenic      = length(scores_path),
      n_benign          = length(scores_benign)
    )
  } else {
    wilcox_stats <- list(
      p_value          = NA_real_,
      median_pathogenic = stats::median(scores_path, na.rm = TRUE),
      median_benign     = if (length(scores_benign) > 0)
        stats::median(scores_benign, na.rm = TRUE) else NA_real_,
      n_pathogenic      = length(scores_path),
      n_benign          = length(scores_benign)
    )
  }

  # =========================================================================
  # C. Summary Counts
  # =========================================================================
  # Resolve group_by: NULL -> auto-detect modality -> global
  if (is.null(group_by)) {
    if ("modality" %in% colnames(dat)) {
      group_by <- "modality"
    }
  }

  if (!is.null(group_by) && group_by %in% colnames(dat)) {
    summary_tbl <- dat |>
      dplyr::group_by(group = .data[[group_by]]) |>
      dplyr::summarise(
        n_pathogenic    = sum(.data$is_pathogenic, na.rm = TRUE),
        n_vus           = sum(.data$is_vus, na.rm = TRUE),
        n_high_interest = sum(.data$is_high_interest, na.rm = TRUE),
        n_total         = dplyr::n(),
        .groups = "drop"
      )
  } else {
    summary_tbl <- tibble::tibble(
      n_pathogenic    = sum(dat$is_pathogenic, na.rm = TRUE),
      n_vus           = sum(dat$is_vus, na.rm = TRUE),
      n_high_interest = sum(dat$is_high_interest, na.rm = TRUE),
      n_total         = nrow(dat)
    )
  }

  # =========================================================================
  # Store results
  # =========================================================================
  obj$stats$clinical_validation <- list(
    roc      = roc_stats,
    wilcoxon = wilcox_stats,
    summary  = summary_tbl
  )

  obj
}


# ===========================================================================
# 2. av_clinvar_summary() -- Accessor
# ===========================================================================

#' Get Clinical Validation Summary
#'
#' Returns the pre-computed clinical summary counts as a tidy tibble.
#' Automatically triggers \code{av_calc_clinical_validation()} if the
#' stats slot is empty.
#'
#' @param obj An \code{AlphaVarSet} object.
#'
#' @return A tibble with columns \code{n_pathogenic}, \code{n_vus},
#'   \code{n_high_interest}, \code{n_total} (and \code{group} if grouped).
#'
#' @export
#' @examples
#' \dontrun{
#' obj <- av_annotate_clinvar(obj, vcf_file = "clinvar.vcf.gz")
#' av_clinvar_summary(obj)
#' }
av_clinvar_summary <- function(obj) {
  if (!inherits(obj, "AlphaVarSet")) {
    stop("Input must be an AlphaVarSet object.", call. = FALSE)
  }

  # Auto-compute if missing
  if (is.null(obj$stats$clinical_validation$summary)) {
    obj <- av_calc_clinical_validation(obj)
  }


  obj$stats$clinical_validation$summary
}


# ===========================================================================
# 3. av_plot_clinvar_roc() -- Pure Viz
# ===========================================================================

#' Plot ClinVar ROC Curve
#'
#' Publication-ready ROC curve showing how well the active score predicts
#' ClinVar pathogenicity. Reads pre-computed stats from
#' \code{obj$stats$clinical_validation$roc}.
#'
#' @param obj An \code{AlphaVarSet} object (with clinical annotations).
#'
#' @return A \code{ggplot} object.
#' @eval AlphaVaR:::av_doc_plot_info("clinvar_roc")
#' @export
#' @examples
#' \dontrun{
#' obj <- av_annotate_clinvar(obj, vcf_file = "clinvar.vcf.gz")
#' obj <- av_calc_clinical_validation(obj)
#' av_plot_clinvar_roc(obj)
#' }
av_plot_clinvar_roc <- function(obj) {
  validate_AlphaVarSet(obj)

  # Auto-compute if missing
  if (is.null(obj$stats$clinical_validation$roc)) {
    obj <- av_calc_clinical_validation(obj)
  }

  roc <- obj$stats$clinical_validation$roc
  score_col <- get_sc(obj)
  score_label <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"

  # Build ROC curve data
  roc_df <- tibble::tibble(
    specificity = roc$specificities,
    sensitivity = roc$sensitivities
  )

  # Format AUC annotation
  auc_label <- sprintf(
    "AUC = %.3f (95%% CI: %.3f\u2013%.3f)",
    roc$auc, roc$ci_lower, roc$ci_upper
  )

  p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = 1 - specificity, y = sensitivity)) +
    ggplot2::geom_abline(
      slope = 1, intercept = 0,
      linetype = "dashed", color = "grey60", linewidth = 0.5
    ) +
    ggplot2::geom_path(color = "#E74C3C", linewidth = 1.2) +
    ggplot2::annotate(
      "label",
      x = 0.6, y = 0.15,
      label = auc_label,
      size = .av_scaled_size(4), fontface = "bold",
      fill = "white", alpha = 0.9,
      linewidth = 0.3
    ) +
    ggplot2::labs(
      title = "ROC Curve: AlphaGenome vs ClinVar Pathogenicity",
      subtitle = paste0("Predictor: ", score_label),
      x = "1 \u2212 Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)",
      caption = "Diagonal = random classifier (AUC = 0.5)"
    ) +
    ggplot2::coord_equal() +
    av_theme_alpha()

  p
}


# ===========================================================================
# 4. av_plot_clinvar_dist() -- Pure Viz
# ===========================================================================

#' Plot Score Distribution by Clinical Significance
#'
#' Violin + boxplot overlay showing score distributions across ClinVar
#' clinical significance categories (Pathogenic, VUS, Benign).
#' Displays the pre-computed Wilcoxon p-value for Pathogenic vs Benign.
#'
#' @param obj An \code{AlphaVarSet} object (with clinical annotations).
#' @param group_by Character or NULL. Column to facet by (default NULL).
#'
#' @return A \code{ggplot} object.
#' @eval AlphaVaR:::av_doc_plot_info("clinvar_dist")
#' @export
#' @examples
#' \dontrun{
#' obj <- av_annotate_clinvar(obj, vcf_file = "clinvar.vcf.gz")
#' obj <- av_calc_clinical_validation(obj)
#' av_plot_clinvar_dist(obj)
#' }
av_plot_clinvar_dist <- function(obj, group_by = NULL) {
  validate_AlphaVarSet(obj)

  if (!"clinical_significance" %in% colnames(obj$data)) {
    stop("Column 'clinical_significance' not found. Run av_annotate_clinvar() first.",
         call. = FALSE)
  }

  # Auto-compute if missing
  if (is.null(obj$stats$clinical_validation$wilcoxon)) {
    obj <- av_calc_clinical_validation(obj)
  }

  score_col <- get_sc(obj)
  score_label <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"

  # --- Prepare data: assign category from clinical_significance ---
  plot_dat <- obj$data |>
    dplyr::filter(!is.na(.data$clinical_significance)) |>
    dplyr::mutate(
      category = dplyr::case_when(
        .data$is_pathogenic ~ "Pathogenic",
        stringr::str_detect(.data$clinical_significance,
                             "(?i)Benign") ~ "Benign",
        .data$is_vus ~ "VUS",
        TRUE ~ "Other"
      ),
      val = .data[[score_col]],
      # Hover text for plotly (both score types)
      hover_text = paste0(
        "Category: ", dplyr::case_when(
          .data$is_pathogenic ~ "Pathogenic",
          stringr::str_detect(.data$clinical_significance,
                               "(?i)Benign") ~ "Benign",
          .data$is_vus ~ "VUS",
          TRUE ~ "Other"
        ), "\n",
        "Quantile: ", round(.data$score, 4), "\n",
        "Raw: ", round(.data$raw_score, 4), "\n",
        "Variant: ", .data$variant_id
      )
    ) |>
    dplyr::filter(.data$category %in% c("Pathogenic", "VUS", "Benign"))

  if (nrow(plot_dat) == 0L) {
    stop("No variants with Pathogenic, VUS, or Benign classification found.",
         call. = FALSE)
  }

  # Order categories biologically
  plot_dat$category <- factor(plot_dat$category,
                               levels = c("Benign", "VUS", "Pathogenic"))

  # --- Build Wilcoxon subtitle ---
  wilcox <- obj$stats$clinical_validation$wilcoxon
  if (!is.na(wilcox$p_value)) {
    p_formatted <- if (wilcox$p_value < 0.001) {
      "p < 0.001"
    } else {
      paste0("p = ", format(wilcox$p_value, digits = 3))
    }
    subtitle_text <- paste0(
      "Wilcoxon (Pathogenic vs Benign): ", p_formatted,
      " | Median: ", round(wilcox$median_pathogenic, 3),
      " vs ", round(wilcox$median_benign, 3)
    )
  } else {
    subtitle_text <- paste0(
      "Wilcoxon: insufficient data (n path = ", wilcox$n_pathogenic,
      ", n benign = ", wilcox$n_benign, ")"
    )
  }

  # --- Colors ---
  cat_colors <- c(
    "Benign"     = "#3498DB",
    "VUS"        = "#F39C12",
    "Pathogenic" = "#E74C3C"
  )

  # --- Build plot ---
  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = category, y = val,
                                                fill = category,
                                                text = hover_text)) +
    ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
    ggplot2::geom_boxplot(width = 0.15, fill = "white", alpha = 0.8,
                           outlier.size = 0.5) +
    ggplot2::scale_fill_manual(values = cat_colors) +
    ggplot2::labs(
      title = "Score Distribution by Clinical Significance",
      subtitle = subtitle_text,
      x = "ClinVar Classification",
      y = score_label,
      fill = NULL,
      caption = "Categories: Pathogenic/Likely_pathogenic, VUS, Benign/Likely_benign"
    ) +
    av_theme_alpha() +
    ggplot2::theme(legend.position = "none")

  # --- Add significance annotation ---
  if (!is.na(wilcox$p_value) && wilcox$p_value < 0.05) {
    sig_label <- if (wilcox$p_value < 0.001) "***"
    else if (wilcox$p_value < 0.01) "**"
    else "*"

    y_max <- max(plot_dat$val, na.rm = TRUE) * 1.05
    p <- p + ggplot2::annotate(
      "text", x = 2, y = y_max, label = sig_label,
      size = .av_scaled_size(8), fontface = "bold"
    )
  }

  # --- Optional faceting ---
  if (!is.null(group_by) && group_by %in% colnames(obj$data)) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", group_by)))
  }

  p
}


# ===========================================================================
# 5. av_plot_clinvar_mismatch() -- Pure Viz (Discovery Plot)
# ===========================================================================

#' Plot ClinVar Mismatch Discovery Variants
#'
#' Scatter plot of \code{raw_score} vs \code{quantile_score} highlighting
#' variants where AlphaGenome predicts high impact but ClinVar disagrees
#' (\code{is_high_interest == TRUE}). Optionally labels the top genes
#' affected by these discovery variants.
#'
#' @param obj An \code{AlphaVarSet} object with clinical annotations
#'   and both \code{score} and \code{raw_score} columns.
#'
#' @return A \code{ggplot} object.
#' @eval AlphaVaR:::av_doc_plot_info("clinvar_mismatch")
#' @export
#' @examples
#' \dontrun{
#' obj <- av_annotate_clinvar(obj, vcf_file = "clinvar.vcf.gz")
#' av_plot_clinvar_mismatch(obj)
#' }
av_plot_clinvar_mismatch <- function(obj) {
  validate_AlphaVarSet(obj)

  # --- Guards ---
  if (!"is_high_interest" %in% colnames(obj$data)) {
    stop("Column 'is_high_interest' not found. Run av_annotate_clinvar() first.",
         call. = FALSE)
  }
  if (!"raw_score" %in% colnames(obj$data)) {
    stop("Column 'raw_score' required for mismatch plot (X-axis).",
         call. = FALSE)
  }

  dat <- obj$data |>
    dplyr::filter(!is.na(.data$score), !is.na(.data$raw_score)) |>
    dplyr::mutate(
      discovery = ifelse(.data$is_high_interest, "High Interest", "Background")
    )

  n_discovery <- sum(dat$discovery == "High Interest")

  # --- Gene Guard ---
  has_gene <- "gene" %in% colnames(dat)
  subtitle_text <- if (has_gene && n_discovery > 0L) {
    top_genes <- dat |>
      dplyr::filter(.data$is_high_interest) |>
      dplyr::count(.data$gene, sort = TRUE) |>
      utils::head(5)
    paste0(
      n_discovery, " discovery variants | Top genes: ",
      paste(top_genes$gene, collapse = ", ")
    )
  } else if (!has_gene) {
    paste0(n_discovery,
           " discovery variants (gene annotation not available)")
  } else {
    paste0(n_discovery, " discovery variants")
  }

  # --- Colors ---
  disc_colors <- c("Background" = "#BDC3C7", "High Interest" = "#E74C3C")
  disc_alpha  <- c("Background" = 0.3, "High Interest" = 0.9)

  # --- Build plot ---
  # Order so discovery points are drawn on top
  dat$discovery <- factor(dat$discovery, levels = c("Background", "High Interest"))
  dat <- dat |> dplyr::arrange(.data$discovery)

  p <- ggplot2::ggplot(dat, ggplot2::aes(x = raw_score, y = score,
                                           color = discovery)) +
    ggplot2::geom_point(ggplot2::aes(alpha = discovery), size = 1.5) +
    ggplot2::scale_color_manual(values = disc_colors) +
    ggplot2::scale_alpha_manual(values = disc_alpha, guide = "none") +
    ggplot2::labs(
      title = "Discovery Plot: AlphaGenome vs ClinVar Mismatch",
      subtitle = subtitle_text,
      x = "Raw Score (Directional)",
      y = "Quantile Score (Rank)",
      color = NULL,
      caption = paste0(
        "High Interest = score > threshold AND not classified as pathogenic"
      )
    ) +
    av_theme_alpha()

  # --- Label top discovery genes if available ---
  if (has_gene && n_discovery > 0L) {
    label_dat <- dat |>
      dplyr::filter(.data$is_high_interest) |>
      dplyr::group_by(.data$gene) |>
      dplyr::slice_max(order_by = abs(.data$raw_score), n = 1,
                        with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::slice_max(order_by = abs(.data$raw_score), n = 5,
                        with_ties = FALSE)

    if (nrow(label_dat) > 0L) {
      p <- p + ggrepel::geom_text_repel(
        data = label_dat,
        ggplot2::aes(label = .data$gene),
        size = .av_scaled_size(3.5),
        color = "#2C3E50",
        fontface = "bold",
        max.overlaps = 20,
        segment.color = "grey50",
        segment.size = 0.3,
        box.padding = 0.5,
        point.padding = 0.3
      )
    }
  }

  p
}
