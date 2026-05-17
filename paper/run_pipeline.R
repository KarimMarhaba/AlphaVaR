# Run the AlphaVaR pipeline on the BCL11A rs1427407 scores and save
# figure PDFs + a summary text file for the manuscript.
#
#   Rscript paper/run_pipeline.R

suppressPackageStartupMessages({
  # load_all picks up untracked / not-yet-installed source files
  if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(".", quiet = TRUE)
  } else if (requireNamespace("devtools", quietly = TRUE)) {
    devtools::load_all(".", quiet = TRUE)
  } else {
    library(AlphaVaR)
  }
  library(ggplot2)
  library(patchwork)
})

CSV <- "inst/extdata/archive/bcl11a_rs1427407_scores.csv"
FIG <- "paper/figures"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

cat("== Import\n")
obj <- av_import_csv(CSV)
print(obj)

cat("\n== QC summary\n")
print(av_qc_summary(obj))

cat("\n== Annotate (skipped if TASK_REFACTOR_ANNOTATION still active)\n")
obj <- tryCatch(
  av_annotate_genes(obj),
  error = function(e) { cat("  Annotation failed:", conditionMessage(e), "\n"); obj }
)

cat("\n== Enrichment by biosample_name\n")
obj <- av_calc_enrichment(obj, group_by = "biosample_name")
fisher_bio <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
cat("  Top 10 biosamples by -log10(p_adj):\n")
print(utils::head(fisher_bio[order(-fisher_bio$neg_log10_fdr), ], 10))

cat("\n== Enrichment by modality (output_type is renamed to modality on import)\n")
obj <- av_calc_enrichment(obj, group_by = "output_type")
fisher_mod <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
cat("  Modalities by -log10(p_adj):\n")
print(fisher_mod[order(-fisher_mod$neg_log10_fdr), ])

cat("\n== Regulatory impact -> Pleiotropy -> Evidence\n")
obj <- av_summarize_regulatory_impact(obj)
obj <- av_calc_pleiotropy(obj)
obj <- av_score_evidence(obj, method = "simple")

summary_tbl <- obj$stats$summary[["variant_id"]]
cat("\nVariant evidence summary (key columns):\n")
key_cols <- c("variant_id", "target_gene", "evidence_tier", "distance_to_tss",
              "alphavar_index", "confidence_modifier",
              "pleiotropy_index", "top_tissue",
              "lead_category", "max_abs_score",
              "n_sig_tracks", "n_tracks", "n_tissues",
              "direction_sign", "direction_consistency")
print(as.data.frame(summary_tbl[, intersect(key_cols, names(summary_tbl)), drop = FALSE]))

cat("\n== Saving figures to paper/figures/\n")

save_fig <- function(p, name, w = 7, h = 5) {
  path <- file.path(FIG, paste0(name, ".pdf"))
  ggsave(path, plot = p, width = w, height = h, device = cairo_pdf)
  cat("  wrote", path, "\n")
}

p_locus <- tryCatch(
  av_plot_locus(obj, gene_name = "BCL11A"),
  error = function(e) { cat("  locus plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_locus)) save_fig(p_locus, "panel_a_locus")

p_tissue <- tryCatch(
  av_plot_tissue_enrichment(obj),
  error = function(e) { cat("  tissue plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_tissue)) save_fig(p_tissue, "panel_b_tissue", w = 7, h = 6)

p_dir <- tryCatch(
  av_plot_directionality(
    obj,
    facet_by      = "output_type",
    filter_groups = intersect(
      unique(as.character(obj$data$output_type)),
      c("CHIP_TF", "ATAC", "CAGE", "CHIP_HISTONE")
    )
  ),
  error = function(e) { cat("  directionality plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_dir)) save_fig(p_dir, "panel_c_directionality")

p_pleio <- tryCatch(
  av_plot_pleiotropy_impact(obj),
  error = function(e) { cat("  pleiotropy plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_pleio)) save_fig(p_pleio, "panel_d_pleiotropy")

# Composite Figure 2 (2x2)
panels <- Filter(Negate(is.null), list(p_locus, p_tissue, p_dir, p_pleio))
if (length(panels) == 4) {
  fig2 <- (panels[[1]] | panels[[2]]) / (panels[[3]] | panels[[4]]) +
    plot_annotation(tag_levels = "A")
  save_fig(fig2, "figure2_bcl11a_case_study", w = 14, h = 11)
}

# Persist the processed AlphaVarSet so the Rmd can render without recomputing
saveRDS(obj, file.path(FIG, "bcl11a_processed.rds"))
cat("  wrote", file.path(FIG, "bcl11a_processed.rds"), "\n")

cat("\nDONE\n")
