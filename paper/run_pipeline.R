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

cat("\n== Regulatory impact -> Specificity -> Evidence\n")
obj <- av_summarize_regulatory_impact(obj)
obj <- av_calc_specificity(obj)
obj <- av_score_evidence(obj, method = "data_driven")

summary_tbl <- obj$stats$summary[["variant_id"]]
# Specificity now lives in its own stats slot; join it back for the printout.
# (n_tissues already exists in the summary from av_summarize_regulatory_impact.)
spec_bio <- obj$stats$specificity[["biosample_name"]]
if (!is.null(spec_bio)) {
  spec_bio <- spec_bio[, c("variant_id", "specificity", "top_level")]
  names(spec_bio) <- c("variant_id", "specificity", "top_tissue")
  summary_tbl <- merge(summary_tbl, spec_bio, by = "variant_id", all.x = TRUE)
}
cat("\nVariant evidence summary (key columns):\n")
key_cols <- c("variant_id", "target_gene", "evidence_tier", "distance_to_tss",
              "alphavar_index", "confidence_modifier",
              "specificity", "top_tissue",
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

# Panel A: modality-level Fisher enrichment.
# av_plot_enrichment_bar reads the most recently computed enrichment, so we
# recompute by output_type immediately before plotting.
obj <- av_calc_enrichment(obj, group_by = "output_type")
p_modality <- tryCatch(
  av_plot_enrichment_bar(obj, top_n = 8),
  error = function(e) { cat("  modality plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_modality)) save_fig(p_modality, "panel_a_modality_enrichment")

# Panel B: biosample-level Fisher enrichment.
obj <- av_calc_enrichment(obj, group_by = "biosample_name")
p_biosample <- tryCatch(
  av_plot_enrichment_bar(obj, top_n = 10),
  error = function(e) { cat("  biosample plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_biosample)) save_fig(p_biosample, "panel_b_biosample_enrichment", w = 7, h = 6)

# Panel C: K562 TF ChIP-seq ranking.
obj_k562_tf <- av_subset(
  obj,
  output_type == "CHIP_TF" & biosample_name == "K562",
  .description = "K562 TF ChIP-seq only"
)
p_ranking <- tryCatch(
  av_plot_ranking(obj_k562_tf,
                  group_by    = "transcription_factor",
                  abs_score   = TRUE,
                  orientation = "horizontal"),
  error = function(e) { cat("  ranking plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_ranking)) save_fig(p_ranking, "panel_c_k562_tf_ranking")

# Panel D: tissue specificity (Tau).
p_pleio <- tryCatch(
  av_plot_pleiotropy_impact(obj),
  error = function(e) { cat("  specificity plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_pleio)) save_fig(p_pleio, "panel_d_specificity")

panels <- Filter(Negate(is.null), list(p_modality, p_biosample, p_ranking, p_pleio))
if (length(panels) == 4) {
  fig2 <- (panels[[1]] | panels[[2]]) / (panels[[3]] | panels[[4]]) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 14, face = "bold"))
  save_fig(fig2, "figure2_bcl11a_case_study", w = 14, h = 11)
}

# Persist the processed AlphaVarSet so the Rmd can render without recomputing
saveRDS(obj, file.path(FIG, "bcl11a_processed.rds"))
cat("  wrote", file.path(FIG, "bcl11a_processed.rds"), "\n")

cat("\nDONE\n")
