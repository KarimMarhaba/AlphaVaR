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

CSV <- "inst/extdata/bcl11a_rs1427407_scores.csv"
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
  spec_bio <- spec_bio[, c("variant_id", "specificity", "top_element")]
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

cat("\n== Tier-1 sensitivity to agg_method (aggregation-method-sensitivity diagnostic)\n")
for (am in c("mean", "median", "max")) {
  o_am <- av_score_evidence(obj, method = "data_driven", agg_method = am)
  row <- o_am$stats$summary[["variant_id"]]
  cat(sprintf("  agg_method = %-6s  target_gene = %-15s  tier = %s\n",
              am, row$target_gene[1], row$evidence_tier[1]))
}

cat("\n== Saving figures to paper/figures/\n")

save_fig <- function(p, name, w = 7, h = 5) {
  path <- file.path(FIG, paste0(name, ".pdf"))
  ggsave(path, plot = p, width = w, height = h, device = cairo_pdf)
  cat("  wrote", path, "\n")
}

# Panel A: modality-level Fisher enrichment.
# The bar style reads the most recently computed enrichment, so recompute by
# output_type immediately before plotting.
obj <- av_calc_enrichment(obj, group_by = "output_type")
p_modality <- tryCatch(
  av_plot_enrichment(obj, style = "bar", top_n = 8),
  error = function(e) { cat("  modality plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_modality)) save_fig(p_modality, "panel_a_modality_enrichment")

# Panel B: biosample-level Fisher enrichment.
obj <- av_calc_enrichment(obj, group_by = "biosample_name")
p_biosample <- tryCatch(
  av_plot_enrichment(obj, style = "bar", top_n = 10),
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
  av_plot_distribution(obj_k562_tf,
                       style       = "boxplots",
                       group_by    = "transcription_factor",
                       abs_score   = TRUE,
                       orientation = "horizontal"),
  error = function(e) { cat("  ranking plot skipped:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(p_ranking)) save_fig(p_ranking, "panel_c_k562_tf_ranking")

# Panel D: tissue specificity (Tau).
p_pleio <- tryCatch(
  av_plot_specificity(obj),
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

cat("\n== Supplementary Note S2: per-modality Tau on both score domains\n")
SUP <- "paper/supplementary"
dir.create(SUP, showWarnings = FALSE, recursive = TRUE)

# Work on a copy: av_set_active_score wipes $stats on a score switch, and we
# do not want the figure-rendering object to lose its evidence/specificity slots.
obj_spec <- obj
modalities <- sort(unique(obj_spec$data$output_type))
score_domains <- c("quantile", "raw")

s2_rows <- list()
for (sd in score_domains) {
  obj_sd <- av_set_active_score(obj_spec, sd)
  full_score_col <- if (sd == "quantile") "quantile_score" else "raw_score"
  for (mod in modalities) {
    obj_sub <- av_subset(
      obj_sd,
      output_type == mod,
      .description = paste0(mod, "_", sd)
    )
    obj_sub <- av_calc_specificity(
      obj_sub,
      per    = "variant_id",
      across = "biosample_name",
      metric = "both"
    )
    spec_row <- obj_sub$stats$specificity[["biosample_name"]]
    if (is.null(spec_row) || nrow(spec_row) == 0) next
    spec_row$output_type  <- mod
    spec_row$score_domain <- full_score_col
    s2_rows[[length(s2_rows) + 1]] <- spec_row
  }
}

s2 <- dplyr::bind_rows(s2_rows)
names(s2)[names(s2) == "specificity"] <- "tau"
s2 <- s2[, c("output_type", "score_domain", "tau",
             "top_element", "n_active", "n_elements")]
s2 <- s2[order(s2$output_type,
               factor(s2$score_domain,
                      levels = c("quantile_score", "raw_score"))), ]

s2_path <- file.path(SUP, "S2_per_modality_tau.csv")
utils::write.csv(s2, s2_path, row.names = FALSE)
cat("  wrote", s2_path, "\n")

cat("\n  Per-modality Tau (both score domains):\n")
print(as.data.frame(s2), row.names = FALSE)

cat("\nDONE\n")
