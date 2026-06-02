# Focused re-analysis: restrict to chromatin-modality tracks before
# computing enrichment. Demonstrates that the regulatory signature is
# recovered cleanly once cross-modality dilution is removed.
#
#   Rscript paper/run_pipeline_focused.R

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(".", quiet = TRUE)
  } else {
    library(AlphaVaR)
  }
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

CSV <- "inst/extdata/bcl11a_rs1427407_scores.csv"
obj <- av_import_csv(CSV)

cat("=== Modality composition of full dataset ===\n")
print(table(obj$data$output_type))

cat("\n=== Filter to chromatin modalities only (ATAC / DNASE / CHIP_TF /",
    "CHIP_HISTONE / CONTACT_MAPS / PROCAP) ===\n")
chromatin_modalities <- c("ATAC", "DNASE", "CHIP_TF", "CHIP_HISTONE",
                          "CONTACT_MAPS", "PROCAP")
obj_chr <- av_subset(obj, modality %in% chromatin_modalities,
                     .description = "Chromatin modalities only")
cat("  rows after filter:", nrow(obj_chr$data), "\n")
print(table(obj_chr$data$output_type))

cat("\n=== Enrichment by biosample_name (chromatin only) ===\n")
obj_chr <- av_calc_enrichment(obj_chr, group_by = "biosample_name")
fisher <- obj_chr$stats$comparisons[["enrichment"]]$fisher_tidy

cat("Top 20 biosamples by -log10(p_adj):\n")
print(utils::head(fisher[order(-fisher$neg_log10_fdr), ], 20))

cat("\nK562 specifically:\n")
print(fisher[fisher$group == "K562", ])
cat("erythroblast specifically:\n")
print(fisher[fisher$group == "erythroblast", ])

# Now look at K562 vs others by modality
cat("\n=== K562 hit rate by modality ===\n")
sc <- AlphaVaR:::get_sc(obj_chr)
k562_breakdown <- obj_chr$data |>
  dplyr::group_by(modality) |>
  dplyr::summarise(
    n_total   = dplyr::n(),
    n_k562    = sum(biosample_name == "K562", na.rm = TRUE),
    k562_hits = sum(biosample_name == "K562" & abs(.data[[sc]]) >= 0.5,
                    na.rm = TRUE),
    .groups   = "drop"
  ) |>
  dplyr::mutate(k562_hit_rate = ifelse(n_k562 > 0, k562_hits / n_k562, NA))
print(as.data.frame(k562_breakdown))

# Save focused processed object
saveRDS(obj_chr, "paper/figures/bcl11a_processed_chromatin.rds")
cat("\nSaved chromatin-focused object to paper/figures/bcl11a_processed_chromatin.rds\n")

# Re-render Figure 2 panel B with the focused enrichment for comparison
obj_chr <- av_calc_enrichment(obj_chr, group_by = "biosample_name")
p_tissue_focused <- av_plot_enrichment(obj_chr, style = "bar")
ggsave("paper/figures/panel_b_tissue_focused.pdf",
       plot = p_tissue_focused, width = 7, height = 6, device = cairo_pdf)
cat("Saved focused tissue plot to paper/figures/panel_b_tissue_focused.pdf\n")
