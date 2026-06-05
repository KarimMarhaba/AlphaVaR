# Generate the real poster figures from the shipped BCL11A data.
# Output: paper/poster/plots/*.pdf  (cairo_pdf, standard sans font) and rawtable.tex
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages({
  library(ggplot2)
  library(dplyr)
})

outdir <- "paper/poster/plots"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
csv <- "inst/extdata/bcl11a_rs1427407_scores.csv"

obj <- suppressMessages(av_import_csv(csv))

# Larger, poster-legible text on top of the package theme.
big <- theme(
  plot.title    = element_text(size = 26, face = "bold"),
  plot.subtitle = element_text(size = 18),
  axis.title    = element_text(size = 22),
  axis.text     = element_text(size = 20),
  legend.title  = element_text(size = 20),
  legend.text   = element_text(size = 18),
  legend.position = "bottom"
)
sv <- function(p, file, w = 9, h = 6, keep_title = FALSE) {
  if (!keep_title) p <- p + labs(title = NULL, subtitle = NULL)
  ggsave(file.path(outdir, file), p + big, device = cairo_pdf,
         width = w, height = h, units = "in")
  message("wrote ", file)
}

## --- Intro: data volume (real track counts per modality) -----------------
vol <- obj$data |>
  count(output_type, name = "tracks") |>
  mutate(output_type = gsub("_", " ", as.character(output_type))) |>
  arrange(tracks)
vol$output_type <- factor(vol$output_type, levels = vol$output_type)
p_vol <- ggplot(vol, aes(tracks, output_type)) +
  geom_col(fill = "#004899") +
  geom_text(aes(label = formatC(tracks, big.mark = ",", format = "d")),
            hjust = -0.1, size = 6) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "One variant, thousands of tracks",
       x = "number of tracks", y = NULL) +
  av_theme_alpha(base_size = 20)
sv(p_vol, "plot_intro_volume.pdf", w = 9, h = 6, keep_title = TRUE)

## --- 1 Modality: bidirectional enrichment --------------------------------
obj <- av_calc_enrichment(obj, group_by = "output_type")
p_mod <- av_plot_enrichment(obj, style = "bar", top_n = 11)
sv(p_mod, "plot_modality.pdf", w = 9, h = 6)

## --- 2 Tissue: conditioned on DNase (the element-defining assay) ----------
dn <- av_subset(obj, output_type == "DNASE")
topT <- dn$data |>
  group_by(biosample_name) |>
  summarise(m = median(abs(quantile_score), na.rm = TRUE), .groups = "drop") |>
  arrange(desc(m)) |> slice_head(n = 12) |> pull(biosample_name) |> as.character()
dn12 <- av_subset(dn, biosample_name %in% topT)
p_tis <- av_plot_distribution(dn12, style = "boxplots", group_by = "biosample_name",
                              abs_score = TRUE, orientation = "horizontal")
sv(p_tis, "plot_tissue.pdf", w = 9, h = 7)

## --- 3 Transcription factors: K562 ChIP-seq drill-down --------------------
tf <- av_subset(obj, output_type == "CHIP_TF" & biosample_name == "K562")
topTF <- tf$data |>
  filter(!is.na(transcription_factor)) |>
  group_by(transcription_factor) |>
  summarise(m = median(abs(quantile_score), na.rm = TRUE), .groups = "drop") |>
  arrange(desc(m)) |> slice_head(n = 12) |> pull(transcription_factor) |> as.character()
tf12 <- av_subset(tf, transcription_factor %in% topTF)
p_tf <- av_plot_distribution(tf12, style = "boxplots", group_by = "transcription_factor",
                             abs_score = TRUE, orientation = "horizontal")
sv(p_tf, "plot_tf.pdf", w = 9, h = 7)

## --- 4 Target gene: evidence-based prioritization -------------------------
gene_ok <- tryCatch({
  obj <- av_summarize_regulatory_impact(obj)
  obj <- av_calc_specificity(obj)
  obj <- av_annotate_genes(obj)
  obj <- av_score_evidence(obj, method = "data_driven")
  print(obj$stats$summary[["variant_id"]][, c("variant_id", "target_gene",
        "evidence_tier", "distance_to_tss", "alphavar_index")])
  p_gene <- av_plot_index(obj, top_n = 8)
  sv(p_gene, "plot_gene.pdf", w = 9, h = 6)
  p_loc <- av_plot_locus(obj, gene_name = "BCL11A")
  sv(p_loc, "plot_locus.pdf", w = 9, h = 6)
  TRUE
}, error = function(e) { message("GENE STEP FAILED: ", conditionMessage(e)); FALSE })

## --- Problem: raw-table excerpt as a LaTeX tabular snippet -----------------
pick <- obj$data |>
  mutate(reg = dplyr::coalesce(as.character(transcription_factor),
                               as.character(histone_mark), "")) |>
  group_by(output_type) |> slice_head(n = 2) |> ungroup() |>
  filter(output_type %in% c("CHIP_TF", "ATAC", "DNASE", "CHIP_HISTONE")) |>
  slice_head(n = 8) |>
  transmute(
    modality = gsub("_", " ", as.character(output_type)),
    biosample = substr(as.character(biosample_name), 1, 20),
    regulator = substr(reg, 1, 12),
    raw = sprintf("%.2f", raw_score),
    quantile = sprintf("%.3f", quantile_score)
  )
lines <- c(
  "\\begin{tabular}{lllrr}",
  "\\textbf{modality} & \\textbf{biosample} & \\textbf{regulator} & \\textbf{raw} & \\textbf{quantile}\\\\[1mm]",
  apply(pick, 1, function(r) paste(paste(r, collapse = " & "), "\\\\")),
  "\\multicolumn{5}{l}{\\itshape ... 71{,}420 rows in total}",
  "\\end{tabular}"
)
writeLines(lines, file.path(outdir, "rawtable.tex"))
message("wrote rawtable.tex; gene_ok=", gene_ok)
