# Generate the real poster figures from the shipped BCL11A data.
# Mirrors notebooks/exploration_pipeline.Rmd (the authoritative BCL11A story):
# one analysis per question, each the one closest to the real biology.
# Output: paper/poster/plots/*.pdf (cairo_pdf, standard sans font) and rawtable.tex
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages({
  library(ggplot2)
  library(dplyr)
})

outdir <- "paper/poster/plots"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
source("paper/scripts/_data.R")
csv <- bcl11a_scores()
obj <- suppressMessages(av_import_csv(csv))

big <- theme(
  # dark high-contrast text; drop the grey method footnotes (subtitle/caption) as poster clutter.
  # axis.text stays at 20: larger squeezes the long category labels and squashes the panels.
  plot.title    = element_text(size = 26, face = "bold", colour = "grey10"),
  plot.subtitle = element_blank(),
  plot.caption  = element_blank(),
  axis.title    = element_text(size = 22, colour = "grey10"),
  axis.text     = element_text(size = 20, colour = "grey15"),
  legend.title  = element_text(size = 20, colour = "grey10"),
  legend.text   = element_text(size = 18, colour = "grey15"),
  legend.position = "bottom",
  plot.margin   = margin(6, 24, 6, 6)  # extra right margin so long axis titles are not clipped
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
  labs(title = "One variant, thousands of tracks", x = "number of tracks", y = NULL) +
  av_theme_alpha(base_size = 20)
sv(p_vol, "plot_intro_volume.pdf", w = 9, h = 4.2, keep_title = TRUE)

## --- Q1 Modality: enrichment at the top-5% rarity (package default) -------
obj <- av_calc_enrichment(obj, group_by = "output_type")
cat("Q1 enrichment (group, or, log2OR):\n")
.ft <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
print(.ft[.ft$group %in% c("ATAC", "CAGE", "CHIP_HISTONE", "SPLICE_JUNCTIONS"),
          c("group", "or", "log2OR", "p_adj")])
p_mod <- av_plot_enrichment(obj, style = "bar")
sv(p_mod, "plot_modality.pdf", w = 11, h = 7)  # Q1 two-up: taller so the 11 modality rows are not squashed
# Q1 magnitude per modality (direction_sign is +1 throughout: gain of function)
p_gain <- av_plot_distribution(obj, style = "boxplots", group_by = "output_type",
                               abs_score = TRUE, orientation = "horizontal")
sv(p_gain, "plot_modality_gain.pdf", w = 11, h = 7)  # Q1 two-up: taller so the 11 modality rows are not squashed

## --- Q2 Tissue: condition on DNase (the most tissue-specific channel) ------
# 3b rationale: among the enriched (signal) modalities, which is most
# tissue-concentrated? -> DNase. (Tau, not raw magnitude; the raw boxplot is
# confounded by skin/lines, so it is not used.)
SIG <- c("CHIP_HISTONE", "CAGE", "ATAC", "CHIP_TF", "DNASE")
sig_q <- av_subset(obj, output_type %in% SIG, .description = "signal modalities")
sig_q <- av_calc_specificity(sig_q, per = "output_type", across = "biosample_name", metric = "both")
cat("Q2 Tau per signal modality:\n")
print(sig_q$stats$specificity[["biosample_name"]][, c("output_type", "specificity", "top_element")])
p_tau <- av_plot_specificity(sig_q, style = "tau", across = "biosample_name")
sv(p_tau, "plot_tissue_tau.pdf", w = 11, h = 7)  # Q2 two-up: match Q1 panel height
# 3d (quantile): within DNase, blood-forming progenitors top the ranking.
dnq <- av_calc_specificity(av_subset(obj, output_type == "DNASE"),
                           across = "biosample_name", per = "variant_id", metric = "both")
dnq <- av_summarize(dnq, group_by = "biosample_name")
dq <- dnq$stats$summary[["biosample_name"]]; dq <- dq[order(-dq$median_score), ]
cat("Q2 top DNase tissues (quantile):\n"); print(head(dq$biosample_name, 4))
p_tis <- av_plot_distribution(dnq, style = "boxplots", group_by = "biosample_name",
                              filter_groups = head(dq$biosample_name, 8),
                              abs_score = TRUE, orientation = "horizontal")
sv(p_tis, "plot_tissue.pdf", w = 11, h = 7)  # Q2 two-up: same aspect as the Tau plot beside it

## --- Q3 Transcription factors: all CHIP_TF, descriptive ranking -----------
tf <- av_subset(obj, output_type == "CHIP_TF", .description = "CHIP_TF")
tf <- av_summarize(tf, group_by = "transcription_factor")
tfb <- tf$stats$summary[["transcription_factor"]]
tfb <- tfb[order(-tfb$median_score), ]
cat("Q3 top TFs:\n"); print(head(tfb[, c("transcription_factor", "median_score")], 6))
p_tf <- av_plot_distribution(tf, style = "boxplots", group_by = "transcription_factor",
                             filter_groups = head(tfb$transcription_factor, 8),
                             abs_score = TRUE, orientation = "horizontal")
sv(p_tf, "plot_tf.pdf", w = 11, h = 6)  # Q3 single + text beside

## --- Q4 Target gene: BCL11A tops hematopoietic tissues + evidence ---------
hema_rx <- "blood|lymph|B cell|T cell|monocyt|macrophag|erythro|myelo|leukem|lymphoblast|dendritic|mast|eosinophil|basophil|neutrophil|megakaryo|hematopoiet|mononuclear|reticulocyte|GM1|HG0|K562|Karpas|THP|marrow|killer|thymocyte|HL-60|OCI|Jurkat|Langerhans|progenitor"
HEMA <- unique(obj$data$biosample_name[grepl(hema_rx, obj$data$biosample_name, ignore.case = TRUE)])
gen <- av_subset(obj, output_type == "RNA_SEQ" & biosample_name %in% HEMA, .description = "RNA hema")
gen <- av_calc_specificity(gen, per = "biosample_name", across = "gene_name", metric = "both")
cat("Q4 top genes (tissues won), of", length(unique(as.character(gen$data$biosample_name))), "tissues:\n")
print(head(sort(table(gen$stats$specificity[["gene_name"]]$top_element), decreasing = TRUE), 4))
p_gene <- av_plot_specificity(gen, style = "top_element", across = "gene_name", top_n = 8)
sv(p_gene, "plot_gene.pdf", w = 11, h = 6)  # Q4 single + text beside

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
message("done")
