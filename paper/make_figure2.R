# Build Figure 2 (BCL11A case study) for the application note.
# Same six analyses as notebooks/exploration_pipeline.Rmd / paper/poster/make_plots.R,
# re-rendered at publication size and composed as a 6-panel figure (A-F).
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages({ library(ggplot2); library(dplyr); library(patchwork) })

csv <- "inst/extdata/bcl11a_rs1427407_scores.csv"
obj <- suppressMessages(av_import_csv(csv))

# The boxplot panels flip the axes (score becomes y), so any blanket discrete
# scale clobbers a continuous axis. Each plot already labels its own category
# axis (with n), and the long tissue names fit at this panel width, so no
# truncation scale is added here.
short_disc <- list()
compact <- theme(
  plot.title    = element_blank(),
  plot.subtitle = element_blank(),
  plot.caption  = element_blank(),
  axis.title    = element_text(size = 8.5),
  axis.text     = element_text(size = 7.5),
  legend.title  = element_text(size = 7.5),
  legend.text   = element_text(size = 7),
  legend.key.size = unit(3.2, "mm"),
  legend.position = "bottom",
  plot.margin   = margin(4, 10, 4, 4)
)
fin <- function(p, legend = TRUE) {
  p <- suppressMessages(p + compact + short_disc)
  if (!legend) p <- p + theme(legend.position = "none")
  p
}

## A - Q1 modality enrichment
obj <- av_calc_enrichment(obj, group_by = "output_type")
pA <- fin(av_plot_enrichment(obj, style = "bar"))

## B - Q1 modality magnitude: absolute quantile score per modality. Direction
## (gain) is read from the raw-score direction summary (av_summarize
## direction_sign) in the text, not from this panel: the quantile score is
## unsigned, so this panel shows magnitude only.
pB <- fin(av_plot_distribution(obj, style = "boxplots", group_by = "output_type",
                               abs_score = TRUE, orientation = "horizontal"), legend = FALSE) +
  ggplot2::coord_flip(ylim = c(0, 1))  # bounded [0,1] quantile range, drop axis overhang

## C,D - Q2 lineage
SIG <- c("CHIP_HISTONE", "CAGE", "ATAC", "CHIP_TF", "DNASE")
sig <- av_calc_specificity(av_subset(obj, output_type %in% SIG),
                           per = "output_type", across = "biosample_name", metric = "both")
pC <- fin(av_plot_specificity(sig, style = "tau", across = "biosample_name"), legend = FALSE)
dnq <- av_calc_specificity(av_subset(obj, output_type == "DNASE"),
                           across = "biosample_name", per = "variant_id", metric = "both")
dnq <- av_summarize(dnq, group_by = "biosample_name")
dq  <- dnq$stats$summary[["biosample_name"]]; dq <- dq[order(-dq$median_score), ]
pD <- fin(av_plot_distribution(dnq, style = "boxplots", group_by = "biosample_name",
                               filter_groups = head(dq$biosample_name, 10),
                               abs_score = TRUE, orientation = "horizontal"), legend = FALSE) +
  ggplot2::coord_flip(ylim = c(0.6, 1))  # DNase biosamples cluster near 1; zoom in for dynamic range

## E - Q3 transcription factors
tf  <- av_summarize(av_subset(obj, output_type == "CHIP_TF"), group_by = "transcription_factor")
tfb <- tf$stats$summary[["transcription_factor"]]; tfb <- tfb[order(-tfb$median_score), ]
pE <- fin(av_plot_distribution(tf, style = "boxplots", group_by = "transcription_factor",
                               filter_groups = head(tfb$transcription_factor, 10),
                               abs_score = TRUE, orientation = "horizontal"), legend = FALSE) +
  ggplot2::coord_flip(ylim = c(0.6, 1))  # match panel D: top TFs cluster near 1, zoom in for dynamic range

## F - Q4 target gene
hema_rx <- "blood|lymph|B cell|T cell|monocyt|macrophag|erythro|myelo|leukem|lymphoblast|dendritic|mast|eosinophil|basophil|neutrophil|megakaryo|hematopoiet|mononuclear|reticulocyte|GM1|HG0|K562|Karpas|THP|marrow|killer|thymocyte|HL-60|OCI|Jurkat|Langerhans|progenitor"
HEMA <- unique(obj$data$biosample_name[grepl(hema_rx, obj$data$biosample_name, ignore.case = TRUE)])
gen <- av_subset(obj, output_type == "RNA_SEQ" & biosample_name %in% HEMA)
gen <- av_calc_specificity(gen, per = "biosample_name", across = "gene_name", metric = "both")
pF <- fin(av_plot_specificity(gen, style = "top_element", across = "gene_name", top_n = 10), legend = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.72)))  # room for the end-of-bar count labels (widest: BCL11A "14 (41.2%)")

fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold"))

outpdf <- "paper/figures/figure2_bcl11a_case_study.pdf"
outpng <- "paper/figures/figure2_bcl11a_case_study.png"
ggsave(outpdf, fig, device = cairo_pdf, width = 7.4, height = 8.6, units = "in")
ggsave(outpng, fig, width = 7.4, height = 8.6, units = "in", dpi = 150)
message("wrote ", outpdf, " and ", outpng)
