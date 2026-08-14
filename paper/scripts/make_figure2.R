# Build the case-study block of Figure 1 (BCL11A) for the application note.
# Same six analyses as notebooks/exploration_pipeline.Rmd / paper/poster/make_plots.R,
# re-rendered at publication size. The panels are lettered B-G because panel A of
# Figure 1 is the workflow schematic (figures/figure1_overview.tex); the two are
# stitched into one figure by figures/figure1_workflow_case.tex.
# The grid is 2 columns x 3 rows. Three columns fits the page budget too, but at
# 3 in per panel the long biosample and factor names crowd the plot area; two
# columns buys each panel 4.5 in of width and pays for it in row height, which
# ten horizontal boxes tolerate far better than a squeezed category axis.
#
# The analysis is in figure1_calls.R, which this file sources and Supplementary
# Section S5 prints. Only the drawing of the panels is below.
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages({ library(ggplot2); library(dplyr); library(patchwork) })

source("paper/scripts/_data.R")
csv <- bcl11a_scores()
source("paper/scripts/figure1_calls.R")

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

## B - Q1 modality enrichment. The legend sits inside the panel: at three columns
## per row a bottom legend would cost a full strip of figure height.
pA <- fin(av_plot_enrichment(obj, style = "bar")) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.06),
        legend.justification = c(1, 0), legend.direction = "vertical",
        legend.background = element_rect(fill = "white", colour = NA))

## B - Q1 modality magnitude: absolute quantile score per modality. Direction
## (gain) is read from the raw-score direction summary (av_summarize
## direction_sign) in the text, not from this panel: the quantile score is
## unsigned, so this panel shows magnitude only.
pB <- fin(av_plot_distribution(obj, style = "boxplots", group_by = "output_type",
                               abs_score = TRUE, orientation = "horizontal"), legend = FALSE) +
  ggplot2::coord_flip(ylim = c(0, 1))  # bounded [0,1] quantile range, drop axis overhang

## C,D - Q2 lineage.
# The default axis title names the variable Tau runs across; it overflows the panel
# at this width, and the caption already says the variable is the biosample.
pC <- fin(av_plot_specificity(sig, style = "tau", across = "biosample_name"), legend = FALSE) +
  labs(x = expression(paste("Specificity (", tau, ")")))
pD <- fin(av_plot_distribution(dnq, style = "boxplots", group_by = "biosample_name",
                               filter_groups = head(dq$biosample_name, 10),
                               abs_score = TRUE, orientation = "horizontal"), legend = FALSE) +
  ggplot2::coord_flip(ylim = c(0.6, 1))  # DNase biosamples cluster near 1; zoom in for dynamic range

## E - Q3 transcription factors
pE <- fin(av_plot_distribution(tf, style = "boxplots", group_by = "transcription_factor",
                               filter_groups = head(tfb$transcription_factor, 10),
                               abs_score = TRUE, orientation = "horizontal"), legend = FALSE) +
  ggplot2::coord_flip(ylim = c(0.6, 1))  # match panel D: top TFs cluster near 1, zoom in for dynamic range

## F - Q4 target gene
pF <- fin(av_plot_specificity(gen, style = "top_element", across = "gene_name", top_n = 10), legend = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.62)))  # room for the end-of-bar count labels (widest: BCL11A "14 (41.2%)")

fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  patchwork::plot_annotation(tag_levels = list(c("B", "C", "D", "E", "F", "G"))) &
  theme(plot.tag = element_text(size = 12, face = "bold"))

outpdf <- "paper/figures/figure2_bcl11a_case_study.pdf"
outpng <- "paper/figures/figure2_bcl11a_case_study.png"
ggsave(outpdf, fig, device = cairo_pdf, width = 9.0, height = 6.0, units = "in")
ggsave(outpng, fig, width = 9.0, height = 6.0, units = "in", dpi = 150)
message("wrote ", outpdf, " and ", outpng)
