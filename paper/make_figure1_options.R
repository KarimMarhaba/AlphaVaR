# Build the 3-plot decision PDF for the introductory figure. Only the three
# candidate plots, each with one descriptive sentence (nothing else):
#   A - raw output as a wide table   (the figure already rendered by make_figure_intro.R)
#   B - ungrouped score distribution across all tracks
#   C - flow / alluvial across modality and biosample type  (recovered av_plot_flow)
# Each page saved as its own PDF; combined with pdfunite in the shell.

source("paper/make_figure_intro.R")     # -> obj, d, fig (raw-table excerpt); (re)generates intro figures
suppressMessages(library(ggalluvial))
source("paper/av_plot_flow.R")          # recovered original av_plot_flow()

# one-sentence description strip placed under each plot
cap <- function(txt) ggplot() +
  annotate("text", x = 0, y = 1, label = txt, hjust = 0, vjust = 1,
           size = 3.1, color = "grey20") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  coord_cartesian(clip = "off") + theme_void() + theme(plot.margin = margin(2, 4, 2, 4))

# Rasterise a plot into a right-sized single-page PDF. The 14-column flow draws
# ~71k ribbons as vector paths (65 MB as vector); rendering it to a raster keeps
# the decision PDF small while labels stay legible at this dpi.
save_raster_pdf <- function(plot, pdf_path, width, height, dpi = 150) {
  png_path <- sub("\\.pdf$", "_ras.png", pdf_path)
  ggsave(png_path, plot, device = ragg::agg_png, width = width, height = height,
         units = "in", dpi = dpi)
  img <- png::readPNG(png_path)
  grDevices::cairo_pdf(pdf_path, width = width, height = height)
  grid::grid.raster(img, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"))
  grDevices::dev.off()
  file.remove(png_path)
}

## A - raw output as a table: the 25-column excerpt only (no per-modality panel)
descA <- "The raw output as it arrives: 71,420 rows across 25 columns for a single variant, with no built-in ranking or structure."
labA <- lab(sprintf("One AlphaGenome output: %s rows x %d columns, no built-in ranking",
                    formatC(n_rows, big.mark = ",", format = "d"), n_cols))
pageA <- labA / wrap_elements(full = pA) / cap(descA) + plot_layout(heights = c(0.06, 1, 0.05))
ggsave("paper/figures/opt_A.pdf", pageA, device = cairo_pdf, width = 7.6, height = 4.8, units = "in")

## B - ungrouped score distribution
pScore <- ggplot(d, aes(quantile_score)) +
  geom_histogram(bins = 70, fill = "#004899", color = "white", linewidth = 0.08) +
  geom_vline(xintercept = c(-0.95, 0.95), linetype = "dashed",
             color = "#E74C3C", linewidth = 0.5) +
  scale_x_continuous(breaks = seq(-1, 1, 0.5)) +
  scale_y_continuous(labels = function(x) formatC(x, big.mark = ",", format = "d")) +
  labs(x = "quantile score (genome-wide rarity, signed)", y = "number of tracks") +
  av_theme_alpha(base_size = 11)
descB <- "The distribution of all 71,420 track scores: most sit near zero and only ~1.4% pass the top-5% rarity threshold (dashed lines)."
pageB <- pScore / cap(descB) + plot_layout(heights = c(1, 0.07))
ggsave("paper/figures/opt_B.pdf", pageB, device = cairo_pdf, width = 7.6, height = 5.2, units = "in")

## C - flow / alluvial over ALL usable columns: exactly the original axes = "all"
## view (auto-selects the 14 categorical columns; node_style = "label" keeps the
## many-column flow legible; drop_na = FALSE so NA becomes a "(missing)" stratum).
pFlow <- av_plot_flow(obj, axes = "all", color_by = "score")
descC <- "A flow diagram connecting all 14 usable metadata columns of the raw output: every categorical field becomes an axis, exposing the tangled multi-way structure."
pageC <- pFlow / cap(descC) + plot_layout(heights = c(1, 0.03))
save_raster_pdf(pageC, "paper/figures/opt_C.pdf", width = 26.0, height = 15.0, dpi = 150)

# combine into the 3-page decision PDF (one plot + one sentence per page), then
# drop the per-page intermediates
optpdfs <- c("paper/figures/opt_A.pdf", "paper/figures/opt_B.pdf", "paper/figures/opt_C.pdf")
system2("pdfunite", c(optpdfs, "paper/figure1_intro_options.pdf"))
file.remove(optpdfs)
message("wrote paper/figure1_intro_options.pdf")
