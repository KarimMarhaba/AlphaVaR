# Build the motivation figure for the application note: a raw AlphaGenome output
# is a large, unstructured table. Two panels from the shipped BCL11A data:
# (A) an excerpt of the raw long-format CSV; (B) track counts per modality.
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages({
  library(ggplot2); library(dplyr); library(patchwork)
  library(grid); library(gridExtra)
})

csv <- "inst/extdata/bcl11a_rs1427407_scores.csv"
obj <- suppressMessages(av_import_csv(csv))
d   <- obj$data
n_rows <- nrow(d); n_cols <- ncol(d)

## A - a real excerpt of the output CSV: all 25 columns. Rows are gene-expression
## (RNA_SEQ) tracks that carry a GTEx tissue, one per distinct gene, so nearly
## every field holds content; only the junction/TF/histone columns (which belong
## to other modalities) stay blank. Values are the actual file contents (long
## strings truncated with an ellipsis), not a curated selection of columns.
isf <- function(x) !(is.na(x) | trimws(as.character(x)) %in% c("", "."))
ex <- d |>
  filter(output_type == "RNA_SEQ", isf(gtex_tissue)) |>
  distinct(gene_name, .keep_all = TRUE) |>
  slice_head(n = 10)
ex <- as.data.frame(ex)[, names(d)]                    # all 25 columns, original file order
ex$raw_score      <- sprintf("%.3f", suppressWarnings(as.numeric(ex$raw_score)))
ex$quantile_score <- sprintf("%.3f", suppressWarnings(as.numeric(ex$quantile_score)))
trunccell <- function(x, n = 7) {
  x <- as.character(x); x[is.na(x)] <- ""
  ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
}
disp <- as.data.frame(lapply(ex, trunccell), check.names = FALSE, stringsAsFactors = FALSE)
disp[nrow(disp) + 1, ] <- "⋮"                     # trailing row: 71,420 rows in the full file
cols <- names(disp)
nr <- nrow(disp)
M <- as.matrix(disp)
celldf <- expand.grid(cj = seq_along(cols), ri = seq_len(nr))
celldf$val <- M[cbind(celldf$ri, celldf$cj)]
celldf$val[is.na(celldf$val)] <- ""
celldf$y <- nr - celldf$ri + 1                    # row 1 at the top
hdr <- data.frame(cj = seq_along(cols), label = cols)

# render as a data grid: narrow cells with full column names stood vertical above
# them (in-plot text so their placement does not fight the panel margins).
pA <- ggplot() +
  geom_tile(data = celldf, aes(cj, y), fill = "white", color = "grey82",
            linewidth = 0.15) +
  geom_text(data = celldf, aes(cj, y, label = val), family = "mono", size = 1.45,
            hjust = 0, nudge_x = -0.46, color = "grey15") +
  geom_text(data = hdr, aes(cj, nr + 0.8, label = label), angle = 90, hjust = 0,
            vjust = 0.5, family = "mono", size = 1.45, fontface = "bold",
            color = "grey25") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0.4, nr + 9)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 4, r = 6, b = 3, l = 4))

# Bold label strip used above each panel (avoids tag/title overlap on the table).
lab <- function(txt) ggplot() +
  annotate("text", x = 0, y = 0.9, label = txt, hjust = 0, vjust = 1,
           fontface = "bold", size = 3.3) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void()

## B - data volume: tracks per modality
vol <- d |>
  count(output_type, name = "tracks") |>
  mutate(output_type = gsub("_", " ", as.character(output_type))) |>
  arrange(tracks)
vol$output_type <- factor(vol$output_type, levels = vol$output_type)
pB <- ggplot(vol, aes(tracks, output_type)) +
  geom_col(fill = "#004899") +
  geom_text(aes(label = formatC(tracks, big.mark = ",", format = "d")),
            hjust = -0.1, size = 2.5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.24))) +
  labs(x = "number of tracks", y = NULL) +
  av_theme_alpha(base_size = 9) +
  theme(axis.title = element_text(size = 8.5), axis.text = element_text(size = 7.5))

fig <- lab(sprintf("A   One AlphaGenome output: %s rows x %d columns, no built-in ranking",
                   formatC(n_rows, big.mark = ",", format = "d"), n_cols)) /
  wrap_elements(full = pA) /                       # free element: span the full width, not aligned to panel B's inset
  lab("B   Tracks per modality") /
  pB +
  plot_layout(heights = c(0.06, 0.52, 0.05, 0.37))

outpdf <- "paper/figures/figure_intro_problem.pdf"
outpng <- "paper/figures/figure_intro_problem.png"
ggsave(outpdf, fig, device = cairo_pdf, width = 7.4, height = 5.6, units = "in")
ggsave(outpng, fig, width = 7.4, height = 5.6, units = "in", dpi = 150)
message("wrote ", outpdf, " and ", outpng)

## Placeholder version for the manuscript while the panel-A visualisation is
## being decided: panel A is replaced by a box, panel B (tracks per modality) kept.
ph_box <- ggplot() +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
           fill = "grey96", color = "grey55", linewidth = 0.5, linetype = "22") +
  annotate("text", x = 0.5, y = 0.5,
           label = "Panel A: raw-output visualisation — placeholder (under decision)",
           fontface = "italic", size = 3.3, color = "grey35") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void()
fig_ph <- lab("A   One AlphaGenome output (visualisation under decision)") /
  ph_box /
  lab("B   Tracks per modality") /
  pB +
  plot_layout(heights = c(0.08, 0.28, 0.08, 0.56))
ggsave("paper/figures/figure_intro_placeholder.pdf", fig_ph, device = cairo_pdf,
       width = 7.0, height = 3.9, units = "in")
ggsave("paper/figures/figure_intro_placeholder.png", fig_ph,
       width = 7.0, height = 3.9, units = "in", dpi = 150)
message("wrote figure_intro_placeholder.pdf")
