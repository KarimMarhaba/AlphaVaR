# Panel A of the motivation figure: an excerpt of the raw AlphaGenome output,
# rendered as the table it is. Ten real rows, one per modality, so the sparsity
# of the annotation columns shows. Nine of the 25 columns fit at a legible size;
# the gap between the metadata block and the two score columns is marked with an
# ellipsis column carrying the number of columns left out.
suppressMessages({
  library(ggplot2); library(dplyr); library(patchwork)
})

source("R/90_utils.R")                       # av_theme_alpha()

source("paper/scripts/_data.R")
csv <- bcl11a_scores()
d   <- as_tibble(read.csv(csv, stringsAsFactors = FALSE))
n_rows <- nrow(d); n_cols <- ncol(d)

# Columns that are populated throughout, so the excerpt reads as a dense table
# rather than a sparse one; gene_name is kept because the target-gene call reads
# it. The two score columns are pinned to the right.
left_cols  <- c("variant_id", "scored_interval", "output_type", "Assay.title",
                "biosample_name", "biosample_type", "data_source", "gene_name")
score_cols <- c("raw_score", "quantile_score")
n_hidden   <- n_cols - length(left_cols) - length(score_cols)

# One row per modality, taken in file order, so every row is a verbatim record.
mods <- c("ATAC", "DNASE", "CHIP_TF", "CHIP_HISTONE", "CAGE", "RNA_SEQ",
          "SPLICE_JUNCTIONS", "SPLICE_SITE_USAGE", "CONTACT_MAPS", "PROCAP")
ex <- d |>
  filter(output_type %in% mods) |>
  group_by(output_type) |>
  slice_head(n = 1) |>
  ungroup() |>
  arrange(match(output_type, mods))

blank <- function(x) is.na(x) | trimws(as.character(x)) %in% c("", ".")
trunc_at <- function(x, n) {
  x <- as.character(x); x[blank(x)] <- ""
  ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
}

disp <- data.frame(
  variant_id      = trunc_at(ex$variant_id, 18),
  scored_interval = trunc_at(ex$scored_interval, 24),
  output_type     = trunc_at(ex$output_type, 18),
  Assay.title     = trunc_at(ex$Assay.title, 17),
  biosample_name  = trunc_at(ex$biosample_name, 22),
  biosample_type  = trunc_at(ex$biosample_type, 18),
  data_source     = trunc_at(ex$data_source, 11),
  gene_name       = trunc_at(ex$gene_name, 10),
  gap             = "…",
  raw_score       = sprintf("%.4f", ex$raw_score),
  quantile_score  = sprintf("%.4f", ex$quantile_score),
  stringsAsFactors = FALSE, check.names = FALSE
)

# "Assay title" carries a space in the file; read.csv turns it into a dot.
hdr_label <- c(sub("^Assay.title$", "Assay title", left_cols),
               sprintf("+%d more", n_hidden), score_cols)
is_score  <- c(rep(FALSE, length(left_cols)), FALSE, TRUE, TRUE)
is_gap    <- c(rep(FALSE, length(left_cols)), TRUE, FALSE, FALSE)

# Column widths follow the widest string they must hold, header included.
chw <- vapply(seq_along(disp), function(j)
  max(nchar(c(disp[[j]], hdr_label[j]))), numeric(1))
w  <- chw + 2.4                                   # cell padding, in character units
x1 <- cumsum(c(0, head(w, -1))); x2 <- x1 + w
xc <- (x1 + x2) / 2

nr <- nrow(disp) + 1L                             # + trailing continuation row
disp[nr, ] <- "⋮"

cells <- expand.grid(j = seq_along(disp), i = seq_len(nr))
cells$val   <- as.matrix(disp)[cbind(cells$i, cells$j)]
cells$x     <- x1[cells$j] + 1.0                  # left-aligned inside the cell
cells$xmin  <- x1[cells$j]; cells$xmax <- x2[cells$j]
cells$y     <- nr - cells$i + 1
cells$score <- is_score[cells$j]
cells$gap   <- is_gap[cells$j]
cells$mono  <- ifelse(cells$gap, "…", cells$val)

hdr <- data.frame(j = seq_along(disp), label = hdr_label,
                  xmin = x1, xmax = x2, x = x1 + 1.0,
                  score = is_score, gap = is_gap)

fill_of <- function(score, gap, i) {
  ifelse(gap, "grey96", ifelse(score, "#EAF0F8", ifelse(i %% 2 == 0, "grey98", "white")))
}
cells$fill <- fill_of(cells$score, cells$gap, cells$i)

hdr_y <- nr + 1

pA <- ggplot() +
  geom_rect(data = cells, aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5,
                              fill = fill), color = "grey86", linewidth = 0.12) +
  scale_fill_identity() +
  geom_text(data = subset(cells, !gap), aes(x, y, label = val),
            hjust = 0, family = "mono", size = 2.0, color = "grey12") +
  geom_text(data = subset(cells, gap & i <= nrow(disp) - 1), aes(xc[j], y, label = "…"),
            hjust = 0.5, family = "mono", size = 2.0, color = "grey55") +
  geom_rect(data = hdr, aes(xmin = xmin, xmax = xmax, ymin = hdr_y - 0.5, ymax = hdr_y + 0.5,
                            fill = ifelse(score, "#D6E2F0", "grey90")),
            color = "grey72", linewidth = 0.15) +
  geom_text(data = hdr, aes(x, hdr_y, label = label), hjust = 0, family = "mono",
            size = 2.0, fontface = "bold", color = "grey20") +
  scale_x_continuous(expand = expansion(mult = c(0.004, 0.012))) +
  scale_y_continuous(expand = expansion(add = c(0.35, 0.35))) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(2, 3, 2, 3))

lab <- function(txt) ggplot() +
  annotate("text", x = 0, y = 0.9, label = txt, hjust = 0, vjust = 1,
           fontface = "bold", size = 3.2) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void()

## B - data volume: tracks per modality (unchanged from the earlier figure)
vol <- d |>
  count(output_type, name = "tracks") |>
  mutate(output_type = gsub("_", " ", output_type)) |>
  arrange(tracks)
vol$output_type <- factor(vol$output_type, levels = vol$output_type)

pB <- ggplot(vol, aes(tracks, output_type)) +
  geom_col(fill = "#004899", width = 0.72) +
  geom_text(aes(label = formatC(tracks, big.mark = ",", format = "d")),
            hjust = -0.12, size = 2.3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = "number of tracks", y = NULL) +
  av_theme_alpha(base_size = 9) +
  theme(axis.title = element_text(size = 8), axis.text = element_text(size = 7.2),
        panel.grid.major.y = element_blank())

fig <- (lab(sprintf("A   One AlphaGenome output: %s rows x %d columns, no built-in ranking",
                    formatC(n_rows, big.mark = ",", format = "d"), n_cols)) /
        wrap_elements(full = pA) /
        lab("B   Tracks per modality") /
        pB) +
  plot_layout(heights = c(0.07, 0.50, 0.07, 0.36))

outpdf <- "paper/figures/figure1_intro.pdf"
outpng <- "paper/figures/figure1_intro.png"
ggsave(outpdf, fig, device = cairo_pdf, width = 8.6, height = 5.9, units = "in")
ggsave(outpng, fig, width = 8.6, height = 5.9, units = "in", dpi = 200)
message("wrote ", outpdf, " (", n_hidden, " columns hidden behind the ellipsis)")
