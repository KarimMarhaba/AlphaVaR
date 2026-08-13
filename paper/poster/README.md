# Poster

Conference poster for AlphaVaR. **Landscape, 160 x 90 cm (16:9), single page.**
Submission file: **`Marhaba_3442.pdf`** (presenter + control number, no special characters).

There is a single poster source, `Marhaba_3442.tex`; it builds directly to
`Marhaba_3442.pdf`.

## Build

```sh
cd paper/poster
Rscript ../../paper/poster/make_plots.R   # regenerate the figures from the shipped BCL11A data
pdflatex Marhaba_3442.tex                  # -> Marhaba_3442.pdf
```

`make_plots.R` is run from the repository root (it writes to `paper/poster/plots/`); from
elsewhere call it as `Rscript paper/poster/make_plots.R`.

- `make_plots.R` produces `plots/*.pdf` (cairo_pdf, dark text for poster legibility) from the
  BCL11A score table, resolved through `paper/scripts/_data.R` (local copy, else the Zenodo deposit).
- `Marhaba_3442.tex` lays out the page (LaTeX `picture` environment, Helvetica via `helvet`)
  and embeds the figures below.

## Embedded assets

| File | Where |
|---|---|
| `../figures/figure1_overview.pdf` | Section 2 workflow schema |
| `plots/plot_modality_gain.pdf`, `plots/plot_modality.pdf` | Q1 modality gain + enrichment |
| `plots/plot_tissue_tau.pdf`, `plots/plot_tissue.pdf` | Q2 per-modality Tau + DNase tissue ranking |
| `plots/plot_tf.pdf` | Q3 transcription-factor ranking |
| `plots/plot_gene.pdf` | Q4 target gene (BCL11A) |
| `umr_logo.pdf` | Header logo |
| `qr_github.png` | Header QR to the GitHub repo |

`plots/plot_intro_volume.pdf` and `plots/rawtable.tex` are also generated but not embedded in
the current layout (kept as alternatives).

The QR (`qr_github.png`) encodes `https://github.com/KarimMarhaba/AlphaVaR`. Re-generate it
with any QR tool, e.g. the R `qrcode` package:
`qrcode::qr_code("https://github.com/KarimMarhaba/AlphaVaR") |> qrcode::generate_svg(...)`.

## Branding (Philipps-University Marburg corporate design)

- Colour: Marburg primary blue **#004899** (`brandBlue`).
- Logo: official Marburg logo as `umr_logo.pdf`.
- Style: white cards, numbered headings with a blue rule, blue accents; logo + QR top-right.
- Font: Helvetica (Nimbus Sans), the conference-safe standard substitute for the CD font Noto.

## Content sources

- Title and framing: the submitted ESHG abstract (`paper/Abstract_ESHG_KM_AlphaVaR-1.pdf`).
- BCL11A / rs1427407 walkthrough: `notebooks/exploration_pipeline.Rmd` (authoritative live run).
- Package framing (Introduction / How it works / Conclusion): the real R API in `R/`.
