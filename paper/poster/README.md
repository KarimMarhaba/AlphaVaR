# Poster

ESHG conference poster for AlphaVaR. Portrait, 90 x 150 cm, single page.
Submission file: **`Marhaba_3442.pdf`** (presenter + control number, no special characters).

## Build

```sh
cd paper/poster
Rscript make_plots.R        # regenerate the real figures from the shipped BCL11A data
pdflatex poster.tex         # build poster.pdf
cp poster.pdf Marhaba_3442.pdf
```

- `make_plots.R` produces `plots/*.pdf` (cairo_pdf, standard sans font) and
  `plots/rawtable.tex` from `inst/extdata/bcl11a_rs1427407_scores.csv`.
- `poster.tex` lays out the page (LaTeX `picture` environment, Helvetica via `helvet`,
  no special characters) and embeds those figures.

## Conference constraints (met)

- Portrait, single page, PDF, ~130 KB (well under 2 GB).
- Standard font (Nimbus Sans / Helvetica), embedded; no special characters.
- File name: presenter + control number, no special characters (`Marhaba_3442.pdf`).

## Figures (real, from the verified pipeline)

| File | Poster panel |
|---|---|
| `plots/plot_intro_volume.pdf` | Introduction: track counts per modality (data volume) |
| `plots/rawtable.tex` | Problem: excerpt of the raw AlphaGenome table |
| `plots/plot_modality.pdf` | Q1 modality enrichment |
| `plots/plot_tissue.pdf` | Q2 DNase-conditioned tissue ranking |
| `plots/plot_tf.pdf` | Q3 K562 transcription-factor ranking |
| `plots/plot_locus.pdf` | Q4 BCL11A locus (target gene) |

`plots/plot_gene.pdf` (AlphaVaR Index per allele) is generated as an alternative to the
locus panel but is not currently embedded.

## Branding (Philipps-University Marburg corporate design)

- Colour: Marburg primary blue **#004899** (`brandBlue`), taken from the official template
  theme (`UM_Wissenschaftsposter_2025-05-30`, accent1).
- Logo: official `UniMarburg_Philipp_Sonder_blau_CMYK_DE.pdf`, copied to `umr_logo.pdf`
  (from the `UM_Wissenschaftsposter_LaTeX_2026-04-13` template).
- Style: white background, numbered headings with a blue rule, blue accents, logo top-right
  (mirrors the official `umrposter` class, which itself needs tikz/noto/A0 and so is not
  used directly here).
- Font: Helvetica (Nimbus Sans). The CD font Noto is not installed in this TeX system;
  Helvetica is the conference-safe standard substitute. Install the `noto` package to match
  the CD font exactly.
- References are cited in the body as [1]-[5] and listed in section 6.

## Content sources

- Title and framing: the submitted ESHG abstract (`paper/Abstract_ESHG_KM_AlphaVaR-1.pdf`).
- Introduction / problem: `CLAUDE.md`.
- Application (rs1427407 / BCL11A): `paper/BCL11A/BCL11A_case_study.md` (verified live run).
- Workflow schema: the real R API (NAMESPACE / `R/`); the engine names the statistics per
  question rather than function names.

## Open / to provide

- Marburg branding (colour + logo) is applied. If a **Center for Human Genetics** or
  **ESHG** logo should also appear, drop the files in this folder and they can be added to
  the header; currently those institutions are named in text only.
- Optional: install the `noto` LaTeX package to switch the body font to the exact CD font.
- `poster_draft_v1.svg` is an early layout-only skeleton, superseded by `poster.tex`.
