# paper: the manuscript and everything it is built from

The submission to *Bioinformatics* (Application Note) and the material that
reproduces it. Paths in Supplementary Section S5 are relative to this directory, so a
file named there cannot be moved without editing `supplementary.Rmd` alongside it.

| Path | Contents |
|---|---|
| `application_note.Rmd` | The manuscript. Renders to `application_note.pdf`, which is git-ignored and rebuilt on demand. |
| `supplementary.Rmd` | Supplementary Sections S1–S5, including the runtime measurements (Tables S1–S2) and the reproduction manifest (Table S4) that maps every manuscript item to the script that builds it. |
| `cover_letter.md` | Cover letter to the editor. |
| `references.bib`, `bioinformatics.csl` | Bibliography and the journal's citation style. |
| `figures/` | Every figure of the manuscript, as PDF for LaTeX and PNG for the web, plus the two TikZ sources that draw panel A and stitch Figure 1 together. |
| `scripts/` | The scripts that build the figures, the runtime tables (`make_s_runtime.R`) and the specificity table (`make_tau_table.R`); `figure1_calls.R`, which holds the analysis of Figure 1 panels B to G and is both sourced by `make_figure2.R` and printed verbatim in Supplementary Section S5; `make_tiffs.sh`, which rasterizes the submission figures into `submission/`, `make_oup_tex.R`, which re-expresses the manuscript in the journal's own LaTeX class, `make_docx.R`, which renders all three submitted documents as Word files, and `_data.R`, which resolves the 20 MB score table (local copy, else cache, else the Zenodo record). Run from the repository root: `Rscript paper/scripts/make_figure2.R`. |
| `supplementary/` | Data files printed in the supplement: `per_modality_tau.csv` (`scripts/make_tau_table.R`) and `runtime_steps.csv`, `runtime_scaling.csv`, `runtime_environment.csv` (`scripts/make_s_runtime.R`). |
| `poster/` | The ESHG poster: TeX source, its plots, and a README describing how to rebuild it. Self-contained. |
| `zenodo/` | Archiving the software and the test data at a DOI. Start at `zenodo/INDEX.md`. |

The design document behind the package, which is also the reference for the
`(per, across)` terminology used throughout the code, has moved to
`support/admin/package_concept.md`.

Also on disk but deliberately git-ignored, so they never reach the public repository
or the Zenodo snapshot: the rendered PDFs, `style_analysis/` (the corpus study behind
the writing style), `zenodo/dist/` (the assembled upload bundle), `submission/` (the
1200 dpi TIFFs and low-resolution review copies the journal asks for, rebuilt by
`scripts/make_tiffs.sh`), `application_note_oup.tex` with `references_oup.bib` (the
journal-formatted LaTeX submission, rebuilt by `scripts/make_oup_tex.R`), the three
`.docx` (rebuilt by `scripts/make_docx.R`) and `.env` (the AlphaGenome API key read
by `scripts/generate_bcl11a_scores.py`).
