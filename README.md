
# AlphaVaR

**AlphaVaR** provides a robust statistical framework to analyze variant
effect scores derived from AlphaGenome. It bridges the gap between raw
deep learning scores and biological insight.

The package covers the full workflow from raw scores to biological
answers: import & QC, exploratory scoping, a **statistical engine** in
which each function answers one clearly formulated question, and outputs
(plots, an HTML/PDF report, an interactive Shiny app).

## Workflow Overview

<figure>
<img src="paper/figures/figure1_overview.png"
alt="AlphaVaR workflow: an AlphaGenome CSV is imported and QC’d, optionally scoped or subset, then passed through a statistical engine in which each calculation function answers one general question; the results feed plots, reports and a Shiny app." />
<figcaption aria-hidden="true">AlphaVaR workflow: an AlphaGenome CSV is
imported and QC’d, optionally scoped or subset, then passed through a
statistical engine in which each calculation function answers one
general question; the results feed plots, reports and a Shiny
app.</figcaption>
</figure>

The figure is built around the central `AlphaVarSet` object:

- **Input.** An AlphaGenome export is a table of **25 columns: 23
  metadata columns** (variant, locus, modality, tissue, transcription factor,
  histone mark, gene, …) **plus 2 effect scores** (`raw_score` for
  magnitude and direction, `quantile_score` for statistical rarity).
- **Ingest & QC.** `av_import_csv()` turns that table into the central
  `AlphaVarSet` object; `av_qc_summary()` / `av_qc_breakdown()` give a
  first overview.
- **Explore & scope.** Data operations (`av_subset()`, `av_get_top()`,
  `av_as_subsets()`, …) decide *which* slice you ask about. They reshape
  the object and reset cached statistics, so the engine can be re-run on
  the new scope.
- **Statistical engine.** Every calculation function answers one general
  question over a chosen variable — *where does the effect stand out?*
  (`av_calc_enrichment()`, `av_compare_*()`), *how specific is it?*
  (`av_calc_specificity()`), *which variant is the likely causal
  driver?* (`av_score_evidence()`). Each card is marked by what it
  returns: a test (p-value), a descriptor, a set, or an index.
- **Output.** Plots, an HTML/PDF report, or the interactive Shiny app
  render from the object’s current state.

**One engine, any variable:** the same tests and metrics answer every
question — you pick the `per` and `across` variables from the 23
metadata columns. The `AlphaVarSet` object is the single source of
truth: analysis functions read it, write their results back into it, and
the outputs render from it.

## Installation

You can install the development version directly from GitHub. Because
`AlphaVaR` depends on Bioconductor packages, dependencies will be
handled automatically via the `Remotes` field.

``` r
# install.packages("devtools")
devtools::install_github("KarimMarhaba/AlphaVaR", dependencies = TRUE)
```

**Note:** Ensure you have configured your GitHub Personal Access Token
(PAT) if this is a private repository.

## Quick Start

``` r
library(AlphaVaR)

# 1. Import Data
av_set <- av_import_csv("path/to/your_scores.csv")

# 2. Run Analysis Pipeline
av_set <- av_set %>%
  av_calc_enrichment() %>%
  av_annotate_genes(txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene")

# 3. Create Report
av_create_report(av_set, output_file = "Analysis_Report.html")
```

For more details, see
`vignette("workflow_tutorial", package = "AlphaVaR")`.
