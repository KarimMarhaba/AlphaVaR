---
mode: agent
---
# TASK_06_MECHANISM: Pathway Enrichment & Motif Analysis

## 1. Context & Goal
To bridge the gap between deep learning scores and clinical phenotype (Neuropsychiatry), we need to identify the biological mechanisms disrupted by high-scoring variants. This involves two levels of analysis:
1.  **System Level:** Pathway Enrichment (GO/KEGG) of genes associated with high-scoring variants.
2.  **Molecular Level:** Transcription Factor (TF) Motif disruption analysis.

**Target Phase:** Phase 3: Mechanism Analysis.

## 2. Technical Requirements & Logic (The "How")

### A. Pathway Enrichment (`av_calc_pathway_enrichment`)
* **Objective:** Identify biological pathways enriched in the "Top N" high-impact genes.
* **Input:** `AlphaVarSet` (uses `obj$data$nearest_gene`).
* **Logic:**
    1.  **Filtering:** Select genes associated with variants having `abs(score) > threshold` (Foreground).
    2.  **Background:** Use all genes present in the dataset (Universe).
    3.  **Engine:** Use `clusterProfiler::enrichGO` or `enrichKEGG`. If `clusterProfiler` is too heavy, implement a `stats::fisher.test` using `msigdbr` gene sets.
    4.  **Correction:** Apply Benjamini-Hochberg (BH) FDR correction.
* **Output:** Store results in `obj$stats$mechanism$pathways` (tidy data frame: ID, Description, GeneRatio, p.adjust).

### B. Motif Disruption Analysis (`av_analyze_motifs`)
* **Objective:** Check if high-scoring variants break known TF binding sites.
* **Dependencies:** Use `motifmatchr` (Bioconductor) and `BSgenome.Hsapiens.UCSC.hg38`.
* **Logic:**
    1.  **Get Sequences:** Extract reference and alternate sequences for the variants using `BSgenome`.
    2.  **Scan:** Scan both sequences against the JASPAR database (via `TFBSTools`).
    3.  **Delta:** Calculate the score difference: $Delta = Score_{Ref} - Score_{Alt}$.
    4.  **Filter:** Keep matches where the motif is strongly disrupted (high delta).
* **Output:** Store results in `obj$stats$mechanism$motifs`.
* **Note:** Since this requires heavy dependencies, place this function in `R/14_mechanism.R` and use `requireNamespace()` to check for packages before running.

### C. Visualization (`av_plot_mechanism`)
* **Objective:** Visualize the biology.
* **Type:**
    1.  **Dotplot:** For pathways (Y-axis = Pathway, X-axis = GeneRatio, Color = p.adjust, Size = Count).
    2.  **Motif Logo (Optional):** If possible, wrap `ggseqlogo` or similar to show the disrupted motif.
* **Aesthetics:** Professional `ggplot2` theme.

## 3. Implementation Steps
1.  **Dependencies:** Add `clusterProfiler`, `org.Hs.eg.db`, `motifmatchr`, `BSgenome` to `Suggests` in `DESCRIPTION`.
2.  **Tests First:** Create `tests/testthat/test_mechanism.R`.
    * Mock a result frame for enrichment to test the plotting logic without needing the heavy DBs.
3.  **Implementation:**
    * Create `R/14_mechanism.R`.
    * Implement robust error handling: If `clusterProfiler` is missing, return a helpful error message asking the user to install it.

## 4. Success Criteria (Hard Proof of Work)
Refer to `@PROCEDURE.instructions.md`.
* [ ] **The "Internal Truth":** `obj$stats$mechanism$pathways` contains a tibble with significant GO terms (p.adjust < 0.05).
* [ ] **The "Visual Truth":** A Dotplot appears in Positron showing enriched terms (e.g., "neuron projection" or similar synthetic data).
* [ ] **The "Integrity Truth":** `devtools::check()` passes (Watch out for "Namespace" warnings with Suggests packages – use conditional imports!).

**Next Action:** Implement the pathway engine first, then the motif scanner. Update `@ARCHITECTURE.md`.

## 5. Strategic Implementation Hints
* **Dependency Management:** Since `clusterProfiler`, `BSgenome`, and `motifmatchr` are huge, put them in `Suggests` (not `Imports`). Wrap all logic in `if (!requireNamespace("pkg", quietly = TRUE))` blocks to prevent install-bloat.
* **Mocking Tests:** Do NOT run real pathway/motif analysis in unit tests (too slow/needs internet). Instead, create **synthetic mock results** (manually built dataframes) to test the plotting functions.
* **JASPAR:** For motif scanning, default to the `JASPAR2020` (or newer) **Core Matrix** to keep memory usage reasonable.