# MISSION: AlphaVaR

## 1. Strategy

### Vision
R package bridging Deep Learning (AlphaGenome) → Clinical Application (Neuropsychiatry/HARs).
**Masterpiece** for Dr. med. thesis: 100% robust, publication-ready, scientifically groundbreaking.

### Papers
1. **The Tool** – AlphaVaR: Making AlphaGenome accessible for non-bioinformaticians
2. **The Biology** – HAR analysis using AlphaGenome scores
3. **The Clinic** – Linking HAR-AlphaGenome insights to neuropsychiatric disorders

### Career Target
- Medical Master: Oxford / Cambridge / École Polytechnique

---

## 2. Context: The AlphaGenome Engine
* **What it is:** A state-of-the-art Deep Learning model by **Google DeepMind** (published *Nature*, 2026) for sequence-based variant effect prediction.
* **Input:** It processes very long DNA sequences (up to 1 Megabase context) to capture distal regulatory interactions.
* **Mechanism:** Unlike older models, it unifies 11 different genomic modalities into a single framework. It predicts how a specific variant alters:
    * **Chromatin State:** DNA accessibility (ATAC/DNase), Histone modifications, and 3D Genome folding (Contact maps).
    * **Gene Regulation:** Transcription Factor binding, Splicing patterns, and Gene expression levels (CAGE/RNA-seq).
* **Output:** Massive CSV tables containing thousands of "tracks" per variant. It provides:
    * *Raw Scores:* The predicted physical change (e.g., log-fold change in expression).
    * *Quantile Scores:* The statistical rarity of this change compared to the rest of the genome.
* **The Challenge:** The raw output is high-dimensional, noisy, and difficult to interpret manually. **AlphaVaR** was built to solve this interpretation bottleneck.

## 3. AlphaVaR Capabilities (Feature Specification)
*A complete "Operating System" for AlphaGenome data, structured by analysis modules.*

### A. Core Foundation (The Engine)
* **Object-Oriented Design (`00_classes`):** Uses the S3 `AlphaVarSet` class to ensure data integrity, linking metadata, scores, and annotation slots in a single validated object.
* **Universal Import (`01_import`):** Robust ingestion of raw CSVs with automated column mapping, standardization of tissue names, and memory-efficient loading.
* **Dynamic Subsetting (`13_exploration`):** sophisticated "drill-down" engine (`av_subset`, `av_get_top`) allowing users to filter millions of rows by any attribute (Gene, Locus, Modality) while tracking filter history.
* **Export & Interoperability (`10_exports`):** Functions to export clean datasets, formatted tables for publications, or serialized objects for sharing between collaborators.

### B. Quality Control & Validation
* **Technical QC (`02_qc`):** Automated health checks for data distribution, identifying missing values, batch effects, or "saturation artifacts" (Ceiling Effect detection).
* **External Validation (`08_validation`):** Benchmarking tools to cross-reference in-silico predictions against experimental truth sets (e.g., MPRA data) or known biology.
* **Clinical Assessment (`12_clinical`):** Direct integration with ClinVar to flag variants that are already known to be pathogenic or likely pathogenic, adding immediate medical context.

### C. Statistical Analytics
* **Enrichment Engine (`03_core_stats`):** A battery of statistical tests (Fisher’s Exact, Wilcoxon Rank-Sum) to determine if specific tissues, genes, or regions are significantly enriched for high-impact variants.
* **Group Comparison (`10_comparison`):** Differential analysis module to contrast two subsets (e.g., "Brain vs. Liver" or "Promoter vs. Enhancer") and identify driver features.
* **Gene Burden Analysis (`04_gene_analysis`):** Aggregates variant-level scores into gene-level indices to identify "burdened" genes where rare variants cluster functionally.

### D. Genomic & Functional Annotation
* **Genomic Context (`05_annotation`):** Maps variants to their genomic coordinates (Promoters, Introns, Exons) using `TxDb` and `OrgDb` references.
* **Mechanism Discovery (`14_mechanism`):**
    * **Pathway Analysis:** Performs Gene Ontology (GO) and KEGG enrichment to understand affected biological processes.
    * **Motif Disruption:** Uses `motifmatchr` (JASPAR/HOCOMOCO) to predict if variants break or create Transcription Factor Binding Sites (TFBS).

### E. Advanced Visualization
* **Distributional Logic (`06_viz_distribution`):** Ridge plots and Box-Whisker plots (with jitter/stats) to visualize score spreads and identify outliers across tissues.
* **Enrichment Plots (`06_viz_enrichment`):** Volcano plots and Dot plots to visualize statistical significance versus effect size.
* **Locus Zoom (`07_viz_genome`):** "Manhattan-style" genomic tracks that plot variants along the chromosome, aligned with gene structures and regulatory domains.

### F. Interactive & Reporting Interface
* **The Dashboard (`11_shiny`):** A production-grade Shiny application featuring:
    * **Global Switcher:** Toggle between Quantile and Raw scores instantly.
    * **Deep Dive Tab:** Interactive filtering and plotting.
    * **Mechanism Tab:** On-demand pathway/motif calculation.
* **Automated Reporting (`09_report`):** A "One-Click" Report Builder that compiles the current analysis state into a fully reproducible PDF or HTML document for the thesis.

---

## 4. Roadmap

* [ ] **Shiny App Optimization** 
* [ ] **Report Engine Upgrade** 
* [ ] **Documentation, Vignettes and In-App Description & Help** 
* [ ] **Case Studies** 
* ⬜ **Python/Web Port**
* **API Validation**
    * `predict_interval`, `predict_intervals`
    * `predict_sequence`, `predict_sequences`
    * `predict_variant`, `predict_variants`
    * `score_interval`, `score_intervals`
    * `score_ism_variants`
    * `score_variant`, `score_variants`
* **AI Audit**
* **pip Pacakge / R Wrapper**
* **AI analysis in plot or hard-coded**
* **compatibilty with other variant scoring tools**
* **reaname package**
* **new "combined Score"**

---


## 5. Decision Log (Scientific & Strategic)
*Only critical scientific or architectural decisions. Implementation details are omitted.*

* **2026-02-14: Annotation Refactoring & Effect Sizes (TASK_REFACTOR_05)**
    * *Decision 1:* Deleted `av_calc_region_enrichment()` — region enrichment is now handled by `av_compare_groups()` (the Statistical Brain). `av_plot_prioritization()` computes Wilcoxon inline via `region_col` parameter.
    * *Reason:* Eliminates redundant statistical logic scattered across modules. Single source of truth for all group comparisons.
    * *Decision 2:* Added Rank-Biserial Correlation (r) and Epsilon-squared (ε²) as effect sizes to `av_compare_groups()`.
    * *Reason:* P-values alone are insufficient for large-N genomic data (everything becomes "significant"). Effect sizes quantify practical importance.
    * *Decision 3:* Added `av_recode_groups()` for mapping N categories → 2 groups.
    * *Reason:* Real datasets have 5+ biosample types but biological questions often require binary comparisons (in_vivo vs in_vitro).
    * *Decision 4:* Rejected Hybrid Scoring (computing both score columns simultaneously). All functions use only `get_sc(obj)` (the active score).
    * *Reason:* The `av_set_active_score()` architecture already provides clean score switching. Computing both would create ambiguity.
* **2026-02-14: Multi-Group Statistical Engine (TASK_REFACTOR_COMPARISON)**
    * *Decision:* Kruskal-Wallis omnibus test + pairwise Wilcoxon post-hoc for N > 2 groups. Auto-dispatch to plain Wilcoxon for N = 2.
    * *Reason:* Binary comparisons are insufficient for real-world genomic datasets (e.g., 5 biosample types, 11 modalities). Kruskal-Wallis is the standard non-parametric omnibus test for ranked data. BH correction across ALL pairwise tests ensures Type I error control.
    * *Structural Change:* `$stats$comparison` (flat tibble) → `$stats$comparisons[[name]]` (nested named list). Enables storing multiple comparisons simultaneously (e.g., by biosample AND by modality).
* **2026-02-08: Hybrid Scoring Strategy**
    * *Decision:* We strictly use BOTH `quantile_score` (rank) and `raw_score` (magnitude).
    * *Reason:* Deep Learning scores often saturate at the top end (Quantile > 0.99). Relying only on ranks hides the true physical impact of extreme variants. The "Saturation Plot" was introduced to monitor this.
* **2026-02-07: Statistical Rigor**
    * *Decision:* Default to Benjamini-Hochberg (FDR) for all enrichment P-values.
    * *Reason:* We test thousands of tissue/variant combinations. Uncorrected P-values would lead to massive Type I errors.
* **2026-02-05: Strict Separation of Concerns**
    * *Decision:* The Shiny App (`app.R`) must contain NO calculation logic. It may only call `av_*` functions from the package.
    * *Reason:* Ensures that the interactive analysis is mathematically identical to the static report/console analysis. Critical for reproducibility.
* **2026-02-01: Mechanism via Bioconductor**
    * *Decision:* Use standard Bioconductor packages (`motifmatchr`, `clusterProfiler`) instead of custom implementations.
    * *Reason:* "Oxford Standard" requires using established, peer-reviewed algorithms rather than re-inventing the wheel.

---

## 6. Task History

| Task | Date | Summary | Commit |
|------|------|---------|--------|
| TASK_01 | 2026-02-01 | Flexible architecture: preserve all CSV columns, optional modality/gene/coords | — |
| TASK_02 | 2026-02-02 | Comparison engine: `av_compare_scores`, `av_analyze_overlap`, Venn plots | — |
| TASK_03 | 2026-02-03 | Directionality analysis, volcano highlight, gene deep-dive in reports | — |
| TASK_04 | 2026-02-04 | Region prioritization: `av_annotate_regions`, `av_calc_region_enrichment`, `av_plot_prioritization` | — |
| TASK_05 | 2026-02-05 | Benchmarking: `av_benchmark_scores`, scatter plots, discordance analysis | — |
| TASK_06 | 2026-02-06 | Mechanism analysis: pathway enrichment (GO/KEGG), motif disruption | — |
| TASK_07 | 2026-02-07 | Shiny app: bslib Bootstrap 5 UI, modular tabs, filter builder | — |
| TASK_08 | 2026-02-08 | Bioconductor compliance: T/F→TRUE/FALSE, safe sequences, @return/@examples | — |
| TASK_09 | 2026-02-08 | Smart Score Switch: `av_set_active_score()`, `get_sc()`, saturation plot | — |
| TASK_10 | 2026-02-09 | Shiny Dashboard + Mechanism tab, global score switcher | — |
| TASK_11 | 2026-02-10 | Shiny Deep Dive: ranking boxplot, interactive controls | — |
| TASK_REFACTOR_COMPARISON | 2026-02-14 | Multi-group engine: KW + pairwise Wilcox, `av_as_subsets`, `av_get_intersection` | — |
| TASK_REFACTOR_05 | 2026-02-14 | Delete `av_calc_region_enrichment`, add effect sizes (r, ε²), `av_recode_groups`, refactor `av_plot_prioritization` | `dfa9c46` |
```

