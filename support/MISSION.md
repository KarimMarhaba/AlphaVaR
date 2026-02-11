# MISSION: AlphaVaR

## Vision
R package bridging Deep Learning (AlphaGenome) → Clinical Application (Neuropsychiatry/HARs).
**Masterpiece** for Dr. med. thesis: 100% robust, publication-ready, scientifically groundbreaking.

## Papers
1. **The Tool** – AlphaVaR: Making AlphaGenome accessible for non-bioinformaticians
2. **The Biology** – HAR analysis using AlphaGenome scores
3. **The Clinic** – Linking HAR-AlphaGenome insights to neuropsychiatric disorders

## Career Target
- Medical Master: Oxford / Cambridge / École Polytechnique
- MBA: INSEAD / HEC / LBS / LSE / Imperial
- Timeline: PJ Completion Oct 2027

---

## Roadmap

### Phase 1: Architecture & Data Schema ✅ COMPLETE (TASK_01 + TASK_02)
* ✅ **Flexible Data**: Anpassung des `AlphaVarSet`-Objekts, sodass alle Spalten der Input-CSV (inkl. `tissue`, `variant_scorer`, `modality`, `variant_id`, `quantile_score`, `scored_interval`) in `$data` gespeichert werden, nicht nur die Standard-Spalten.
* ✅ **Subsetting Engine**: Implementierung von `av_subset()` für dynamische Drill-Downs basierend auf beliebigen Spaltenüberschriften aus dem Input.
* ✅ **Automatic Stats**: Validierung, dass alle statistischen Berechnungen (Fisher, Wilcoxon) und Plots (ECDF, Volcano, Ridge, Boxplot) flexibel auf jede gewählte Spalte angewendet werden können (`group_by = "any_column"`).
* ✅ **Comparison Logic**: Erstellung von Gruppen-Vergleichen (`av_compare_groups`, `av_get_intersection`, `av_plot_comparison`) für paarweise differentielle Analysen zwischen zwei Gruppen.

### Phase 2: Professional Reporting ✅ COMPLETE (TASK_03)
* ✅ **Report Layout**: Implementierung eines fixen Report-Designs:
    1. Genomischer Kontext-Plot (Locus) ganz oben zur Orientierung.
    2. CSV-Zusammenfassung (Anzahl Elemente pro Spalte, Häufigkeiten, Basis-Statistiken) → "Number of Entries" Terminologie.
    3. Directionality Plot (Loss/Gain mit rot/grün divergierender Farbskala).
    4. Gene Deep-Dive: Dynamischer Loop für Top-N Gene mit lokalen Boxplots, Ridges, Volcano-Highlighting.
    5. Interaktive Varianten-Tabelle mit flexiblen Spalten.
* ✅ **New Functions**:
    * `av_plot_directionality()`: Visualisierung von Effektrichtung (Loss vs Gain).
    * `av_plot_volcano(highlight=)`: Highlighting-Feature für gene-spezifische Analysen.
    * `av_create_report(top_n_genes=)`: Parametrisierte Gene-Tiefenanalyse.

### Phase 3: Scientific Deep Dive ✅ COMPLETE (TASK_04 + TASK_05 + TASK_06)
* ✅ **HAR Prioritization**: Nahtlose Integration von HAR-BED-Dateien zur Priorisierung von Varianten in human-accelerated elements.
    * `av_annotate_regions()`: Flexibles BED-Overlap mit beliebigen Regionen.
    * `av_calc_region_enrichment()`: Wilcoxon-Test für Inside vs Outside Vergleich.
    * `av_plot_prioritization()`: Violin/ECDF-Plot mit p-Wert Annotation.
* ✅ **Cross-Score Benchmark**: Korrelationsanalyse zwischen AlphaGenome und etablierten Metriken wie CADD, PhyloP oder GERP++.
    * `av_benchmark_scores()`: Join + Spearman/Pearson-Korrelation mit memory-safe Sampling.
    * `av_plot_benchmark_scatter()`: Density-Hex/Scatter mit Quadrant-Linien.
    * `av_analyze_discordance()`: Klassifikation in consensus_high/low, novelty_candidate, missed.
* ✅ **Mechanism Analysis**: Identifikation gestörter molekularer Mechanismen (Pathway/Motiv) für High-Impact Varianten.
    * `av_calc_pathway_enrichment()`: GO/KEGG-Anreicherung via clusterProfiler.
    * `av_analyze_motifs()`: TF-Bindestellen-Disruption via motifmatchr/JASPAR.
    * `av_plot_mechanism()`: Dotplot (Pathways) und Barplot (Motifs).

### Phase 4: Deployment & Interoperability ✅ COMPLETE (TASK_07 + TASK_08 + TASK_09 + TASK_10)
* ✅ **Shiny UI**: Enterprise-Grade bslib Dashboard (`av_run_shiny()`, `av_explore()`):
    * Modern Bootstrap 5 Interface mit Value Boxes, Cards, Tabs.
    * Dynamic Filter Builder (Column → Type → Value) mit Breadcrumb-Tracking.
    * **6 Module** (TASK_10): Dashboard, Deep Dive, Genomic View, Data Explorer, Report Generator, **Mechanism Analysis**.
    * **Global Score Switcher** (TASK_10): Sidebar-Dropdown für Quantile ↔ Raw Score Toggle mit automatischer Stats-Neuberechnung.
    * **Saturation QC Plot** (TASK_10): Dashboard-Card zeigt `av_plot_score_hybrid()` zur Erkennung von Quantile-Sättigung.
    * **Mechanism Tab** (TASK_10): Lazy-Loading für `av_calc_pathway_enrichment()` und `av_analyze_motifs()` mit dependency guards.
    * **Strict Separation**: Server enthält NUR `av_*` Funktionen, keine Berechnungslogik.
* ✅ **Bioconductor Readiness** (TASK_08):
    * Professional Vignette (`vignettes/AlphaVaR.Rmd`) mit narrativer Struktur.
    * Example Data (`inst/extdata/example_scores.csv`) für reproduzierbare Demos.
    * Code Standardization: Keine T/F shortcuts, safe sequences, proper class checks.
    * Complete `@examples` für alle exportierten Funktionen.
    * `devtools::check()` → 0 errors, 0 warnings, 0 notes.
* ✅ **Smart Score Switch** (TASK_09):
    * State-based architecture via `meta$active_score` pointer (quantile vs raw).
    * `av_set_active_score()` toggles mode with automatic stats invalidation.
    * `get_sc()` helper for dynamic score column access in all functions.
    * `av_plot_score_hybrid()` for visual diagnostic of saturation artifacts.
* ⬜ **Python/Web Port**: Übersetzung des R-Packages in ein Python PIP-Package und Bereitstellung als Web-Interface.

### Phase 5: Testing & Audit
* **API Validation**: Systematisches Testen des Packages mit allen AlphaGenome-Exporttypen: 
    * `predict_interval`, `predict_intervals`
    * `predict_sequence`, `predict_sequences`
    * `predict_variant`, `predict_variants`
    * `score_interval`, `score_intervals`
    * `score_ism_variants`
    * `score_variant`, `score_variants`
* **AI Audit**: Abschließende Überprüfung der Code-Integrität und Redundanz-Prüfung aller Projektdateien.

---

## DECISION_LOG: Scientific Rationale

| Date | Decision | Rationale |
| :--- | :--- | :--- |
| 2025-12-25 | Standardized Subsetting | Implemented `av_subset()` to ensure statistical validity for gene-specific analysis. |
| 2025-12-25 | BH-Correction | Balance Power/FDR in large-scale screens |
| 2025-12-25 | Absolute Scores | Effect magnitude regardless of direction |
| 2026-02-02 | Wilcoxon for Comparison | Non-parametric, robust to outliers |
| 2026-02-02 | Min Sample n ≥ 5 | Statistical validity for Wilcoxon |
| 2026-02-02 | Alphabetical Groups | Reproducible A/B ordering |
| 2026-02-02 | Gene Deep-Dive Loop | Programmatic RMarkdown loop for Top-N genes (scalable, not hardcoded) |
| 2026-02-02 | Directionality Plot | Diverging color scale (Loss=red, Gain=green) for biological interpretation |
| 2026-02-02 | Volcano Highlighting | Allow gene-specific highlighting in enrichment volcano |
| 2026-02-02 | Generic Region Annotation | BED-file based annotation via `av_annotate_regions()` for flexible region overlap (TASK_04) |
| 2026-02-02 | Prioritization via Wilcoxon | Inside vs Outside region comparison using non-parametric test (TASK_04) |
| 2026-02-03 | Memory-Safe Benchmarking | Auto-sampling at max_n=5000 prevents OOM on large datasets (TASK_05) |
| 2026-02-03 | Dual Correlation Metrics | Spearman (rank-based) + Pearson (linear) for comprehensive assessment (TASK_05) |
| 2026-02-03 | Quadrant Classification | 4-class system (consensus_high/low, novelty_candidate, missed) via median thresholds (TASK_05) |
| 2026-02-03 | Conditional Bioc Deps | Heavy packages (clusterProfiler, motifmatchr) in Suggests with requireNamespace() guards (TASK_06) |
| 2026-02-03 | Pathway Foreground | Genes with abs(score) >= threshold as foreground for GO/KEGG enrichment (TASK_06) |
| 2026-02-03 | JASPAR Core Motifs | Use JASPAR2020 Core vertebrate collection for reasonable memory usage (TASK_06) |
| 2026-02-03 | bslib Enterprise UI | Bootstrap 5 via bslib for modern SaaS-quality interface (TASK_07) |
| 2026-02-03 | Strict Separation | Shiny Server uses ONLY av_* functions, zero dplyr/calculation logic (TASK_07) |
| 2026-02-03 | Bioc Code Standards | No T/F shortcuts, seq_along/seq_len for safe iteration, inherits() for class checks (TASK_08) |
| 2026-02-03 | Vignette Narrative | Scientific story: Intro → Quick Start → Detailed → Advanced with all chunks executable (TASK_08) |
| 2026-02-03 | Example Data | 100-row CSV in inst/extdata for reproducible vignette and @examples (TASK_08) |
| 2026-02-03 | Reactive Chain | Unidirectional flow: Ingest → Filter (av_subset/av_get_top) → Compute (av_calc_enrichment) → Visualize (TASK_07) |
| 2026-02-07 | UCSC-style Interval Plot | `av_plot_interval()` for genome browser view with TxDb transcript annotations and variant markers |
| 2026-02-07 | Dynamic Volcano Controls | Volcano plot sidebar with group_by, filter, threshold & FDR sliders for interactive enrichment analysis |
| 2026-02-08 | Smart Score Switch | State-based `av_set_active_score()` for quantile↔raw toggle with automatic stats invalidation (TASK_09) |
| 2026-02-08 | Hybrid Score Plot | `av_plot_score_hybrid()` reveals saturation artifacts by comparing quantile (Y) vs raw (X) scores (TASK_09) |
| 2026-02-08 | get_sc() Helper | Central accessor for active score column with legacy fallback to "score" (TASK_09) |
| 2026-02-08 | Shiny App Polish | Integrated Global Score Switcher, Saturation QC Plot, and Mechanism Analysis Tab for production-ready UI (TASK_10) |
| 2026-02-08 | Lazy Mechanism Loading | Heavy pathway/motif analysis only runs on user demand with dependency guards for graceful degradation (TASK_10) |
| 2026-02-08 | Volcano Plot Hover Text | Added `hover_text` aesthetic with group, Log2 OR, FDR, and N variants for plotly tooltips in interactive Shiny UI |
| 2026-02-09 | Namespace Collision Fix | Replaced all bare `%>%` with `|>` and ensured explicit `dplyr::` prefix in viz modules + Shiny app to prevent `AnnotationDbi::select` masking (RESOLVE_NAMESPACE) |
| 2026-02-09 | Example Data Rename | Unified all references from `example_scores.csv` to `example_scores_adjusted.csv` across R/, vignettes/, tests/ — fixed vignette build failure |
| 2026-02-11 | Warning Hygiene | Removed global `options(warn=-1)` from Shiny app. Fixed all warnings at source: directionality `fill` aesthetic bug (`after_stat(x)`), interval orphan transcripts (NA gene_id filter + data clipping), sampling message moved to plot subtitle, ggridges bandwidth suppressed per-call. |
| 2026-02-11 | Test Warning Audit | Eliminated all 7 test warnings at source: (1) `keepStandardChromosomes()` before `promoters()` to avoid out-of-bound on alt scaffolds, (2) `exact=FALSE` for Spearman with ties, (3) tidyselect `.data$` → strings in `select()`, (4) integer mock coords to avoid scientific notation, (5) early-return in `av_annotate_regions()` when no seqlevels in common, (6) bugfix `"motifScores"` assay name in `.scan_motifs()`. Audited all fixes against ARCHITECTURE.md — no production degradation. |
| 2026-02-11 | Boxplot Engine Refactor | `av_plot_ranking()` upgraded with `orientation` (horizontal/vertical) and `add_jitter` params. Replaces inline `geom_boxplot()` in report. New Group Comparison Boxplot card in Shiny Deep Dive tab. Single function powers static reports + interactive app (TASK_11). |
```