# PROJECT_CONTEXT_AG: Roadmap to Excellence

## 1. Project Evolution & History
This project transitioned from an exploratory data science phase to high-end software engineering.

* **Phase 0: Exploration (Colab/Python)**: 
    * Successful implementation of AlphaGenome API calls and initial data wrangling in Jupyter notebooks.
    * Exploration of Human Accelerated Regions (HARs) and integration with gnomAD variants.
    * First visualizations of variant scores and identification of high-impact candidates in non-coding regions.
* **Phase 1: Proof of Concept (Progress Report)**:
    * Translation of Python-based insights into an R-centric workflow.
    * Development of the core `AlphaVarSet` class to handle complex variant metadata.
    * Establishment of the standard statistical pipeline using Fisher and Wilcoxon tests.
* **Phase 2: AlphaVaR V1.0 (Current)**:
    * Implementation of the "Bioinformatic Professional" standard with TDD and modular design.
    * Integration of directional effect plots and genomic locus visualization.

## 2. Master Task List (Technical Detail Version)

### Phase 1: Architecture & Data Schema ✅ COMPLETE (TASK_01 + TASK_02)
* ✅ **Flexible Data**: Anpassung des `AlphaVarSet`-Objekts, sodass alle Spalten der Input-CSV (inkl. `tissue`, `variant_scorer`, `modality`, `variant_id`, `quantile_score`, `scored_interval`) in `$data` gespeichert werden, nicht nur die Standard-Spalten.
* ✅ **Subsetting Engine**: Implementierung von `av_subset()` für dynamische Drill-Downs basierend auf beliebigen Spaltenüberschriften aus dem Input.
* ✅ **Automatic Stats**: Validierung, dass alle statistischen Berechnungen (Fisher, Wilcoxon) und Plots (ECDF, Volcano, Ridge, Boxplot) flexibel auf jede gewählte Spalte angewendet werden können (`group_by = "any_column"`).
* ✅ **Comparison Logic**: Erstellung von Gruppen-Vergleichen (`av_compare_groups`, `av_get_intersection`, `av_plot_comparison`) für paarweise differentielle Analysen zwischen zwei Gruppen.

### Phase 2: Professional Reporting

* **Report Layout**: Implementierung eines fixen Report-Designs: 
    1. Genomischer Kontext-Plot (Locus) ganz oben zur Orientierung.
    2. CSV-Zusammenfassung (Anzahl Elemente pro Spalte, Häufigkeiten, Basis-Statistiken).
    3. Drei Standard-Plots, die die Kernanforderungen der wissenschaftlichen Community abdecken.
    4. Interaktiver Plot-Builder für individualisierte Analysen.
* **Module Sync**: Vollständige Integration der Funktionalitäten aus Modul 05 (Annotation), 06 (Viz Annotation), 12 (Clinical) und 08 (Validation) in den automatisierten Report.

### Phase 3: Scientific Deep Dive
* **HAR Prioritization**: Nahtlose Integration von HAR-BED-Dateien zur Priorisierung von Varianten in human-accelerated elements.
* **Cross-Score Benchmark**: Korrelationsanalyse zwischen AlphaGenome und etablierten Metriken wie CADD, PhyloP oder GERP++.
* **Mechanism Analysis**: Identifikation gestörter molekularer Mechanismen (Pathway/Motiv) für High-Impact Varianten.

### Phase 4: Deployment & Interoperability
* **Shiny UI**: Erstellung einer Website/Shiny-App, die alle Core-Funktionen für Nicht-Programmierer flexibel zugänglich macht.
* **Python/Web Port**: Übersetzung des R-Packages in ein Python PIP-Package und Bereitstellung als Web-Interface.
* **Bioconductor Readiness**: Vorbereitung der Dokumentation für Top-Tier bioinformatische Einreichungen (Nature Methods/Bioinformatics).

### Phase 5: Testing & Audit
* **API Validation**: Systematisches Testen des Packages mit allen AlphaGenome-Exporttypen: 
    * `predict_interval`, `predict_intervals`
    * `predict_sequence`, `predict_sequences`
    * `predict_variant`, `predict_variants`
    * `score_interval`, `score_intervals`
    * `score_ism_variants`
    * `score_variant`, `score_variants`
* **AI Audit**: Abschließende Überprüfung der Code-Integrität und Redundanz-Prüfung aller Projektdateien.

## 3. Current Focus
**Phase 1 vollständig abgeschlossen.** Nächster Schritt: **Phase 2: Professional Reporting**.

### TASK_01 Summary (2026-02-02)
- Validator: Nur `variant_id` + `score` required (modality optional)
- Import: Alle 25 CSV-Spalten werden erhalten
- Stats: `av_calc_enrichment(group_by = "any_column")` funktioniert
- Tests: 138 Tests, 0 errors, 0 warnings, 0 notes

### TASK_02 Summary (2026-02-02)
- `av_compare_groups()`: Wilcoxon-Mann-Whitney paarweise Differentialanalyse
- `av_get_intersection()`: Shared/Unique Top-N Elemente zwischen Gruppen
- `av_plot_comparison()`: Publication-ready Boxplot mit Signifikanz-Sternen
- Tests: 176 Tests (38 neu), 0 errors, 0 warnings, 0 notes
- Performance: 150 Gene < 0.2 Sekunden