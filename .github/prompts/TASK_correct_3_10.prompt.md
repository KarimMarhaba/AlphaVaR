---
mode: agent
---
# TASK: "Clean Sweep" Architektur-Refactoring (Phase 03, 10 + Downstream)

## ZIEL
Wir konsolidieren die gesamte statistische Engine auf "Nature Methods" Standard. Phase 03 (Enrichment) wird ein vollständiger Teil der modernen Comparison-Architektur. Wir akzeptieren Breaking Changes bei den Speicherpfaden und bereinigen konsequent das gesamte Ökosystem.

WICHTIG: Wenn meine technischen Detail-Vorgaben an einer Stelle Fehler werfen, ist es deine primäre Aufgabe, die beschriebene logische Architektur (Single Source of Truth, Schema-Gleichheit, funktionierende Downstream-Pfade) lauffähig umzusetzen. Lass dich nicht von fehlerhaften technischen Zwischenschritten aufhalten, das Endziel zählt!

## SCHRITTE & TECHNISCHE VORGABEN

### 0. Impact-Analyse (Global Search)
- Führe als allererstes eine globale Suche (`grep` oder Workspace Search) nach `$stats$enrichment` und `$stats$wilcoxon` durch. 
- Notiere dir ALLE Stellen (in `R/`, `tests/`, `vignettes/`, `inst/`), die von diesem Breaking Change betroffen sein werden, um sie in Schritt 4 lückenlos zu patchen.

### 1. Single Source of Truth (R/utils_stats.R)
- Erstelle `R/utils_stats.R`. Verschiebe `.safe_wilcox()`, `.calc_rank_biserial()`, `.p_to_stars()` und `.empty_comparison_tidy()` aus `10_comparison.R` dorthin (markiert als `@noRd`).
- Ergänze in `.empty_comparison_tidy()` die Spalten `epsilon_sq` und `kw_p` (als `numeric()`). Füge einen Kommentar hinzu, dass diese bei 2-Gruppen-Vergleichen `NA` sind.

### 2. Refactor R/10_comparison.R
- Entferne die nun redundanten Helfer-Funktionen.
- Optimiere die Kruskal-Wallis Formel in `.compare_n_groups()` auf die stabilere 2-Argument-Form: `kruskal.test(x = ..., g = ...)`.
- **Doku-Update:** Präzisiere im Roxygen-Header von `av_compare_groups()`, dass `global_p` bei Multi-Item-Vergleichen der *minimale* P-Wert der Item-spezifischen KW-Tests ist (und kein echtes Omnibus-Aggregat).

### 3. THE BREAKING CHANGE: Refactor R/03_core_stats.R
- **API:** Füge `abs_score = TRUE` zu `av_calc_enrichment()` hinzu (für Hybrid-Scoring Compliance). Nutze dies, um zu entscheiden, ob Scores mit `abs()` transformiert werden.
- **Modernisierung:** Nutze konsequent die native Pipe `|>` statt `%>%`. Ersetze das langsame `rowwise()` durch `lapply`/`purrr::map` für den Fisher-Test.
- **Wilcoxon:** Nutze die neuen Helfer aus `utils_stats.R`. Berechne `effect_size` (Rank-Biserial r) und `significance_stars`.
- **Speicherstruktur (NEU):** Speichere NICHT mehr in `$stats$enrichment` oder `$stats$wilcoxon`. Erstelle stattdessen `obj$stats$comparisons[["enrichment"]]` als Liste mit dieser exakten Struktur:

```r
  list(
    method = "Fisher Exact + Wilcoxon Rank Sum",
    global_p = NA_real_,
    results_tidy = shift_res, 
    fisher_tidy = enrichment, 
    params = list(threshold = threshold, group_by = group_by, abs_score = abs_score)
  )
```
*(Hinweis: `results_tidy` enthält das Wilcoxon-Ergebnis im exakt gleichen Schema wie Phase 10; `fisher_tidy` enthält das Fisher-Ergebnis).*

### 4. Fix Downstream Dependencies (Lückenlos!)
- Nutze die Liste aus Schritt 0, um ALLE betroffenen Dateien zu patchen.
- Ersetze Lesezugriffe auf das alte Wilcoxon-Ergebnis durch `obj$stats$comparisons[["enrichment"]]$results_tidy`.
- Ersetze Lesezugriffe auf das alte Fisher-Ergebnis (z.B. in `av_plot_volcano`, `av_plot_enrichment_bar`, `av_gene_impact_summary`, Shiny App `app.R`, Reports) durch `obj$stats$comparisons[["enrichment"]]$fisher_tidy`.

### 5. Update Tests
- Aktualisiere `tests/testthat/test_03_core_stats.R` und `tests/testthat/test_10_comparison.R` auf die neue Datenstruktur.
- Teste in Phase 03 explizit, ob der `abs_score` Parameter greift und ob beide Tabellen (`results_tidy`, `fisher_tidy`) korrekt generiert werden.

## IMMUTABLE LAWS FÜR DIESEN TASK
- Ignoriere keine Downstream-Fehler! Die Shiny-App (`app.R`) MUSS nach diesem Refactoring sofort wieder laufen. Keine Berechnungslogik in der Shiny-App!
- Nutze IMMER `dplyr::select` (wegen AnnotationDbi Konflikt).
- Alle Funktionen müssen `get_sc(obj)` respektieren, wenn sie Scores abrufen.