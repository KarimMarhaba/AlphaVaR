--- 
name: Import-Refactor auf echte AlphaGenome-Spaltennamen
description: Führe einen paketweiten Refactor des Import- und Score-Vertrags in AlphaVaR durch, um echte AlphaGenome-Spaltennamen in `obj$data` zu erhalten und die bestehende Funktionalität zu bewahren.
argument-hint: Siehe ausführliche Task-Beschreibung.
agent: agent
model: Claude Sonnet 4.6
tools: ['vscode', 'execute', 'read', 'agent', 'edit', 'execute', 'read', 'search', 'vscode', 'web', 'vscode.mermaid-chat-features/renderMermaidDiagram', 'executeCode', 'inspectVariables', 'getPlot', 'getTableSummary', 'projectTree', 'executeNotebook', 'getNotebookInfo', 'createNotebook', 'github.copilot-chat/memory', 'ms-python.python/installPythonPackage', 'positron.positron-r/listPackageHelpTopics', 'positron.positron-r/listAvailableVignettes', 'positron.positron-r/getPackageVignette', 'positron.positron-r/getRHelpPage', 'github.vscode-pull-request-github/issue_fetch', 'github.vscode-pull-request-github/suggest-fix', 'github.vscode-pull-request-github/searchSyntax', 'github.vscode-pull-request-github/doSearch', 'github.vscode-pull-request-github/renderIssues', 'github.vscode-pull-request-github/activePullRequest', 'github.vscode-pull-request-github/openPullRequest', 'ms-toolsai.jupyter/configureNotebook', 'ms-toolsai.jupyter/listNotebookPackages', 'ms-toolsai.jupyter/installNotebookPackages', 'posit.publisher/troubleshootDeploymentFailure', 'posit.publisher/troubleshootConfigurationError', 'todo']
---
<!-- STATUS: APPROVED -->
<!-- PHASE: IMPLEMENTATION -->

# TASK: Import-Refactor auf echte AlphaGenome-Spaltennamen

## Objective
Führe einen paketweiten Refactor des Import- und Score-Vertrags in AlphaVaR durch. Ziel ist, dass AlphaGenome-CSV-Spaltennamen in `obj$data` unverändert erhalten bleiben, insbesondere `quantile_score`, `raw_score`, `output_type`, `gene_name` und `scored_interval`. Gleichzeitig soll die bestehende Funktionalität des Pakets erhalten bleiben, inklusive einer klar definierten Übergangs-Kompatibilität für Legacy-Objekte mit `score`.

## Context & Motivation
Der offene Task steht in [support/admin/tasklist.md](support/admin/tasklist.md#L14). Zusätzliche Hinweise stehen in [support/check/check_log.md](support/check/check_log.md#L117-L124). Der aktuelle Hauptfehler liegt in [R/01_import.R](R/01_import.R#L27-L118): `av_import_csv()` benennt AlphaGenome-Spalten per Default um, insbesondere `quantile_score -> score`. Dadurch basiert ein großer Teil des Pakets intern noch auf Legacy-Aliasen wie `score`, `gene`, `modality` und `coords`. Das widerspricht dem Ziel eines stabilen, transparenten Datenvertrags am Package-Einstiegspunkt.

Die Kernvertrags-Dateien sind:
- [R/01_import.R](R/01_import.R#L27-L118)
- [R/00_classes.R](R/00_classes.R#L10-L179)
- [R/99_utils.R](R/99_utils.R#L123-L133)

Der Refactor betrifft außerdem Downstream-Code in:
- [R/02_qc.R](R/02_qc.R#L14-L26)
- [R/04_gene_analysis.R](R/04_gene_analysis.R#L20-L42)
- [R/06_viz_distribution.R](R/06_viz_distribution.R)
- [R/06_viz_enrichment.R](R/06_viz_enrichment.R)
- [R/07_viz_genome.R](R/07_viz_genome.R)
- [R/10_comparison.R](R/10_comparison.R)
- [R/10_exports.R](R/10_exports.R)
- [R/13_exploration.R](R/13_exploration.R#L149-L186)
- [R/15_prioritization.R](R/15_prioritization.R#L92-L108)
- [R/09_report_builder.R](R/09_report_builder.R#L780-L843)
- [R/globals.R](R/globals.R#L1-L16)
- [inst/shiny/AlphaVaR/app.R](inst/shiny/AlphaVaR/app.R#L700-L789)

Beachte, dass [support/admin/ARCHITECTURE.md](support/admin/ARCHITECTURE.md) und [support/admin/MISSION.md](support/admin/MISSION.md) aktuell noch den Legacy-Vertrag dokumentieren. Prüfe beides vor Änderungen.

## Already Completed (DO NOT re-implement)
- Grundlegende Import-Pipeline mit `av_import_csv()`
- `AlphaVarSet`-Klassenkonstrukt
- aktive Score-Umschaltung via `av_set_active_score()`
- bestehende Shiny- und Report-Integration
- bestehende Tests für Import, Upload, Score-Switching und Downstream-Statistiken

## Requirements
1. Ändere `av_import_csv()` so, dass AlphaGenome-Spaltennamen 1:1 in `obj$data` erhalten bleiben. Kein Default-Renaming mehr von `quantile_score`, `raw_score`, `output_type`, `gene_name` oder `scored_interval`.
2. Ersetze fragiles `rename(any_of(...))` durch robustes Splicing mit `rename(!!!...)`, sofern Mapping überhaupt noch benötigt wird.
3. Verwende durchgehend `|>` statt `%>%`.
4. Entferne den toten Import `stats::setNames`, falls er nach dem Refactor nicht mehr gebraucht wird.
5. Füge einen `verbose`-Parameter ein, und sorge dafür, dass `rlang::inform()` nur bei `verbose = TRUE` meldet.
6. Passe `validate_AlphaVarSet()` so an, dass `variant_id` plus mindestens eine von `quantile_score` oder `raw_score` für neue Objekte genügt, während Legacy-Objekte mit nur `score` übergangsweise validierbar bleiben. Numerische Validierung muss auf allen vorhandenen Score-Spalten greifen.
7. Setze `meta$active_score` auf echte Spaltennamen, also standardmäßig `quantile_score` und alternativ `raw_score`.
8. Passe `get_sc()` so an, dass für neue Objekte immer der echte aktive Spaltenname zurückgegeben wird und `score` nur als klar begrenzter Legacy-Fallback dient.
9. Refactore `av_set_active_score()` so, dass kein globales Stats-Wipe mehr erfolgt. Stattdessen soll der Score-spezifische Stats-Speicher explizit unter `stats$quantile_score[[analysis]]` und `stats$raw_score[[analysis]]` organisiert werden.
10. Passe alle Stats-Schreiber und -Leser auf den neuen Speicherpfad an. Hinterlasse keine Mischform aus altem Top-Level-Layout und neuem Layout.
11. Refactore Downstream-Code, der noch `score`, `gene`, `modality` oder `coords` hartkodiert erwartet, auf den neuen Vertrag oder auf klar definierte Legacy-Kompatibilität.
12. Belasse wissenschaftlich quantil-spezifische Logik explizit quantil-basiert. Ersetze nicht blind jeden Zugriff durch `get_sc(obj)`. Insbesondere prüfe Spezialfälle wie `n_sig_tracks` in [R/15_prioritization.R](R/15_prioritization.R#L92-L108).
13. Halte die öffentliche API so stabil wie möglich: `col_map` soll zunächst deprecatet, nicht sofort hart entfernt werden. Wenn `col_map` verwendet wird, darf es nur auf kanonische AlphaGenome-Spaltennamen mappen, nie auf Legacy-Aliasse wie `score`, `gene`, `modality` oder `coords`.
14. Implementiere eine explizite Übergangs-Kompatibilität für Legacy-Objekte, die noch `score` enthalten. Diese Kompatibilität muss klar begrenzt und testbar sein: neue Imports dürfen `score` nicht mehr erzeugen, Legacy-Objekte mit `score` bleiben aber vorerst lesbar.
15. Aktualisiere Dokumentation, NAMESPACE-relevante Roxygen-Texte, Beispiele, Manpages und alle betroffenen Tests.
16. Suche nicht nur in den hier aufgelisteten Dateien, sondern repo-weit in `R/`, `tests/testthat/` und `man/` nach Legacy-Annahmen zum alten Import- und Score-Vertrag.


## Constraints
- Lies zuerst [support/admin/ARCHITECTURE.md](support/admin/ARCHITECTURE.md), [support/admin/MISSION.md](support/admin/MISSION.md) und [support/admin/PROCEDURE.instructions.md](support/admin/PROCEDURE.instructions.md#L179-L181).
- Keine Berechnungslogik in Shiny oder Rmd verschieben; Shiny bleibt Adapter-Layer.
- Nutze explizite Namespaces wie `dplyr::select()`, wo Konflikte möglich sind.
- Arbeite testgetrieben.
- Behalte Hybrid-Scoring-Fähigkeit bei.
- Triff eine klare Migrationsentscheidung pro Altverhalten und dokumentiere sie.
- Ändere nicht nur den Import, sondern den gesamten betroffenen Package-Vertrag.

## Affected Files (estimated)
- [R/01_import.R](R/01_import.R#L27-L118): Importvertrag, `col_map`, `verbose`, Renaming-Logik
- [R/00_classes.R](R/00_classes.R#L10-L179): `new_AlphaVarSet()`, `validate_AlphaVarSet()`, `AlphaVarSet()`, `av_set_active_score()`, `av_get_scores()`
- [R/99_utils.R](R/99_utils.R#L123-L133): `get_sc()`
- [R/02_qc.R](R/02_qc.R#L14-L26): Score-/Gene-Spaltenzugriffe
- [R/04_gene_analysis.R](R/04_gene_analysis.R#L20-L42): `gene_name`-Migration
- [R/06_viz_distribution.R](R/06_viz_distribution.R): Score-/Grouping-Hotspots
- [R/06_viz_enrichment.R](R/06_viz_enrichment.R): Hybrid-Score-/Labeling-Hotspots
- [R/07_viz_genome.R](R/07_viz_genome.R): `gene`-/`coords`-Altannahmen
- [R/10_comparison.R](R/10_comparison.R): Stats-Reader/Writer und Score-Zugriffe
- [R/10_exports.R](R/10_exports.R): `coords`-/Intervall-Migration
- [R/13_exploration.R](R/13_exploration.R#L149-L186): Defaults und Gruppierungslogik
- [R/15_prioritization.R](R/15_prioritization.R#L92-L108): quantil-spezifische Sonderfälle
- [R/09_report_builder.R](R/09_report_builder.R#L780-L843): Report-Spalten und Drilldown
- [inst/shiny/AlphaVaR/app.R](inst/shiny/AlphaVaR/app.R#L700-L789): Score-Switching, Upload, Guard-Logik
- [R/globals.R](R/globals.R#L1-L16): NSE-Globals bereinigen
- [tests/testthat/test_import.R](tests/testthat/test_import.R)
- [tests/testthat/test_score_switching.R](tests/testthat/test_score_switching.R)
- [tests/testthat/test_upload.R](tests/testthat/test_upload.R#L91-L112)
- [tests/testthat/test_shiny.R](tests/testthat/test_shiny.R#L19-L24)
- weitere betroffene Tests in `tests/testthat`
- betroffene Manpages in `man/`

## Implementation Plan
1. Analysiere alle direkten und indirekten Leser/Schreiber des Import- und Score-Vertrags.
2. Schreibe oder erweitere zuerst Tests für den Zielvertrag:
   - Import mit nur `quantile_score`
   - Import mit nur `raw_score`
   - Import mit beiden Scores
   - echte AlphaGenome-Namen in `obj$data`
   - `quantile_score` als Default-`active_score` bei neuen Imports
   - `get_sc()` mit echten Spaltennamen
   - `get_sc()`-Fallback für Legacy-Objekte mit `score`
   - `av_set_active_score()` ohne Stats-Wipe
   - neues Layout `stats$quantile_score[[analysis]]`
   - neues Layout `stats$raw_score[[analysis]]`
   - deprecate-Verhalten von `col_map`
   - Legacy-`score`-Objekte bleiben übergangsweise benutzbar
3. Refactore den Kernvertrag in [R/01_import.R](R/01_import.R#L27-L118), [R/00_classes.R](R/00_classes.R#L10-L179) und [R/99_utils.R](R/99_utils.R#L123-L133).
4. Migriere danach alle Downstream-Funktionen systematisch auf den neuen Vertrag.
5. Passe Shiny und Report-Builder an, ohne Berechnungslogik in UI-Layer zu verlagern.
6. Bereinige Dokumentation, Test-Fixtures und Roxygen-Ausgabe.
7. Führe eine vollständige Impact-Analyse durch, damit keine Hartkodierung von `score`, `gene`, `modality` oder `coords` übersehen wird.

## Test Expectations
Mindestens folgende Bereiche müssen abgedeckt sein:
- [tests/testthat/test_import.R](tests/testthat/test_import.R)
- [tests/testthat/test_score_switching.R](tests/testthat/test_score_switching.R)
- [tests/testthat/test_upload.R](tests/testthat/test_upload.R#L91-L112)
- [tests/testthat/test_shiny.R](tests/testthat/test_shiny.R#L19-L24)

Zusätzlich müssen mindestens folgende Szenarien explizit abgedeckt sein:
- ein neuer Import mit `quantile_score` als Default-`active_score`
- ein neuer Import mit nur `raw_score`
- ein Legacy-Objekt mit nur `score`
- ein Stats-Schreiber und ein Stats-Leser im `quantile_score`-Branch
- ein Stats-Schreiber und ein Stats-Leser im `raw_score`-Branch
- mindestens ein Downstream-Plot oder eine Analyse pro Score-Modus
- aktualisierte Roxygen-/Manpage-Ausgabe ohne Legacy-Zielschema als Standard

Zusätzlich müssen betroffene Downstream-Tests aktualisiert oder ergänzt werden, wenn sie noch den Legacy-Vertrag hartkodiert voraussetzen.

Akzeptanzkriterien:
- `devtools::test()` vollständig grün
- `devtools::check()` ohne Errors, Warnings, Notes
- keine verbleibenden impliziten Default-Renames der AlphaGenome-Spalten
- konsistenter Zugriff auf den aktiven Score über echte Spaltennamen
- Stats-Zugriffe konsistent im neuen Layout
- dokumentierte Übergangs-Kompatibilität für Legacy-`score`
- synchronisierte Roxygen-/Manpage-Dokumentation zum neuen Standardvertrag

## Execution Protocol
Arbeite in kleinen, prüfbaren Schritten:
1. Tests zuerst
2. Kernvertrag refactoren
3. Downstream-Funktionen anpassen
4. Shiny und Reports anpassen
5. Dokumentation synchronisieren
6. volle Test- und Check-Runde
7. Impact-Analyse gegen verbleibende Legacy-Namen

## Decisions
- Paketweiter Refactor, nicht nur lokaler Import-Fix
- Übergangsweise Legacy-Kompatibilität für `score`
- `col_map` deprecaten statt sofort entfernen
- quantil-spezifische Wissenschaftslogik dort explizit lassen, wo fachlich erforderlich
