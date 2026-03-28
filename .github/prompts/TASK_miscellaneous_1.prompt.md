---
mode: agent
---
Führe "Prompt A - Quick Fixes" basierend auf unserer Roadmap durch. Lade dir zunächst die exakten Beschreibungen und Akzeptanzkriterien für die folgenden Tasks aus der `MISSION.md` in deinen Kontext:

1. **Task 19 (Hybrid Plot Validation):** Korrigiere die X-Achsen-Sättigungslogik in `av_plot_comparison()`.
2. **Task 13 (Reactive Calculation Logic):** Implementiere die Logik für "On-the-fly Berechnung vs. Placeholders" in der Shiny-App bzw. in den Reports.
3. **Task 17 (Interactive Visualization):** Überprüfe den aktuellen Stand und migriere verbleibende statische Plots auf `plotly` oder `highcharter`.

Vorgaben für die Ausführung:
- Bearbeite die Tasks strikt sequenziell (19 -> 13 -> 17). 
- Halte dich exakt an die Vorgaben in `PROCEDURE.instructions.md`.
- Führe für jeden abgeschlossenen Task die notwendigen Tests durch.
- Ein Task gilt erst als abgeschlossen, wenn `devtools::check()` lokal ohne Errors oder Warnings durchläuft.
- Aktualisiere die `ARCHITECTURE.md`, falls sich architektonische Entscheidungen (besonders bei Task 13 und 17) ändern.
- Erstelle nach Abschluss aller drei Tasks einen kurzen Validation Report und bereite den Commit vor. Warte auf mein "APPROVED", bevor wir den Audit-Loop schließen.