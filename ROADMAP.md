# ROADMAP.md

Lebender Stand: aktueller Fokus, nächste Schritte, offene Fragen.
Gesetzte Entscheidungen/Erkenntnisse stehen (datiert) in DECISIONS.md.

## Offene Punkte

### TAD-Integration ins Varianten-/Gen-Ranking (Betreuer-Vorschlag, 2026-07-03)
Analyse + zwei tragfähige Wege festgehalten in DECISIONS.md (2026-07-03).
Ideenstand, nichts implementiert.

- **Nächster Schritt:** Steuerung durch Betreuer einholen — Weg B, A oder beide?
- **Offene Frage:** TAD-Quelle? (4DN, ENCODE, tissue-matched Hi-C) und in welchem
  Genome-Build — muss zu den hg38-Ankern der `variant_id` passen.
- **Empfehlung (aus DECISIONS.md):** mit **Angle B** anfangen (CONTACT_MAPS-basiertes
  „architectural impact"-Kriterium in `av_prioritize()`) — kein externer Input,
  kein Build-Problem, nutzt eine sonst brachliegende AlphaGenome-Modalität.
  Danach **Angle A** (externe TADs als V2G-Schranke in `av_map_targets()`) als
  prinzipientreuer Ersatz der retired Distance-Decay.
- **Bei Umsetzung:** Red-Team-Punkte aus DECISIONS.md beachten (Genome-Build-Check,
  Grenzvarianten nur demoten statt filtern, NA-Handling des neuen Kriteriums).

### Neuer Viz-Typ: Gain/Loss-Anteilsbalken pro Gruppe (Directionality-Bar) (2026-07-03)
Beim Paper-Fix für Figure 3B als **One-off-ggplot** in `paper/make_figure2.R` gebaut
(gestapelter horizontaler Balken: Gain/Loss-Anteil der Tracks pro Modalität aus dem
signierten Raw-Score, sortiert nach Gain-Anteil). **Ist kein `av_plot_*`-Primitiv.**
Für die aktuelle Einreichung wieder auf den `av_plot_distribution`-Boxplot zurückgebaut
(Panel B = Magnitude; Richtung kommt aus `av_summarize` `direction_sign`/
`direction_consistency`). Vgl. [[project_heatmap_viz_wishlist]].

- **Einzubauen:** kompakter Directionality-Bar als Package-Plot. Der bestehende
  `av_plot_distribution(style="directionality")` (`.av_dist_directionality`,
  `R/11_viz_statistical.R`) liefert nur ein **facettiertes Histogramm pro Gruppe** —
  zu gross fürs Sub-Panel. Gebraucht wird ein **gestapelter Anteilsbalken pro Gruppe**
  (Gain grün / Loss rot, 0–100%), z.B. als neuer `style="direction_bar"` oder eigenes
  `av_plot_direction()`.
- **Datenquelle liegt schon vor:** `av_summarize` berechnet `direction_sign` und
  `direction_consistency` pro Gruppe — der Balken ist im Kern deren Visualisierung.
- **Nutzen:** direkte, skaleninvariante „gain-of-function"-Optik ohne die
  Raw-Score-Skalenspanne (6 Grössenordnungen) eines signierten Boxplots.
