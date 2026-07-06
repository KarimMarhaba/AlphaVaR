# DECISIONS.md

Append-only Entscheidungs- und Erkenntnis-Log (datiert, je Eintrag „was + warum").
Nie überschreiben. Offene Punkte/nächste Schritte stehen in ROADMAP.md.

---

## 2026-07-03 — TAD-Integration: Verortung und tragfähige Wege (Analyse, noch nicht implementiert)

**Anlass:** Betreuer-Vorschlag (Dasmeh), TAD (Topologically Associating Domains)
mit dem Gen-/Varianten-Ranking zu verbinden.

**Gesetzte Erkenntnisse aus der Code-Analyse (verifiziert am Beispiel-CSV + R/):**

- TAD passt strukturell an **genau einer** Stelle: der V2G-/Target-Schicht
  `av_map_targets()` (R/08_evidence.R), die `$stats$targets[["variant_id"]]`
  schreibt und `av_prioritize()` speist.
- `av_map_targets()` ordnet `target_gene` / `all_target_genes` / `evidence_tier`
  **ohne jede räumliche Schranke** zu. `all_target_genes` kann cross-boundary
  Kandidaten enthalten (biologisch unplausibel). Die frühere Distance-Decay-
  Gewichtung ist **retired**; `distance_to_tss` ist nur noch informativ. TAD-
  Ko-Mitgliedschaft ist der biologisch korrekte Ersatz für die Decay (Reichweite
  ist durch insulierte Domänen begrenzt, nicht durch ein kb-Fenster).
- **AlphaGenome liefert `CONTACT_MAPS` direkt im CSV** (`scorer = ContactMapScorer()`,
  56 Zeilen im Beispiel): pro Variante × 4DN-Hi-C-Biosample ein Skalar
  (`quantile_score` 0.31–0.92 im Beispiel), wie stark/selten die Variante die
  lokale 3D-Kontaktkarte im ~1-Mb-Fenster umbaut. **Dieses Signal konsumiert
  bisher nichts im Package.** Misst „remodelt Kontakte", NICHT „bricht Grenze"
  (aggregiert übers Fenster, keine explizite Boundary-Annotation) — nicht als
  literale TAD-Grenze überverkaufen.
- Die Overlap-Maschinerie (Variante × Intervall via `.parse_variant_to_gr` +
  `GenomicRanges::findOverlaps`) existiert schon in `av_annotate_regions()`
  (R/04_annotation.R). Ein TAD-Overlap ist ein dünner Wrapper darum, keine neue
  Groß-Funktion.

**Zwei Wege (komplementär):**

- **Angle A — TAD als V2G-Schranke (externe Annotation).** `av_annotate_tads()`
  setzt `tad_id`; `av_map_targets()` bekommt `target_gene_in_tad`-Flag + Demotion
  cross-boundary Kandidaten; `evidence_tier` verfeinert (Tier 1 + same-TAD =
  höchste Konfidenz). Wirkt auf *welches Gen*. Voraussetzung: kuratierte,
  build-gematchte TAD-Quelle + TSS-Koordinaten der Kandidatengene (TxDb, den
  `av_annotate_genes()` schon lädt).
- **Angle B — CONTACT_MAPS als intrinsisches „architectural impact"-Kriterium.**
  Per-Variante aggregierter `quantile_score` der CONTACT_MAPS-Tracks → neues
  Kriterium in `av_prioritize()` neben strength/specificity/breadth. Wirkt auf
  *welche Variante*. Fast gratis (Signal liegt schon in `$data`,
  `av_element_summary` kann aggregieren).

**Empfehlung:** Beide, gestaffelt, **mit B anfangen** — billigster, novellster,
am wenigsten annahmenbehafteter Schritt (keine externe Datei, kein Build-Problem,
nutzt eine sonst brachliegende Modalität); starkes Framing „AlphaGenome sagt aus
sich heraus etwas über 3D-Architektur". A ist die prinzipientreue Vervollständigung
der retired Decay, braucht aber eine TAD-Quelle als Voraussetzung.

**Red-Team-Risiken (vor Bau beachten):** TADs zelltyp-spezifisch (nur grober
Prior); Genome-Build-Falle (TAD-BEDs oft GRCh37 vs. hg38-Anker → `findOverlaps`
ohne Build-Check = stiller Garbage); Grenzvarianten → kein Hard-Filter, nur
Demotion; NA-lastiges neues Kriterium interagiert mit `na.rm`-Mittel + Pareto-
Min-Imputation in `av_prioritize()`.

**Status:** Ideenstand, nichts gebaut. Wartet auf Steuerung (Weg + TAD-Quelle)
durch den Betreuer. Offener Punkt in ROADMAP.md.

---

## 2026-07-03 — PD-Feedback vollständig eingearbeitet; Regressionen durch den Rewrite gefixt

**Anlass:** Nach dem AlphaVarIndex→transparentes-Ranking-Rewrite (Commits 953770e/05e6c9c)
war ein Teil des PD-Feedbacks (11./15.06.) im `application_note.pdf` nicht mehr sichtbar.
Alle handschriftlichen Annotationen (`AlphaVaR_manuscript_PD_11-06-2026.pdf`) neu eingelesen
und gegen den aktuellen Entwurf geprüft (unabhängiger Audit-Workflow + paper-style).

**Ergebnis des Audits:** Alle ~30 PD-Punkte sind adressiert oder durch den Index-Rewrite
legitim obsolet (parameter d, weighted index, Shiny-Slider, „The AlphaVaR Index"-Naming).
Zwei echte, vom Rewrite verursachte **Regressionen** gefunden und behoben:

- **Abstract-Zitate reingerutscht** (`[@benjamini1995]`, `[@bauer2013]`) — PD H1 wollte
  zitatfreie Abstracts (Bioinformatics-Konvention). Entfernt; Benjamini-Zitat in den
  Implementation-Body verschoben, Referenzliste bleibt vollständig.
- **Figuren-Feedback nicht umgesetzt:** Panel-D-x-Achse (PD: „limit the x-axis range")
  auf 0.6–1.0 gezoomt; Figure-1-Overlap (Label-Streifen über Tabellenzeilen) gefixt;
  Overview-Typo „scoreVariant CSV"→„variant scoring CSV"; letzter „export"→„output/returned".

**Entscheidung Figure 3 Panel B (Domänen-/Richtungs-Fehler, publikationswirksam):**
Text/Caption behaupteten eine gerichtete „gain"-Wirkung, Panel B plottete aber den
**absoluten Quantil-Score** (vorzeichenlos, falsche Domäne) — konnte „gain" nicht belegen.
Autoren-Intention (Caption sagt „gain") ist ein Richtungs-Panel. **Gewählt (Option 1,
dem Nutzer vorgelegt; bei Abwesenheit nach Empfehlung ausgeführt):** Panel B neu gebaut als
Gain/Loss-Anteilsbalken pro Modalität aus dem **signierten Raw-Score**. Datenbeleg: Gain
ist in **allen 11** Modalitäten Mehrheit (min. 77.6% CAGE; Splice/Contact 100%). Caption B
von „magnitude" auf „direction" angepasst. Verworfene Alternative: Panel behalten +
Text/Caption auf Magnitude umschreiben (schwächt die Gain-of-function-Evidenz). Reversibel;
falls PD lieber die Magnitude-Boxplots will, `make_figure2.R` pB zurückbauen.

**Verifikation:** Alle Figuren neu generiert, PDF neu gerendert, jede Seite visuell geprüft;
Compile sauber (0 Float-Warnungen, 0 undefinierte Referenzen/Zitate). Body 2035 W (≈ Median).
Nicht committet — Änderungen liegen im Working Tree zur Durchsicht.

**Offen/optional (kein Blocker, Autoren-/PD-Entscheidung):** 3 Figuren statt Bioinformatics-
Median 1 (bewusst, H29, mit PD abzustimmen); Intro-Zitationsdichte niedrig; CADD/REVEL/
AlphaMissense in Discussion ohne Zitat; dedizierte Negativ-Kontroll-Variante (H22).

---

## 2026-07-06 — Figure 3 Panel B zurück auf Boxplot; Figure 1A als echter CSV-Ausschnitt

**Panel B (auf Nutzerwunsch):** Der Directionality-Balken-One-off wurde entfernt und Panel B
wieder auf den `av_plot_distribution`-Magnitude-Boxplot (|quantile| pro Modalität, Package-Plot)
zurückgebaut; Panel E auf `ylim c(0.6,1)` wie D angeglichen. Text/Caption nach der Logik aus
`notebooks/exploration_pipeline.Rmd` angepasst: Panel B = Magnitude; die Gain-Richtung kommt aus
`av_summarize` `direction_sign` (+1 in allen 11 Modalitäten) / `direction_consistency` (ATAC 96%),
nicht mehr aus dem Panel. Unabhängig verifiziert (GO). Der fehlende Package-Plot-Typ
(Gain/Loss-Anteilsbalken) ist als To-Build in ROADMAP.md notiert.

**Figure 1 Panel A (auf Nutzerwunsch):** Die frühere, kuratierte 5-Spalten-Tabelle wurde durch
einen **echten Ausschnitt des Output-CSV** ersetzt: alle 25 Original-Spalten (aus `obj$data`,
das die Original-Spalten/-Reihenfolge behält), ~10 reale Zeilen quer über output_types
(ATAC/CHIP_TF/CHIP_HISTONE/RNA_SEQ/SPLICE_JUNCTIONS), damit die zeilenweise Spalten-Sparsity
sichtbar wird, + Ellipsis-Zeile. Gerendert als ggplot-Grid mit vertikalen In-Plot-Spaltennamen
(nicht als Screenshot → reproduzierbar im R-Pipeline, Vektor-Qualität, echte Daten). Caption
entsprechend generalisiert. Compile sauber (Figure-3-out.width 0.85→0.84 gegen 3.7pt-Float).

*Nachtrag (Folge-Feedback):* Ausschnitt auf **RNA_SEQ-Zeilen mit gefülltem `gtex_tissue`,
eine je distinktem Gen** umgestellt (statt output_type-Mix) — so bleiben nur 4 strukturell
nicht zutreffende Spalten leer (junction_Start/End, transcription_factor, histone_mark),
sonst ist jede Zelle gefüllt („kaum leere Zellen"). Panel A per `wrap_elements(full=)` als
freies **Vollbreiten**-Element (Rmd `out.width="1\linewidth"`), damit es nicht an Panel Bs
y-Achsen-Inset ausgerichtet wird und die Textbreite voll nutzt (bessere Lesbarkeit). Zelltext
auf 7 Zeichen, Schrift 1.45.

---

## 2026-07-06 — Figure 1A: Placeholder + Entscheidungs-PDF (3 Optionen), av_plot_flow recovered

**Anlass:** Nutzer unsicher wegen Figure 1A (der Roh-CSV-Tabelle) — will die Intro-Visualisierung
mit Kollegen entscheiden.

- **Manuskript:** Panel A durch eine gestrichelte Placeholder-Box ersetzt (`make_figure_intro.R`
  erzeugt zusätzlich `figures/figure_intro_placeholder.pdf`; Rmd `problem`-Chunk zeigt darauf).
  **Panel B (Tracks per modality) bleibt** (Nutzer sagte „Figure 1A", nicht die ganze Figur).
  `figure_intro_problem.pdf` (der echte 25-Spalten-Ausschnitt) bleibt erhalten für das Options-PDF.
- **Entscheidungs-PDF** `paper/figure1_intro_options.pdf` (3 Seiten, je 1 Plot + 1 Beschreibungssatz,
  sonst nichts — so gewünscht): (A) Roh-Tabelle (der gerenderte 25-Spalten-Ausschnitt),
  (B) ungruppierte Score-Distribution aller 71.420 Tracks mit 0.95-Seltenheitsschwelle,
  (C) Flow/Alluvial über **alle** Metadaten-Spalten (`av_plot_flow` mit 8 Achsen: output_type,
  biosample_type, biosample_life_stage, data_source, gene_type, gene_strand, endedness,
  genetically_modified; `drop_na=FALSE` → „(missing)"-Strata; entspricht dem originalen
  `axes="all"` — das „riesige, über alle Spalten"-Ding, NICHT nur 2 Achsen). Gebaut von
  `paper/make_figure1_options.R` (kombiniert per `pdfunite`).
- **`av_plot_flow` recovered:** war nie im Git, aber in der Claude-Session-History (Task „Build flow
  diagram function for cross-column element relationships"). Vollständig aus dem Transcript
  extrahiert nach `paper/av_plot_flow.R` (Konstanten + Helper + statischer Alluvial-Renderer +
  networkD3-Sankey + Hauptfunktion `av_plot_flow(obj, axes, anchor, color_by, weight, balance_by,
  top_n, …)`). **Ein Bug gefixt:** `if (anchor %in% axes)` erroriert mit `anchor=NULL` →
  NULL-Guard ergänzt. Nutzt Package-Internals via `load_all()` (get_sc, av_theme_alpha,
  .balanced_unit_means, .av_scaled_size). Noch NICHT ins Package zurück — erst wenn Alluvial
  als Intro-Viz gewählt wird. Unterscheidet sich vom geplanten Directionality-Bar in ROADMAP
  (das ist gain/loss-Anteil pro Gruppe; av_plot_flow ist cross-column Flow).

*Nachtrag (Korrektur nach Feedback):* (a) Option A ohne Panel B (nur die 25-Spalten-Tabelle).
(b) Der History-Plot ist `av_plot_flow(obj, axes="all")` — nicht 2 oder 8 explizite Achsen.
Daher die **finale** Funktionsversion recovered: Helper `.av_flow_auto_axes` löst `axes="all"` und
wählt exakt die **14** History-Spalten (variant_id, gene_strand, endedness, genetically_modified,
track_strand, data_source, biosample_type, gene_type, output_type, biosample_life_stage,
Assay title, variant_scorer, gene_id, gene_name); `node_style="label"` (schmale Strata + Label-Chips,
`.av_flow_node_layers`); `drop_na=FALSE`-Default; abgewinkelte x-Achsen-Labels. Für „kein
Text-Overlap": Label-Kürzung `.av_flow_trunc` (24 Zeichen — nötig für die 80-Zeichen
variant_scorer-Strings) + große Fläche (26×15 in). `fct_lump_n` lumpt gene_id/gene_name NICHT
(fast gleiche Counts → Ties behalten alle), daher viele Gen-Labels — per Fläche+Kürzung aber
overlap-frei getrennt. NULL-Guard-Fix bleibt.
