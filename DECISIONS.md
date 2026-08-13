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

## 2026-07-13 — Carlo Majs Kommentar-Review beantwortet (paper/CM_comment_responses.*)
CM lieferte application_note_CM.pdf mit 27 inhaltstragenden Kommentaren (25 Highlight-Kommentare
+ 2 Streichungen; 1 leere FreeText-Box ignoriert). Antworttabelle erzeugt via Workflow: pro
Kommentar ein Opus-Recherche-Agent (Codebase + Internet) + ein unabhängiger Opus-Verifikations-
Agent; Endfassung = verifizierte/korrigierte Spalten. Deliverable: paper/CM_comment_responses.pdf
(A3 quer, 6 S.), .html, .md. Unabhängige Schlusskontrolle: alle 27 vorhanden; 124 file:line-Refs +
27 URLs geprüft, keiner fehlend/außerhalb Bereich.
Substanzielle (nicht bloß Wortwahl-) To-dos für die nächste Revision:
- #1/#7: "genome-wide rarity"/"how rare" = quantile_score-Perzentil (Rang gegen common-variant-
  Hintergrund, AlphaGenome-FAQ), NICHT Allelfrequenz; Referent wiederherstellen, raw/quantile-
  Dualität nicht verschmelzen.
- #5 (Nutzer-Korrektur): specificity index ist spalten-agnostisch (av_calc_specificity across =
  beliebige Spalte, R/07_specificity.R:4,50-57), NICHT gewebe-spezifisch; korrektes Wort = "element"
  (top_element/n_elements). Abstract + Implementation-Einleitung ("at the level of tissues",
  Rmd:122-123) generalisieren, Gewebe nur als Beispiel; durch den GANZEN Text propagieren.
- #8 (Nutzer-Korrektur, frühere Antwort war überzogen): "non-coding" (Rmd:75) überrestriktiv → AG
  scored jede Variante. Aber av_map_targets deckt Multi-Gen NICHT allgemein ab: es ist Pro-Variante-
  V2G (ein target_gene; all_target_genes/n_target_genes nur in Tier 1 = gegatete, biotyp-fähige Gene,
  R/08_evidence.R:11-51,62-108), KEIN Ranking aller Intervall-Gene. Fig-2F-Multi-Gen-Panel ist
  av_summarize über gene_name, nicht av_map_targets — nicht vermengen.
- #11: Multiallelik-Handling ist AlphaVaR, nicht AG → in Intro ziehen; Faktor-Kompression (track-
  count) von Allel-Gruppierung entkoppeln.
- #12: P-Werte NICHT "uninformativ" nennen → MTC ggf. überkonservativ + Effektstärken geben
  Richtung.
- #16: "as the application shows" mit konkretem Figure-Verweis (2C/2D) belegen.
- #19: "conditional" umformulieren + Rang-Objekt (Varianten, nicht Gewebe) explizit machen; löst
  CMs Tau-Widerspruch (av_prioritize rankt variant_id; Tau ist per-Varianten-Kriterium).
- #24 (CM-Faktencheck korrekt): rs1427407 ist intronisch zu BCL11A → Tier-1-Call erwartbar; KEIN
  erfundenes "näheres Pseudogen"-Beispiel einbauen (RPS12P3/NONOP2 ~446 kb, weiter als BCL11A).
- #25: "no existing tool" abschwächen; alphagenome-viewer als existierendes (nur Viz-)Tool zitieren.
- #26 (Streichung akzeptieren): CADD/AlphaMissense sind supervised, kein "heuristic ranking" →
  Satz widerspricht eigener Novelty-Positionierung.
- #27: Kein Tag existiert bisher (DESCRIPTION 0.0.0.9000) → vor Submission Version + Zenodo-DOI.

## 2026-07-14 — CM-Kommentare im Manuskript umgesetzt (Workflow + Haupt-Loop)
Alle 27 CM-Punkte abgearbeitet. Umsetzung: Workflow mit 27 Resolve-Agenten (je präziser,
verifizierter Edit-Spec) → Apply/Control/Render-Agenten liefen unter Plan-Modus und verweigerten
Schreiben; daher die Edits race-frei im Haupt-Loop angewendet (scratchpad/apply_edits.py), inkl.
kohärenter Komposition der Überschneidungs-Cluster: Superlativ 54/91/175 → „lead common variant"
(91 unverändert, [@bauer2013] erhalten); #5/#13/#14 zu einem Satz; #17/#18 zu einem Tier-Satz
(all_target_genes + Distanz-nicht-gewichtend); #15/#23 als globales „tissue-concentrated"→
„tissue-specific" (3×, inkl. Figure-Caption). Entscheidung: MEINE verifizierte Fassung angewendet
(nicht CMs wörtlicher Vorschlag, wo abweichend) — vom Nutzer freigegeben.
Zusätzlich: references.bib um @misc{alphagenome_viewer} ergänzt (#25); 3 Figure-Chunks
format-abhängig gemacht (knitr::is_latex_output() → .pdf/.png) für die docx.
Nicht-Text-Aufgaben → tasklist.md: TASK_44 (95%-CI/SE für Odds Ratios in av_calc_enrichment, #22),
TASK_45 (Release-Tag + Zenodo-DOI, #27). Reply (#24/#10): keine Manuskript-Änderung nötig.
Deliverables: paper/application_note.pdf (normal, 9 S.), .docx (Figuren als PNG), und
paper/application_note_annotated.{Rmd,pdf} (gelb markierte Änderungen + Randnotizen CM#N + Grund,
nur zum Verständnis). Antworttabelle CM_comment_responses.* um 5. Spalte „Geänderte Textstelle"
(klickbarer vscode://file-Link bzw. tasklist/Reply-Hinweis) erweitert.
R 4.6 rmarkdown/bookdown/knitr in ~/R/x86_64-pc-linux-gnu-library/4.6 installiert (Posit-Binary,
noble); LaTeX changes/todonotes/soul via tlmgr (nach tlmgr update --self).

## 2026-07-30 — PD-Feedback 15.07. extrahiert; einfache Korrekturen eingebaut
Quelle: `paper/application_note_PD_15.07.2026.docx` (Word-Kommentare + Tracked Changes,
2026-07-14 18:22–19:12 UTC). Vollständige Extraktion in `paper/PD_notes_15.07.md` (+ PDF):
4 Randkommentare (C56/C61/C62/C71), 4 eingefügte `(PD: …)`-Aufträge, 127 Tracked-Change-Ops
in 15 Absätzen, plus 8 daraus abgeleitete Stilregeln (A1–A8) und 9 Folgewirkungen (E1–E9).

Eingebaut in `application_note.Rmd` (14 Stellen): Abstract-Problemsatz + „CSV"→„output" +
Semikolon-Liste→„We propose"; Intro „This data richness can also make biological
interpretations challenging" + positive Aufgabenformulierung; „CSV file"/Streichung „most of
them uninformative" (C56); „next to"→„with"; „To this end," + Streichung „Conditioning
matters:" (C61); „which variant" + „this task" (C62); „the distance to the transcription start
site"; PD-Ausblicksatz am Case-Study-Anfang; „over- or under-represented"; Kausal→Konsistenz
bei der Richtungsaussage; TF-Absatz gestrafft; „and only three of them are protein-coding,
namely …"; Discussion-Eröffnung + „without the need for programming".

Abgrenzungskriterium: eingebaut nur, wo PD wörtlichen Ersatztext geliefert hat UND keine
Reparatur an anderer Stelle nötig wird. Nicht eingebaut (Vorlage an den Nutzer):
E1 Gap-Statement P13 ↔ „fills this gap" P14; E3 Streichung der Konditionierungs-Begründung
(P37) ↔ Fazit + Fig. 3.1C; E4 Streichung „pooled ranking nur Platz 6" (P41); E7 Streichung der
Benchmark-Begründung; E8 Streichung „priority rank is not a significance statistic";
C71+P22 Pareto-Front (Rechenweg erklären); P33 gain-of-function/„lesion"; P40 Umbau
Target-Gene-Absatz; E2 „uninformative" in Fig.-1-Caption + Case-Study-Fazit.
Nicht übernommen: PDs „in the memory" (unidiomatisch). PD-Tippfehler still korrigiert:
prioriotization, assay→assays, robut, to prioritized.

## 2026-08-03 — PD-Feedback 15.07. vollständig aufgelöst
Alle 4 Kommentare, 4 `(PD: …)`-Aufträge und alle Tracked Changes sind adressiert; E1–E9 aufgelöst.

Auflösungsprinzip für die beiden Konflikte E3/E4: PD streicht nicht die Befunde, sondern die
Wertung („a naive Tau missed the tissue", „the gene-level signal was indirect … Still …").
Die Befunde kehren als gemessene Werte zurück, die Wertung entfällt — Tau 0.06 (ATAC) bis 0.30
(DNase) aus supplementary/S1_per_modality_tau.csv; „pooling all tissues placed it sixth, behind
neighbouring pseudogenes" aus notebooks/BCL11A_case_study.md:260. Damit sind A1/A4 erfüllt und
die fünf Stellen, die sich auf den Kontrast berufen (Case-Study-Fazit, Limitations, Suppl. S1),
haben wieder ein Antezedens.

Zwei eigene Entscheidungen, abweichend von PDs ersatzloser Streichung: Benchmark-Begründung
gegen CADD/REVEL/AlphaMissense (E7) und „priority rank is not a significance statistic" (E8)
sind in den Limitations-Absatz verschoben statt gestrichen. Dort stören sie PDs Positivwendung
in der Discussion nicht, bleiben aber als Absicherung gegen erwartbare Reviewer-Einwände
erhalten.

Weiteres: P12 und der tote Bezug „fills this gap" in einem Zug gelöst („an R package for the
biological interpretation of AlphaGenome output"); Pareto-Front nach C71 mit Rechenweg und
Zweck definiert (Nicht-Dominanz über K Kriterien, wird zusammen mit dem mittleren Rang gelesen);
gain-of-function/„lesion"-Satz gestrichen (P33), Fazit auf „enhancer with increased predicted
activity" angeglichen; Ziel-Gen-Absatz beginnt mit av_map_targets() (P40), durchgehend
Präteritum. C56 auch in Figure-1-Caption und Case-Study-Fazit durchgezogen (E2).
Rhetorik entfernt: beide „rather than hiding"-Formulierungen, „The recovered signal stood out
against this internal negative background", „AlphaVaR discriminating rather than flagging
everything", „deliberately … incommensurable signals", Ankündigungs-Doppelpunkte „set the
direction:" und „A descriptive ranking was needed here:" (C61 gilt laut PD für alle Vorkommen).
Deliverable: paper/application_note.pdf (8 Seiten, 0 Fehler, alle Seiten visuell geprüft).

## 2026-08-03 (Korrektur) — Grundsatz: nur von PD angemerkte Stellen ändern
Der Eintrag von heute weiter oben beschreibt einen Stand, der auf Anweisung zurückgenommen wurde.
Gültig ist: Am Manuskript wird nur geändert, was Pouria markiert oder kommentiert hat. Eigene
Stil-, Konsistenz- und Rhetorik-Korrekturen an nicht angemerkten Stellen sind zurückgesetzt,
ebenso das Zurückholen von Befunden, die PD gestrichen hat (Tau-Kontrast, pooled gene-level
ranking), und das Verschieben von E7/E8 in die Limitations.

Verbleibende Aenderungen gegenueber dem vom Nutzer uebergebenen Stand, alle PD-gedeckt:
C71 + P22 (Pareto-Front formal definiert, Gl. (2) Dominanz und Gl. (3) Front; Wert-Satz mit
"rather than hiding it" entfernt), P33 (gain-of-function/"lesion"-Satz gestrichen, Fazit auf
"enhancer with increased predicted activity" angeglichen), P40 (Ziel-Gen-Absatz beginnt mit
av_map_targets()), Tippfehler "to prioritized" -> "to prioritize" in PDs eigenem Einschub.

Bewusst nicht repariert, weil an nicht angemerkten Stellen: "fills this gap" ohne Antezedens;
fuenf Stellen, die sich auf den mit P37 gestrichenen Tau-Kontrast berufen; "14 of 34 tissues"
ohne Gegenpol; fehlende Benchmark-Begruendung. Belege, falls die Befunde zurueckgeholt werden:
supplementary/S1_per_modality_tau.csv (Tau 0.06 ATAC bis 0.30 DNase),
notebooks/BCL11A_case_study.md:260 (pooled gene-level ranking Platz 6).

P12 ("try to show that AlphaVaR helps biological interpretation of AlphaGenome") bezieht sich
laut Nutzer auf die Figure-1-Panel-A-Wahl, nicht auf den Intro-Text. Drei Optionen liegen in
paper/figure1_intro_options.pdf. Offen.

## 2026-08-03 (final) — Stil- und Konsistenzkorrekturen wieder freigegeben
Der Korrektureintrag darueber ist ueberholt: Stil- und Konsistenzkorrekturen sind auf Nutzer-
Freigabe wieder eingebaut. Endstand = Fassung "alle PD-Punkte aufgeloest" plus zusaetzliche
Rhetorik-Bereinigung.

Neu gegenueber dem ersten Durchgang: alle "X, not Y"- und "X rather than Y"-Konstruktionen
entfernt (Nutzer-Vorgabe, AI-typische Rhetorik). Betroffen: "It ranks variants, not tissues" ->
"The unit ranked is the variant"; "orders variants ... by predicted molecular effect, not by
phenotype-level association" -> zwei Saetze, Phenotype-Ebene als eigene Aussage; "follows the
predicted functional signal rather than position" -> Halbsatz gestrichen; "recovered by
modality-conditioned specificity, not by a pooled Tau" -> "by reading specificity within the
signal-defining modality"; "deliberately does not collapse incommensurable signals" -> "does not
collapse the criteria". Ausserdem C61-Ankuendigungsmuster "set the direction:" und "A descriptive
ranking was needed here:" aufgeloest, Redundanz zwischen "We asked four questions" und PDs
Ausblicksatz entfernt, C56 in Figure-1-Caption und Intro durchgezogen.

Pareto-Front nach C71 formal: Gl. (2) Dominanz u > v gdw. r_k(u) >= r_k(v) fuer alle k und
r_k(u) > r_k(v) fuer mindestens ein k; Gl. (3) Front als Menge der nicht dominierten Varianten.
Beantwortet PDs Vermutung ("variant might optimize two properties at the same time") explizit.

Offen: P12 (Figure-1-Panel-A-Wahl). Drei Optionen in paper/figure1_intro_options.pdf; keine
zeigt bislang, was AlphaVaR aus dem Rohoutput macht.

## 2026-08-03 — Figure 1 neu gebaut (P12)
PDs Notiz "try to show that AlphaVaR helps biological interpretation of AlphaGenome" bezog sich
auf die Panel-A-Placeholder-Entscheidung. Keine der drei Optionen in figure1_intro_options.pdf
erfuellte den Auftrag: Tabellenauszug, Score-Histogramm und 14-Achsen-Alluvial zeigen alle nur
den Rohzustand. Das Histogramm arbeitet zusaetzlich gegen die Problemdarstellung, weil es eine
sauber interpretierbare Verteilung zeigt und die Struktur der Ausgabe auf eine Achse kollabiert.

Neue Figur (paper/make_figure1_intro.R -> figures/figure1_intro.{pdf,png}): derselbe Datensatz,
dieselbe Top-5%-Schwelle, zwei Zaehlweisen.
  A: Treffer je Modalitaet absolut -> RNA_SEQ fuehrt mit 348, weil es 37.224 der 71.420 Tracks
     stellt. ATAC liegt auf Platz 4.
  B: dieselben Treffer geteilt durch die Trackzahl der Modalitaet -> ATAC fuehrt mit 17,8 %
     gegen 1,3 % Hintergrund. RNA_SEQ faellt auf 0,9 %, also Hintergrundniveau.
Damit zeigt die Einleitungsfigur an einer Zahl, dass die naive Lesart die Chromatin-Biologie des
Enhancers verfehlt und die Normierung sie zurueckholt. Nimmt Figure 3A nicht vorweg: dort steht
der Fisher-Test mit log2 OR und Signifikanz, hier nur die Motivation ohne Test.
Panel B der alten Figur (tracks per modality) ist entfallen; die Trackzahlen stehen jetzt als
Label an den Balken in Panel A. Die Placeholder-Dateien figure_intro_placeholder.* und
make_figure_intro.R bleiben unveraendert liegen.

Umgebung: ggplot2, dplyr, patchwork (+ Abhaengigkeiten) fuer R 4.6 aus dem Posit-Binary-Repo
nachinstalliert; die vorhandenen 4.5-Bibliotheken sind ABI-inkompatibel (rlang: undefined symbol
SETLENGTH). Vier verwaiste 00LOCK-Verzeichnisse (httpuv, pak, vroom, websocket) aus frueheren
abgebrochenen Installationen entfernt, weil sie die Installation blockierten. Unter R 4.6 fehlen
weiterhin shiny, vroom, httpuv, pak, also auch devtools::load_all und av_run_shiny; die Figur
wird deshalb ohne load_all gebaut (read.csv + source("R/90_utils.R") fuer av_theme_alpha).

## 2026-08-03 — Figure-1-Gegenentwurf verworfen
Der Eintrag darueber ist zurueckgenommen. Die gebaute Figur (absolute Trefferzahl je Modalitaet
gegen tracknormierte Trefferquote) hat dem Nutzer nicht gefallen; make_figure1_intro.R und
figures/figure1_intro.{pdf,png} sind geloescht, der Chunk im Rmd steht wieder auf
figure_intro_placeholder.

Stand: P12 offen, Panel A weiterhin Placeholder. Bekannt ist bisher nur, was nicht traegt --
die drei Optionen aus figure1_intro_options.pdf (Tabellenauszug, Score-Histogramm,
14-Achsen-Alluvial) und der Zaehlweisen-Kontrast. Kriterium fuer den naechsten Versuch vor dem
Zeichnen mit dem Nutzer klaeren.

Die fuer R 4.6 nachinstallierten Pakete (ggplot2, dplyr, patchwork + Abhaengigkeiten) bleiben
installiert.

## 2026-08-03 — Figure 1 Panel A: CSV-Auszug (P12 erledigt)
Panel A ist jetzt ein Auszug der Rohdatei, gebaut von paper/make_figure1_intro.R:
zehn echte Zeilen, je eine pro Modalitaet in Dateireihenfolge (ATAC, DNASE, CHIP_TF,
CHIP_HISTONE, CAGE, RNA_SEQ, SPLICE_JUNCTIONS, SPLICE_SITE_USAGE, CONTACT_MAPS, PROCAP),
plus Fortsetzungszeile. Gezeigt sind 9 der 25 Spalten: links variant_id, output_type,
biosample_name, Assay title, gene_name, transcription_factor, histone_mark; dann eine
Ellipsen-Spalte "+16 more"; rechts raw_score und quantile_score, blau hinterlegt.
Spaltenbreiten richten sich nach dem laengsten Zellinhalt inklusive Kopfzeile, lange Werte
werden mit … gekuerzt. Panel B (Tracks je Modalitaet) unveraendert uebernommen.

Warum eine Auswahl statt der ersten zehn Zeilen: die Datei beginnt mit lauter ATAC-Zeilen, so
dass weder die Modalitaetsvielfalt noch die duenn besetzten Annotationsspalten (gene_name 78,8 %,
transcription_factor 9,1 %, histone_mark 6,3 %) sichtbar wuerden. Die Caption sagt "one per
modality", die Werte sind unveraendert aus der Datei.

Detail: read.csv macht aus der Spalte "Assay title" ein "Assay.title"; die Kopfzeile in der
Figur zeigt den echten Namen aus der Datei.

## 2026-08-03 — R 4.6.1: vollstaendige Paket-Neuinstallation fuer die Shiny-App
Die Shiny-App liess sich nicht starten: R war auf 4.6.1 aktualisiert, saemtliche 277 Pakete
lagen noch unter ~/R/x86_64-pc-linux-gnu-library/4.5. Der Ladefehler war
"rlang.so: undefined symbol: SETLENGTH" — ein ABI-Bruch, 4.5-Binaries sind unter 4.6
grundsaetzlich nicht ladbar, ein .libPaths()-Fallback auf die alte Bibliothek hilft nicht.

Behoben durch Neuinstallation der AlphaVaR-Laufzeit in ~/R/x86_64-pc-linux-gnu-library/4.6
(184 Pakete): CRAN ueber den Posit Package Manager
(https://packagemanager.posit.co/cran/__linux__/noble/latest), Bioconductor ueber
BiocManager. Die 4.5-Bibliothek bleibt unangetastet.

Stolperstein fuer kuenftige Laeufe: mit options(Ncpus > 1) kollidieren parallele
Installationen am Verzeichnis-Lock ("failed to lock directory"), wodurch ganze
Abhaengigkeitsketten (glue -> shiny -> devtools) stillschweigend ausfallen. Der zweite,
serielle Durchlauf (Ncpus = 1) hat die Luecken geschlossen. Kompiliert wird trotz P3M-URL
teilweise aus Source, da fuer R 4.6 noch nicht alle noble-Binaries vorliegen.

## 2026-08-03 — Figure 1 Panel A: breiter, eine Spalte mehr, dichter belegt
Panel A zeigt jetzt 10 der 25 Spalten (vorher 9). transcription_factor (9,1 % belegt) und
histone_mark (6,3 %) sind raus, weil sie in der Zehn-Zeilen-Auswahl fast leer stehen; dafuer
scored_interval, biosample_type und data_source rein (alle 100 % belegt). gene_name (78,8 %)
bleibt, weil der Tier-1-Call diese Spalte liest.

Spaltenfolge links nach rechts: variant_id, scored_interval, output_type, Assay title,
biosample_name, biosample_type, data_source, gene_name | +15 more | raw_score, quantile_score.

Figurbreite 8,6 in bei out.width = 1.14\linewidth, damit die Figur symmetrisch ueber den
Textblock hinausragt und die Monospace-Schrift bei rund 5 pt lesbar bleibt. Zellpadding auf
2,4 Zeichen und rechter x-expand auf 0,012 erhoeht, sonst stiess quantile_score an den Rand.

## 2026-08-06 — Shiny-Performance: drei Befunde widerlegt, zwei echte Bremsen benannt
Neun-Agenten-Verifikation am laufenden System (Messungen, nicht Code-Lesen). Ergebnis
korrigiert die Erstdiagnose vom 03.08. an drei Stellen — dort ist bewusst KEINE Arbeit zu
investieren:

- Doppeltes av_calc_enrichment beim Start/Upload/Filter: im Code bestaetigt
  (app.R:686-704), als Bremse widerlegt. Gemessen 0,09 s + 0,16 s. Der zweite Lauf ist der
  gewollte Vorwaermer fuer den anderen Score-Typ und spart beim Umschalten mehr, als er
  kostet.
- "Vier Objektkopien / 2,0 GB RAM": widerlegt. lobstr::obj_size ueber drei AlphaVarSets =
  12,69 MB gesamt, obj_addr der Score-Spalten ueber alle drei identisch — Copy-on-Write
  greift vollstaendig. Die 2,0 GB stammen zu 616 MB aus den Namespaces
  GenomicFeatures/rtracklayer (geladen vor der ersten Datenzeile) und zu ~590 MB aus dem
  Ganzgenom-exonsBy in av_plot_interval.
- gene_impact_data() ohne Tab-Guard: Mechanismus bestaetigt, Groesse belanglos
  (av_element_summary 0,17 s bei 24 Genen). Skaliert aber linear mit der Genzahl, der
  Ein-Zeilen-Guard bleibt sinnvoll.

Die zwei echten Bremsen:
- Ridge-Plot: 277 s, nicht 25 s. Ursache ist nicht ggridges, sondern
  geom_density_ridges_gradient unter plotly (9155 Traces). render_av_plot statt
  render_av_plotly -> 0,48 s bei erhaltenem Farbverlauf. Damit ist TASK_39 beantwortet:
  geom_density_ridges_gradient ist nicht plotly-faehig, das ist eine Architekturgrenze,
  kein Bug.
- av_plot_interval: 13,9 s, weil GenomicFeatures::exonsBy(txdb, by="tx") alle 412.044
  Transkript-Exon-Sets des Genoms laedt (121 MB), um 20 zu behalten. Analog kostet
  av_annotate_genes 19,3 s und +720 MB durch vier Ganzgenom-Extraktionen. Beides ist
  datenunabhaengig und damit memoisierbar.

Neu gefunden, Wurzel des doppelten Renderns: .av_compute_sf() liest
session$clientData[["output_<id>_width"]] unisoliert im Render-Ausdruck
(R/90_utils.R:227 und :253). Shiny isoliert diese Groesse in renderPlot bewusst
(execOnResize=FALSE -> isolate(dims())); die AlphaVaR-Wrapper heben den Schutz auf. Folge:
jeder Plot wird zweimal gerechnet — beim ersten Mal mit Fallback-Breite, dann erneut,
sobald der Browser die echte Breite meldet, und wieder bei jedem Resize und jedem
Sidebar-Klappen. Zwei isolate() beheben es.

Korrektheitsbug (Datenverlust, still): app.R:1497-1507 schreibt current_obj(av_prioritize(base))
ohne .populate_enrichment_cache() nachzuziehen. Ein anschliessender Score-Wechsel laedt das
gecachte Vor-Prioritization-Objekt (app.R:760-762), alle Prioritization-Ergebnisse
verschwinden kommentarlos. Der naheliegende Ein-Zeilen-Fix traegt NICHT: die Helferfunktion
baut das Zweitobjekt ueber av_set_active_score, und das loescht obj$stats
(R/00_classes.R:149-151). Richtige Loesung: Cache bei jedem current_obj-Write invalidieren
und beim Score-Wechsel lazy neu rechnen (0,09-0,16 s).

## 2026-08-06 — Shiny-Struktur: der Paket-Workflow gibt vor, der Report folgt
Nutzerentscheidung. Die Tab-Achse der App folgt der Aufrufkette des Pakets und den fuenf
$stats-Schreibpfaden (comparisons / summary / specificity / targets / prioritization); der
Report wird daran angeglichen, nicht umgekehrt.

Begruendung, erhoben gegen den Code: report_modular.Rmd iteriert flach ueber spec$blocks
und kennt selbst keine Sektionen — diese entstehen ausschliesslich durch
section_header-Bloecke. Der Report ist also Daten (eine Spec-Liste), die App ist
Servercode. Ihn umzuordnen kostet eine Listenaenderung, die App umzuordnen kostet Wochen.

Drei Befunde, die gegen den Report als Strukturvorbild sprechen:
- Der Block-Katalog (24 Eintraege) kennt keinen einzigen Block fuer Spezifitaet,
  Priorisierung oder Target-Mapping, und keinen fuer den Gruppenvergleich. Er ist damit
  eine Generation hinter dem Paket (Stand vor dem av_prioritize-Redesign).
- Drei Registry-Parameter existieren in ihren Zielfunktionen nicht: show_genes
  (plot_interval), plot_type (plot_comparison, dort heisst der Parameter style),
  method="max" (table_gene_impact -> av_element_summary hat keinen method-Parameter).
  Der Weg ueber den App-Report-Builder bricht dadurch mit "unused argument" ab.
- Der TASK_13-Stand (eine Engine, Default-Spec, auto_compute) liegt auf dem ungemergten
  Branch hew/report-engine; im aktuellen Checkout existiert report_master.Rmd noch samt
  Legacy-Zweig in av_create_report(). hew/report-engine muss vor der Angleichung gemergt
  werden.

Zwei divergierende Registries sind bereits messbar auseinandergelaufen: av_plot_info
(R/01_metadata.R, 11 Eintraege pro Funktion) und av_report_registry (24 Eintraege pro
Funktion x Stil). Folge: 8 der 13 plot_id-Werte in app.R treffen ins Leere (stiller leerer
Popover), und app.R liest das styles-Feld ueberhaupt nie.

## 2026-08-06 — Parameter im Shiny-UI: gefiltert und gestaffelt, nicht vollstaendig
Nutzervorgabe, praezisiert die urspruengliche Formulierung "alle argumente/optionen":
veraenderbar sind nur die Parameter, die fachlich Sinn ergeben; davon stehen die
haeufigsten direkt sichtbar, die selteneren unter "Erweitert".

Ausgangslage, gemessen: die 9 exportierten av_plot_*-Funktionen haben 55 Parameter ohne
obj (distribution 12, enrichment 9, target 8, specificity 8, interval 6, comparison 4,
locus 3, priority 3, annotation 2). Davon sind heute 8 bedienbar (14,5 %). Kein einziger
style-Parameter ist verstellbar — jeder Output pinnt einen Stil fest, wodurch
av_plot_distribution(style="density") und av_plot_enrichment(style="threshold_scan") in der
App unerreichbar sind. av_plot_specificity, av_plot_priority und av_plot_comparison sind
gar nicht angebunden (0 Parameter) und werden durch drei Inline-ggplot-Konstruktionen
ersetzt (app.R:1567-1600, :1614-1660, :2265-2280). Auf der Rechenseite sind av_prioritize
(criteria), av_calc_specificity, av_summarize, av_map_targets und av_element_summary zu
0 % im UI erreichbar.

Drei Parameter haben keinen Signatur-Default und brauchen Sonderbehandlung:
av_plot_target(target_col), av_plot_locus(gene_name) und av_calc_enrichment(threshold) —
letzterer hat einen score-abhaengigen Body-Default (0,95 fuer quantile_score, 0,5 mit
Warnung fuer raw_score), ist also reaktiv und von keinem statischen Schema abbildbar.
av_prioritize(criteria) ist several.ok: formals() liefert 3 Werte, gueltig sind 4.

## 2026-08-06 — Scope-Korrektur: Report ist von der Shiny-Ueberarbeitung getrennt
Nutzerentscheidung. Der Umbau betrifft ausschliesslich die Shiny-App. Nicht Teil des
Scopes: hew/report-engine mergen, die drei Phantom-Parameter der Block-Registry fixen,
fehlende Report-Sektionen (Specificity, Prioritization, Comparison) anlegen, Angleichung
der Report-Blockfolge an die Tab-Achse.

Die Befunde dazu bleiben in DECISIONS.md dokumentiert (Eintrag "der Paket-Workflow gibt
vor, der Report folgt" vom selben Tag) und sind spaeter aufgreifbar; nur die Umsetzung
ruht. Der Report-Tab der App bleibt unveraendert bestehen.

Konsequenz fuer die Strukturfrage: die Tab-Achse folgt allein dem Paket-Workflow und den
fuenf $stats-Schreibpfaden. Damit entfaellt der Abgleich gegen eine zweite, veraltete
Ordnung.

Konsequenz fuer die Widget-Mechanik: das Argument "eine Quelle speist App UND Report"
faellt weg. Der registry-getriebene Weg bleibt trotzdem tragfaehig, aber aus schwaecherem
Grund - er traegt jetzt nur noch die Shiny-Widgets und die Hilfe-Popover
(av_plot_info). Ausschlaggebend bleiben die 32 fehlenden Widgets, die vom Nutzer
geforderte Sichtbarkeitsstaffelung (direkt / erweitert), die laufzeitabhaengigen
Choice-Domaenen und der fuenffach kopierte group_by/filter_groups-Block
(160 Server-Zeilen fuer zwei Parameter).

Technisch weiter nutzbar ohne den Report anzufassen: .param_to_shiny_input()
(R/17_shiny_report_builder.R:73-123) ist eine funktionierende generische
Parameter-zu-Widget-Fabrik und dient als Vorlage. R/17 selbst wird nicht editiert, damit
die 11 Section-Divider dort keinen Commit blockieren.

## 2026-08-06 — min_n: Heuristik ersetzt durch mathematisch begruendete Schwellen
Nutzerfrage: ist min_n = 5 wissenschaftlicher Standard oder eine von uns gesetzte
Heuristik? Antwort: Heuristik. Sie steht als Setzung in CLAUDE.md:203 ("Minimum n >= 5 for
any statistical test") und traegt nirgends eine Begruendung — obwohl CLAUDE.md:222 im
selben Dokument verlangt, dass hartkodierte Schwellen (min_n = 5 ist dort namentlich
genannt) eine Ein-Zeilen-Begruendung bekommen.

Nachgerechnet (R 4.6.1, wilcox.test exact = TRUE, zweiseitig, alpha = 0,05):

  Mann-Whitney, unabhaengige Gruppen, kleinstes erreichbares p:
    n = 2 -> 0,3333 | n = 3 -> 0,1000 | n = 4 -> 0,0286 | n = 5 -> 0,0079
    => Signifikanz ist ab n = 4 ueberhaupt erst moeglich.

  Wilcoxon signed-rank, gepaart, kleinstes erreichbares p:
    n = 3 -> 0,2500 | n = 4 -> 0,1250 | n = 5 -> 0,0625 | n = 6 -> 0,0313
    => Signifikanz ist ab n = 6 ueberhaupt erst moeglich.

Konsequenz, die die urspruengliche Frage umdreht: min_n = 5 ist im GEPAARTEN Fall zu
NIEDRIG, nicht zu hoch. Der gepaarte Pfad ist dabei der Standardfall — er greift immer,
wenn eine Auswertungseinheit ueber mehrere Elemente der getesteten Spalte streut, also bei
output_type und biosample_name. Die App rechnet dort heute Tests mit n = 5, die per
Konstruktion nie signifikant werden koennen.

Entscheidung: min_n wird testabhaengig. 4 fuer die unabhaengigen Pfade
(Mann-Whitney/Kruskal-Wallis), 6 fuer die gepaarten (Wilcoxon signed-rank/Friedman). Beide
Zahlen sind die exakte Grenze, ab der der jeweilige Test bei alpha = 0,05 ueberhaupt ein
signifikantes Ergebnis liefern kann, und werden mit dieser Begruendung dokumentiert.

Zum BCL11A-Fall (GATA1/TAL1, je n = 4, vgl. [[project_minn_coverage_artifact]]): auch mit
min_n = 4 bleibt der Befund nicht haltbar. Bei n = 4 ist das kleinste erreichbare p 0,0286;
nach BH-Korrektur ueberlebt das nur als EINZIGER Test (q = 0,0286), schon bei zwei Tests
faellt es durch (q = 0,0572), bei zehn Tests q = 0,2860. Der damals gewaehlte Weg — statt
des Tests die deskriptive av_summarize-Rangliste als Entdeckungslinse — war also nicht ein
Behelf, sondern die einzig tragfaehige Antwort. Die App bietet ihn kuenftig ausdruecklich
an: fuer Gruppen unterhalb der Testschwelle erscheint die deskriptive Rangliste mit dem
Vermerk, dass sie nicht getestet ist.

Ausserdem: die dropped_groups-Liste, die av_compare_groups und Verwandte bereits
zurueckgeben (CLAUDE.md:109), wird in der App angezeigt. Heute wird sie berechnet und
verschwiegen.

## 2026-08-06 — Verfahrens-Ausgleich (balance_by): nur 6 von 18 Funktionen koennen ihn
Nutzerannahme war, jede Berechnungsfunktion habe bereits ein balance_by-Argument. Geprueft:

  MIT balance_by (6): av_summarize, av_calc_shift, av_compare_target,
                      av_element_summary, av_prioritize, av_get_intersection,
                      av_overview_summary
  OHNE balance_by:    av_compare_groups, av_compare_against_reference,
                      av_calc_enrichment, av_calc_specificity, av_get_top,
                      av_map_targets, av_overview_breakdown, av_annotate_*

Die Luecke trifft die beiden zentralen item-stratifizierten Vergleichstests und den
Fisher-Test. Beim Fisher ist die Pseudoreplikation dasselbe Problem wie bei den
Rangtests: tausende Einzelvorhersagen derselben Variante gehen als ebenso viele
unabhaengige Beobachtungen in die Vierfeldertafel ein.

Entscheidung fuer den laufenden Shiny-Umbau (Scope: nur App): der Ausgleich wird ueberall
dort voreingestellt, wo die Funktion ihn kennt; die uebrigen Karten vermerken sichtbar,
dass dieser Test die Verfahrens-Unbalance nicht korrigiert. Die Paket-Erweiterung
(balance_by fuer av_compare_groups, av_compare_against_reference, av_calc_enrichment) ist
als eigener Punkt ausserhalb des Shiny-Scopes notiert.

## 2026-08-06 — Trefferschwelle global 0,95
Nutzerentscheidung. Bisher widerspruechlich: av_calc_enrichment, av_summarize,
av_calc_specificity und av_map_targets rechnen mit 0,95 (oberste fuenf Prozent),
av_get_top mit 0,5. Dieselben Daten liefern damit je nach Karte verschiedene
Trefferzahlen, ohne dass das sichtbar wird. Kuenftig: eine globale Voreinstellung von 0,95,
in jeder Karte angezeigt, die sie verwendet; bewusste Abweichung pro Karte moeglich.

## 2026-08-07 — Teure Pruefungen verlassen den pre-commit-Hook

Anlass: ein einzelner Commit lief in dieser Sitzung ueber 10 Minuten und dann in ein
Timeout, zusaetzlich blockierte der Hook mehrfach aus Gruenden, die nichts mit dem
jeweiligen Commit zu tun hatten.

Gemessen auf diesem Rechner (14 Kerne, R 4.6.1), jeder Hook-Schritt isoliert: ein Commit,
der eine R-Datei beruehrt, kostet insgesamt rund 905 s = 15,1 min. Davon entfallen 878 s
= 97,0 Prozent auf die beiden letzten Schritte: devtools::test() 239 s und
devtools::check() 639 s. Die ersten fuenf Schritte zusammen kosten rund 27 s. Verschaerft
wird das dadurch, dass 19 der letzten 60 Commits (32 Prozent) gar keine R-Datei anfassen,
also Paper-, Poster- und Doku-Commits sind: sie ueberspringen die R-spezifischen Schritte
und zahlen die 878 s trotzdem, obwohl sich am Paket nichts geaendert hat.

Entscheidung: devtools::test() und devtools::check() werden aus dem pre-commit-Hook
entfernt. Nicht weil sie entbehrlich waeren, im Gegenteil, sie sind die wertvollsten
Pruefungen des Projekts, sondern weil der Commit der falsche Zeitpunkt fuer sie ist. Ein
Commit ist ein Zwischenstand; die Frage "ist das Paket einreichungsfaehig" gehoert an den
Punkt, an dem etwas nach aussen geht. Die schnellen Schritte (README-Sync, AI-Muster,
Paketgroesse, roxygen-Sync, lintr) bleiben im Hook, zusammen unter 30 s.

Ersatz, dreifach abgesichert, weil das Projekt bis heute keine CI hatte und die Pruefungen
sonst nur noch beim manuellen /av-finish gelaufen waeren:

- tools/check_full.sh: der eine lokale Befehl, ohne Argumente aufrufbar. Fuehrt beide
  Stufen aus, erklaert vorab was er tut und wie lange er braucht, gibt eine Zusammenfassung
  (bestanden / Fehler / Warnungen / Notes) und einen sprechenden Exit-Code aus
  (0 gruen, 1 Tests rot, 2 check-Fehler, 3 check-Warnungen, 4 Werkzeug fehlt). Schreibt
  nichts im Repository um; --tests und --check fuehren die Stufen einzeln aus.
- .github/workflows/R-CMD-check.yaml: Vorschlag, noch nicht committet und daher noch nicht
  aktiv. Laesst R CMD check bei jedem Push auf Githubs Rechnern laufen, mit derselben
  Schwelle wie der frueherer Hook-Schritt (0 Fehler, 0 Warnungen, Notes erlaubt). Das ist
  der eigentliche Ersatz fuer den entfernten check-Schritt: die 11 Minuten kosten dort
  keine Wartezeit, und das Ergebnis haengt als gruener oder roter Haken am Commit.
- CLAUDE.md, Abschnitt Commands: nennt tools/check_full.sh, damit kuenftige Sitzungen den
  Befehl finden und nicht davon ausgehen, der Hook pruefe noch alles.

Risiko und wie es getragen wird: ohne den Workflow laeuft R CMD check nur noch, wenn
jemand den Befehl bewusst startet. Fuer ein Paket mit Bioconductor-Ziel ist das zu wenig,
deshalb ist das Aktivieren des Workflows (einmal committen und pushen) der offene Punkt
dieser Entscheidung, nicht ein optionales Extra.

## 2026-08-07 — Umbau des pre-commit-Hooks umgesetzt und abgenommen

Umsetzung der Entscheidung von oben, im Hook selbst (tools/hooks/pre-commit, identische
Kopie in .git/hooks/pre-commit):

- Schritt 5 (devtools::test) und Schritt 6 (devtools::check) entfernt. Neu: AV_FULL=1
  vor dem git-commit ruft tools/check_full.sh auf, wenn man sie doch im Commit haben will.
  AV_SKIP_SLOW ist damit gegenstandslos und im Kopfkommentar als obsolet vermerkt.
- Schritt 1 (lintr) meldet seine Befunde nur noch als WARN und laesst den Commit durch.
  Vorab requireNamespace: fehlt lintr, wird uebersprungen statt faelschlich "Verstoss"
  gemeldet. Genau dieser Fall hat nach dem Wechsel auf R 4.6.1 blockiert.
- Schritt 3 (roxygen) fuehrt document() weiter aus, staged danach aber man/ und NAMESPACE
  in denselben Commit (git add -A), statt abzubrechen. Abgebrochen wird nur noch, wenn
  document() selbst einen Fehler wirft. Damit ist die Blockade weg, die in ac7f7de das
  Zuschneiden des Commits diktiert hat.
- Schritt 0, 2, 4 unveraendert und weiterhin blockierend.

Begleitend zwei Reparaturen, ohne die Schritt 2 seinen Zweck nicht erfuellt:

- Die 11 Section-Divider in R/17_shiny_report_builder.R sind geloescht (nur Kommentar- und
  Leerzeilen, 20 Zeilen). Damit entfaellt der Grund, diese Datei nicht mehr zu editieren
  (siehe Eintrag weiter oben in dieser Datei).
- tools/hooks/check_ai_patterns.sh: die Regeln retired-stats-path und hardcoded-score
  haben einen Treffer am Zeilenende nicht erkannt, weil sie ein Folgezeichen verlangten.
  obj$stats$enrichment als letztes Wort einer Zeile lief also durch. Regex um |$ ergaenzt,
  beide Faelle nachgestellt und bestaetigt; das ganze Paket bleibt unter der schaerferen
  Regel sauber.

Abnahme gemessen: Commit ohne R-Datei 0,03 s (vorher 878 s), Commit mit R-Datei plus
kuenstlich erzeugtem roxygen-Drift 27,7 s, wobei der Hook man/av_calc_specificity.Rd
selbst regeneriert, nachgestaged und mitcommittet hat. Hook mit leerer R-Bibliothek:
zwei WARN, Exit 0. Echter Defekt (retired-stats-path): weiterhin Exit 1.

## 2026-08-08 — Zenodo: Testdaten werden zusaetzlich archiviert, nicht aus dem Paket entfernt

Ausgangsfrage war, die Testdaten fuer die Publikation aus dem Paket zu nehmen und auf
Zenodo zu legen. Die Author Guidelines von Bioinformatics verlangen das Gegenteil einer
Entfernung. Abschnitt Software, woertlich: "ensure that the submitted software version
and test data are also archived at dedicated repositories such as Zenodo, Figshare,
Software Heritage, CRAN, and Bioconductor and provide the corresponding URL in the
availability section of the abstract" und "provide a self-contained and easy-to-use
implementation of the software together with appropriate test data". Also: zusaetzlich
archivieren, und das Paket bleibt selbsttragend.

Daraus gesetzt:

- Die Beispieldatei inst/extdata/bcl11a_rs1427407_example.csv (777 KB, 2.676 Zeilen)
  bleibt im Paket. Sie versorgt rund 20 @examples-Bloecke, die Vignette und drei
  Testdateien. Ohne sie waeren Beispiele auf einen Netzwerkzugriff angewiesen, was
  R CMD check --as-cran und BiocCheck nicht garantieren, und "self-contained" waere
  verletzt. 777 KB liegen weit unter dem 10-MB-Limit; das Entfernen haette Compliance
  gekostet, ohne Platz zu sparen.
- Die Vollversion (20 MB, 71.420 Zeilen) war ohnehin schon git- und build-ignoriert.
  Sie ist aber die Datei, aus der jede Manuskriptfigur gebaut wird, und niemand ausser
  dem Erstautor hatte sie. Das war der eigentliche Reproduzierbarkeitsbruch, nicht die
  Paketgroesse.
- Zwei getrennte DOIs, weil die Guidelines Software und Testdaten getrennt fordern:
  Software ueber den GitHub-Release-Hook (.zenodo.json), Datensatz als eigener Deposit
  (paper/zenodo/).

Code Ocean geprueft und verworfen: es steht nur unter "we encourage", nicht in der
verpflichtenden "ensure"-Liste. Eine Docker-Capsule mit TxDb.Hsapiens.UCSC.hg38.knownGene
(~1 GB) waere erheblicher Aufwand fuer null zusaetzliche Compliance. Spaeter als
freiwilliger Bonus moeglich, nicht als Ersatz fuer Zenodo.

Umgesetzt: .zenodo.json, CITATION.cff, paper/_data.R (Aufloesung lokal -> Cache ->
Zenodo-Download mit SHA-256-Pruefung), paper/zenodo/ (Bundle-Bau, Draft-Upload,
Checkliste), fuenf Figurenskripte plus zwei Notebooks von harten Pfaden befreit,
Datensatz- und Software-Eintrag in references.bib, Abstract- und Data-Availability-Passage
im Manuskript korrigiert. Die Data-Availability-Passage war faktisch falsch: sie sagte,
die analysierten Scores laegen dem Paket bei, tatsaechlich liegt nur der Subset bei.

Bewusst offen gelassen, weil nach aussen wirkend und schwer rueckrollbar: der Upload
selbst (upload_dataset.sh erzeugt nur einen Draft, das Publish bleibt manuell), die
Autorenliste der Zenodo-Records (aktuell die vier Manuskriptautoren, DESCRIPTION nennt
nur einen), ORCIDs (nicht geraten), die Datensatzlizenz (CC BY 4.0 vorbelegt) und der
Versionssprung auf 1.0.0 samt Tag.

Nebenbefund: data-raw/make_example.R ist im Arbeitsverzeichnis geloescht, in HEAD aber
vorhanden. Das Skript erzeugt die Beispieldatei seeded (set.seed(20260605)) aus der
Vollversion und ist damit der Reproduzierbarkeitsnachweis fuer den Subset. make_deposit.sh
holt es aus HEAD, falls es im Arbeitsverzeichnis fehlt. Vor der Einreichung sollte es
zurueck in den Baum.

---

## 2026-08-08 — Shiny-App submissionsfaehig: sechs Korrekturen, eine bewusste Sperre

**Anlass:** Systematische Pruefung der App gegen die Paketaufrufe (Kriterium: bricht
etwas ab, oder zeigt die App eine andere bzw. falsch beschriftete Zahl als der direkte
Paketaufruf). Das Manuskript behauptet, der Workflow sei "also available through the
Shiny dashboard", die App muss also dasselbe rechnen wie das Paket.

**Behoben (alle klein, alle verifiziert):**

- Report-Export ging gar nicht: `plot_interval` deklarierte `show_genes` statt
  `label_genes`, und der Default-Vorlagenblock `table_gene_impact` uebergab ein
  `method`-Argument, das `av_element_summary()` nicht hat. Die Vorlage rendert jetzt
  durch. Ohne das war die Manuskriptaussage "any analysis can be saved as a
  reproducible report" nicht einloesbar.
- `table_gene_impact` rechnete mit Trefferschwelle 0,5, die Gen-Bestenliste der App und
  der Paketaufruf mit 0,95. Registry-Default auf NULL gesetzt, damit
  `av_element_summary()` seine eigene Schwelle waehlt: Report, App und Paket liefern
  jetzt dieselben Fisher-Zahlen (geprueft, `fisher_n_hits` identisch mit und ohne
  `balance_by`).
- Gen-Bestenliste enthielt eine `gene_name = NA`-Zeile (Tracks ohne Genzuordnung) mit
  echtem Maximalwert und war vorausgewaehlt, wodurch zwei Karten des Genomic-View-Tabs
  mit Fehlertext starteten. Zeile wird verworfen.
- Referenz-Modus des Vergleichstabs blieb komplett leer, wenn alle Gruppen unter
  `min_n` fielen (Ergebnis existiert, hat aber null Zeilen). Eigener Leer-Zustand mit
  Nennung von `min_n`.
- Beschriftungen in `R/11_viz_statistical.R`: "Red line = Global Median" war bei
  gesetztem `filter_groups` der Median der Teilmenge (0,743 statt 0,344); der
  Directionality-Untertitel behauptete "Global:" fuer die gezeigten Facetten (519/2333
  statt 10.941/60.479); die Kalibrierungs-Caption nannte Tracks "variant(s)" und gab
  den Bereich der 10.000er-Stichprobe als Datenbereich aus. Alle drei wirken auch
  ausserhalb der App, also in Manuskriptfiguren.

**Bewusste Sperre statt Notloesung:** Die Fisher-Anreicherung ist im Raw-Score-Modus
jetzt gesperrt (Hinweistext statt Diagramm). Der Schieberegler laeuft von 0 bis 1,
`|raw_score|` reicht bis 16.052 und ist je Modalitaet anders skaliert. Sowohl
"raw_score >= 0,95" (App bisher) als auch der Paket-Notdefault 0,5 sind willkuerliche
Trefferdefinitionen; das Paket warnt an dieser Stelle selbst, es gebe keinen
verteidigbaren Default. Eine gepoolte Perzentil-Schwelle waere ebenfalls schwach, weil
dann die Modalitaet mit den groessten Rohwerten fast alle Treffer stellt. Die
verteidigbare Variante (Perzentil je Modalitaet) ist kein Ein-Zeilen-Fix und beruehrt
das Paket. Entscheidung liegt beim Nutzer, dokumentiert in
`support/admin/shiny_todo.md`, Abschnitt A1.

**Nicht angefasst, weil keine falsche Zahl entsteht:** `min_n = 5` (der gepaarte
Wilcoxon-Pfad wird in der App nie erreicht, weil `av_compare_groups()` und
`av_compare_against_reference()` kein `balance_by` haben), fehlender
Verfahrens-Ausgleich in den Vergleichsfunktionen, `av_get_top(threshold = 0.5)`, die
drei Inline-ggplots im Prioritisierungs-Tab, Annotationsverlust beim Filtern,
tote Filtermethode "Sum". Vollstaendige Liste mit Belegen und Fixvorschlaegen in
`support/admin/shiny_todo.md` (plus PDF).

**Stand nach den Aenderungen:** `devtools::load_all()` ok, `parse(app.R)` ok,
`devtools::test()` 1418 Tests, 0 Fehler.

## 2026-08-08 — Nachtrag: Beispieldaten sind echt, Autorenaufteilung, ORCIDs

Rueckfrage war, ob die @examples mit synthetischen Daten arbeiten und die Beispieldatei
deshalb entfallen kann. Geprueft und widerlegt: inst/extdata/bcl11a_rs1427407_example.csv
ist ein stratifizierter Downsample der Vollversion, kein generierter Datensatz. Belegt
ueber denselben Parser fuer beide Dateien: alle 2.676 Zeilen der Beispieldatei kommen
woertlich in den 71.420 Zeilen der Vollversion vor, 0 ohne Entsprechung; 25 Spalten,
11 Modalitaeten, 6 biosample_type-Stufen und beide Allele identisch erhalten.

Ein naiver Textvergleich (comm/sort) meldet faelschlich 2.676 Abweichungen. Ursache ist
allein die Schreibkonvention: readr schreibt leere Felder als NA und Boolesche als
TRUE/FALSE, pandas laesst Felder leer und schreibt True/False. Kein inhaltlicher
Unterschied. In DATASET_README.md dokumentiert, damit ein Reviewer nicht denselben
Fehlschluss zieht.

Folge: Die Beispieldatei bleibt, make_example.R wird nicht neu ausgefuehrt. Die
Vollversion kann sie nicht ersetzen, weil 20 MB ueber dem 10-MB-BiocCheck-Limit liegen.

Autorschaft getrennt gesetzt, auf Ansage:
- Software-Record (.zenodo.json, CITATION.cff, @misc{alphavar_software}): Karim Marhaba
  allein, konsistent mit DESCRIPTION.
- Datensatz-Record (dataset_metadata.json, @misc{alphavar_dataset}): die vier
  Manuskriptautoren, weil der Datensatz das analysierte Material des Papers ist.

ORCIDs ueber die oeffentliche ORCID-API verifiziert, nicht aus einer Websuche uebernommen:
jeweils Name plus Marburg-Affiliation auf dem Record geprueft. Carlo Maj
0000-0002-9559-1725 (Center for Human Genetics, Head of Bioinformatics, ab 2022),
Johannes Schumacher 0000-0001-9217-6457 (Institute for Human Genetics, Director, ab 2018),
Pouria Dasmeh 0000-0002-4527-5302 (Group Leader, ab 2023). Fuer Karim Marhaba existiert
noch keine; die Guidelines verlangen sie ("Submitting authors are required to provide an
ORCiD iD at submission"), also vor Einreichung anzulegen.

Versionierung umgestellt: 1.0.0 wird erst gesetzt, nachdem das Paket auf GitHub liegt und
ein Aussenstehender es per remotes::install_github installieren und benutzen kann. Bis
dahin behaupten CITATION.cff und references.bib keine Release-Version; die DOI-Felder in
CITATION.cff sind auskommentiert statt mit einem nicht aufloesenden Platzhalter gefuellt.
Der Installationstest steht als Teil 0 in paper/zenodo/RELEASE_CHECKLIST.md vor allem
anderen.

## 2026-08-08 — Fisher-Anreicherung im Rohwert-Modus: Sperre auf Nutzerwunsch zurueckgenommen
Das Submissions-Gate hatte die beiden Fisher-Karten (Volcano, Enrichment Bar) im
Rohwert-Modus gesperrt. Begruendung damals: der Schwellenregler laeuft von 0 bis 1, waehrend
|raw_score| im Beispieldatensatz bis 16.052 reicht und das 95. Perzentil bei 356 liegt.
"raw_score >= 0,95" erklaerte damit etwa jeden zehnten Track zum Treffer.
av_calc_enrichment() selbst setzt an dieser Stelle keinen Default und warnt
(.enrich_default_threshold, R/05_inferential.R); die App umging die Warnung, weil sie immer
explizit einen Wert uebergibt.

Der Nutzer hat die Sperre nach Vorlage der Fakten ausdruecklich zurueckgenommen (08.08.).
Die Karten rechnen im Rohwert-Modus wieder mit dem Reglerwert. Der Hilfetext im Enrichment-
Tab benennt jetzt, dass die Trefferdefinition dort explorativ und nicht mit dem
Seltenheits-Score vergleichbar ist; der verwendete Wert steht wie zuvor im Plottitel.

Chronologie zur Einordnung: der Zustand war nie richtig. Bis zum 06.08. rechnete die App im
Rohwert-Modus "raw_score >= 0,5", danach durch die Schwellen-Vereinheitlichung
"raw_score >= 0,95" - beide Werte sind auf einer unbeschraenkten Skala gleichermassen
willkuerlich. Die Sperre war der erste Eingriff, der das Problem ueberhaupt benannt hat.

Offen als Aufgabe 9 der Task-Liste: dieselbe Frage stellt sich fuer Tau, das im
Rohwert-Modus ebenfalls weitergerechnet wird. Die wissenschaftlich saubere Loesung waere
eine Trefferdefinition je Messverfahren (oberste fuenf Prozent innerhalb der eigenen
Modalitaet), weil jede Modalitaet ihre eigene Groessenordnung hat; ein gepooltes Perzentil
waere es nicht, weil Histonmarkierungen rund 30-mal mehr Tracks liefern als CAGE.

## 2026-08-13 — Report-Abnahme: Pflichtparameter im Registry, vier Defekte behoben
Die Standard-Vorlage rendert 12 Abbildungen in sieben Sektionen (`grep -c 'data:image'`
zaehlt 13, weil eine eingebettete Web-Schrift ebenfalls als `data:`-URI vorliegt; die
belastbare Zahl ist `grep -o '<img[^>]*data:image' | wc -l` = 12).

Registry-Bloecke, deren Zielfunktion fuer einen Parameter keinen brauchbaren Default hat,
tragen jetzt `required = TRUE`; durchgesetzt in `validate_report_spec()`,
`av_report_add_block()` (Warnung, damit der Shiny-Flow parameterlos weiter aufbauen kann)
und `.render_block_rmd()` (harter Fehler, das einzige Tor, durch das auch die Vorlage
laeuft). Grund: der gefilterte NULL-Wert brach vorher den gesamten Report ab, statt den
Block zu melden. Kontrakt-Test ueber alle Registry-Eintraege in `test_report_builder.R`.
Alle 24 Bloecke rendern einzeln.

Vier Defekte in der Abnahme gefunden und behoben:
1. `.av_enrich_bar()` faerbte `Enriched` blau und `Depleted` rot, `.av_enrich_volcano()`
   genau umgekehrt. Beide Abbildungen stehen in derselben Report-Sektion und zeigen
   dasselbe Fisher-Ergebnis, also wechselte dieselbe Kategorie zwischen zwei benachbarten
   Abbildungen die Farbe. Balken folgen jetzt dem Volcano (Enriched = Firebrick).
2. `.one_vs_rest_signed_rank()` stuerzte ab, wenn ein Element im gepaarten Regime nur
   einen Arm hat: `pivot_wider()` legt die fehlende Spalte gar nicht erst an, `wide$arm_in`
   ist NULL. Ausgeloest von jedem Element, dessen Zeilen zuvor wegen NA in `balance_by`
   oder `per` entfernt wurden (hier `SPLICE_SITES`). Das Element wird jetzt wie jedes
   unterbesetzte verworfen und in `dropped_groups` gemeldet.
3. Der Verfahrens-Ausgleich stand nur in `results_tidy$method`, nicht im Methodenstring
   des Eintrags — und genau den druckt `av_plot_comparison()` als Untertitel. Ein
   balanciertes Ergebnis war in der Abbildung nicht von einem rohen Track-Ergebnis zu
   unterscheiden. `.run_one_vs_rest_omnibus()` haengt jetzt
   `[balanced by <balance_by> per <per>]` an.
4. Die Gene-Deep-Dive-Tabellen trugen fest "Top 20 variants in X", auch wenn `head(20)`
   weniger Zeilen liefert. Jetzt `nrow(variant_table)`.

Offen, bewusst nicht entschieden: `plot_ridges` steht zweimal in
`av_report_template_default()` (Zeile 548 unter "Dataset Summary", Zeile 568 unter
"Global Score Distributions") und erzeugt zwei bytegleiche Abbildungen. Welche Sektion den
Plot behalten soll, ist eine Frage an den Report-Aufbau, nicht an den Code.

## 2026-08-13 — Tests, Vignette und Beispiele laufen auf echten AlphaGenome-Daten

Vorgabe: keine dontrun-Attrappen, und alles arbeitet mit echten Daten. Umgesetzt in drei
Durchgaengen, jeweils mit der Auflage, dass keine Zusicherung schwaecher werden darf.

Ausgangslage: 26 der 45 @examples-Bloecke waren \dontrun{}-Huellen mit erfundenen Pfaden
(av_import_csv("variant_scores.csv")). Kein einziger Block konstruierte synthetische Daten;
die Alternative zum echten CSV war schlicht nicht ausgefuehrter Code. Erfundene Daten lagen
ausschliesslich in tests/testthat/, dort aber mit einem Vokabular, das AlphaGenome nie
ausgibt: output_type "CHIP" (real CHIP_TF/CHIP_HISTONE), "DNase" (real DNASE), "H3K27ac"
(ein histone_mark-Wert, keine Modalitaet), eine Spalte tissue (existiert nicht; real sind
biosample_name und gtex_tissue), Gene GeneA-D, Varianten chr1:100:A>T.

Gesetzt:

- Beispiele: 23 von 26 laufen jetzt ungegatet auf inst/extdata/bcl11a_rs1427407_example.csv.
  46 Beispiele gesamt, 0 Fehler, 36,8 s. Sechs bleiben gegatet, jedes mit hartem Grund und
  echten Daten INNERHALB des Gates: av_run_shiny/av_explore (blockieren die Session),
  av_export_pdf (externe Chrome-Binary, 15,9 s gemessen), av_annotate_genes und die
  Genom-Plots (TxDb.Hsapiens.UCSC.hg38.knownGene, ~1 GB, nur Suggests). Gate ist
  if (interactive()) bzw. if (requireNamespace(...)), nie mehr \dontrun{}.
- Tests: tests/testthat/helper-realdata.R ist die einzige zugelassene Quelle fuer
  Kategoriewerte. av_test_obj() fuer Verhalten, av_test_fixture() fuer Arithmetik, die von
  Hand nachrechenbar bleiben muss. av_test_fixture() lehnt erfundene Modalitaeten mit einem
  Fehler ab, damit das Vokabular nicht zurueckdriften kann.
- Der Kompromiss bei Unit-Tests: handgerechnete Erwartungswerte bleiben handgerechnet.
  Ein Test, der prueft ob av_summarize() den zweistufigen gewichteten Mittelwert korrekt
  rechnet, braucht eine Eingabe mit nachrechenbarem Ergebnis. Getauscht wurde nur das
  Vokabular, nicht die Zahlen; die absichtlich konstruierte Track-Imbalance (1 ATAC zu
  4 CHIP_TF zu 1 CAGE), die balance_by ueberhaupt erst pruefbar macht, ist erhalten.
- Vignette: 6 eval=FALSE-Chunks auf 3 reduziert. locus, comparison, reporting und
  annotation laufen jetzt echt; nur quickstart, shiny und der PDF-Export bleiben, alle mit
  system.file()-Pfad statt "variant_scores.csv".
- Kein ungeseedeter Zufall mehr. 40 sample/runif/rnorm-Aufrufe in 9 Dateien entfernt, fast
  alle durch echte Daten ersetzt; kein einziger set.seed noetig.
- Keine skip_if-Wachen mehr auf die Beispieldatei. Sie wird immer ausgeliefert, die Wache
  konnte nur einen Packaging-Defekt in ein stilles Bestehen verwandeln. Wachen fuer echte
  Optionalitaet (Suggests-Pakete, Chrome) bleiben.

Bilanz, gegen ein Backup geprueft: test_that 542 -> 543, expect_ 1154 -> 1199. Keine Datei
mit gesunkener Zahl, skip_if/tryCatch-Gesamtzahl unveraendert. Mehrere Zusicherungen wurden
schaerfer, weil die echten Daten den Fall erst herstellen: top_n von "<= 5" auf "== 5L"
gegen 620 echte biosample_name-Elemente, die NA-Drop-Warnung von "Dropped .*" auf
"Dropped 4 of 2676".

Drei Defekte fielen dabei auf, die mit den alten Fixtures unsichtbar waren:

1. test_plots_annotation.R "returns ggplot with custom regions" testete den custom-Pfad nie.
   .plot_annotation_custom() erkennt Spalten ueber obj$meta$custom_regions, das die Fixture
   nie befuellte, also lief der Test in den Placeholder-Zweig und war trotzdem gruen.
2. test_responsive.R verglich .av_estimate_height(obj) gegen einen Ausdruck, der aus
   demselben Objekt neu berechnet wurde. Konnte nicht fehlschlagen. Jetzt Literal 1720L.
3. test_viz.R prueft, dass die Volcano-Faerbung nur p_adj nutzt und nicht |log2OR| > 1.
   Die alte Fixture erzeugte durch Haldane-Korrektur |log2OR| ~ 8,6, der zu pruefende Fall
   trat also nie ein, und die Zusicherung lag zusaetzlich hinter if (nrow > 0).

Korrektur einer eigenen Fehleinschaetzung im Verlauf: nearest_gene, gene_symbol, dist_to_tss
und region_type sahen im Vokabular-Scan erfunden aus, sind aber die dokumentierten
Ausgabespalten von av_annotate_genes (R/04_annotation.R). AlphaVaR-Ausgabe, nicht
AlphaGenome-Eingabe. test_plots_annotation.R war insoweit korrekt.

### Abnahme und zwei Nebeneffekte

tools/check_full.sh auf dem Endstand, Abschlusslauf 2026-08-13 (6 min 15 s):

  Test suite    1635 passed, 0 failed, 0 errors, 0 skipped
  R CMD check   0 errors, 0 warnings, 0 notes

Zwischenetappen: checking examples 52 bis 127 s OK (streut mit der Maschinenlast),
checking tests OK, checking re-building of vignette outputs 28 bis 77 s OK.

Zwei NOTEs traten unterwegs auf, beide beseitigt:

1. detritus in the temp directory (com.google.Chrome.XXXXXX). Kein Defekt, sondern ein
   Fortschritt: test_export.R uebersprang sich vorher selbst, weil das Minimalobjekt mit
   output_type "Seq" (existiert nicht) den Reportbau abbrechen liess und der tryCatch das als
   "Chrome nicht gefunden" deutete. Mit echtem Vokabular laeuft die Kette erstmals bis
   pagedown durch, Chrome startet wirklich und legt ein Profilverzeichnis an, das es nie
   aufraeumt. Der Weg zum Fix ging ueber zwei Fehlschlaege, beide gemessen statt vermutet:
   on.exit im tempdir() des Tests zielte auf den falschen Ort (Chrome schreibt nach
   /tmp/com.google.Chrome.XXXXXX, also neben tempdir() und nicht hinein); on.exit im richtigen
   Verzeichnis zielte auf den falschen Mechanismus (testthat wertet den test_that-Block in
   einem eigenen Frame aus, withr::defer() ist das passende Werkzeug). Auch mit defer blieb das
   Verzeichnis stehen, weil unlink() den enthaltenen Unix-Socket SingletonSocket auch mit
   recursive und force nicht entfernen kann; auf unix wird deshalb rm -rf aufgerufen. Der Test
   loescht ausschliesslich Profile, die er selbst erzeugt hat (Differenz gegen eine vorher
   aufgenommene Liste), weil auf einer Entwicklermaschine ein echter Browser laufen kann, dem
   die vorhandenen gehoeren. Verifiziert: 47 Profile vor dem Lauf, 47 danach.
2. Non-standard files at top level: Rplots1.pdf und figure/. Ebenfalls kein Paketdefekt,
   sondern Rueckstaende der eigenen Verifikationslaeufe: ein Probe-Skript rief
   av_create_report mit dem Arbeitsverzeichnis auf dem Repo-Wurzelverzeichnis auf, wodurch
   knitr sein figure/ dort ablegte. Dateien geloescht, .Rbuildignore und .gitignore um
   Rplots[0-9]*.pdf und figure/ erweitert.

Ein Testlauf meldete zwischenzeitlich einen roten Test: test_comparison.R:268, ein
Performance-Test mit hartem Limit (150 Items unter 2 s), gemessen 2,26 s. Nachgemessen auf
ruhiger Maschine: 0,21 / 0,27 / 0,27 / 0,30 / 0,68 s, Median 0,27 s. Der Fehlschlag war
Lastrauschen parallel laufender eigener Verifikationen, keine Regression der Umstellung; die
Datenmenge des Tests hat sich nicht geaendert, nur die Kategorienamen. Der Test bleibt
unveraendert, ist aber als Timing-Test auf geteilter Hardware strukturell flakeanfaellig.

---

## 2026-08-13 — Standardreport erzählt drei Achsen; Fisher-Slot bekommt einen Schlüssel

**Was.** `av_report_template_default()` gliedert den Report jetzt nach der
`(per, across)`-Logik des Pakets: *Signal by Assay Type* (output_type), *Signal by
Biosample* (biosample_name + Tau), *Target Genes* (av_map_targets + Gen-Impact +
Deep-Dive). Dazu vier additive Paketänderungen: `av_calc_enrichment(key =)` und
`av_plot_enrichment(key =)`, drei neue Registry-Blöcke (`plot_specificity_tau`,
`plot_specificity_top_element`, `table_targets`), parametrisierte Stat-Pfade
(`comparisons.<key>`, `specificity.<across>`) samt Auto-Compute, und ein
Spalten-Guard (`requires_cols`), der einen Block überspringt statt den Report
abzubrechen.

**Warum.** Die alte Vorlage gruppierte durchgehend nach `output_type`. Die
Gewebe-Achse und die Spezifität kamen nirgends vor, das Zielgen nur als deskriptive
Genrangliste. Für die Gewebe-Achse war kein datensatzspezifischer Code nötig, nur
eine zweite Fisher-Rechnung — die aber am festen Schlüssel `enrichment` scheiterte:
die zweite Rechnung überschrieb die erste. Der `key`-Parameter ist die kleinste
Lösung, abwärtskompatibel (Default `"enrichment"`, alle bestehenden Aufrufer
unverändert).

**Bewusst nicht gemacht.** (1) `plot_enrichment_bar` steht nicht mehr in der
Vorlage: es sortiert nach `-log10(p_adj)`, wodurch das abdeckungsstärkste Modul
(SPLICE_JUNCTIONS, n=18.350, depletiert) die stärkste Anreicherung (ATAC, OR 18)
verdrängt. Der Volcano trägt die Sektion, weil seine x-Achse die Effektstärke ist.
Ein `sort_by`-Argument für den Balkenplot bleibt offen. (2) Keine
Transkriptionsfaktor-Achse: `transcription_factor` ist ein Modalitäts-Unterparameter
und braucht einen `av_subset()` auf CHIP_TF vor dem Test; die Report-Engine kennt
keinen Subset-Schritt pro Block. Teilweiser Ersatz: die Spalte `supporting_tfs` der
Zielgen-Tabelle. (3) Das zweite, identische `plot_ridges` und drei der acht
Deep-Dive-Gene sind gestrichen (Duplikat bzw. Pseudogen-Rauschen).

**Randbedingung, die gehalten wurde.** Kein Genname, kein Gewebename, keine
Datensatz-Konstante im Code. Jeder Parameter der Vorlage ist ein Spaltenname des
AlphaGenome-Kanonschemas, kein Wert daraus. Dass die BCL11A-Daten damit gut
erzählt werden, macht die Datenlage: die Biosample-Anreicherung markiert von sich
aus ausschließlich blutbildende Samples als angereichert und HepG2 als depletiert.

**Latente gleiche Falle.** `$stats$specificity` ist weiterhin allein nach `across`
verschlüsselt; ein zweites `per` überschreibt dieselbe Zelle. Für diese Vorlage
unkritisch (nur eine Spezifität), aber bei der nächsten ist derselbe Eingriff fällig:
`key = across` als Default-Argument in `av_calc_specificity()`.

## 2026-08-13 — Alle 59 exportierten Funktionen haben ein lauffaehiges Beispiel

Nachtrag zur Umstellung auf echte Daten: 13 exportierte Funktionen hatten gar keinen
@examples-Block, darunter av_create_report und av_plot_locus. Das verletzte die eigene Regel
in CLAUDE.md und waere von BiocCheck angemerkt worden. Geschlossen: 59 von 59 Exports haben
jetzt ein Beispiel, alle 13 neuen laufen UNGEGATET auf der ausgelieferten CSV. Kein
\dontrun, kein interactive(), kein requireNamespace. Nachgewiesen: 59 Beispiele ausgefuehrt,
0 Fehler, 35 s gesamt, keine Artefakte im Arbeitsverzeichnis.

Drei Annahmen, die beim Bauen empirisch widerlegt wurden statt uebernommen zu werden:

1. Die Aufgabenstellung gab vor, render_av_plot und render_av_plotly muessten hinter
   if (interactive()), weil sie eine Shiny-Session braeuchten. Ausgefuehrt trifft das nicht zu:
   beide geben ihre Renderfunktion ohne Fehler zurueck, die Session wird erst beruehrt, wenn
   Shiny die Renderfunktion aufruft, und .av_compute_sf() hat dafuer bereits einen
   NULL-Session-Fallback. Ein Gate haette die Rumpfe unter R CMD check zu totem Code gemacht,
   also genau das erzeugt, was BiocCheck bemaengelt.
2. tests/testthat/test_shiny_report_builder.R behauptet im Kopfkommentar, shiny::testServer
   sei hier unbrauchbar, weil das renderUI-plus-Observer-Muster eine Endlosschleife ausloese.
   Das gilt nur, wenn output$rb_block_list tatsaechlich gerendert wird; testServer wertet
   Outputs traege aus. Das Beispiel von av_server_report_builder faehrt deshalb den echten
   Add-Block-Ablauf ueber session$setInputs() in 1,6 s durch (27 -> 28 Bloecke) und braucht
   kein Gate.
3. av_plot_locus schien die schweren Suggests-Pakete zu brauchen. .av_get_gene_coords() faellt
   ohne TxDb/org.Hs.eg.db auf ein Variantenfenster zurueck, also laeuft das Beispiel auf einer
   Pruefmaschine ohne die Annotationspakete ebenso.

Nebenbei korrigierte Dokumentationsfehler, die beim Schreiben der Beispiele auffielen:
.av_estimate_height @param base_height nannte 400, die Signatur ist 450L; av_create_report
@param open verschwieg, dass es nur interaktiv wirkt; av_server_report_builder hatte gar kein
@return.

Offen, bewusst nicht angefasst: R/17_shiny_report_builder.R enthaelt Section-Divider und
Was-Kommentare, die die Autoren-Checkliste verbietet; av_create_report traegt ein unbenutztes
@importFrom tools file_path_as_absolute.
