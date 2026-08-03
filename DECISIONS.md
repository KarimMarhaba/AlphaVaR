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
