# PD-Feedback — offene ToDos (Stand 15.06.2026)

Quelle: handschriftliche PDF-Anmerkungen + 4 Textpunkte [P1]–[P5]. Erledigtes ist entfernt.
Zeilennummern → `application_note.Rmd` (verschieben sich beim Editieren).

**Konvention:** AlphaGenome-Output = „variant scoring CSV"; `av_import_csv()` bleibt.

---

## Noch offen

| ID | Stelle | Aufgabe |
|----|--------|---------|
| H35 | Discussion Z. ~265 ff. | Gegencheck: Limitationen in einem Absatz, dann Ausblick (aktuell weitgehend so — nur prüfen, ggf. Future-work klarer abtrennen). |
| (neu) Panel D | `make_figure2.R`, Panel D | Optional: DNase-Biosamples clustern wie Panel E nahe 1.0 — dieselbe x-Achsen-Begrenzung würde auch hier helfen. Soll ich? |

## Zur Entscheidung / Diskussion mit PD

| ID | Thema |
|----|-------|
| H22 | Echte (separate) negative control? — vorerst über internen Negativ-Hintergrund adressiert (Satz eingebaut). Falls PD eine dedizierte Kontroll-Variante will: größerer Zusatz, Scope klären. |
| H17 | TSS-Distanz-Mapping — als Limitation ergänzt; PD wollte das „besprechen". |
| H29 | Motivations-Figur gebaut (siehe unten) — Format/Platz mit PD abstimmen (jetzt 3 Figuren). |

---

## Erledigt (15.06.)

**Von dir:** H7, H10, H13, H15, H20(1×), H25(Header), H30, H31.

**In diesem/letztem Durchgang von mir:**
- H1 — Zitat aus Abstract raus → „AlphaGenome (Google DeepMind)" (Recherche: Bioinformatics-App-Notes haben zitatfreie Abstracts).
- H2/H6/H6b — „variant scoring CSV" überall.
- H3 — „identical column layout, one set of tools…" (doppeltes „the same" weg).
- H8 — „applies statistical tools…".
- H9, H11 — „an AlphaGenome output", „score-setting function".
- H12 — „uninformative" statt „noise" (Doppelung weg).
- H14 — „assigns each variant to a target gene".
- H17 — TSS-Distanz als Limitation ergänzt.
- H18 — Parameter **d** definiert.
- H19 — Shiny-/Sensitivitäts-Satz ganz entfernt.
- H20 — „The AlphaVaR Index" an **allen** 3 Stellen (Implementation + 2× Discussion).
- H22 — Satz zum internen Negativ-Hintergrund (Splice depletiert, meiste Tracks uninformativ, niedriges gepooltes τ).
- H23 — „This pattern is consistent with a non-coding enhancer gain-of-function…".
- H26 — „carried the most tissue-concentrated **signal**" (nicht „assay").
- H27 — Application komplett in Vergangenheit (biologische Fakten bleiben Präsens).
- H28 — „1 Mb scored interval contains 23 annotated genes, only three protein-coding (BCL11A, PAPOLG, REL)".
- H29 — **neue Figure 1** „raw output ist unübersichtlich" (`paper/make_figure_intro.R` → `figures/figure_intro_problem.pdf`): (A) Tracks/Modalität, (B) raw-vs-quantile-Wolke. In Intro eingebaut; Workflow→Fig. 2, Case-Study→Fig. 3.
- H32 — „export"→„output" (restliche Stellen).
- H33 — langen Satz gesplittet.
- H34 — „limitations follow from **our approach**".
- H36 — „pursue submission".
- H38 — Caption: „n is the number of tracks in each group".
- H39/H40 — `make_figure2.R`: Panel B eng auf 0–1, Panel E auf 0.5–1.0 (TF-Boxen aufgefächert).
- H41 — „distance effect constant" (beide Stellen).
- Tippfehler/Grammatik: funtcion, statistcal, doppelte Leerzeichen, „an AlphaGenome's output", „assay(Figure", „and submission".

**Verworfen (Fehlinterpretation):** H4, H5.

---

## Update 03.07. (nach AlphaVarIndex→Ranking-Rewrite)

Rewrite hatte Teile des Feedbacks überschrieben. Vollständiger Re-Audit gegen die
handschriftliche PDF durchgeführt. Jetzt erledigt:

- **Panel D** (offen war „limit the x-axis range") — x-Achse auf 0.6–1.0 gezoomt
  (`make_figure2.R`, `coord_flip(ylim=c(0.6,1))`).
- **H35** gegengeprüft: Limitationen stehen in einem Absatz, Future-work separat. OK.
- **Regression Abstract:** `[@benjamini1995]`/`[@bauer2013]` waren wieder reingerutscht
  (H1) → entfernt, Benjamini-Zitat in den Body verschoben.
- **Figure-1-Overlap** (Label-Streifen über Tabelle) gefixt; Overview-Typo
  „scoreVariant CSV"→„variant scoring CSV"; letzter „export"→„output/returned".
- **Figure 3 Panel B** (neuer Befund, kein PD-Punkt): Text/Caption behaupteten „gain",
  Panel zeigte aber absoluten Quantil-Score (vorzeichenlos) → als Gain/Loss-Richtungs-
  Panel aus signiertem Raw-Score neu gebaut. Gain-Mehrheit in allen 11 Modalitäten
  (min. 77.6%). Siehe DECISIONS.md 03.07. (falls Magnitude-Boxplot bevorzugt: rückbaubar).

**Noch offen / mit PD abzustimmen:** H22 (dedizierte Negativ-Kontroll-Variante),
H17 (TSS-Distanz besprechen), H29 (3 Figuren — Format/Platz).
