# PD-Feedback 15.07.2026 — vollständige Extraktion

**Quelle:** `paper/application_note_PD_15.07.2026.docx` (Word-Datei mit Kommentaren + Tracked Changes, nicht PDF)
**Autor:** pouria dasmeh · **Bearbeitungszeitraum:** 2026-07-14, 18:22–19:12 UTC
**Umfang:** 4 Randkommentare · 4 eingefügte `(PD: …)`-Inline-Notizen · 127 Tracked-Change-Operationen in 15 Absätzen

**Umsetzungsstand (03.08.2026): abgeschlossen.** Alle Kommentare und Tracked Changes sind adressiert, die Folgewirkungen E1–E9 aufgelöst, die Stilregeln A1–A8 durchgezogen. Offen ist allein P12 (Figure-1-Panel-A-Wahl).

| Status | Stellen |
|---|---|
| **Kommentare** | C56 (auch in Figure-1-Caption und Intro durchgezogen), C61 (alle Ankündigungs-Doppelpunkte), C62, C71 (Pareto-Front formal über Gl. (2)/(3)) |
| **Aufträge** | P22 (Pareto-Absatz neu, Rechenweg ergänzt), P33 (gain-of-function/„lesion" gestrichen, Fazit angeglichen), P40 (Ziel-Gen-Absatz beginnt mit `av_map_targets()`) |
| **Tracked Changes** | P3, P9, P13, P16, P17, P18, P19, P29, P30, P31, P37, P38, P41, P47, P48 |
| **P12** | Figure 1 Panel A ist jetzt ein Auszug der CSV (`paper/make_figure1_intro.R`): zehn echte Zeilen, eine je Modalität, 10 der 25 Spalten (durchgehend belegte bevorzugt). Die beiden Score-Spalten rechts, die übrigen 15 Metadaten-Spalten hinter einer Ellipsen-Spalte. Panel B (Tracks je Modalität) unverändert. Der Zählweisen-Gegenentwurf wurde verworfen. |

**Auflösung der beiden Konflikte E3/E4.** Pouria streicht an beiden Stellen die Wertung, nicht den Befund („a naive $\tau$ **missed** the tissue", „the gene-level signal **was indirect** … **Still**"). Die Befunde stehen jetzt als gemessene Werte da: τ je Modalität 0.06 (ATAC) bis 0.30 (DNase) aus `paper/supplementary/S1_per_modality_tau.csv`; „pooling all tissues placed it sixth, behind neighbouring pseudogenes" aus `notebooks/BCL11A_case_study.md:260`. Damit sind A1/A4 erfüllt und die fünf Stellen, die sich auf den Kontrast berufen, haben wieder ein Antezedens.

**Zwei Punkte abweichend von PDs ersatzloser Streichung.** Die Benchmark-Begründung gegen CADD/REVEL/AlphaMissense (E7) und die Absicherung zum Priority-Rank (E8) stehen jetzt im Limitations-Absatz. Dort stören sie seine Positivwendung in der Discussion nicht und bleiben als Antwort auf erwartbare Reviewer-Einwände erhalten.

**Zusätzlich entfernte Rhetorik** (über PDs Anmerkungen hinaus, auf Wunsch): beide „rather than hiding"-Formulierungen, „The recovered signal stood out against this internal negative background", „AlphaVaR discriminating rather than flagging everything", „deliberately … incommensurable signals", sowie alle „X, not Y"-Konstruktionen („It ranks variants, not tissues", „not by phenotype-level association", „recovered … not by a pooled τ", „follows the predicted functional signal rather than position").

---

## A · Übergreifende Stilregeln (gelten für den ganzen Text, nicht nur die markierte Stelle)

| # | Regel | Herkunft |
|---|---|---|
| A1 | **Keine „Ankündigungs-Phrase + Erklärung"-Konstruktion.** Nicht erst ein Schlagwort setzen („Conditioning matters:") und dann erläutern. Sprache so einfach, dass sie fast banal wirkt — Ziel ist die Botschaft, nicht der Stil. | C61 |
| A2 | **Nie „which"/„what" ohne expliziten Bezug.** Immer das Referenzobjekt nennen („which **variant**"). | C62 |
| A3 | **AlphaGenome-Tracks nicht als „uninformative" abtun.** Sie sind nicht uninformativ, sie haben ein niedriges Signal-Rausch-Verhältnis. | C56 |
| A4 | **Kein AlphaGenome-Bashing.** Das Problem als Interpretations­aufgabe framen, nicht als Defizit des Tools („no standard way", „none of them reproducible" → gestrichen). | Tracked Changes P3, P9, P13 |
| A5 | **Keine Überinterpretation der Vorhersagen.** Aus AG-Prediction allein keine mechanistische Klassifikation ableiten (gain-of-function). Bei „effect predictions" bleiben. | P33-Notiz, P31 |
| A6 | **Kein Pathologie-Vokabular** für nicht-pathologische Sachverhalte („lesion"). | P33-Notiz |
| A7 | **Keine rhetorischen Kontraste / kein „lautes Denken".** Formulierungen wie „rather than hiding it" streichen; Methode erklären statt Haltung begründen. | P22-Notiz |
| A8 | **„CSV" vermeiden**, wo „output" gemeint ist. | P3 |

---

## B · Randkommentare (4)

### C56 — Abschnitt 2, „Finding significant, non-random effects"
> **Anker:** „tracks, most of them uninformative."
> **PD:** *Avoid this phrase "most of them uninformative". They are not informative but may have low S/N ratio.*

PD hat die Phrase im selben Zug bereits gestrichen. **Folgeprüfung:** Dieselbe Formulierung steht noch in Figure-1.1-Caption (P11: „the few informative tracks are buried among many uninformative ones") und in P42 („most tracks were uninformative") — beide sind noch nicht angepasst.

### C61 — Abschnitt 2, „Measuring how specific an effect is"
> **Anker:** „Conditioning matters:"
> **PD:** *Avoid all instances of announcing a brief phrase and then explaining the meaning like here. Use simple, easy to understand language to the extent you may think it's ridiculous to write that simple :)) It's not! The purpose is to convey a message.*

**Wichtig:** „all instances" — betrifft alle Doppelpunkt-Schlagwort-Konstruktionen im Text, u. a. „Conditioning matters:", „A ranking is a value choice, not…", „A descriptive ranking was needed here:", „The target-gene mapping was direct:".

### C62 — Abschnitt 2, „Prioritizing candidate variants"
> **Anker:** „ch variant" (in „which variant")
> **PD:** *Almost never use "which", "what", … without making the reference explicit.*

Im selben Zug korrigiert („which" → „which variant"). Gilt als generelle Regel weiter.

### C71 — Abschnitt 2, nach Gleichung (2.2)
> **Anker:** „a weight-free Pareto front"
> **PD:** *I know the Pareto front but am confused on how you used this here. Pareto front is used in optimization and when we deal with more than two dimensions to consider. If not mistaken, you mean that for those criteria that do not become the first rank we consider Pareto Front as the variant might optimize two properties at the same time.*

**Offen:** PD versteht die Verwendung nicht und rät die Bedeutung. Verlangt Klärung — zusammen mit der P22-Notiz („explain how you will calculate it").

---

## C · Eingefügte `(PD: …)`-Inline-Notizen (4)

| Position | Notiz | Bezugsstelle |
|---|---|---|
| **P12** (Intro, nach Figure 1.1) | *try to show that AlphaVaR helps biological interpretation of AlphaGenome* | Rahmen-Auftrag für Intro-Ende: Nutzen positiv formulieren |
| **P22** (Abschnitt 2, nach Gl. 2.2) | *the following paragraph needs rewriting. It seems we are talking loudly and brainstorming about some ideas. If you use pareto front, explain how you will calculate it and avoid phrases like "rather than hiding it"* | **P24**: „A ranking is a value choice, not an intrinsic property of the data; exposing the criteria and the Pareto front makes that choice explicit rather than hiding it inside a constant or a trained model. …" |
| **P33** (Case Study, nach Richtungs-Absatz) | *the following sentence needs to change or remove altogether. i) to call the variant gain-of-function only from AG's prediction is overstatement. Keep it focused on effect predictions. ii) what does coding lesion mean? Lesion is a pathology-term!* | **P34**: „This pattern is consistent with a non-coding enhancer gain-of-function rather than a splice or coding lesion." |
| **P40** (Case Study, vor „Which gene is the target?") | *the way you transition between direct and indirect is very confusing! The reason is that you write first something is indirect (gene-level signal) and then two sentences down you say another thing is direct (target-gene mapping). Why not to start with target gene mapping?* | **P41** — PD hat den Absatz bereits entsprechend umgebaut (siehe D-Tabelle) |

---

## D · Tracked Changes, absatzweise (15 Absätze)

### P3 — Summary/Abstract
| | |
|---|---|
| **vorher** | „The output is rich, but a single variant produces a large, unranked CSV of thousands of scored tracks, **and there is no standard way to read robust signal from it or to judge what the predictions reveal.**" |
| **PD** | „**This rich output where a single variant is scored across thousands of biological tracks may limit the applicability of AlphaGenome in biological interpretation of non-coding variants.**" |

Weitere Änderungen im selben Absatz:
- „Because **every AlphaGenome output has an identical column layout, one set of tools** applies to any part of the variant scoring **CSV**" → „Because **the structure of AlphaGenome's output is identical for every single variant, AlphaVaR** applies to any part of the variant scoring **output**"
- Doppelpunkt-Liste aufgelöst: „…testable regulatory hypotheses**:** tests that…**;** a specificity index…**;** and a…" → „…testable regulatory hypotheses**. We propose** tests that…**,** a specificity index…**,** and a…"

### P9 — Introduction
| | |
|---|---|
| **vorher** | „**This depth is also the difficulty.** … **Although only a small subset of tracks is informative, the output offers no way to distinguish them from the many uninformative ones, so the same data can support different conclusions, none of them reproducible** (Figure 1.1)." |
| **PD** | „**This data richness can also make biological interpretations challenging.** … **Identifying which tracks are informative from the many uninformative ones, is a key step towards reproducible and interpretable analysis by AlphaGenome** (Figure 1.1)." |

> ⚠ PDs Satz enthält ein überflüssiges Komma vor „is a key step" und benutzt weiterhin „uninformative ones" — im Widerspruch zu C56.

### P13 — Introduction, Ecosystem
| | |
|---|---|
| **vorher** | „The official AlphaGenome software **addresses the step before this** (Google DeepMind 2025). **It provides** a Python interface … utilities. **What is missing is the step after: a framework that treats the output as a structured analytical object and supports reproducible interpretation of the whole variant scoring CSV.**" |
| **PD** | „The official AlphaGenome software (Google DeepMind 2025) **provides** a Python interface … utilities." |

> ⚠ Das gesamte Gap-Statement ist gestrichen. **Folge:** P14 beginnt weiterhin mit „Here we present AlphaVaR, an R package that **fills this gap**" — der Bezug existiert nicht mehr. Muss zusammen mit der P12-Notiz neu gebaut werden.

### P16 — „A typed object for the output"
- „stays compact in memory" → „stays compact in **the** memory"
> ⚠ Sprachlich schlechter (idiomatisch ist „in memory"). Nicht übernehmen.

### P17 — „Finding significant, non-random effects"
- „A variant scoring CSV contains" → „A variant scoring CSV **file** contains"
- „thousands of tracks**, most of them uninformative**." → „thousands of tracks." *(→ C56)*
- „reports an effect size **next to** its p-value" → „reports an effect size **with** its p-value"

### P18 — „Measuring how specific an effect is"
- „AlphaVaR computes the specificity index" → „**To this end,** AlphaVaR computes the specificity index"
- „Conditioning matters:" unverändert stehen gelassen, aber via C61 zur Streichung markiert

### P19 — „Prioritizing candidate variants"
- „the practical question is **which** is most likely to drive" → „**which variant** is most likely to drive" *(→ C62)*
- „AlphaVaR separates **this** into" → „separates **this task** into"
- „the nearest gene by **transcription-start-site distance**" → „the nearest gene by **the distance to the transcription-start-site**"

### P29 — Case-Study-Einleitung
Neuer Schlusssatz angehängt:
> „**In the following sections, we first introduce the biological questions that can be addressed using AlphaGenome predictions and then demonstrate how AlphaVaR facilitates their systematic interpretation and prioriotization.**"

> ⚠ Tippfehler PD: „prioriotization" → *prioritization*.

### P30 — „Which modalities carry the effect?"
- „where extreme scores were **over-represented**" → „where extreme scores were **over- or under-represented**"
  *(deckt die Splice-Depletion ab, die im selben Satz berichtet wird)*

### P31 — Richtungsaussage
| | |
|---|---|
| **vorher** | „…consistent in 96% of ATAC tracks, **so the variant increased regulatory activity rather than abolishing it.**" |
| **PD** | „…consistent in 96% of ATAC tracks, **consistent with the variant increasing the regulatory activity.**" |

Kausalanspruch → Konsistenzaussage. Gleiche Linie wie A5.

### P37 — „In which tissue/cell type does it act?"
| | |
|---|---|
| **vorher** | „**Pooled across all modalities, the variant's per-tissue specificity was low: the sequence-level effect was broad, and a naive τ missed the tissue/cell type. We therefore** scanned specificity per modality…" |
| **PD** | „**Next, we** scanned specificity per modality…" |

> ⚠ **Inhaltlicher Konflikt:** Damit fällt die Begründung weg, *warum* per-Modalität konditioniert wird — genau der methodische Kernpunkt (C61-Beispiel „Conditioning matters"). P42 verweist noch auf „specificity that appeared only under modality conditioning" und „the pooled specificity was low"; Figure 3.1C zeigt die Konditionierung. Rückfrage an PD nötig oder Umformulierung, die den Grund behält, ohne AG schlechtzureden.

### P38 — „Which regulators drive it?"
| | |
|---|---|
| **vorher** | „Having placed **the effect** in accessible chromatin **in** the hematopoietic lineage, we asked **which transcription factors were responsible by restricting to TF-binding tracks and ranking all 751 profiled factors** by their effect" |
| **PD** | „Having placed **the variant's effect** in accessible chromatin **within** the hematopoietic lineage, we **then ranked 751 profiled transcription factors** by their effect" |

> Die Methodeninfo „by restricting to TF-binding tracks" ist entfallen — prüfen, ob sie in Caption/Methods erhalten bleibt.

### P41 — „Which gene is the target?" *(setzt die P40-Notiz um)*
| | |
|---|---|
| **vorher** | „…only three of them protein-coding (BCL11A, PAPOLG, REL). **The gene-level signal was indirect, since the strongest scores sat in chromatin tracks that carry no gene name. Still, read per** hematopoietic tissue, BCL11A was the most frequent top gene (14 of 34 tissues; Figure 3.1F)**, where the pooled gene-level signal ranked it only sixth, behind neighbouring pseudogenes. The target-gene mapping was direct: it linked** the chromatin signal to BCL11A…, **robust** across mean, median and max aggregation." |
| **PD** | „…**and** only three of them **are** protein-coding, **namely** BCL11A, PAPOLG, REL. **Per** hematopoietic tissue, BCL11A was the most frequent top gene (14 of 34 tissues; Figure 3.1F). **AlphaVaR links** the chromatin signal to BCL11A…, **robut** across mean, median and max aggregation." |

> ⚠ Tippfehler PD: „robut" → *robust*.
> ⚠ Der Vergleich „pooled ranking nur Platz 6, hinter Pseudogenen" ist gestrichen — das war das Argument, dass die Konditionierung etwas leistet. Gleiches Muster wie P37.
> ⚠ Tempuswechsel: „AlphaVaR **links** … and **returned** it" — inkonsistent.

### P47 — Discussion, Absatz 1
| | |
|---|---|
| **vorher** | „…rarely whether a variant has some predicted effect, **which the breadth of the output nearly guarantees, but which effects are robust, interpretable and worth pursuing.**" |
| **PD** | „…rarely whether a variant has some predicted effect, **as predictions are distributed across numerous modalities, assay and biosamples. Rather the challenge is to identify which signals are robust, reproducible across related contexts and statistically compelling enough to warrant biological interpretation and experimental follow-up.**" |

- „an interface that opens the whole pipeline **to collaborators who do not program**" → „**without the need for programming**"
- gestrichen: „**; these scalar predictors address a different problem and are not directly comparable.**"

> ⚠ Tippfehler PD: „numerous modalities, assay and biosamples" → *assays*.
> ⚠ Mit dem gestrichenen Halbsatz entfällt die Begründung, warum kein Benchmark gegen CADD/REVEL/AlphaMissense gezeigt wird — ein zu erwartender Reviewer-Einwand.

### P48 — Discussion, Limitations
| | |
|---|---|
| **vorher** | „…needs external evidence such as GWAS–tissue colocalization or eQTL fine-mapping. **The priority rank orders candidates within a locus and is not a significance statistic.**" |
| **PD** | „…needs external evidence such as GWAS–tissue colocalization or eQTL fine-mapping. **Nevertheless, AlphaVaR can be used to prioritized the predicted molecular consequences of GWAS variants across tissues, cell types and molecular modalities, providing functional evidence that can complement statistical fine-mapping and variant prioritization.**" |

> Limitation → Positivwendung (Anschluss an GWAS/Fine-Mapping als Anwendungsfeld).
> ⚠ Tippfehler PD: „can be used to prioritized" → *to prioritize*.
> ⚠ Die Aussage „priority rank is not a significance statistic" ist ersatzlos entfallen — inhaltlich relevante Absicherung.

---

## E · Konsequenzen, die PD nicht selbst aufgelöst hat

| # | Punkt | Betroffen |
|---|---|---|
| E1 | „**fills this gap**" ohne Antezedens, nachdem das Gap-Statement in P13 gestrichen wurde | P14 |
| E2 | „uninformative" steht weiter in Figure-1.1-Caption und im Case-Study-Fazit — Widerspruch zu C56 | P11, P42 |
| E3 | Begründung der Modalitäts-Konditionierung gestrichen (P37), aber Fazit und Figure verweisen weiter darauf | P37 ↔ P42, Fig. 3.1C |
| E4 | „pooled ranking Platz 6" gestrichen (P41) — dasselbe Muster: Negativkontrolle entfernt | P41 ↔ P42 |
| E5 | Pareto-Front: PD versteht die Verwendung nicht, verlangt Rechenweg + Streichung von „rather than hiding it" | C71 + P22-Notiz → P21, P24 |
| E6 | „gain-of-function" / „coding lesion" muss neu formuliert oder gestrichen werden | P34, wirkt auf P42 („non-coding gain-of-function enhancer") |
| E7 | Benchmark-Begründung gegen CADD/REVEL/AlphaMissense entfallen | P47 |
| E8 | „priority rank is not a significance statistic" entfallen | P48 |
| E9 | Tippfehler in PDs eigenen Einfügungen: *prioriotization* (P29), *robut* (P41), *assay* (P47), *to prioritized* (P48), *in the memory* (P16) | — |
