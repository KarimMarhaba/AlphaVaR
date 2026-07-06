# Briefing — Meeting mit PD: TSS-Distanz & SNP-to-Gene-Mapping (H17)

**Anlass:** PDs handschriftliche Anmerkung an Gleichung 1 (Tier-2-Distanzterm): *„Simple distance of a variant to TSS is not biologically meaningful. This SNP-to-Gene mapping is heavily discussed. We have to discuss this."*

Ziel dieses Dokuments: (1) **was AlphaVaR konkret tut** (aus dem Code, nicht aus dem Gedächtnis), (2) **warum das vertretbar ist**, (3) **Literatur, die das stützt** — und ehrliche Grenzen. Damit können wir entscheiden, wie tief wir das im Manuskript ausführen.

---

## 1. Was das Package tatsächlich tut

Quelle: `R/08_evidence.R` (`av_score_evidence`), `R/04_annotation.R` (`av_annotate_genes`). Die Zuordnung Variante → Zielgen ist **zweistufig und hybrid** — Distanz ist *nicht* der erste, sondern der nachrangige Schritt.

**Tier 1 — direkte, funktionale Evidenz (Distanz spielt keine Rolle).**
- Tracks mit `abs(quantile_score) ≥ q_threshold` (Default **0.95**, oberstes 5-%-Seltenheits-Tail) passieren das Gate.
- Unter diesen wird das am höchsten aggregierte annotierte `gene_name` zum Zielgen (Aggregation über den aktiven Score, `agg_method ∈ {mean, median, max}`).
- `decay_factor = 1.0` — **keine** Distanzstrafe, weil die Verknüpfung über die Annotation direkt ist.
- CHIP_TF / CHIP_HISTONE liefern parallel `supporting_tfs` / `supporting_marks`.

**Tier 2 — Proximitäts-Fallback (nur wenn Tier 1 leer ist).**
- Erst wenn *kein* gen-annotierter Track das Gate passiert, wird das **nächste Gen** verwendet.
- „Nächstes Gen" = strand-bewusste 1-bp-TSS-Koordinate (+ Strang: Genstart, − Strang: Genende) via `GenomicRanges::distanceToNearest` gegen eine TxDb (Default `TxDb.Hsapiens.UCSC.hg38.knownGene`).
- Die Distanz geht als **weiche exponentielle Gewichtung** ein, kein harter Cutoff:

  `decay_factor = exp( −ln2 · |dist_to_tss| / h )`,  Default `h = 50 000 bp` (Halbwertsdistanz).

**Gesamtindex (data-driven, Publikations-Default):**

`alphavar_index = max_abs_score · (n_sig_tracks / n_tracks) · decay_factor`

→ Distanz (`decay_factor`) ist **ein Faktor von dreien** und in Tier 1 konstant 1.0. Die Aggregationswahl (mean/median/max) wird im Manuskript mit ausgewiesen.

**Kernpunkte für PD:**
1. Distanz ist **nachrangig** — funktionale Evidenz schlägt Proximität.
2. Distanz wirkt **weich** (kontinuierliche Exponential-Gewichtung), nicht als „nearest-gene = Wahrheit".
3. Der Index ist explizit eine **Priorisierungs-Heuristik**, keine Kausalitätsaussage (so auch in der Discussion formuliert, in der Tradition von CADD/AlphaMissense).
4. Im BCL11A-Beispiel wird *BCL11A* (das experimentell validierte Zielgen) bei 51 kb zurückgegeben, robust über mean/median/max (für T>G nur unter max — wird offengelegt).

---

## 2. Warum das vertretbar ist (Argumentationslinie)

- **Wir behaupten keine Kausalität.** Tier-2-Distanz ist ein *Prior*/Fallback; das Tiering selbst signalisiert, dass distale, niedrig gewichtete Zuordnungen orthogonale Bestätigung brauchen.
- **Distanz ist subordiniert**, nicht primär — der häufigste Kritikpunkt („nearest gene is often wrong") trifft v. a. naive *nearest-gene-only*-Verfahren; AlphaVaR nutzt Distanz nur, wenn direkte funktionale Evidenz fehlt.
- **Die Decay-Form ist physikalisch begründet** (Kontaktwahrscheinlichkeit fällt mit Distanz, s. Teil 3) und hat **publizierten Präzedenzfall** (Exponential mit Halbwertsdistanz).
- **Die Limitation steht bereits explizit im Manuskript** (Discussion): TSS-Distanz ist eine bewusste Vereinfachung, SNP-to-Gene-Mapping bleibt ein offenes Feld.

---

## 3. Literatur (verifizierte Zitate)

> Alle DOIs/PMIDs unten wurden in der Recherche auf einer abgerufenen PubMed/PMC/EuropePMC-Seite bestätigt. Einige populäre Detail-Zahlen ließen sich **nicht** verifizieren → unter „Vor Nutzung prüfen" gelistet; diese nicht ungeprüft ins Manuskript.

### 3a. Stützt: Distanz/Decay ist ein fundierter Prior

| # | Quelle | Was es zeigt |
|---|--------|--------------|
| A1 | **Mountjoy et al. 2021**, *Nat Genet* 53:1527–1533. DOI 10.1038/s41588-021-00945-5; PMID 34711957 | Open Targets L2G: Distanz ist die **recall-stärkste Einzelevidenz**; auf 445 Gold-Standard-Loci findet nearest-gene die meisten True Positives, das ML-Modell schlägt es nur moderat in der Präzision. |
| A2 | **Fulco et al. 2019**, *Nat Genet* 51:1664–1669. DOI 10.1038/s41588-019-0538-0; PMID 31784727 | Activity-by-Contact: regulatorischer Effekt = Aktivität × 3D-Kontakt; der **Kontaktterm ist distanzabhängig**, distale Elemente werden heruntergewichtet. |
| A3 | **Lieberman-Aiden et al. 2009**, *Science* 326:289–293. DOI 10.1126/science.1181369; PMID 19815776 | Kontaktwahrscheinlichkeit fällt als **Potenzgesetz der genomischen Distanz** — physikalische Grundlage jeder monotonen Distanz-Gewichtung. |
| A4 | **Wang et al. 2020 (MAESTRO)**, *Genome Biol* 21:198. DOI 10.1186/s13059-020-02116-x; PMID 32767996 | Regulatory Potential modelliert Peak→Gen als `Σ 2^(−Distanz/Δ)` mit Halbwertsdistanz Δ — **direkter Präzedenzfall** für AlphaVaRs `exp(−ln2·|d|/h)`. |
| A5 | **Nasser et al. 2021**, *Nature* 593:238–243. DOI 10.1038/s41586-021-03446-x; PMID 33828297 | ABC-Karten verknüpfen 5 036 GWAS-Signale mit Genen; wo Hi-C fehlt, ersetzt eine **Potenzfunktion der Distanz** den Kontaktterm — Distanz als praktischer Fallback. |
| A6 | **Gazal et al. 2022 (cS2G)**, *Nat Genet* 54:827–836. DOI 10.1038/s41588-022-01087-y; PMID 35668300 | „closest-TSS" hat die **höchste Recall/Coverage** aller Einzelstrategien; komplexe Kombinationen erkaufen Präzision mit Recall-Verlust. |

### 3b. Qualifiziert / begrenzt (die ehrlichen Grenzen)

| # | Quelle | Was es zeigt |
|---|--------|--------------|
| B1 | Mountjoy et al. 2021 (= A1) | **~2/3 der kausalen Gene an GWAS-Loci sind NICHT das nächste Gen** — die sauberste zitierbare Fehlerrate. |
| B2 | Gazal et al. 2022 (= A6) | closest-TSS-Präzision fällt von 0.78 (<1 kb) auf 0.15 (100–500 kb); **43 % der sicher verknüpften SNPs** treffen nicht das nächste TSS-Gen → spricht genau für eine *weiche* Decay statt harter Zuordnung. |
| B3 | **Mostafavi et al. 2023**, *Nat Genet* 55:1866–1875. DOI 10.1038/s41588-023-01529-1 | GWAS-Kausalvarianten liegen systematisch **weiter von TSS** als eQTLs (Median 36 vs 13 kb) — der Distanz-Prior ist gerade dort schwächer, wo komplexe Merkmale sitzen. |
| B4 | **Chua, Yasar & Harmston 2022**, *Biol Open* 11. DOI 10.1242/bio.059091; PMID 35377406 | Naive nearest-gene-PPV nur ~15 % in einem Zelltyp; am SHH-Lokus **überspringen 61 % validierter Enhancer** zwischenliegende Gene. |
| B5 | **Dixon et al. 2012**, *Nature* 485:376–380. DOI 10.1038/nature11082; PMID 22495300 *(PMID nur aus Suchergebnis, nicht final seitengeprüft)* | TADs kompartimentieren das Genom; Enhancer-Reichweite wird durch **Domänenstruktur** begrenzt, nicht durch lineare Distanz. |
| B6 | **Lupiáñez et al. 2015**, *Cell* 161:1012–1025. DOI 10.1016/j.cell.2015.04.004; PMID 25959774 | TAD-Grenzdeletionen verschalten Enhancer auf Nicht-Zielgene um → Isolation steuert Targeting, nicht Distanz. |
| B7 | **Smemo et al. 2014 (FTO/IRX3)**, *Nature* 507:371–375. DOI 10.1038/nature13138; PMID 24646999 | Lehrbuch-Gegenbeispiel: Adipositas-Varianten *im* FTO (nächstes Gen) regulieren das Megabasen entfernte *IRX3*. |
| B8 | **Schoenfelder & Fraser 2019**, *Nat Rev Genet* 20:437–455. DOI 10.1038/s41576-019-0128-0; PMID 31086298 *(PMID aus Suchergebnis)* | Review: 3D-Genom ermöglicht und begrenzt langreichweitige E–P-Kontakte. |

### 3c. Synthese (reviewer-tauglich)

Distanz zum TSS ist der **stärkste Einzel-Prior** im Variant-to-Gene-Mapping (höchster Recall in Open-Targets-L2G und cS2G), und ihr Abfall mit der Distanz ist im Potenzgesetz der Chromatin-Kontakte (Lieberman-Aiden 2009) verankert, das den Activity-by-Contact-Modellen (Fulco 2019) zugrunde liegt. Eine **weiche Exponential-Decay mit Halbwertsdistanz** ist damit eine prinzipientreue, publizierte Funktionsform (MAESTRO), und sie **nur als Fallback** einzusetzen, wenn direkte funktionale Evidenz fehlt, entspricht dem Umgang des Feldes mit Distanz: ein starker Default, keine Schlussfolgerung. Sie ist ausdrücklich **kein Kausalitätsbeweis** — ~2/3 der GWAS-Kausalgene sind nicht das nächste (Mountjoy 2021), ~43 % sicher verknüpfter SNPs überspringen das nächste Gen (Gazal 2022), weil Enhancer-Skipping, TAD-Grenzen und Langstrecken-Regulation (FTO/IRX3) Regulation von linearer Nähe entkoppeln.

### 3d. Vor Manuskript-Nutzung prüfen (nicht seitenverifiziert)

- „Distanz ist das **wörtlich #1-gerankte** L2G-Feature" — **nicht** bestätigt; Open-Targets-Doku nennt *neighbourhood/relative* Distanz > absolute. → Formulierung „stärkste/recall-stärkste Einzelevidenz" verwenden, nicht „Top-Feature".
- Gaulton, Preissl & Ren 2023 (*Nat Rev Genet* 24:516–534) — als V2G-Review relevant, aber **kein PMID gefunden**; vor Zitat verifizieren.
- „Fünffache Variation des E–P-Effekts über 0–200 kb" (Mol Cell 2024) — Quelle HTTP 403, **Zahl unbestätigt**, nicht zitieren.
- Dixon 2012 (PMID 22495300) und Schoenfelder 2019 (PMID 31086298): DOIs solide, PMIDs nur aus Suchergebnis — vor Manuskript final prüfen.

---

## 4. Entscheidungsvorschläge für das Meeting

1. **Reicht der Status quo?** Methods schlank + eine Limitation in der Discussion (bereits ergänzt) — oder
2. **Methods-Halbsatz** bei Tier 2 ergänzen, dass Distanz ein positioneller Fallback-Prior ist (1–2 Sätze, ggf. mit Zitat A1/A6).
3. **Tiefe der Diskussion:** Wollen wir die Grenzen (B1/B2/B7) im Manuskript belegen, oder genügt der knappe Limitation-Satz? Für eine 4-Seiten-App-Note tendenziell knapp + 1–2 Schlüsselzitate.
4. **Decay-Halbwertszeit (50 kb):** als Annahme deklariert; Sensitivität dazu „should be reported" (steht bereits in den Limitations). Wollen wir eine kurze Sensitivitätsanalyse ins Supplement?

*Zitate in Teil 3a/3b sind verifiziert; alles unter 3d vor Verwendung prüfen.*
