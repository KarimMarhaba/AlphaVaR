# AlphaVarIndex (AVI) — Literatur-Verankerung

Zitierbare Einordnung für Methods/Discussion. Frage: Hat jede Design-Entscheidung
des AVI Präzedenz in der Variant-Prioritization-Literatur? Quelle: Deep-Research-Lauf
2026-06-19 (21 Quellen gefetcht, 92 Claims extrahiert, 25 adversarial verifiziert,
22 bestätigt, 3 gekillt). Alle Belege aus primären/peer-reviewed Quellen oder
offizieller Dokumentation, unanimous (3-0) verifiziert sofern nicht anders vermerkt.

AVI (data_driven): `AVI = max_abs_score × confidence_modifier × decay_factor`

## Kernaussage

Jede einzelne Komponente des AVI hat belegbare Präzedenz. **Kein** etablierter Index
kombiniert sie in der exakten multiplikativen `Effekt × Confidence × Decay`-Form.
Positionierung fürs Paper: etablierte Bausteine, transparent (untrainiert,
multiplikativ) neu zusammengesetzt.

## Belege pro Komponente

### #1 — DL-Predictor-Outputs → ein aggregierter Per-Varianten-Score
Etabliertes Designmuster. Präzedenz (8 Quellen, high confidence):

- **ExPecto** — DL-Chromatin-Features → gewebespezifische regularisierte lineare
  Expressionsmodelle. Zhou et al. 2018. https://pmc.ncbi.nlm.nih.gov/articles/PMC6094955/
- **AbExp** — Enformers ~5.313 Tracks → Elastic-Net-Gewebeexpression. Nat Commun 2025.
  https://www.nature.com/articles/s41467-025-58210-w
- **CADD** — heterogene Annotationen → logistische Regression.
- **Sniff** — Borzoi-Effekte → PolyFun Per-Varianten-Prior. bioRxiv 2025-07.
  https://www.biorxiv.org/content/10.1101/2025.07.09.663936v1.full.pdf
- **BTS** — tausende Omics-Annotationen → Bayesianische kontextspezifische Posteriors.
  https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12517339/
- **RegulomeDB v.2** — Multi-Source → heuristic ranking + probability score.
  https://pubmed.ncbi.nlm.nih.gov/37173523/ ; https://academic.oup.com/nar/article/52/D1/D1143/7511313
- **IW-Scoring** — 11 Noncoding-Scoring-Systeme → gewichtete lineare Summe.
  https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5934661/
- **Open Targets L2G** — 51 Locus-Features → XGBoost 0–1-Score.
  https://genetics-docs.opentargets.org/our-approach/prioritising-causal-genes-at-gwas-loci-l2g

### #2 — max_abs_score (Maximum des absoluten Effekts über Tracks/Gewebe)
Nahezu wörtlich präzedenziert (high confidence):

- **AlphaGenome selbst** (der Upstream-Predictor des AVI): Splicing-Scorer nehmen
  "the maximum absolute score across all tracks and genes". Stärkster möglicher Beleg.
  bioRxiv 2025-06. https://www.biorxiv.org/content/10.1101/2025.06.25.661532v1.full.pdf
- **GenoNet** (wörtlich): "for a given position, we took the maximum of GenoNet scores
  at the position across 127 tissues and cell types."
  https://www.nature.com/articles/s41467-018-07349-w
- **AbExp** — signed maximum absolute variant effect über Varianten (analoge Achse, 2-1).
- **CADD** — "minimum and maximum over cell-types" auf RegSeq-CNN-Outputs.

Caveat: bei CADD/AbExp ist der max ein Feature-Input fuer ein gelerntes Modell, beim
AVI der eigenstaendige Effekt-Term.

### #3 — confidence_modifier = n_sig_tracks / n_tracks
**Schwächste direkte Präzedenz.** Kein untersuchter Index nutzt genau diese deskriptive
Ratio. Nächster Verwandter: TURFs *gelernter* multiplikativer Modifier. → Im Paper als
AVI-eigenes Design deklarieren, nicht als zitierte Methode.

### #4 — Exponentieller TSS-Distanz-Decay
Form belegt (high confidence), der konkrete ~50 kb-Wert nicht:

- **ExPecto** — "exponential functions weighting upstream and downstream regions
  separately, with weights based on relative distance to TSS". Caveat: das sind
  Dimensionsreduktions-Basisfunktionen, kein V2G-Gewicht. PMC6094955.
- **adapted-ABC** — TF-Affinität "corrected ... by an exponential decay function",
  d0 = 5000 bp. https://academic.oup.com/bioinformatics/article/39/2/btad062/7008325
- Distanz-gefensterte V2G-Verknüpfung: **ABC** (5–10 MB Fenster, harter Cutoff),
  **AbExp** (innerhalb Gen + 5000 bp), **L2G** (Distanz zur Canonical-Transcript-TSS).

Caveat: ABC-Fenster ist ein harter Cutoff, kein weicher Decay; ExPecto-Konstanten und
adapted-ABC d0=5 kb unterscheiden sich von der AVI-Halbwertszeit ~50 kb.

### #5 — Zweistufige Gen-Zuordnung (funktional zuerst, nearest-gene Fallback)
**Neuartige Kombination** gegenüber den geprüften V2G-Frameworks (gezielter Nachschlag
2026-06-19, 25/25 Claims 3-0 bestätigt). Keines der untersuchten Modelle nutzt eine
gestufte funktional-zuerst-dann-Distanz-Kaskade; alle mischen Evidenz in EINEM Schritt:

- **cS2G** (Gazal et al. 2022) — gelernte additive Linearkombination von 7 funktional
  informierten Strategien (`Ψ_j,g ∝ Σ_k w_k·ψ_k,j,g`, Gewichte optimiert auf Recall bei
  Precision ≥0.75). **Schließt Distanz/Closest-TSS bewusst aus** ("we did not include the
  3 non-functionally informed strategies"); Closest-TSS nur als Baseline (Precision 0.34),
  43% der cS2G-Links gehen NICHT zum nächsten Gen. → starker negativer Präzedenzfall
  (verwirft Distanz, statt sie als Tier-2 zu nutzen).
  https://pmc.ncbi.nlm.nih.gov/articles/PMC9894581/
- **FUMA** (Watanabe et al. 2017) — positional/eQTL/chromatin laufen **parallel und
  unabhängig**, Outputs werden als Union/korroborierende Evidenz gemerged ("does not
  affect other mappings"); koexistierende posMap/eqtlMap/ciMap-Spalten, kein Gating.
  https://www.nature.com/articles/s41467-017-01261-5
- **Open Targets L2G** (Mountjoy et al. 2021) — ein XGBoost über 51 Features; Distanz ist
  ein Feature unter vielen, **explizit kein Fallback**. Caveat-Doku: Modell kann zu
  Nearest-Gene-Bias tendieren, aber als gelerntes Gewicht, nicht als Designregel.
  https://genetics-docs.opentargets.org/our-approach/prioritising-causal-genes-at-gwas-loci-l2g
- **Effector Index** (Forgetta et al.) — ein XGBoost → Kausalitäts-Wahrscheinlichkeit pro
  Gen/Locus; Distanz als simultanes Feature, kein Tier. **Zitierhinweis:** primär aus
  Human Genetics 2022 (https://doi.org/10.1007/s00439-022-02434-z) und bioRxiv 2020
  (https://doi.org/10.1101/2020.06.28.171561) belegen, NICHT über die FLAMES-2025-URL,
  die Ei nur zitiert.

Fazit fürs Paper: Die explizite funktional-zuerst-dann-nearest-gene-Tier-Logik als
**neuartige Kombination** deklarierbar. Confidence medium — Abwesenheit von Präzedenz über
diese vier Methoden, kein Vollbeweis. **Nicht abschließend geprüft:** EMS, ExPectos
V2G-Schritt, VEP-nearest-gene, ANNOVAR/SnpEff (Konsequenz-vor-Distanz-Priorität dort wäre
ein partieller Präzedenzfall) — falls ein Reviewer hier nachhakt, ist das die offene Flanke.

## Strukturelle Analoga für die multiplikative Form

- **ABC** — `ABC(r,g) = A_r·C_r,g / Σ A_i·C_i,g` (Activity × Contact). Fulco et al. 2019.
  https://www.nature.com/articles/s41588-019-0538-0
- **TURF** — "a tissue-specific prediction score is computed by multiplying generic score
  with the prediction score from a second random forest model" (base × modifier, analog
  zu confidence_modifier). https://academic.oup.com/nar/article/50/1/e6/6396889

Beide als *strukturelle Parallele* zitieren, nicht als Äquivalenz (siehe gekillte Claims).

## Abgrenzung (Differentiators fuer Discussion)

Die etablierten Composite-Indizes kombinieren via **gelerntem Modell** (L2G→XGBoost,
CADD→logistische Regression, AbExp→Elastic Net, TURF→Random Forest) oder **additiver**
gewichteter Summe (IW-Scoring: "weighted sum of rescaled values"). Der AVI nutzt eine
feste **multiplikative, untrainierte** Formel → interpretierbar statt Black-Box. L2G
gewichtet Distanz mit Fine-Mapping-Posterior, nicht mit einem exponentiellen ~50 kb-Kernel.

## NICHT zitieren (adversarial gekillt)

1. **AlphaGenome summiert NICHT Per-Modalitäts-Scores** zu einem Composite (0-3).
   Es nutzt max-over-tracks fürs Splicing, keine modalitätsübergreifende Summe.
2. **ABC NICHT als "kanonischen Präzedenzfall" der multiplikativen Konstruktion** (1-2).
   ABCs Kern ist Locus-Normalisierung (Scores summieren zu 1, Kompetition); der AVI-Decay
   ist absolut und un-normalisiert. Nur strukturelle Parallele.
3. Xiang-et-al-Heritabilitäts-Gewichtung — irrelevant/widerlegt (0-3).

## Offene Fragen fuer das Paper

1. **50 kb-Halbwertszeit belegen** — kein Quellen-Match (ABC d0=5 kb, ExPecto ~40 kb).
   Entweder mit median Enhancer-Promotor-/eQTL-Distanz begründen oder explizit als
   tunebaren Sensitivitätsparameter framen.
2. **confidence_modifier als novel deklarieren** — keine direkte Präzedenz fuer n_sig/n_tracks.
3. **V2G-Kaskade (#5)** — geklärt: neuartig ggü. cS2G/FUMA/L2G/Effector Index. Offene
   Flanke nur noch EMS / ExPecto-V2G / VEP / ANNOVAR / SnpEff (nicht abschließend geprüft).
4. **Multiplikativ vs. gelernt** — Reviewer wird fragen "warum lernt ihr die Gewichte
   nicht?". Ggf. Head-to-head gegen L2G/CADD auf Benchmark, um transparente Formel zu
   verteidigen.

## Quellenliste

| Methode | URL | Stuetzt |
|---|---|---|
| ExPecto | https://pmc.ncbi.nlm.nih.gov/articles/PMC6094955/ | #1, #4 |
| AbExp | https://www.nature.com/articles/s41467-025-58210-w | #1, #2, #4 |
| RegulomeDB v.2 / CADD | https://academic.oup.com/nar/article/52/D1/D1143/7511313 | #1, #2 |
| RegulomeDB v.2 | https://pubmed.ncbi.nlm.nih.gov/37173523/ | #1 |
| Sniff (Borzoi/PolyFun) | https://www.biorxiv.org/content/10.1101/2025.07.09.663936v1.full.pdf | #1 |
| BTS | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12517339/ | #1, #5 |
| IW-Scoring | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5934661/ | #1, Differentiator |
| Open Targets L2G | https://genetics-docs.opentargets.org/our-approach/prioritising-causal-genes-at-gwas-loci-l2g | #1, #4, #5, Differentiator |
| AlphaGenome | https://www.biorxiv.org/content/10.1101/2025.06.25.661532v1.full.pdf | #2 |
| GenoNet | https://www.nature.com/articles/s41467-018-07349-w | #2 |
| adapted-ABC | https://academic.oup.com/bioinformatics/article/39/2/btad062/7008325 | #4 |
| ABC (Fulco 2019) | https://www.nature.com/articles/s41588-019-0538-0 | #4, struktur. Analog |
| TURF | https://academic.oup.com/nar/article/50/1/e6/6396889 | struktur. Analog (confidence) |
| cS2G (Gazal 2022) | https://pmc.ncbi.nlm.nih.gov/articles/PMC9894581/ | #5 (negativ: schließt Distanz aus) |
| FUMA (Watanabe 2017) | https://www.nature.com/articles/s41467-017-01261-5 | #5 (negativ: parallel union) |
| Effector Index (Forgetta) | https://doi.org/10.1007/s00439-022-02434-z | #5 (negativ: ein XGBoost) |

Caveat Zeitsensitivität: AlphaGenome (bioRxiv 2025-06), Sniff (bioRxiv 2025-07), AbExp/BTS
(2025) sind sehr aktuell; AlphaGenome/Sniff sind Preprints, Wortlaut kann sich in finalen
Versionen verschieben.

## AVI-Redesign — Diskussionsstand (2026-06)

Code-/Wissenschafts-Prüfung: Der AVI als Composite (`max_abs_score × confidence_modifier
× decay_factor`) verdient sich nicht.
- `max_abs_score` = `av_summarize` (redundant).
- `confidence_modifier` (n_sig/n_tracks): bestraft Gewebespezifität, durch Track-Imbalance
  konfundiert (Bypass/unbalanced), widerspricht Tau. → entfernen (höchstens als Filter
  `n_sig_tracks >= k`, nicht als Multiplikator).
- `decay_factor`: redundant (AlphaGenome encodiert Distanz schon im Predictor),
  Tier1/Tier2-Asymmetrie (×1 vs ×decay) macht Scores über die Tier-Grenze unvergleichbar,
  50 kb willkürlich. → aus dem Score raus, höchstens separate V2G-Konfidenz-Spalte.
- Target-Gen-Kaskade: Tier 1 liest nur AlphaGenomes eigene `gene_name`-Labels (per
  Konstruktion trivial); Tier 2 = nearest-gene = schwacher Baseline (cS2G schließt ihn
  aus, 43% der Links nicht zum nächsten Gen). "Novel by absence of precedent" ≠ wertvoll.
  Löst zudem NICHT den harten V2G-Fall (positionelles Element ohne gene_name → distales
  Gen) und ignoriert AlphaGenomes CONTACT_MAPS, das richtige Substrat dafür.

ZURÜCKGEZOGENE Vorschläge (auf Prüfung nicht haltbar):
- `max_abs_score × Tau`: erbt alle Composite-Einwände (inkommensurabel, hart-Null bei
  Tau≈0, keine Einheit). Zeigt Spezifität nur in die richtige Richtung, mehr nicht.
- Contact-Maps-V2G (ABC-artig): legitime Zukunftsrichtung, aber schwergewichtig (eigene
  Validierung gegen CRISPR-Goldstandard), NICHT für ein UX-Reframe.

Empfohlener Weg (Reframe, kein neues Modell, alle Spalten existieren schon):
1. **Primär** `av_prioritize()` = multikriterielle, sortierbare Tabelle aus
   `max_abs_score` (Stärke), `n_sig_tracks` (Breite), `tau` (Spezifität),
   `direction_consistency`, `target_gene`. Der "Index" wird eine Ansicht, kein Skalar.
2. **Optional** `priority_rank` = mittlerer Perzentil-Rang über gewählte Kriterien
   (Rang-Aggregation: einheitenfrei, beschränkt, transparent; keine Hart-Null). Plus
   Pareto-Front markieren (non-dominated, ganz ohne Gewichtswahl).

Skalar-Frage (Formel vs. ML): Es gibt KEINEN wertfreien Total-Order über einen Mehrziel-
Raum (Scalarization/Arrow). ML entkommt dem nicht, es verschiebt die Wertung in die
Trainingslabels (was man "kausal" nennt, definiert das Objektiv). Sauberste Optionen:
einzelnes Objektiv committen → roher Skalar (z.B. Effekt aufs Zielgen, keine Aggregation
nötig); ODER Pareto-Ranking (gewichtsfrei); ODER Perzentil-Rang-Aggregation (transparente
Gewichte). ML nur sinnvoll mit vertrauenswürdigem, unverzerrtem Label-Satz = eigenes
Benchmark-Paper, Scope-Explosion für die Tool-Publikation.
