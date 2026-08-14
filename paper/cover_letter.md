---
title: ""
output:
  pdf_document:
    latex_engine: pdflatex
geometry: "top=0.8in, bottom=0.6in, left=0.9in, right=0.9in"
fontsize: 11pt
header-includes:
  - \usepackage{microtype}
  - \pagestyle{empty}
  - \setlength{\parskip}{0.3em}
  - \setlength{\parindent}{0pt}
---

\raggedright

Karim Marhaba \
Center for Human Genetics, Philipps University of Marburg \
35037 Marburg, Germany · Marhaba@students.uni-marburg.de

\vspace{0.3em}

To the Editors of *Bioinformatics*

\vspace{0.3em}

**Submission of an Application Note: "AlphaVaR: an R framework for the
statistical interpretation of AlphaGenome variant-effect predictions"**

\vspace{0.3em}

Dear Editors,

We submit the enclosed manuscript for consideration as an **Application Note**.

AlphaGenome (Avsec *et al.*, *Nature* 2026) predicts the regulatory consequences of a
DNA variant across eleven modalities at single-base resolution, scoring one variant on
thousands of functional tracks. The obstacle to using it biologically is not the
prediction but its volume: deciding which tracks carry signal above the background is a
statistical question the model does not answer, and no interpretation layer of this
kind currently exists.

AlphaVaR is an R package that supplies it. It gives the output a typed structure and
adds localization tests with Benjamini–Hochberg correction and effect sizes, a
specificity index quantifying how far an effect concentrates on a few elements of a
chosen variable, and a transparent prioritization that maps candidates to target genes
without collapsing the criteria into one opaque score. Since the output schema is the
same for every variant, these tests apply throughout it. Results feed a plot library,
reproducible reports and a code-free Shiny application. Applied to rs1427407, AlphaVaR
recovers the established biology of the *BCL11A* erythroid enhancer from AlphaGenome's
scores alone. This is a positive control, not a new biological claim.

**Comparison with existing methods.** The guidelines ask that a new method be compared
against the state of the art on real data. We report no such benchmark, and the
manuscript states this twice, because no comparable method exists: the tools that read
AlphaGenome's per-track output visualize tracks rather than test them, and the
single-score predictors that would otherwise serve, CADD, REVEL, etc.,
reduce a variant to one scalar, leaving unresolved the modality-by-tissue-by-track
structure AlphaVaR ranks on. We validate against known biology instead, on a positive
control whose mechanism is experimentally established.

**Availability.** AlphaVaR is free and open source under the MIT licence, publicly
available without request at `https://github.com/KarimMarhaba/AlphaVaR`, documented at
`https://karimmarhaba.github.io/AlphaVaR/`, and archived at Zenodo together with the
score table analysed here. We undertake to keep it available for at least two years
following publication, and Supplementary Section S5 documents how every figure and
reported number is reproduced.

**Prior and related work.** The manuscript is not published, is not under consideration
elsewhere, and has not been posted as a preprint. An earlier state of the software was
presented as e-poster EP22.009 at the 59th European Human Genetics Conference
(Gothenburg, 13–16 June 2026); that abstract covers a different application and is due
for publication in the conference supplement of the *European Journal of Human
Genetics*. The work forms part of the first author's Dr. med. thesis at Philipps
University of Marburg.

**Funding and competing interests.** No specific funding was received; the authors
declare no competing interests. All authors have approved the submitted version.
Correspondence may be addressed to me or to Pouria Dasmeh
(pouria.dasmeh@uni-marburg.de).

\vspace{0.4em}

Yours sincerely,

\vspace{0.2em}

Karim Marhaba, on behalf of all authors \
Carlo Maj, Johannes Schumacher, Pouria Dasmeh
