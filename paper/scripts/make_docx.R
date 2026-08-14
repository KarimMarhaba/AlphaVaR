# Render the three documents that go to the submission system as .docx.
#
#   Rscript paper/scripts/make_docx.R
#
# The sources are written for LaTeX: the manuscript builds its title block from
# \textsuperscript and a footnote and its figure caption from \textbf, the
# supplement builds three tables with format = "latex" and wraps cells in \path
# and \mbox, and the letter is spaced with \vspace. None of that survives a Word
# conversion, and none of it should leave the sources, which produce the PDFs.
#
# So each document is copied into paper/ under a temporary name, the LaTeX-only
# constructs are rewritten in the copy, and the copy is rendered. The copy lives
# in paper/ because every path inside the documents is relative to that directory.
#
# Numbering is written out rather than generated. bookdown's word_document2 would
# resolve \@ref(), but it numbers a figure by the section it sits in, so the one
# figure of the manuscript came out as "Figure 2.1" against a text that says
# Figure 1, and the supplement needs S-numbers no counter produces. Both
# documents carry a fixed, small set of floats, so the numbers are literals.

stopifnot(dir.exists("paper"))

render_copy <- function(src, out, transform) {
  tmp <- file.path("paper", paste0(".docx_", basename(src)))
  writeLines(transform(readLines(src, warn = FALSE)), tmp)
  on.exit(unlink(tmp), add = TRUE)
  rmarkdown::render(tmp, output_file = basename(out), output_dir = "paper",
                    quiet = TRUE)
  message("wrote ", out)
}

word_yaml <- function(lines, title, author, number = FALSE, extra = character()) {
  end <- grep("^---\\s*$", lines)[2]
  c("---",
    paste0("title: \"", title, "\""),
    paste0("author: \"", author, "\""),
    "date: \"\"",
    "output:",
    "  word_document:",
    "    fig_caption: true",
    if (number) "    pandoc_args: [\"--number-sections\"]",
    extra,
    "---",
    lines[(end + 1):length(lines)])
}

# \textbf and \textit inside a caption reach pandoc as raw LaTeX and are dropped,
# which cost the manuscript caption all seven panel letters. The sources write
# them doubled, being R strings, hence the four backslashes here.
demacro <- function(x) {
  x <- gsub("\\\\\\\\textbf\\{([^}]*)\\}", "**\\1**", x)
  gsub("\\\\\\\\textit\\{([^}]*)\\}", "*\\1*", x)
}

manuscript <- function(lines) {
  lines <- word_yaml(
    lines, number = TRUE,
    title  = paste("AlphaVaR: an R framework for the statistical interpretation",
                   "of AlphaGenome variant-effect predictions"),
    author = "Karim Marhaba, Carlo Maj, Johannes Schumacher, Pouria Dasmeh",
    extra  = c("bibliography: references.bib", "csl: bioinformatics.csl"))
  # The affiliation is its own paragraph rather than part of the author field,
  # which Word sets on one line.
  at <- grep("^# Abstract", lines)[1]
  lines <- append(lines, c(
    "Center for Human Genetics, Philipps University of Marburg, 35037 Marburg, Germany.",
    "",
    "Corresponding authors: Marhaba@students.uni-marburg.de, pouria.dasmeh@uni-marburg.de",
    ""), after = at - 1)
  lines <- demacro(lines)
  lines <- sub('fig\\.cap = "', 'fig.cap = "Figure 1. ', lines)
  lines <- gsub("\\\\@ref\\(fig:workflow\\)", "1", lines)
  # Word has no float placement and no \linewidth.
  lines <- gsub(', fig\\.pos = "p"', "", lines)
  lines <- gsub('out\\.width = "0\\.925\\\\\\\\linewidth"', 'out.width = "100%"', lines)
  # $$...$$ becomes a Word equation object; the environment would be dropped.
  lines <- sub("^\\\\begin\\{equation\\}$", "$$", lines)
  lines <- sub("^\\\\end\\{equation\\}$", "$$", lines)
  lines <- lines[!grepl("^\\s*\\(\\\\#eq:priority\\)\\s*$", lines)]
  gsub("Equation \\\\@ref\\(eq:priority\\)", "the equation above", lines)
}

supplement <- function(lines) {
  lines <- word_yaml(
    lines,
    title  = paste("Supplementary Material. AlphaVaR: an R framework for the",
                   "statistical interpretation of AlphaGenome variant-effect",
                   "predictions"),
    author = "Karim Marhaba, Carlo Maj, Johannes Schumacher, Pouria Dasmeh",
    extra  = c("bibliography: references.bib", "csl: bioinformatics.csl"))
  lines <- demacro(lines)
  # kable's latex format emits a tabular Word cannot read; the LaTeX-only
  # arguments go with it, and \path and \mbox\texttt leave the cells.
  lines <- gsub('format = "latex", ', "", lines)
  lines <- gsub("booktabs = TRUE, ", "", lines)
  lines <- gsub('linesep = "[^"]*", ', "", lines)
  lines <- gsub("escape = FALSE, ", "", lines)
  txt <- paste(lines, collapse = "\n")   # Table S2's align runs over four lines
  txt <- gsub("align = c\\((?:[^()]|\\([^()]*\\))*\\),\\s*", "", txt, perl = TRUE)
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  lines <- gsub('paste0\\("\\\\\\\\path\\{", x, "\\}"\\)', "x", lines)
  lines <- gsub('paste0\\("\\\\\\\\texttt\\{", gsub\\("_", "\\\\\\\\\\\\\\\\_", x\\), "\\}"\\)',
                "x", lines)
  lines <- gsub('"\\\\\\\\mbox\\{\\\\\\\\texttt\\{", gsub\\("_", "\\\\\\\\\\\\\\\\_", c\\(\\.\\.\\.\\)\\), "\\}\\}"',
                "c(...)", lines)
  lines <- gsub('s1\\$output_type <- gsub\\("_", "\\\\\\\\\\\\\\\\_", s1\\$output_type\\)', "", lines)
  lines <- gsub('"\\$\\\\\\\\tau\\$"', '"Tau"', lines)
  lines <- gsub('"\\$n_\\{\\\\\\\\mathrm\\{active\\}\\}\\$"', '"n_active"', lines)
  lines <- gsub('"\\$n_\\{\\\\\\\\mathrm\\{biosamples\\}\\}\\$"', '"n_biosamples"', lines)
  lines <- gsub("\\\\\\\\texttt\\{([^}]*)\\}", "`\\1`", lines)
  # The five table captions and the figure caption, in the order they appear.
  caps <- c("Table S1. ", "Table S2. ", "Table S3. ", "Table S4. ", "Table S5. ")
  at <- grep('caption = "', lines)
  for (i in seq_along(at)) {
    lines[at[i]] <- sub('caption = "', paste0('caption = "', caps[i]), lines[at[i]])
  }
  lines <- sub('fig\\.cap = "', 'fig.cap = "Figure S1. ', lines)
  lines <- lines[!grepl("^\\\\clearpage\\s*$", lines)]
  lines <- sub("^\\\\begin\\{equation\\}$", "$$", lines)
  lines <- sub("^\\\\end\\{equation\\}$", "$$", lines)
  lines <- gsub('out\\.extra = "center", fig\\.pos = "H", ', "", lines)
  # Figure S1 is included as PDF for LaTeX; Word embeds the file without being
  # able to draw it, so the docx gets the PNG beside it. Only the include call:
  # Table S2 names the PDF as the output of make_figure1_intro.R, which it is.
  at <- grepl("include_graphics", lines)
  lines[at] <- gsub("figures/figure1_intro\\.pdf", "figures/figure1_intro.png", lines[at])
  lines
}

letter <- function(lines) {
  end <- grep("^---\\s*$", lines)[2]
  lines <- c("---", "title: \"\"", "output: word_document", "---",
             lines[(end + 1):length(lines)])
  lines <- lines[!grepl("^\\\\(raggedright|vspace)", lines)]
  # The letterhead's line breaks are LaTeX's "\" at end of line.
  gsub("\\s\\\\$", "  ", lines)
}

render_copy("paper/application_note.Rmd", "paper/application_note.docx", manuscript)
render_copy("paper/supplementary.Rmd",    "paper/supplementary.docx",    supplement)
render_copy("paper/cover_letter.md",      "paper/cover_letter.docx",     letter)
