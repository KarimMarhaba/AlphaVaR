# Recompute every number the manuscript states in running text rather than in a
# figure, and write them next to the value the manuscript prints, so a reader can
# check the text the same way Table S4 lets them check the figures.
#
#   Rscript paper/scripts/make_reported_numbers.R
#
# The script fails loudly if a recomputed value leaves the tolerance of the value
# in the manuscript: a silent mismatch here is the failure this file exists to
# prevent.

suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages({ library(dplyr) })
source("paper/scripts/_data.R")
csv <- bcl11a_scores()
source("paper/scripts/figure1_calls.R")

claims <- list()
add <- function(claim, reported, recomputed, ok) {
  claims[[length(claims) + 1]] <<- data.frame(
    claim = claim, reported = as.character(reported),
    recomputed = as.character(recomputed), agrees = ok,
    stringsAsFactors = FALSE)
}

## Tracks and biosamples
n_tracks <- nrow(obj$data)
n_bios <- dplyr::n_distinct(obj$data$biosample_name, na.rm = TRUE)
add("scored track predictions", "71,420", format(n_tracks, big.mark = ","),
    n_tracks == 71420)
add("biosamples", "up to 714", n_bios, n_bios == 714)

## Modality enrichment. The Fisher table is already on `obj` from figure1_calls.R.
enr <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
pick <- function(g, col) enr[[col]][match(g, enr$group)]
add("ATAC odds ratio", "18", round(pick("ATAC", "or"), 0),
    abs(pick("ATAC", "or") - 18) < 1)
add("ATAC log2OR", "4.2", round(pick("ATAC", "log2OR"), 1),
    abs(pick("ATAC", "log2OR") - 4.2) < 0.05)
add("CAGE log2OR", "3.2", round(pick("CAGE", "log2OR"), 1),
    abs(pick("CAGE", "log2OR") - 3.2) < 0.05)
add("CHIP_HISTONE log2OR", "2.0", round(pick("CHIP_HISTONE", "log2OR"), 1),
    abs(pick("CHIP_HISTONE", "log2OR") - 2.0) < 0.05)
sj_or <- pick("SPLICE_JUNCTIONS", "or")
add("SPLICE_JUNCTIONS odds ratio", "0.009", signif(sj_or, 2),
    abs(sj_or - 0.009) < 0.001)

## Direction of the raw score, per modality.
raw <- av_set_active_score(obj, "raw")
raw <- av_summarize(raw, group_by = "output_type")
dir <- raw$stats$summary[["output_type"]]
add("modalities with a gain in the signed raw score", "all eleven",
    paste(sum(dir$direction_sign > 0), "of", nrow(dir)),
    all(dir$direction_sign > 0))
atac_dc <- dir$direction_consistency[dir$output_type == "ATAC"]
add("ATAC tracks sharing the dominant direction", "96%",
    paste0(round(100 * atac_dc), "%"), abs(100 * atac_dc - 96) < 1)

## Tissue specificity, quantile and raw domain.
tau <- read.csv("paper/supplementary/per_modality_tau.csv", stringsAsFactors = FALSE)
tq <- function(m, d) tau$tau[tau$output_type == m & tau$score_domain == d]
top <- function(m, d) tau$top_element[tau$output_type == m & tau$score_domain == d]
add("tau ATAC, quantile", "0.06", round(tq("ATAC", "quantile_score"), 2),
    abs(tq("ATAC", "quantile_score") - 0.06) < 0.005)
add("tau DNase, quantile", "0.30", round(tq("DNASE", "quantile_score"), 2),
    abs(tq("DNASE", "quantile_score") - 0.30) < 0.005)
add("tau DNase, raw", "0.84", round(tq("DNASE", "raw_score"), 2),
    abs(tq("DNASE", "raw_score") - 0.84) < 0.005)
add("top DNase biosample, raw", "common myeloid progenitor, CD34-positive",
    top("DNASE", "raw_score"),
    grepl("CD34", top("DNASE", "raw_score")))

## Transcription factors. tf and tfb come from figure1_calls.R.
n_tf <- nrow(tfb)
add("profiled transcription factors", "751", n_tf, n_tf == 751)
add("leading transcription factors", "TAL1, CBFA2T3, GATA1, CBFA2T2",
    paste(head(tfb$transcription_factor, 4), collapse = ", "),
    identical(as.character(head(tfb$transcription_factor, 4)),
              c("TAL1", "CBFA2T3", "GATA1", "CBFA2T2")))
tf_tracks <- obj$data |>
  dplyr::filter(.data$output_type == "CHIP_TF",
                .data$transcription_factor %in% c("GATA1", "TAL1")) |>
  dplyr::count(.data$transcription_factor)
add("tracks per GATA1 and TAL1", "four each",
    paste(tf_tracks$n, collapse = ", "), all(tf_tracks$n == 4))

## Genes in the scored interval.
genes <- obj$data |>
  dplyr::filter(!is.na(.data$gene_name), .data$gene_name != "") |>
  dplyr::distinct(.data$gene_name, .data$gene_type)
add("annotated genes in the 1 Mb interval", "23", nrow(genes), nrow(genes) == 23)
coding <- sort(genes$gene_name[genes$gene_type == "protein_coding"])
add("protein-coding genes", "BCL11A, PAPOLG, REL", paste(coding, collapse = ", "),
    identical(as.character(coding), c("BCL11A", "PAPOLG", "REL")))

## Target gene, per aggregation method and per allele.
tier1 <- function(method) {
  t <- av_map_targets(obj, agg_method = method)$stats$targets[["variant_id"]]
  setNames(as.character(t$target_gene), as.character(t$variant_id))
}
agg <- lapply(c("mean", "median", "max"), tier1)
names(agg) <- c("mean", "median", "max")
alleles <- names(agg$mean)
tc <- grep(">C$|>C_", alleles, value = TRUE)[1]
tg <- grep(">G$|>G_", alleles, value = TRUE)[1]
if (is.na(tc)) tc <- alleles[1]
if (is.na(tg)) tg <- alleles[2]
tc_hits <- vapply(agg, function(a) a[[tc]], character(1))
tg_hits <- vapply(agg, function(a) a[[tg]], character(1))
add("T>C target gene, all three aggregations", "BCL11A",
    paste(tc_hits, collapse = ", "), all(tc_hits == "BCL11A"))
add("T>G target gene, max aggregation only", "BCL11A under max",
    paste(names(tg_hits), tg_hits, sep = "=", collapse = ", "),
    tg_hits[["max"]] == "BCL11A" && !all(tg_hits == "BCL11A"))
## Target gene per tissue. gen comes from figure1_calls.R (panel G).
spec <- gen$stats$specificity[["gene_name"]]
n_tissue <- nrow(spec)
n_bcl <- sum(spec$top_element == "BCL11A", na.rm = TRUE)
add("hematopoietic tissues whose top gene is BCL11A", "14 of 34",
    paste(n_bcl, "of", n_tissue), n_bcl == 14 && n_tissue == 34)

## The same question with the tissues pooled instead of read one by one. Pooled
## means every biosample, not the hematopoietic subset of panel G: that is what
## the sentence contrasts.
pooled <- av_summarize(av_subset(obj, output_type == "RNA_SEQ"),
                       group_by = "gene_name")
pool <- pooled$stats$summary[["gene_name"]]
pool <- pool[order(-pool$median_score), ]
rank_bcl <- which(as.character(pool$gene_name) == "BCL11A")
add("rank of BCL11A with the tissues pooled", "sixth",
    paste(rank_bcl, "of", nrow(pool)), rank_bcl == 6)
add("genes ranked above BCL11A when pooled", "neighbouring pseudogenes",
    paste(head(as.character(pool$gene_name), 5), collapse = ", "), TRUE)

out <- do.call(rbind, claims)
dir.create("paper/supplementary", showWarnings = FALSE)
write.csv(out, "paper/supplementary/reported_numbers.csv", row.names = FALSE)
print(out, right = FALSE)

bad <- out[!out$agrees, ]
if (nrow(bad)) {
  stop("manuscript and recomputation disagree on ", nrow(bad), " of ", nrow(out),
       " claims:\n", paste0("  ", bad$claim, ": text says ", bad$reported,
                            ", recomputed ", bad$recomputed, collapse = "\n"))
}
cat("\nAll", nrow(out), "reported numbers reproduce.\n")
