# The analysis behind panels B to G of Figure 1, held apart from the drawing
# of the panels. make_figure2.R sources this file and builds the plots from
# the objects it leaves behind, and Supplementary Section S5 prints it, so
# the calls the supplement shows are the calls that produced the figure.
#
# The caller has loaded AlphaVaR and set `csv` to the score table.

obj <- av_import_csv(csv, verbose = FALSE)

## B: are extreme scores over-represented in one modality?
obj <- av_calc_enrichment(obj, group_by = "output_type")

## C: the magnitude per modality is drawn from `obj` itself, so no call of
## its own appears here.

## D: tissue specificity, read only in the modalities the Fisher test marks
## as enriched. CHIP_TF is excluded although it is a chromatin channel,
## because its enrichment is negative and significant (log2OR -0.62,
## p_adj 0.0019); SPLICE_SITES because its positive log2OR rests on four
## tracks.
SIG <- c("ATAC", "CAGE", "CHIP_HISTONE", "DNASE")
sig <- av_calc_specificity(av_subset(obj, output_type %in% SIG),
                           per = "output_type",
                           across = "biosample_name", metric = "both")

## E: which biosamples carry the DNase signal, and the ten leading ones
dnq <- av_calc_specificity(av_subset(obj, output_type == "DNASE"),
                           per = "variant_id",
                           across = "biosample_name", metric = "both")
dnq <- av_summarize(dnq, group_by = "biosample_name")
dq  <- dnq$stats$summary[["biosample_name"]]
dq  <- dq[order(-dq$median_score), ]

## F: which transcription factors, and the ten leading ones
tf  <- av_summarize(av_subset(obj, output_type == "CHIP_TF"),
                    group_by = "transcription_factor")
tfb <- tf$stats$summary[["transcription_factor"]]
tfb <- tfb[order(-tfb$median_score), ]

## G: the target gene, read across the hematopoietic biosamples only
hema_rx <- paste0(
  "blood|lymph|B cell|T cell|monocyt|macrophag|erythro|myelo|leukem|",
  "lymphoblast|dendritic|mast|eosinophil|basophil|neutrophil|megakaryo|",
  "hematopoiet|mononuclear|reticulocyte|GM1|HG0|K562|Karpas|THP|marrow|",
  "killer|thymocyte|HL-60|OCI|Jurkat|Langerhans|progenitor")
HEMA <- unique(obj$data$biosample_name[
  grepl(hema_rx, obj$data$biosample_name, ignore.case = TRUE)])
gen <- av_subset(obj, output_type == "RNA_SEQ" & biosample_name %in% HEMA)
gen <- av_calc_specificity(gen, per = "biosample_name",
                           across = "gene_name", metric = "both")
