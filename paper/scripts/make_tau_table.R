# Per-modality tissue specificity (tau) for rs1427407, on both score domains,
# printed in Supplementary Section S4. per = output_type, across = biosample_name
# (the panel-D scan).
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages(library(dplyr))
source("paper/scripts/_data.R")
csv <- bcl11a_scores()

tau_table <- function(domain) {
  o <- av_import_csv(csv, verbose = FALSE)
  if (domain == "raw_score") o <- av_set_active_score(o, "raw")
  o <- av_calc_specificity(o, per = "output_type", across = "biosample_name", metric = "both")
  t <- o$stats$specificity[["biosample_name"]]
  data.frame(
    output_type  = as.character(t$output_type),
    score_domain = domain,
    tau          = round(t$specificity, 4),
    top_element  = as.character(t$top_element),
    n_active     = t$n_active,
    n_elements   = t$n_elements,
    stringsAsFactors = FALSE
  )
}

s2 <- rbind(tau_table("quantile_score"), tau_table("raw_score"))
s2 <- s2[order(s2$output_type, s2$score_domain), ]
write.csv(s2, "paper/supplementary/per_modality_tau.csv", row.names = FALSE)
cat("Wrote per_modality_tau.csv with", nrow(s2), "rows.\n")
cat("DNASE rows (sanity vs manuscript 0.30 quantile / 0.84 raw):\n")
print(s2[s2$output_type == "DNASE", ])
