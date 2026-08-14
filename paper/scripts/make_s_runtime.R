# Time and memory of the analysis pipeline, on the full rs1427407 score table and
# on synthetic cohorts built from it. Writes the two tables printed in
# Supplementary Section S3.
#
#   Rscript paper/scripts/make_s_runtime.R
#
# Wall-clock is the median of three runs; a warm-up run precedes them, because the
# first call of a step pays for lazy loading of the packages it touches. Memory is
# reported as the increase over the allocation the session already holds, read from
# gc(): the absolute peak is dominated by the loaded packages and the imported
# object and says nothing about the step. Both are machine-dependent; the
# environment they were measured on is written alongside the table.

suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages(library(dplyr))
source("paper/scripts/_data.R")

REPS <- 3L
# Cohort sizes the scaling test walks, as multiples of the one-variant table. 50x
# is 3.6 M scored tracks, the order of magnitude of a GWAS locus scored in bulk.
COHORTS <- c(1L, 5L, 20L, 50L)

csv <- bcl11a_scores()

used_mb <- function() sum(gc(full = TRUE)[, 2])

# Median wall-clock over REPS runs, and the peak allocation the run adds to what
# the session already holds.
timed <- function(expr) {
  run <- function() NULL
  body(run) <- substitute(expr)
  environment(run) <- parent.frame()
  run()
  secs <- vapply(seq_len(REPS), function(i) {
    gc(reset = TRUE, full = TRUE)
    unname(system.time(run())["elapsed"])
  }, numeric(1))
  base <- used_mb()
  gc(reset = TRUE, full = TRUE)
  run()
  list(secs = stats::median(secs), extra_mb = max(0, sum(gc(full = TRUE)[, 6]) - base))
}

row <- function(step, detail, m) {
  data.frame(step = step, detail = detail, seconds = round(m$secs, 2),
             extra_mb = round(m$extra_mb), stringsAsFactors = FALSE)
}

obj <- av_import_csv(csv, verbose = FALSE)
n_tracks <- nrow(obj$data)

steps <- rbind(
  row("av_import_csv", sprintf("%s rows x %d columns from CSV",
                               format(n_tracks, big.mark = ","), ncol(obj$data)),
      timed(av_import_csv(csv, verbose = FALSE))),
  row("av_calc_enrichment", "Fisher one-vs-rest over 11 modalities",
      timed(av_calc_enrichment(obj, group_by = "output_type"))),
  row("av_calc_specificity", "Tau per modality across biosamples",
      timed(av_calc_specificity(obj, per = "output_type", across = "biosample_name",
                                metric = "both"))),
  row("av_summarize", "variant-level recipe, balanced by modality",
      timed(av_summarize(obj, group_by = "variant_id", balance_by = "output_type",
                         lead_by = "output_type"))),
  row("av_calc_shift", "one-vs-rest sweep over 11 modalities",
      timed(av_calc_shift(obj, group_by = "output_type")))
)

# A cohort of k variants is the real table stacked k times under distinct variant
# identifiers. It keeps the modality and biosample composition of a genuine
# AlphaGenome export, which a random draw over the rows would not, and it is the
# composition that decides the cost of the grouped steps.
cohort <- function(k) {
  out <- obj
  out$data <- dplyr::bind_rows(lapply(seq_len(k), function(i) {
    d <- obj$data
    d$variant_id <- paste0(as.character(d$variant_id), "_c", i)
    d
  }))
  out$data$variant_id <- factor(out$data$variant_id)
  out
}

scaling <- do.call(rbind, lapply(COHORTS, function(k) {
  co <- cohort(k)
  m <- timed({
    o <- av_calc_enrichment(co, group_by = "output_type")
    o <- av_calc_specificity(o, per = "variant_id", across = "biosample_name")
    av_summarize(o, group_by = "variant_id", balance_by = "output_type")
  })
  r <- row("pipeline", sprintf("%d variant%s, %s tracks", k, if (k > 1) "s" else "",
                               format(nrow(co$data), big.mark = ",")), m)
  rm(co); gc(full = TRUE)
  r
}))

dir.create("paper/supplementary", showWarnings = FALSE)
write.csv(steps,   "paper/supplementary/runtime_steps.csv",   row.names = FALSE)
write.csv(scaling, "paper/supplementary/runtime_scaling.csv", row.names = FALSE)

meminfo <- grep("^MemTotal", readLines("/proc/meminfo"), value = TRUE)
env <- data.frame(
  key = c("cpu", "cores", "ram_gb", "os", "r_version", "alphavar_version", "reps"),
  value = c(
    gsub("\\((R|TM)\\)", "", sub("^Model name:\\s*", "",
                                 grep("Model name", system("lscpu", intern = TRUE),
                                      value = TRUE)[1])),
    as.character(parallel::detectCores()),
    as.character(round(as.numeric(gsub("\\D", "", meminfo)) / 1024^2)),
    sessionInfo()$running,
    paste(R.version$major, R.version$minor, sep = "."),
    as.character(utils::packageVersion("AlphaVaR")),
    as.character(REPS)),
  stringsAsFactors = FALSE)
write.csv(env, "paper/supplementary/runtime_environment.csv", row.names = FALSE)

print(steps)
print(scaling)
cat("\nWrote paper/supplementary/runtime_{steps,scaling,environment}.csv\n")
