# Reproducible example dataset for AlphaVaR.
#
# Writes inst/extdata/bcl11a_rs1427407_example.csv: a seeded, stratified subset
# of the full AlphaGenome run inst/extdata/bcl11a_rs1427407_scores.csv. The full
# run (~20 MB, 71420 rows) exceeds the 10 MB Bioconductor limit, so it stays
# local only (git-ignored, build-ignored) and the subset ships with the package.
#
# The subset preserves the full 25-column schema, both variant_ids, all 11
# output_type modalities, and all 6 biosample_type levels, so the @examples and
# the vignette exercise real data without shipping the full file. It is a
# representative downsample, not synthetic data: every row is a real
# AlphaGenome track score.
#
# Strategy: cap each (variant_id, output_type) stratum at `cap` rows. Strata
# smaller than the cap are kept whole (so rare modalities such as SPLICE_SITES
# survive intact); larger strata are sampled without replacement. Rare
# biosample_type levels (organoid has only 8 rows in the full run) are unlikely
# to be hit by modality-stratified sampling, so they are added whole afterwards
# to keep every biosample_type level present. Run from the package root with:
# Rscript data-raw/make_example.R

set.seed(20260605)  # commit date; any fixed seed gives a reproducible subset

full_path <- "inst/extdata/bcl11a_rs1427407_scores.csv"
out_path  <- "inst/extdata/bcl11a_rs1427407_example.csv"

cap        <- 160L  # per (variant_id, output_type); tuned so output stays near 1 MB
rare_floor <- 50L   # biosample_type levels with <= this many rows are kept whole

full <- readr::read_csv(full_path, show_col_types = FALSE, progress = FALSE)

main <- full |>
  dplyr::group_by(variant_id, output_type) |>
  dplyr::slice_sample(n = cap) |>  # returns min(cap, group size) rows
  dplyr::ungroup()

rare_types <- full |>
  dplyr::count(biosample_type) |>
  dplyr::filter(n <= rare_floor) |>
  dplyr::pull(biosample_type)

subset <- dplyr::bind_rows(main, dplyr::filter(full, biosample_type %in% rare_types)) |>
  dplyr::distinct()

readr::write_csv(subset, out_path)

message(sprintf(
  "Wrote %d rows, %.2f MB. output_type levels: %d, biosample_type levels: %d.",
  nrow(subset),
  file.size(out_path) / 1024^2,
  dplyr::n_distinct(subset$output_type),
  dplyr::n_distinct(subset$biosample_type)
))
