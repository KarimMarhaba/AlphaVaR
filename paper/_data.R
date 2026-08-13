# Resolve the BCL11A score table that the manuscript figures are built from.
#
# The 20 MB table is deliberately not in the git repository or the package
# tarball, so a reader who clones the repo has no local copy. Every paper script
# sources this file and calls bcl11a_scores() instead of hardcoding a path, so
# the figures reproduce from the archived Zenodo deposit alone.
#
# Resolution order: local working copy, then user cache, then download.

# FILL AFTER THE DATASET DEPOSIT: the version-specific Zenodo record. The concept
# DOI is deliberately not used here, because a figure must reproduce from the
# exact file version it was built on, not from whatever is newest.
BCL11A_ZENODO_URL <- "https://zenodo.org/records/XXXXXXX/files/bcl11a_rs1427407_scores.csv"

# Guards against a truncated download or a silently re-uploaded record.
BCL11A_SHA256 <- "c519fdff573575f3d931547b417d4c9ab7450837e3499ca709aec32fe2aeab30"

bcl11a_scores <- function(verbose = TRUE) {
  # Callers run from the repository root (paper scripts) or from a subdirectory
  # (notebooks), so locate the root by its DESCRIPTION rather than assuming ".".
  root <- getwd()
  while (!file.exists(file.path(root, "DESCRIPTION")) && dirname(root) != root) {
    root <- dirname(root)
  }

  local <- file.path(root, "inst", "extdata", "bcl11a_rs1427407_scores.csv")
  if (file.exists(local)) {
    if (verbose) message("Using local score table: ", local)
    return(local)
  }

  cache_dir <- tools::R_user_dir("AlphaVaR", which = "cache")
  cached <- file.path(cache_dir, "bcl11a_rs1427407_scores.csv")
  if (file.exists(cached)) {
    .verify_bcl11a(cached)
    if (verbose) message("Using cached score table: ", cached)
    return(cached)
  }

  if (grepl("XXXXXXX", BCL11A_ZENODO_URL, fixed = TRUE)) {
    stop("The Zenodo record for the BCL11A score table is not minted yet. ",
         "Deposit the dataset, then replace XXXXXXX in paper/_data.R.",
         call. = FALSE)
  }

  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  if (verbose) message("Downloading score table (20 MB) from Zenodo to ", cached)
  utils::download.file(BCL11A_ZENODO_URL, cached, mode = "wb", quiet = !verbose)
  .verify_bcl11a(cached)
  cached
}

.verify_bcl11a <- function(path) {
  # digest is not a package dependency, so fall back to leaving the file
  # unverified rather than making every paper script require it.
  if (!requireNamespace("digest", quietly = TRUE)) {
    warning("Package 'digest' not installed; skipping checksum verification of ",
            path, call. = FALSE)
    return(invisible(NULL))
  }
  got <- digest::digest(path, algo = "sha256", file = TRUE)
  if (!identical(got, BCL11A_SHA256)) {
    stop("Checksum mismatch for ", path, "\n  expected: ", BCL11A_SHA256,
         "\n  got:      ", got,
         "\nDelete the file and retry, or check that the Zenodo record is the ",
         "version the figures were built on.", call. = FALSE)
  }
  invisible(NULL)
}
