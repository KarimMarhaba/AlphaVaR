#' Session cache for annotation lookups that do not depend on the data
#'
#' Whole-genome TxDb extractions (gene models, CDS/UTR feature sets, transcript
#' windows) are a function of the annotation database alone, never of the
#' AlphaVarSet, so they survive every filter, subset and active-score switch.
#' Recomputing them per call dominates the runtime of the Shiny app, hence they
#' are held in this namespace-local environment for the session.
#'
#' A plain environment is used instead of memoise/cachem: the keys are derived
#' by hand from TxDb metadata, whereas memoise would hash the TxDb object with
#' its live SQLite connection, and neither package is currently a dependency.
#' @noRd
.av_cache <- new.env(parent = emptyenv())

#' Return a cached value, or compute, store and return it
#'
#' @param key Character scalar. Cache key.
#' @param compute Zero-argument function evaluated on a cache miss.
#' @return The cached or freshly computed value. NULL is a cacheable result, so
#'   a lookup that legitimately fails is not retried for the rest of the session.
#' @noRd
.av_cache_fetch <- function(key, compute) {
  if (exists(key, envir = .av_cache, inherits = FALSE)) {
    return(get(key, envir = .av_cache, inherits = FALSE))
  }
  value <- compute()
  assign(key, value, envir = .av_cache)
  value
}

#' Drop all cached annotation lookups
#'
#' @return Invisibly, the number of entries removed.
#' @noRd
.av_cache_clear <- function() {
  keys <- ls(.av_cache, all.names = TRUE)
  rm(list = keys, envir = .av_cache)
  invisible(length(keys))
}

#' Identity string for a TxDb object
#'
#' Keys derived from the TxDb metadata table (organism, genome build, source
#' table, transcript count, creation time) rather than from the package name:
#' callers may pass a TxDb object built from a GFF, and two builds of the same
#' package version must not collide.
#'
#' The active seqlevels are hashed into the key as well. `seqlevels(txdb) <- `
#' and `seqlevelsStyle(txdb) <- ` change what every extractor returns while
#' leaving the metadata table untouched, so a metadata-only key would serve a
#' genome-wide result to a chromosome-restricted object.
#'
#' @param txdb A TxDb object.
#' @return Character scalar.
#' @noRd
.av_txdb_key <- function(txdb) {
  md <- S4Vectors::metadata(txdb)
  paste0(
    paste(md$name, md$value, sep = "=", collapse = ";"),
    ";seqlevels=", rlang::hash(GenomeInfoDb::seqlevels(txdb))
  )
}
