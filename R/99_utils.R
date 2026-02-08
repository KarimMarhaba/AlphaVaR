#' AlphaVariantR Utilities
#' 
#' Common utility functions and imports.
#'
#' @name imports
#' @keywords internal
#' @importFrom dplyr %>%
#' @importFrom utils head modifyList
NULL

#' Get Active Score Column Name
#'
#' Internal helper that returns the active score column from meta.
#' Falls back to "score" for legacy objects or when not set.
#'
#' @param obj An AlphaVarSet object.
#' @return Character: the column name to use for score calculations.
#' @keywords internal
get_sc <- function(obj) {
  active <- obj$meta$active_score
  if (is.null(active) || !nzchar(active)) {
    return("score")
  }
  return(active)
}