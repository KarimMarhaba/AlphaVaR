#' Constructor for AlphaVarSet objects
#'
#' Internal function to create the object. Use av_import_csv() instead.
#'
#' @param data A tibble containing the variant data.
#' @param meta A list containing metadata (filename, date).
#'
#' @return An object of class AlphaVarSet.
#' @keywords internal
new_AlphaVarSet <- function(data, meta = list()) {
  structure(
    list(
      data = data,
      meta = meta,
      stats = list() # Placeholder for future results
    ),
    class = "AlphaVarSet"
  )
}

#' Validator for AlphaVarSet objects
#'
#' Checks if the object is structurally sound.
#' Only `variant_id` and `score` are strictly required. All other columns
#' (including `modality`, `gene`, `coords`, etc.) are optional and will be
#' preserved if present.
#'
#' @param x An AlphaVarSet object.
#' @return The object if valid, error otherwise.
#' @keywords internal
validate_AlphaVarSet <- function(x) {
  # 1. Check class
  if (!inherits(x, "AlphaVarSet")) {
    stop("Object is not of class 'AlphaVarSet'", call. = FALSE)
  }
  
  # 2. Check essential internal columns (FLEXIBLE ARCHITECTURE)
  # Only variant_id and score are REQUIRED - all other columns are optional
  required_cols <- c("variant_id", "score")
  missing_cols <- setdiff(required_cols, names(x$data))
  
  if (length(missing_cols) > 0) {
    stop(
      "Invalid AlphaVarSet: Missing required columns: ", 
      paste(missing_cols, collapse = ", "),
      ". At minimum, 'variant_id' and 'score' must be present.",
      call. = FALSE
    )
  }
  
  # 3. Check data types
  if (!is.numeric(x$data$score)) {
    stop("Invalid AlphaVarSet: 'score' column must be numeric.", call. = FALSE)
  }
  
  return(x)
}

#' Helper to create the object safely
#' @keywords internal
AlphaVarSet <- function(data, meta = list()) {
  validate_AlphaVarSet(new_AlphaVarSet(data, meta))
}

#' Print method for AlphaVarSet
#' 
#' Gives a nice summary in the console when typing the object name.
#' @param x An AlphaVarSet object.
#' @param ... Additional arguments.
#' @export
print.AlphaVarSet <- function(x, ...) {
  n_vars <- nrow(x$data)
  cat("=== AlphaVarSet Object ===\n")
  cat("Variants:  ", format(n_vars, big.mark = ","), "\n")
  
  # Modality is optional - only show if present
  if ("modality" %in% names(x$data)) {
    n_mods <- length(unique(x$data$modality))
    cat("Modalities:", n_mods, "\n")
  }
  
  # Show additional columns count
  extra_cols <- setdiff(names(x$data), c("variant_id", "score", "modality", "gene", "coords"))
  if (length(extra_cols) > 0) {
    cat("Columns:   ", ncol(x$data), "(incl.", length(extra_cols), "custom)\n")
  }
  
  cat("Source:    ", x$meta$filename %||% "Unknown", "\n")
  if (length(x$stats) > 0) {
    cat("Computed:  ", paste(names(x$stats), collapse = ", "), "\n")
  }
  invisible(x)
}