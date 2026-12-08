################################################################################
#  utils_theme.R  --  File names for exports, and loading the analytics helpers
################################################################################

# Null-default operator; global.R defines it too (base R has it only from 4.4.0).
`%||%` <- function(a, b) if (is.null(a)) b else a

ts_filename <- function(prefix, ext) {
  paste0(prefix, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".", ext)
}

# ---- Helper-load diagnostics ------------------------------------------------
#
# Every analytic helper file (softmax_bca_improved.R, tm_analysis_functions.R,
# plot_akta_improved.R) defines functions that the corresponding module needs.
# ensure_helper_loaded() makes a helper's functions available when they are
# needed, so it doesn't depend on whether global.R sourced them earlier.

# Candidate locations to look for an analytic helper file
.helper_candidate_paths <- function(filename) {
  app_dir_guess <- if (exists("app_dir", envir = globalenv())) {
    get("app_dir", envir = globalenv())
  } else getwd()

  unique(c(
    file.path(app_dir_guess, "inst", "analytics", filename),
    file.path(getwd(),       "inst", "analytics", filename),
    file.path("inst", "analytics", filename)
  ))
}

#' Try to make sure the analytic helper is loaded.
#'
#' Idempotent: if the functions are already in globalenv() it does nothing.
#' Otherwise it walks the candidate paths and attempts to source the first
#' one it finds.
#'
#' @return TRUE if every expected function is defined afterwards.
ensure_helper_loaded <- function(filename, expected_fns) {
  all_loaded <- function() {
    all(vapply(expected_fns, exists, logical(1),
               envir = globalenv(), mode = "function", inherits = TRUE))
  }
  if (all_loaded()) return(TRUE)

  for (p in .helper_candidate_paths(filename)) {
    if (file.exists(p)) {
      tryCatch(source(p, local = FALSE), error = function(e) NULL)
      if (all_loaded()) return(TRUE)
    }
  }
  FALSE
}
