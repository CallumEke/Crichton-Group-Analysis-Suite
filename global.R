################################################################################
#  global.R  --  Package loading + module sourcing
################################################################################
#
#  Shiny sources this once at startup. Anything used by multiple modules
#  (packages, analytic helpers, theme utilities) loads here.
#
#  If the analytic helpers fail to load here, the per-tool UIs in R/mod_*.R
#  will try again at UI build time AND render a self-diagnosing card showing
#  exactly what went wrong (missing package, missing file, source error...).
#  See utils_theme.R: ensure_helper_loaded().
#
################################################################################

# -- Packages -----------------------------------------------------------------
# This list MUST be a superset of every library() call in any file we source,
# including the analytic helpers in inst/analytics/.
required <- c(
  # Shiny stack
  "shiny", "bslib", "shinyjs",
  # Plotting & I/O
  "ggplot2", "scales", "gridExtra", "patchwork",
  # Tidyverse pieces used by softmax_bca_improved.R + tm_analysis_functions.R
  "readr", "dplyr", "tidyr", "stringr", "purrr", "tibble",
  # Base utilities
  "tools",
  # Export bundle + Excel + image handling
  "zip", "openxlsx", "magick",
  # Interactive plots and tables, SVG export
  "plotly", "reactable", "svglite"
)

# Null-default operator. Defined FIRST: it is used immediately below, and base
# R only ships `%||%` from 4.4.0 - on R 4.3 and older, using it before this
# line stopped the app from starting. Same definition as in utils_theme.R.
`%||%` <- function(a, b) if (is.null(a)) b else a

# Set a CRAN mirror so install.packages() doesn't try to prompt interactively
# (it can't, when run via the Run App button, and would fail silently).
local({
  repos <- getOption("repos")
  cran  <- if (!is.null(repos) && "CRAN" %in% names(repos)) repos[["CRAN"]] else ""
  if (is.na(cran) || !nzchar(cran) || identical(cran, "@CRAN@")) {
    repos <- if (is.null(repos)) character() else repos
    repos[["CRAN"]] <- "https://cran.r-project.org"
    options(repos = repos)
  }
})

missing_pkgs <- required[!vapply(required, requireNamespace, logical(1),
                                 quietly = TRUE)]
if (length(missing_pkgs)) {
  message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
  tryCatch(install.packages(missing_pkgs),
           error = function(e)
             message("install.packages() failed: ", conditionMessage(e),
                     "\nThe app will still run but tools requiring missing ",
                     "packages will show diagnostic cards."))
}

library(shiny)
library(bslib)
library(shinyjs)
library(ggplot2)
library(scales)
library(readr)
library(dplyr)
library(tidyr)
library(gridExtra)
library(patchwork)
library(magick)

# -- Shiny upload size limit --------------------------------------------------
# Default is 5 MB; raise to 20 MB so larger UNICORN exports (long runs,
# fine-grained datapoints) fit comfortably AND multi-file overlays don't
# bump up against the limit. This is the upper bound for the TOTAL
# upload payload - when AKTA users select multiple files at once for
# overlay plots, the combined size of all selected files must fit
# under this limit, not each file individually.
#
# The same option is also set inside the server function in app.R as a
# belt-and-braces measure - some Shiny hosting environments don't pick
# up options() set here in global.R.
options(shiny.maxRequestSize = 20 * 1024^2)

# -- App directory ------------------------------------------------------------
# RStudio's Run App button sets wd to the app folder; this guards against
# edge cases where global.R is sourced from elsewhere.
app_dir <- tryCatch({
  if (file.exists("global.R")) getwd()
  else if (file.exists(file.path(getwd(), "global.R"))) getwd()
  else dirname(sys.frame(1)$ofile)
}, error = function(e) getwd())

# -- Shared utilities ---------------------------------------------------------
source(file.path(app_dir, "R", "utils_theme.R"))
source(file.path(app_dir, "R", "shell.R"))         # redesigned shell: theme, layout, export dialog
source(file.path(app_dir, "R", "table_figure.R"))  # results tables drawn as publication figures
source(file.path(app_dir, "R", "tools.R"))         # the list of tools, for the toolbar and the start page

# -- Analytic helpers ---------------------------------------------------------
# Sourced into globalenv() so functions like read_softmax_bca() are visible
# everywhere. If any of these fails to source (e.g. missing package), the
# per-tool UI in R/mod_*.R will retry the load and render a diagnostic card.
analytics_dir <- file.path(app_dir, "inst", "analytics")

for (f in c("softmax_bca_improved.R",
            "tm_analysis_functions.R",
            "plot_akta_improved.R")) {
  fp <- file.path(analytics_dir, f)
  if (!file.exists(fp)) {
    message("[helper] NOT FOUND: ", fp)
    next
  }
  ok <- tryCatch({
    source(fp, local = FALSE); TRUE
  }, error = function(e) {
    message("[helper] FAILED to source ", fp, ":\n  ", conditionMessage(e))
    FALSE
  })
  if (ok) message("[helper] OK: ", fp)
}

# -- Modules ------------------------------------------------------------------
for (m in c("mod_home", "ws_akta", "ws_bca", "ws_a280", "ws_quant", "gel_figure", "gel_image", "gel_find", "gel_measure", "ws_gel", "cpm_runs", "melt_fit", "peak_avg", "ws_qc", "ws_avg", "ws_contour", "ws_deconv",
            "ws_measure", "ws_mw", "ws_dens", "xl_charts", "flux", "flux_xlsx", "ws_flux", "fida", "ws_fida", "ws_fida_fit", "ws_fida_plot", "ws_fida_bind")) {
  source(file.path(app_dir, "R", paste0(m, ".R")))
}
