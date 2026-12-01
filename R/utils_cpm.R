################################################################################
#  utils_cpm.R  --  shared "load window" for the three CPM tools
################################################################################
#
#  Lets the user restrict which temperatures are read from a file, e.g. only
#  30-70 C, so anomalous peaks at the very low or high end of a melt stop
#  dominating the analysis.
#
#  Why this has to happen at load time rather than as a plot zoom:
#    - CPM Contour normalises each sample to 0-1 over every temperature it
#      has. One huge edge artefact becomes the "1", and every real peak is
#      squashed towards 0. Zooming the y-axis afterwards cannot undo that.
#    - CPM QC finds Tm with which.max(). An edge artefact taller than the
#      real transition is reported AS the Tm.
#  Cropping first means both of those only ever see the window.
#
#  The full parsed file is always kept. The window is applied as a derived
#  view, so changing it is instant and needs no re-upload, and the sample
#  lists (which do not depend on temperature) are never rebuilt.
#
#  Used by mod_cpm.R, mod_cpm_qc.R and mod_cpm_contour.R. Sourced from
#  global.R immediately after utils_theme.R.
#
################################################################################

# Fewest points a window may contain before it is rejected. A melt peak needs
# a handful of points either side of its maximum to be located or integrated.
CPM_WINDOW_MIN_POINTS <- 5L

# Default bounds offered when the option is first switched on.
CPM_WINDOW_DEFAULT <- c(lo = 30, hi = 70)


# -- UI ------------------------------------------------------------------------

#' Load-window control. Sits in a tool's upload card, under the file input.
#' `prefix` lets one module host several independent windows (CPM QC has one
#' per mode). Input ids are <prefix>win_on / win_lo / win_hi, and the status
#' line renders into output <prefix>win_status.
cpm_window_ui <- function(ns, prefix = "") {
  id <- function(x) ns(paste0(prefix, x))
  shiny::div(style = "margin-top:0.6rem;",
    shiny::checkboxInput(id("win_on"),
      "Only load data within a temperature range", value = FALSE),
    shiny::conditionalPanel(
      condition = sprintf("input['%s'] == true", id("win_on")),
      shiny::fluidRow(
        shiny::column(6, shiny::numericInput(id("win_lo"), "From (\u00b0C)",
          value = CPM_WINDOW_DEFAULT[["lo"]], step = 1)),
        shiny::column(6, shiny::numericInput(id("win_hi"), "To (\u00b0C)",
          value = CPM_WINDOW_DEFAULT[["hi"]], step = 1))
      ),
      shiny::div(style = "font-size:0.75rem;color:var(--muted);margin:-0.4rem 0 0.4rem;",
        "Data outside this range is dropped before analysis, so edge artefacts",
        "can't set the Tm or the normalisation."),
      shiny::uiOutput(id("win_status"))
    )
  )
}


# -- Server --------------------------------------------------------------------

#' Debounced reactive giving the user's requested window, read from the inputs
#' created by cpm_window_ui(). Debounced so typing "70" doesn't run the whole
#' analysis once for "7" and again for "70".
cpm_window_input <- function(input, prefix = "", millis = 600) {
  r <- shiny::reactive({
    list(on = isTRUE(input[[paste0(prefix, "win_on")]]),
         lo = suppressWarnings(as.numeric(input[[paste0(prefix, "win_lo")]])),
         hi = suppressWarnings(as.numeric(input[[paste0(prefix, "win_hi")]])))
  })
  shiny::debounce(r, millis)
}

#' Resolve a requested window against the temperatures actually in a file.
#'
#' Returns a list with `state`:
#'   "off"     - window not requested; use all data
#'   "ok"      - apply [lo, hi]
#'   "invalid" - requested but unusable; all data is used and `msg` says why
#'
#' An unusable window falls back to the full data rather than producing an
#' empty plot, and says so, so the user is never looking at silently wrong
#' numbers.
cpm_window_resolve <- function(temps, win, min_points = CPM_WINDOW_MIN_POINTS) {
  temps <- temps[is.finite(temps)]
  n_all <- length(temps)
  base  <- list(state = "off", lo = NA_real_, hi = NA_real_,
                n_in = n_all, n_total = n_all, msg = NULL,
                data_lo = if (n_all) min(temps) else NA_real_,
                data_hi = if (n_all) max(temps) else NA_real_)
  if (is.null(win) || !isTRUE(win$on)) return(base)

  bad <- function(msg) { base$state <- "invalid"; base$msg <- msg; base }

  lo <- win$lo; hi <- win$hi
  if (!length(lo) || !length(hi) || !is.finite(lo) || !is.finite(hi))
    return(bad("Enter both a lower and an upper temperature."))
  if (lo >= hi)
    return(bad("The lower temperature must be below the upper one."))
  if (!n_all)
    return(bad("No temperatures in this file."))

  n_in <- sum(temps >= lo & temps <= hi)
  if (n_in < min_points)
    return(bad(sprintf(
      "Only %d point%s between %g and %g \u00b0C (data spans %.1f\u2013%.1f \u00b0C).",
      n_in, if (n_in == 1) "" else "s", lo, hi, base$data_lo, base$data_hi)))

  base$state <- "ok"; base$lo <- lo; base$hi <- hi; base$n_in <- n_in
  base
}

#' Status line for a resolved window.
cpm_window_status_ui <- function(res) {
  if (is.null(res) || identical(res$state, "off")) return(NULL)
  if (identical(res$state, "invalid"))
    return(shiny::tagList(
      status_pill("error", "Range not applied - using all data"),
      shiny::div(style = "color:#FF5C5C;font-size:0.78rem;padding-top:0.3rem;",
                 res$msg)))
  status_pill("ready", sprintf("Using %g\u2013%g \u00b0C  (%d of %d points)",
                               res$lo, res$hi, res$n_in, res$n_total))
}

# Logical mask of temperatures inside a resolved window.
.cpm_window_keep <- function(temps, res) {
  if (is.null(res) || !identical(res$state, "ok"))
    return(rep(TRUE, length(temps)))
  is.finite(temps) & temps >= res$lo & temps <= res$hi
}


# -- Cropping -----------------------------------------------------------------

#' Crop a RotorGene parse result (read_rotorgene_csv or
#' read_rotorgene_csv_full) to a resolved window. Crops the dF/dT block and,
#' when present, the raw fluorescence block - both are indexed by
#' temperature and should show the same span.
cpm_crop_rotorgene <- function(d, res) {
  if (is.null(d) || !is.null(d$error) || is.null(res) ||
      !identical(res$state, "ok")) return(d)

  keep <- .cpm_window_keep(d$temperature, res)
  d$temperature <- d$temperature[keep]
  d$data        <- d$data[keep, , drop = FALSE]
  if (!is.null(d$n_points)) d$n_points <- sum(keep)

  if (length(d$raw_temperature) && !is.null(d$raw_data) && nrow(d$raw_data)) {
    keep_r <- .cpm_window_keep(d$raw_temperature, res)
    d$raw_temperature <- d$raw_temperature[keep_r]
    d$raw_data        <- d$raw_data[keep_r, , drop = FALSE]
  }
  d$window <- c(lo = res$lo, hi = res$hi)
  d
}

#' Crop a CPM Contour dF/dT parse result (list of temperatures, sample_names,
#' values) to a resolved window.
cpm_crop_dfdt <- function(p, res) {
  if (is.null(p) || is.null(res) || !identical(res$state, "ok")) return(p)
  keep <- .cpm_window_keep(p$temperatures, res)
  p$temperatures <- p$temperatures[keep]
  p$values       <- p$values[keep, , drop = FALSE]
  p$window       <- c(lo = res$lo, hi = res$hi)
  p
}


# -- Peak Tm ------------------------------------------------------------------

#' Tm at the peak of a dF/dT trace, resolved between temperature readings.
#'
#' RotorGene melts are read in steps (1 C in the bundled examples), so taking
#' the highest reading alone can only ever land ON a reading - every Tm came
#' out ending in .0 or .5. Here a parabola is fitted through the highest
#' reading and its two neighbours, and its vertex is the Tm. The vertex is
#' kept between those neighbours. When the highest reading is the first or
#' last one (no neighbour on one side) the reading itself is returned, so the
#' edge-of-window check below still recognises it. Works for uneven steps.
cpm_peak_tm <- function(temp, y) {
  ok <- is.finite(temp) & is.finite(y)
  temp <- temp[ok]; y <- y[ok]
  if (!length(y)) return(NA_real_)
  o <- order(temp); temp <- temp[o]; y <- y[o]
  i <- which.max(y)
  if (i == 1L || i == length(y)) return(temp[i])
  t0 <- temp[i - 1]; t1 <- temp[i]; t2 <- temp[i + 1]
  y0 <- y[i - 1];    y1 <- y[i];    y2 <- y[i + 1]
  den <- (t0 - t1) * (t0 - t2) * (t1 - t2)
  A <- (t2 * (y1 - y0) + t1 * (y0 - y2) + t0 * (y2 - y1)) / den
  B <- (t2^2 * (y0 - y1) + t1^2 * (y2 - y0) + t0^2 * (y1 - y2)) / den
  if (!is.finite(A) || A >= 0) return(t1)        # flat top: keep the reading
  min(max(-B / (2 * A), t0), t2)
}


# -- Edge check ---------------------------------------------------------------

#' Which of a set of peak Tm values sit on the first or last point of
#' a windowed trace? A maximum on the boundary is not a peak: either there is
#' no melt transition inside the window, or the window edge cuts through the
#' shoulder of an artefact. Returns all FALSE when no window is applied.
cpm_tm_at_edge <- function(tms, view) {
  if (is.null(view$window) || !length(view$temperature)) return(rep(FALSE, length(tms)))
  lo <- min(view$temperature); hi <- max(view$temperature)
  is.finite(tms) & (abs(tms - lo) < 1e-9 | abs(tms - hi) < 1e-9)
}

#' Warn about any Tm sitting on the window edge, naming the samples.
cpm_warn_edge_tm <- function(tms, labels, view) {
  edge <- cpm_tm_at_edge(tms, view)
  if (!any(edge)) return(invisible(FALSE))
  shiny::showNotification(sprintf(paste(
    "Tm for %s sits on the edge of the loaded range, so it is not a real peak -",
    "either there is no transition inside %g\u2013%g \u00b0C or the range cuts",
    "through an artefact. Check the dF/dT trace."),
    paste(labels[edge], collapse = ", "), view$window[["lo"]], view$window[["hi"]]),
    type = "warning", duration = 12)
  invisible(TRUE)
}
