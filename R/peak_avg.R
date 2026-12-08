################################################################################
#  peak_avg.R  --  Peak averaging: one Tm for a whole melt (no Shiny here)
################################################################################
#
#  The Tm is the centre of the area under the dF/dT trace, over a range of
#  temperatures, above a straight baseline that joins the trace at the range's
#  two ends. A split or shouldered melt gets one Tm, weighted by how much of the
#  signal each part holds: for two melts holding shares f and 1 - f, it lands
#  f of the way between them. Peak deconvolution separates the parts instead;
#  QC compare reads the top of the peak (R/cpm_runs.R).
#
#  The range is a person's choice. Samples with the same protein and condition
#  share one, so their repeats are measured alike. A new range starts at 10 C
#  either side of its samples' main peaks (the QC rule for which peak that is).
#
#  Checked on 8 Dec 2026 against 403 of the lab's UCP1 samples (wild type and
#  mutants; standards, GDP, ATP, WRK and OA), and on mixtures of known make-up
#  built from 91 clean standards plus a copy of each shifted 4-12 C:
#    - with the range covering both melts, the Tm is within about 0.5 C of the
#      right one (median), whatever the spacing. The top of the peak is 1.6 to
#      3 C out once the melts are 8 C or more apart.
#    - it reports 97% of a real shift. The tool this replaced scaled the trace
#      from its lowest point instead of taking a baseline away, which pulled the
#      Tm towards the middle of the range: it reported 75% of a shift.
#    - for one clean melt it sits 0.1 C below the top of the peak (5-95%: 0.9
#      below to 0.75 above), as the lab's melts lean towards the hot side.
#    - one range for all the repeats of a condition tightens the worst repeats
#      (SD of the worst tenth 0.95 -> 0.81 C).
#  Ranges chosen automatically did worse than a person: they took in the slope
#  before the melt, or missed a small second melt 10-12 C away.
#
################################################################################

PA <- list(
  pad   = 10,      # a new range: this far either side of the samples' main peaks (C)
  by    = 0.05,    # grid the area is summed on (C)
  nudge = 2,       # "moves by": the Tm's largest change when either end moves this far (C)
  loose = 1,       # a note when it moves by more than this (C): 8% of the review's samples (0.5 C: 46%)
  below = 0.2,     # a note when the trace dips below the baseline by this share of the area
  edge  = 2        # a note when the Tm is this close to an end of the range (C)
)

# The trace between lo and hi on a fine grid, the straight baseline that joins it at both
# ends, and what is above that baseline. NULL when the range holds too little.
pa_area <- function(T, y, lo, hi) {
  ok <- is.finite(T) & is.finite(y); T <- T[ok]; y <- y[ok]
  if (length(T) < 4 || !is.finite(lo) || !is.finite(hi)) return(NULL)
  lo <- max(lo, min(T)); hi <- min(hi, max(T)); if (hi - lo < 2) return(NULL)
  g <- seq(lo, hi, by = PA$by); if (g[length(g)] < hi) g <- c(g, hi)
  s <- stats::splinefun(T, y, method = "natural")(g); b <- s[1] + (s[length(s)] - s[1]) * (g - lo) / (hi - lo)
  list(T = g, y = s, base = b, v = pmax(s - b, 0), under = pmax(b - s, 0), lo = lo, hi = hi)
}
.pa_centre <- function(a) if (is.null(a) || !any(a$v > 0)) NA_real_ else sum(a$T * a$v) / sum(a$v)

# Everything the tool reports for one trace and range.
pa_measure <- function(T, y, lo, hi) {
  a <- pa_area(T, y, lo, hi); tm <- .pa_centre(a)
  if (!is.finite(tm)) return(list(tm = NA_real_, moves = NA_real_, area = NA_real_, height = NA_real_, below = NA_real_, a = a))
  d <- PA$nudge
  alt <- vapply(list(c(lo - d, hi), c(lo + d, hi), c(lo, hi - d), c(lo, hi + d)), function(r) .pa_centre(pa_area(T, y, r[1], r[2])), 0)
  list(tm = tm, moves = if (any(is.finite(alt))) max(abs(alt - tm), na.rm = TRUE) else NA_real_,
       area = sum(a$v) * PA$by, height = max(a$v), below = sum(a$under) / sum(a$v), a = a)
}

# Where a range starts: PA$pad either side of the main peaks of the samples that share it.
pa_suggest <- function(tops, T) {
  tops <- tops[is.finite(tops)]; if (!length(tops)) return(c(NA_real_, NA_real_))
  T <- T[is.finite(T)]; c(max(min(T), min(tops) - PA$pad), min(max(T), max(tops) + PA$pad))
}

# What to check about a measurement.
pa_notes <- function(m, lo, hi) {
  if (!is.finite(m$tm)) return("Nothing above the baseline in this range")
  c(if (is.finite(m$moves) && m$moves > PA$loose) sprintf("Moving an end of the range by %g °C moves the Tm by %.1f °C: check the range takes in the whole melt", PA$nudge, m$moves),
    if (isTRUE(m$below > PA$below)) "The trace dips well below the baseline: an end of the range may sit on the melt",
    if (m$tm - lo < PA$edge || hi - m$tm < PA$edge) "The Tm is at the edge of the range")
}
