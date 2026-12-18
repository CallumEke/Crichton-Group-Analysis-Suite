################################################################################
#  fida.R  --  FIDA runs: reading the files, naming samples, averaging repeats
################################################################################
#
#  A run is a .txt the instrument exports: time (min) and signal, tab-separated, one
#  row per reading (12 a second); the first row's third column is the capillary's
#  note. The file's name says what was run and when:
#
#      [4.41 µM] Sample_4.41uM-01-01-2000-00-01.txt
#
#  Repeats of a sample have the same name and different times, and are averaged.
#
#  Averaging: the repeats are put on the first repeat's time points (they share them
#  in practice), as far as the shortest run goes, and averaged point by point: the
#  mean, and the SD with n - 1. With "baseline at 0", each repeat's own baseline (its
#  median signal over the baseline window, before the peak) is taken off first, so a
#  baseline that drifts between repeats doesn't widen the band. Normalised, each
#  repeat is then divided by its own peak height.
#
#  The peak time and height in the table are read from each repeat, smoothed with a
#  running median over 11 readings (about 1 s). They are not the instrument's fit.
#
#  The instrument's fits come in its "auto report", written after fitting: a UTF-16
#  table, one row per run, named by the run's file. It has each run's fitted values,
#  not the curve, but the curve follows from them. The standard fit is one Gaussian in
#  time, centred on the residence time tR, with the report's area (RFU x min) above the
#  report's baseline, and an SD set by Taylor dispersion:
#
#      sigma^2 = a^2 tR / (24 D),    D = kT / (6 pi eta Rh)
#
#  a is the capillary's radius, T and eta the temperature and viscosity in the report's
#  settings. Rebuilt this way, the 30 runs of a titration gave the
#  report's R^2 to 4-5 decimal places against the raw runs, and a free Gaussian fit gave
#  back its Rh to 0.01 nm. A second species (Rh 2/3) is drawn as a second Gaussian at
#  the same tR, which no report has tested yet. PDI fits aren't drawn.
#
################################################################################

FIDA <- list(smooth = 11, base = c(0.1, 0.6), edge = 0.02, pad = 0.25,
             trref = 1.8, diam = 75, temp = 25, eta = 0.00089, frac = 0.5)   # the instrument's defaults, for fitting here

# One file -> list(t, y, note). Decimal commas are read too.
fida_read <- function(path) {
  r <- readBin(path, "raw", 2)
  if (length(r) == 2 && ((r[1] == as.raw(0xff) && r[2] == as.raw(0xfe)) || (r[1] == as.raw(0xfe) && r[2] == as.raw(0xff))))
    stop("it is one of the instrument's reports, not a run")
  x <- readLines(path, warn = FALSE, encoding = "latin1"); x <- sub("^\xef\xbb\xbf", "", x, useBytes = TRUE)
  p <- strsplit(x, "\t", fixed = TRUE)
  col <- function(i) vapply(p, function(v) if (length(v) >= i) trimws(v[i]) else "", "")
  num <- function(v) { a <- suppressWarnings(as.numeric(v)); if (mean(is.finite(a)) < 0.5) a <- suppressWarnings(as.numeric(sub(",", ".", v, fixed = TRUE))); a }
  t <- num(col(1)); y <- num(col(2)); k <- is.finite(t) & is.finite(y)
  if (sum(k) < 10) stop("it has no columns of time and signal")
  note <- col(3)[which(k)[1]]; t <- t[k]; y <- y[k]; o <- order(t)
  list(t = t[o], y = y[o], note = note)
}

# A file's name -> list(conc, unit, name, base, when, key). `base` is the name without a
# concentration repeated at its end, for legends; `key` is what repeats share.
fida_name <- function(file) {
  b <- sub("[.][A-Za-z0-9]{1,4}$", "", basename(file)); b <- gsub("Âµ", "µ", b)
  st <- regmatches(b, regexec("-([0-9]{1,2})-([0-9]{1,2})-([0-9]{4})-([0-9]{1,2})-([0-9]{1,2})$", b))[[1]]
  when <- if (length(st)) as.POSIXct(sprintf("%s-%s-%s %s:%s", st[4], st[3], st[2], st[5], st[6]), tz = "UTC", format = "%Y-%m-%d %H:%M") else as.POSIXct(NA, tz = "UTC")
  core <- trimws(if (length(st)) substr(b, 1, nchar(b) - nchar(st[1])) else b)
  m <- regmatches(core, regexec("^\\[\\s*([0-9]*[.]?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*([^]]*)\\]\\s*(.*)$", core, perl = TRUE))[[1]]
  if (length(m)) { conc <- as.numeric(m[2]); unit <- fida_unit(m[3]); name <- trimws(m[4]) } else { conc <- NA_real_; unit <- ""; name <- core }
  if (!nzchar(name)) name <- core
  base <- sub("[ _-]*[0-9]*[.]?[0-9]+ ?([pnumµ]?M|[muµ]?g[_/]?m?L)$", "", name, perl = TRUE)
  if (!nzchar(base)) base <- name; base <- trimws(gsub("_+", " ", base))
  list(conc = conc, unit = unit, name = name, base = base, when = when,
       key = paste(if (is.finite(conc)) format(conc, digits = 10) else "", tolower(unit), tolower(name), sep = "|"))
}
# "uM" -> "µM", "mg_mL" -> "mg/mL".
fida_unit <- function(u) { u <- trimws(u); u <- sub("^[uU](?=[MmgL])", "µ", u, perl = TRUE); gsub("_", "/", u, fixed = TRUE) }
fida_num <- function(x) trimws(formatC(x, digits = 6, format = "fg"))
# A concentration in mol/L, to sort by; NA for other units.
fida_molar <- function(conc, unit) conc * c(pM = 1e-12, nM = 1e-9, "µM" = 1e-6, mM = 1e-3, M = 1)[unit]

# Legend names: "4.41 µM" when every sample shown with a concentration has the same
# name, otherwise "Name, 4.41 µM". A name given by hand wins.
# G: groups (id -> list(key, on, label)); info: id -> list(base, conc, unit).
fida_labels <- function(G, info) {
  if (!length(G)) return(character(0))
  on <- vapply(G, function(g) isTRUE(g$on), TRUE); hc <- vapply(info, function(i) is.finite(i$conc), TRUE)
  one <- length(unique(vapply(info[on & hc], `[[`, "", "base"))) <= 1
  vapply(names(G), function(k) {
    g <- G[[k]]; if (nzchar(g$label %||% "")) return(g$label); i <- info[[k]]
    cs <- if (is.finite(i$conc)) paste(fida_num(i$conc), i$unit) else ""
    if (!nzchar(cs)) i$base else if (one) trimws(cs) else paste0(i$base, ", ", trimws(cs))
  }, "")
}

# Colours that run from dark to light with the order of the samples (viridis, without
# its yellow end, which doesn't show on white).
fida_graded <- function(n) if (n < 1) character(0) else if (n == 1) "#3B528B" else grDevices::colorRampPalette(c("#440154", "#3B528B", "#21908C", "#5DC863"))(n)

# Smoothed copy of a trace, for finding its peak.
fida_smooth <- function(y) { k <- min(FIDA$smooth, 2 * ((length(y) - 1) %/% 2) + 1); if (k < 3) y else as.numeric(stats::runmed(y, k, endrule = "constant")) }

# The baseline window: from 10% to 60% of the way to the peaks (the median of the runs'
# peak times), or the first quarter of the run when there is no clear peak.
fida_auto_base <- function(runs) {
  if (!length(runs)) return(c(NA_real_, NA_real_))
  tp <- vapply(runs, function(r) r$t[which.max(r$s)], 0); end <- min(vapply(runs, function(r) max(r$t), 0)); p <- stats::median(tp)
  if (!is.finite(p) || p < 0.15 * end) return(round(c(0.02, 0.25) * end, 2))
  round(FIDA$base * p, 2)
}

# One run's baseline, peak time and height above the baseline.
fida_peak <- function(r, win) {
  k <- r$t >= win[1] & r$t <= win[2]; b <- if (sum(k) >= 3) stats::median(r$y[k]) else NA_real_; i <- which.max(r$s)
  c(base = b, tp = r$t[i], h = r$s[i] - b)
}

# Repeats -> list(t, Y (a column per repeat), mean, sd, n). `win`: the baseline window to
# take off each repeat, or NULL for the raw signal; `norm`: divide each by its peak height.
fida_stack <- function(runs, win = NULL, norm = FALSE) {
  t <- runs[[1]]$t; end <- min(vapply(runs, function(r) max(r$t), 0)); t <- t[t <= end + 1e-9]
  Y <- matrix(vapply(runs, function(r) stats::approx(r$t, r$y, t, rule = 2, ties = mean)$y, numeric(length(t))), nrow = length(t))
  b <- rep(0, ncol(Y)); h <- rep(1, ncol(Y))     # what was taken off each repeat, and what it was divided by
  if (!is.null(win)) {
    k <- t >= win[1] & t <= win[2]; if (sum(k) < 3) k <- seq_along(t) <= max(3, length(t) %/% 10)
    b <- apply(Y[k, , drop = FALSE], 2, stats::median); Y <- sweep(Y, 2, b)
    if (norm) { h <- apply(Y, 2, function(y) max(fida_smooth(y))); h[!is.finite(h) | h <= 0] <- NA; Y <- sweep(Y, 2, h, "/") }
  }
  n <- ncol(Y)
  list(t = t, Y = Y, mean = rowMeans(Y), sd = if (n > 1) apply(Y, 1, stats::sd) else rep(NA_real_, length(t)), n = n, b = b, h = h)
}

# ---- The instrument's fits ---------------------------------------------------------------
FIDA_KB <- 1.380649e-23   # Boltzmann's constant, J/K

# Is the file an auto report? They are UTF-16 and start "Sample name".
fida_is_report <- function(path) {
  r <- readBin(path, "raw", 64); if (length(r) < 2) return(FALSE)
  if ((r[1] == as.raw(0xff) && r[2] == as.raw(0xfe)) || (r[1] == as.raw(0xfe) && r[2] == as.raw(0xff))) return(TRUE)
  grepl("^(\xef\xbb\xbf)?Sample name\t", rawToChar(r[r != as.raw(0)]), useBytes = TRUE)
}

# An auto report -> one list per run: file (the run's file name), rh, area, tr, rh2, area2, r2,
# base, spikes, model, fi (time range fitted), mk (the markers), diam (µm), temp (°C),
# eta (Pa s), cap (the capillary), report (the report's name).
fida_report <- function(path, name = basename(path)) {
  r <- readBin(path, "raw", 2)
  enc <- if (length(r) == 2 && r[1] == as.raw(0xff) && r[2] == as.raw(0xfe)) "UTF-16LE" else if (length(r) == 2 && r[1] == as.raw(0xfe) && r[2] == as.raw(0xff)) "UTF-16BE" else "UTF-8-BOM"
  con <- file(path, encoding = enc); x <- tryCatch(readLines(con, warn = FALSE), finally = close(con))
  x[1] <- sub("^﻿", "", x[1]); x <- x[nzchar(trimws(x))]
  h <- trimws(strsplit(x[1], "\t", fixed = TRUE)[[1]])
  if (!identical(h[1], "Sample name") || !any(startsWith(h, "Hydrodynamic radius"))) stop("it isn't an auto report this tool can read")
  if (length(x) < 2) stop("the report has no runs in it")
  ci <- match("Capillary", h)
  rows <- lapply(x[-1], function(s) {
    v <- strsplit(s, "\t", fixed = TRUE)[[1]]; ex <- length(v) - length(h)
    if (ex > 0 && is.finite(ci)) v <- c(v[seq_len(ci - 1)], paste(v[ci:(ci + ex)], collapse = " "), v[-seq_len(ci + ex)])   # the capillary's ID has tabs in it
    length(v) <- length(h); stats::setNames(trimws(v), h)
  })
  get <- function(r, pat) { k <- which(startsWith(h, pat))[1]; if (is.na(k)) NA_character_ else r[[k]] }
  num <- function(s) { a <- suppressWarnings(as.numeric(s)); if (!is.finite(a) && isTRUE(grepl("^-?[0-9]+,[0-9]+$", s))) a <- as.numeric(sub(",", ".", s, fixed = TRUE)); a }
  rng <- function(s) { p <- regmatches(s, gregexpr("[0-9]+(?:[.,][0-9]+)?", s, perl = TRUE))[[1]]; if (length(p) == 2) as.numeric(sub(",", ".", p, fixed = TRUE)) else c(NA_real_, NA_real_) }
  unit_num <- function(s, u) { m <- regmatches(s, regexec(paste0("([0-9]+(?:[.,][0-9]+)?)\\s*", u), s, perl = TRUE))[[1]]; if (length(m)) as.numeric(sub(",", ".", m[2], fixed = TRUE)) else NA_real_ }
  fits <- lapply(rows, function(r) {
    bs <- get(r, "Baseline/spikes"); st <- get(r, "Settings"); cap <- get(r, "Capillary")
    list(file = r[["Sample name"]], rh = num(get(r, "Hydrodynamic radius 1")), area = num(get(r, "Area 1 (")), tr = num(get(r, "Residence time")),
         rh2 = num(get(r, "Hydrodynamic radius 2")), area2 = num(get(r, "Area 2/3")), r2 = num(get(r, "R^2")),
         base = num(sub("/.*$", "", bs)), spikes = suppressWarnings(as.integer(sub("^.*/", "", bs))), model = get(r, "Selected Fit"),
         fi = rng(get(r, "Fitting interval")), mk = rng(get(r, "Markers selection")),
         diam = unit_num(st, "[µμu]m"), temp = unit_num(st, "°?\\s*C"), eta = unit_num(st, "Pa"),
         cap = if (is.na(cap)) "" else cap, report = name)
  })
  Filter(function(f) !is.na(f$file) && nzchar(f$file), fits)
}

# A fit's SD in time (min), by Taylor dispersion.
fida_fit_sd <- function(rh, tr, diam, temp, eta) {
  D <- FIDA_KB * (temp + 273.15) / (6 * pi * eta * rh * 1e-9)
  sqrt((diam / 2 * 1e-6)^2 * tr * 60 / (24 * D)) / 60
}
# Can its curve be drawn? Not for PDI fits, nor without the settings.
fida_fit_ok <- function(f) !is.null(f) && all(is.finite(c(f$rh, f$area, f$tr, f$base, f$diam, f$temp, f$eta))) && f$rh > 0 && !grepl("PDI", f$model %||% "", fixed = TRUE)
# The fitted curve at times t (min).
fida_fit_curve <- function(f, t) {
  g <- function(a, rh) { s <- fida_fit_sd(rh, f$tr, f$diam, f$temp, f$eta); a / (s * sqrt(2 * pi)) * exp(-(t - f$tr)^2 / (2 * s^2)) }
  y <- f$base + g(f$area, f$rh)
  if (isTRUE(is.finite(f$rh2) && is.finite(f$area2) && f$rh2 > 0)) y <- y + g(f$area2, f$rh2)
  y
}

# A sample's fits on time points t, averaged like its runs. b and h: what each run had
# taken off and was divided by (fida_stack), NA for a fit whose run isn't open, which
# then uses its own baseline and height. rng: where all of them were fitted.
fida_fit_stack <- function(fits, t, b, h, mode) {
  ok <- vapply(fits, fida_fit_ok, TRUE); if (!any(ok)) return(NULL); fits <- fits[ok]; b <- b[ok]; h <- h[ok]
  Y <- matrix(vapply(seq_along(fits), function(j) {
    f <- fits[[j]]; y <- fida_fit_curve(f, t); bj <- b[j]; hj <- h[j]
    if (!is.finite(bj)) { bj <- if (mode == "raw") 0 else f$base; hj <- if (mode == "norm") max(y) - f$base else 1 }
    (y - bj) / hj
  }, numeric(length(t))), nrow = length(t))
  lo <- max(vapply(fits, function(f) if (is.finite(f$fi[1])) f$fi[1] else -Inf, 0)); hi <- min(vapply(fits, function(f) if (is.finite(f$fi[2])) f$fi[2] else Inf, 0))
  n <- ncol(Y)
  list(t = t, Y = Y, mean = rowMeans(Y), sd = if (n > 1) apply(Y, 1, stats::sd) else rep(NA_real_, length(t)), n = n, rng = if (hi > lo) c(lo, hi) else range(t))
}
# Time points for fits whose runs aren't open: 12 a second, to the end of the markers.
fida_fit_grid <- function(fits) {
  end <- max(vapply(fits, function(f) max(c(f$mk, f$fi, f$tr * 1.6), na.rm = TRUE), 0)); seq(0, end, by = 1 / 720)
}
# Around the fitted peaks, as fida_peak_window does for runs: 3.5 SD either side, padded.
fida_fit_window <- function(fits) {
  fits <- Filter(fida_fit_ok, fits); if (!length(fits)) return(NULL)
  e <- vapply(fits, function(f) { s <- fida_fit_sd(max(f$rh, if (is.finite(f$rh2)) f$rh2 else 0), f$tr, f$diam, f$temp, f$eta); c(f$tr - 3.5 * s, f$tr + 3.5 * s) }, c(0, 0))
  lo <- min(e[1, ]); hi <- max(e[2, ]); w <- hi - lo; c(max(0, lo - FIDA$pad * w), hi + FIDA$pad * w)
}

# ---- Fitting the peaks ourselves ------------------------------------------------------
#
#  The same fit the instrument makes, so a run can be fitted without its auto report.
#  Checked against the 30 runs of a titration: over the report's own
#  fitting interval a free Gaussian gives back the report's Rh to 0.01 nm, its baseline
#  to 0.0004 and its area to 0.001.
#
#  The interval: the instrument fits from the start of its markers to where the signal
#  has fallen back to half the peak's height on the way down, so the fit follows the
#  front of the peak and ignores its tail. The markers are set by hand in the
#  instrument's software and aren't in the run file, but it hardly matters: starting at
#  the beginning of the run instead moved Rh by at most 0.02 nm, far less than the
#  spread between repeats. So we start at the beginning unless told otherwise.

# Rh (nm) from a fitted SD, the inverse of fida_fit_sd.
fida_rh_of_sd <- function(s_min, tr, diam, temp, eta)
  4 * FIDA_KB * (temp + 273.15) * (s_min * 60)^2 / (pi * eta * (diam / 2 * 1e-6)^2 * (tr * 60)) * 1e9

# Viscosity compensation. A sample thicker than the buffer takes longer to come through,
# so the instrument scales Rh by the reference residence time over the run's own. This
# reproduces the report's "after viscosity compensation" column exactly.
fida_vc <- function(rh, tr, tr_ref = FIDA$trref) {
  if (!isTRUE(is.finite(tr_ref) && tr_ref > 0)) return(rh)
  ifelse(is.finite(tr) & tr > 0, rh * tr_ref / tr, rh)
}

# Where to fit: `from` (the start of the run when missing) to where the smoothed signal
# falls to `frac` of the peak's height on the way down, or to `to` if that comes first.
# from and to are the instrument's two markers, "Data start" and "Data end": the peak is
# looked for between them, so a spike or a second peak outside them is ignored.
fida_fit_range <- function(t, y, from = NA_real_, frac = 0.5, to = NA_real_) {
  lo <- if (isTRUE(is.finite(from))) max(from, t[1]) else t[1]; top <- if (isTRUE(is.finite(to))) min(to, t[length(t)]) else t[length(t)]
  w <- t >= lo & t <= top; if (sum(w) < 12) return(NULL)
  tw <- t[w]; ys <- fida_smooth(y)[w]; i <- which.max(ys); b <- stats::median(ys[tw <= tw[1] + (tw[i] - tw[1]) * 0.3]); h <- ys[i] - b
  if (!is.finite(h) || h <= 0) return(NULL)
  j <- which(ys[i:length(ys)] - b <= frac * h)[1]
  hi <- if (is.na(j)) top else tw[i + j - 1L]
  if (hi > lo) c(lo, hi) else NULL
}

# Spikes: sharp jumps above the signal, from dust or an aggregate going past the detector.
# The instrument flags a reading more than 0.5% above a running median (its "Spike counter
# threshold", 1.005); with a median about 4 s wide this gives back its spike count on 159
# of 234 of the lab's runs exactly and on 222 to within one. Its count includes the top
# of the peak itself in most runs, as a narrow peak rises faster than the median follows,
# so its "1" usually means none. Here the peak is left out, so `n` counts real spikes;
# `n_inst` is the instrument's way of counting. `drop` marks each spike and a reading
# either side, to leave out of a fit; `noise` is the scatter of the readings about the
# smoothed signal away from the peak (a robust SD), for the signal-to-noise ratio.
fida_spikes <- function(t, y, thr = 1.005, width = 4.25 / 60) {
  n <- length(y); if (n < 12) return(list(n = 0L, n_inst = 0L, drop = rep(FALSE, n), noise = NA_real_))
  k <- 2 * round(width / stats::median(diff(t)) / 2) + 1; k <- max(3, min(k, 2 * ((n - 1) %/% 2) + 1))
  hit <- y > as.numeric(stats::runmed(y, k, endrule = "constant")) * thr
  ys <- fida_smooth(y); i <- which.max(ys); b <- stats::median(ys[t <= t[i] * 0.3]); h <- ys[i] - b
  zone <- rep(FALSE, n)
  if (is.finite(h) && h > 0) { r <- rle(ys - b > 0.05 * h); e <- cumsum(r$lengths); s <- e - r$lengths + 1
    j <- which(r$values & s <= i & e >= i); if (length(j)) zone[s[j]:e[j]] <- TRUE }
  r <- rle(hit); e <- cumsum(r$lengths); s <- e - r$lengths + 1; on <- which(r$values)
  inpk <- vapply(on, function(j) any(zone[s[j]:e[j]]), TRUE)
  drop <- rep(FALSE, n); for (j in on[!inpk]) drop[max(1, s[j] - 1):min(n, e[j] + 1)] <- TRUE
  list(n = sum(!inpk), n_inst = length(on), drop = drop, noise = 1.4826 * stats::median(abs((y - ys)[!zone & !drop])))
}

# The height of a fit's peak above its baseline, for the signal-to-noise ratio.
fida_fit_height <- function(f) if (!fida_fit_ok(f)) NA_real_ else fida_fit_curve(f, f$tr) - f$base

# Fit one or two Gaussians to a run and return a fit shaped like a report's, so that
# everything downstream (drawing, averaging, the table, Rh vs concentration) is the same.
# x: fida_read's list; set: list(diam, temp, eta). Two species: two Gaussians sharing a
# residence time, the wider one reported as Rh 2. from, to: the markers. despike: leave
# the spikes fida_spikes finds out of the fit (sp: its answer, if already worked out).
fida_fit_peak <- function(x, set, two = FALSE, from = NA_real_, frac = 0.5, file = "", report = "fitted here",
                          to = NA_real_, despike = TRUE, sp = NULL) {
  if (!all(is.finite(c(set$diam, set$temp, set$eta))) || set$diam <= 0 || set$eta <= 0) return(NULL)
  rng <- fida_fit_range(x$t, x$y, from, frac, to); if (is.null(rng)) return(NULL)
  if (is.null(sp)) sp <- fida_spikes(x$t, x$y)
  k <- x$t >= rng[1] & x$t <= rng[2]; if (despike) k <- k & !sp$drop
  t <- x$t[k]; y <- x$y[k]; if (length(t) < 12) return(NULL)
  w <- x$t >= rng[1] & x$t <= (if (isTRUE(is.finite(to))) to else Inf)
  ys <- fida_smooth(x$y); i <- which(w)[which.max(ys[w])]; t0 <- x$t[i]
  b0 <- stats::median(y[t <= rng[1] + 0.3 * (t0 - rng[1])]); h0 <- ys[i] - b0; if (!is.finite(h0) || h0 <= 0) return(NULL)
  # the width from the half-height point after the peak: a Gaussian is half its height 1.1774 SDs out
  j <- which(ys[i:length(ys)] - b0 <= 0.5 * h0)[1]
  s0 <- if (is.na(j)) diff(range(t)) / 6 else (x$t[i + j - 1L] - t0) / 1.1774
  if (!is.finite(s0) || s0 <= 0) s0 <- diff(range(t)) / 6
  a0 <- h0 * s0 * sqrt(2 * pi)
  gauss <- function(t, a, m, s) a / (s * sqrt(2 * pi)) * exp(-(t - m)^2 / (2 * s^2))
  fit0 <- function(two) {
    if (two) {
      g <- try(stats::nls(y ~ b + gauss(t, a1, m, s1) + gauss(t, a2, m, s2), data = data.frame(t = t, y = y), algorithm = "port",
                          start = list(b = b0, a1 = a0 * 0.7, s1 = s0 * 0.7, a2 = a0 * 0.3, s2 = s0 * 1.8, m = t0),
                          lower = c(b = -Inf, a1 = 0, s1 = 1e-5, a2 = 0, s2 = 1e-5, m = min(t)), upper = c(b = Inf, a1 = Inf, s1 = Inf, a2 = Inf, s2 = Inf, m = max(t)),
                          control = stats::nls.control(warnOnly = TRUE, maxiter = 200)), silent = TRUE)
    } else {
      g <- try(stats::nls(y ~ b + gauss(t, a1, m, s1), data = data.frame(t = t, y = y), algorithm = "port",
                          start = list(b = b0, a1 = a0, s1 = s0, m = t0),
                          lower = c(b = -Inf, a1 = 0, s1 = 1e-5, m = min(t)), upper = c(b = Inf, a1 = Inf, s1 = Inf, m = max(t)),
                          control = stats::nls.control(warnOnly = TRUE, maxiter = 200)), silent = TRUE)
    }
    if (inherits(g, "try-error") || is.null(g)) NULL else g
  }
  fit <- function(two) suppressWarnings(fit0(two))
  g <- fit(two); if (is.null(g) && two) { g <- fit(FALSE); two <- FALSE }
  if (is.null(g)) return(NULL)
  p <- as.list(stats::coef(g)); r2 <- 1 - sum(stats::resid(g)^2) / sum((y - mean(y))^2)
  rh <- function(s) fida_rh_of_sd(s, p$m, set$diam, set$temp, set$eta)
  o <- list(file = file, rh = rh(p$s1), area = p$a1, tr = p$m, rh2 = NA_real_, area2 = NA_real_, r2 = r2,
            base = p$b, spikes = sp$n, spikes_inst = sp$n_inst, despiked = despike && any(sp$drop[x$t >= rng[1] & x$t <= rng[2]]),
            model = if (two) "Two species (fitted here)" else "Standard (fitted here)",
            fi = rng, mk = c(rng[1], if (isTRUE(is.finite(to))) min(to, max(x$t)) else max(x$t)),
            diam = set$diam, temp = set$temp, eta = set$eta, cap = "", report = report, ours = TRUE)
  if (two) { v <- c(rh(p$s1), rh(p$s2)); a <- c(p$a1, p$a2); j <- order(v)      # the narrower species is Rh 1
    o$rh <- v[j][1]; o$area <- a[j][1]; o$rh2 <- v[j][2]; o$area2 <- a[j][2] }
  if (!is.finite(o$rh) || o$rh <= 0) return(NULL)
  o$snr <- fida_fit_height(o) / sp$noise
  o
}

# ---- Binding curves -------------------------------------------------------------------
#
#  The instrument's binding models, checked against its own binding-curve reports for a
#  30-run titration: every fitted value and every standard deviation came
#  back identical to four figures. The apparent size is the reciprocal-weighted average
#  of the free indicator and the complex,
#
#      1/Rh_app = fb / Rh_complex + (1 - fb) / Rh_indicator
#
#  with fb the fraction of indicator bound. "1:1" takes the analyte to be in excess, so
#  fb = Ca/(Kd + Ca). "Excess indicator" allows for the analyte being used up by binding,
#  which needs the indicator's concentration and gives the quadratic below. Fitting is
#  unweighted least squares; the standard deviations come from the Jacobian scaled by
#  RSS/(n - p), p counting every fitted parameter. "1:2" is a second binding site, in the
#  same reciprocal average; the instrument's own 1:2 has not been checked against this.

# The fraction of indicator bound. ci missing: the analyte is taken to be in excess.
fida_fb <- function(ca, kd, ci = NA_real_) {
  if (!isTRUE(is.finite(ci) && ci > 0)) return(ca / (kd + ca))
  s <- ci + ca + kd; pmin(1, pmax(0, (s - sqrt(pmax(0, s^2 - 4 * ca * ci))) / (2 * ci)))
}

# The models: par names, their labels and units, where to start and the bounds the
# instrument uses. `depl` says whether the indicator's concentration enters.
fida_bind_models <- function() list(
  excess = list(name = "Excess indicator", par = c("ri", "rc", "kd", "ci"), depl = TRUE,
                lab = c(ri = "Rh indicator", rc = "Rh complex", kd = "Kd", ci = "Indicator conc."),
                unit = c(ri = "nm", rc = "nm", kd = "", ci = "nM"),
                lo = c(ri = 0, rc = 1, kd = 1e-4, ci = 1e-4), hi = c(ri = 5, rc = 26, kd = 1e4, ci = 1e4)),
  "1to1" = list(name = "1:1", par = c("ri", "rc", "kd"), depl = FALSE,
                lab = c(ri = "Rh indicator", rc = "Rh complex", kd = "Kd"), unit = c(ri = "nm", rc = "nm", kd = ""),
                lo = c(ri = 0, rc = 1, kd = 1e-4), hi = c(ri = 5, rc = 26, kd = 1e4)),
  "1to2" = list(name = "1:2", par = c("ri", "rc", "rc2", "kd", "kd2"), depl = FALSE,
                lab = c(ri = "Rh indicator", rc = "Rh complex 1:1", rc2 = "Rh complex 1:2", kd = "Kd 1", kd2 = "Kd 2"),
                unit = c(ri = "nm", rc = "nm", rc2 = "nm", kd = "", kd2 = ""),
                lo = c(ri = 0, rc = 1, rc2 = 1, kd = 1e-4, kd2 = 1e-4), hi = c(ri = 5, rc = 26, rc2 = 40, kd = 1e4, kd2 = 1e4)))

# A model's apparent Rh at concentrations ca, from a named parameter vector.
fida_bind_curve <- function(model, p, ca) {
  if (model == "1to2") {
    d <- 1 + ca / p[["kd"]] + ca^2 / (p[["kd"]] * p[["kd2"]])
    return(1 / ((1 / d) / p[["ri"]] + (ca / p[["kd"]] / d) / p[["rc"]] + (ca^2 / (p[["kd"]] * p[["kd2"]]) / d) / p[["rc2"]]))
  }
  fb <- fida_fb(ca, p[["kd"]], if (model == "excess") p[["ci"]] else NA_real_)
  1 / (fb / p[["rc"]] + (1 - fb) / p[["ri"]])
}

# Fit a binding curve. x: concentrations, y: apparent Rh (one point per concentration),
# both in the same unit the indicator's concentration is given in. model: a name from
# fida_bind_models. ci: the indicator's concentration, which the excess-indicator model
# needs; it is held at that value unless fit_ci, when it is free within a factor of 20 of
# it. fix: any other parameters to hold. Returns the parameters, their SDs, R², and which
# ones ended up against a bound, where the data don't determine them.
fida_bind_fit <- function(x, y, model = "excess", ci = NA_real_, fit_ci = FALSE, fix = c()) {
  M <- fida_bind_models()[[model]]; if (is.null(M)) return(NULL)
  k <- is.finite(x) & is.finite(y) & x >= 0; x <- x[k]; y <- y[k]
  lo <- M$lo; hi <- M$hi
  if ("ci" %in% M$par) {
    if (!isTRUE(is.finite(ci) && ci > 0)) return(list(err = "This model needs the indicator's concentration."))
    if (fit_ci) { lo[["ci"]] <- ci / 20; hi[["ci"]] <- ci * 20 } else fix <- c(fix[names(fix) != "ci"], c(ci = ci))
  }
  if (length(x) < length(M$par)) return(list(err = sprintf("%d points for %d parameters: not enough to fit.", length(x), length(M$par))))
  fix <- fix[names(fix) %in% M$par & is.finite(fix)]
  for (n in names(fix)) { lo[[n]] <- min(lo[[n]], fix[[n]]); hi[[n]] <- max(hi[[n]], fix[[n]]) }   # a value you hold is allowed wherever it is
  free <- setdiff(M$par, names(fix)); if (!length(free)) return(list(err = "Every parameter is held."))
  y0 <- min(y); y1 <- max(y); mid <- stats::median(x[x > 0]); if (!is.finite(mid) || mid <= 0) mid <- 1
  guess <- c(ri = max(M$lo[["ri"]], y0), rc = max(y1, 1), rc2 = max(y1 * 1.2, 1), kd = mid, kd2 = mid, ci = 0.5)[M$par]
  st <- pmin(hi[M$par], pmax(lo[M$par], guess)); names(st) <- M$par
  for (n in names(fix)) st[[n]] <- fix[[n]]
  make <- function(q) { p <- st; p[free] <- q; p }
  ss <- function(q) { p <- make(q); if (any(p < lo[M$par] - 1e-9) || any(p > hi[M$par] + 1e-9)) return(1e9); v <- fida_bind_curve(model, p, x)
                      if (any(!is.finite(v))) 1e9 else sum((y - v)^2) }
  best <- NULL
  for (f in c(0.1, 0.4, 1, 3, 10)) {
    s <- st; for (n in intersect(c("kd", "kd2"), free)) s[[n]] <- min(hi[[n]], max(lo[[n]], mid * f))
    q <- s[free]
    if (length(free) > 1) {   # Nelder-Mead first, then polish; with one free parameter the polish alone does
      o <- try(stats::optim(q, ss, method = "Nelder-Mead", control = list(maxit = 4000, reltol = 1e-12)), silent = TRUE)
      if (inherits(o, "try-error")) next
      q <- o$par
    }
    o <- try(stats::optim(q, ss, method = "L-BFGS-B", lower = lo[free], upper = hi[free], control = list(factr = 1, maxit = 4000)), silent = TRUE)
    if (inherits(o, "try-error")) next
    if (is.null(best) || o$value < best$value) best <- o
  }
  if (is.null(best)) return(list(err = "The fit didn't converge."))
  p <- make(best$par); rss <- sum((y - fida_bind_curve(model, p, x))^2)
  at <- stats::setNames(p[free] <= lo[free] + 1e-6 | p[free] >= hi[free] - 1e-6, free)   # a parameter stuck on a bound has no error
  use <- free[!at]; sd <- stats::setNames(rep(NA_real_, length(M$par)), M$par)
  if (length(use) && length(x) > length(free)) {
    J <- vapply(use, function(n) { h <- 1e-6 * max(abs(p[[n]]), 1e-4); a <- p; b <- p; a[[n]] <- a[[n]] + h; b[[n]] <- b[[n]] - h
                                   (fida_bind_curve(model, a, x) - fida_bind_curve(model, b, x)) / (2 * h) }, numeric(length(x)))
    C <- try(solve(t(J) %*% J), silent = TRUE)
    if (!inherits(C, "try-error")) sd[use] <- sqrt(pmax(0, diag(C)) * rss / (length(x) - length(free)))
  }
  list(model = model, name = M$name, par = p, sd = sd, lab = M$lab, unit = M$unit, fixed = names(fix),
       at_bound = names(at)[at], r2 = 1 - rss / sum((y - mean(y))^2), rss = rss, n = length(x), npar = length(free),
       x = x, y = y, ci_used = if ("ci" %in% M$par) p[["ci"]] else NA_real_)
}

#  The 95% interval for one parameter, by walking it away from the best fit and letting
#  everything else move to compensate: every value whose refitted RSS stays inside
#
#      RSS_min * (1 + p/(n - p) * F(p, n - p, 0.95))
#
#  belongs in the interval. This is error-surface projection, as PALMIST does for
#  microscale thermophoresis (Scheuermann et al., Anal Biochem 496:79, 2016). It is not
#  the same as the ± the instrument reports, which comes from the Jacobian and assumes the
#  error is symmetric and the model straight. On simulated FIDA titrations the interval
#  below held the true Kd 98-99.8% of the time against a target of 95, where the Jacobian
#  ± 1.96 SD held it only 90-92% of the time: the ± is too narrow, and too narrow in a way
#  that gets worse the less the points pin the parameter down.
fida_bind_ci <- function(f, p = "kd", level = 0.95, fix = c(), span = 1e4) {
  if (is.null(f) || !is.null(f$err) || is.null(f$x)) return(NULL)
  if (!(p %in% names(f$par)) || p %in% f$fixed) return(NULL)
  n <- f$n; np <- f$npar; if (!is.finite(n) || n <= np) return(NULL)
  best <- f$par[[p]]; if (!isTRUE(is.finite(best) && best > 0)) return(NULL)
  crit <- f$rss * (1 + np / (n - np) * stats::qf(level, np, n - np))
  at <- function(v) {
    g <- try(fida_bind_fit(f$x, f$y, f$model, ci = f$ci_used, fix = c(fix, stats::setNames(v, p))), silent = TRUE)
    if (inherits(g, "try-error") || is.null(g) || !is.null(g$err)) return(NA_real_)
    sum((f$y - fida_bind_curve(f$model, g$par, f$x))^2)
  }
  edge <- function(up) {                       # step out in factors, then halve in on the crossing
    lo <- best; hi <- best; hit <- FALSE
    for (k in 1:24) {
      hi <- best * (if (up) 1.6^k else 1 / 1.6^k)
      if (hi / best > span || best / hi > span) break
      r <- at(hi); if (!is.finite(r) || r > crit) { hit <- TRUE; break }
      lo <- hi
    }
    if (!hit) return(NA_real_)                 # the points don't close the interval on this side
    for (k in 1:22) { m <- sqrt(lo * hi); r <- at(m); if (!is.finite(r) || r > crit) hi <- m else lo <- m }
    lo
  }
  c(lo = edge(FALSE), est = best, hi = edge(TRUE))
}

#  Checks on a binding curve that the fit's own R² cannot make, following the controls set
#  out by Jarmoskaite et al. (eLife 2020;9:e57264) for equilibrium binding measurements.
#  Each returns NULL when it has nothing to say.
fida_bind_checks <- function(f, zero = NA_real_) {
  if (is.null(f) || !is.null(f$err) || is.null(f$x)) return(character(0))
  out <- character(0); kd <- f$par[["kd"]]; x <- f$x; px <- x[x > 0]
  if (!length(px) || !isTRUE(is.finite(kd))) return(out)
  fb <- fida_fb(x, kd, f$ci_used)
  mid <- sum(fb > 0.1 & fb < 0.9)
  if (mid < 3) out <- c(out, sprintf("only %d point%s lie between a tenth and nine tenths bound: the curve is mostly its two ends, so Kd rests on few points", mid, if (mid == 1) "" else "s"))
  nb <- sum(px < kd)
  if (nb < 2) out <- c(out, sprintf("%s below Kd, so the bottom of the curve is not mapped", if (nb == 0) "no concentration is" else "only one concentration is"))
  if (max(fb) < 0.9) out <- c(out, sprintf("the highest concentration reaches only %.0f%% bound, so the complex's size is an extrapolation and Kd leans on it", 100 * max(fb)))
  if (isTRUE(is.finite(f$ci_used)) && isTRUE(kd < f$ci_used)) out <- c(out,
    sprintf("Kd (%s) is below the indicator's own concentration (%s): in this regime the curve mostly measures how much indicator there is, not how tightly it binds, and Kd is an upper limit at best",
            fida_num(signif(kd, 3)), fida_num(signif(f$ci_used, 3))))
  if (isTRUE(is.finite(zero)) && !("ri" %in% f$fixed) && isTRUE(is.finite(f$par[["ri"]]))) {
    d <- abs(f$par[["ri"]] - zero)
    if (d > 0.1 * max(zero, 1e-9) && d > 0.05) out <- c(out,
      sprintf("the fitted free-indicator size (%.2f nm) differs from what the samples at 0 measure (%.2f nm); holding it at the measured value is worth trying, as it can move Kd severalfold",
              f$par[["ri"]], zero))
  }
  out
}

# Where the peaks are: from the first to the last time any run is more than 2% of its
# height above its baseline, around its peak, with a quarter of that width either side.
fida_peak_window <- function(runs, win) {
  lo <- Inf; hi <- -Inf
  for (r in runs) {
    p <- fida_peak(r, win); if (!is.finite(p[["h"]]) || p[["h"]] <= 0) next
    up <- r$s - p[["base"]] > FIDA$edge * p[["h"]]; i <- which.max(r$s); a <- i; b <- i; n <- length(up)
    while (a > 1 && up[a - 1]) a <- a - 1
    while (b < n && up[b + 1]) b <- b + 1
    lo <- min(lo, r$t[a]); hi <- max(hi, r$t[b])
  }
  if (!is.finite(lo) || hi <= lo) return(NULL)
  w <- hi - lo; c(max(0, lo - FIDA$pad * w), hi + FIDA$pad * w)
}

# The figure. L: list of list(label, col, t, mean, err, Y, fit (list(t, m) or NULL));
# o: list(pt, lw (pt), alpha, reps, xlim, ylab, title, legend ("right", "inside", "top",
# "none"), bold). Fits are drawn dashed and black over the traces.
fida_figure <- function(L, o) {
  ids <- paste0("s", seq_along(L)); lab <- vapply(L, `[[`, "", "label"); col <- vapply(L, `[[`, "", "col"); lw <- o$lw / ggplot2::.pt
  cut <- function(d) d$t >= o$xlim[1] & d$t <= o$xlim[2]
  M <- do.call(rbind, lapply(seq_along(L), function(i) { d <- L[[i]]; k <- cut(d); if (!any(k)) return(NULL)
    data.frame(id = ids[i], t = d$t[k], m = d$mean[k], lo = d$mean[k] - d$err[k], hi = d$mean[k] + d$err[k]) }))
  if (is.null(M)) M <- data.frame(id = character(0), t = numeric(0), m = numeric(0), lo = numeric(0), hi = numeric(0))
  M$id <- factor(M$id, ids); g <- ggplot2::ggplot()
  B <- M[is.finite(M$lo) & is.finite(M$hi), , drop = FALSE]
  if (nrow(B)) g <- g + ggplot2::geom_ribbon(data = B, ggplot2::aes(t, ymin = lo, ymax = hi, fill = id), alpha = o$alpha, colour = NA, show.legend = FALSE)
  if (isTRUE(o$reps)) {
    R <- do.call(rbind, lapply(seq_along(L), function(i) { d <- L[[i]]; k <- cut(d); if (ncol(d$Y) < 2 || !any(k)) return(NULL)
      do.call(rbind, lapply(seq_len(ncol(d$Y)), function(j) data.frame(id = ids[i], r = paste(i, j), t = d$t[k], y = d$Y[k, j]))) }))
    if (!is.null(R)) { R$id <- factor(R$id, ids); g <- g + ggplot2::geom_line(data = R, ggplot2::aes(t, y, colour = id, group = r), linewidth = lw * 0.3, alpha = 0.55, show.legend = FALSE) }
  }
  Fd <- do.call(rbind, lapply(seq_along(L), function(i) { f <- L[[i]]$fit; if (is.null(f)) return(NULL); k <- f$t >= o$xlim[1] & f$t <= o$xlim[2]
    if (!any(k)) NULL else data.frame(id = ids[i], t = f$t[k], m = f$m[k]) }))
  # the instrument's own plots draw the raw trace thin and the fit thick over it
  thin <- if (is.null(Fd)) ids else setdiff(ids, unique(Fd$id))
  Mt <- M[M$id %in% thin, , drop = FALSE]; Mf <- M[!(M$id %in% thin), , drop = FALSE]
  if (nrow(Mt)) g <- g + ggplot2::geom_line(data = Mt, ggplot2::aes(t, m, colour = id), linewidth = lw)
  if (nrow(Mf)) g <- g + ggplot2::geom_line(data = Mf, ggplot2::aes(t, m, colour = id), linewidth = lw * 0.45)
  if (!is.null(Fd)) g <- g + ggplot2::geom_line(data = Fd, ggplot2::aes(t, m, colour = id, group = id), linewidth = lw * 1.5, alpha = 0.75, show.legend = FALSE)
  g <- g + ggplot2::scale_colour_manual(values = stats::setNames(col, ids), labels = stats::setNames(lab, ids), breaks = ids) +
    ggplot2::scale_fill_manual(values = stats::setNames(col, ids), guide = "none") +
    ggplot2::scale_x_continuous(limits = o$xlim, expand = ggplot2::expansion(mult = 0), breaks = scales::breaks_extended(6)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.06)), breaks = scales::breaks_extended(6)) +
    ggplot2::labs(x = o$xlab %||% "Time (min)", y = o$ylab, title = if (nzchar(o$title %||% "")) o$title) + fida_theme(o$pt, o$bold, lw)
  fida_legend(g, o$legend)
}
fida_legend <- function(g, pos) {
  pos <- pos %||% "right"
  if (pos == "inside") g + ggplot2::theme(legend.position = c(0.99, 0.99), legend.justification = c(1, 1), legend.background = ggplot2::element_blank())
  else g + ggplot2::theme(legend.position = pos, legend.justification = if (pos == "top") "left" else "top")
}

# Rh against concentration. P: list(pts (series, x, mean, err), each (series, x, rh),
# zero (series, m, e, lab), cols and labs (named by series)); o: list(pt, lw, alpha,
# reps, log, xlab, ylab, title, legend, bold). A log axis can't show 0, so the
# samples at 0 are a dashed line across, with their error as a band.
fida_rh_figure <- function(P, o) {
  lw <- o$lw / ggplot2::.pt; S <- names(P$cols); g <- ggplot2::ggplot(); f <- if (isTRUE(o$bold)) "bold" else "plain"
  pts <- P$pts; pts$series <- factor(pts$series, S); if (isTRUE(o$log)) pts <- pts[pts$x > 0, , drop = FALSE]
  Z <- P$zero; if (!isTRUE(o$log)) Z <- NULL
  if (!is.null(Z) && nrow(Z)) {
    Z$series <- factor(Z$series, S); Zb <- Z[is.finite(Z$e) & Z$e > 0, , drop = FALSE]
    if (nrow(Zb)) g <- g + ggplot2::geom_rect(data = Zb, ggplot2::aes(xmin = 0, xmax = Inf, ymin = m - e, ymax = m + e, fill = series), alpha = o$alpha, inherit.aes = FALSE, show.legend = FALSE)
    g <- g + ggplot2::geom_hline(data = Z, ggplot2::aes(yintercept = m, colour = series), linetype = "22", linewidth = lw * 0.55, show.legend = FALSE) +
      ggplot2::geom_text(data = Z, ggplot2::aes(x = Inf, y = m, label = lab, colour = series), hjust = 1.1, vjust = -0.6, size = o$pt / ggplot2::.pt, fontface = f, show.legend = FALSE)
  }
  if (!is.null(P$ref) && nrow(P$ref)) {   # the fitted curve again at other Kd values, faint and dashed
    Q <- P$ref; if (isTRUE(o$log)) Q <- Q[Q$x > 0, , drop = FALSE]
    if (nrow(Q)) g <- g + ggplot2::geom_line(data = Q, ggplot2::aes(x, y, group = interaction(series, k)), colour = "grey60", linetype = "22", linewidth = lw * 0.5, show.legend = FALSE)
  }
  if (!is.null(P$curve) && nrow(P$curve)) {
    C <- P$curve; C$series <- factor(C$series, S); if (isTRUE(o$log)) C <- C[C$x > 0, , drop = FALSE]
    if (nrow(C)) g <- g + ggplot2::geom_line(data = C, ggplot2::aes(x, y, colour = series), linewidth = lw * 1.1, show.legend = FALSE)
  }
  E <- pts[is.finite(pts$err) & pts$err > 0, , drop = FALSE]
  if (nrow(E)) { w <- if (isTRUE(o$log)) 0.07 else 0.025 * diff(range(c(0, pts$x)))
    g <- g + ggplot2::geom_errorbar(data = E, ggplot2::aes(x, ymin = mean - err, ymax = mean + err, colour = series), width = w, linewidth = lw * 0.6, show.legend = FALSE) }
  if (isTRUE(o$reps) && !is.null(P$each) && nrow(P$each)) {
    R <- P$each; R$series <- factor(R$series, S); if (isTRUE(o$log)) R <- R[R$x > 0, , drop = FALSE]
    g <- g + ggplot2::geom_point(data = R, ggplot2::aes(x, rh, colour = series), shape = 1, size = o$pt * 0.2, stroke = lw * 0.5, alpha = 0.7, show.legend = FALSE)
  }
  g <- g + ggplot2::geom_point(data = pts, ggplot2::aes(x, mean, colour = series), size = o$pt * 0.3) +
    ggplot2::scale_colour_manual(values = P$cols, labels = P$labs, breaks = S, drop = FALSE) + ggplot2::scale_fill_manual(values = P$cols, guide = "none") +
    (if (isTRUE(o$log)) ggplot2::scale_x_log10(breaks = scales::breaks_log(6), labels = function(b) fida_num(b), expand = ggplot2::expansion(mult = 0.06))
     else ggplot2::scale_x_continuous(breaks = scales::breaks_extended(6), expand = ggplot2::expansion(mult = c(0.02, 0.05)))) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_extended(6), expand = ggplot2::expansion(mult = c(0, 0.06))) + ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = o$xlab, y = o$ylab, title = if (nzchar(o$title %||% "")) o$title) + fida_theme(o$pt, o$bold, lw)
  if (length(S) < 2) g <- g + ggplot2::theme(legend.position = "none") else g <- fida_legend(g, o$legend)
  g
}

# Like the lab's Prism figures when bold: heavy axes, bold numbers and titles.
fida_theme <- function(pt, bold = TRUE, lw = 0.6) {
  f <- if (isTRUE(bold)) "bold" else "plain"; ax <- if (isTRUE(bold)) max(0.45, lw * 0.75) else 0.35
  theme_cg_figure(pt) + ggplot2::theme(
    axis.text = ggplot2::element_text(colour = "black", size = pt, face = f),
    axis.title = ggplot2::element_text(colour = "black", size = pt + 1, face = f),
    axis.line = ggplot2::element_line(colour = "black", linewidth = ax, lineend = "square"),
    axis.ticks = ggplot2::element_line(colour = "black", linewidth = ax), axis.ticks.length = ggplot2::unit(pt * 0.4, "pt"),
    legend.key.width = ggplot2::unit(pt * 1.8, "pt"), legend.text = ggplot2::element_text(size = pt),
    plot.title = ggplot2::element_text(face = "bold", size = pt + 2), plot.margin = ggplot2::margin(pt * 0.6, pt * 1.2, pt * 0.4, pt * 0.4))
}
