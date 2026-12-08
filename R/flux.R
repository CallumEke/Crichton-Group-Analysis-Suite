################################################################################
#  flux.R  --  Proton conductance: reading the traces and calibrating them (no Shiny)
################################################################################
#
#  The assay: liposomes hold the dye SPQ, which brightens as protons enter. Valinomycin,
#  at 40 s, makes protons flow in; CCCP, at 100 s, lets the rest in. Every batch of
#  liposomes has two calibrations of its own:
#
#    proton     acid added in steps, with nigericin: turns fluorescence into [H+]
#    capacity   SPQ added in steps, after detergent: gives the liposomes' inside volume
#
#  What this file does is what the lab's Excel template does (IL_template.xlsx):
#    1/F falls in a straight line with [H+] (Stern-Volmer), so [H+] = (1/F - b) / a
#    inside volume = 500 uL / (2000 uM / (F at the start / F per uM of SPQ))
#  The rate itself is fitted in Prism, by hand: rate = K x (Top - Plateau).
#
#  Only the start of the proton calibration is straight. Once the buffer is used up, more
#  acid changes nothing. flux_use() leaves those steps out. Checked on 4 Dec 2026 against
#  the steps chosen by hand in 66 finished workbooks: the same ones in 61, and a slope
#  within 5% in 63.
#
################################################################################

FLUX_DEFAULTS <- list(acid_ul = 2, acid_mM = 1000, vol_ul = 500, spq_step = 1, spq_in = 2000, prot_ug = 20, prot_ul = 1400, lipo_ul = 75)

# ---- Files ------------------------------------------------------------------------------
# A fluorimeter CSV: the sample's name, then "Time (s),Intensity (a.u.)", then the readings.
# Several samples can sit side by side. -> a list of list(label, t, y)
flux_read <- function(path) {
  l <- readLines(path, warn = FALSE, encoding = "latin1"); l <- sub("^﻿|^ï»¿", "", iconv(l, "latin1", "UTF-8")); if (!length(l)) stop("it is empty")
  h <- grep("time", utils::head(l, 20), ignore.case = TRUE)[1]; sep <- if (any(grepl("\t", utils::head(l, 20)))) "\t" else if (!any(grepl(",", utils::head(l, 20))) && any(grepl(";", utils::head(l, 20)))) ";" else ","
  x <- strsplit(l, sep, fixed = TRUE); from <- if (is.na(h)) 1L else h + 1L; if (from > length(x)) stop("there are no readings in it")
  num <- function(k) suppressWarnings(as.numeric(vapply(x[from:length(x)], function(v) if (length(v) >= k) v[k] else NA_character_, ""))); n <- max(lengths(utils::head(x[from:length(x)], 50)))
  top <- if (!is.na(h) && h > 1) x[[h - 1]] else character(0); out <- list()
  for (k in seq(1, max(1, n - 1), by = 2)) { t <- num(k); y <- num(k + 1); ok <- is.finite(t) & is.finite(y); ok <- ok & cumsum(!ok & cumsum(ok) > 0) == 0         # the first run of numbers: notes may follow
    if (sum(ok) < 20) next; lab <- if (length(top) >= k) trimws(gsub('"', "", top[k])) else ""; out[[length(out) + 1]] <- list(label = if (is.na(lab)) "NA" else lab, t = t[ok], y = y[ok]) }
  if (!length(out)) stop("it isn't a fluorimeter trace (a column of times and one of intensities)")
  out
}
# What a file's name says: its batch, its number and its sample.
# "260904_HsUCP1_WT_Sample10_OA+ATP", "260915_WT_3_NA", "251007_IL68_1".
flux_name <- function(file) {
  b <- sub("[.][A-Za-z]+$", "", basename(file)); m <- regmatches(b, regexec("^(.*?)[ _-]*Sample ?([0-9]+)[ _-]*(.*)$", b, ignore.case = TRUE))[[1]]
  if (length(m)) return(list(batch = trimws(m[2]), num = as.integer(m[3]), label = trimws(m[4])))
  p <- strsplit(b, "[_ ]+")[[1]]; k <- which(grepl("^[0-9]{1,3}$", p) & seq_along(p) > 1)
  if (length(k)) { k <- max(k); return(list(batch = paste(p[seq_len(k - 1)], collapse = "_"), num = as.integer(p[k]), label = paste(p[-seq_len(k)], collapse = "_"))) }
  list(batch = if (length(p) > 1) paste(p[-length(p)], collapse = "_") else b, num = NA_integer_, label = p[length(p)])
}
# The date at the start of a batch's name, as yymmdd.
flux_date <- function(batch) { m <- regmatches(batch, regexpr("^[0-9]{6}", batch)); d <- if (length(m)) as.Date(m, "%y%m%d") else NA; if (length(d) && !is.na(d)) d else as.Date(NA) }

# ---- Steps in a calibration ----------------------------------------------------------------
# The light is blocked while something is added, so the steps are the stretches between.
flux_steps <- function(t, y) {
  none <- data.frame(from = numeric(0), to = numeric(0), F = numeric(0)); r <- rle(y >= 0.1 * max(y)); e <- cumsum(r$lengths); s <- e - r$lengths + 1L; k <- which(r$values); if (!length(k)) return(none)
  p <- data.frame(from = t[s[k]], to = t[e[k]], F = mapply(function(a, b) stats::median(y[a:b]), s[k], e[k])); p <- p[p$to - p$from >= 3.5, , drop = FALSE]; if (!nrow(p)) return(none)
  keep <- 1L; for (i in seq_len(nrow(p))[-1]) if (p$F[i] > 0.75 * p$F[keep[length(keep)]]) keep <- c(keep, i)         # not a moment with the light half blocked
  p <- p[keep, , drop = FALSE]; rownames(p) <- NULL; p
}
# "proton", "cap" or "sample": from the name if it says, else from the shape.
flux_kind <- function(name, t, y) {
  if (grepl("proton|\\bh\\+? ?cal", name, ignore.case = TRUE)) return("proton"); if (grepl("capac|cap ?_?cal|internal ?_?vol", name, ignore.case = TRUE)) return("cap")
  if (mean(y < 0.1 * max(y)) < 0.05) return("sample"); p <- flux_steps(t, y); if (nrow(p) < 3) "sample" else if (max(p$F) > 1.6 * p$F[1]) "cap" else "proton"
}

# ---- Calibrations -------------------------------------------------------------------------------
# Which steps of a proton calibration are on the straight part: up to the last one that
# still changed 1/F by at least 55% of a normal step.
flux_use <- function(F, f = 0.55) { n <- length(F); if (n < 3) return(rep(TRUE, n)); s <- -diff(1 / F); if (max(s) <= 0) return(seq_len(n) <= 2); r <- stats::median(s[s > 0.25 * max(s)]); seq_len(n) <= max(which(s >= f * r)) + 1L }
.flux_line <- function(x, y) { m <- stats::lm(y ~ x); s <- sum((y - mean(y))^2); list(a = unname(stats::coef(m)[2]), b = unname(stats::coef(m)[1]), r2 = if (length(x) > 2 && s > 0) 1 - sum(stats::resid(m)^2) / s else NA_real_) }
# p: flux_steps(); step: mM of H+ per addition; use: TRUE for the steps used.
flux_proton <- function(p, use, step) {
  h <- (seq_len(nrow(p)) - 1) * step; use <- rep_len(use, nrow(p)); if (sum(use) < 2) return(NULL); l <- .flux_line(h[use], 1 / p$F[use]); if (!is.finite(l$a) || l$a >= 0) return(NULL)
  c(l, list(h = h, F = p$F, use = use, n = sum(use), of = nrow(p), rise = 100 * -l$a * step * p$F[1]))          # rise: % change in 1/F per addition
}
flux_H <- function(y, cal) (1 / y - cal$b) / cal$a
flux_capacity <- function(p, use, set) {
  q <- (seq_len(nrow(p)) - 1) * set$spq_step; use <- rep_len(use, nrow(p)); if (sum(use) < 2) return(NULL); l <- .flux_line(q[use], p$F[use]); if (!is.finite(l$a) || l$a <= 0) return(NULL)
  um <- p$F[1] / l$a; c(l, list(q = q, F = p$F, use = use, n = sum(use), of = nrow(p), um = um, vol = set$vol_ul / (set$spq_in / um)))
}
# What to say about a calibration. The usual rise is that of 144 of the lab's workbooks:
# 5 to 6.9% per addition in four out of five of them.
flux_proton_notes <- function(cal) if (is.null(cal)) "No straight part found: choose the steps yourself" else c(
  if (cal$rise > 7.5) sprintf("Steeper than usual: each addition changed 1/F by %.1f%%, where most of the lab's calibrations give 5 to 7%%. If more acid went in than set here, the rates come out too low", cal$rise),
  if (cal$rise < 4) sprintf("Shallower than usual: each addition changed 1/F by %.1f%%, where most of the lab's calibrations give 5 to 7%%", cal$rise),
  if (cal$n < 4) sprintf("Only %d steps used: it went flat early", cal$n), if (is.finite(cal$r2) && cal$r2 < 0.98) sprintf("Not very straight (R² %.3f)", cal$r2))
flux_capacity_notes <- function(cal) if (is.null(cal)) "It doesn't rise: is this the capacity calibration?" else c(
  if (round(cal$vol, 2) < 0.6) "Inside volume below 0.6 µL, the least the lab's guide calls reasonable", if (is.finite(cal$r2) && cal$r2 < 0.99) sprintf("Not very straight (R² %.3f)", cal$r2))

# ---- Samples ------------------------------------------------------------------------------------------
# When something was added: the light is blocked for a moment. -> c(start, end), or NA
flux_dip <- function(t, y, at, w = 5) { i <- which(abs(t - at) < w); if (length(i) < 10) return(c(NA_real_, NA_real_)); b <- stats::runmed(y, 31); s <- stats::mad(diff(y)) / sqrt(2); j <- i[y[i] < b[i] - 6 * s]; if (length(j)) range(t[j]) else c(NA_real_, NA_real_) }
# A trace's level before the valinomycin, how far it rises in the 35 s before (by the median
# slope, so a bump doesn't count), and its level after CCCP. `tip`: what stands out, judged
# on 320 of the lab's traces. One in twenty starts high, and nearly all of those are
# already rising. mM: the H+ of one calibration step.
flux_levels <- function(t, h) { md <- function(a, b) { k <- t >= a & t <= b & is.finite(h); if (sum(k) > 4) stats::median(h[k]) else NA_real_ }; m <- vapply(seq(4, 34, by = 5), function(a) md(a, a + 5 - 1e-6), 0); x <- seq_along(m) * 5; s <- (outer(m, m, "-") / outer(x, x, "-"))[lower.tri(diag(7))]; c(start = md(28, 38.5), drift = 35 * stats::median(s, na.rm = TRUE), end = md(125, Inf)) }
flux_tips <- function(l, mM = 4) { k <- mM / 4; m <- stats::median(l[, "start"], na.rm = TRUE); e <- stats::median(l[, "end"], na.rm = TRUE); vapply(seq_len(nrow(l)), function(i) paste(c(if (isTRUE(l[i, "start"] > m + 4 * k)) "Starts high", if (isTRUE(l[i, "drift"] > 3 * k)) "Rising before the first addition", if (isTRUE(abs(l[i, "end"] - e) > 3 * k)) "Ends away from the others"), collapse = "; "), "") }
# Every trace on the times of the first one.
flux_table <- function(L) { t <- L[[1]]$t; data.frame(Time = t, stats::setNames(lapply(L, function(s) { i <- findInterval(t, (s$t[-1] + s$t[-length(s$t)]) / 2) + 1L; y <- s$y[i]; y[abs(s$t[i] - t) > 0.06] <- NA; y }), names(L)), check.names = FALSE) }
# One name each: the second "OA" becomes "OA (2)".
flux_names <- function(n) { k <- stats::ave(seq_along(n), n, FUN = seq_along); out <- ifelse(k > 1, sprintf("%s (%d)", n, k), n); while (anyDuplicated(out)) { d <- duplicated(out); out[d] <- paste0(out[d], "'") }; out }
