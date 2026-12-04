################################################################################
#  melt_fit.R  --  Splitting a CPM melt into its separate melts (no Shiny here)
################################################################################
#
#  Model
#    dF/dT(T) = baseline (a line, plus a little curvature) + sum of 1-3 melts
#    Each melt is the derivative of a sigmoid in fluorescence, put through the
#    RotorGene's own smoothing (the machine's dF/dT is the difference between
#    readings smoothed 1-3-4-3-1; checked against its raw fluorescence). A melt
#    has a Tm (temperature of fastest unfolding), a width at half height, a lean
#    (steeper after the peak than before it) and a size (its rise in signal).
#    "Share of melt signal" = a melt's size / the sizes of all protein melts.
#
#  Why the melts are held within limits
#    Two overlapping free peaks can trade position, width and height and fit
#    equally well with very different shares. Limits from the lab's own clear
#    two-melt samples stop that (108 wild-type and mutant UCP1 samples with GDP,
#    ATP or Woodward's reagent K, read on the RotorGene, 2025-26):
#      width   9 C at half height; leaning towards the hot side
#      unbound melt  52.0 C in a +ligand sample (90% of them 50-53 C), whether
#              the protein-only standard peaked at 48 or at 58 C
#    The unbound melt is therefore NOT pinned to the standard. It starts at 52,
#    and when two or more samples of a protein show two clear melts their own
#    position is used for that protein's other samples.
#
#  How many melts
#    A second melt must improve the fit clearly (MELT$gain), hold at least 5% of
#    the signal and sit at least 0.75 of a width from the first. When the fit
#    improves but the two would be closer than that, the sample is "broad": one
#    wide melt and two close ones can't be told apart, so one is reported.
#    Oleic acid samples (one melt) and nucleotide samples (two) set MELT$gain.
#
#  What it was tested on (3 Dec 2026)
#    750 mixtures of known make-up, built from the lab's own separate melts.
#    Typical error of the share (worst tenth): 13 (37) points with the melts 5 C
#    apart, 8 (24) at 7 C, 6 (21) at 9 C, 4 (10) at 12 C, 3 (8) at 16 C. The tool
#    this replaced was about 25 points out at every spacing.
#
#  Ranges
#    Each share and Tm comes with a 90% range: the fit is repeated with the
#    limits and the trace moved about within their uncertainty. On mixtures of
#    known composition made from real melts it was checked that the ranges hold
#    the true share about that often.
#
#  A share is a share of dye signal, not of protein: ligand can move between
#  molecules during the melt, and signal per molecule differs between states.
#
################################################################################

MELT <- list(
  Tu = 52, Tu_sd = 1.2,          # unbound melt: expected position and spread (C)
  near = 0.7,                    # the same once the protein's clear samples have been used
  width = 9, w_sd = 0.15,        # width at half height (C); spread on a log scale
  lean = 0.6, lean_sd = 0.3,
  sig = 0.04,                    # how closely a fit must follow the trace (share of its height)
  curve = 0.03,                  # how much the baseline may curve (share of the height)
  lo = 42, hi = 80,              # fitted range (C)
  dip = c(35, 44),               # or it starts at the lowest point between these, if that is earlier; NULL = always `lo`
  gain = 15, gain3 = 30, min_share = 0.05, min_share3 = 0.08, min_gap = 0.75, no_unbound = 25,
  dim = 0.005,                   # CPM dims by about 0.5% per degree
  draws = 60L, wave = 1.5, stray = 2.5, pad = 0.02   # ranges: how far the trace and the limits are moved
)

# ---- One melt on the machine's dF/dT grid -------------------------------------------
# dF/dT reading i uses fluorescence from 2 steps before to 3 steps after it.
.melt_kern <- local({ k <- c(1, 3, 4, 3, 1) / 12; c(-k[1], k[1] - k[2], k[2] - k[3], k[3] - k[4], k[4] - k[5], k[5]) })
.melt_half <- local({            # width at half height of a melt of unit slope, against its lean
  ln <- seq(-2.5, 2.5, 0.1); x <- seq(-40, 25, 0.01)
  h <- vapply(ln, function(l) { nu <- exp(l); d <- exp(-x) * (1 + nu * exp(-x))^(-1 / nu - 1); diff(range(x[d > max(d) / 2])) }, 0)
  stats::splinefun(ln, h)
})
# The grid: temperatures of the dF/dT readings (evenly spaced).
melt_grid <- function(temp) {
  n <- length(temp); if (n < 12) stop("The melt has fewer than 12 temperature readings.")
  h <- stats::median(diff(temp))
  if (!is.finite(h) || h <= 0 || max(abs(diff(temp) - h)) > 0.25 * h) stop("The temperature readings aren't evenly spaced.")
  list(T = temp, h = h, x = temp[1] + h * (-2.5 + seq_len(n + 5) - 1), idx = outer(seq_len(n), 0:5, `+`), n = n)
}
# A melt of size 1. `ln`: lean (0 = symmetric, above 0 = steeper after the peak).
melt_curve <- function(g, Tm, fw, ln = 0, dim = MELT$dim) {
  nu <- exp(ln); w <- fw / .melt_half(ln)
  s <- (1 + nu * exp(pmin(-(g$x - Tm) / w, 500)))^(-1 / nu) * exp(-dim * (g$x - 50))
  drop(matrix(s[g$idx], g$n) %*% .melt_kern) / g$h
}

# Least squares with the last `p` coefficients kept at or above 0.
.melt_nnls <- function(X, y, p) {
  K <- ncol(X); m <- .lm.fit(X, y); b <- m$coefficients
  if (all(b[(K - p + 1):K] >= 0)) return(list(b = b, r = as.vector(m$residuals)))
  best <- NULL
  for (s in 0:(2^p - 2)) {
    on <- c(seq_len(K - p), K - p + which(bitwAnd(s, 2^(0:(p - 1))) > 0)); m <- .lm.fit(X[, on, drop = FALSE], y)
    b <- numeric(K); b[on] <- m$coefficients; if (any(b[(K - p + 1):K] < 0)) next
    v <- sum(m$residuals^2); if (is.null(best) || v < best$v) best <- list(b = b, r = as.vector(m$residuals), v = v)
  }
  best
}

# ---- Fitting -------------------------------------------------------------------------
# y: dF/dT; k: which readings to use; h: height of the trace. mu, sd: N x 3
# (Tm, log width, lean): what is expected and how far it may stray. Levenberg-
# Marquardt on the N x 3 values; sizes and baseline are solved at each step.
.melt_fit <- function(g, y, k, h, mu, sd, start = mu, cfg = MELT, maxit = 40L, tol = 1e-4) {
  N <- nrow(mu); tc <- (g$T[k] - 61) / 19; sigma <- cfg$sig * h; nk <- length(tc); ym <- c(y[k], 0)
  B <- rbind(cbind(1, tc, tc^2), c(0, 0, sigma / (cfg$curve * h)))        # last row: the curvature's own limit
  col <- function(v) c(melt_curve(g, v[1], exp(v[2]), v[3], cfg$dim)[k], 0)
  solve_for <- function(q, M) { m <- .melt_nnls(cbind(B, M), ym, N); list(r = c(m$r / sigma, (q - mu) / sd), b = m$b, e = m$r[seq_len(nk)]) }
  lim <- function(q) { q[, 1] <- pmin(pmax(q[, 1], cfg$lo - 2), cfg$hi + 2); q[, 2] <- pmin(pmax(q[, 2], log(3.5)), log(30)); q[, 3] <- pmin(pmax(q[, 3], -2.4), 2.4); q }
  q <- lim(start); M <- vapply(seq_len(N), function(i) col(q[i, ]), ym); cur <- solve_for(q, M); v <- sum(cur$r^2); lam <- 1e-2
  step <- c(0.05, 0.02, 0.05); most <- rep(c(3, 0.5, 1), each = N)
  for (it in seq_len(maxit)) {
    J <- vapply(seq_len(3 * N), function(i) { a <- ((i - 1) %% N) + 1; b <- ((i - 1) %/% N) + 1; p <- q; p[a, b] <- p[a, b] + step[b]
      Mp <- M; Mp[, a] <- col(p[a, ]); (solve_for(p, Mp)$r - cur$r) / step[b] }, cur$r)
    A <- crossprod(J); gr <- crossprod(J, cur$r); ok <- FALSE
    for (try in 1:8) {
      st <- tryCatch(-solve(A + lam * diag(diag(A) + 1e-9, 3 * N), gr), error = function(e) NULL)
      if (!is.null(st)) {
        p <- lim(q + pmin(pmax(as.vector(st), -most), most)); Mn <- vapply(seq_len(N), function(i) col(p[i, ]), ym)
        nw <- solve_for(p, Mn); vn <- sum(nw$r^2); if (vn < v) { ok <- TRUE; break }
      }
      lam <- lam * 5
    }
    if (!ok) break
    dv <- v - vn; q <- p; M <- Mn; cur <- nw; v <- vn; lam <- max(lam / 5, 1e-6); if (dv < tol * (1 + v)) break
  }
  list(Q = q, a = cur$b[3 + seq_len(N)], base = cur$b[1:3], v = v, rms = sqrt(mean(cur$e^2)), h = h, mu = mu, sd = sd)
}

# What the fit draws: baseline and each melt over the whole grid.
melt_parts <- function(g, f, cfg = MELT) {
  tc <- (g$T - 61) / 19
  list(base = f$base[1] + f$base[2] * tc + f$base[3] * tc^2,
       melts = vapply(seq_len(nrow(f$Q)), function(i) f$a[i] * melt_curve(g, f$Q[i, 1], exp(f$Q[i, 2]), f$Q[i, 3], cfg$dim), numeric(g$n)))
}

.melt_keep <- function(g, cfg) { k <- which(g$T >= cfg$lo & g$T <= cfg$hi); if (length(k) < 12) stop("The fitted range holds fewer than 12 readings."); k }
.melt_height <- function(y) max(y) - stats::median(y)
# Just before the melt most traces dip. Starting there shows the fit where the
# baseline is; starting later lets it run far below the trace.
melt_cold_end <- function(g, y, cfg = MELT) {
  if (is.null(cfg$dip)) return(cfg$lo)
  s <- as.vector(stats::filter(y, rep(1, 3) / 3)); k <- which(g$T >= cfg$dip[1] & g$T <= cfg$dip[2] & is.finite(s))
  if (length(k)) min(cfg$lo, g$T[k][which.min(s[k])]) else cfg$lo
}
# Some traces climb at the hot end and are still climbing when the range stops.
# That isn't a melt (its top isn't there to fit), so the sample's range ends at the
# valley before the climb. Returns the upper limit to use.
melt_hot_end <- function(g, y, cfg = MELT) {
  k <- .melt_keep(g, cfg); n <- length(k); v <- y[k]; s <- stats::filter(v, rep(1, 3) / 3); s[is.na(s)] <- v[is.na(s)]; s <- as.vector(s); h <- .melt_height(v)
  top <- which(diff(sign(diff(s))) < 0) + 1; top <- top[top <= n - 2]                            # tops inside the range
  top <- top[vapply(top, function(i) s[i] - min(s[i:n]) > 0.1 * h && s[i] - min(s[1:i]) > 0.1 * h, TRUE)]; if (!length(top)) return(cfg$hi)
  i <- max(top); j <- i - 1 + which.min(s[i:n])
  if (j < n - 2 && which.max(s[j:n]) >= n - j - 1 && s[n] - s[j] > 0.12 * h && g$T[k][j] > cfg$lo + 15) min(cfg$hi, g$T[k][j] + g$h) else cfg$hi
}

# One sample with N melts. `Tu`, `Tu_sd`: where the unbound melt is expected.
# `lig`: a ligand-only melt (Tm, log width) that becomes the last melt.
# `prev`: an earlier fit to start from.
.melt_fit_n <- function(g, y, N, cfg = MELT, Tu = cfg$Tu, Tu_sd = cfg$Tu_sd, lig = NULL, prev = NULL, guess = NULL) {
  k <- .melt_keep(g, cfg); h <- .melt_height(y[k]); if (!is.finite(h) || h <= 0) return(NULL)
  w <- log(cfg$width); pk <- g$T[k][which.max(y[k])]; mid <- (cfg$lo + cfg$hi) / 2; nl <- if (is.null(lig)) 0L else 1L
  free <- N - nl                                                              # melts other than the ligand's own
  mu <- cbind(c(if (free == 1) mid else c(Tu, rep(Tu + 10, free - 1)), if (nl) lig[1]), w, cfg$lean)
  sd <- cbind(c(if (free == 1) 20 else c(Tu_sd, rep(8, free - 1)), if (nl) 1.5), cfg$w_sd, cfg$lean_sd)
  if (free == 3) mu[3, 1] <- Tu + 16
  if (nl) { mu[N, 2] <- lig[2]; sd[N, 2] <- 0.1 }
  inside <- function(t) t > cfg$lo + 1 & t < cfg$hi - 1
  st <- if (!is.null(guess)) list(guess)
    else if (free == 1) as.list(unique(c(pk, Tu, pk - 4, pk + 4, if (nl) Tu + 8)))
    else if (free == 2) lapply(unique(round(c(pk, pk + 5, Tu + 5, Tu + 12))), function(u) c(Tu, u))
    else { p <- if (is.null(prev)) c(Tu, pk) else prev$Q[seq_len(2), 1]; lapply(setdiff(seq(46, 76, 5), round(p)), function(u) c(p[1], sort(c(p[2], u)))) }
  best <- NULL
  for (s in st) {
    if (!all(inside(s)) || (length(s) > 1 && any(diff(s) < 2))) next
    f <- .melt_fit(g, y, k, h, mu, sd, cbind(c(s, if (nl) lig[1]), mu[, 2], mu[, 3]), cfg); if (is.null(best) || f$v < best$v) best <- f
  }
  if (is.null(best)) best <- .melt_fit(g, y, k, h, mu, sd, mu, cfg)
  # Nearly all of the protein may have shifted: two melts with none at the unbound
  # position. It has to fit clearly better, since it has more freedom.
  if (free == 2 && is.null(guess)) {
    mu[1, 1] <- Tu + 10; sd[1, 1] <- 8
    for (s in list(c(pk - 9, pk), c(pk, pk + 9))) if (all(inside(s))) {
      f <- .melt_fit(g, y, k, h, mu, sd, cbind(c(s, if (nl) lig[1]), mu[, 2], mu[, 3]), cfg)
      if (f$v + cfg$no_unbound < best$v) best <- f
    }
  }
  # Protein melts in order of temperature, the ligand's own melt last.
  o <- c(order(best$Q[seq_len(free), 1]), if (nl) N); for (m in c("Q", "mu", "sd")) best[[m]] <- best[[m]][o, , drop = FALSE]
  best$a <- best$a[o]; best$lig <- nl > 0
  d <- abs(best$Q[seq_len(free), 1] - Tu); best$ub <- if (free > 1 && min(d) < 3) which.min(d) else NA_integer_   # which melt is the unbound one
  best
}

.melt_share <- function(f) { n <- length(f$a) - isTRUE(f$lig); a <- f$a[seq_len(n)]; c(if (sum(a) > 0) a / sum(a) else rep(NA_real_, n), if (isTRUE(f$lig)) NA_real_) }
# Is the last of the added melts real, and far enough from its neighbour?
.melt_accept <- function(simple, f, cfg, gain = cfg$gain, least = cfg$min_share) {
  n <- nrow(f$Q); o <- order(f$Q[, 1]); t <- f$Q[o, 1]; wd <- exp(f$Q[o, 2]); gap <- diff(t) / ((wd[-1] + wd[-n]) / 2)
  a <- f$a / sum(f$a); better <- simple$v - f$v >= gain && min(a) >= least
  if (!better) "no" else if (any(gap < cfg$min_gap)) "close" else "yes"
}

# One sample: 1, 2 and (if allowed) 3 melts, and the number that holds up.
# `n`: "auto" or a number set by the user. `most`: the most to consider. The
# result's `lo` and `hi` are the range used (see melt_cold_end, melt_hot_end).
melt_sample <- function(g, y, n = "auto", most = 3L, cfg = MELT, Tu = cfg$Tu, Tu_sd = cfg$Tu_sd, lig = NULL) {
  lo <- melt_cold_end(g, y, cfg); cfg$hi <- melt_hot_end(g, y, cfg); cfg$lo <- lo; f <- .melt_number(g, y, n, most, cfg, Tu, Tu_sd, lig)
  if (!is.null(f)) { f$lo <- cfg$lo; f$hi <- cfg$hi }
  f
}
.melt_number <- function(g, y, n, most, cfg, Tu, Tu_sd, lig) {
  if (!is.null(lig) && lig[1] > cfg$hi - 2) lig <- NULL            # the ligand's melt is outside the range
  nl <- as.integer(!is.null(lig)); if (!identical(n, "auto")) {
    n <- as.integer(n); f <- .melt_fit_n(g, y, n + nl, cfg, Tu, Tu_sd, lig, prev = if (n == 3) .melt_fit_n(g, y, 2L, cfg, Tu, Tu_sd, NULL))
    return(if (is.null(f)) NULL else c(f, list(n = n, verdict = "set", gain = NA_real_)))
  }
  f <- .melt_fit_n(g, y, 1L + nl, cfg, Tu, Tu_sd, lig); if (is.null(f)) return(NULL)
  n <- 1L; verdict <- "one"; gain <- NA_real_; two <- NULL
  if (most >= 2) {
    two <- .melt_fit_n(g, y, 2L + nl, cfg, Tu, Tu_sd, lig); a <- .melt_accept(f, two, cfg); gain <- f$v - two$v
    if (a == "yes") { f <- two; n <- 2L; verdict <- "two" } else if (a == "close") verdict <- "broad"
  }
  if (most >= 3 && n == 2L) {
    tri <- .melt_fit_n(g, y, 3L + nl, cfg, Tu, Tu_sd, lig, prev = f); if (.melt_accept(f, tri, cfg, cfg$gain3, cfg$min_share3) == "yes") { gain <- f$v - tri$v; f <- tri; n <- 3L; verdict <- "three" }
  }
  c(f, list(n = n, verdict = verdict, gain = gain))
}

# Ranges: refit with the trace and the limits moved about. Returns draws x melts
# matrices of Tm and share. The slope of the fit is worked out once at the best
# fit, and at any other split that fits nearly as well, and reused for every draw.
# Uses its own random numbers and puts R's back.
melt_range <- function(g, y, f, cfg = MELT, draws = cfg$draws) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
  cfg$lo <- f$lo %||% cfg$lo; cfg$hi <- f$hi %||% cfg$hi; set.seed(1); k <- .melt_keep(g, cfg); N <- nrow(f$Q); nk <- length(k); Tm <- share <- matrix(NA_real_, draws, N)
  sigma <- cfg$sig * f$h; tc <- (g$T[k] - 61) / 19; B <- rbind(cbind(1, tc, tc^2), c(0, 0, sigma / (cfg$curve * f$h)))
  ev <- function(q, ym, mu) {
    M <- vapply(seq_len(N), function(i) c(melt_curve(g, q[i, 1], exp(q[i, 2]), q[i, 3], cfg$dim)[k], 0), ym); m <- .melt_nnls(cbind(B, M), ym, N)
    r <- c(m$r / sigma, (q - mu) / f$sd); list(r = r, v = sum(r^2), a = m$b[3 + seq_len(N)])
  }
  nf <- N - isTRUE(f$lig); byT <- function(q) c(order(q[seq_len(nf), 1]), if (nf < N) N)      # two melts that swap places are the same split
  # Other splits that fit almost as well as the best one.
  Q <- list(f$Q)
  if (N > 1) for (j in seq_len(N)) for (d in c(-4, 4)) {
    s <- f$Q; s[j, 1] <- s[j, 1] + d; p <- .melt_fit(g, y, k, f$h, f$mu, f$sd, s, cfg, maxit = 25L)
    if (p$v < f$v + 12 && all(vapply(Q, function(q) max(abs((q[byT(q), ] - p$Q[byT(p$Q), ])[, 1:2] / rep(c(1, 0.2), each = N))) > 1, TRUE))) Q[[length(Q) + 1]] <- p$Q
  }
  y0 <- c(y[k], 0); st <- rep(c(0.05, 0.02, 0.05), each = N)
  G <- lapply(Q, function(q) { b <- ev(q, y0, f$mu); J <- vapply(seq_len(3 * N), function(i) { p <- q; p[i] <- p[i] + st[i]; (ev(p, y0, f$mu)$r - b$r) / st[i] }, b$r)
    A <- crossprod(J); tryCatch(solve(A + 1e-4 * diag(diag(A) + 1e-9, 3 * N), t(J)), error = function(e) NULL) })
  lim <- function(q) { q[, 1] <- pmin(pmax(q[, 1], cfg$lo - 2), cfg$hi + 2); q[, 2] <- pmin(pmax(q[, 2], log(3.5)), log(30)); q[, 3] <- pmin(pmax(q[, 3], -2.4), 2.4); q }
  # Baselines that curve and the machine's smoothing leave errors that run over
  # several readings, so the trace is moved in smooth waves.
  wave <- function() { z <- stats::filter(stats::rnorm(nk + 8), rep(1, 5) / sqrt(5), sides = 2); z[!is.na(z)][seq_len(nk)] }
  free <- col(f$mu) == 1 & f$sd[, 1] > 5                    # melts with no expected position
  for (d in seq_len(draws)) {
    ym <- c(y[k] + sigma * cfg$wave * wave(), 0); mu <- f$mu + matrix(stats::rnorm(3 * N), N) * f$sd * cfg$stray * !free; best <- NULL
    for (i in seq_along(Q)) if (!is.null(G[[i]])) {
      q <- Q[[i]]; cur <- ev(q, ym, mu); sc <- 1
      for (it in 1:8) { p <- lim(q - sc * as.vector(G[[i]] %*% cur$r)); n <- ev(p, ym, mu); if (n$v < cur$v) { gain <- cur$v - n$v; q <- p; cur <- n; if (gain < 0.01 * (1 + cur$v)) break } else { sc <- sc / 3; if (sc < 0.1) break } }
      if (is.null(best) || cur$v < best$v) best <- list(v = cur$v, Q = q, a = cur$a)
    }
    if (!is.null(best)) { o <- byT(best$Q); best$lig <- f$lig; best$a <- best$a[o]; Tm[d, ] <- best$Q[o, 1]; share[d, ] <- .melt_share(best) }
  }
  list(Tm = Tm, share = share)
}
# 90% range of each melt's share and Tm, always holding the fitted value.
melt_limits <- function(f, R, cfg = MELT) {
  q <- function(m, p) apply(m, 2, function(v) if (all(is.na(v))) NA_real_ else unname(stats::quantile(v, p, na.rm = TRUE)))
  s <- .melt_share(f); one <- f$n == 1L
  data.frame(share = s, share_lo = if (one) NA_real_ else pmax(0, pmin(s, q(R$share, .05)) - cfg$pad), share_hi = if (one) NA_real_ else pmin(1, pmax(s, q(R$share, .95)) + cfg$pad),
             Tm = f$Q[, 1], Tm_lo = pmin(f$Q[, 1], q(R$Tm, .05)), Tm_hi = pmax(f$Q[, 1], q(R$Tm, .95)), width = exp(f$Q[, 2]), size = f$a)
}

# ---- A whole protein: the samples that share a standard ---------------------------------
# S: one list(g, y, n, lig) per sample (grid, dF/dT, "auto" or a number of melts,
# ligand-only melt or NULL), from one run or several. Returns the fits and the
# unbound position used. Two passes: the samples with two clear melts say where
# this protein's unbound melt is, then every sample is fitted with that.
# `fit`: a stand-in for the plain fit, so a caller can remember earlier ones.
melt_group <- function(S, most = 3L, cfg = MELT, fit = NULL) {
  if (is.null(fit)) fit <- function(s, Tu, sd) melt_sample(s$g, s$y, s$n, most, cfg, Tu, sd, s$lig)
  one <- function(Tu, sd) lapply(S, function(s) tryCatch(fit(s, Tu, sd), error = function(e) { message("[melt_fit] ", conditionMessage(e)); NULL }))
  Tu <- cfg$Tu; sd <- cfg$Tu_sd; F <- one(Tu, sd)
  lo <- vapply(F, function(f) {
    if (is.null(f) || f$n < 2 || !identical(f$ub, 1L) || f$rms > 0.04 * f$h) return(NA_real_)
    s <- .melt_share(f); if (f$Q[2, 1] - f$Q[1, 1] > 8 && s[1] > 0.05 && s[1] < 0.95) f$Q[1, 1] else NA_real_ }, 0)
  nc <- sum(is.finite(lo))
  if (nc >= 2) { Tu <- (stats::median(lo, na.rm = TRUE) * nc + cfg$Tu * 0.3) / (nc + 0.3); sd <- min(sd, cfg$near); F <- one(Tu, sd) }
  list(fits = F, Tu = Tu, Tu_sd = sd, clear = nc)
}
