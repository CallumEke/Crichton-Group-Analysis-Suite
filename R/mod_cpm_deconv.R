################################################################################
#  mod_cpm_deconv.R  --  CPM Peak Deconvolution (Shiny module)
################################################################################
#
#  Sibling of mod_cpm.R (CPM Peak Picker). The peak picker reports one Tm per
#  trace, which is misleading when the dF/dT curve is a split peak or carries
#  a shoulder - i.e. when the sample is a mixture of populations that melt at
#  different temperatures (apo vs ligand-bound, monomer vs complex, ...).
#
#  This tool models the dF/dT trace over a fit range as
#
#      dF/dT(T) = baseline(T) + sum_k  peak_k(T; Tm_k, height_k, width_k)
#
#  and reports, for each component k:
#      Tm_k            - the component's peak position
#      population_k    - area_k / sum(area)  (see the caveat below)
#      FWHM_k, height  - shape descriptors
#  each with a standard error from the fit.
#
#  Peak shapes
#    "twostate"  derivative of a logistic: h * sech^2((T - Tm) / 2w). This is
#                the dF/dT of a two-state sigmoidal melt and the default.
#    "gaussian"  h * exp(-(T - Tm)^2 / 2w^2). Empirical; useful when peaks
#                are broadened by heterogeneity.
#
#  Choosing the number of peaks
#    Two conditions, both required for an extra peak:
#      1. It improves AICc by at least .DCV_DELTA_AICC (10 - "essentially no
#         support" for the simpler model, in Burnham & Anderson's terms), and
#         every component of the larger fit is non-degenerate.
#      2. The number of peaks does not exceed the number of distinct minima
#         in the smoothed second derivative. A real extra population leaves a
#         curvature signature even when it only shows as a shoulder.
#    Condition 2 is what makes this trustworthy. On simulated traces, AICc
#    alone split a genuinely single peak into two or three in most runs -
#    the RotorGene derivative is smoothed, so residuals are correlated and an
#    iid criterion over-rewards extra terms, and any mismatch between the true
#    peak shape and the model looks like "another peak". With the curvature
#    cap, single peaks, shape mismatches, shoulders, resolved pairs and
#    three-peak traces were all identified correctly. The one case it misses
#    by design is two near-equal peaks closer than about half their width:
#    those leave one curvature minimum, nothing in the trace distinguishes
#    them from a single broad population, and the tool reports one. The
#    "fixed" mode overrides this when there is outside reason to expect two.
#
#  Population caveat
#    The area fraction equals the population fraction ONLY if every
#    population gives the same total fluorescence change on unfolding. CPM
#    reports buried cysteines becoming exposed; a complex, a different
#    conformation or a bound partner can expose a different number. Treat
#    the percentages as an area-based proxy unless that is known to hold.
#
#  Packages: shiny, ggplot2, patchwork, gridExtra (all already in global.R).
#  All helpers are prefixed .dcv_ so this file cannot collide with mod_cpm.R.
#
################################################################################


# -- Constants -----------------------------------------------------------------

.DCV_DELTA_AICC  <- 10     # AICc gain required to accept one more peak
.DCV_MIN_POP     <- 0.02   # a component below 2% of the area is degenerate
.DCV_MINOR_POP   <- 0.05   # below 5% is flagged as possibly noise
.DCV_SE_TM_FLAG  <- 1.0    # Tm SE above this (deg C) is flagged
.DCV_SE_POP_FLAG <- 0.10   # population SE above 10 points is flagged
.DCV_CURV_FRAC   <- 0.15   # a curvature minimum counts if >= 15% as deep as the deepest

# Okabe-Ito: distinguishable for common colour-vision deficiencies, and
# legible on both the dark screen theme and the white export.
.DCV_COLOURS <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00")

.DCV_SHAPES <- c("Two-state (logistic derivative)" = "twostate",
                 "Gaussian"                        = "gaussian")


# -- Peak shapes -------------------------------------------------------------

.dcv_peak <- function(T, Tm, h, w, shape) {
  z <- (T - Tm) / w
  if (identical(shape, "gaussian")) h * exp(-0.5 * z^2)
  else h / cosh(z / 2)^2          # sech^2; cosh overflow -> 1/Inf = 0, fine
}

# Analytic area and FWHM for each shape (w is the width parameter).
.dcv_area <- function(h, w, shape) {
  if (identical(shape, "gaussian")) h * w * sqrt(2 * pi) else 4 * h * w
}
.dcv_fwhm <- function(w, shape) {
  if (identical(shape, "gaussian")) 2 * sqrt(2 * log(2)) * w
  else 4 * acosh(sqrt(2)) * w
}


# -- Model -----------------------------------------------------------------------
# Parameter vector layout: Tm_1..N, h_1..N, w_1..N, then baseline terms
# (none / b0 / b0,b1). The slope is taken about the fit-range centre Tc so the
# intercept and slope are not strongly correlated.

.dcv_n_base <- function(baseline) switch(baseline, none = 0L, constant = 1L, linear = 2L, 1L)

.dcv_unpack <- function(par, N, baseline) {
  nb <- .dcv_n_base(baseline)
  list(Tm = par[seq_len(N)],
       h  = par[N + seq_len(N)],
       w  = par[2 * N + seq_len(N)],
       b0 = if (nb >= 1) par[3 * N + 1] else 0,
       b1 = if (nb >= 2) par[3 * N + 2] else 0)
}

.dcv_baseline_curve <- function(T, p, Tc) p$b0 + p$b1 * (T - Tc)

.dcv_components <- function(T, p, shape) {
  vapply(seq_along(p$Tm), function(k) .dcv_peak(T, p$Tm[k], p$h[k], p$w[k], shape),
         numeric(length(T)))
}

.dcv_predict <- function(par, T, N, shape, baseline, Tc) {
  p <- .dcv_unpack(par, N, baseline)
  comp <- .dcv_components(T, p, shape)
  if (!is.matrix(comp)) comp <- matrix(comp, ncol = N)
  .dcv_baseline_curve(T, p, Tc) + rowSums(comp)
}

# Population fractions as a function of the parameters (for the delta method).
.dcv_pops <- function(par, N, baseline, shape) {
  p <- .dcv_unpack(par, N, baseline)
  a <- .dcv_area(p$h, p$w, shape)
  if (sum(a) <= 0) return(rep(NA_real_, N))
  a / sum(a)
}


# -- Pre-processing --------------------------------------------------------------

# Gaussian-kernel smoother on a possibly irregular grid.
.dcv_smooth <- function(T, y, sigma) {
  if (!is.finite(sigma) || sigma <= 0) return(y)
  vapply(seq_along(T), function(i) {
    wt <- exp(-0.5 * ((T - T[i]) / sigma)^2)
    sum(wt * y) / sum(wt)
  }, numeric(1))
}

# Candidate peak centres: local minima of the smoothed second derivative.
# A shoulder that never forms its own maximum still produces a minimum in
# d2y/dT2, which is why this - not peak-finding on y itself - is the standard
# way to seed deconvolution. Returned strongest (most negative curvature)
# first, keeping only points where the smoothed signal is meaningfully
# positive.
.dcv_candidates <- function(T, y, sigma = 1.5, min_frac = 0.10,
                            depth_frac = .DCV_CURV_FRAC) {
  n <- length(T)
  if (n < 7) return(numeric(0))
  ys <- .dcv_smooth(T, y, sigma)
  d1 <- diff(ys) / diff(T); Tm1 <- (T[-1] + T[-n]) / 2
  d2 <- diff(d1) / diff(Tm1); T2 <- T[2:(n - 1)]
  y2 <- ys[2:(n - 1)]
  m  <- length(d2)
  is_min <- c(FALSE, d2[2:(m - 1)] < d2[1:(m - 2)] & d2[2:(m - 1)] <= d2[3:m], FALSE)
  keep <- which(is_min & d2 < 0 & y2 > min_frac * max(ys))
  if (!length(keep)) return(numeric(0))
  # Shallow wiggles in the curvature are noise, not shoulders.
  keep <- keep[d2[keep] <= depth_frac * min(d2[keep])]
  T2[keep][order(d2[keep])]
}

# Automatic fit range: walk out from the global maximum of the smoothed trace
# to the first valley on each side - where the transition meets the baseline.
# Thresholding relative to zero (the first version) cut the flat region off:
# CPM dF/dT usually sits well below zero either side of the melt (the dye's
# fluorescence drifts with temperature), so nothing pinned the baseline and
# broad peaks absorbed the difference, inflating their population. Stopping
# at the valley keeps the baseline in and the post-melt dip out.
.dcv_auto_range <- function(T, y, sigma = 1.5) {
  ys <- .dcv_smooth(T, y, sigma)
  i0 <- which.max(ys); n <- length(ys)
  lo <- i0; while (lo > 1 && ys[lo - 1] < ys[lo]) lo <- lo - 1
  hi <- i0; while (hi < n && ys[hi + 1] < ys[hi]) hi <- hi + 1
  c(lo = T[lo], hi = T[hi])
}

# Positive-going peaks are expected. If the trace is dominated by a negative
# excursion (an exported -dF/dT, or the opposite dye convention), flip it.
.dcv_orient <- function(y) {
  if (abs(min(y, na.rm = TRUE)) > 1.5 * max(y, na.rm = TRUE)) -1 else 1
}


# -- Fitting -----------------------------------------------------------------------

# Starting points for an N-component fit. Several independent starts guard
# against the fit settling in a local minimum - the usual failure of
# multi-peak least squares.
.dcv_starts <- function(T, y, N, shape, baseline, cand, guesses = NULL, n_random = 6) {
  lo <- min(T); hi <- max(T); rng <- hi - lo
  ys <- .dcv_smooth(T, y, 1)
  ymax <- max(ys)
  fw0 <- max(rng / (2.5 * N), 1.5)                   # starting FWHM
  w0  <- fw0 / .dcv_fwhm(1, shape)
  b0  <- mean(c(utils::head(ys, 2), utils::tail(ys, 2)))
  b1  <- (utils::tail(ys, 1) - ys[1]) / max(rng, 1e-6)
  nb  <- .dcv_n_base(baseline)
  base <- c(b0, b1)[seq_len(nb)]

  mk <- function(tms) {
    tms <- sort(pmin(pmax(tms, lo), hi))
    hs  <- pmax(stats::approx(T, ys, tms, rule = 2)$y - b0, 0.1 * ymax) * 0.8
    c(tms, hs, rep(w0, N), base)
  }

  out <- list()
  if (length(guesses) == N) out[[length(out) + 1]] <- mk(guesses)
  if (length(cand) >= N) out[[length(out) + 1]] <- mk(cand[seq_len(N)])
  if (length(cand) > 0 && length(cand) < N) {
    extra <- seq(lo + rng * 0.2, hi - rng * 0.2, length.out = N - length(cand))
    out[[length(out) + 1]] <- mk(c(cand, extra))
  }
  # Quantiles of the cumulative positive area: spreads components over the
  # signal in proportion to where the signal actually is.
  pos <- pmax(ys - min(ys), 0); cs <- cumsum(pos) / sum(pos)
  qs  <- (seq_len(N) - 0.5) / N
  out[[length(out) + 1]] <- mk(stats::approx(cs, T, qs, ties = mean, rule = 2)$y)

  # Random starts inside the bulk of the signal, from a fixed private stream
  # so results are reproducible and the global RNG is left untouched.
  bulk <- T[ys > 0.2 * ymax]
  if (length(bulk) < 2) bulk <- T
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  set.seed(4242 + N)
  for (r in seq_len(n_random)) out[[length(out) + 1]] <- mk(stats::runif(N, min(bulk), max(bulk)))
  if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv())
  out
}

# Numerical Jacobian of the model w.r.t. the parameters (central differences).
.dcv_jacobian <- function(par, T, N, shape, baseline, Tc) {
  vapply(seq_along(par), function(j) {
    h  <- 1e-5 * max(abs(par[j]), 1e-3)
    pp <- par; pm <- par; pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    (.dcv_predict(pp, T, N, shape, baseline, Tc) -
       .dcv_predict(pm, T, N, shape, baseline, Tc)) / (2 * h)
  }, numeric(length(T)))
}

#' Fit exactly N components to (T, y). Returns NULL if no start converged.
.dcv_fit_n <- function(T, y, N, shape = "twostate", baseline = "constant",
                       cand = numeric(0), guesses = NULL) {
  n <- length(T); nb <- .dcv_n_base(baseline); k <- 3 * N + nb
  if (n <= k + 1) return(NULL)
  lo <- min(T); hi <- max(T); Tc <- (lo + hi) / 2
  dT   <- stats::median(diff(T))
  ymax <- max(abs(y))
  wmin <- max(0.5 * dT, 0.25) / .dcv_fwhm(1, shape) * 2      # FWHM >= ~1 grid step
  wmax <- (hi - lo) / .dcv_fwhm(1, shape)                     # FWHM <= fit range

  lower <- c(rep(lo, N), rep(0, N),         rep(wmin, N), c(-ymax, -ymax)[seq_len(nb)])
  upper <- c(rep(hi, N), rep(3 * ymax, N),  rep(wmax, N), c( ymax,  ymax)[seq_len(nb)])
  scale <- c(rep(max(hi - lo, 1) / 10, N), rep(max(ymax, 1e-6), N),
             rep(1, N), c(max(ymax, 1e-6), max(ymax, 1e-6) / 10)[seq_len(nb)])

  sse <- function(par) {
    r <- y - .dcv_predict(par, T, N, shape, baseline, Tc)
    s <- sum(r^2); if (is.finite(s)) s else 1e300
  }

  best <- NULL
  for (st in .dcv_starts(T, y, N, shape, baseline, cand, guesses)) {
    st <- pmin(pmax(st, lower), upper)
    o <- tryCatch(stats::optim(st, sse, method = "L-BFGS-B", lower = lower, upper = upper,
                               control = list(maxit = 3000, parscale = scale, factr = 1e5)),
                  error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(NULL)

  # Sort components by Tm so peak 1 is always the lowest-melting one.
  par <- best$par
  ord <- order(par[seq_len(N)])
  idx <- c(ord, N + ord, 2 * N + ord)
  par[seq_len(3 * N)] <- par[idx]
  lower[seq_len(3 * N)] <- lower[idx]; upper[seq_len(3 * N)] <- upper[idx]

  fitted <- .dcv_predict(par, T, N, shape, baseline, Tc)
  res    <- y - fitted
  SSE    <- sum(res^2)
  df     <- n - k
  s2     <- SSE / df

  # Standard errors: cov = s^2 (J'J)^-1. A singular J'J means some
  # parameters cannot be told apart from the data - reported, not hidden.
  J   <- .dcv_jacobian(par, T, N, shape, baseline, Tc)
  cov <- tryCatch(s2 * solve(crossprod(J)), error = function(e) NULL)
  se  <- if (is.null(cov)) rep(NA_real_, k) else sqrt(pmax(diag(cov), 0))

  pops <- .dcv_pops(par, N, baseline, shape)
  pop_se <- rep(NA_real_, N)
  if (!is.null(cov)) {
    G <- vapply(seq_along(par), function(j) {
      h <- 1e-5 * max(abs(par[j]), 1e-3); pp <- par; pm <- par
      pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
      (.dcv_pops(pp, N, baseline, shape) - .dcv_pops(pm, N, baseline, shape)) / (2 * h)
    }, numeric(N))
    if (!is.matrix(G)) G <- matrix(G, nrow = N)
    pop_se <- sqrt(pmax(diag(G %*% cov %*% t(G)), 0))
  }

  p  <- .dcv_unpack(par, N, baseline)
  at_bound <- function(i) abs(par[i] - lower[i]) < 1e-6 * max(1, abs(lower[i])) |
                          abs(par[i] - upper[i]) < 1e-6 * max(1, abs(upper[i]))
  w_bound  <- vapply(2 * N + seq_len(N), at_bound, logical(1))
  tm_edge  <- vapply(seq_len(N), function(i) at_bound(i), logical(1))
  fw       <- .dcv_fwhm(p$w, shape)

  comps <- data.frame(
    peak     = seq_len(N),
    Tm       = p$Tm,            Tm_se  = se[seq_len(N)],
    pop      = pops,            pop_se = pop_se,
    height   = p$h,             fwhm   = fw,
    area     = .dcv_area(p$h, p$w, shape),
    w_bound  = w_bound,         tm_edge = tm_edge)

  # Degenerate: a near-empty component, a width pinned to its limit, a Tm
  # pinned to the range edge, or two components on top of each other (one
  # peak split in half). Any of these means N is too many.
  collapsed <- FALSE
  if (N > 1) for (i in seq_len(N - 1))
    if (abs(p$Tm[i + 1] - p$Tm[i]) < 0.25 * min(fw[i], fw[i + 1])) collapsed <- TRUE
  degenerate <- any(pops < .DCV_MIN_POP, na.rm = TRUE) || any(w_bound) ||
                any(tm_edge) || collapsed || anyNA(pops)

  aicc <- n * log(SSE / n) + 2 * k + if (n - k - 1 > 0) 2 * k * (k + 1) / (n - k - 1) else Inf

  list(N = N, shape = shape, baseline = baseline, Tc = Tc,
       par = par, se = se, cov = cov, T = T, y = y,
       fitted = fitted, residuals = res,
       components = comps, degenerate = degenerate, collapsed = collapsed,
       SSE = SSE, df = df, k = k, n = n,
       rmse = sqrt(SSE / n), r2 = 1 - SSE / sum((y - mean(y))^2),
       aicc = aicc, converged = identical(best$convergence, 0L))
}

#' Fit 1..n_max components and choose among them. In "fixed" mode only
#' n_fixed is fitted. Returns all fits plus the chosen one.
.dcv_deconvolve <- function(T, y, n_mode = "auto", n_fixed = 2, n_max = 3,
                            shape = "twostate", baseline = "constant",
                            seed_sigma = 1.5, guesses = NULL) {
  ok <- is.finite(T) & is.finite(y); T <- T[ok]; y <- y[ok]
  o <- order(T); T <- T[o]; y <- y[o]
  if (length(T) < 8) stop("Fewer than 8 data points in the fit range.")

  cand <- .dcv_candidates(T, y, sigma = seed_sigma)
  Ns   <- if (identical(n_mode, "fixed")) as.integer(n_fixed) else seq_len(as.integer(n_max))
  fits <- lapply(Ns, function(N) .dcv_fit_n(T, y, N, shape, baseline, cand,
                                            if (length(guesses) == N) guesses else NULL))
  names(fits) <- as.character(Ns)
  fits <- fits[!vapply(fits, is.null, logical(1))]
  if (!length(fits)) stop("No fit converged - try a wider fit range or a different peak shape.")

  tab <- data.frame(
    N = vapply(fits, `[[`, 1L, "N"),
    AICc = vapply(fits, `[[`, 1, "aicc"),
    R2 = vapply(fits, `[[`, 1, "r2"),
    RMSE = vapply(fits, `[[`, 1, "rmse"),
    valid = !vapply(fits, `[[`, TRUE, "degenerate"))
  tab$dAICc <- tab$AICc - min(tab$AICc)

  n_curv <- max(1L, length(cand))
  pl <- function(n) if (n == 1) "" else "s"

  if (identical(n_mode, "fixed")) {
    chosen <- tab$N[1]
    reason <- sprintf("Fixed at %d peak%s.", chosen, pl(chosen))
    if (chosen > n_curv)
      reason <- paste(reason, sprintf(paste(
        "Only %d distinct peak%s or shoulder%s show%s in the curvature, so",
        "the data alone do not support %d - make sure you have outside",
        "reason to expect them."), n_curv, pl(n_curv), pl(n_curv),
        if (n_curv == 1) "s" else "", chosen))
  } else {
    # Step up from one peak, accepting each extra one only if it is valid AND
    # improves AICc by at least .DCV_DELTA_AICC over the current choice.
    by_aicc <- tab$N[1]
    for (i in seq_len(nrow(tab))[-1]) {
      cur <- tab$AICc[tab$N == by_aicc]
      if (isTRUE(tab$valid[i]) && cur - tab$AICc[i] >= .DCV_DELTA_AICC) by_aicc <- tab$N[i]
    }
    # ...and never more peaks than the curvature shows.
    chosen <- min(by_aicc, n_curv)
    if (!(as.character(chosen) %in% names(fits))) chosen <- tab$N[1]
    reason <- if (chosen < by_aicc)
      sprintf(paste("%d population%s. AICc alone favoured %d, but only %d distinct",
                    "peak%s or shoulder%s show%s in the curvature, so the extra",
                    "component%s would be fitting noise or peak shape."),
              chosen, pl(chosen), by_aicc, n_curv, pl(n_curv), pl(n_curv),
              if (n_curv == 1) "s" else "", pl(by_aicc - chosen))
    else if (chosen == 1)
      "One population: no second peak or shoulder is supported by the data."
    else sprintf(paste("%d populations: each extra peak improved AICc by 10 or",
                       "more and has its own curvature minimum."), chosen)
  }
  tab$chosen <- tab$N == chosen

  list(fits = fits, table = tab, chosen = fits[[as.character(chosen)]],
       reason = reason, candidates = cand)
}

# Model sensitivity: refit the chosen number of peaks under every shape and
# baseline combination and report the range of each peak's Tm and population.
# On real traces the population split moved by ~10 points between models
# while each single fit's SE was smaller - so this range, not the SE, is
# usually the honest uncertainty on a population.
.dcv_sensitivity <- function(T, y, N, seed_sigma = 1.5) {
  cand <- .dcv_candidates(T, y, sigma = seed_sigma)
  combos <- expand.grid(shape = c("twostate", "gaussian"),
                        baseline = c("constant", "linear"), stringsAsFactors = FALSE)
  fits <- lapply(seq_len(nrow(combos)), function(i)
    tryCatch(.dcv_fit_n(T, y, N, combos$shape[i], combos$baseline[i], cand),
             error = function(e) NULL))
  fits <- fits[!vapply(fits, is.null, logical(1))]
  if (!length(fits)) return(NULL)
  tm  <- sapply(fits, function(f) f$components$Tm);  if (!is.matrix(tm))  tm  <- matrix(tm,  nrow = N)
  pop <- sapply(fits, function(f) f$components$pop); if (!is.matrix(pop)) pop <- matrix(pop, nrow = N)
  data.frame(peak = seq_len(N),
             Tm_min = apply(tm, 1, min),   Tm_max = apply(tm, 1, max),
             pop_min = apply(pop, 1, min), pop_max = apply(pop, 1, max),
             n_models = length(fits))
}

# Per-component flags in plain words, for the table and the badges.
.dcv_flags <- function(fit) {
  c <- fit$components
  vapply(seq_len(nrow(c)), function(i) {
    f <- character(0)
    if (isTRUE(c$pop[i] < .DCV_MINOR_POP)) f <- c(f, "minor - may be noise")
    if (isTRUE(c$Tm_se[i] > .DCV_SE_TM_FLAG)) f <- c(f, "Tm poorly determined")
    if (isTRUE(c$pop_se[i] > .DCV_SE_POP_FLAG)) f <- c(f, "population poorly determined")
    if (isTRUE(c$w_bound[i])) f <- c(f, "width at limit")
    if (isTRUE(c$tm_edge[i])) f <- c(f, "at fit-range edge")
    if (is.na(c$Tm_se[i]) && nrow(c) > 1) f <- c(f, "not identifiable")
    paste(f, collapse = "; ")
  }, character(1))
}


# -- Plotting ------------------------------------------------------------------

# Prism-style white theme for exports, matching .qc_prism_theme in
# mod_cpm_qc.R (duplicated rather than borrowed from another module's
# private helper).
.dcv_theme <- function(dark = TRUE, base = 12) {
  if (isTRUE(dark))
    return(theme_cg_dark(base) + ggplot2::theme(
      legend.position = "top", legend.justification = "left",
      legend.background = ggplot2::element_rect(fill = NA, colour = NA),
      legend.key = ggplot2::element_rect(fill = NA, colour = NA),
      legend.text = ggplot2::element_text(colour = CG_PALETTE$txt, size = base - 2),
      legend.title = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()))
  ggplot2::theme_classic(base_size = base) +
    ggplot2::theme(
      axis.title        = ggplot2::element_text(face = "bold", size = base),
      axis.text         = ggplot2::element_text(size = base - 1, colour = "black"),
      axis.line         = ggplot2::element_line(colour = "black", linewidth = 0.7),
      axis.ticks        = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.ticks.length = ggplot2::unit(0.18, "cm"),
      legend.position   = "top", legend.justification = "left",
      legend.background = ggplot2::element_rect(fill = NA, colour = NA),
      legend.key        = ggplot2::element_rect(fill = NA, colour = NA),
      legend.text       = ggplot2::element_text(size = base - 2),
      legend.title      = ggplot2::element_blank(),
      panel.grid        = ggplot2::element_blank(),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin       = ggplot2::margin(10, 14, 6, 10))
}

# Legend / badge label for each component.
.dcv_labels <- function(comps) {
  sprintf("Peak %d   %.1f \u00b0C   (%.0f%%)", comps$peak, comps$Tm, 100 * comps$pop)
}

#' Deconvolution figure: data, total fit, filled components sitting on the
#' baseline, Tm markers, and a residual panel underneath. Points outside the
#' fit range are drawn faintly so the fit is seen in context.
.dcv_plot <- function(res, dark = TRUE) {
  f  <- res$fit; N <- f$N; cmp <- f$components
  lo <- res$range[["lo"]]; hi <- res$range[["hi"]]
  Tf <- seq(lo, hi, length.out = 400)
  p  <- .dcv_unpack(f$par, N, f$baseline)
  bl <- .dcv_baseline_curve(Tf, p, f$Tc)
  cm <- .dcv_components(Tf, p, f$shape); if (!is.matrix(cm)) cm <- matrix(cm, ncol = N)
  labs <- .dcv_labels(cmp)
  cols <- stats::setNames(.DCV_COLOURS[seq_len(N)], labs)

  areas <- do.call(rbind, lapply(seq_len(N), function(k)
    data.frame(T = Tf, ymin = bl, ymax = bl + cm[, k], comp = labs[k])))
  areas$comp <- factor(areas$comp, levels = labs)
  total <- data.frame(T = Tf, y = bl + rowSums(cm), base = bl)

  inside <- res$T_all >= lo & res$T_all <= hi
  pts <- data.frame(T = res$T_all, y = res$y_all, inside = inside)

  ink   <- if (dark) CG_PALETTE$txt   else "black"
  fitc  <- if (dark) CG_PALETTE$accent else "black"
  muted <- if (dark) CG_PALETTE$muted  else "grey55"

  # Context points only within 8 C of the fit range: showing the whole file
  # squeezes the fit itself into the middle of the panel.
  ctx <- res$T_all >= lo - 8 & res$T_all <= hi + 8
  pts <- pts[ctx, , drop = FALSE]
  xr  <- range(c(lo, hi, pts$T))
  ylab <- if (isTRUE(res$sign < 0)) "-dF/dT (a.u.)" else "dF/dT (a.u.)"

  g <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = areas,
      ggplot2::aes(x = T, ymin = ymin, ymax = ymax, fill = comp, colour = comp),
      alpha = 0.35, linewidth = 0.4) +
    ggplot2::geom_vline(data = data.frame(Tm = cmp$Tm, comp = factor(labs, levels = labs)),
      ggplot2::aes(xintercept = Tm, colour = comp), linetype = 3, linewidth = 0.6,
      show.legend = FALSE) +
    ggplot2::geom_line(data = total, ggplot2::aes(x = T, y = base),
      colour = muted, linetype = 2, linewidth = 0.4) +
    ggplot2::geom_point(data = pts[!pts$inside, , drop = FALSE],
      ggplot2::aes(x = T, y = y), colour = muted, alpha = 0.45, size = 1.4) +
    ggplot2::geom_point(data = pts[pts$inside, , drop = FALSE],
      ggplot2::aes(x = T, y = y), colour = ink, size = 1.7) +
    ggplot2::geom_line(data = total, ggplot2::aes(x = T, y = y),
      colour = fitc, linewidth = 0.9) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_x_continuous(limits = xr, expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(x = NULL, y = ylab) +
    .dcv_theme(dark) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(10, 14, 0, 10))

  rd <- data.frame(T = f$T, r = f$residuals)
  gr <- ggplot2::ggplot(rd, ggplot2::aes(x = T, y = r)) +
    ggplot2::geom_hline(yintercept = 0, colour = muted, linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(xend = T, yend = 0), colour = muted, linewidth = 0.3) +
    ggplot2::geom_point(colour = ink, size = 1.2) +
    ggplot2::scale_x_continuous(limits = xr, expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(x = "Temperature (\u00b0C)", y = "Residual") +
    .dcv_theme(dark) +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 14, 6, 10),
                   axis.title.y = ggplot2::element_text(size = 10))

  patchwork::wrap_plots(g, gr, ncol = 1, heights = c(3.2, 1))
}

# Preview: full loaded trace, the fit range shaded, and the curvature minima
# that will seed the fit drawn as dotted lines.
.dcv_preview_plot <- function(T, y, rng, cand, name, sign = 1) {
  df <- data.frame(T = T, y = y)
  g <- ggplot2::ggplot(df, ggplot2::aes(x = T, y = y)) +
    ggplot2::annotate("rect", xmin = rng[["lo"]], xmax = rng[["hi"]], ymin = -Inf, ymax = Inf,
                      fill = CG_PALETTE$accent, alpha = 0.08) +
    ggplot2::geom_line(colour = CG_PALETTE$accent, linewidth = 1) +
    ggplot2::geom_point(colour = CG_PALETTE$accent, size = 1.2)
  if (length(cand))
    g <- g + ggplot2::geom_vline(xintercept = cand, colour = "#E69F00",
                                 linetype = 3, linewidth = 0.7) +
      ggplot2::annotate("text", x = cand, y = Inf, label = sprintf("%.1f", cand),
                        vjust = 1.4, hjust = -0.1, colour = "#E69F00", size = 3.4)
  g + ggplot2::labs(title = paste0("Preview: ", name),
                    subtitle = sprintf("Fit range %.1f\u2013%.1f \u00b0C shaded; dotted lines = peaks or shoulders found in the curvature (%d)",
                                       rng[["lo"]], rng[["hi"]], length(cand)),
                    x = "Temperature (\u00b0C)",
                    y = if (sign < 0) "-dF/dT (raw)" else "dF/dT (raw)") +
    theme_cg_dark() +
    ggplot2::theme(plot.subtitle = ggplot2::element_text(colour = CG_PALETTE$muted, size = 10))
}


# -- Tables --------------------------------------------------------------------

# Component results as a plain data frame (used by the table, CSV and PNG).
# Column names are assigned as strings: R does not accept \u escapes inside
# backtick names, and literal non-ASCII would not parse reliably on Windows.
.dcv_component_table <- function(res) {
  c  <- res$fit$components
  tq <- if (res$fit$df > 0) stats::qt(0.975, res$fit$df) else NA_real_
  dash <- "\u2014"
  sens <- res$sens
  df <- data.frame(
    c$peak,
    sprintf("%.2f", c$Tm),
    ifelse(is.finite(c$Tm_se), sprintf("%.2f", c$Tm_se), dash),
    ifelse(is.finite(c$Tm_se),
           sprintf("%.1f\u2013%.1f", c$Tm - tq * c$Tm_se, c$Tm + tq * c$Tm_se), dash),
    sprintf("%.1f", 100 * c$pop),
    ifelse(is.finite(c$pop_se), sprintf("%.1f", 100 * c$pop_se), dash),
    sprintf("%.1f", c$fwhm),
    if (is.null(sens)) dash else
      sprintf("Tm %.1f\u2013%.1f, %.0f\u2013%.0f%%", sens$Tm_min, sens$Tm_max,
              100 * sens$pop_min, 100 * sens$pop_max),
    res$flags,
    stringsAsFactors = FALSE)
  names(df) <- c("Peak", "Tm (\u00b0C)", "\u00b1 SE", "95% CI (\u00b0C)",
                 "Population (%)", "\u00b1 SE (%)", "FWHM (\u00b0C)",
                 "Across models", "Note")
  df
}

.dcv_html_table <- function(df, highlight = NULL) {
  th <- "background:#161E2E;color:#7A8FAD;font-family:monospace;font-size:0.72rem;letter-spacing:0.06em;text-transform:uppercase;padding:0.5rem 0.6rem;text-align:left;border-bottom:1px solid #1E2D45;"
  td <- "padding:0.45rem 0.6rem;color:#E8F0FE;font-size:0.82rem;font-family:monospace;border-bottom:1px solid #1E2D45;"
  rows <- lapply(seq_len(nrow(df)), function(i) {
    st <- if (!is.null(highlight) && isTRUE(highlight[i]))
      paste0(td, "background:rgba(0,194,255,0.08);") else td
    shiny::tags$tr(lapply(df[i, ], function(v) shiny::tags$td(as.character(v), style = st)))
  })
  shiny::tags$table(style = "width:100%;border-collapse:collapse;",
    shiny::tags$thead(shiny::tags$tr(lapply(names(df), function(h) shiny::tags$th(h, style = th)))),
    shiny::tags$tbody(rows))
}

# Bare publication table for the PNG export (provenance belongs in the
# figure legend), sized to the table's own measured extent.
.dcv_table_grob <- function(df) {
  tt <- gridExtra::ttheme_minimal(
    core    = list(fg_params = list(cex = 0.82, col = "black"),
                   bg_params = list(fill = c("white", "#F2F5F8"), col = NA)),
    colhead = list(fg_params = list(cex = 0.82, fontface = "bold", col = "black"),
                   bg_params = list(fill = "#DCE3EB", col = NA)))
  gridExtra::tableGrob(df, rows = NULL, theme = tt)
}
.dcv_table_size <- function(g, margin_in = 0.14) {
  # PNG, not pdf(NULL): the pdf device cannot encode en/em dashes.
  grDevices::png(tempfile(fileext = ".png")); on.exit(grDevices::dev.off(), add = TRUE)
  c(width  = sum(grid::convertWidth(g$widths,   "in", valueOnly = TRUE)) + 2 * margin_in,
    height = sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE)) + 2 * margin_in)
}


# -- UI ------------------------------------------------------------------------

cpm_deconv_ui <- function(id) {
  ns <- shiny::NS(id)

  .expected <- c("read_rotorgene_csv")
  if (!ensure_helper_loaded("tm_analysis_functions.R", .expected)) {
    return(missing_helper_warning("tm_analysis_functions.R", .expected))
  }

  shiny::tagList(
    shiny::div(style = "display: none;",
      shiny::actionButton(ns("clear"), "\U0001f504  Clear All Data", class = "btn-clear")
    ),

    shiny::div(class = "sticky-tool",
      shiny::fluidRow(
        shiny::column(4,
          shiny::div(class = "workflow-col",

            lab_card(
              step_title(1, "Upload Data File"),
              shiny::fileInput(ns("file"), NULL, accept = ".csv",
                               buttonLabel = "Browse\u2026",
                               placeholder = "RotorGene Q CSV export"),
              shiny::uiOutput(ns("file_status")),
              cpm_window_ui(ns)
            ),

            lab_card(
              step_title(2, "Select Sample"),
              shiny::uiOutput(ns("sample_ui"))
            ),

            lab_card(
              step_title(3, "Fit Range"),
              info_box(paste("Automatic runs from the valley before the melt to the",
                             "valley after it, so the baseline is pinned. Set it by",
                             "hand if a post-melt dip creeps in - no peak model can",
                             "describe one.")),
              shiny::checkboxInput(ns("auto_range"), "Choose the fit range automatically",
                                   value = TRUE),
              shiny::conditionalPanel(
                condition = sprintf("input['%s'] == false", ns("auto_range")),
                shiny::fluidRow(
                  shiny::column(6, shiny::numericInput(ns("tlow"),  "Lower T (\u00b0C)", value = 40, step = 0.5)),
                  shiny::column(6, shiny::numericInput(ns("thigh"), "Upper T (\u00b0C)", value = 70, step = 0.5)))
              ),
              shiny::uiOutput(ns("range_status"))
            ),

            lab_card(
              step_title(4, "Number of Peaks"),
              shiny::div(class = "mode-pills",
                shiny::radioButtons(ns("n_mode"), NULL,
                  choices = c("Automatic" = "auto", "Fixed" = "fixed"),
                  selected = "auto", inline = TRUE)),
              shiny::conditionalPanel(
                condition = sprintf("input['%s'] == 'auto'", ns("n_mode")),
                info_box(paste("Adds a peak only if it clearly improves the fit AND",
                               "the trace shows a matching peak or shoulder in its",
                               "curvature - so noise and peak shape are not",
                               "mistaken for extra populations.")),
                shiny::selectInput(ns("n_max"), "Consider up to",
                  choices = c("2 peaks" = 2, "3 peaks" = 3, "4 peaks" = 4), selected = 3)
              ),
              shiny::conditionalPanel(
                condition = sprintf("input['%s'] == 'fixed'", ns("n_mode")),
                info_box("Use when you have outside reason to expect a given number of populations."),
                shiny::numericInput(ns("n_fixed"), "Peaks", value = 2, min = 1, max = 5, step = 1),
                shiny::textInput(ns("guesses"), "Starting Tm guesses (optional, \u00b0C)",
                                 placeholder = "e.g. 50, 58")
              )
            ),

            lab_card(
              step_title(5, "Peak Model"),
              shiny::selectInput(ns("shape"), "Peak shape", choices = .DCV_SHAPES,
                                 selected = "twostate"),
              shiny::selectInput(ns("baseline"), "Baseline",
                choices = c("Constant offset" = "constant", "Sloping line" = "linear",
                            "None (zero)" = "none"), selected = "constant"),
              shiny::div(style = "font-size:0.75rem;color:var(--muted);margin-top:-0.4rem;",
                "Two-state is the dF/dT of a sigmoidal melt and the usual choice.",
                "Every result is also refitted under the other shapes and baselines",
                "and the spread is shown - report it, it is part of the uncertainty.")
            ),

            lab_card(
              step_title(6, "Custom Sample Name"),
              shiny::textInput(ns("custom_name"), NULL, placeholder = "Leave blank to use original name")
            ),

            lab_card(
              step_title(7, "Deconvolute"),
              shiny::actionButton(ns("run"), "\u25b6  Run Deconvolution", class = "btn-run"),
              shiny::br(), shiny::br(),
              shiny::uiOutput(ns("download_buttons")),
              shiny::br(),
              shiny::tags$button("\u2699  Advanced Settings", class = "adv-toggle",
                onclick = sprintf("$('#%s').slideToggle(200)", ns("adv_panel"))),
              shiny::div(id = ns("adv_panel"), style = "display:none;",
                shiny::div(class = "settings-group",
                  shiny::div(class = "settings-group-title", "Peak Detection"),
                  shiny::numericInput(ns("seed_sigma"), "Curvature smoothing (\u00b0C)",
                    value = 1.5, min = 0.5, max = 5, step = 0.25),
                  shiny::div(style = "font-size:0.75rem;color:var(--muted);",
                    "Higher values ignore smaller shoulders; lower values let",
                    "noise count as a shoulder.")
                )
              )
            )
          )
        ),

        shiny::column(8,
          shiny::div(class = "preview-col",
            bslib::navset_card_underline(
              id = ns("tabs"),
              bslib::nav_panel("\U0001f4e1  Preview",
                shiny::div(style = "padding:1rem 0;",
                  info_box("Full dF/dT trace. Check the fit range and the candidate peaks before running."),
                  shiny::plotOutput(ns("preview_plot"), height = "400px")
                )
              ),
              bslib::nav_panel("\U0001f4c8  Results",
                shiny::div(style = "padding:1rem 0;",
                  shiny::uiOutput(ns("reason")),
                  shiny::uiOutput(ns("result_badges")),
                  shiny::plotOutput(ns("result_plot"), height = "520px"),
                  shiny::br(),
                  shiny::uiOutput(ns("results_table")),
                  shiny::br(),
                  shiny::div(class = "settings-group-title", "Model comparison"),
                  shiny::uiOutput(ns("model_table")),
                  shiny::br(),
                  info_box(paste(
                    "Population is each peak's share of the total dF/dT area. It",
                    "equals the share of protein only if every population gives",
                    "the same fluorescence change on unfolding - CPM reports",
                    "exposed cysteines, and a complex or a different conformation",
                    "can expose a different number. Standard errors assume",
                    "independent noise; the RotorGene derivative is smoothed, so",
                    "treat them as lower bounds."))
                )
              )
            )
          )
        )
      )
    )
  )
}


# -- Server --------------------------------------------------------------------

cpm_deconv_server <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    dcv_data    <- shiny::reactiveVal(NULL)    # full parsed file
    dcv_results <- shiny::reactiveVal(NULL)
    current_file <- shiny::reactiveVal(NULL)
    next_default_sample <- shiny::reactiveVal(NULL)

    # ---- Clear -----------------------------------------------------------
    shiny::observeEvent(input$clear, {
      current_file(NULL); dcv_data(NULL); dcv_results(NULL)
      for (i in c("custom_name", "auto_range", "tlow", "thigh", "n_mode", "n_max",
                  "n_fixed", "guesses", "shape", "baseline", "seed_sigma",
                  "win_on", "win_lo", "win_hi")) shinyjs::reset(i)
      tryCatch(.load_example(), error = function(e) NULL)
      shiny::showNotification("CPM deconvolution data cleared", type = "message", duration = 2)
    })

    # ---- Load ------------------------------------------------------------
    # Settings (shape, baseline, peak count, window) deliberately persist
    # across uploads, so a batch of files can be run the same way.
    shiny::observeEvent(input$file, {
      dcv_results(NULL)
      current_file(input$file)
    }, ignoreInit = TRUE)

    shiny::observeEvent(current_file(), {
      cf <- current_file(); shiny::req(cf)
      tryCatch(dcv_data(read_rotorgene_csv(cf$datapath)),
               error = function(e) dcv_data(list(error = conditionMessage(e))))
    }, ignoreInit = TRUE, ignoreNULL = TRUE)

    output$file_status <- shiny::renderUI({
      d <- dcv_data(); shiny::req(d)
      if (!is.null(d$error)) return(status_pill("error", "Error loading file"))
      n <- length(d$sample_ids)
      status_pill("ready", sprintf("%d sample%s loaded", n, if (n != 1) "s" else ""))
    })

    output$sample_ui <- shiny::renderUI({
      d <- dcv_data(); shiny::req(d)
      if (!is.null(d$error)) return(NULL)
      choices <- stats::setNames(d$sample_ids, paste0("[", d$sample_ids, "] ", d$sample_names))
      pending <- shiny::isolate(next_default_sample())
      shiny::isolate(next_default_sample(NULL))
      sel <- if (!is.null(pending) && pending %in% as.character(d$sample_ids)) pending else NULL
      shiny::selectInput(ns("sample_id"), "Sample", choices = choices, selected = sel)
    })

    resolved_name <- shiny::reactive({
      d <- dcv_data(); shiny::req(d, input$sample_id)
      custom <- trimws(input$custom_name %||% "")
      if (nchar(custom) > 0) return(custom)
      idx <- which(d$sample_ids == input$sample_id)
      if (length(idx)) trimws(d$sample_names[idx[1]]) else input$sample_id
    })

    # ---- Load window (R/utils_cpm.R) --------------------------------------
    win_req <- cpm_window_input(input)
    win_res <- shiny::reactive({
      d <- dcv_data(); shiny::req(d, is.null(d$error))
      cpm_window_resolve(d$temperature, win_req())
    })
    dcv_view <- shiny::reactive({
      d <- dcv_data(); shiny::req(d)
      if (!is.null(d$error)) return(d)
      cpm_crop_rotorgene(d, win_res())
    })
    output$win_status <- shiny::renderUI(cpm_window_status_ui(win_res()))

    # ---- Sample trace, oriented so peaks point up --------------------------
    sample_trace <- shiny::reactive({
      d <- dcv_view(); shiny::req(d, is.null(d$error), input$sample_id)
      idx <- which(d$sample_ids == input$sample_id); shiny::req(length(idx) > 0)
      df  <- stats::na.omit(data.frame(T = d$temperature, y = d$data[, idx[1]]))
      shiny::req(nrow(df) >= 8)
      sg  <- .dcv_orient(df$y)
      list(T = df$T, y = sg * df$y, sign = sg)
    })

    auto_rng <- shiny::reactive({
      tr <- sample_trace(); .dcv_auto_range(tr$T, tr$y)
    })

    # Switching to a manual range starts from the automatic one, so the
    # user edits a sensible range rather than typing one from scratch.
    shiny::observeEvent(input$auto_range, {
      if (isTRUE(input$auto_range)) return()
      r <- tryCatch(auto_rng(), error = function(e) NULL)
      if (!is.null(r)) {
        shiny::updateNumericInput(session, "tlow",  value = r[["lo"]])
        shiny::updateNumericInput(session, "thigh", value = r[["hi"]])
      }
    }, ignoreInit = TRUE)

    fit_range <- shiny::reactive({
      tr <- sample_trace(); a <- auto_rng()
      if (!isFALSE(input$auto_range))
        return(list(lo = a[["lo"]], hi = a[["hi"]], auto = TRUE, msg = NULL))
      lo <- input$tlow; hi <- input$thigh
      n_in <- if (is.finite(lo %||% NA) && is.finite(hi %||% NA))
        sum(tr$T >= lo & tr$T <= hi) else 0
      if (!is.finite(lo %||% NA) || !is.finite(hi %||% NA) || lo >= hi || n_in < 8)
        return(list(lo = a[["lo"]], hi = a[["hi"]], auto = TRUE,
                    msg = sprintf("Manual range needs a lower value below the upper one and at least 8 points (has %d) - using the automatic range.", n_in)))
      list(lo = lo, hi = hi, auto = FALSE, msg = NULL)
    })

    output$range_status <- shiny::renderUI({
      r <- fit_range(); tr <- sample_trace()
      n <- sum(tr$T >= r$lo & tr$T <= r$hi)
      shiny::tagList(
        status_pill(if (is.null(r$msg)) "ready" else "warning",
                    sprintf("%s %.1f\u2013%.1f \u00b0C (%d points)",
                            if (r$auto) "Auto range" else "Range", r$lo, r$hi, n)),
        if (!is.null(r$msg)) shiny::div(style = "color:#FFB84D;font-size:0.78rem;padding-top:0.3rem;", r$msg),
        if (tr$sign < 0) shiny::div(style = "color:#7A8FAD;font-size:0.78rem;padding-top:0.3rem;",
          "This trace is dominated by a negative peak, so it has been inverted for fitting."))
    })

    in_range <- shiny::reactive({
      tr <- sample_trace(); r <- fit_range()
      sel <- tr$T >= r$lo & tr$T <= r$hi
      list(T = tr$T[sel], y = tr$y[sel])
    })

    candidates <- shiny::reactive({
      ir <- in_range(); .dcv_candidates(ir$T, ir$y, sigma = input$seed_sigma %||% 1.5)
    })

    output$preview_plot <- shiny::renderPlot({
      tr <- sample_trace(); r <- fit_range()
      .dcv_preview_plot(tr$T, tr$y, c(lo = r$lo, hi = r$hi), candidates(),
                        resolved_name(), tr$sign)
    }, bg = CG_PALETTE$bg_card)

    guesses <- shiny::reactive({
      g <- suppressWarnings(as.numeric(trimws(strsplit(input$guesses %||% "", "[,;[:space:]]+")[[1]])))
      g[is.finite(g)]
    })

    # ---- Analysis ------------------------------------------------------------
    .run_analysis <- function() {
      d <- dcv_data()
      if (is.null(d) || !is.null(d$error) || is.null(input$sample_id)) return(invisible())
      tr <- tryCatch(sample_trace(), error = function(e) NULL)
      if (is.null(tr)) return(invisible())
      rg <- fit_range(); ir <- in_range()
      n_mode <- input$n_mode %||% "auto"
      g <- guesses()
      if (identical(n_mode, "fixed") && length(g) &&
          length(g) != as.integer(input$n_fixed %||% 2))
        shiny::showNotification(sprintf(
          "%d Tm guesses given for %d peaks - ignoring the guesses.",
          length(g), as.integer(input$n_fixed %||% 2)), type = "warning", duration = 6)

      shiny::withProgress(message = "Deconvoluting\u2026", value = 0.3, {
        tryCatch({
          r <- .dcv_deconvolve(ir$T, ir$y,
                 n_mode   = n_mode,
                 n_fixed  = max(1L, min(5L, as.integer(input$n_fixed %||% 2))),
                 n_max    = as.integer(input$n_max %||% 3),
                 shape    = input$shape %||% "twostate",
                 baseline = input$baseline %||% "constant",
                 seed_sigma = input$seed_sigma %||% 1.5,
                 guesses  = g)
          shiny::incProgress(0.3, detail = "Checking the other peak models\u2026")
          sens <- .dcv_sensitivity(ir$T, ir$y, r$chosen$N, input$seed_sigma %||% 1.5)
          shiny::incProgress(0.3, detail = "Rendering\u2026")
          dcv_results(list(
            r = r, fit = r$chosen, flags = .dcv_flags(r$chosen), sens = sens,
            T_all = tr$T, y_all = tr$y, sign = tr$sign,
            range = c(lo = rg$lo, hi = rg$hi),
            sample_name = resolved_name(), sample_id = input$sample_id,
            window = dcv_view()$window))
          # Bare id: a module session namespaces it already.
          bslib::nav_select("tabs", "\U0001f4c8  Results")
        }, error = function(e)
          shiny::showNotification(paste("Deconvolution error:", conditionMessage(e)),
                                  type = "error", duration = 12))
      })
    }

    shiny::observeEvent(input$run, .run_analysis())

    # Auto-run once per load, after the sample dropdown has bound.
    .auto_run_pending <- shiny::reactiveVal(FALSE)
    shiny::observeEvent(dcv_data(), {
      d <- dcv_data(); if (!is.null(d) && is.null(d$error)) .auto_run_pending(TRUE)
    }, ignoreInit = TRUE)
    shiny::observe({
      if (!isTRUE(.auto_run_pending())) return()
      shiny::req(dcv_data(), input$sample_id)
      .auto_run_pending(FALSE)
      .run_analysis()
    })

    # Re-run on a load-window change once results exist.
    shiny::observeEvent(win_req(), {
      if (!is.null(dcv_results())) .run_analysis()
    }, ignoreInit = TRUE)

    # ---- Results -----------------------------------------------------------
    output$reason <- shiny::renderUI({
      res <- dcv_results(); shiny::req(res)
      shiny::div(class = "info-box", style = "margin-bottom:0.8rem;",
        shiny::tags$span("\u2139", class = "info-icon"), res$r$reason)
    })

    output$result_badges <- shiny::renderUI({
      res <- dcv_results(); shiny::req(res)
      c <- res$fit$components
      rows <- lapply(seq_len(nrow(c)), function(i) {
        sw <- shiny::span(style = sprintf(
          "display:inline-block;width:0.7rem;height:0.7rem;border-radius:50%%;background:%s;margin-right:0.35rem;",
          .DCV_COLOURS[i]))
        lbl <- function(t) shiny::tagList(sw, sprintf("Peak %d \u2014 %s", i, t))
        shiny::tagList(
          shiny::fluidRow(
            shiny::column(4, result_badge(lbl("Tm"),
              if (is.finite(c$Tm_se[i])) sprintf("%.2f \u00b1 %.2f \u00b0C", c$Tm[i], c$Tm_se[i])
              else sprintf("%.2f \u00b0C", c$Tm[i]))),
            shiny::column(4, result_badge(lbl("Population"),
              if (is.finite(c$pop_se[i]) && nrow(c) > 1)
                sprintf("%.0f \u00b1 %.0f %%", 100 * c$pop[i], 100 * c$pop_se[i])
              else sprintf("%.0f %%", 100 * c$pop[i]), tone = "green")),
            shiny::column(4, result_badge(lbl("FWHM"),
              sprintf("%.1f \u00b0C", c$fwhm[i]), tone = "orange"))),
          if (!is.null(res$sens) && i <= nrow(res$sens)) shiny::div(
            style = "color:#7A8FAD;font-size:0.78rem;margin:-0.3rem 0 0.6rem 0.2rem;",
            sprintf("Across %d peak models: Tm %.1f\u2013%.1f \u00b0C%s",
                    res$sens$n_models[i], res$sens$Tm_min[i], res$sens$Tm_max[i],
                    if (nrow(c) > 1) sprintf(" \u00b7 population %.0f\u2013%.0f %%",
                                             100 * res$sens$pop_min[i], 100 * res$sens$pop_max[i]) else "")),
          if (nzchar(res$flags[i])) shiny::div(
            style = "color:#FFB84D;font-size:0.78rem;margin:-0.3rem 0 0.6rem 0.2rem;",
            paste0("\u26a0 ", res$flags[i])))
      })
      do.call(shiny::tagList, rows)
    })

    output$result_plot <- shiny::renderPlot({
      res <- dcv_results(); shiny::req(res)
      .dcv_plot(res, dark = TRUE)
    }, bg = CG_PALETTE$bg_card)

    output$results_table <- shiny::renderUI({
      res <- dcv_results(); shiny::req(res)
      .dcv_html_table(.dcv_component_table(res))
    })

    output$model_table <- shiny::renderUI({
      res <- dcv_results(); shiny::req(res)
      t <- res$r$table
      df <- data.frame(t$N, sprintf("%.1f", t$AICc), sprintf("%.1f", t$dAICc),
                       sprintf("%.4f", t$R2), sprintf("%.4f", t$RMSE),
                       ifelse(t$valid, "ok", "degenerate"),
                       ifelse(t$chosen, "\u2713", ""), stringsAsFactors = FALSE)
      names(df) <- c("Peaks", "AICc", "\u0394AICc", "R\u00b2", "RMSE", "Fit", "Chosen")
      .dcv_html_table(df, highlight = t$chosen)
    })

    # ---- Downloads -----------------------------------------------------------
    output$download_buttons <- shiny::renderUI({
      shiny::req(dcv_results())
      shiny::tagList(
        shiny::downloadButton(ns("dl_png"), "\u2193 PNG Plot", class = "btn-download"), " ",
        shiny::downloadButton(ns("dl_pdf"), "\u2193 PDF Plot", class = "btn-download"), " ",
        shiny::downloadButton(ns("dl_tbl"), "\u2193 Table PNG", class = "btn-download"),
        shiny::br(), shiny::br(),
        shiny::downloadButton(ns("dl_csv"), "\u2193 Results CSV", class = "btn-download"), " ",
        shiny::downloadButton(ns("dl_curves"), "\u2193 Fitted Curves CSV", class = "btn-download"))
    })

    .save_plot <- function(file, device) {
      res <- shiny::isolate(dcv_results()); shiny::req(res)
      ggplot2::ggsave(file, .dcv_plot(res, dark = FALSE), width = 7.5, height = 6,
                      dpi = 300, device = device, bg = "white")
    }
    output$dl_png <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_deconvolution", "png"),
      content  = function(f) .save_plot(f, "png"))
    output$dl_pdf <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_deconvolution", "pdf"),
      content  = function(f) .save_plot(f, "pdf"))

    output$dl_tbl <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_deconvolution_table", "png"),
      content  = function(file) {
        res <- shiny::isolate(dcv_results()); shiny::req(res)
        df <- .dcv_component_table(res)
        df[["Across models"]] <- NULL
        if (!any(nzchar(df$Note))) df$Note <- NULL
        g <- .dcv_table_grob(df); sz <- .dcv_table_size(g)
        grDevices::png(file, width = sz[["width"]], height = sz[["height"]],
                       units = "in", res = 300, bg = "white")
        grid::grid.draw(g); grDevices::dev.off()
      })

    output$dl_csv <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_deconvolution_results", "csv"),
      content  = function(file) {
        res <- shiny::isolate(dcv_results()); shiny::req(res)
        f <- res$fit; c <- f$components
        tq <- if (f$df > 0) stats::qt(0.975, f$df) else NA_real_
        w <- res$window %||% c(NA_real_, NA_real_)
        df <- data.frame(
          Sample = res$sample_name, Sample_ID = res$sample_id, Peak = c$peak,
          Tm_degC = c$Tm, Tm_SE = c$Tm_se,
          Tm_CI95_lo = c$Tm - tq * c$Tm_se, Tm_CI95_hi = c$Tm + tq * c$Tm_se,
          Population_pct = 100 * c$pop, Population_SE_pct = 100 * c$pop_se,
          FWHM_degC = c$fwhm, Height = c$height, Area = c$area, Note = res$flags,
          Tm_across_models_min = if (is.null(res$sens)) NA else res$sens$Tm_min,
          Tm_across_models_max = if (is.null(res$sens)) NA else res$sens$Tm_max,
          Population_across_models_min_pct = if (is.null(res$sens)) NA else 100 * res$sens$pop_min,
          Population_across_models_max_pct = if (is.null(res$sens)) NA else 100 * res$sens$pop_max,
          N_peaks = f$N, Selection = res$r$reason,
          Peak_shape = f$shape, Baseline = f$baseline,
          Fit_lo_degC = res$range[["lo"]], Fit_hi_degC = res$range[["hi"]],
          R2 = f$r2, RMSE = f$rmse, AICc = f$aicc, Inverted = res$sign < 0,
          Load_window_lo = w[[1]], Load_window_hi = w[[2]], Date = Sys.time())
        utils::write.csv(df, file, row.names = FALSE)
      })

    output$dl_curves <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_deconvolution_curves", "csv"),
      content  = function(file) {
        res <- shiny::isolate(dcv_results()); shiny::req(res)
        f <- res$fit; p <- .dcv_unpack(f$par, f$N, f$baseline)
        cm <- .dcv_components(f$T, p, f$shape); if (!is.matrix(cm)) cm <- matrix(cm, ncol = f$N)
        out <- data.frame(Temperature = f$T, dFdT = f$y, Fitted_total = f$fitted,
                          Baseline = .dcv_baseline_curve(f$T, p, f$Tc))
        for (k in seq_len(f$N)) out[[sprintf("Peak_%d", k)]] <- cm[, k]
        out$Residual <- f$residuals
        utils::write.csv(out, file, row.names = FALSE)
      })

    # ---- Example on session start ------------------------------------------
    # Sample [2] (HsUCP1 + 1 mM GDP) of the bundled CPM QC export: a shoulder
    # near the apo Tm under the GDP-stabilised peak - the case this tool is for.
    .load_example <- function() {
      cf <- .dcv_example_file()
      if (!is.null(cf)) { next_default_sample("2"); current_file(cf) }
    }
    .example_obs <- shiny::observe({
      .example_obs$destroy()
      tryCatch(.load_example(), error = function(e)
        message("[CPM Deconvolution] example load failed: ", conditionMessage(e)))
    })

    shiny::reactive(dcv_results())
  })
}


# ---- Example data --------------------------------------------------------------
.dcv_example_cache <- new.env(parent = emptyenv())

.dcv_example_file <- function() {
  nm <- "251210_HsUCP1_QC_ug_Screen_Transpose.csv"
  if (!is.null(.dcv_example_cache$path) && file.exists(.dcv_example_cache$path))
    return(data.frame(name = nm, datapath = .dcv_example_cache$path, stringsAsFactors = FALSE))
  app_dir_local <- if (exists("app_dir", envir = globalenv())) get("app_dir", envir = globalenv()) else getwd()
  cands <- unique(c(file.path(app_dir_local, "inst", "examples", "cpm_qc_simple_example.csv"),
                    file.path(getwd(), "inst", "examples", "cpm_qc_simple_example.csv"),
                    file.path("inst", "examples", "cpm_qc_simple_example.csv")))
  src <- cands[file.exists(cands)][1]
  if (is.na(src)) return(NULL)
  tryCatch({
    out <- file.path(tempdir(), paste0("dcv_", nm))
    file.copy(src, out, overwrite = TRUE)
    .dcv_example_cache$path <- out
    data.frame(name = nm, datapath = out, stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}
