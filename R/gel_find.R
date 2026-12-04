################################################################################
#  gel_find.R  --  Finding the ladder, the lanes and the bands (no Shiny)
################################################################################
#
#  Used by all three gel tools. Nothing here is final: the tools show what was found,
#  and every mark can be moved, added or removed, or the whole thing done by hand.
#
#  How it works
#    1. Bands are traced as short level lines: places darker than what is just above
#       AND just below, followed from column to column. The edge of a gel or a tray is
#       dark on one side only, so it isn't taken for a band.
#    2. The ladder is recognised by its spacing. .GEL_SPACING is how far Precision Plus
#       bands run, measured on 13 of the lab's gels; every one fits it to within 0.9% of
#       the ladder's length after a stretch and one gentle bend. A lane is the ladder if
#       its bands fall on that pattern.
#    3. Lanes are the places where bands stack up. A comb cuts evenly spaced wells, so
#       the spacing that explains them best is used to split lanes that touch and to
#       mark the empty ones between.
#
#  Positions are in pixels of the matrix given, from the top left.
#
################################################################################

# Distance run against log10(MW), from 150 kDa (0) to 15 kDa (1).
.GEL_SPACING <- data.frame(mw = c(250, 150, 100, 75, 50, 37, 25, 20, 15, 10), t = c(-0.158, 0, 0.150, 0.253, 0.443, 0.581, 0.765, 0.853, 1, 1.113))
.gel_run <- function(mw) { x <- log10(mw); r <- log10(.GEL_SPACING$mw); f <- stats::splinefun(rev(r), rev(.GEL_SPACING$t), "natural"); f(x) }

# ---- Small tools ----------------------------------------------------------------------
# Average of k x k blocks, to work on a smaller copy.
gel_shrink <- function(m, k) {
  if (k <= 1) { storage.mode(m) <- "double"; return(m) }
  h <- nrow(m) %/% k; w <- ncol(m) %/% k; a <- m[seq_len(h * k), seq_len(w * k)]; dim(a) <- c(k, h * w * k); a <- colMeans(a); dim(a) <- c(h, k, w); a <- aperm(a, c(2, 1, 3)); dim(a) <- c(k, h * w); matrix(colMeans(a), h, w)
}
# Running mean of n rows (an odd number) down each column, with the ends held.
.gel_vmean <- function(m, n) { if (n <= 1) return(m); r <- n %/% 2; h <- nrow(m); z <- rbind(m[rep(1, r + 1), , drop = FALSE], m, m[rep(h, r), , drop = FALSE]); z <- apply(z, 2, cumsum); (z[(2 * r + 2):(h + 2 * r + 1), , drop = FALSE] - z[seq_len(h), , drop = FALSE]) / (2 * r + 1) }
.gel_hmean <- function(m, n) t(.gel_vmean(t(m), n))
.gel_shift <- function(m, d) { h <- nrow(m); m[pmin(h, pmax(1, seq_len(h) + d)), , drop = FALSE] }

# ---- 1. Tracing bands ----------------------------------------------------------------------
# -> one row per piece of band: x0, x1 (its ends), x, y (its middle), w, slope (down per
# pixel to the right), c (how far it stands out), all in the matrix's own units.
# across: how many pixels to average sideways. More finds fainter bands, up to about half a lane.
gel_trace <- function(m, thick = max(3, nrow(m) / 110), across = 5, faint = 1) {
  m <- .gel_hmean(m, 2 * (round(across) %/% 2) + 1); s <- .gel_vmean(m, 3); C <- matrix(-Inf, nrow(m), ncol(m))
  for (d in unique(round(thick * c(0.8, 1.4, 2.2, 3.2)))) C <- pmax(C, s - pmax(.gel_shift(s, -d), .gel_shift(s, d)))        # above both sides, at a few thicknesses
  v <- C[seq(1, length(C), length.out = min(length(C), 1e5))]; noise <- stats::mad(v); rng <- diff(stats::quantile(s[seq(1, length(s), length.out = min(length(s), 1e5))], c(0.02, 0.995), names = FALSE))
  top <- stats::quantile(v, 0.999, names = FALSE); thr <- max(3.5 * noise, 0.012 * rng / faint, 0.02 * top / faint); h <- nrow(s); up <- s[-1, , drop = FALSE] > s[-h, , drop = FALSE]
  P <- which(rbind(FALSE, up[-(h - 1), , drop = FALSE] & !up[-1, , drop = FALSE], FALSE) & C > thr, arr.ind = TRUE); if (!nrow(P)) return(NULL)
  row <- P[, 1]; col <- P[, 2]; id <- integer(nrow(P)); start <- match(seq_len(ncol(s)), col); n <- tabulate(col, ncol(s)); live <- data.frame(id = integer(0), y = numeric(0), x = integer(0)); k <- 0L; ly <- numeric(0); lx <- integer(0); li <- integer(0)
  for (x in seq_len(ncol(s))) {
    ok <- lx >= x - 3; ly <- ly[ok]; lx <- lx[ok]; li <- li[ok]; if (n[x] == 0) next
    j <- start[x] + seq_len(n[x]) - 1L; y <- row[j]; got <- integer(length(y))
    if (length(ly)) { D <- abs(outer(y, ly, "-")); b <- max.col(-D, "first"); hit <- D[cbind(seq_along(y), b)] <= 1.6; hit[hit] <- !duplicated(b[hit]); got[hit] <- li[b[hit]]; ly[b[hit]] <- y[hit]; lx[b[hit]] <- x }
    new <- which(got == 0L); if (length(new)) { got[new] <- k + seq_along(new); k <- k + length(new); ly <- c(ly, y[new]); lx <- c(lx, rep(x, length(new))); li <- c(li, got[new]) }
    id[j] <- got
  }
  w <- tabulate(id, k); keep <- which(w >= max(5, ncol(m) / 160)); if (!length(keep)) return(NULL); g <- factor(id, keep); u <- !is.na(g); g <- g[u]; x <- col[u]; y <- row[u]; cc <- C[P[u, , drop = FALSE]]
  P <- data.frame(g = as.integer(g), x = x, y = y, c = cc)
  if (nlevels(g) > 900) { m <- tapply(cc, g, sum); P <- P[P$g %in% which(m >= sort(m, decreasing = TRUE)[900]), ] }
  S <- .gel_pieces(P); attr(S, "noise") <- noise; S
}
.gel_pieces <- function(P) {
  g <- factor(P$g); x <- P$x; y <- P$y; cc <- P$c; N <- tabulate(g); sum_ <- function(z) as.numeric(rowsum(as.numeric(z), g)); mx <- sum_(x) / N; my <- sum_(y) / N; sx <- sum_(x^2) / N - mx^2; sl <- (sum_(x * y) / N - mx * my) / pmax(sx, 1e-9)
  S <- data.frame(x0 = as.numeric(tapply(x, g, min)), x1 = as.numeric(tapply(x, g, max)), x = mx, y = my, w = as.numeric(tapply(x, g, max)) - as.numeric(tapply(x, g, min)) + 1, slope = ifelse(N >= 8, sl, 0), c = sum_(cc) / N); P$g <- as.integer(g); attr(S, "points") <- P; S
}
# Bands of neighbouring lanes often touch. Cut a piece wider than a lane where it fades; in a
# clear band a shallower dip counts.
gel_split <- function(S, wl, dip = 0.72, clear = TRUE) {
  P <- attr(S, "points"); noise <- attr(S, "noise") %||% 0
  if (is.null(P)) return(S); k <- max(P$g)
  for (i in as.integer(names(which(tapply(P$x, P$g, function(v) diff(range(v)) + 1) > 1.35 * wl)))) {
    u <- which(P$g == i); u <- u[order(P$x[u])]; x <- P$x[u]; v <- P$c[u]; n <- length(u); if (n < 12) next; b <- max(1, round(0.08 * wl)); v <- as.numeric(stats::filter(c(rep(v[1], b), v, rep(v[n], b)), rep(1, 2 * b + 1) / (2 * b + 1)))[b + seq_len(n)]
    cut <- integer(0); dd <- if (clear) max(dip, min(0.84, 1 - 7 * noise / max(stats::median(v), 1e-9))) else dip; m <- which(diff(sign(diff(v))) > 0) + 1L; if (length(m)) for (j in m[order(v[m])]) { l <- max(c(1, cut[cut < j])); e <- min(c(n, cut[cut > j])); if (x[j] - x[l] < 0.45 * wl || x[e] - x[j] < 0.45 * wl) next; if (v[j] < dd * min(max(v[l:j]), max(v[j:e]))) cut <- c(cut, j) }
    if (length(cut)) { z <- findInterval(seq_len(n), sort(cut)); P$g[u[z > 0]] <- k + z[z > 0]; k <- k + max(z) }
  }
  .gel_pieces(P)
}

# ---- 2. The ladder ---------------------------------------------------------------------------
# Which of y (in order) is nearest to each v.
.gel_near <- function(v, y) { i <- findInterval(v, y, all.inside = TRUE); i + (abs(y[i + 1L] - v) < abs(y[i] - v)) }
# How well do bands at heights y (strength c) fit a ladder? Tries placing pairs of bands
# on pairs of the ladder's, then refines with one bend. -> score, and y for each kDa.
.gel_fit_ladder <- function(y, c, mw, h, tol = 0.016) {
  o <- order(y); y <- y[o]; c <- c[o]; n <- length(y); t <- .gel_run(mw); K <- length(mw); if (n < 5 || K < 4) return(NULL); lc <- sqrt(c / stats::median(c)); best <- list(score = -Inf); ref <- which(mw <= 160 & mw >= 14)
  pr <- utils::combn(min(n, 15), 2); if (n > 15) { s <- sort(order(-c)[1:15]); pr <- matrix(s[pr], 2) }
  kp <- utils::combn(K, 2); kp <- kp[, t[kp[2, ]] - t[kp[1, ]] > 0.45, drop = FALSE]
  for (q in seq_len(ncol(kp))) {
    b <- (y[pr[2, ]] - y[pr[1, ]]) / (t[kp[2, q]] - t[kp[1, q]]); a <- y[pr[1, ]] - b * t[kp[1, q]]; ok <- b > 0.12 * h & b < 1.1 * h; if (!any(ok)) next; a <- a[ok]; b <- b[ok]
    Y <- outer(b, t) + a; hit <- matrix(abs(Y - y[.gel_near(Y, y)]) < 2.2 * tol * b, length(a), K)        # loose, before the bend
    s0 <- rowSums(hit) - 0.6 * rowSums(!hit & Y > 0 & Y < h); if (max(s0) < best$score - 1.5 || max(s0) < 3) next; for (i in utils::head(order(-s0), 3)) {
      m <- .gel_near(Y[i, ], y); u <- hit[i, ] & !duplicated(m); if (sum(u) < 5) next; bb <- b[i]
      for (pass in 1:2) { tt <- t[u]; f <- stats::lm.fit(if (sum(u) >= 6) cbind(1, tt, tt^2 - tt) else cbind(1, tt), y[m[u]]); co <- c(f$coefficients, 0)[1:3]; if (abs(co[3]) > 0.25 * co[2] || co[2] <= 0) break; yy <- co[1] + co[2] * t + co[3] * (t^2 - t); m <- .gel_near(yy, y); u <- abs(yy - y[m]) < tol * co[2] & !duplicated(m); if (sum(u) < 5) break; bb <- co[2] }
      if (sum(u) < 5 || abs(co[3]) > 0.25 * co[2] || co[2] <= 0 || any(diff(yy) <= 0)) next
      inside <- yy > 0.005 * h & yy < 0.995 * h; miss <- sum(!u & inside); r <- range(yy[u]); extra <- setdiff(which(y > r[1] - 0.02 * bb & y < r[2] + 0.02 * bb), m[u]); e <- sum(pmin(1, lc[extra] / stats::median(lc[m[u]])))
      res <- sqrt(mean((yy[u] - y[m[u]])^2)) / bb; sc <- sum(u) - 0.8 * miss - 0.55 * e - 60 * res - (if (!u[1]) 0.4 else 0)
      if (sc > best$score) best <- list(score = sc, y = ifelse(u, y[m], NA), fit = yy, n = sum(u), miss = miss, extra = e, res = res, len = bb)
    }
  }
  if (is.finite(best$score)) best else NULL
}
# Lanes are rarely quite upright: the line through a stack of bands.
.gel_line <- function(x, y, w) { f <- function(u) if (sum(u) < 3 || diff(range(y[u])) < 1) c(stats::median(x[u]), 0) else { o <- stats::lm.wfit(cbind(1, y[u]), x[u], w[u]); if (abs(o$coefficients[2]) > 0.3) c(stats::median(x[u]), 0) else o$coefficients }
  u <- rep(TRUE, length(x)); for (i in 1:3) { b <- f(u); r <- abs(x - b[1] - b[2] * y); u <- r <= max(1.5, 2.5 * stats::median(r)) }; unname(b) }

# Ladder bands the trace missed: look for a peak in the lane right where one should be.
.gel_fill_ladder <- function(l, m) {
  for (i in which(!is.finite(l$bands$y))) { y <- l$fit[i]; r <- round(y + c(-1, 1) * 0.04 * l$len); if (r[1] < 3 || r[2] > nrow(m) - 2) next; q <- r[1]:r[2]; x <- round(l$line[1] + l$line[2] * q); hw <- max(1, round(0.28 * l$w)); if (min(x) - hw < 1 || max(x) + hw > ncol(m)) next
    v <- vapply(seq_along(q), function(j) mean(m[q[j], (x[j] - hw):(x[j] + hw)]), 0); u <- abs(q - y) < 0.017 * l$len; if (!any(u)) next; j <- which(u)[which.max(v[u])]; if (j > 1 && j < length(v) && v[j] >= v[j - 1] && v[j] >= v[j + 1] && v[j] - max(min(v[1:j]), min(v[j:length(v)])) > 0.12 * l$depth) { l$bands$y[i] <- q[j]; l$bands$x[i] <- l$line[1] + l$line[2] * q[j]; l$n <- l$n + 1L } }
  l
}
# -> list(score, x (middle of the lane, half way down), lean (across per pixel down), w, bands (mw, x, y)), best
# first; several if there are several gels in the picture.
gel_find_ladder <- function(S, mw, h, w) {
  if (is.null(S)) return(list()); Z <- S[S$w > 0.008 * w & S$w < 0.16 * w & abs(S$slope) < 0.35, ]; if (nrow(Z) < 5) return(list()); Z <- Z[order(-Z$c * Z$w), ]; if (nrow(Z) > 900) Z <- Z[1:900, ]
  L <- list(); tried <- NULL
  for (i in seq_len(min(nrow(Z), 220))) {
    u <- abs(Z$x - Z$x[i]) < 0.45 * Z$w[i] + 0.14 * abs(Z$y - Z$y[i]) & Z$w > 0.45 * Z$w[i] & Z$w < 1.9 * Z$w[i]; if (sum(u) < 5) next
    b <- .gel_line(Z$x[u], Z$y[u], sqrt(Z$c[u])); wd <- Z$w[i]; u <- abs(Z$x - b[1] - b[2] * Z$y) < 0.32 * wd & Z$w > 0.5 * wd & Z$w < 1.8 * wd; if (sum(u) < 5) next
    xm <- b[1] + b[2] * Z$y[i]; if (!is.null(tried) && any(abs(tried[, 1] - b[1]) < 0.2 * wd & abs(tried[, 2] - b[2]) < 0.02 & abs(tried[, 3] - sum(u)) < 2)) next; tried <- rbind(tried, c(b[1], b[2], sum(u)))
    z <- Z[u, ]; z <- z[order(z$y), ]; g <- cumsum(c(TRUE, diff(z$y) > max(2, 0.006 * h))); y <- as.numeric(tapply(seq_len(nrow(z)), g, function(k) stats::weighted.mean(z$y[k], z$c[k]))); cc <- as.numeric(tapply(z$c, g, max)); f <- .gel_fit_ladder(y, cc, mw, h)
    if (!is.null(f)) { k <- vapply(f$y[is.finite(f$y)], function(a) { q <- which(abs(z$y - a) < 0.01 * h + 2); q[which.max(z$c[q] * z$w[q])] }, 0L); rx <- stats::sd(z$x[k] - b[1] - b[2] * z$y[k]) / wd; cv <- stats::sd(z$w[k]) / mean(z$w[k]); f$score <- f$score - 12 * max(0, rx - 0.07) - 5 * max(0, cv - 0.2)
      f$line <- b; f$w <- stats::median(z$w); f$depth <- stats::median(cc); L[[length(L) + 1]] <- f }
  }
  if (!length(L)) return(list()); L <- L[order(-vapply(L, `[[`, 0, "score"))]; out <- list()
  for (f in L) { r <- range(f$fit[is.finite(f$y)]); same <- vapply(out, function(o) { q <- range(o$bands$y, na.rm = TRUE); my <- mean(r); abs(f$line[1] + f$line[2] * my - o$line[1] - o$line[2] * my) < 1.2 * max(f$w, o$w) && min(r[2], q[2]) - max(r[1], q[1]) > 0.2 * min(diff(r), diff(q)) }, TRUE); if (length(out) && any(same)) next
    y <- f$y; out[[length(out) + 1]] <- list(depth = f$depth, score = f$score, conf = max(0, min(1, (f$score - 3) / 5)), n = f$n, res = f$res, line = f$line, lean = f$line[2], w = f$w, len = f$len, x = f$line[1] + f$line[2] * mean(r), fit = f$fit, bands = data.frame(mw = mw, x = f$line[1] + f$line[2] * y, y = y)) }
  out
}

# ---- 3. Lanes ------------------------------------------------------------------------------------
# lad: the ladder, if there is one (its width and lean help, and it is one of the lanes).
# How wide is a lane, with no ladder to say? Cut every piece wherever it clearly fades, however
# short that leaves it, and take the width that most of the signal has.
gel_lane_width <- function(S, w, clear = TRUE) {
  z <- gel_split(S, 0.026 * w, dip = 0.62, clear = clear); z <- z[z$w > 0.011 * w & z$w < 0.22 * w & abs(z$slope) < 0.4, , drop = FALSE]; if (!nrow(z)) return(NULL); m <- z$w * z$c; o <- order(z$w); g <- cumsum(m[o]); q <- z$w[o][which(g >= 0.5 * max(g))[1]]
  u <- z$w > 0.6 * q & z$w < 1.6 * q; stats::weighted.mean(z$w[u], m[u])
}
# -> data.frame(x (at height y0), w, e (how much is in it), filled (an empty lane the spacing calls for))
# S: a trace, or a list of them (a fine one and one averaged across, which sees fainter bands).
gel_find_lanes <- function(S, h, w, lad = NULL, fill = TRUE, width = NULL) {
  if (is.data.frame(S)) S <- list(S); S <- Filter(Negate(is.null), S); if (!length(S)) return(NULL); wl <- if (!is.null(lad)) lad$w else width %||% gel_lane_width(S[[1]], w); if (is.null(wl)) return(NULL)
  S_ <- S; S <- do.call(rbind, lapply(seq_along(S), function(i) { t <- gel_split(S[[i]], wl); t$sure <- pmin(1, pmax(0, t$c / max(attr(S[[i]], "noise") %||% 0, 1e-9) - 3.5) / 5); attr(t, "points") <- NULL; t$t <- i; t })); lean <- if (is.null(lad)) 0 else lad$lean; yr <- if (is.null(lad)) c(0, h) else { r <- range(lad$fit); r + c(-0.1, 0.06) * diff(r) }; y0 <- mean(yr); tl <- .gel_tilt(S, wl)
  Z <- S[S$w > 0.5 * wl & S$w < 1.75 * wl & S$y > yr[1] & S$y < yr[2] & abs(S$slope - tl) < 0.2, ]; if (!nrow(Z)) return(NULL); X <- Z$x - lean * (Z$y - y0); k <- if (is.null(lad)) rep(TRUE, nrow(Z)) else abs(X - lad$line[1] - lad$line[2] * y0) > 0.6 * wl; if (sum(k) < 3) k[] <- TRUE; q <- stats::quantile(Z$c[k], 0.7, names = FALSE); v <- pmin(1, Z$c / (0.3 * q))^0.7 * pmin(1, Z$w / (0.75 * wl)) * Z$sure
  # how many bands sit at each place across the gel
  gx <- seq(1, w, by = max(0.25, wl / 40)); sg <- 0.14 * wl; d <- 0; for (i in unique(Z$t)) { u <- Z$t == i; d <- pmax(d, as.numeric(exp(-0.5 * (outer(gx, X[u], "-") / sg)^2) %*% v[u])) }; k <- which(diff(sign(diff(d))) < 0) + 1L; k <- k[d[k] > 0.45]; if (!length(k)) return(NULL); k <- k[order(-d[k])]; got <- integer(0); for (i in k) if (!length(got) || min(abs(gx[got] - gx[i])) > 0.72 * wl) got <- c(got, i); got <- sort(got); x <- gx[got]; e <- d[got]
  x <- vapply(seq_along(x), function(i) { u <- abs(X - x[i]) < 0.4 * wl; stats::weighted.mean(X[u], v[u]) }, 0)
  if (!is.null(lad)) { xl <- lad$line[1] + lad$line[2] * y0; i <- which.min(abs(x - xl)); if (length(i) && abs(x[i] - xl) < 0.6 * wl) { x[i] <- xl; e[i] <- max(e, 5) } else { x <- c(x, xl); e <- c(e, max(e, 5)) }; o <- order(x); x <- x[o]; e <- e[o] }
  p <- NA; n <- length(x)
  if (n >= 3) {                                                 # the comb's spacing: the one that puts most lanes on whole steps
    dx <- diff(x); C <- unique(round(dx[dx > 0.85 * wl & dx < 3 * wl], 1)); if (length(C)) { P <- sort(unique(as.numeric(outer(C, c(0.97, 1, 1.03))))); a <- x[which.max(e)]; we <- pmin(1, e)
      sc <- vapply(P, function(q) { r <- dx / q; off <- abs(r - round(r)); g <- pmax(0, 1 - (off / 0.2)^2) * (round(r) >= 1) * pmin(we[-n], we[-1]); sum(g / pmax(1, round(r))^0.35) - 0.25 * sum(round(r) - 1) / n }, 0); p <- P[which.max(sc)]
      st <- pmax(1, round(dx / p)); p <- stats::median((dx / st)[abs(dx / p - st) < 0.25]) } }
  if (is.finite(p)) {                                            # weak marks that don't fit the spacing are dust or the edge of the gel
    ok <- rep(TRUE, n); for (i in order(e)) if (e[i] < 1.6 && sum(ok) > 3) { o <- which(ok & seq_along(x) != i); r <- abs(x[o] - x[i]) / p; near <- order(r)[1:min(3, length(r))]; if (min(abs(r[near] - round(r[near]))) > 0.27 || min(r) < 0.6) ok[i] <- FALSE }
    for (side in 1:2) repeat { o <- which(ok); if (length(o) < 4) break; i <- if (side == 1) o[1] else o[length(o)]; nb <- if (side == 1) o[2] else o[length(o) - 1]; if (e[i] < 0.9 && abs(x[i] - x[nb]) > 1.6 * p) ok[i] <- FALSE else break }
    x <- x[ok]; e <- e[ok]; n <- length(x)
    # the last lane on each side: much weaker than its neighbours means the edge of the gel
    Q <- vapply(x, function(a) { u <- abs(X - a) < 0.4 * wl; if (any(u)) max((Z$c * pmin(1, Z$w / wl))[u]) else 0 }, 0); for (side in 1:2) repeat { n <- length(x); if (n < 5) break; i <- if (side == 1) 1L else n; nb <- if (side == 1) 2:4 else n - 1:3; if (Q[i] < 0.1 * stats::median(Q[nb])) { x <- x[-i]; e <- e[-i]; Q <- Q[-i] } else break }
    n <- length(x)
  }
  f <- rep(FALSE, n); if (fill && is.finite(p) && n > 1) { dx <- diff(x); for (i in which(dx > 1.55 * p)) { st <- round(dx[i] / p); if (st > 1 && st < 9) { x <- c(x, x[i] + dx[i] * seq_len(st - 1) / st); e <- c(e, rep(0, st - 1)); f <- c(f, rep(TRUE, st - 1)) } }; o <- order(x); x <- x[o]; e <- e[o]; f <- f[o] }
  out <- data.frame(x = x, e = e, filled = f); out$w <- if (is.finite(p)) min(0.95 * p, 1.15 * wl) else 1.15 * wl; attr(out, "pitch") <- p; attr(out, "y0") <- y0; attr(out, "lean") <- lean
  M <- gel_split(S_[[1]], 0.026 * w, dip = 0.62); M <- M[M$y > yr[1] & M$y < yr[2] & M$w > 0.01 * w, ]; XM <- M$x - lean * (M$y - y0); m <- M$w * M$c; inl <- if (n && nrow(M)) vapply(seq_along(XM), function(i) M$w[i] < 1.6 * wl && M$w[i] > 0.6 * wl && min(abs(x[!f] - XM[i])) < 0.3 * wl, TRUE) else FALSE; dx <- if (is.finite(p) && length(x) > 1) diff(x) / p else 1        # judged on the bands cut as finely as they can be
  attr(out, "cover") <- sum(m[inl]) / sum(m) * (1 - min(0.6, 2 * mean(abs(dx - round(dx))))) * (1 - 0.6 * mean(f)) * min(1, sum(!f) / 4); out
}
# Leaves out lanes beyond the edge of a membrane, where the ground is nothing like it is beside the
# ladder, and weak ones beyond a step in the ground at the edge of a gel.
.gel_on_gel <- function(N, lad, m) {
  if (is.null(lad) || !NROW(N)) return(N); y0 <- attr(N, "y0"); r <- range(lad$fit); q <- seq(max(1, r[1]), min(nrow(m), r[2]), length.out = 60); g <- function(x, at = 0.5) { k <- round(x + lad$lean * (q - y0)); u <- k >= 1 & k <= ncol(m); if (sum(u) < 20) NA else stats::quantile(m[cbind(round(q[u]), k[u])], at, names = FALSE) }
  b <- vapply(N$x, g, 0); l <- g(lad$line[1] + lad$line[2] * y0); n <- nrow(N); out <- rep(FALSE, n)
  if (n > 5) { lo <- vapply(N$x, g, 0, at = 0.2); d <- abs(diff(lo)); td <- stats::median(d, na.rm = TRUE); st <- which(d > 5 * td & d > 0.04 * lad$depth); for (i in st) { if (i < n / 2 && all(N$e[1:i] < 0.6 * stats::median(N$e[!N$filled]))) out[1:i] <- TRUE; if (i >= n / 2 && all(N$e[(i + 1):n] < 0.6 * stats::median(N$e[!N$filled]))) out[(i + 1):n] <- TRUE } }
  k <- is.finite(b) & abs(b - l) < 5 * lad$depth & !out; if (!any(k)) return(N); A <- attributes(N)[c("pitch", "y0", "lean")]; k <- seq_along(k) %in% min(which(k & !N$filled), nrow(N)):max(which(k & !N$filled), 1) & k; N <- N[k, , drop = FALSE]; for (a in names(A)) attr(N, a) <- A[[a]]; N
}
# The slope most bands share (down per pixel to the right).
.gel_tilt <- function(S, wl) { z <- S[S$w > 0.5 * wl & S$w < 3 * wl & abs(S$slope) < 0.3, ]; if (nrow(z) < 3) return(0); o <- order(z$slope); g <- cumsum((z$w * sqrt(z$c))[o]); z$slope[o][which(g >= 0.5 * max(g))[1]] }

# ---- Everything, on one picture ---------------------------------------------------------------------
# m: signal, high = band, about 600-1100 px across. mw: the ladder's kDa, top first. width: of a lane, if
# it is known from another picture of the same membrane.
# -> ladders (best first; more than one if there are several gels), lanes, tilt (degrees, down to the right)
gel_find <- function(m, mw, ladder = TRUE, width = NULL) {
  h <- nrow(m); w <- ncol(m); S <- gel_trace(m); L <- if (ladder && !is.null(S)) gel_find_ladder(S, mw, h, w) else list(); cf <- function(L) if (length(L)) L[[1]]$conf else 0
  if (ladder && cf(L) < 0.75) for (a in c(w / 60, w / 34)) { S2 <- gel_trace(m, across = a, faint = 2.5); L2 <- if (is.null(S2)) list() else gel_find_ladder(S2, mw, h, w); if (cf(L2) > max(0.55, cf(L) + 0.03)) { L <- L2; S <- S2 } }
  L <- Filter(function(l) l$conf > 0.4, L); L <- lapply(L, .gel_fill_ladder, m = m); l1 <- if (length(L)) L[[1]]; if (is.null(S)) return(list(ladders = list(), lanes = NULL, tilt = 0))
  N <- NULL; S1 <- gel_trace(m); wl <- NULL; best <- -1; for (q in if (!is.null(l1)) l1$w else if (!is.null(width)) width else unique(c(gel_lane_width(S, w), gel_lane_width(S, w, clear = FALSE)))) {
    S2 <- gel_trace(m, across = 0.4 * q, faint = 2.5) %||% S; N2 <- gel_find_lanes(list(S1, S2), h, w, l1, width = q); cv <- attr(N2, "cover") %||% 0; if (cv > best) { best <- cv; N <- N2; S <- S2; wl <- q } }
  if (!is.null(wl)) { N <- .gel_on_gel(N, l1, m)
    if (is.null(l1) && NROW(N) && (nrow(N) > 21 || mean(N$filled) > (if (is.null(width)) 0.45 else 0.7))) N <- NULL }                 # not a comb
  list(ladders = L, lanes = N, tilt = if (is.null(wl)) 0 else atan(.gel_tilt(S, wl)) * 180 / pi, trace = S)
}
