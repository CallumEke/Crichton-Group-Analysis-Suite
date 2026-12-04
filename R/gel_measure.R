################################################################################
#  gel_measure.R  --  Molecular weights and band volumes (no Shiny)
################################################################################
#
#  Used by MW estimation (R/ws_mw.R) and Densitometry (R/ws_dens.R).
#
#  Coordinates. Marks are kept in pixels of the image as opened, so cropping and
#  straightening never move them. Measuring is done in "view" pixels: the same size, but
#  after the crop and rotation, so a straightened band is level. g is an image from
#  gel_open(); p its crop and rotation (.gel_panel() in R/gel_figure.R).
#
#  A lane is a line from top to bottom with a width: x, y (top), x2, y2 (bottom), w.
#
################################################################################

# ---- Between the image and the view ---------------------------------------------------------
gel_to_view <- function(p, x, y) { v <- .gel_view(p); m <- .gel_to_canvas(p, x, y); list(x = m$x - v[1], y = m$y - v[2]) }
gel_from_view <- function(p, x, y) { v <- .gel_view(p); .gel_from_canvas(p, v[1] + x, v[2] + y) }
# Is one gel small enough in its photo to be worth cropping to?
gel_box_small <- function(p, boxes) length(boxes) == 1 && is.null(p$crop) && boxes[[1]][["w"]] * boxes[[1]][["h"]] < 0.6
# Where a lane's middle is at each height of the view.
gel_lane_x <- function(p, l, v) { a <- gel_to_view(p, l$x, l$y); b <- gel_to_view(p, l$x2, l$y2); if (abs(b$y - a$y) < 1) return(rep(a$x, length(v))); a$x + (v - a$y) * (b$x - a$x) / (b$y - a$y) }
# The image's numbers at any points (between pixels: by proportion).
.gel_sample <- function(m, x, y) {
  h <- nrow(m); w <- ncol(m); x <- pmin(w, pmax(1, x + 0.5)); y <- pmin(h, pmax(1, y + 0.5)); i <- pmin(h - 1L, as.integer(y)); j <- pmin(w - 1L, as.integer(x)); fy <- y - i; fx <- x - j; k <- i + (j - 1L) * h
  (1 - fx) * ((1 - fy) * m[k] + fy * m[k + 1L]) + fx * ((1 - fy) * m[k + h] + fy * m[k + h + 1L])
}
# A small copy of what is shown, for gel_find(). -> list(m, k): k view pixels to each of its own.
gel_small <- function(g, p, size = 1000) {
  v <- .gel_view(p); k <- max(1L, as.integer(round(max(v[3:4]) / size))); s <- k; M <- gel_shrink(g$sig, s); w <- max(20, floor(v[3] / k)); h <- max(20, floor(v[4] / k)); x <- rep((seq_len(w) - 0.5) * k, each = h); y <- rep((seq_len(h) - 0.5) * k, w); q <- gel_from_view(p, x, y)
  list(m = matrix(.gel_sample(M, q$x / s, q$y / s), h, w), k = k)
}
# What gel_find() found, back in pixels of the image. -> list(lanes, ladder (mw, x, y), conf, turn (degrees
# that would straighten it), gels (how many in the picture), boxes (round each of them))
gel_auto <- function(g, p, mw, ladder = TRUE, width = NULL) {
  s <- gel_small(g, p); f <- gel_find(s$m, mw, ladder = ladder, width = if (!is.null(width)) width / s$k); back <- function(x, y) gel_from_view(p, x * s$k, y * s$k); H <- nrow(s$m); out <- list(lanes = NULL, ladder = NULL, conf = 0, turn = 0, tilt = f$tilt, gels = length(f$ladders), boxes = list())
  L <- if (length(f$ladders)) f$ladders[[1]]; if (!is.null(L)) { q <- back(L$bands$x, L$bands$y); out$ladder <- data.frame(mw = mw, x = q$x, y = q$y); out$conf <- L$conf }
  N <- f$lanes; if (NROW(N)) { y0 <- attr(N, "y0"); le <- attr(N, "lean"); r <- if (is.null(L)) c(0.03, 0.97) * H else { z <- range(L$fit); z + c(-0.1, 0.05) * diff(z) }; r <- c(max(0.5, r[1]), min(H - 0.5, r[2])); a <- back(N$x + le * (r[1] - y0), rep(r[1], nrow(N))); b <- back(N$x + le * (r[2] - y0), rep(r[2], nrow(N)))
    xl <- if (!is.null(L)) L$line[1] + L$line[2] * y0 else NA; out$lanes <- data.frame(x = a$x, y = a$y, x2 = b$x, y2 = b$y, w = N$w * s$k, empty = N$filled, ladder = if (is.null(L)) FALSE else seq_len(nrow(N)) == which.min(abs(N$x - xl))) }
  # Turned if the bands and the ladder's lane both say so, by the smaller of the two angles.
  if (!is.null(out$ladder)) { q <- gel_to_view(p, out$ladder$x, out$ladder$y); k <- is.finite(q$y); if (sum(k) > 3) { lean <- -atan(stats::coef(stats::lm(q$x[k] ~ q$y[k]))[[2]]) * 180 / pi; if (lean * f$tilt > 0 && min(abs(lean), abs(f$tilt)) > 0.6) out$turn <- round(-sign(lean) * min(abs(lean), abs(f$tilt)), 1) } }
  # one box for each gel in the photo, to crop to (fractions of what is shown)
  out$boxes <- lapply(f$ladders, function(l) { W <- ncol(s$m); y <- range(l$fit); y <- c(max(0, y[1] - 0.3 * diff(y)), min(H, y[2] + 0.14 * diff(y))); Z <- f$trace; u <- Z$y > y[1] & Z$y < y[2] & Z$w > 0.5 * l$w & Z$w < 2 * l$w & abs(Z$slope) < 0.3; x <- c(l$x, Z$x[u]); e <- vapply(f$ladders, function(o) if (identical(o, l) || max(y[1], min(o$fit)) > min(y[2], max(o$fit))) NA_real_ else o$x, 0)
    lo <- max(c(0, (e[!is.na(e) & e < l$x] + l$w * 6))); hi <- min(c(W, e[!is.na(e) & e > l$x] - 1.3 * l$w)); x <- range(x[x >= min(lo, l$x) & x <= max(hi, l$x)]) + c(-1.3, 1.3) * l$w; c(x = max(0, x[1]) / W, y = y[1] / H, w = (min(W, x[2]) - max(0, x[1])) / W, h = diff(y) / H) })
  out
}

# ---- Lane profiles ----------------------------------------------------------------------------
# The average across a lane at every height of the view, at full depth.
#   v, y      height and signal;  n  pixels across
#   cut       share of those pixels that are off the scale
gel_profile <- function(g, p, l) {
  V <- .gel_view(p); v <- seq(0.5, V[4] - 0.5, by = 1); cx <- gel_lane_x(p, l, v); n <- max(3L, as.integer(round(l$w))); off <- seq(-(n - 1) / 2, (n - 1) / 2, by = 1)
  get <- function(o) { q <- gel_from_view(p, rep(cx, length(o)) + rep(o, each = length(v)), rep(v, length(o))); list(m = matrix(.gel_sample(g$sig, q$x, q$y), length(v)), ok = matrix(q$x >= 0 & q$y >= 0 & q$x <= g$W & q$y <= g$H, length(v))) }
  a <- get(off); cut <- if (is.na(g$full)) 0 else rowMeans(a$m >= g$full * (if (g$kind == "raw") 0.9999 else 0.9961))
  list(v = v, y = rowMeans(a$m), n = n, cut = cut, ok = rowMeans(a$ok) > 0.5)
}
.gel_smooth <- function(y, k) { k <- 2 * (k %/% 2) + 1; if (k < 3) return(y); r <- k %/% 2; n <- length(y); z <- cumsum(c(0, rep(y[1], r), y, rep(y[n], r))); (z[(k + 1):(n + k)] - z[seq_len(n)]) / k }
# Lowest (or highest) of the k readings from each one on, by doubling: quick for a wide window.
.gel_run_ext <- function(z, k, f) { w <- 1L; while (2L * w <= k) { n <- length(z); z <- f(z[seq_len(n - w)], z[seq_len(n - w) + w]); w <- 2L * w }; if (w < k) { n <- length(z); d <- k - w; z <- f(z[seq_len(n - d)], z[seq_len(n - d) + d]) }; z }
# Rolling ball: the highest level a window of 2r+1 readings fits under, everywhere.
.gel_ball <- function(y, r) { n <- length(y); r <- min(as.integer(round(r)), (n - 1L) %/% 2L); if (r < 1L) return(y); g <- function(z, f) .gel_run_ext(c(rep(z[1], r), z, rep(z[n], r)), 2L * r + 1L, f); g(g(.gel_smooth(y, 3), pmin), pmax) }
# The ground under a lane. Where the background slopes, a flat-bottomed ball climbs into the side of a band, so
# the slope is taken off first. And it rests on the lowest readings, under the noise, so an empty lane would read as
# a little protein: raise it by how far the quiet readings lie above it.
.gel_trend <- function(b, k) { n <- length(b); k <- min(2L * as.integer(k) + 1L, 2L * ((n - 2L) %/% 2L) + 1L); if (k < 3) return(b); r <- k %/% 2L; e <- c(2 * b[1] - rev(b[1 + seq_len(r)]), b, 2 * b[n] - rev(b[n - seq_len(r)])); z <- cumsum(c(0, e)); (z[(k + 1):(n + k)] - z[seq_len(n)]) / k }
.gel_ground <- function(y, r) { b <- .gel_ball(y, r); for (i in 1:2) { t <- .gel_trend(.gel_trend(b, r), r / 2); b <- t + .gel_ball(y - t, r) }; d <- y - b; s <- .gel_noise(y); q <- d[d < stats::quantile(d, 0.5, names = FALSE) + 2 * s & d < 6 * s]; if (length(q) < 20) return(b); b + min(stats::median(q), 4 * s) }
.gel_noise <- function(y) { d <- diff(y); s <- stats::mad(d) / sqrt(2); if (is.finite(s) && s > 0) s else stats::sd(d) / sqrt(2) }

# How much an empty stretch of lane goes up and down over the size of a band. Neighbouring pixels are often alike
# (the camera bins them), so noise from one pixel to the next says too little.
.gel_ripple <- function(d) { q <- d[is.finite(d)]; q <- q[q <= stats::quantile(q, 0.7, names = FALSE)]; max(1.4826 * stats::median(abs(q - stats::median(q))) * 1.35, 1e-9) }
# Bands in a profile. -> v (the top of the peak, between readings), h (above the ground), prom
# (above the higher of the two valleys beside it), a, b (where it ends), snr (prom over the ripple).
gel_bands <- function(pr, thick, least = 0.08, from = -Inf, to = Inf) {
  none <- data.frame(v = numeric(0), h = numeric(0), prom = numeric(0), a = numeric(0), b = numeric(0), snr = numeric(0)); y <- .gel_smooth(pr$y, max(3, thick / 4)); n <- length(y); k <- which(diff(sign(diff(y))) < 0) + 1L; base <- .gel_ball(y, round(3 * thick)); h <- y - base; rip <- .gel_ripple(h); floor_ <- 4 * rip
  k <- k[h[k] > floor_]; k <- k[pr$v[k] >= from & pr$v[k] <= to]; if (!length(k)) return(none); k <- k[h[k] > 0.5 * least * max(h[k])]
  z <- t(vapply(k, function(i) { w <- max(1L, i - 400L):min(n, i + 400L); l <- w[w < i & y[w] > y[i]]; l <- if (length(l)) l[length(l)] else w[1]; e <- w[w > i & y[w] > y[i]]; e <- if (length(e)) e[1] else w[length(w)]; a <- l - 1L + which.min(y[l:i]); b <- i - 1L + which.min(y[i:e])
    d <- y[i - 1] - 2 * y[i] + y[i + 1]; s <- if (d < 0) max(-1, min(1, 0.5 * (y[i - 1] - y[i + 1]) / d)) else 0; c1 <- y[i] - 0.94 * (y[i] - y[a]); c2 <- y[i] - 0.94 * (y[i] - y[b]); q <- a:i; a2 <- q[max(which(y[q] <= c1), 1L)]; q <- i:b; a3 <- q[min(which(y[q] <= c2), length(q))]
    c(pr$v[i] + s, h[i], y[i] - max(y[a], y[b]), pr$v[a2], pr$v[a3], (y[i] - max(y[a], y[b])) / rip) }, numeric(6))); z <- stats::setNames(as.data.frame(z), names(none)); z[z$prom > max(floor_, least * max(z$prom)), , drop = FALSE]
}
# The band nearest a click, or the darkest place there.
gel_snap <- function(pr, v, reach) { y <- .gel_smooth(pr$y, max(3, reach / 6)); u <- which(abs(pr$v - v) <= reach); if (length(u) < 5) return(v); k <- u[u > 1 & u < length(y)]; k <- k[y[k] >= y[k - 1] & y[k] >= y[k + 1]]; if (!length(k)) return(v); pk <- k[which.max((y[k] - min(y[u])) * exp(-0.5 * ((pr$v[k] - v) / (0.6 * reach))^2))]; pr$v[pk] }

# ---- Molecular weight ---------------------------------------------------------------------------------
# log10(MW) against distance. Tested by hiding each band of 13 of the lab's ladders and
# predicting it from the rest: a straight line is typically 4.6% out (worst 15.5%), a cubic
# 1.8% (worst 8.8%). "auto" uses a cubic when there are enough bands to support one.
gel_mw_fit <- function(v, mw, degree = "auto") {
  k <- is.finite(v) & is.finite(mw) & mw > 0; v <- v[k]; mw <- mw[k]; n <- length(v); if (n < 3) return(NULL); dg <- if (identical(degree, "auto")) (if (n >= 7) 3L else if (n >= 5) 2L else 1L) else min(as.integer(degree), n - 2L); m <- mean(v); s <- stats::sd(v); if (s <= 0) return(NULL); z <- (v - m) / s; l <- log10(mw)
  one <- function(z, l, d) stats::lm.fit(outer(z, 0:d, "^"), l)$coefficients; at <- function(co, q) as.numeric(outer(q, seq_along(co) - 1, "^") %*% co); falls <- function(co) all(diff(at(co, seq(min(z), max(z), length.out = 80))) < 0)
  co <- one(z, l, dg); while (!falls(co) && dg > 1) { dg <- dg - 1L; co <- one(z, l, dg) }              # a curve that turns back on itself is no calibration
  hid <- vapply(seq_len(n), function(i) if (n - 1 < dg + 1) NA_real_ else 10^at(one(z[-i], l[-i], dg), z[i]), 0); e <- 100 * (hid / mw - 1); inner <- v > min(v) & v < max(v); r2 <- 1 - sum((l - at(co, z))^2) / sum((l - mean(l))^2)
  list(degree = dg, n = n, range = range(v), mw = range(mw), predict = function(q) 10^at(co, (q - m) / s), bands = data.frame(v = v, mw = mw, hidden = hid, error = e, inner = inner), typical = stats::median(abs(e[inner]), na.rm = TRUE), worst = max(abs(e[inner]), na.rm = TRUE), r2 = r2)
}

# ---- Band volumes ------------------------------------------------------------------------------------------
# One band across all lanes. Each lane's box is centred on its own band: near `at` (where it was
# pointed to, in one lane), along the line the clear bands make across the gel. Lanes with no
# band get a box where it would be, so an empty lane reads about nothing.
gel_row <- function(P, x, at, lane, height, thick, moved = NULL) {
  n <- length(P); H <- height; rip <- vapply(P, function(q) .gel_ripple(.gel_smooth(q$y, max(3, thick / 4)) - .gel_ball(q$y, 3 * thick)), 0); pk <- function(i, v, reach) { b <- gel_bands(P[[i]], thick, 0.02, v - reach, v + reach); if (!nrow(b)) return(c(NA, 0)); j <- which.max(b$prom * exp(-0.5 * ((b$v - v) / (0.7 * reach))^2)); c(b$v[j], b$prom[j] / rip[i]) }
  Z <- matrix(NA_real_, n, 2); Z[lane, ] <- { a <- pk(lane, at, 0.6 * H); if (is.na(a[1])) c(at, 1) else a }; pred <- Z[lane, 1]
  for (side in list(if (lane < n) (lane + 1):n else integer(0), if (lane > 1) (lane - 1):1 else integer(0))) { last <- lane; sl <- 0; for (i in side) { v <- Z[last, 1] + sl * (x[i] - x[last]); a <- pk(i, v, 0.7 * H * min(1.6, 1 + 0.15 * abs(i - last))); if (is.finite(a[1]) && a[2] > 5) { sl <- 0.5 * sl + 0.5 * (a[1] - Z[last, 1]) / (x[i] - x[last]); Z[i, ] <- a; last <- i } } }
  k <- which(is.finite(Z[, 1])); v <- Z[, 1]; w <- pmin(Z[k, 2], 40)
  f <- if (length(k) >= 5) stats::lm(v[k] ~ stats::poly(x[k], 2, raw = TRUE), weights = w) else if (length(k) >= 2 && diff(range(x[k])) > 0) stats::lm(v[k] ~ x[k], weights = w); fit <- if (is.null(f)) rep(v[lane], n) else { co <- stats::coef(f); co[is.na(co)] <- 0; as.numeric(outer(x, seq_along(co) - 1, "^") %*% co) }
  if (length(k) >= 4) { r <- v - fit; s <- max(0.12 * H, stats::median(abs(r[k]))); v[k][abs(r[k]) > 3.5 * s & k != lane & Z[k, 2] < 20] <- NA }       # a stray band, not this one
  # an empty lane: along the line between its neighbours
  for (i in which(!is.finite(v))) { o <- which(is.finite(v)); v[i] <- if (length(o) > 1 && x[i] > min(x[o]) && x[i] < max(x[o])) stats::approx(x[o], v[o], x[i])$y else { q <- o[order(abs(x[o] - x[i]))][seq_len(min(4, length(o)))]; sl <- if (length(q) > 2) stats::cov(x[q], v[q]) / stats::var(x[q]) else 0; v[q[1]] + sl * (x[i] - x[q[1]]) } }
  found <- is.finite(Z[, 1]); if (!is.null(moved)) for (i in which(is.finite(moved))) { v[i] <- moved[i]; found[i] <- TRUE }
  data.frame(v = v, found = found)
}
# Signal in a box above the ground. method: "ball" (rolling ball along the lane), "line" (straight
# between the box's ends) or "none". ripple: what to judge the peak against, from gel_quiet(). -> volume, snr (peak over noise), cut (% of the band's pixels off the scale)
# The ripple in the gel's quietest lanes, the fair measure for a lane crowded with other bands too.
gel_quiet <- function(P, height) { z <- vapply(P, function(q) .gel_ripple(.gel_smooth(q$y - .gel_ground(q$y, 3 * height), max(3, height / 5))), 0); stats::quantile(z, 0.25, names = FALSE) }
gel_volume <- function(pr, v, height, method = "ball", radius = 50, ripple = NULL) {
  u <- which(abs(pr$v - v) <= height / 2); if (length(u) < 3) return(c(volume = NA, snr = NA, cut = NA)); y <- pr$y; b <- pr$ground %||% (if (method == "ball") .gel_ground(y, max(radius, ceiling(0.75 * height))) else NULL)
  if (method == "line") { e <- max(2L, length(u) %/% 10); q <- u; h <- c(seq_len(e), length(u) - seq_len(e) + 1L); x <- stats::lm.fit(cbind(1, h), y[q[h]])$coefficients; b <- rep(NA_real_, length(y)); b[q] <- x[1] + x[2] * seq_along(q) } else if (method == "none") b <- rep(0, length(y))
  all <- .gel_smooth(y - ifelse(is.finite(b), b, .gel_ground(y, 3 * height)), max(3, height / 5)); d <- y[u] - b[u]; s <- .gel_smooth(d, max(3, height / 8)); top <- max(s); bright <- d > 0.25 * top; c(volume = sum(d) * pr$n, snr = max(all[u]) / (ripple %||% .gel_ripple(all)), cut = 100 * if (any(bright)) mean(pr$cut[u][bright]) else 0)
}
# Everything in the lane that stands above a very wide rolling ball, for "% of its lane": all the bands
# and most of a smear.
gel_lane_total <- function(pr, from, to) { u <- pr$v >= from & pr$v <= to & pr$ok; if (sum(u) < 30) return(NA_real_); y <- pr$y[u]; sum(pmax(y - .gel_ground(y, 0.16 * sum(u)), 0)) * pr$n - 0.4 * .gel_noise(y) * sum(u) * pr$n }

# ---- Standards --------------------------------------------------------------------------------------------------
# Amount against volume. "power": a straight line on log axes (signal rises as amount^k), which holds over
# a wide range and can't give a negative amount. "line": through the standards, for a narrow range.
gel_standard <- function(amount, volume, model = "power") {
  k <- is.finite(amount) & is.finite(volume) & amount > 0 & volume > 0; a <- amount[k]; v <- volume[k]; n <- length(a); if (n < 2 || length(unique(a)) < 2) return(NULL)
  fit <- function(a, v) if (model == "line") { f <- stats::lm(v ~ a, weights = 1 / a); co <- stats::coef(f); if (co[2] <= 0) return(NULL); list(sig = function(q) co[1] + co[2] * q, amt = function(s) (s - co[1]) / co[2], co = co) } else { f <- stats::lm(log10(v) ~ log10(a)); co <- stats::coef(f); if (co[2] <= 0) return(NULL); list(sig = function(q) 10^(co[1] + co[2] * log10(q)), amt = function(s) ifelse(s > 0, 10^((log10(pmax(s, 1e-12)) - co[1]) / co[2]), 0), co = co) }
  f <- fit(a, v); if (is.null(f)) return(NULL); hid <- vapply(seq_len(n), function(i) { if (length(unique(a[-i])) < 2) return(NA_real_); q <- fit(a[-i], v[-i]); if (is.null(q)) NA_real_ else q$amt(v[i]) }, 0); e <- 100 * (hid / a - 1); p <- f$amt(v); lg <- log10(v); r2 <- if (model == "line") 1 - sum((v - f$sig(a))^2) / sum((v - mean(v))^2) else 1 - sum((lg - log10(f$sig(a)))^2) / sum((lg - mean(lg))^2)
  list(model = model, n = n, predict = f$amt, signal = f$sig, range = range(a), vrange = range(v), power = if (model == "power") unname(f$co[2]) else NA_real_, r2 = r2, typical = stats::median(abs(e), na.rm = TRUE), points = data.frame(amount = a, volume = v, hidden = hid, error = e))
}
