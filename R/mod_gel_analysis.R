################################################################################
#  mod_gel_analysis.R  --  Gel: Analysis (Shiny module)
################################################################################
#
#  Sibling of mod_gel.R (Gel: Annotate). That tool labels gels for publication;
#  this one measures them.
#
#  Part 1 of 2 - ladder calibration & MW estimation:
#    - Click the well line and dye front (1 point = level, 2 points = tilted)
#    - Click ladder bands; kDa are assigned automatically from the preset
#    - Click sample bands to read off MW with a prediction interval
#
#  IMAGE HANDLING IS COPIED FROM mod_gel.R AND MUST STAY THAT WAY.
#  The image is held as a magick object in state$image and drawn with
#  as.raster(), exactly as the annotator does, in a bottom-up coordinate
#  frame (y = 0 at the bottom of the image). Markers are stored in those
#  same plot coordinates, so no conversion happens on the display path.
#
#  The one place a numeric matrix is needed is band-centre snapping, and
#  that reshape is easy to get wrong: magick's image_data() reports its
#  dims as (channels, width, height) but its memory order is y-fastest,
#  so the correct reconstruction is
#      matrix(v, nrow = height, ncol = width)
#  which was checked pixel-for-pixel against an independent decoder.
#  A transpose here silently scrambles the image into horizontal streaks.
#  .gelan_signal_matrix() is the only function allowed to do this.
#
#  Part 2 (densitometry) will attach as a second mode and reuse
#  state$image / state$sig unchanged.
#
#  Packages beyond global.R's existing set: DT only (already styled in
#  custom.css). Part 2 will want {tiff} for full-depth 16-bit reads, but
#  nothing needs it yet, so it isn't declared.
#
################################################################################

# Ladder presets - apparent MW in kDa, top of gel -> bottom. Prestained
# ladders migrate differently between buffer systems; check the lot datasheet.
.GELAN_LADDER_PRESETS <- list(
  precision  = c(250, 150, 100, 75, 50, 37, 25, 20, 15, 10),
  pageruler  = c(180, 130, 100, 70, 55, 40, 35, 25, 15, 10),
  pagerulerp = c(250, 130, 100, 70, 55, 35, 25, 15, 10),
  prestained = c(250, 190, 135, 100, 80, 58, 46, 32, 22, 17, 11),
  spectra    = c(260, 140, 100, 70, 50, 40, 35, 25, 15, 10),
  broad      = c(200, 116.25, 97.4, 66.2, 45, 31, 21.5, 14.4, 6.5),
  custom     = numeric(0)
)


# -- Signal matrix -------------------------------------------------------------
# Grayscale matrix indexed [row = image row from the top, col = x], 0-1,
# with high values meaning "band". See the header note on the reshape.
.gelan_signal_matrix <- function(img, dark_bands = TRUE) {
  info <- magick::image_info(img)
  g <- magick::image_convert(img, colorspace = "Gray")
  v <- as.integer(magick::image_data(g, channels = "gray"))
  mat <- matrix(v, nrow = info$height, ncol = info$width) / 255
  # A saturated band is clipped at the end of the range the BAND sits at:
  # pure black for dark-on-light (Coomassie, film), pure white for
  # light-on-dark (fluorescence). Checking white regardless of polarity
  # meant clipped Coomassie cores were never flagged.
  sat_mask <- if (isTRUE(dark_bands)) mat <= 1e-9 else mat >= (1 - 1e-9)
  list(sig     = if (isTRUE(dark_bands)) 1 - mat else mat,
       sat     = mean(sat_mask),
       # Kept as a mask, not just a fraction: densitometry needs to know
       # whether a specific band is clipped, and averaging a lane profile
       # hides a saturated core completely.
       raw_max = sat_mask)
}

# Snap a click to the intensity-weighted band centre. Takes and returns
# bottom-up plot coordinates; converts to image rows internally.
.gelan_snap_y <- function(sig, x, y, img_h, half = 15, half_w = 5) {
  if (is.null(sig)) return(y)
  row <- round(img_h - y); x <- round(x)
  if (is.na(row) || is.na(x)) return(y)
  rows <- seq(max(1, row - half), min(nrow(sig), row + half))
  cols <- seq(max(1, x - half_w), min(ncol(sig), x + half_w))
  if (length(rows) < 3L) return(y)
  prof <- rowMeans(sig[rows, cols, drop = FALSE])
  prof <- prof - min(prof)
  if (sum(prof) <= .Machine$double.eps) return(y)
  img_h - (sum(rows * prof) / sum(prof))
}


# -- Geometry (all in bottom-up plot coordinates) ------------------------------

# y of a reference line at given x. One point = horizontal; two = tilted.
.gelan_line_y <- function(pts, x) {
  n <- if (is.null(pts)) 0L else nrow(pts)
  if (n == 0L) return(rep(NA_real_, length(x)))
  if (n == 1L) return(rep(pts$y[1], length(x)))
  p <- pts[order(pts$x), ]
  p <- p[c(1L, nrow(p)), ]
  if (diff(p$x) == 0) return(rep(mean(p$y), length(x)))
  p$y[1] + (x - p$x[1]) * diff(p$y) / diff(p$x)
}

# Relative mobility. The well sits above the dye front, so in a bottom-up
# frame y_well > y_front and Rf grows as a band migrates down the gel.
.gelan_rf <- function(x, y, well_pts, front_pts) {
  y0 <- .gelan_line_y(well_pts, x)
  y1 <- .gelan_line_y(front_pts, x)
  ifelse(is.finite(y0) & is.finite(y1) & (y0 - y1) != 0,
         (y0 - y) / (y0 - y1), NA_real_)
}

# Assign preset kDa top-to-bottom and keep the frame in that order. Bands
# whose kDa the user typed by hand (manual = TRUE) keep their value unless
# keep_manual = FALSE, which is used when the user picks a different ladder.
.gelan_apply_preset <- function(lad, mws, keep_manual = TRUE) {
  if (!nrow(lad)) return(lad)
  lad <- lad[order(-lad$y), , drop = FALSE]     # top of gel first
  if (is.null(lad$manual) || !isTRUE(keep_manual)) lad$manual <- FALSE
  vals <- rep(NA_real_, nrow(lad))
  n <- min(nrow(lad), length(mws))
  if (n > 0) vals[seq_len(n)] <- mws[seq_len(n)]
  lad$mw[!lad$manual] <- vals[!lad$manual]
  lad
}


# -- Publication export --------------------------------------------------------

# Human-readable fit equation, e.g. "log10(MW) = 2.418 - 1.394*Rf".
# Deliberately plain ASCII: this string ends up in a PNG rendered by
# whatever graphics device the user's machine provides, and superscripts
# are the first thing to turn into tofu on a bare Windows device.
.gelan_eqn_text <- function(f) {
  co  <- unname(stats::coef(f))
  fmt <- function(v) formatC(abs(v), digits = 4, format = "g")
  s   <- formatC(co[1], digits = 4, format = "g")
  if (length(co) > 1) {
    for (k in seq(2, length(co))) {
      pw <- if (k == 2) "Rf" else paste0("Rf^", k - 1)
      s <- paste0(s, if (co[k] < 0) " - " else " + ", fmt(co[k]), "*", pw)
    }
  }
  paste0("log10(MW) = ", s)
}

# Publication calibration figure. Plots MW on a log axis rather than raw
# log10 units, with the ladder values themselves as breaks - a reader can
# then check a band against the ladder by eye without doing arithmetic.
.gelan_pub_plot <- function(L, S, f, level) {
  use  <- L$include & is.finite(L$rf) & is.finite(L$mw)
  span <- range(L$rf[use])
  rfg  <- seq(span[1], span[2], length.out = 300)
  p    <- suppressWarnings(stats::predict(
    f, newdata = data.frame(rf = rfg), interval = "prediction", level = level))
  band <- data.frame(rf = rfg, fit = 10^p[, "fit"],
                     lwr = 10^p[, "lwr"], upr = 10^p[, "upr"])

  lad <- data.frame(rf = L$rf, mw = L$mw, used = use)
  lad <- lad[is.finite(lad$rf) & is.finite(lad$mw), , drop = FALSE]

  smp <- NULL
  if (!is.null(S) && nrow(S) && any(is.finite(S$mw))) {
    smp <- data.frame(rf = S$rf, mw = S$mw, lwr = S$lwr, upr = S$upr,
                      label = S$label)
    smp <- smp[is.finite(smp$rf) & is.finite(smp$mw), , drop = FALSE]
  }

  brks <- sort(unique(lad$mw))
  ylim <- range(c(band$lwr, band$upr, lad$mw, smp$mw), na.rm = TRUE)

  # The ribbon only spans the fitted range, but the axes must still show
  # excluded ladder bands and any sample that migrated beyond it - otherwise
  # ggplot silently drops the very points a reader most needs to see.
  xlim <- range(c(lad$rf, smp$rf, span), na.rm = TRUE)
  xpad <- diff(xlim)
  xlim <- c(xlim[1] - xpad * 0.06, xlim[2] + xpad * 0.12)

  g <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = band,
      ggplot2::aes(x = rf, ymin = lwr, ymax = upr),
      fill = "grey70", alpha = 0.25) +
    ggplot2::geom_line(data = band, ggplot2::aes(x = rf, y = fit),
      colour = "black", linewidth = 0.7)

  if (any(!lad$used))
    g <- g + ggplot2::geom_point(data = lad[!lad$used, , drop = FALSE],
      ggplot2::aes(x = rf, y = mw), shape = 4, size = 2.6,
      stroke = 1, colour = "grey55")

  g <- g + ggplot2::geom_point(data = lad[lad$used, , drop = FALSE],
    ggplot2::aes(x = rf, y = mw), shape = 21, size = 3.1,
    fill = "white", colour = "black", stroke = 0.9)

  if (!is.null(smp) && nrow(smp)) {
    g <- g +
      ggplot2::geom_errorbar(data = smp,
        ggplot2::aes(x = rf, ymin = lwr, ymax = upr),
        width = diff(span) * 0.018, colour = "#C1440E", linewidth = 0.5) +
      ggplot2::geom_point(data = smp, ggplot2::aes(x = rf, y = mw),
        shape = 23, size = 3.1, fill = "#C1440E", colour = "black", stroke = 0.7) +
      ggplot2::geom_text(data = smp, ggplot2::aes(x = rf, y = mw, label = label),
        hjust = -0.25, vjust = -0.4, size = 3.1, colour = "#C1440E")
  }

  g +
    ggplot2::scale_y_log10(breaks = brks, labels = brks,
                           limits = c(ylim[1] * 0.9, ylim[2] * 1.15)) +
    ggplot2::scale_x_continuous(limits = xlim) +
    ggplot2::labs(x = "Relative mobility (Rf)",
                  y = "Molecular weight (kDa)") +
    ggplot2::theme_minimal(base_size = 12) +
    theme_cg_publication() +
    ggplot2::theme(
      plot.margin      = ggplot2::margin(10, 14, 8, 10),
      panel.grid.minor = ggplot2::element_blank()
    )
}

# Publication table grob. Bare table only - no title or footnote, since that
# provenance belongs in the figure legend the user writes. The equation and
# fit statistics appear in the Statistics panel and in the calibration CSV so
# they are still to hand when writing that legend.
.gelan_table_grob <- function(df) {
  tt <- gridExtra::ttheme_minimal(
    core = list(
      fg_params = list(cex = 0.82, col = "black", hjust = 0.5, x = 0.5),
      bg_params = list(fill = c("white", "#F2F5F8"), col = NA)),
    colhead = list(
      fg_params = list(cex = 0.82, fontface = "bold", col = "black"),
      bg_params = list(fill = "#DCE3EB", col = NA)))
  gridExtra::tableGrob(df, rows = NULL, theme = tt)
}

# Measure the grob's natural size rather than guessing at row heights, then
# add a margin. Drawing this gtable on a device of exactly this size centres
# it, so the margin comes out even on all four sides. Font metrics need an
# open device, hence the null pdf.
.gelan_table_size <- function(g, margin_in = 0.14) {
  # Measure on a PNG device: pdf(NULL) cannot encode en/em dashes and
  # warns while slightly mis-measuring their width.
  grDevices::png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off(), add = TRUE)
  c(width  = sum(grid::convertWidth(g$widths,   "in", valueOnly = TRUE)) + 2 * margin_in,
    height = sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE)) + 2 * margin_in)
}


# -- Calibration ---------------------------------------------------------------

.gelan_fit <- function(df, degree = 1L) {
  if (is.null(df) || !nrow(df)) return(NULL)
  d <- df[df$include & is.finite(df$rf) & is.finite(df$mw) & df$mw > 0, , drop = FALSE]
  if (nrow(d) < degree + 2L) return(NULL)
  d$logmw <- log10(d$mw)
  fml <- switch(as.character(degree),
    "1" = logmw ~ rf,
    "2" = logmw ~ rf + I(rf^2),
    "3" = logmw ~ rf + I(rf^2) + I(rf^3),
    logmw ~ rf)
  tryCatch(stats::lm(fml, data = d), error = function(e) NULL)
}

.gelan_predict_mw <- function(fit, rf, level = 0.95) {
  if (is.null(fit) || !length(rf)) return(NULL)
  ok  <- is.finite(rf)
  res <- data.frame(mw = rep(NA_real_, length(rf)), lwr = NA_real_, upr = NA_real_)
  if (!any(ok)) return(res)
  p <- suppressWarnings(stats::predict(
    fit, newdata = data.frame(rf = rf[ok]), interval = "prediction", level = level))
  res$mw[ok]  <- 10^p[, "fit"]
  res$lwr[ok] <- 10^p[, "lwr"]
  res$upr[ok] <- 10^p[, "upr"]
  res
}

# Leave-one-out: refit without each ladder band and re-predict it. The honest
# test of whether a higher-degree curve earns its extra terms.
.gelan_loo <- function(df, degree = 1L) {
  d <- df[df$include & is.finite(df$rf) & is.finite(df$mw), , drop = FALSE]
  if (nrow(d) < degree + 3L) return(NULL)
  pred <- rep(NA_real_, nrow(d))
  for (i in seq_len(nrow(d))) {
    f <- .gelan_fit(d[-i, , drop = FALSE], degree)
    if (is.null(f)) next
    pred[i] <- 10^stats::predict(f, newdata = data.frame(rf = d$rf[i]))
  }
  data.frame(`Nominal (kDa)` = d$mw,
             Rf              = round(d$rf, 4),
             Predicted       = round(pred, 2),
             `Error (%)`     = round(100 * (pred - d$mw) / d$mw, 1),
             check.names = FALSE)
}


# Minimum peak-height-to-noise ratio for a band to count as detected.
GELAN_SNR_MIN <- 3


# -- Densitometry --------------------------------------------------------------
#
# The lane profile is the classic densitometry trace: average the lane's
# columns at every image row, giving intensity as a function of migration.
# Everything downstream is 1D arithmetic on that vector.
#
# Profiles are indexed by IMAGE ROW (1 = top of the gel), not by the bottom-up
# plot coordinates the markers use. .gelan_rows_from_band() is the only bridge
# between the two frames.

# Mean signal across a lane's columns, one value per image row.
.gelan_lane_profile <- function(sig, x, width) {
  lo <- max(1L, as.integer(round(x - width / 2)))
  hi <- min(ncol(sig), as.integer(round(x + width / 2)))
  if (hi < lo) return(rep(NA_real_, nrow(sig)))
  rowMeans(sig[, lo:hi, drop = FALSE])
}

# Raw column span of a lane, for the saturation check.
.gelan_lane_cols <- function(ncols, x, width) {
  seq(max(1L, as.integer(round(x - width / 2))),
      min(ncols, as.integer(round(x + width / 2))))
}

.gelan_runmin <- function(y, r) {
  n <- length(y); out <- numeric(n)
  for (i in seq_len(n)) out[i] <- min(y[max(1L, i - r):min(n, i + r)])
  out
}
.gelan_runmax <- function(y, r) {
  n <- length(y); out <- numeric(n)
  for (i in seq_len(n)) out[i] <- max(y[max(1L, i - r):min(n, i + r)])
  out
}

# Grayscale morphological opening - erosion then dilation with a flat
# structuring element. This is the 1D equivalent of ImageJ's Sternberg
# rolling ball, and tracks a slowly varying background without eating
# into peaks narrower than the radius. Radius must exceed the widest band.
.gelan_rollball <- function(y, r) .gelan_runmax(.gelan_runmin(y, r), r)

# Baseline under a profile. "line" draws a straight chord under each band
# separately (what ImageJ's Gel Analyzer does); "ball" corrects the whole
# lane at once; "none" assumes the image is already background-corrected.
.gelan_baseline <- function(prof, method = "ball", radius = 50, bands = NULL) {
  n <- length(prof)
  if (identical(method, "none")) return(rep(0, n))
  if (identical(method, "ball")) return(.gelan_rollball(prof, radius))
  base <- rep(NA_real_, n)
  if (!is.null(bands) && nrow(bands)) {
    for (k in seq_len(nrow(bands))) {
      r1 <- bands$r1[k]; r2 <- bands$r2[k]
      if (!is.finite(r1) || !is.finite(r2) || r2 <= r1) next
      base[r1:r2] <- seq(prof[r1], prof[r2], length.out = r2 - r1 + 1L)
    }
  }
  base[is.na(base)] <- prof[is.na(base)]      # no band here, nothing to subtract
  base
}

# Convert a band row stored in bottom-up plot coordinates to image rows.
.gelan_rows_from_band <- function(y1, y2, img_h, n_rows) {
  r1 <- max(1L, as.integer(round(img_h - max(y1, y2))))
  r2 <- min(n_rows, as.integer(round(img_h - min(y1, y2))))
  if (r2 <= r1) r2 <- min(n_rows, r1 + 1L)
  c(r1 = r1, r2 = r2)
}

# Integrate a band: area under the baseline-corrected profile. Negative
# excursions are clipped, so noise below the baseline cannot cancel signal.
.gelan_band_area <- function(prof, base, r1, r2) {
  v <- prof[r1:r2] - base[r1:r2]
  sum(pmax(v, 0), na.rm = TRUE)
}

# Robust noise level of a lane: the MAD of the residual after a rolling-ball
# fit. Deliberately always the rolling ball, whatever background method the
# user picked - noise is a property of the lane, not of the correction. The
# straight-line baseline in particular sits exactly on the profile outside
# the marked bands, so measuring residuals against it returns zero noise and
# would make every band look infinitely significant.
.gelan_lane_noise <- function(prof, radius = 50) {
  r <- prof - .gelan_rollball(prof, max(5L, as.integer(radius)))
  n <- stats::mad(r, na.rm = TRUE)
  if (!is.finite(n) || n <= 0) n <- stats::sd(r, na.rm = TRUE)
  n
}

# Peak height of a band in units of lane noise. A band that does not clear
# a few multiples of this is not measurably present, and any ratio computed
# from it is arithmetic on noise - which is how normalising to a blank
# control produces ratios in the hundreds without complaining.
.gelan_band_snr <- function(prof, base, r1, r2, noise) {
  if (!is.finite(noise) || noise <= 0) return(NA_real_)
  max(prof[r1:r2] - base[r1:r2], na.rm = TRUE) / noise
}

# Row of maximum corrected signal within a band - the peak position, used to
# read a MW off the calibration curve when one exists.
.gelan_band_peak_row <- function(prof, base, r1, r2) {
  v <- prof[r1:r2] - base[r1:r2]
  if (all(!is.finite(v))) return(NA_integer_)
  (r1:r2)[which.max(v)]
}

# Suggest lane centres. Uses the per-column standard deviation rather than the
# mean: a loaded lane has bands and therefore varies down its length, whereas
# empty gel is flat however dark the background is. A rolling ball then removes
# the left-to-right loading gradient before thresholding.
#
# This is a convenience, not a substitute for looking. On a gel where the
# right-hand lanes are close to blank it will under-count, which is why the
# UI leads with evenly-spaced generation - a comb makes evenly-spaced lanes,
# so two clicks and a lane count beat any detector.
.gelan_detect_lanes <- function(sig, min_sep = 25, sensitivity = 0.15, smooth = 5) {
  cs <- apply(sig, 2, stats::sd, na.rm = TRUE)
  k  <- max(1L, as.integer(smooth))
  cs <- as.numeric(stats::filter(cs, rep(1 / (2 * k + 1), 2 * k + 1), sides = 2))
  cs[is.na(cs)] <- min(cs, na.rm = TRUE)

  flat <- cs - .gelan_rollball(cs, max(6L * min_sep, 60L))
  if (max(flat) <= 0) return(numeric(0))
  thr <- sensitivity * max(flat)

  n <- length(flat)
  cand <- which(flat > thr &
                flat >= c(flat[1], flat[-n]) &
                flat >= c(flat[-1], flat[n]))
  if (!length(cand)) return(numeric(0))
  cand <- cand[order(-flat[cand])]
  keep <- numeric(0)
  for (p in cand) if (!length(keep) || min(abs(keep - p)) >= min_sep) keep <- c(keep, p)
  sort(keep)
}


# Evenly spaced lane centres between the outermost marked lanes. A comb cuts
# evenly spaced wells, so this reproduces the real geometry exactly: mark the
# first and last lane, say how many there are, done.
.gelan_space_lanes <- function(xs, n) {
  if (length(xs) < 2L || n < 2L) return(xs)
  seq(min(xs), max(xs), length.out = as.integer(n))
}


# -- Bar chart -----------------------------------------------------------------
# Prism-style theme and dark overlay mirroring .qc_prism_theme /
# .qc_dark_overlay in mod_cpm_qc.R. Duplicated rather than borrowed: reaching
# into another module's private helper would break silently if it were
# renamed. Worth consolidating into utils_theme.R if a third tool needs it.
.gelan_prism_theme <- function(base = 12) {
  ggplot2::theme_classic(base_size = base) +
    ggplot2::theme(
      axis.title        = ggplot2::element_text(face = "bold", size = base),
      axis.text         = ggplot2::element_text(size = base - 1, colour = "black"),
      axis.line         = ggplot2::element_line(colour = "black", linewidth = 0.7),
      axis.ticks        = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.ticks.length = ggplot2::unit(0.18, "cm"),
      panel.grid        = ggplot2::element_blank(),
      strip.background  = ggplot2::element_blank(),
      strip.text        = ggplot2::element_text(face = "bold", size = base - 1),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin       = ggplot2::margin(12, 16, 10, 10)
    )
}

.gelan_dark_overlay <- function(p) {
  p + ggplot2::theme(
    plot.background  = ggplot2::element_rect(fill = CG_PALETTE$bg_card, colour = NA),
    panel.background = ggplot2::element_rect(fill = CG_PALETTE$bg_card, colour = NA),
    axis.line        = ggplot2::element_line(colour = CG_PALETTE$muted),
    axis.ticks       = ggplot2::element_line(colour = CG_PALETTE$muted),
    axis.text        = ggplot2::element_text(colour = CG_PALETTE$muted),
    axis.title       = ggplot2::element_text(colour = CG_PALETTE$txt),
    strip.text       = ggplot2::element_text(colour = CG_PALETTE$txt),
    panel.grid       = ggplot2::element_blank()
  )
}

# Solid black bars, one per lane. Horizontal by default: with labels like
# "3 h IL-6 KO (+ SCF)" a horizontal layout reads left to right instead of
# rotated ninety degrees, which is the usual reason vertical bar charts of
# gel data are hard to read.
#
# There is one measurement per lane per row, so there is nothing to put an
# error bar on. Replicate blots have to be combined outside the tool.
.gelan_bar_plot <- function(d, value = "area", horizontal = TRUE,
                            mark_unreliable = TRUE, lane_levels = NULL) {
  lab <- switch(value,
    area       = "Band area (a.u.)",
    normalised = "Band area / loading control",
    relative   = "Relative to reference lane",
    "Band area (a.u.)")

  df <- d[is.finite(d[[value]]), , drop = FALSE]
  # The control row is 1.0 by construction once normalised - plotting it adds
  # a row of identical bars and nothing else.
  if (!identical(value, "area")) df <- df[!df$control, , drop = FALSE]
  if (!nrow(df)) return(NULL)

  # unique() is a guard, not decoration: a duplicated level is a hard error
  # in factor(), which is how a renamed lane used to take the whole plot down.
  lv <- unique(if (is.null(lane_levels)) df$lane else lane_levels)
  lv <- lv[lv %in% df$lane]
  df$val  <- df[[value]]
  df$flag <- as.character(df$saturated | df$weak)

  fills <- if (isTRUE(mark_unreliable))
    c("FALSE" = "black", "TRUE" = "white") else c("FALSE" = "black", "TRUE" = "black")

  if (isTRUE(horizontal)) {
    # rev() so the first lane sits at the top, matching the gel left to right
    df$lane <- factor(df$lane, levels = rev(lv))
    g <- ggplot2::ggplot(df) +
      ggplot2::geom_col(ggplot2::aes(x = val, y = lane, fill = flag),
                        colour = "black", linewidth = 0.5, width = 0.72) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.06))) +
      ggplot2::labs(x = lab, y = NULL)
  } else {
    df$lane <- factor(df$lane, levels = lv)
    g <- ggplot2::ggplot(df) +
      ggplot2::geom_col(ggplot2::aes(x = lane, y = val, fill = flag),
                        colour = "black", linewidth = 0.5, width = 0.72) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.06))) +
      ggplot2::labs(x = NULL, y = lab)
  }

  g <- g + ggplot2::scale_fill_manual(values = fills, guide = "none")
  if (length(unique(df$row)) > 1)
    g <- g + ggplot2::facet_wrap(~row,
      scales = if (isTRUE(horizontal)) "free_x" else "free_y")

  g <- g + .gelan_prism_theme()
  if (!isTRUE(horizontal))
    g <- g + ggplot2::theme(axis.text.x = ggplot2::element_text(
      angle = 90, hjust = 1, vjust = 0.5))
  g
}


# -- Bundled example -----------------------------------------------------------
# Reuses inst/examples/gel_example.tif, the same Coomassie gel the annotator
# ships with. Own cache and path resolver rather than borrowing mod_gel.R's:
# reaching into another module's private helpers would break silently if they
# were renamed.
#
# Marker positions were derived by profiling that specific image - the ladder
# lane sits at x = 60 and its ten bands assigned Precision Plus values fit
# log10(MW) ~ Rf at R2 = 0.995 (+/-7% typical error, worst leave-one-out 15%).
# That is a plausible reading of the band spacing, not a documented fact about
# the gel: check it against your own record before trusting the numbers.
#
# Coordinates are stored as IMAGE ROWS and converted to bottom-up plot
# coordinates at load, and the loader refuses to place markers if the example
# image is not the size they were measured on - a silently mispositioned set
# of demo markers would be worse than none.
.GELAN_EXAMPLE <- list(
  image_height  = 800L,
  ladder_x      = 60,
  ladder_rows   = c(39, 173, 251, 325, 377, 472, 541, 637, 685, 765),
  ladder_mw     = c(250, 150, 100, 75, 50, 37, 25, 20, 15, 10),
  well_row      = 15,
  front_row     = 790,
  sample_x      = c(409, 143, 343),
  sample_rows   = c(321, 473, 615),
  lane_x        = c(143, 198, 247, 290, 343, 409),
  lane_width    = 34,
  row_centres   = c(321, 615),
  row_halfwidth = 22,
  row_labels    = c("Target band", "Loading control"),
  control_index = 2L
)

.gelan_example_cache <- new.env(parent = emptyenv())

.gelan_resolve_example <- function(filename) {
  app_dir_local <- if (exists("app_dir", envir = globalenv())) {
    get("app_dir", envir = globalenv())
  } else getwd()
  candidates <- unique(c(
    file.path(app_dir_local, "inst", "examples", filename),
    file.path(getwd(),       "inst", "examples", filename),
    file.path("inst", "examples", filename)
  ))
  candidates[file.exists(candidates)][1]
}

.gelan_example_image <- function() {
  if (!is.null(.gelan_example_cache$img)) return(.gelan_example_cache$img)
  src <- .gelan_resolve_example("gel_example.tif")
  if (is.na(src)) return(NULL)
  tryCatch({
    img <- magick::image_read(src)
    .gelan_example_cache$img <- img
    img
  }, error = function(e) NULL)
}


# -- UI ------------------------------------------------------------------------

gel_analysis_ui <- function(id) {
  ns <- shiny::NS(id)

  # Mode-toggle JS - same pattern as mod_gel.R and mod_cpm_qc.R.
  mode_input <- ns("tab_mode")
  btn_mw     <- ns("btn_mw")
  btn_dens   <- ns("btn_dens")
  js_mw <- sprintf(
    "Shiny.setInputValue('%s', 'mw', {priority: 'event'});
     document.getElementById('%s').classList.add('active');
     document.getElementById('%s').classList.remove('active');",
    mode_input, btn_mw, btn_dens)
  js_dens <- sprintf(
    "Shiny.setInputValue('%s', 'dens', {priority: 'event'});
     document.getElementById('%s').classList.add('active');
     document.getElementById('%s').classList.remove('active');",
    mode_input, btn_dens, btn_mw)
  cond_mw   <- sprintf("input['%s'] == 'mw' || input['%s'] == null || input['%s'] == undefined",
                       mode_input, mode_input, mode_input)
  cond_dens <- sprintf("input['%s'] == 'dens'", mode_input)

  shiny::tagList(
    # Hidden Clear button - fired by the global navbar Clear.
    shiny::div(style = "display: none;",
      shiny::actionButton(ns("clear"), "\U0001f504  Clear All Data", class = "btn-clear")
    ),

    shiny::div(style = "padding:0 1rem 0.5rem;",
      shiny::div(class = "qc-mode-toggle",
        shiny::tags$button("MW Estimation", id = btn_mw,   class = "qc-mode-btn active", onclick = js_mw),
        shiny::tags$button("Densitometry",  id = btn_dens, class = "qc-mode-btn",        onclick = js_dens)
      )
    ),

    # =====================================================================
    # MW ESTIMATION
    # =====================================================================
    shiny::conditionalPanel(condition = cond_mw,
    shiny::div(class = "sticky-tool",
      shiny::fluidRow(

        # ----- Left column: workflow controls -------------------------------
        shiny::column(3,
          shiny::div(class = "workflow-col",

            lab_card(
              step_title(1, "Upload Gel Image"),
              info_box("Upload TIFF, PNG, or JPEG gel images. TIFF files are fully supported."),
              shiny::fileInput(ns("image"), NULL,
                accept = c(".tif", ".tiff", ".png", ".jpg", ".jpeg"),
                buttonLabel = "Browse\u2026",
                placeholder = "No file selected"),
              shiny::uiOutput(ns("img_info"))
            ),

            lab_card(
              step_title(2, "Mark The Gel"),
              info_box(paste("Mark the well line and dye front first - one point for",
                             "a level gel, two to follow a tilt - then the ladder",
                             "bands, then your samples.")),
              shiny::selectInput(ns("mode"), "Marking Mode",
                choices = c("Well / Loading Line" = "well",
                            "Dye Front"           = "front",
                            "Ladder Band"         = "ladder",
                            "Sample Band"         = "sample"),
                selected = "well"),
              shiny::selectInput(ns("polarity"), "Bands Appear",
                choices = c("Dark on light (film, Coomassie)"  = "dark",
                            "Light on dark (fluorescence, ECL)" = "light"),
                selected = "dark"),
              shiny::checkboxInput(ns("snap"), "Snap To Band Centre", value = TRUE),
              shiny::actionButton(ns("clear_lines"), "\u21a9 Clear Well / Front Lines",
                                  class = "btn-secondary", style = "width:100%;")
            ),

            lab_card(
              step_title(3, "Ladder Type"),
              info_box("kDa values are assigned top to bottom as you mark bands. Edit any of them in the Ladder Bands panel."),
              shiny::selectInput(ns("ladder_type"), NULL,
                choices = c("Precision Plus (Bio-Rad)"  = "precision",
                            "PageRuler Prestained"      = "pageruler",
                            "PageRuler Plus Prestained" = "pagerulerp",
                            "Color Prestained (NEB)"    = "prestained",
                            "Spectra Multicolor Broad"  = "spectra",
                            "Broad Range (unstained)"   = "broad",
                            "Custom"                    = "custom"),
                selected = "precision"),
              shiny::conditionalPanel(
                condition = sprintf("input['%s'] == 'custom'", ns("ladder_type")),
                shiny::textInput(ns("custom_mw"), "MW Values, High To Low (kDa)",
                                 placeholder = "250, 150, 100, 75, 50, 37, 25")
              )
            ),

            lab_card(
              step_title(4, "Calibration Curve"),
              info_box(paste("Linear suits a fixed-percentage gel. Gradient gels",
                             "(4-12% Bis-Tris) curve at both ends - check the",
                             "cross-check panel before trusting cubic.")),
              shiny::selectInput(ns("degree"), "Fit",
                choices = c("Linear (log MW vs Rf)" = "1",
                            "Quadratic"             = "2",
                            "Cubic"                 = "3"),
                selected = "1"),
              shiny::sliderInput(ns("level"), "Prediction Interval",
                                 min = 0.5, max = 0.99, value = 0.95, step = 0.01)
            ),

            lab_card(
              step_title(5, "Export"),
              info_box("PNG exports are 300 dpi on a white background, ready to drop into a figure or thesis chapter."),
              shiny::downloadButton(ns("dl_curve_png"), "\u2b07 Calibration Curve PNG",
                                    class = "btn-download", style = "width:100%;"),
              shiny::br(), shiny::br(),
              shiny::downloadButton(ns("dl_table_png"), "\u2b07 MW Estimates PNG",
                                    class = "btn-download", style = "width:100%;"),
              shiny::br(), shiny::br(),
              shiny::downloadButton(ns("dl_samples"), "\u2193 MW Estimates",
                                    class = "btn-download"),
              " ",
              shiny::downloadButton(ns("dl_calib"), "\u2193 Calibration",
                                    class = "btn-download")
            )
          )
        ),

        # ----- Centre column: preview (sticky) ------------------------------
        shiny::column(7,
          shiny::div(class = "preview-col",

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f52c  Gel Image"),
              shiny::conditionalPanel(
                condition = sprintf("output['%s']", ns("image_loaded")),
                shiny::div(style = "text-align: center;",
                  shiny::plotOutput(ns("plot"), height = "600px",
                                    click = ns("click")))
              ),
              shiny::conditionalPanel(
                condition = sprintf("!output['%s']", ns("image_loaded")),
                shiny::div(style = "text-align:center;padding:100px 20px;color:#7A8FAD;",
                  shiny::icon("ruler-horizontal", style = "font-size:64px;margin-bottom:20px;"),
                  shiny::h4("No image loaded", style = "color:#7A8FAD;"),
                  shiny::p("Upload a gel image to begin"))
              )
            ),

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f4d0  Calibration Curve"),
              shiny::plotOutput(ns("calib"), height = "380px")
            ),

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f4cb  MW Estimates"),
              DT::DTOutput(ns("sample_tbl"))
            ),

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f50d  Ladder Cross-Check"),
              info_box(paste("Each ladder band re-predicted from a curve fitted",
                             "without it. Large errors mean the curve is",
                             "over-fitted or a band is mis-assigned.")),
              DT::DTOutput(ns("loo_tbl"))
            )
          )
        ),

        # ----- Right column: marker panels ----------------------------------
        shiny::column(2,
          shiny::div(class = "workflow-col",
            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f3af Ladder Bands"),
              shiny::uiOutput(ns("ladder_list"))
            ),
            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f9ea Sample Bands"),
              shiny::uiOutput(ns("sample_list"))
            ),
            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f4ca Statistics"),
              shiny::uiOutput(ns("stats"))
            )
          )
        )
      )
    )
    ),

    # =====================================================================
    # DENSITOMETRY
    # =====================================================================
    shiny::conditionalPanel(condition = cond_dens,
    shiny::div(class = "sticky-tool",
      shiny::fluidRow(

        # ----- Left column: workflow controls ------------------------------
        shiny::column(3,
          shiny::div(class = "workflow-col",

            lab_card(
              step_title(1, "Upload Gel Image"),
              info_box("The image is shared with MW Estimation - load it in either tab and both will use it."),
              shiny::fileInput(ns("image_d"), NULL,
                accept = c(".tif", ".tiff", ".png", ".jpg", ".jpeg"),
                buttonLabel = "Browse\u2026", placeholder = "No file selected"),
              shiny::selectInput(ns("polarity_d"), "Bands Appear",
                choices = c("Dark on light (film, Coomassie)"  = "dark",
                            "Light on dark (fluorescence, ECL)" = "light"),
                selected = "dark"),
              shiny::uiOutput(ns("img_info_d"))
            ),

            lab_card(
              step_title(2, "Define Lanes"),
              info_box(paste("Click a lane centre on the gel to add it. A comb cuts",
                             "evenly spaced wells, so the quickest route is to mark",
                             "the first and last lane, set the count, then space",
                             "the rest evenly.")),
              shiny::sliderInput(ns("lane_w"), "Lane Width (px)",
                                 min = 5, max = 120, value = 30, step = 1),
              shiny::fluidRow(
                shiny::column(6,
                  shiny::numericInput(ns("n_lanes"), "Lane Count",
                                      value = 10, min = 2, max = 40, step = 1)),
                shiny::column(6, shiny::br(),
                  shiny::actionButton(ns("space_lanes"), "Space Evenly",
                                      class = "btn-run", style = "width:100%;"))),
              shiny::br(),
              shiny::fluidRow(
                shiny::column(6,
                  shiny::actionButton(ns("suggest_lanes"), "Suggest",
                                      class = "btn-secondary", style = "width:100%;")),
                shiny::column(6,
                  shiny::actionButton(ns("clear_lanes"), "Clear",
                                      class = "btn-secondary", style = "width:100%;")))
            ),

            lab_card(
              step_title(3, "Define Band Rows"),
              info_box(paste("Drag vertically across the gel to select a band row,",
                             "then add it. A row spans every lane - that is what",
                             "makes the lanes comparable.")),
              shiny::actionButton(ns("add_row"), "\u2713 Add Row From Selection",
                                  class = "btn-run", style = "width:100%;"),
              shiny::br(), shiny::br(),
              shiny::actionButton(ns("clear_rows"), "\u21a9 Clear Rows",
                                  class = "btn-secondary", style = "width:100%;")
            ),

            lab_card(
              step_title(4, "Background"),
              info_box(paste("Uncorrected areas are dominated by background and the",
                             "ratios come out wrong. A rolling ball needs a radius",
                             "larger than your widest band.")),
              shiny::selectInput(ns("bg_method"), "Method",
                choices = c("Rolling ball (whole lane)"     = "ball",
                            "Straight line under each band" = "line",
                            "None (already corrected)"      = "none"),
                selected = "ball"),
              shiny::conditionalPanel(
                condition = sprintf("input['%s'] == 'ball'", ns("bg_method")),
                shiny::sliderInput(ns("bg_radius"), "Rolling Ball Radius (px)",
                                   min = 5, max = 300, value = 50, step = 5))
            ),

            lab_card(
              step_title(5, "Normalisation"),
              info_box("Pick the row carrying your loading control. Every other row is then expressed relative to it, lane by lane."),
              shiny::uiOutput(ns("control_picker")),
              shiny::uiOutput(ns("reference_picker"))
            ),

            lab_card(
              step_title(6, "Bar Chart"),
              info_box(paste("One measurement per lane, so there is nothing to put",
                             "an error bar on - combine replicate blots outside",
                             "the tool.")),
              shiny::selectInput(ns("bar_value"), "Plot", choices = c("Band area (a.u.)" = "area"),
                                 selected = "area"),
              shiny::radioButtons(ns("bar_dir"), "Orientation",
                choices = c("Horizontal (lanes down the side)" = "h",
                            "Vertical (lanes along the bottom)" = "v"),
                selected = "h"),
              shiny::checkboxInput(ns("bar_mark"),
                "Draw unreliable bands hollow", value = TRUE)
            ),

            lab_card(
              step_title(7, "Export"),
              shiny::downloadButton(ns("dl_bar_png"), "\u2b07 Bar Chart PNG",
                                    class = "btn-download", style = "width:100%;"),
              shiny::br(), shiny::br(),
              shiny::downloadButton(ns("dl_prof_png"), "\u2b07 Lane Profiles PNG",
                                    class = "btn-download", style = "width:100%;"),
              shiny::br(), shiny::br(),
              shiny::downloadButton(ns("dl_dens_png"), "\u2b07 Results Table PNG",
                                    class = "btn-download", style = "width:100%;"),
              shiny::br(), shiny::br(),
              shiny::downloadButton(ns("dl_dens_csv"), "\u2193 Results CSV",
                                    class = "btn-download")
            )
          )
        ),

        # ----- Centre column: preview (sticky) -----------------------------
        shiny::column(7,
          shiny::div(class = "preview-col",

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f52c  Gel Image"),
              shiny::conditionalPanel(
                condition = sprintf("output['%s']", ns("image_loaded")),
                shiny::div(style = "text-align: center;",
                  shiny::plotOutput(ns("dplot"), height = "600px",
                    click = ns("dclick"),
                    brush = shiny::brushOpts(id = ns("dbrush"), direction = "y",
                                             fill = "#FFB84D", stroke = "#FFB84D",
                                             opacity = 0.25, resetOnNew = FALSE)))
              ),
              shiny::conditionalPanel(
                condition = sprintf("!output['%s']", ns("image_loaded")),
                shiny::div(style = "text-align:center;padding:100px 20px;color:#7A8FAD;",
                  shiny::icon("chart-area", style = "font-size:64px;margin-bottom:20px;"),
                  shiny::h4("No image loaded", style = "color:#7A8FAD;"),
                  shiny::p("Upload a gel image to begin"))
              )
            ),

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f4c8  Lane Profiles"),
              info_box("Mean lane intensity against migration, with the fitted background dashed and integrated rows shaded."),
              shiny::plotOutput(ns("dprofile"), height = "460px")
            ),

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f4ca  Densitometry Results"),
              DT::DTOutput(ns("dtable"))
            ),

            lab_card(
              shiny::div(class = "lab-card-title", "\U0001f4c9  Band Quantification"),
              shiny::plotOutput(ns("dbar"), height = "460px")
            )
          )
        ),

        # ----- Right column: marker panels ---------------------------------
        shiny::column(2,
          shiny::div(class = "workflow-col",
            lab_card(shiny::div(class = "lab-card-title", "\U0001f4cf Lanes"),
                     shiny::uiOutput(ns("lane_list"))),
            lab_card(shiny::div(class = "lab-card-title", "\U0001f4d0 Band Rows"),
                     shiny::uiOutput(ns("row_list"))),
            lab_card(shiny::div(class = "lab-card-title", "\U0001f9ee Summary"),
                     shiny::uiOutput(ns("dstats")))
          )
        )
      )
    )
    )
  )
}


# -- Server --------------------------------------------------------------------

gel_analysis_server <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    EMPTY_PTS    <- data.frame(x = numeric(0), y = numeric(0))
    EMPTY_LADDER <- data.frame(id = integer(0), x = numeric(0), y = numeric(0),
                               mw = numeric(0), include = logical(0),
                               manual = logical(0))

    # Last value seen from each per-band input box. The edit watchers below
    # only act on a box whose value has CHANGED since they last looked.
    # Without this, a box still showing its old value (the browser hasn't
    # redrawn yet) was written straight back into state - which is why
    # switching ladder preset after marking bands used to do nothing.
    seen_inputs <- new.env(parent = emptyenv())
    .input_changed <- function(key, v) {
      changed <- !identical(seen_inputs[[key]], v)
      seen_inputs[[key]] <- v
      changed
    }
    EMPTY_SAMPLE <- data.frame(id = integer(0), x = numeric(0), y = numeric(0),
                               label = character(0), stringsAsFactors = FALSE)
    EMPTY_LANES  <- data.frame(id = integer(0), x = numeric(0),
                               label = character(0), stringsAsFactors = FALSE)
    EMPTY_ROWS   <- data.frame(id = integer(0), y1 = numeric(0), y2 = numeric(0),
                               label = character(0), control = logical(0),
                               stringsAsFactors = FALSE)

    state <- shiny::reactiveValues(
      image = NULL, image_width = 0, image_height = 0,
      sig = NULL, sat = 0,
      well = EMPTY_PTS, front = EMPTY_PTS,
      ladder = EMPTY_LADDER, samples = EMPTY_SAMPLE,
      lanes = EMPTY_LANES, rows = EMPTY_ROWS,
      raw_max = NULL, dark = TRUE,
      next_id = 1L, n_lane = 0L, n_row = 0L, n_sample = 0L
    )

    # Current preset, as a plain numeric vector.
    preset_mw <- shiny::reactive({
      mws <- if (identical(input$ladder_type, "custom")) {
        suppressWarnings(as.numeric(trimws(
          strsplit(input$custom_mw %||% "", "[,;[:space:]]+")[[1]])))
      } else .GELAN_LADDER_PRESETS[[input$ladder_type %||% "precision"]]
      mws[is.finite(mws) & mws > 0]
    })

    # ---- Image load (mirrors .load_gel_image in mod_gel.R) ------------------
    .load_gel_image <- function(img) {
      if (is.null(img)) return(invisible())
      info <- magick::image_info(img)
      state$image        <- img
      state$image_width  <- info$width
      state$image_height <- info$height
      state$well    <- EMPTY_PTS
      state$front   <- EMPTY_PTS
      state$ladder  <- EMPTY_LADDER
      state$samples <- EMPTY_SAMPLE
      state$lanes   <- EMPTY_LANES
      state$rows    <- EMPTY_ROWS
      state$next_id <- 1L
      state$n_lane <- 0L; state$n_row <- 0L; state$n_sample <- 0L
      rm(list = ls(seen_inputs), envir = seen_inputs)   # ids restart at 1
    }

    shiny::observeEvent(input$image, {
      shiny::req(input$image)
      tryCatch({
        .load_gel_image(magick::image_read(input$image$datapath))
        shiny::showNotification("\u2713 Image loaded successfully",
                                type = "message", duration = 2)
      }, error = function(e)
        shiny::showNotification(paste("Error loading image:", e$message),
                                type = "error", duration = 5))
    }, ignoreInit = TRUE)

    # Signal matrix for snapping. Rebuilt only when the image or the
    # staining polarity changes - never on a redraw.
    shiny::observe({
      shiny::req(state$image)
      s <- .gelan_signal_matrix(state$image, dark_bands = isTRUE(state$dark))
      state$sig     <- s$sig
      state$sat     <- s$sat
      state$raw_max <- s$raw_max
    })

    output$image_loaded <- shiny::reactive(!is.null(state$image))
    shiny::outputOptions(output, "image_loaded", suspendWhenHidden = FALSE)

    output$img_info <- shiny::renderUI({
      shiny::req(state$image)
      shiny::tagList(
        status_pill("ready", sprintf("%d \u00d7 %d px",
                                     state$image_width, state$image_height)),
        if (state$sat > 0.001)
          shiny::div(style = "color:#FF5C5C;font-size:0.8rem;padding-top:0.4rem;",
            sprintf("%.2f%% of pixels are at full %s - check for saturation.",
                    100 * state$sat, if (isTRUE(state$dark)) "black" else "white"))
      )
    })

    shiny::observeEvent(input$clear, {
      state$image <- NULL; state$sig <- NULL; state$sat <- 0
      state$raw_max <- NULL
      state$image_width <- 0; state$image_height <- 0
      state$well <- EMPTY_PTS; state$front <- EMPTY_PTS
      state$ladder <- EMPTY_LADDER; state$samples <- EMPTY_SAMPLE
      state$lanes <- EMPTY_LANES; state$rows <- EMPTY_ROWS
      state$next_id <- 1L
      state$n_lane <- 0L; state$n_row <- 0L; state$n_sample <- 0L
      shinyjs::reset("image")
      shinyjs::reset("image_d")
      shiny::updateSelectInput(session, "mode", selected = "well")
    })

    shiny::observeEvent(input$clear_lines, {
      state$well <- EMPTY_PTS; state$front <- EMPTY_PTS
    })

    # ---- Clicks --------------------------------------------------------------
    shiny::observeEvent(input$click, {
      shiny::req(state$image)
      x <- input$click$x; y <- input$click$y
      if (x < 0 || y < 0 || x > state$image_width || y > state$image_height)
        return(NULL)

      snap_it <- isTRUE(input$snap) && input$mode %in% c("ladder", "sample")
      ys <- if (snap_it)
        .gelan_snap_y(state$sig, x, y, state$image_height) else y

      if (input$mode == "well") {
        state$well <- utils::tail(rbind(state$well, data.frame(x = x, y = y)), 2)
      } else if (input$mode == "front") {
        state$front <- utils::tail(rbind(state$front, data.frame(x = x, y = y)), 2)
      } else if (input$mode == "ladder") {
        d <- rbind(state$ladder,
                   data.frame(id = state$next_id, x = x, y = ys,
                              mw = NA_real_, include = TRUE, manual = FALSE))
        state$ladder  <- .gelan_apply_preset(d, preset_mw())
        state$next_id <- state$next_id + 1L
      } else if (input$mode == "sample") {
        # Counter, not nrow(): deleting a band and adding another would
        # otherwise reissue a label already in use, and duplicated levels
        # blow up every factor built from these labels downstream.
        state$n_sample <- state$n_sample + 1L
        state$samples <- rbind(state$samples,
          data.frame(id = state$next_id, x = x, y = ys,
                     label = sprintf("Band %d", state$n_sample),
                     stringsAsFactors = FALSE))
        state$next_id <- state$next_id + 1L
      }
    })

    # Re-assign whenever the chosen ladder changes. Picking a ladder is an
    # explicit choice, so it overrides any kDa typed by hand.
    shiny::observeEvent(list(input$ladder_type, input$custom_mw), {
      if (nrow(state$ladder))
        state$ladder <- .gelan_apply_preset(state$ladder, preset_mw(),
                                            keep_manual = FALSE)
    }, ignoreInit = TRUE)

    # ---- Dynamic per-row watchers (same pattern as mod_gel.R) ---------------
    shiny::observe({
      if (nrow(state$ladder) > 0) {
        for (i in seq_len(nrow(state$ladder))) {
          mid <- state$ladder$id[i]
          v <- input[[paste0("lmw_", mid)]]
          if (!is.null(v) && !is.na(v) &&
              .input_changed(paste0("lmw_", mid), v)) {
            cur <- state$ladder$mw[state$ladder$id == mid]
            if (length(cur) > 0 && (is.na(cur) || v != cur)) {
              state$ladder$mw[state$ladder$id == mid]     <- v
              state$ladder$manual[state$ladder$id == mid] <- TRUE
            }
          }
          k <- input[[paste0("linc_", mid)]]
          if (!is.null(k)) {
            cur <- state$ladder$include[state$ladder$id == mid]
            if (length(cur) > 0 && k != cur)
              state$ladder$include[state$ladder$id == mid] <- k
          }
        }
      }
      if (nrow(state$samples) > 0) {
        for (i in seq_len(nrow(state$samples))) {
          mid <- state$samples$id[i]
          v <- input[[paste0("slab_", mid)]]
          if (!is.null(v)) {
            cur <- state$samples$label[state$samples$id == mid]
            if (length(cur) > 0 && v != cur)
              state$samples$label[state$samples$id == mid] <- v
          }
        }
      }
    })

    shiny::observe({
      if (nrow(state$ladder) > 0) {
        for (i in seq_len(nrow(state$ladder))) {
          mid <- state$ladder$id[i]
          b <- input[[paste0("ldel_", mid)]]
          if (!is.null(b) && b > 0)
            shiny::isolate(
              state$ladder <- state$ladder[state$ladder$id != mid, , drop = FALSE])
        }
      }
      if (nrow(state$samples) > 0) {
        for (i in seq_len(nrow(state$samples))) {
          mid <- state$samples$id[i]
          b <- input[[paste0("sdel_", mid)]]
          if (!is.null(b) && b > 0)
            shiny::isolate(
              state$samples <- state$samples[state$samples$id != mid, , drop = FALSE])
        }
      }
    })

    # ---- Derived -------------------------------------------------------------
    ladder_rf <- shiny::reactive({
      d <- state$ladder
      if (!nrow(d)) return(cbind(d, rf = numeric(0)))
      d$rf <- .gelan_rf(d$x, d$y, state$well, state$front)
      d
    })

    fit <- shiny::reactive(.gelan_fit(ladder_rf(), as.integer(input$degree)))

    sample_res <- shiny::reactive({
      d <- state$samples
      if (!nrow(d)) return(NULL)
      d$rf <- .gelan_rf(d$x, d$y, state$well, state$front)
      f <- fit()
      if (is.null(f)) {
        d$mw <- NA_real_; d$lwr <- NA_real_; d$upr <- NA_real_; d$flag <- ""
        return(d)
      }
      d  <- cbind(d, .gelan_predict_mw(f, d$rf, level = input$level))
      L  <- ladder_rf()
      lr <- range(L$rf[L$include & is.finite(L$mw) & is.finite(L$rf)], na.rm = TRUE)
      d$flag <- ifelse(is.finite(d$rf) & (d$rf < lr[1] | d$rf > lr[2]),
                       "outside ladder range", "")
      d
    })

    # ---- Gel plot (drawing copied from mod_gel.R) ---------------------------
    output$plot <- shiny::renderPlot({
      shiny::req(state$image)
      graphics::par(mar = c(0, 0, 0, 0))
      plot(1, type = "n",
           xlim = c(0, state$image_width),
           ylim = c(0, state$image_height),
           xlab = "", ylab = "", axes = FALSE, asp = 1)
      graphics::rasterImage(grDevices::as.raster(state$image),
        0, 0, state$image_width, state$image_height)

      xs <- c(0, state$image_width)
      if (nrow(state$well)) {
        graphics::lines(xs, .gelan_line_y(state$well, xs),
                        col = CG_PALETTE$accent, lty = 2, lwd = 2)
        graphics::points(state$well$x, state$well$y, pch = 3,
                         col = CG_PALETTE$accent, lwd = 2, cex = 1.5)
      }
      if (nrow(state$front)) {
        graphics::lines(xs, .gelan_line_y(state$front, xs),
                        col = CG_PALETTE$danger, lty = 2, lwd = 2)
        graphics::points(state$front$x, state$front$y, pch = 3,
                         col = CG_PALETTE$danger, lwd = 2, cex = 1.5)
      }

      L <- state$ladder
      if (nrow(L) > 0) {
        cols <- ifelse(L$include, CG_PALETTE$accent_green, CG_PALETTE$muted)
        graphics::points(L$x, L$y, pch = 19, col = cols, cex = 1.6)
        graphics::text(L$x, L$y, ifelse(is.finite(L$mw), paste0(L$mw, " kDa"), "?"),
                       pos = 2, col = cols, font = 2, cex = 0.9)
      }

      S <- sample_res()
      if (!is.null(S) && nrow(S) > 0) {
        graphics::points(S$x, S$y, pch = 19, col = CG_PALETTE$accent_warm, cex = 1.6)
        graphics::text(S$x, S$y,
                       ifelse(is.finite(S$mw), sprintf("%.1f kDa", S$mw), S$label),
                       pos = 4, col = CG_PALETTE$accent_warm, font = 2, cex = 0.9)
      }
    })

    # ---- Right-column panels --------------------------------------------------
    output$ladder_list <- shiny::renderUI({
      L <- ladder_rf()
      if (!nrow(L))
        return(shiny::p("No ladder bands marked",
          style = "color:#7A8FAD;font-size:0.9rem;padding:0.5rem;"))

      rows <- lapply(seq_len(nrow(L)), function(i) {
        mid <- L$id[i]
        rf_txt <- if (is.finite(L$rf[i])) sprintf("Rf %.3f", L$rf[i]) else "Rf \u2014"
        shiny::div(style = "background:#1E2D45;padding:8px;border-radius:4px;margin-bottom:8px;",
          shiny::div(style = "display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;",
            shiny::span(rf_txt, style = "color:#7A8FAD;font-size:0.85rem;"),
            shiny::actionButton(ns(paste0("ldel_", mid)), "\u2715",
              style = "background:#FF5C5C;color:white;border:none;padding:2px 8px;font-size:0.8rem;border-radius:3px;cursor:pointer;")),
          shiny::numericInput(ns(paste0("lmw_", mid)), NULL,
            value = L$mw[i], min = 0, step = 1, width = "100%"),
          shiny::checkboxInput(ns(paste0("linc_", mid)), "Use in fit",
            value = L$include[i]))
      })
      shiny::div(style = "max-height:340px;overflow-y:auto;", shiny::tagList(rows))
    })

    output$sample_list <- shiny::renderUI({
      S <- sample_res()
      if (is.null(S) || !nrow(S))
        return(shiny::p("No sample bands marked",
          style = "color:#7A8FAD;font-size:0.9rem;padding:0.5rem;"))

      rows <- lapply(seq_len(nrow(S)), function(i) {
        mid <- S$id[i]
        mw_txt <- if (is.finite(S$mw[i])) sprintf("%.1f kDa", S$mw[i]) else "\u2014"
        shiny::div(style = "background:#1E2D45;padding:8px;border-radius:4px;margin-bottom:8px;",
          shiny::div(style = "display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;",
            shiny::span(mw_txt, style = "color:#FF7B47;font-size:0.85rem;font-weight:bold;"),
            shiny::actionButton(ns(paste0("sdel_", mid)), "\u2715",
              style = "background:#FF5C5C;color:white;border:none;padding:2px 8px;font-size:0.8rem;border-radius:3px;cursor:pointer;")),
          shiny::textInput(ns(paste0("slab_", mid)), NULL,
            value = S$label[i], width = "100%"))
      })
      shiny::div(style = "max-height:340px;overflow-y:auto;", shiny::tagList(rows))
    })

    output$stats <- shiny::renderUI({
      L <- ladder_rf()
      n_ok <- sum(L$include & is.finite(L$rf) & is.finite(L$mw))
      deg  <- as.integer(input$degree)
      f    <- fit()

      if (is.null(f)) {
        msg <- if (!nrow(state$well) || !nrow(state$front))
          "Mark the well line and dye front to calculate Rf."
        else
          sprintf("%d usable ladder bands - a degree-%d fit needs at least %d.",
                  n_ok, deg, deg + 2L)
        return(shiny::tagList(
          status_pill("warning", "Not calibrated"),
          shiny::p(msg, style = "color:#7A8FAD;font-size:0.85rem;padding-top:0.5rem;")))
      }

      s    <- summary(f)
      rmse <- sqrt(mean(stats::residuals(f)^2))
      rng  <- range(L$mw[L$include & is.finite(L$mw)], na.rm = TRUE)

      shiny::tagList(
        status_pill("ready", sprintf("Degree %d fit", deg)),
        shiny::br(),
        result_badge("Bands Used", n_ok),
        result_badge("R\u00b2", sprintf("%.4f", s$r.squared), tone = "green"),
        result_badge("Typical Error",
                     sprintf("\u00b1%.1f%%", 100 * (10^rmse - 1)), tone = "orange"),
        result_badge("Ladder Range", sprintf("%g\u2013%g kDa", rng[1], rng[2])),
        shiny::div(style = "color:#7A8FAD;font-size:0.75rem;padding-top:0.5rem;word-break:break-all;",
                   .gelan_eqn_text(f)),
        if (stats::df.residual(f) < 3)
          shiny::p("Few residual d.f. - prediction intervals will be wide.",
                   style = "color:#FF5C5C;font-size:0.8rem;padding-top:0.4rem;")
      )
    })

    # ---- Tables ---------------------------------------------------------------
    output$sample_tbl <- DT::renderDT({
      S <- sample_res()
      if (is.null(S) || !nrow(S))
        return(DT::datatable(
          data.frame(` ` = "Mark sample bands on the gel to estimate their MW.",
                     check.names = FALSE),
          rownames = FALSE, options = list(dom = "t")))
      d <- data.frame(Label = S$label,
                      Rf    = round(S$rf, 4),
                      `MW (kDa)` = round(S$mw, 2),
                      Lower = round(S$lwr, 2),
                      Upper = round(S$upr, 2),
                      Note  = S$flag,
                      check.names = FALSE)
      DT::datatable(d, rownames = FALSE,
                    options = list(dom = "tp", pageLength = 12, ordering = FALSE))
    })

    output$loo_tbl <- DT::renderDT({
      d <- .gelan_loo(ladder_rf(), as.integer(input$degree))
      if (is.null(d))
        return(DT::datatable(
          data.frame(` ` = "Needs at least one more ladder band than the fit requires.",
                     check.names = FALSE),
          rownames = FALSE, options = list(dom = "t")))
      DT::datatable(d, rownames = FALSE,
                    options = list(dom = "t", ordering = FALSE))
    })

    # ---- Calibration plot ------------------------------------------------------
    output$calib <- shiny::renderPlot({
      L <- ladder_rf(); f <- fit()
      if (is.null(f)) {
        graphics::par(mar = c(0, 0, 0, 0)); graphics::plot.new()
        graphics::text(0.5, 0.5, "Assign kDa values to at least three ladder bands",
                       cex = 1.05, col = CG_PALETTE$muted)
        return(invisible())
      }

      use  <- L$include & is.finite(L$rf) & is.finite(L$mw)
      rfg  <- seq(min(L$rf[use]) - 0.05, max(L$rf[use]) + 0.05, length.out = 200)
      p    <- suppressWarnings(stats::predict(f, newdata = data.frame(rf = rfg),
                                              interval = "prediction",
                                              level = input$level))
      band <- data.frame(rf = rfg, fit = p[, "fit"], lwr = p[, "lwr"], upr = p[, "upr"])
      lad  <- data.frame(rf = L$rf, logmw = log10(L$mw), used = use)
      lad  <- lad[is.finite(lad$rf) & is.finite(lad$logmw), , drop = FALSE]
      S    <- sample_res()

      g <- ggplot2::ggplot() +
        ggplot2::geom_ribbon(data = band,
          ggplot2::aes(x = rf, ymin = lwr, ymax = upr),
          fill = CG_PALETTE$accent, alpha = 0.13) +
        ggplot2::geom_line(data = band, ggplot2::aes(x = rf, y = fit),
          colour = CG_PALETTE$accent, linewidth = 0.9) +
        ggplot2::geom_point(data = lad[lad$used, , drop = FALSE],
          ggplot2::aes(x = rf, y = logmw),
          colour = CG_PALETTE$accent_green, size = 3)

      if (any(!lad$used))
        g <- g + ggplot2::geom_point(data = lad[!lad$used, , drop = FALSE],
          ggplot2::aes(x = rf, y = logmw),
          colour = CG_PALETTE$muted, shape = 4, size = 3, stroke = 1.2)

      if (!is.null(S) && any(is.finite(S$mw))) {
        sd_ <- data.frame(rf = S$rf, logmw = log10(S$mw), label = S$label)
        sd_ <- sd_[is.finite(sd_$rf) & is.finite(sd_$logmw), , drop = FALSE]
        g <- g +
          ggplot2::geom_point(data = sd_, ggplot2::aes(x = rf, y = logmw),
            colour = CG_PALETTE$accent_warm, size = 3) +
          ggplot2::geom_text(data = sd_,
            ggplot2::aes(x = rf, y = logmw, label = label),
            colour = CG_PALETTE$accent_warm, hjust = -0.25, size = 3.4)
      }

      g + ggplot2::labs(x = "Relative mobility (Rf)",
                        y = expression(log[10] ~ "MW (kDa)")) +
          theme_cg_dark()
    })

    # ---- Downloads --------------------------------------------------------------

    # Label for the ladder currently selected, used in figure captions.
    ladder_label <- shiny::reactive({
      ch <- c(precision  = "Precision Plus (Bio-Rad)",
              pageruler  = "PageRuler Prestained",
              pagerulerp = "PageRuler Plus Prestained",
              prestained = "Color Prestained (NEB)",
              spectra    = "Spectra Multicolor Broad",
              broad      = "Broad Range (unstained)",
              custom     = "Custom ladder")
      unname(ch[input$ladder_type %||% "precision"])
    })

    output$dl_curve_png <- shiny::downloadHandler(
      filename = function() ts_filename("gel_calibration_curve", "png"),
      content  = function(file) {
        L <- shiny::isolate(ladder_rf())
        f <- shiny::isolate(fit())
        if (is.null(f)) {
          shiny::showNotification(
            "Nothing to export yet - calibrate the ladder first.",
            type = "warning", duration = 5)
          # Still write a file so the browser doesn't report a failed download.
          ggplot2::ggsave(file, ggplot2::ggplot() + ggplot2::theme_void(),
                          width = 6, height = 4, dpi = 300, bg = "white")
          return(invisible())
        }
        g <- .gelan_pub_plot(L, shiny::isolate(sample_res()), f,
                             shiny::isolate(input$level))
        ggplot2::ggsave(file, g, width = 7.5, height = 5.6, dpi = 300, bg = "white")
        shiny::showNotification("\u2713 Calibration curve exported",
                                type = "message", duration = 3)
      })

    output$dl_table_png <- shiny::downloadHandler(
      filename = function() ts_filename("gel_mw_estimates", "png"),
      content  = function(file) {
        S <- shiny::isolate(sample_res())
        L <- shiny::isolate(ladder_rf())
        f <- shiny::isolate(fit())

        if (is.null(S) || !nrow(S) || is.null(f)) {
          shiny::showNotification(
            "Nothing to export yet - calibrate the ladder and mark some sample bands.",
            type = "warning", duration = 5)
          ggplot2::ggsave(file, ggplot2::ggplot() + ggplot2::theme_void(),
                          width = 6, height = 2, dpi = 300, bg = "white")
          return(invisible())
        }

        lvl <- shiny::isolate(input$level)

        d <- data.frame(
          Band = S$label,
          Rf   = sprintf("%.3f", S$rf),
          `MW (kDa)` = ifelse(is.finite(S$mw), sprintf("%.1f", S$mw), "\u2014"),
          check.names = FALSE)
        d[[sprintf("%g%% interval (kDa)", 100 * lvl)]] <-
          ifelse(is.finite(S$lwr), sprintf("%.1f - %.1f", S$lwr, S$upr), "\u2014")
        if (any(nzchar(S$flag))) d[["Note"]] <- S$flag

        g  <- .gelan_table_grob(d)
        sz <- .gelan_table_size(g)

        grDevices::png(file, width = sz[["width"]], height = sz[["height"]],
                       units = "in", res = 300, bg = "white")
        grid::grid.draw(g)
        grDevices::dev.off()

        shiny::showNotification("\u2713 MW estimates exported",
                                type = "message", duration = 3)
      })
    output$dl_samples <- shiny::downloadHandler(
      filename = function() ts_filename("gel_mw_estimates", "csv"),
      content = function(file) {
        S <- sample_res()
        utils::write.csv(if (is.null(S)) data.frame() else S, file, row.names = FALSE)
      })

    output$dl_calib <- shiny::downloadHandler(
      filename = function() ts_filename("gel_calibration", "csv"),
      content = function(file) {
        L <- ladder_rf(); f <- fit()
        con <- file(file, "w"); on.exit(close(con))
        writeLines("# Ladder bands", con)
        utils::write.csv(L, con, row.names = FALSE)
        if (!is.null(f)) {
          writeLines(c("", "# Fit: log10(MW) ~ poly(Rf)"), con)
          utils::write.csv(
            data.frame(term = names(stats::coef(f)), estimate = unname(stats::coef(f))),
            con, row.names = FALSE)
          writeLines(c("",
                       sprintf("# ladder,%s", ladder_label()),
                       sprintf("# degree,%s", input$degree),
                       sprintf("# equation,%s", .gelan_eqn_text(f)),
                       sprintf("# R2,%.6f", summary(f)$r.squared),
                       sprintf("# typical_error_pct,%.2f",
                               100 * (10^sqrt(mean(stats::residuals(f)^2)) - 1))), con)
        }
      })

    # ==========================================================================
    # DENSITOMETRY
    # ==========================================================================

    # Second upload target. Both fileInputs feed the same state$image so the
    # two modes always analyse the same gel.
    shiny::observeEvent(input$image_d, {
      shiny::req(input$image_d)
      tryCatch({
        .load_gel_image(magick::image_read(input$image_d$datapath))
        shiny::showNotification("\u2713 Image loaded successfully",
                                type = "message", duration = 2)
      }, error = function(e)
        shiny::showNotification(paste("Error loading image:", e$message),
                                type = "error", duration = 5))
    }, ignoreInit = TRUE)

    # Keep the two polarity selectors in step. Guarded so the pair cannot
    # ping-pong: each only writes when the value actually differs.
    shiny::observeEvent(input$polarity, {
      state$dark <- identical(input$polarity, "dark")
      if (!identical(input$polarity_d, input$polarity))
        shiny::updateSelectInput(session, "polarity_d", selected = input$polarity)
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$polarity_d, {
      state$dark <- identical(input$polarity_d, "dark")
      if (!identical(input$polarity, input$polarity_d))
        shiny::updateSelectInput(session, "polarity", selected = input$polarity_d)
    }, ignoreInit = TRUE)

    output$img_info_d <- shiny::renderUI({
      shiny::req(state$image)
      shiny::tagList(
        status_pill("ready", sprintf("%d \u00d7 %d px",
                                     state$image_width, state$image_height)),
        if (state$sat > 0.001)
          shiny::div(style = "color:#FF5C5C;font-size:0.8rem;padding-top:0.4rem;",
            sprintf("%.2f%% of pixels are at full %s - saturated bands cannot be quantified.",
                    100 * state$sat, if (isTRUE(state$dark)) "black" else "white"))
      )
    })

    # ---- Lanes ---------------------------------------------------------------
    shiny::observeEvent(input$dclick, {
      shiny::req(state$image)
      x <- input$dclick$x
      if (x < 0 || x > state$image_width) return(NULL)
      state$n_lane <- state$n_lane + 1L
      state$lanes <- rbind(state$lanes,
        data.frame(id = state$next_id, x = x,
                   label = sprintf("Lane %d", state$n_lane),
                   stringsAsFactors = FALSE))
      state$lanes  <- state$lanes[order(state$lanes$x), , drop = FALSE]
      state$next_id <- state$next_id + 1L
    })

    shiny::observeEvent(input$space_lanes, {
      if (nrow(state$lanes) < 2L) {
        shiny::showNotification(
          "Mark the first and last lane, then space the rest evenly between them.",
          type = "warning", duration = 6)
        return(NULL)
      }
      n  <- max(2L, as.integer(input$n_lanes %||% 10))
      xs <- .gelan_space_lanes(state$lanes$x, n)
      state$lanes <- data.frame(
        id = state$next_id + seq_along(xs) - 1L, x = xs,
        label = sprintf("Lane %d", seq_along(xs)), stringsAsFactors = FALSE)
      state$next_id <- state$next_id + length(xs)
      state$n_lane  <- length(xs)
    })

    shiny::observeEvent(input$suggest_lanes, {
      shiny::req(state$sig)
      xs <- .gelan_detect_lanes(state$sig,
                                min_sep = max(10L, as.integer(input$lane_w %||% 30)),
                                sensitivity = 0.12)
      if (!length(xs)) {
        shiny::showNotification("No lanes found - mark them by clicking instead.",
                                type = "warning", duration = 5)
        return(NULL)
      }
      state$lanes <- data.frame(
        id = state$next_id + seq_along(xs) - 1L, x = as.numeric(xs),
        label = sprintf("Lane %d", seq_along(xs)), stringsAsFactors = FALSE)
      state$next_id <- state$next_id + length(xs)
      state$n_lane  <- length(xs)
      shiny::showNotification(sprintf(
        "Found %d lanes. Faint lanes are easily missed - check and add any that are absent.",
        length(xs)), type = "message", duration = 6)
    })

    shiny::observeEvent(input$clear_lanes, {
      state$lanes <- EMPTY_LANES; state$n_lane <- 0L
    })

    # ---- Band rows -----------------------------------------------------------
    shiny::observeEvent(input$add_row, {
      b <- input$dbrush
      if (is.null(b)) {
        shiny::showNotification("Drag vertically across the gel to select a band row first.",
                                type = "warning", duration = 5)
        return(NULL)
      }
      state$n_row <- state$n_row + 1L
      state$rows <- rbind(state$rows,
        data.frame(id = state$next_id, y1 = b$ymin, y2 = b$ymax,
                   label = sprintf("Row %d", state$n_row),
                   control = FALSE, stringsAsFactors = FALSE))
      state$rows    <- state$rows[order(-state$rows$y2), , drop = FALSE]
      state$next_id <- state$next_id + 1L
      shiny::showNotification("\u2713 Band row added", type = "message", duration = 2)
    })

    shiny::observeEvent(input$clear_rows, {
      state$rows <- EMPTY_ROWS; state$n_row <- 0L
      shiny::updateSelectInput(session, "control_row", selected = "none")
    })

    # ---- Per-row dynamic watchers -------------------------------------------
    shiny::observe({
      if (nrow(state$lanes) > 0) {
        for (i in seq_len(nrow(state$lanes))) {
          mid <- state$lanes$id[i]
          v <- input[[paste0("llab_", mid)]]
          if (!is.null(v)) {
            cur <- state$lanes$label[state$lanes$id == mid]
            if (length(cur) > 0 && v != cur)
              state$lanes$label[state$lanes$id == mid] <- v
          }
        }
      }
      if (nrow(state$rows) > 0) {
        for (i in seq_len(nrow(state$rows))) {
          mid <- state$rows$id[i]
          v <- input[[paste0("rlab_", mid)]]
          if (!is.null(v)) {
            cur <- state$rows$label[state$rows$id == mid]
            if (length(cur) > 0 && v != cur)
              state$rows$label[state$rows$id == mid] <- v
          }
        }
      }
    })

    shiny::observe({
      if (nrow(state$lanes) > 0) {
        for (i in seq_len(nrow(state$lanes))) {
          mid <- state$lanes$id[i]
          b <- input[[paste0("ldell_", mid)]]
          if (!is.null(b) && b > 0)
            shiny::isolate(
              state$lanes <- state$lanes[state$lanes$id != mid, , drop = FALSE])
        }
      }
      if (nrow(state$rows) > 0) {
        for (i in seq_len(nrow(state$rows))) {
          mid <- state$rows$id[i]
          b <- input[[paste0("rdel_", mid)]]
          if (!is.null(b) && b > 0)
            shiny::isolate(
              state$rows <- state$rows[state$rows$id != mid, , drop = FALSE])
        }
      }
    })

    # The picker drives normalisation, but state$rows$control is what the
    # results frame and the bar chart read. Without this they disagree: the
    # control row would never be flagged, so the bar chart would keep
    # plotting a row of bars that are all exactly 1.0 by construction.
    shiny::observeEvent(input$control_row, {
      if (!nrow(state$rows)) return(NULL)
      cid <- suppressWarnings(as.integer(input$control_row %||% "none"))
      new <- !is.na(cid) & state$rows$id == cid
      if (!identical(new, state$rows$control)) state$rows$control <- new
    }, ignoreNULL = FALSE)

    # ---- Core computation ----------------------------------------------------
    # One profile and baseline per lane. Separated from the results table so
    # the profile figure and the integration always agree by construction.
    # Display labels, guaranteed distinct. Counters stop the tool generating
    # duplicates, but nothing stops a user typing the same name into two
    # lanes - and a duplicated factor level is a hard error in ggplot, not a
    # cosmetic problem. Disambiguating here means every downstream table,
    # facet and axis agrees on one set of names.
    lane_labels <- shiny::reactive(make.unique(as.character(state$lanes$label)))
    row_labels  <- shiny::reactive(make.unique(as.character(state$rows$label)))

    dens_profiles <- shiny::reactive({
      shiny::req(state$sig, nrow(state$lanes) > 0)
      lab <- lane_labels()
      sig <- state$sig
      H   <- state$image_height
      w   <- input$lane_w %||% 30

      bands <- NULL
      if (nrow(state$rows)) {
        bands <- do.call(rbind, lapply(seq_len(nrow(state$rows)), function(k) {
          rr <- .gelan_rows_from_band(state$rows$y1[k], state$rows$y2[k], H, nrow(sig))
          data.frame(r1 = rr[["r1"]], r2 = rr[["r2"]])
        }))
      }

      lapply(seq_len(nrow(state$lanes)), function(i) {
        prof <- .gelan_lane_profile(sig, state$lanes$x[i], w)
        base <- .gelan_baseline(prof, input$bg_method %||% "ball",
                                radius = input$bg_radius %||% 50, bands = bands)
        list(id = state$lanes$id[i], label = lab[i],
             x = state$lanes$x[i], prof = prof, base = base,
             noise = .gelan_lane_noise(prof, input$bg_radius %||% 50))
      })
    })

    dens_results <- shiny::reactive({
      pl <- dens_profiles()
      shiny::req(length(pl) > 0, nrow(state$rows) > 0)
      H   <- state$image_height
      sig <- state$sig
      raw <- state$raw_max          # TRUE where a source pixel is saturated
      f   <- fit()
      rlab <- row_labels()

      out <- do.call(rbind, lapply(pl, function(L) {
        do.call(rbind, lapply(seq_len(nrow(state$rows)), function(k) {
          rr <- .gelan_rows_from_band(state$rows$y1[k], state$rows$y2[k], H, length(L$prof))
          area <- .gelan_band_area(L$prof, L$base, rr[["r1"]], rr[["r2"]])
          pk   <- .gelan_band_peak_row(L$prof, L$base, rr[["r1"]], rr[["r2"]])
          snr  <- .gelan_band_snr(L$prof, L$base, rr[["r1"]], rr[["r2"]], L$noise)

          # Saturation is checked on the raw pixels of this lane-row block,
          # not the profile: averaging hides a clipped core completely.
          cols <- .gelan_lane_cols(ncol(sig), L$x, input$lane_w %||% 30)
          sat  <- if (is.null(raw)) FALSE else
                    any(raw[rr[["r1"]]:rr[["r2"]], cols, drop = FALSE])

          mw <- NA_real_
          if (!is.null(f) && is.finite(pk)) {
            rf <- .gelan_rf(L$x, H - pk, state$well, state$front)
            if (is.finite(rf)) {
              pm <- .gelan_predict_mw(f, rf)
              if (!is.null(pm)) mw <- pm$mw[1]
            }
          }

          data.frame(lane_id = L$id, lane = L$label,
                     row_id = state$rows$id[k], row = rlab[k],
                     control = state$rows$control[k],
                     area = area, peak_row = pk, mw = mw, saturated = sat,
                     snr = snr, weak = !is.finite(snr) | snr < GELAN_SNR_MIN,
                     stringsAsFactors = FALSE)
        }))
      }))

      # Normalise to the loading-control row within each lane.
      ctrl <- input$control_row %||% "none"
      out$normalised <- NA_real_
      if (!identical(ctrl, "none")) {
        cid <- suppressWarnings(as.integer(ctrl))
        for (lid in unique(out$lane_id)) {
          idx  <- out$lane_id == lid
          csel <- idx & out$row_id == cid
          cv   <- out$area[csel]
          # Refuse to divide by a control that is not measurably present.
          # A near-zero denominator would otherwise emit a confident-looking
          # ratio in the hundreds.
          if (length(cv) == 1 && is.finite(cv) && cv > 0 && !any(out$weak[csel]))
            out$normalised[idx] <- out$area[idx] / cv
        }
      }

      # Optionally express everything relative to one reference lane.
      ref <- input$ref_lane %||% "none"
      out$relative <- NA_real_
      if (!identical(ref, "none")) {
        rid <- suppressWarnings(as.integer(ref))
        base_col <- if (identical(ctrl, "none")) "area" else "normalised"
        for (rw in unique(out$row_id)) {
          idx <- out$row_id == rw
          rv  <- out[[base_col]][idx & out$lane_id == rid]
          if (length(rv) == 1 && is.finite(rv) && rv > 0)
            out$relative[idx] <- out[[base_col]][idx] / rv
        }
      }
      out
    })

    # ---- Pickers -------------------------------------------------------------
    output$control_picker <- shiny::renderUI({
      if (!nrow(state$rows))
        return(shiny::p("Add a band row first.",
                        style = "color:#7A8FAD;font-size:0.85rem;"))
      ch <- stats::setNames(as.character(state$rows$id), state$rows$label)
      pre <- if (any(state$rows$control))
        as.character(state$rows$id[state$rows$control][1]) else NULL
      shiny::selectInput(ns("control_row"), "Loading Control Row",
                         choices = c("None" = "none", ch),
                         selected = pre %||% (shiny::isolate(input$control_row) %||% "none"))
    })

    output$reference_picker <- shiny::renderUI({
      if (!nrow(state$lanes))
        return(NULL)
      ch <- stats::setNames(as.character(state$lanes$id), state$lanes$label)
      shiny::selectInput(ns("ref_lane"), "Reference Lane (optional)",
                         choices = c("None" = "none", ch),
                         selected = shiny::isolate(input$ref_lane) %||% "none")
    })

    # ---- Bar chart -----------------------------------------------------------
    # Offer normalised / relative only once they actually exist, so the
    # dropdown never advertises a view that would come back empty.
    shiny::observe({
      d <- tryCatch(dens_results(), error = function(e) NULL)
      ch <- c("Band area (a.u.)" = "area")
      if (!is.null(d)) {
        if (any(is.finite(d$normalised))) ch <- c(ch, "Band area / loading control" = "normalised")
        if (any(is.finite(d$relative)))   ch <- c(ch, "Relative to reference lane" = "relative")
      }
      cur <- shiny::isolate(input$bar_value) %||% "area"
      shiny::updateSelectInput(session, "bar_value", choices = ch,
                               selected = if (cur %in% ch) cur else utils::tail(ch, 1))
    })

    bar_plot <- shiny::reactive({
      d <- dens_results()
      shiny::req(!is.null(d), nrow(d) > 0)
      .gelan_bar_plot(d,
        value           = input$bar_value %||% "area",
        horizontal      = identical(input$bar_dir %||% "h", "h"),
        mark_unreliable = isTRUE(input$bar_mark),
        lane_levels     = lane_labels())
    })

    output$dbar <- shiny::renderPlot({
      if (!nrow(state$lanes) || !nrow(state$rows)) {
        graphics::par(mar = c(0, 0, 0, 0)); graphics::plot.new()
        graphics::text(0.5, 0.5, "Mark lanes and band rows to quantify them",
                       cex = 1.05, col = CG_PALETTE$muted)
        return(invisible())
      }
      g <- bar_plot()
      shiny::req(!is.null(g))
      .gelan_dark_overlay(g)
    }, bg = "transparent")

    # ---- Gel plot ------------------------------------------------------------
    output$dplot <- shiny::renderPlot({
      shiny::req(state$image)
      graphics::par(mar = c(0, 0, 0, 0))
      plot(1, type = "n",
           xlim = c(0, state$image_width), ylim = c(0, state$image_height),
           xlab = "", ylab = "", axes = FALSE, asp = 1)
      graphics::rasterImage(grDevices::as.raster(state$image),
        0, 0, state$image_width, state$image_height)

      if (nrow(state$rows)) {
        for (k in seq_len(nrow(state$rows))) {
          col <- if (isTRUE(state$rows$control[k])) CG_PALETTE$accent_green
                 else CG_PALETTE$accent_warm
          graphics::rect(0, state$rows$y1[k], state$image_width, state$rows$y2[k],
                         border = col, lwd = 2, lty = 2,
                         col = grDevices::adjustcolor(col, alpha.f = 0.12))
          graphics::text(state$image_width, mean(c(state$rows$y1[k], state$rows$y2[k])),
                         paste0(" ", state$rows$label[k]), adj = c(1, -0.4),
                         col = col, font = 2, cex = 0.85)
        }
      }

      if (nrow(state$lanes)) {
        w <- input$lane_w %||% 30
        for (i in seq_len(nrow(state$lanes))) {
          x <- state$lanes$x[i]
          graphics::rect(x - w / 2, 0, x + w / 2, state$image_height,
                         border = CG_PALETTE$accent, lwd = 1.5,
                         col = grDevices::adjustcolor(CG_PALETTE$accent, alpha.f = 0.08))
          graphics::text(x, state$image_height, state$lanes$label[i],
                         adj = c(0.5, 1.3), col = CG_PALETTE$accent,
                         font = 2, cex = 0.8, srt = 90)
        }
      }
    })

    # ---- Profile plot --------------------------------------------------------
    output$dprofile <- shiny::renderPlot({
      pl <- dens_profiles()
      shiny::req(length(pl) > 0)
      H <- state$image_height
      lv <- unique(vapply(pl, function(L) L$label, ""))

      df <- do.call(rbind, lapply(pl, function(L)
        data.frame(lane = L$label,
                   dist = seq_along(L$prof),
                   signal = L$prof, base = L$base)))
      df$lane <- factor(df$lane, levels = lv)

      g <- ggplot2::ggplot(df, ggplot2::aes(x = dist))
      if (nrow(state$rows)) {
        rects <- do.call(rbind, lapply(seq_len(nrow(state$rows)), function(k) {
          rr <- .gelan_rows_from_band(state$rows$y1[k], state$rows$y2[k], H, nrow(state$sig))
          data.frame(xmin = rr[["r1"]], xmax = rr[["r2"]],
                     ctrl = isTRUE(state$rows$control[k]))
        }))
        g <- g + ggplot2::geom_rect(data = rects, inherit.aes = FALSE,
          ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf,
                       fill = ctrl), alpha = 0.18) +
          ggplot2::scale_fill_manual(values = c("FALSE" = CG_PALETTE$accent_warm,
                                                "TRUE"  = CG_PALETTE$accent_green),
                                     guide = "none")
      }

      g +
        ggplot2::geom_line(ggplot2::aes(y = base), colour = CG_PALETTE$muted,
                           linetype = 2, linewidth = 0.4) +
        ggplot2::geom_line(ggplot2::aes(y = signal), colour = CG_PALETTE$accent,
                           linewidth = 0.6) +
        ggplot2::facet_wrap(~lane, ncol = 2, scales = "free_y") +
        ggplot2::labs(x = "Migration distance (px from top of image)",
                      y = "Mean lane signal (a.u.)") +
        theme_cg_dark() +
        ggplot2::theme(strip.text = ggplot2::element_text(
          colour = CG_PALETTE$fg, face = "bold", size = 9))
    })

    # ---- Right-column panels --------------------------------------------------
    output$lane_list <- shiny::renderUI({
      if (!nrow(state$lanes))
        return(shiny::p("No lanes marked",
          style = "color:#7A8FAD;font-size:0.9rem;padding:0.5rem;"))
      rows <- lapply(seq_len(nrow(state$lanes)), function(i) {
        mid <- state$lanes$id[i]
        shiny::div(style = "background:#1E2D45;padding:8px;border-radius:4px;margin-bottom:8px;",
          shiny::div(style = "display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;",
            shiny::span(sprintf("x = %d", round(state$lanes$x[i])),
                        style = "color:#7A8FAD;font-size:0.85rem;"),
            shiny::actionButton(ns(paste0("ldell_", mid)), "\u2715",
              style = "background:#FF5C5C;color:white;border:none;padding:2px 8px;font-size:0.8rem;border-radius:3px;cursor:pointer;")),
          shiny::textInput(ns(paste0("llab_", mid)), NULL,
                           value = state$lanes$label[i], width = "100%"))
      })
      shiny::div(style = "max-height:320px;overflow-y:auto;", shiny::tagList(rows))
    })

    output$row_list <- shiny::renderUI({
      if (!nrow(state$rows))
        return(shiny::p("No band rows marked",
          style = "color:#7A8FAD;font-size:0.9rem;padding:0.5rem;"))
      ctrl <- input$control_row %||% "none"
      rows <- lapply(seq_len(nrow(state$rows)), function(k) {
        mid <- state$rows$id[k]
        is_ctrl <- identical(as.character(mid), ctrl)
        shiny::div(style = sprintf(
          "background:#1E2D45;padding:8px;border-radius:4px;margin-bottom:8px;border-left:3px solid %s;",
          if (is_ctrl) "#00E5A0" else "#FF7B47"),
          shiny::div(style = "display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;",
            shiny::span(sprintf("%d px deep",
                                round(abs(state$rows$y2[k] - state$rows$y1[k]))),
                        style = "color:#7A8FAD;font-size:0.85rem;"),
            shiny::actionButton(ns(paste0("rdel_", mid)), "\u2715",
              style = "background:#FF5C5C;color:white;border:none;padding:2px 8px;font-size:0.8rem;border-radius:3px;cursor:pointer;")),
          shiny::textInput(ns(paste0("rlab_", mid)), NULL,
                           value = state$rows$label[k], width = "100%"),
          if (is_ctrl) shiny::div("loading control",
            style = "color:#00E5A0;font-size:0.72rem;font-weight:bold;"))
      })
      shiny::div(style = "max-height:320px;overflow-y:auto;", shiny::tagList(rows))
    })

    output$dstats <- shiny::renderUI({
      if (!nrow(state$lanes) || !nrow(state$rows))
        return(shiny::tagList(
          status_pill("warning", "Not ready"),
          shiny::p("Mark at least one lane and one band row.",
                   style = "color:#7A8FAD;font-size:0.85rem;padding-top:0.5rem;")))
      d <- dens_results()
      nsat <- sum(d$saturated)
      shiny::tagList(
        status_pill("ready", sprintf("%d lanes \u00d7 %d rows",
                                     nrow(state$lanes), nrow(state$rows))),
        shiny::br(),
        result_badge("Measurements", nrow(d)),
        result_badge("Background",
                     switch(input$bg_method %||% "ball",
                            ball = sprintf("Ball r=%d", input$bg_radius %||% 50),
                            line = "Straight line", none = "None"),
                     tone = "green"),
        if (nsat > 0)
          shiny::div(style = "color:#FF5C5C;font-size:0.8rem;padding-top:0.5rem;font-weight:bold;",
            sprintf("%d band%s saturated - those areas are invalid.",
                    nsat, if (nsat == 1) "" else "s")),
        if (sum(d$weak) > 0)
          shiny::div(style = "color:#FFB84D;font-size:0.8rem;padding-top:0.4rem;",
            sprintf("%d band%s below detection (peak under %d\u00d7 lane noise).",
                    sum(d$weak), if (sum(d$weak) == 1) "" else "s", GELAN_SNR_MIN)),
        if (identical(input$control_row %||% "none", "none"))
          shiny::div(style = "color:#7A8FAD;font-size:0.78rem;padding-top:0.5rem;",
            "No loading control set - areas are raw and comparable only within a lane.")
      )
    })

    # ---- Results table --------------------------------------------------------
    dens_table <- shiny::reactive({
      d <- dens_results()
      shiny::req(!is.null(d), nrow(d) > 0)
      out <- data.frame(Lane = d$lane, Row = d$row,
                        `Area (a.u.)` = round(d$area, 1), check.names = FALSE)
      if (any(is.finite(d$mw)))
        out[["MW (kDa)"]] <- ifelse(is.finite(d$mw), sprintf("%.1f", d$mw), "\u2014")
      if (any(is.finite(d$normalised)))
        out[["vs control"]] <- ifelse(is.finite(d$normalised),
                                      sprintf("%.3f", d$normalised), "\u2014")
      if (any(is.finite(d$relative)))
        out[["vs ref lane"]] <- ifelse(is.finite(d$relative),
                                       sprintf("%.3f", d$relative), "\u2014")
      note <- ifelse(d$saturated, "saturated",
                     ifelse(d$weak, "below detection", ""))
      if (any(nzchar(note))) out[["Note"]] <- note
      out
    })

    output$dtable <- DT::renderDT({
      if (!nrow(state$lanes) || !nrow(state$rows))
        return(DT::datatable(
          data.frame(` ` = "Mark lanes and band rows to measure them.",
                     check.names = FALSE),
          rownames = FALSE, options = list(dom = "t")))
      DT::datatable(dens_table(), rownames = FALSE,
                    options = list(dom = "tp", pageLength = 15, ordering = FALSE))
    })

    # ---- Densitometry exports --------------------------------------------------
    output$dl_bar_png <- shiny::downloadHandler(
      filename = function() ts_filename("gel_band_quantification", "png"),
      content  = function(file) {
        g <- tryCatch(shiny::isolate(bar_plot()), error = function(e) NULL)
        if (is.null(g)) {
          ggplot2::ggsave(file, ggplot2::ggplot() + ggplot2::theme_void(),
                          width = 6, height = 4, dpi = 300, bg = "white")
          return(invisible())
        }
        d      <- shiny::isolate(dens_results())
        n_lane <- length(unique(d$lane))
        n_row  <- max(1L, length(unique(d$row[!d$control])))
        horiz  <- identical(shiny::isolate(input$bar_dir) %||% "h", "h")

        # Size to the data: bars keep a constant thickness rather than being
        # stretched or crushed to fit a fixed canvas.
        if (horiz) {
          w <- 3.2 + 2.4 * n_row
          h <- max(2.6, 0.32 * n_lane + 1.1)
        } else {
          w <- max(3.4, 0.42 * n_lane + 1.2) * min(n_row, 2)
          h <- 5.2
        }
        ggplot2::ggsave(file, g, width = w, height = h, dpi = 300,
                        bg = "white", limitsize = FALSE)
        shiny::showNotification("\u2713 Bar chart exported",
                                type = "message", duration = 3)
      })

    output$dl_prof_png <- shiny::downloadHandler(
      filename = function() ts_filename("gel_lane_profiles", "png"),
      content  = function(file) {
        pl <- shiny::isolate(dens_profiles())
        if (!length(pl)) {
          ggplot2::ggsave(file, ggplot2::ggplot() + ggplot2::theme_void(),
                          width = 6, height = 4, dpi = 300, bg = "white")
          return(invisible())
        }
        H  <- shiny::isolate(state$image_height)
        rw <- shiny::isolate(state$rows)
        df <- do.call(rbind, lapply(pl, function(L)
          data.frame(lane = L$label, dist = seq_along(L$prof),
                     signal = L$prof, base = L$base)))
        df$lane <- factor(df$lane, levels = unique(vapply(pl, function(L) L$label, "")))

        g <- ggplot2::ggplot(df, ggplot2::aes(x = dist))
        if (nrow(rw)) {
          rects <- do.call(rbind, lapply(seq_len(nrow(rw)), function(k) {
            rr <- .gelan_rows_from_band(rw$y1[k], rw$y2[k], H, nrow(shiny::isolate(state$sig)))
            data.frame(xmin = rr[["r1"]], xmax = rr[["r2"]])
          }))
          g <- g + ggplot2::geom_rect(data = rects, inherit.aes = FALSE,
            ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = "grey60", alpha = 0.22)
        }
        g <- g +
          ggplot2::geom_line(ggplot2::aes(y = base), colour = "grey45",
                             linetype = 2, linewidth = 0.35) +
          ggplot2::geom_line(ggplot2::aes(y = signal), colour = "black",
                             linewidth = 0.5) +
          ggplot2::facet_wrap(~lane, ncol = 2, scales = "free_y") +
          ggplot2::labs(x = "Migration distance (px from top of image)",
                        y = "Mean lane signal (a.u.)") +
          ggplot2::theme_minimal(base_size = 11) +
          theme_cg_publication() +
          ggplot2::theme(
            strip.text       = ggplot2::element_text(face = "bold", size = 9),
            panel.grid.minor = ggplot2::element_blank(),
            plot.margin      = ggplot2::margin(10, 12, 8, 10))

        nrows <- ceiling(length(pl) / 2)
        ggplot2::ggsave(file, g, width = 8, height = max(2.6, 1.6 * nrows),
                        dpi = 300, bg = "white", limitsize = FALSE)
        shiny::showNotification("\u2713 Lane profiles exported",
                                type = "message", duration = 3)
      })

    output$dl_dens_png <- shiny::downloadHandler(
      filename = function() ts_filename("gel_densitometry", "png"),
      content  = function(file) {
        if (!nrow(shiny::isolate(state$lanes)) || !nrow(shiny::isolate(state$rows))) {
          ggplot2::ggsave(file, ggplot2::ggplot() + ggplot2::theme_void(),
                          width = 6, height = 2, dpi = 300, bg = "white")
          return(invisible())
        }
        g  <- .gelan_table_grob(shiny::isolate(dens_table()))
        sz <- .gelan_table_size(g)
        grDevices::png(file, width = sz[["width"]], height = sz[["height"]],
                       units = "in", res = 300, bg = "white")
        grid::grid.draw(g)
        grDevices::dev.off()
        shiny::showNotification("\u2713 Densitometry table exported",
                                type = "message", duration = 3)
      })

    output$dl_dens_csv <- shiny::downloadHandler(
      filename = function() ts_filename("gel_densitometry", "csv"),
      content  = function(file) {
        if (!nrow(shiny::isolate(state$lanes)) || !nrow(shiny::isolate(state$rows))) {
          utils::write.csv(data.frame(), file, row.names = FALSE); return(invisible())
        }
        d <- shiny::isolate(dens_results())
        con <- file(file, "w"); on.exit(close(con))
        utils::write.csv(d[, c("lane", "row", "area", "peak_row", "mw",
                               "saturated", "normalised", "relative")],
                         con, row.names = FALSE)
        writeLines(c("",
          sprintf("# lane_width_px,%s", shiny::isolate(input$lane_w)),
          sprintf("# background,%s", shiny::isolate(input$bg_method)),
          sprintf("# rolling_ball_radius_px,%s", shiny::isolate(input$bg_radius)),
          "# area is in arbitrary units: sum of baseline-corrected mean lane signal over the band row"),
          con)
      })


    # ==========================================================================
    # Session-start example
    # ==========================================================================
    # One-shot self-destructing observer, the same pattern AKTA / BCA / CPM /
    # Gel: Annotate use. Routes the bundled image through .load_gel_image() so
    # the example and a real upload populate state identically, then places
    # markers for both modes so neither tab opens on an empty plot.
    .gelan_load_example <- function() {
      img <- .gelan_example_image()
      if (is.null(img)) return(invisible())
      .load_gel_image(img)                    # this also clears all markers
      E <- .GELAN_EXAMPLE
      H <- state$image_height
      W <- state$image_width

      # Marker coordinates were measured on one specific image. If the bundled
      # file is ever swapped for a different size, show the gel and stop -
      # markers landing in the wrong places would look like a tool bug.
      if (!identical(as.integer(H), as.integer(E$image_height))) {
        message("[Gel: Analysis] example image is ", W, "x", H,
                "; expected height ", E$image_height,
                " - loading image without markers.")
        return(invisible())
      }

      to_y <- function(row) H - row               # image row -> plot y

      state$well  <- data.frame(x = W / 2, y = to_y(E$well_row))
      state$front <- data.frame(x = W / 2, y = to_y(E$front_row))

      n <- length(E$ladder_rows)
      state$ladder <- data.frame(
        id = seq_len(n), x = E$ladder_x, y = to_y(E$ladder_rows),
        mw = E$ladder_mw, include = TRUE, manual = FALSE)

      ns_ <- length(E$sample_rows)
      state$samples <- data.frame(
        id = n + seq_len(ns_), x = E$sample_x, y = to_y(E$sample_rows),
        label = sprintf("Band %d", seq_len(ns_)), stringsAsFactors = FALSE)

      nl <- length(E$lane_x)
      state$lanes <- data.frame(
        id = n + ns_ + seq_len(nl), x = E$lane_x,
        label = sprintf("Lane %d", seq_len(nl)), stringsAsFactors = FALSE)

      nr <- length(E$row_centres)
      state$rows <- data.frame(
        id = n + ns_ + nl + seq_len(nr),
        y1 = to_y(E$row_centres + E$row_halfwidth),
        y2 = to_y(E$row_centres - E$row_halfwidth),
        label = E$row_labels,
        control = seq_len(nr) == E$control_index,
        stringsAsFactors = FALSE)
      state$rows <- state$rows[order(-state$rows$y2), , drop = FALSE]

      state$next_id  <- n + ns_ + nl + nr + 1L
      state$n_sample <- ns_
      state$n_lane   <- nl
      state$n_row    <- nr

      shiny::updateSliderInput(session, "lane_w", value = E$lane_width)
      shiny::updateNumericInput(session, "n_lanes", value = nl)
    }

    .gelan_example_obs <- shiny::observe({
      .gelan_example_obs$destroy()
      tryCatch(.gelan_load_example(), error = function(e)
        message("[Gel: Analysis] example load failed: ", conditionMessage(e)))
    })

    # ---- Results reactive for the export bundler ---------------------------------
    shiny::reactive(list(
      fit          = fit(),
      ladder       = ladder_rf(),
      samples      = sample_res(),
      densitometry = tryCatch(dens_results(), error = function(e) NULL)
    ))
  })
}
