################################################################################
#  gel_figure.R  --  Gel figure: geometry, layout and drawing (no Shiny)
################################################################################
#
#  Used by the gel annotator (R/ws_gel.R). Three layers, each testable alone:
#
#    Geometry  Where a point on the original image ends up after the image is
#              flipped, rotated and cropped. Ladder bands and lanes are stored
#              in ORIGINAL pixel coordinates (from the top-left), so changing
#              the crop or rotation never moves a label off its band.
#    Scene     .gel_scene() lays the whole figure out in millimetres: images,
#              ticks, text, highlights. It is the only place that decides
#              where anything goes.
#    Drawing   Two painters draw the same scene and make no decisions:
#              www/gel.js on screen (SVG) and .gel_draw() for export (grid).
#              That is why the export matches the screen.
#
#  Scene coordinates: mm from the top-left, y downwards. Text is placed by its
#  baseline; angles are in degrees, anticlockwise.
#
################################################################################

# Apparent MW in kDa, top of the gel to the bottom.
GEL_LADDERS <- list(
  precision  = list(name = "Precision Plus",        mw = c(250, 150, 100, 75, 50, 37, 25, 20, 15, 10)),
  pageruler  = list(name = "PageRuler Plus",        mw = c(250, 130, 100, 70, 55, 35, 25, 15, 10)),
  pageruler1 = list(name = "PageRuler",             mw = c(180, 130, 100, 70, 55, 40, 35, 25, 15, 10)),
  spectra    = list(name = "Spectra Broad Range",   mw = c(260, 140, 100, 70, 50, 40, 35, 25, 15, 10)),
  prestained = list(name = "Color Prestained",      mw = c(245, 180, 135, 100, 75, 63, 48, 35, 25, 20, 17, 11)),
  broad      = list(name = "Broad Range",           mw = c(200, 116, 97, 66, 45, 31, 21, 14, 6)),
  custom     = list(name = "Custom",                mw = numeric(0))
)
# Same colours as fraction highlights in Chromatography, so lanes and fractions match.
GEL_HL_COLOURS <- c("#E9B949", "#56B4E9", "#E39AC6", "#2BC29A", "#F08A4B", "#B59BE0", "#9AA1AB")

# ---- An image and its settings -------------------------------------------------------
# rot: degrees clockwise. crop: NULL (all of it) or c(cx, cy, w, h), where the
# centre is in original pixels and the size in pixels of the rotated image.
# black, white: the input levels (%) that become black and white (a straight
# line between them, applied to the whole image).
.gel_panel <- function(id, name, W, H, file = name, ladder = "precision", example = FALSE) {
  list(id = id, name = name, file = file, W = W, H = H, rot = 0, flip = FALSE, crop = NULL, black = 0, white = 100,
       invert = FALSE, label = "", visible = TRUE, example = example,
       ladder = .gel_ladder(ladder))
}
.gel_ladder <- function(type, mw = GEL_LADDERS[[type]]$mw, old = NULL) {
  b <- data.frame(mw = mw, x = rep(NA_real_, length(mw)), y = rep(NA_real_, length(mw)))
  # Changing ladder keeps the marked positions, top to bottom.
  if (!is.null(old)) { n <- min(nrow(old), nrow(b)); if (n) b[seq_len(n), c("x", "y")] <- old[seq_len(n), c("x", "y")] }
  list(type = type, bands = b)
}

# ---- Geometry -----------------------------------------------------------------------------
.gel_rad <- function(p) p$rot * pi / 180
# Size of the image's bounding box once rotated.
.gel_canvas <- function(p) {
  c_ <- abs(cos(.gel_rad(p))); s_ <- abs(sin(.gel_rad(p)))
  c(p$W * c_ + p$H * s_, p$W * s_ + p$H * c_)
}
# Original pixels -> pixels of the rotated image, and back.
.gel_to_canvas <- function(p, x, y) {
  if (p$flip) x <- p$W - x
  a <- .gel_rad(p); cv <- .gel_canvas(p); dx <- x - p$W / 2; dy <- y - p$H / 2
  list(x = cos(a) * dx - sin(a) * dy + cv[1] / 2, y = sin(a) * dx + cos(a) * dy + cv[2] / 2)
}
.gel_from_canvas <- function(p, x, y) {
  a <- .gel_rad(p); cv <- .gel_canvas(p); dx <- x - cv[1] / 2; dy <- y - cv[2] / 2
  ox <- cos(a) * dx + sin(a) * dy + p$W / 2; oy <- -sin(a) * dx + cos(a) * dy + p$H / 2
  list(x = if (p$flip) p$W - ox else ox, y = oy)
}
# Largest upright rectangle with no blank corners inside a rotated W x H image.
.gel_inner <- function(W, H, a) {
  s <- abs(sin(a)); c_ <- abs(cos(a)); long <- max(W, H); short <- min(W, H)
  if (short <= 2 * s * c_ * long || abs(s - c_) < 1e-10) {
    x <- 0.5 * short
    if (W >= H) c(x / s, x / c_) else c(x / c_, x / s)
  } else { k <- c_^2 - s^2; c((W * c_ - H * s) / k, (H * c_ - W * s) / k) }
}
# The part of the rotated image that is shown: c(x0, y0, w, h).
.gel_view <- function(p) {
  cv <- .gel_canvas(p)
  if (is.null(p$crop)) { s <- .gel_inner(p$W, p$H, .gel_rad(p)); return(c((cv - s) / 2, s)) }
  m <- .gel_to_canvas(p, p$crop[1], p$crop[2]); w <- min(p$crop[3], cv[1]); h <- min(p$crop[4], cv[2])
  c(min(max(0, m$x - w / 2), cv[1] - w), min(max(0, m$y - h / 2), cv[2] - h), w, h)
}
# Original pixels <-> fractions (0-1) across and down the part shown.
.gel_to_frac <- function(p, x, y) { v <- .gel_view(p); m <- .gel_to_canvas(p, x, y); list(u = (m$x - v[1]) / v[3], v = (m$y - v[2]) / v[4]) }
.gel_from_frac <- function(p, u, v) { w <- .gel_view(p); .gel_from_canvas(p, w[1] + u * w[3], w[2] + v * w[4]) }
# A crop box given in fractions of the whole rotated image.
.gel_crop_from <- function(p, x, y, w, h) {
  cv <- .gel_canvas(p); m <- .gel_from_canvas(p, (x + w / 2) * cv[1], (y + h / 2) * cv[2])
  c(m$x, m$y, w * cv[1], h * cv[2])
}
# Rotation that makes a drawn line (dx, dy; y downwards) level, or upright if
# it was drawn nearer to upright.
.gel_level <- function(rot, dx, dy) {
  a <- ((atan2(dy, dx) * 180 / pi + 45) %% 90) - 45
  r <- (rot - a) %% 360; if (r > 180) r <- r - 360
  round(r, 2)
}

# ---- Pixels ---------------------------------------------------------------------------------
# First page of an image file, upright, on white. Bit depth is kept, so levels
# work on the full range of a 16-bit scan.
.gel_read <- function(path) {
  img <- magick::image_orient(magick::image_read(path)[1])
  if (isTRUE(magick::image_info(img)$matte)) img <- magick::image_background(img, "white", flatten = TRUE)
  magick::image_repage(img)
}
# The image as shown: flipped, rotated, cropped, levels applied. `max_px`
# limits the longer side (never enlarged). `whole`: ignore the crop.
.gel_pixels <- function(img, p, max_px = 1600, whole = FALSE) {
  cv <- .gel_canvas(p); v <- if (whole) c(0, 0, cv) else .gel_view(p)
  k <- min(1, max_px / max(v[3:4]))
  if (k < 1) img <- magick::image_resize(img, sprintf("%dx%d!", max(1, round(p$W * k)), max(1, round(p$H * k))))
  if (p$flip) img <- magick::image_flop(img)
  if (p$rot %% 360 != 0) img <- magick::image_repage(magick::image_rotate(magick::image_background(img, "white"), p$rot))
  i <- magick::image_info(img)
  if (!whole) {
    # Offsets from the centre, so a canvas a pixel bigger than calculated doesn't matter.
    w <- max(1, round(v[3] * k)); h <- max(1, round(v[4] * k))
    x0 <- round(i$width / 2 + (v[1] - cv[1] / 2) * k); y0 <- round(i$height / 2 + (v[2] - cv[2] / 2) * k)
    w <- min(w, i$width); h <- min(h, i$height)
    x0 <- max(0, min(x0, i$width - w)); y0 <- max(0, min(y0, i$height - h))
    img <- magick::image_repage(magick::image_crop(img, magick::geometry_area(w, h, x0, y0)))
  }
  if (p$black > 0 || p$white < 100) img <- magick::image_level(img, black_point = p$black, white_point = p$white)
  if (p$invert) img <- magick::image_negate(img)
  img
}
# Levels that spread the part shown over the full range, ignoring the darkest
# and lightest 0.5% of pixels.
.gel_auto_levels <- function(img, p) {
  p$black <- 0; p$white <- 100; p$invert <- FALSE
  g <- magick::image_convert(.gel_pixels(img, p, 500), colorspace = "gray")
  q <- stats::quantile(as.integer(magick::image_data(g, "gray")), c(0.005, 0.995), names = FALSE) / 255 * 100
  if (q[2] - q[1] < 2) return(c(0, 100))
  round(q, 1)
}

# ---- Text sizes ---------------------------------------------------------------------------------
.gel_cache <- new.env(parent = emptyenv())
# Arial where there is one, else the system's equivalent. The same font is
# measured here and used in the export.
.gel_family <- function() {
  if (is.null(.gel_cache$family)) {
    fam <- "sans"
    for (f in c("Arial", "Helvetica", "Liberation Sans")) {
      m <- tryCatch(systemfonts::match_font(f)$path, error = function(e) "")
      if (grepl(gsub(" ", "", substr(f, 1, 5)), basename(m), ignore.case = TRUE)) { fam <- f; break }
    }
    .gel_cache$family <- fam
  }
  .gel_cache$family
}
# Width in mm.
.gel_tw <- function(s, pt, bold = FALSE) {
  if (!length(s)) return(numeric(0))
  s <- as.character(s); out <- numeric(length(s)); ok <- nzchar(s)
  if (any(ok)) out[ok] <- systemfonts::string_width(s[ok], family = .gel_family(), bold = isTRUE(bold), size = pt, res = 720) / 720 * 25.4
  out
}

# ---- Lanes and highlights --------------------------------------------------------------------------
# Lanes left to right as shown, with the text each one gets.
.gel_lane_order <- function(doc, number = TRUE) {
  L <- doc$lanes; if (!length(doc$panels) || is.null(L) || !nrow(L)) return(NULL)
  f <- .gel_to_frac(doc$panels[[1]], L$x, L$y); L$u <- f$u
  L <- L[order(L$u), , drop = FALSE]; L$n <- seq_len(nrow(L)); rownames(L) <- NULL
  L$text <- ifelse(nzchar(trimws(L$name)), L$name, if (number) as.character(L$n) else "")
  L
}
# "5-8, 10" or "B8-B10" -> lane numbers. A lane can be given by name or number.
.gel_find_lanes <- function(spec, L) {
  toks <- trimws(unlist(strsplit(spec %||% "", "[,;]"))); toks <- toks[nzchar(toks)]
  one <- function(t) {
    t <- trimws(t); i <- which(tolower(trimws(L$name)) == tolower(t)); if (length(i)) return(i[1])
    n <- suppressWarnings(as.integer(t)); if (grepl("^[0-9]+$", t) && n >= 1 && n <= nrow(L)) n else NA_integer_
  }
  hit <- integer(0); bad <- character(0)
  for (t in toks) {
    i <- one(t)
    if (is.na(i)) for (k in gregexpr("[-–]", t)[[1]]) if (k > 1) {       # names may contain hyphens, so try each one
      a <- one(substr(t, 1, k - 1)); b <- one(substring(t, k + 1))
      if (!is.na(a) && !is.na(b)) { i <- seq(a, b); break }
    }
    if (anyNA(i)) bad <- c(bad, t) else hit <- c(hit, i)
  }
  list(i = unique(hit), bad = bad)
}

# ---- Scene -----------------------------------------------------------------------------------------------
# Positions at least `d` apart, moved as little as possible.
.gel_spread <- function(y, d) {
  if (length(y) < 2) return(y)
  o <- order(y); i <- seq_along(y); z <- stats::isoreg(i, y[o] - d * i)$yf + d * i
  out <- y; out[o] <- z; out
}
GEL_OPTS <- list(width = 120, pt = 9, bold = FALSE, gap = 1.5, orient = "45", number = TRUE, unit = "each", side = "left",
                 ticks = TRUE, outline = FALSE, hl_style = "shade")

# The whole figure in mm. `doc`: list(panels, lanes, rows, hl). `o`: GEL_OPTS.
.gel_scene <- function(doc, o = GEL_OPTS) {
  vis <- unname(Filter(function(p) isTRUE(p$visible), doc$panels))     # named numbers would reach the browser as objects
  if (!length(vis)) return(NULL)
  em <- o$pt * 0.3528; cap <- 0.716 * em; lh <- 1.3 * em; gap <- 0.35 * em; tick <- if (o$ticks) 0.45 * em else 0
  ang <- as.numeric(o$orient); left <- identical(o$side, "left")
  lines <- list(); texts <- list(); rects <- list()
  tx <- function(x, y, s, hj = "start", angle = 0) texts[[length(texts) + 1]] <<- list(x = x, y = y, s = s, hj = hj, angle = angle)
  ln <- function(x1, y1, x2, y2) lines[[length(lines) + 1]] <<- list(x1 = x1, y1 = y1, x2 = x2, y2 = y2)
  rc <- function(x, y, w, h, fill = "none", alpha = 1, stroke = "none", sw = 0)
    rects[[length(rects) + 1]] <<- list(x = x, y = y, w = w, h = h, fill = fill, alpha = alpha, stroke = stroke, sw = sw)

  # What has to be written
  lad <- do.call(rbind, lapply(seq_along(vis), function(k) {
    b <- vis[[k]]$ladder$bands; b$i <- seq_len(nrow(b)); b <- b[is.finite(b$y), , drop = FALSE]; if (!nrow(b)) return(NULL)
    b$v <- .gel_to_frac(vis[[k]], b$x, b$y)$v; b <- b[b$v >= 0 & b$v <= 1, , drop = FALSE]
    if (nrow(b)) cbind(b, k = k, id = vis[[k]]$id) else NULL
  }))
  if (!is.null(lad)) lad$s <- paste0(format(lad$mw, trim = TRUE, drop0trailing = TRUE), if (o$unit == "each") " kDa" else "")
  L <- .gel_lane_order(doc, o$number); if (!is.null(L)) L <- L[L$u >= 0 & L$u <= 1, , drop = FALSE]
  if (!is.null(L) && !nrow(L)) L <- NULL
  rows <- if (is.null(L)) list() else doc$rows
  labs <- vapply(vis, function(p) trimws(p$label %||% ""), "")
  nw <- if (is.null(L)) numeric(0) else .gel_tw(L$text, o$pt, o$bold)
  has_names <- any(nw > 0)

  # Margins. Names can stick out past the image, which depends on its width,
  # which depends on the margins, hence the few passes.
  lad_w <- if (is.null(lad)) 0 else tick + gap + max(.gel_tw(c(lad$s, if (o$unit == "top") "kDa"), o$pt, o$bold))
  lab_w <- if (any(nzchar(labs))) 2 * gap + max(.gel_tw(labs, o$pt, o$bold)) else 0
  ttl_w <- if (length(rows)) 2 * gap + max(.gel_tw(vapply(rows, `[[`, "", "title"), o$pt, o$bold)) else 0
  base_l <- max(if (left) lad_w else lab_w, ttl_w); base_r <- if (left) lab_w else lad_w
  pad <- 0.25 * em; ml <- base_l; mr <- base_r
  over <- if (!has_names) list(l = 0, r = 0) else switch(o$orient, "0" = list(l = nw / 2, r = nw / 2),
    "90" = list(l = cap / 2, r = cap / 2), list(l = cap * 0.5, r = nw * cos(pi / 4) + 0.2 * em))
  for (pass in 1:6) {
    pw <- max(0.3 * o$width, o$width - ml - mr - 2 * pad)
    if (has_names) { ml <- max(base_l, over$l - L$u * pw); mr <- max(base_r, over$r - (1 - L$u) * pw) }
  }
  x0 <- pad + ml; W <- x0 + pw + mr + pad

  # Above the first image, measured upwards from its top edge
  hl <- if (is.null(L)) list() else Filter(function(h) length(h$i), lapply(doc$hl, function(h) c(h, .gel_find_lanes(h$spec, L)["i"])))
  up <- 0; bar_h <- 0.45 * em
  ph <- vapply(vis, function(p) { v <- .gel_view(p); pw * v[4] / v[3] }, 0)
  rel <- c(0, cumsum(ph + o$gap))[seq_along(ph)]             # top of each image below the first one's top
  # Ladder labels too close together are moved apart, which can push the top
  # ones (and the "kDa" heading) above the first image: `rise` is how far.
  rise <- 0
  if (!is.null(lad)) {
    lad$ty <- rel[lad$k] + lad$v * ph[lad$k]; lad$ly <- .gel_spread(lad$ty, 1.02 * em)
    rise <- cap / 2 - min(lad$ly) + if (o$unit == "top") 1.15 * em else 0
  }
  if (length(hl) && o$hl_style == "bar") up <- up + bar_h + gap
  # Keep row titles (left) and overhanging lane names (right) clear of them.
  if (rise > 0 && ((left && length(rows)) || !left)) up <- max(up, rise + 0.2 * em)
  lane_tick <- if (!is.null(L) && has_names && !length(rows)) tick else 0
  bar_up <- up; up <- up + lane_tick + if (is.null(L)) 0 else gap
  row_y <- numeric(0)
  for (r in rev(seq_along(rows))) { row_y[r] <- up + (lh - cap) / 2; up <- up + lh }
  if (length(rows) && has_names) up <- up + 0.3 * em
  name_y <- up
  if (has_names) up <- up + switch(o$orient, "0" = cap, "90" = max(nw), max(nw) * sin(pi / 4) + cap * cos(pi / 4))
  top <- max(up, rise) + pad
  py <- top + rel
  panels <- lapply(seq_along(vis), function(k) list(id = vis[[k]]$id, x = x0, y = py[k], w = pw, h = ph[k]))
  bottom <- py[length(py)] + ph[length(ph)]

  # Highlights: on the first image in the list, or a bar above the lanes
  if (length(hl)) {
    xs <- x0 + L$u * pw; sp <- if (nrow(L) > 1) diff(xs) else 0.09 * pw
    near <- if (nrow(L) > 1) pmin(c(Inf, sp), c(sp, Inf)) else sp
    near <- pmin(near, 1.3 * stats::median(sp))
    k <- match(doc$panels[[1]]$id, vapply(vis, `[[`, "", "id")); if (is.na(k)) k <- 1
    for (h in hl) for (g in split(sort(h$i), cumsum(c(1, diff(sort(h$i)) != 1)))) {      # runs of neighbouring lanes
      a <- max(x0, xs[g[1]] - 0.45 * near[g[1]]); b <- min(x0 + pw, xs[g[length(g)]] + 0.45 * near[g[length(g)]])
      switch(o$hl_style,
        bar = rc(a, top - gap * 0.6 - bar_h, b - a, bar_h, h$colour),
        outline = rc(a, py[k], b - a, ph[k], stroke = h$colour, sw = 0.5),
        rc(a, py[k], b - a, ph[k], h$colour, 0.28))
    }
  }
  if (isTRUE(o$outline)) for (p in panels) rc(p$x, p$y, p$w, p$h, stroke = "#000000", sw = 0.25)

  # Ladder: tick at the band, label beside it. Labels too close together are
  # moved apart and their ticks slope to the band.
  if (!is.null(lad)) {
    lad$ty <- lad$ty + top; lad$ly <- lad$ly + top
    ex <- if (left) x0 else x0 + pw; d <- if (left) -1 else 1
    for (j in seq_len(nrow(lad))) {
      if (tick > 0) ln(ex, lad$ty[j], ex + d * tick, lad$ly[j])
      tx(ex + d * (tick + gap), lad$ly[j] + cap / 2, lad$s[j], if (left) "end" else "start")
    }
    if (o$unit == "top") tx(ex + d * (tick + gap), min(lad$ly) + cap / 2 - 1.15 * em, "kDa", if (left) "end" else "start")
    bottom <- max(bottom, lad$ly + cap / 2)
  }
  # Label beside each image, on the other side from the ladder
  for (k in which(nzchar(labs)))
    tx(if (left) x0 + pw + 2 * gap else x0 - 2 * gap, py[k] + ph[k] / 2 + cap / 2, labs[k], if (left) "start" else "end")
  # Lanes
  if (!is.null(L)) {
    xs <- x0 + L$u * pw
    for (i in seq_len(nrow(L))) {
      if (lane_tick > 0 && nzchar(L$text[i])) ln(xs[i], top - bar_up, xs[i], top - bar_up - lane_tick)
      if (nzchar(L$text[i])) switch(o$orient,
        "0" = tx(xs[i], top - name_y, L$text[i], "middle"),
        "90" = tx(xs[i] + cap / 2, top - name_y, L$text[i], "start", 90),
        tx(xs[i] + 0.2 * em, top - name_y, L$text[i], "start", 45))
      for (r in seq_along(rows)) {
        s <- trimws(rows[[r]]$vals[[L$id[i]]] %||% "")
        if (nzchar(s)) tx(xs[i], top - row_y[r], if (s == "-") "−" else s, "middle")     # a real minus sign
      }
    }
    for (r in seq_along(rows)) if (nzchar(rows[[r]]$title)) tx(x0 - 2 * gap, top - row_y[r], rows[[r]]$title, "end")
  }

  handles <- c(
    if (!is.null(lad)) lapply(seq_len(nrow(lad)), function(j) list(kind = "ladder", id = lad$i[j], panel = lad$id[j],
      x = if (left) x0 else x0 + pw, y = lad$ty[j], s = paste(format(lad$mw[j], trim = TRUE), "kDa"))),
    if (!is.null(L)) lapply(seq_len(nrow(L)), function(i) list(kind = "lane", id = L$id[i], panel = panels[[1]]$id,
      x = x0 + L$u[i] * pw, y = top, s = paste("Lane", if (nzchar(L$text[i])) L$text[i] else L$n[i]))))
  list(W = W, H = bottom + pad, pt = o$pt, bold = isTRUE(o$bold), panels = panels, rects = rects, lines = lines, texts = texts,
       handles = handles)
}

# ---- Export ------------------------------------------------------------------------------------------------
# Draw a scene on the open device. `imgs`: panel id -> magick image.
.gel_draw <- function(sc, imgs, bg = "white") {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(width = grid::unit(sc$W, "mm"), height = grid::unit(sc$H, "mm"), clip = "off"))
  on.exit(grid::popViewport())
  X <- function(x) grid::unit(x, "mm"); Y <- function(y) grid::unit(sc$H - y, "mm"); lwd <- function(mm) mm * 96 / 25.4
  if (!identical(bg, "transparent")) grid::grid.rect(gp = grid::gpar(fill = bg, col = NA))
  for (p in sc$panels) grid::grid.raster(grDevices::as.raster(imgs[[p$id]]), X(p$x), Y(p$y), X(p$w), X(p$h), just = c("left", "top"),
                                         interpolate = TRUE)
  for (r in sc$rects) grid::grid.rect(X(r$x), Y(r$y), X(r$w), X(r$h), just = c("left", "top"),
    gp = grid::gpar(fill = if (r$fill == "none") NA else grDevices::adjustcolor(r$fill, r$alpha),
                    col = if (r$stroke == "none") NA else r$stroke, lwd = lwd(max(r$sw, 0.01)), linejoin = "mitre"))
  for (l in sc$lines) grid::grid.segments(X(l$x1), Y(l$y1), X(l$x2), Y(l$y2), gp = grid::gpar(col = "black", lwd = lwd(0.2), lineend = "butt"))
  hj <- c(start = 0, middle = 0.5, end = 1)
  for (t in sc$texts) grid::grid.text(t$s, X(t$x), Y(t$y), hjust = hj[[t$hj]], vjust = 0, rot = t$angle,
    gp = grid::gpar(fontsize = sc$pt, fontface = if (sc$bold) "bold" else "plain", fontfamily = .gel_family(), col = "black"))
  invisible()
}
# Write a figure. `get_img(panel_id, max_px)` gives each image at the size needed.
.gel_export <- function(file, sc, get_img, fmt = "tiff", dpi = 600, bg = "transparent") {
  imgs <- list(); for (p in sc$panels) imgs[[p$id]] <- get_img(p$id, min(5000, ceiling(max(p$w, p$h) / 25.4 * dpi)))
  w <- sc$W / 25.4; h <- sc$H / 25.4; out <- if (fmt == "tiff") tempfile(fileext = ".png") else file
  prev <- grDevices::dev.cur()
  switch(fmt,
    pdf = grDevices::cairo_pdf(out, width = w, height = h, bg = bg),
    svg = svglite::svglite(out, width = w, height = h, bg = bg),
    grDevices::png(out, width = round(w * dpi), height = round(h * dpi), units = "px", res = dpi, bg = bg, type = "cairo"))
  dev <- grDevices::dev.cur()
  tryCatch(.gel_draw(sc, imgs, bg), finally = { grDevices::dev.off(dev); if (prev > 1 && prev %in% grDevices::dev.list()) grDevices::dev.set(prev) })
  # R's own tiff() ignores a transparent background on Windows, so the TIFF is
  # made from the PNG, which keeps it.
  if (fmt == "tiff") {
    magick::image_write(magick::image_read(out), file, format = "tiff", compression = "LZW", density = sprintf("%dx%d", dpi, dpi))
    unlink(out)
  }
  invisible(file)
}
