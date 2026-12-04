################################################################################
#  gel_image.R  --  Opening gel and blot images at full depth (no Shiny)
################################################################################
#
#  Used by all three gel tools. The ChemiDoc exports an image in three ways:
#
#    Image Lab    .scn, .mscn   the camera's own numbers (16 bit) and its settings
#    Analysis     .raw16.tif    the camera's own numbers (16 bit)
#    Publication  .tif, .jpg    the picture on the screen: 8 bit, and stretched
#                               until the strongest pixels are pure black
#
#  The first two can be measured. The third can be used for molecular weights, but
#  its strongest bands are cut off, so densitometry says so.
#
#  gel_open() -> a list of images (one per channel), each with
#    sig    integer matrix [row from the top, column], high = more signal, 0-65535
#    full   the number that means "off the scale", or NA
#    kind   "raw" (can be measured) or "picture"
#    img    the same as a magick image, dark bands on white, for drawing
#
################################################################################

GEL_FILES <- c(".scn", ".mscn", ".tif", ".tiff", ".png", ".jpg", ".jpeg")

gel_open <- function(path, name = basename(path)) {
  n <- file.size(path); if (!is.finite(n) || n < 100) stop("the file is empty")
  top <- readBin(path, "raw", min(n, 400)); txt <- rawToChar(top[top != as.raw(0)])
  ims <- if (grepl("^MIME-Version", txt, useBytes = TRUE)) .gel_scn(path, n) else if (grepl("^.{0,4}Stable File Version", txt, useBytes = TRUE)) stop("it is in Bio-Rad's old .1sc format. Open it in Image Lab and save it as .scn")
    else { r <- .gel_tiff16(path, n); list(if (is.null(r)) .gel_picture(path) else r) }
  base <- sub("[.](raw16)?[.]?(scn|mscn|tiff?|png|jpe?g)$", "", sub("[.]raw16", "", name), ignore.case = TRUE)
  lapply(ims, function(g) { g$file <- name; g$name <- if (length(ims) > 1 && nzchar(g$what)) paste0(base, " (", g$what, ")") else base; g$H <- nrow(g$sig); g$W <- ncol(g$sig); g })
}

# ---- Image Lab files -------------------------------------------------------------------
# A .scn is a text container: named parts, each with its length, and the pixels in one of
# them as 16-bit numbers. A .mscn has one set of parts per channel.
.gel_scn <- function(path, n) {
  b <- readBin(path, "raw", n); at <- grepRaw("Content-Type: [^\r\n]+\r?\nContent-Length: [0-9]+\r?\nContent-Description: [^\r\n]+", b, all = TRUE); P <- list(); end <- 0
  for (i in at) {
    if (i <= end) next                                    # inside the pixels of the part before
    h <- b[i:min(n, i + 600)]; gap <- grepRaw("\r?\n\r?\n", h, value = FALSE); if (!length(gap)) next
    s <- rawToChar(h[seq_len(gap - 1)]); len <- as.numeric(sub(".*Content-Length: ([0-9]+).*", "\\1", s)); d <- sub(".*Content-Description: ([^\r\n]+).*", "\\1", s)
    from <- i + gap - 1 + (if (h[gap] == as.raw(13)) 4 else 2); if (from + len - 1 > n) next
    P[[length(P) + 1]] <- list(what = d, from = from, len = len); end <- from + len - 1
  }
  w <- vapply(P, `[[`, "", "what"); px <- which(w == "ImageData"); if (!length(px)) stop("there is no image in it")
  lapply(px, function(k) {
    hd <- which(w == "ImageHeader" & seq_along(w) > k)[1]; if (is.na(hd)) stop("the image's settings are missing")
    x <- rawToChar(b[P[[hd]]$from + seq_len(P[[hd]]$len) - 1]); x <- iconv(x, "UTF-8", "UTF-8", sub = "?")
    tag <- function(t) { m <- regmatches(x, regexpr(paste0("<", t, "[^>]*>"), x)); if (length(m)) m else "" }
    att <- function(t, a) { m <- tag(t); r <- paste0('.*\\b', a, '="([^"]*)".*'); if (grepl(r, m)) sub(r, "\\1", m) else "" }
    W <- as.integer(att("size_pix", "width")); H <- as.integer(att("size_pix", "height")); if (is.na(W) || is.na(H) || W * H * 2 > P[[k]]$len) stop("the image's size doesn't match its data")
    v <- readBin(b[P[[k]]$from + seq_len(2 * W * H) - 1], "integer", W * H, size = 2, signed = FALSE, endian = if (grepl("<endian>big", x)) "big" else "little")
    top <- suppressWarnings(as.integer(att("scanner", "data_ceiling"))); if (is.na(top)) top <- 65535L
    if (identical(att("image", "zero_is"), "black") && grepl("oomassie|olorim|ilver", att("application", "value"))) v <- top - v
    g <- .gel_raw(matrix(v, H, W, byrow = TRUE), top, att("application", "value")); s <- suppressWarnings(as.numeric(att("exposure_time", "value"))); if (is.finite(s)) g$exposure <- s; g
  })
}

# ---- 16-bit TIFF -----------------------------------------------------------------------
# The ChemiDoc's .raw16.tif, and any other uncompressed 16-bit grey TIFF. NULL if it isn't
# one; magick reads the rest, and compressed 16-bit ones, through .gel_picture().
.gel_tiff16 <- function(path, n) {
  con <- file(path, "rb"); on.exit(close(con)); m <- readBin(con, "raw", 4); e <- if (identical(m[1:2], charToRaw("II"))) "little" else if (identical(m[1:2], charToRaw("MM"))) "big" else return(NULL)
  u <- function(k, size) { v <- readBin(con, "integer", k, size = size, endian = e, signed = size == 4); if (size == 4) ifelse(v < 0, v + 2^32, v) else v }
  off <- u(1, 4); if (off <= 0 || off > n) return(NULL); seek(con, off); k <- u(1, 2); T <- list()
  for (i in seq_len(k)) { id <- u(1, 2); ty <- u(1, 2); ct <- u(1, 4); r <- readBin(con, "raw", 4); T[[as.character(id)]] <- list(ty = ty, n = ct, raw = r) }
  get <- function(id) { t <- T[[as.character(id)]]; if (is.null(t)) return(NULL); z <- c(1, 1, 2, 4)[min(t$ty, 4)]; d <- function(r) { v <- readBin(r, "integer", t$n, size = z, endian = e, signed = z == 4); if (z == 4) ifelse(v < 0, v + 2^32, v) else v }
    if (z * t$n <= 4) d(t$raw) else { seek(con, readBin(t$raw, "integer", 1, size = 4, endian = e)); d(readBin(con, "raw", z * t$n)) } }
  if (!identical(as.integer(get(258)), 16L) || !isTRUE(get(259) == 1) || !isTRUE((get(277) %||% 1) == 1)) return(NULL)
  W <- get(256); H <- get(257); at <- get(273); len <- get(279) %||% rep(2 * W * H / length(at), length(at)); if (sum(len) < 2 * W * H) return(NULL)
  v <- if (all(abs(diff(at) - len[-length(len)]) < 1)) { seek(con, at[1]); readBin(con, "integer", W * H, size = 2, signed = FALSE, endian = e) } else unlist(lapply(seq_along(at), function(i) { seek(con, at[i]); readBin(con, "integer", len[i] / 2, size = 2, signed = FALSE, endian = e) }))
  m <- matrix(v[seq_len(W * H)], H, W, byrow = TRUE); if (!isTRUE(get(262) == 0) && !.gel_bright(m)) m <- 65535L - m     # 0 = white is zero: high means band already
  .gel_raw(m, 65535L, "")
}
.gel_raw <- function(m, top, what) { storage.mode(m) <- "integer"; list(sig = m, full = top, kind = "raw", what = what, exposure = NA_real_, flipped = FALSE, img = .gel_show(m)) }

# ---- Ordinary pictures -------------------------------------------------------------------
.gel_picture <- function(path) {
  i <- magick::image_orient(magick::image_read(path)[1]); if (isTRUE(magick::image_info(i)$matte)) i <- magick::image_background(i, "white", flatten = TRUE); i <- magick::image_repage(i)
  s <- magick::image_info(i); v <- readBin(magick::image_write(magick::image_convert(i, colorspace = "gray"), format = "gray", depth = 16), "integer", s$width * s$height, size = 2, signed = FALSE, endian = "little")
  m <- matrix(v, s$height, s$width, byrow = TRUE); up <- .gel_bright(m); if (!up) m <- 65535L - m; storage.mode(m) <- "integer"
  list(sig = m, full = 65535L, kind = "picture", what = "", exposure = NA_real_, flipped = up, img = i)
}
# Are the bands brighter than what is around them? Bands are few, so they are the long tail.
.gel_bright <- function(m) { v <- as.numeric(m[seq(1, length(m), length.out = min(length(m), 2e5))]); q <- stats::quantile(v, c(0.02, 0.5, 0.98)); w <- v - q[[2]]; s <- stats::sd(v); if (s <= 0) return(FALSE); mean((pmax(pmin(w, 4 * s), -4 * s) / s)^3) > 0 }

# ---- For drawing --------------------------------------------------------------------------
# Full-depth data as a picture with dark bands on white. The background becomes nearly
# white and the strongest pixel black; nothing is cut off at the dark end.
.gel_show <- function(m) {
  q <- .gel_span(m); v <- t(65535 * (1 - (m - q[1]) / (q[2] - q[1]))); r <- writeBin(as.integer(pmin(65535, pmax(0, as.numeric(v)))), raw(), size = 2, endian = "big")
  f <- tempfile(fileext = ".pgm"); on.exit(unlink(f)); writeBin(c(charToRaw(sprintf("P5\n%d %d\n65535\n", ncol(m), nrow(m))), r), f); magick::image_read(f)
}
.gel_span <- function(m) { v <- m[seq(1, length(m), length.out = min(length(m), 4e5))]; lo <- stats::quantile(v, 0.02, names = FALSE); hi <- max(m); c(lo, max(hi, lo + 1)) }
# Levels that show the bands well, as the ChemiDoc does: the darkest 0.1% become black.
# A view only: measurements use the data.
gel_auto_levels <- function(m) { q <- .gel_span(m); h <- stats::quantile(m[seq(1, length(m), length.out = min(length(m), 4e5))], 0.999, names = FALSE); b <- 100 * (1 - (h - q[1]) / (q[2] - q[1])); max(0, min(97, floor(b * 2) / 2)) }
