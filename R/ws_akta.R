################################################################################
#  ws_akta.R  --  Chromatography workspace (ÄKTA / UNICORN 7 exports)
################################################################################
#
#  The pilot of the redesigned layout (Dec 2026). Replaces mod_akta.R.
#
#    Navigator    runs (overlay, show/hide, select), curves, open / example
#    Plot         interactive chromatogram (plotly): zoom, cursor readout,
#                 conductance and Conc B on their own axes, Vo / Vt, fractions
#    Peak table   automatic peak detection, editable bounds, Ve, area, % area,
#                 Kav, MW estimate and the fractions under each peak
#    Properties   run, integration, column calibration, fractions, display
#
#  Peaks are detected on the selected run. Ve is the peak maximum by default
#  (UNICORN's retention), or the UV-weighted centroid (what the old ÄKTA tool
#  used for its MW estimate); the table header says which.
#
#  View range: the server keeps the plot's ranges (`view`) and every redraw
#  uses them, so zooming survives any other change. Ranges come from zooming
#  on the plot (reported by a small JS hook) or from the Axes fields; a
#  double-click returns to the whole run. Typed UV limits are kept for figures.
#
################################################################################

AKTA_CALIBRATIONS <- list(
  lab_sec = list(label = "Lab SEC column", vo = 8.23, vt = 24.00,
                 slope = -3.22448969353114, intercept = 5.92750021160459))

# Colours offered for fraction highlight groups, in order.
AKTA_HL_COLOURS <- c("#E9B949", "#56B4E9", "#E39AC6", "#2BC29A", "#F08A4B", "#B59BE0", "#9AA1AB")

# ---- Reading UNICORN exports ---------------------------------------------------
# Two layouts exist: the older UTF-16 tab-separated "matrix" export, and the
# newer UTF-8 comma-separated "columnar" export with trace names on row 2.
.akta_detect_format <- function(fp) {
  first <- suppressWarnings(tryCatch(readLines(fp, n = 3, encoding = "UTF-8", warn = FALSE),
                                     error = function(e) character(0)))
  if (length(first) >= 2 && grepl("UV|Fraction|Cond", first[2])) "columnar" else "matrix"
}

.akta_pair <- function(x, y) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  y <- suppressWarnings(as.numeric(as.character(y)))
  ok <- is.finite(x) & is.finite(y)
  if (!any(ok)) return(NULL)
  d <- data.frame(v = x[ok], y = y[ok])
  d[order(d$v), , drop = FALSE]
}

.akta_read_file <- function(fp) {
  fmt <- .akta_detect_format(fp)
  out <- list(uv280 = NULL, uv260 = NULL, cond = NULL, concb = NULL, fractions = NULL,
              concb_label = "Conc B", format = fmt)
  frac_df <- function(v, l) {
    v <- suppressWarnings(as.numeric(as.character(v)))
    l <- trimws(gsub('"', "", as.character(l)))
    ok <- is.finite(v) & !is.na(l) & nzchar(l)
    if (!any(ok)) return(NULL)
    d <- data.frame(volume = v[ok], label = l[ok], stringsAsFactors = FALSE)
    d[order(d$volume), , drop = FALSE]
  }
  if (identical(fmt, "columnar")) {
    raw <- utils::read.csv(fp, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE,
                           fileEncoding = "UTF-8-BOM", na.strings = "")
    if (nrow(raw) < 4) stop("The file has fewer than 4 rows.")
    types <- trimws(as.character(raw[2, ])); rows <- raw[4:nrow(raw), , drop = FALSE]
    get <- function(lbl) { c <- which(types == lbl)[1]
      if (is.na(c) || c + 1 > ncol(rows)) NULL else .akta_pair(rows[[c]], rows[[c + 1]]) }
    out$uv280 <- get("UV 1_280") %||% get("UV")
    out$uv260 <- get("UV 2_260")
    out$cond  <- get("Cond")
    out$concb <- get("Conc B")
    if (is.null(out$concb) && !is.null(get("% Cond"))) { out$concb <- get("% Cond"); out$concb_label <- "% Cond" }
    fc <- which(types == "Fraction")[1]
    if (!is.na(fc) && fc + 1 <= ncol(rows)) out$fractions <- frac_df(rows[[fc]], rows[[fc + 1]])
  } else {
    raw <- utils::read.delim(fp, header = FALSE, sep = "\t", fileEncoding = "UTF-16LE",
                             stringsAsFactors = FALSE, check.names = FALSE)
    m <- t(as.matrix(raw)); n <- ncol(m)
    if (n < 4) stop("The file doesn't look like a UNICORN export.")
    lab <- trimws(as.character(m[, 2]))
    get <- function(lbl) { r <- which(lab == lbl)[1]
      if (is.na(r) || r + 1 > nrow(m)) NULL else .akta_pair(m[r, 4:n], m[r + 1, 4:n]) }
    out$uv280 <- get("UV 1_280") %||% get("UV")
    out$uv260 <- get("UV 2_260")
    out$cond  <- get("Cond")
    out$concb <- get("Conc B")
    r <- which(lab == "Fraction")[1]
    if (!is.na(r) && r + 1 <= nrow(m)) out$fractions <- frac_df(m[r, 4:n], m[r + 1, 4:n])
  }
  if (is.null(out$uv280)) stop("No UV 280 nm trace found in this file.")
  out
}

# Fewer points for drawing: the min and max of each bin, so peaks survive.
.akta_decimate <- function(d, n = 2500) {
  if (is.null(d) || nrow(d) <= 2 * n) return(d)
  bin <- cut(seq_len(nrow(d)), n, labels = FALSE)
  idx <- unlist(lapply(split(seq_len(nrow(d)), bin), function(ix) {
    sort(unique(c(ix[which.min(d$y[ix])], ix[which.max(d$y[ix])])))
  }), use.names = FALSE)
  d[idx, , drop = FALSE]
}

# Fraction label for the plot: "1.B.8" -> "B8", "Waste(Frac)" -> "W".
.akta_short_frac <- function(l) {
  s <- gsub("\\.", "", sub("^[0-9]+\\.", "", l))
  ifelse(grepl("^Waste", l, ignore.case = TRUE), "W", s)
}

# ---- Peaks -------------------------------------------------------------------
# Baseline level: median UV over the first few mL (where nothing elutes), or 0.
.akta_baseline_value <- function(d, mode = "start") {
  if (identical(mode, "zero")) return(0)
  v0 <- min(d$v); span <- diff(range(d$v))
  stats::median(d$y[d$v <= v0 + max(0.5, 0.03 * span)])
}

# Automatic peak detection on a resampled, smoothed copy of the trace. Peaks
# must rise at least `min_frac` of the tallest peak above the baseline and be
# that prominent. Bounds run down each side to the baseline or the valley
# shared with a neighbour.
.akta_detect_peaks <- function(d, min_frac = 0.03) {
  empty <- data.frame(start = numeric(0), end = numeric(0), manual = logical(0))
  if (is.null(d) || nrow(d) < 10) return(empty)
  b <- .akta_baseline_value(d, "start")
  rng <- range(d$v); step <- max(0.005, diff(rng) / 3000)
  g <- seq(rng[1], rng[2], by = step)
  yg <- stats::approx(d$v, d$y, g, ties = mean, rule = 2)$y
  k <- max(3L, as.integer(round(0.15 / step))); if (k %% 2 == 0) k <- k + 1L
  ys <- as.numeric(stats::filter(yg, rep(1 / k, k), sides = 2)); ys[is.na(ys)] <- yg[is.na(ys)]
  top <- max(ys - b)
  if (!is.finite(top) || top <= 0) return(empty)
  thr <- min_frac * top
  dd <- diff(ys); mx <- which(dd[-length(dd)] > 0 & dd[-1] <= 0) + 1L
  mx <- mx[ys[mx] - b >= thr]
  if (!length(mx)) return(empty)
  prom <- vapply(mx, function(p) {
    h <- ys[p]; L <- p; while (L > 1 && ys[L - 1] <= h) L <- L - 1L
    R <- p; while (R < length(ys) && ys[R + 1] <= h) R <- R + 1L
    h - max(min(ys[L:p]), min(ys[p:R]))
  }, numeric(1))
  mx <- mx[prom >= thr]
  if (!length(mx)) return(empty)
  low <- b + 0.005 * top
  bounds <- t(vapply(mx, function(p) {
    L <- p; while (L > 1 && ys[L - 1] <= ys[L] && ys[L] > low) L <- L - 1L
    R <- p; while (R < length(ys) && ys[R + 1] <= ys[R] && ys[R] > low) R <- R + 1L
    c(g[L], g[R])
  }, numeric(2)))
  out <- data.frame(start = bounds[, 1], end = bounds[, 2], manual = FALSE)
  out <- out[out$end > out$start, , drop = FALSE]
  out[order(out$start), , drop = FALSE]
}

# Integrate one peak on the full-resolution trace.
.akta_integrate <- function(d, start, end, base_mode, b0) {
  seg <- d[d$v >= start & d$v <= end, , drop = FALSE]
  if (nrow(seg) < 3) return(NULL)
  base <- if (identical(base_mode, "line"))
    seq(seg$y[1], seg$y[nrow(seg)], length.out = nrow(seg)) else rep(b0, nrow(seg))
  w <- pmax(seg$y - base, 0)
  i <- which.max(seg$y - base)
  list(apex = seg$v[i], height = (seg$y - base)[i],
       centroid = if (sum(w) > 0) sum(seg$v * w) / sum(w) else seg$v[i],
       area = sum(diff(seg$v) * (utils::head(w, -1) + utils::tail(w, -1)) / 2),
       base_start = base[1], base_end = base[length(base)])
}

# Fractions collected across a volume window, as "B6 - C3 (8)".
.akta_pool_label <- function(fr, start, end) {
  if (is.null(fr) || !nrow(fr)) return("—")
  nxt <- c(fr$volume[-1], Inf)
  hit <- which(nxt > start & fr$volume < end)
  if (!length(hit)) return("—")
  a <- .akta_short_frac(fr$label[min(hit)]); b <- .akta_short_frac(fr$label[max(hit)])
  if (length(hit) == 1) a else sprintf("%s–%s (%d)", a, b, length(hit))
}

# ---- Fraction highlight groups (moved from mod_akta.R unchanged) ---------------
# Specs: "B8", "B8,B9 C12", "A4-A8" (range in file order), "1.B.8" (literal).
.tokenize_highlight_spec <- function(spec) {
  if (is.null(spec) || !nzchar(trimws(spec))) return(list())
  spec  <- gsub("\\s*-\\s*", "-", trimws(spec))
  terms <- trimws(strsplit(spec, "[,;\\s]+", perl = TRUE)[[1]])
  terms <- terms[nzchar(terms)]
  lapply(terms, function(t) {
    if (grepl("-", t, fixed = TRUE)) {
      parts <- trimws(strsplit(t, "-", fixed = TRUE)[[1]])
      if (length(parts) == 2 && all(nzchar(parts)))
        return(list(kind = "range", from = parts[1], to = parts[2]))
    }
    list(kind = "single", term = t)
  })
}
.find_fraction_position <- function(label, fractions) {
  exact <- which(fractions$label == label)
  if (length(exact) > 0) return(exact[1])
  if (grepl(".", label, fixed = TRUE)) return(NA_integer_)
  m <- regmatches(label, regexec("^([A-Za-z]+)([0-9]+)$", label))[[1]]
  if (length(m) == 3) {
    hit <- which(fractions$label %in% paste0(seq_len(5), ".", m[2], ".", m[3]))
    if (length(hit) > 0) return(hit[1])
  }
  NA_integer_
}
.resolve_token <- function(token, fractions) {
  if (token$kind == "single") {
    if (token$term %in% fractions$label) return(token$term)
    if (grepl(".", token$term, fixed = TRUE)) return(character(0))
    m <- regmatches(token$term, regexec("^([A-Za-z]+)([0-9]+)$", token$term))[[1]]
    if (length(m) == 3) return(intersect(paste0(seq_len(5), ".", m[2], ".", m[3]), fractions$label))
    return(character(0))
  }
  a <- .find_fraction_position(token$from, fractions); b <- .find_fraction_position(token$to, fractions)
  if (is.na(a) || is.na(b)) return(character(0))
  fractions$label[min(a, b):max(a, b)]
}
.compile_highlight_groups <- function(groups, fractions) {
  if (is.null(fractions) || nrow(fractions) == 0) return(list())
  out <- list()
  for (g in groups) {
    tokens <- .tokenize_highlight_spec(g$spec)
    if (!length(tokens)) next
    labels <- unique(unlist(lapply(tokens, .resolve_token, fractions = fractions)))
    if (!length(labels)) next
    out[[length(out) + 1]] <- list(labels = labels,
      colour = if (!is.null(g$colour) && nzchar(g$colour)) g$colour else "#FFD93D")
  }
  out
}
.fraction_rects <- function(fractions, labels_to_highlight) {
  if (is.null(fractions) || nrow(fractions) == 0) return(NULL)
  idx <- which(fractions$label %in% labels_to_highlight)
  if (!length(idx)) return(NULL)
  avg <- if (nrow(fractions) > 1) mean(diff(fractions$volume)) else 1
  do.call(rbind, lapply(idx, function(i) data.frame(
    xmin = fractions$volume[i],
    xmax = if (i < nrow(fractions)) fractions$volume[i + 1] else fractions$volume[i] + avg)))
}

# ---- Example data ------------------------------------------------------------------
.akta_example_cache <- new.env(parent = emptyenv())
.akta_example_path <- function() {
  if (!is.null(.akta_example_cache$path) && file.exists(.akta_example_cache$path))
    return(.akta_example_cache$path)
  app_dir_local <- if (exists("app_dir", envir = globalenv())) get("app_dir", envir = globalenv()) else getwd()
  cands <- unique(c(file.path(app_dir_local, "inst", "examples", "akta_example.csv.gz"),
                    file.path(getwd(), "inst", "examples", "akta_example.csv.gz")))
  gz <- cands[file.exists(cands)][1]
  if (is.na(gz)) return(NULL)
  out <- file.path(tempdir(), "CGAS_Akta_Example_Data.csv")
  ci <- gzfile(gz, "rb"); co <- file(out, "wb")
  on.exit({ close(ci); close(co) }, add = TRUE)
  repeat { ch <- readBin(ci, "raw", n = 65536); if (!length(ch)) break; writeBin(ch, co) }
  .akta_example_cache$path <- out
  out
}

# JS that sends {payload} to a namespaced input as an event.
.js_event <- function(input_id, payload) {
  sprintf("Shiny.setInputValue('%s', %s, {priority: 'event'})", input_id, payload)
}

# ---- Peak labels -------------------------------------------------------------------
# What peak labels show: any of "num", "ve", "mw", "h"; none when labels are off.
.akta_label_parts <- function(input) {
  if (isFALSE(input$peak_lbl_on)) return(character(0))
  p <- input$peak_parts
  if (is.null(p) && is.null(input$peak_lbl_on)) c("num", "ve") else as.character(p)
}

# Numbers for the peaks a view shows: 1, 2, ... in order of Ve among the peaks
# whose label point (ve, top) is inside xr and yr. NA for the others.
.akta_view_numbers <- function(ve, top, xr, yr = c(-Inf, Inf)) {
  inside <- is.finite(ve) & is.finite(top) & ve >= xr[1] & ve <= xr[2] & top >= yr[1] & top <= yr[2]
  out <- rep(NA_integer_, length(ve))
  out[inside] <- as.integer(rank(ve[inside], ties.method = "first"))
  out
}

# UV limits that decide whether a peak is in view: a zoomed UV range, else
# typed UV limits, else none.
.akta_view_ylim <- function(v) {
  if (!is.null(v$y)) return(v$y)
  yt <- c(v$yt, NA, NA)[1:2]
  c(if (is.finite(yt[1])) yt[1] else -Inf, if (is.finite(yt[2])) yt[2] else Inf)
}

# Lines of each peak's label, the same on screen (HTML) and in figures
# (plotmath, one expression per line). `num`: view numbers (NA = out of view,
# so no label). The number is left out when only one peak is in view.
.akta_peak_lines <- function(t, num, parts, html = TRUE) {
  show_num <- "num" %in% parts && sum(!is.na(num)) > 1
  q <- function(x) if (html) x else sprintf('"%s"', x)
  lapply(seq_len(nrow(t)), function(i) {
    if (is.na(num[i]) || !length(parts)) return(character(0))
    n <- if (show_num) (if (html) sprintf("<b>%d</b>", num[i]) else sprintf('bold("%d")', num[i]))
    v <- if ("ve" %in% parts) q(sprintf("%.2f mL", t$ve[i]))
    first <- if (length(c(n, v))) paste(c(n, v), collapse = if (html) " " else "~~")
    mw <- if ("mw" %in% parts && is.finite(t$mw[i])) q(sprintf("%.1f kDa", t$mw[i]))
    h <- if ("h" %in% parts && is.finite(t$height[i])) q(sprintf("%.1f mAU", t$height[i]))
    c(first, mw, h)
  })
}

# ---- View range ------------------------------------------------------------------
# Volume span of a set of runs.
.akta_x_extent <- function(rs) {
  if (!length(rs)) return(c(0, 1))
  range(unlist(lapply(rs, function(x) range(x$data$uv280$v))))
}

# Min and max of what is drawn on the UV axis between xr[1] and xr[2].
.akta_y_extent <- function(vis, r, norm, uv260, xr) {
  ys <- unlist(lapply(vis, function(x) {
    d <- x$draw; y <- d$y[d$v >= xr[1] & d$v <= xr[2]]
    if (norm) 100 * y / max(x$data$uv280$y) else y
  }))
  if (isTRUE(uv260) && !is.null(r) && isTRUE(r$visible) && !is.null(r$data$uv260)) {
    d <- r$data$uv260
    ys <- c(ys, d$y[d$v >= xr[1] & d$v <= xr[2]] * (if (norm) 100 / max(r$data$uv280$y) else 1))
  }
  ys <- ys[is.finite(ys)]
  if (!length(ys)) return(c(0, 1))
  out <- range(ys)
  if (diff(out) <= 0) out + c(-1, 1) else out
}

# Widen [lo, hi] so `top_px` / `bot_px` of free space (for peak labels and
# fraction labels) sit above and below the data in a plot area `h_px` tall.
.akta_pad_range <- function(lo_hi, top_px, bot_px, h_px) {
  avail <- max(h_px - top_px - bot_px, 0.45 * h_px)
  total <- diff(lo_hi) * h_px / avail
  c(lo_hi[1] - bot_px / h_px * total, lo_hi[2] + top_px / h_px * total)
}

# Typed limits (NA = automatic) over an automatic range.
.akta_merge_limits <- function(auto, typed) {
  if (is.null(typed)) return(auto)
  out <- auto; ok <- is.finite(typed); out[ok] <- typed[ok]
  if (out[2] > out[1]) out else auto
}

# Reports the plot's ranges to Shiny after any zoom, pan or double-click.
# Plotly is rebuilt on every redraw (purging its listeners), so this hook is
# attached again each time.
.akta_view_js <- "function(el, x, id) {
  el.on('plotly_relayout', function(e) {
    if (!e) return;
    var ks = Object.keys(e);
    var auto = ks.some(function(k) { return /^[xy]axis[0-9]*\\.autorange$/.test(k) && e[k]; });
    var moved = ks.some(function(k) { return /^[xy]axis[0-9]*\\.range/.test(k); });
    if (!auto && !moved) return;
    var fl = el._fullLayout;
    var g = function(a) { return fl[a] && fl[a].range && !fl[a].autorange ? [fl[a].range[0], fl[a].range[1]] : null; };
    Shiny.setInputValue(id, auto ? {reset: true, n: Math.random()} :
      {x: g('xaxis'), y: g('yaxis'), y2: g('yaxis2'), y3: g('yaxis3'), n: Math.random()}, {priority: 'event'});
  });
}"

# Two number boxes side by side ("from" - "to").
.akta_range_inputs <- function(id1, id2, ph1, ph2, label) {
  shiny::div(class = "rng",
    shiny::tags$input(type = "number", id = id1, step = "any", placeholder = ph1, `aria-label` = paste(label, "from")),
    shiny::span("–"),
    shiny::tags$input(type = "number", id = id2, step = "any", placeholder = ph2, `aria-label` = paste(label, "to")))
}


# ==== UI ===========================================================================
akta_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  cal <- AKTA_CALIBRATIONS$lab_sec

  nav <- shiny::tagList(
    shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")),
    shiny::div(class = "nv-head", shiny::span("Runs"), shiny::span(shiny::textOutput(ns("n_runs"), inline = TRUE))),
    shiny::uiOutput(ns("run_list")),
    shiny::div(class = "nv-open",
      shiny::fileInput(ns("files"), NULL, multiple = TRUE, accept = c(".csv", ".txt"),
                       buttonLabel = "Open…", placeholder = "UNICORN 7 export(s)")),
    shiny::div(class = "nv-links",
      shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example"),
      shiny::tags$a(onclick = .js_event(ns("close_all"), "Math.random()"), "Close all")),
    shiny::div(class = "nv-note", "Open several files to overlay them. Opening your own data replaces the example."),
    shiny::div(class = "nv-head", shiny::span("Curves"), shiny::span("selected run")),
    shiny::div(class = "pp", style = "padding:0 0.75rem; display:grid; gap:0.15rem",
      shiny::checkboxInput(ns("c_uv260"), "UV 260 nm", FALSE),
      shiny::checkboxInput(ns("c_cond"), "Conductance (mS/cm)", FALSE),
      shiny::checkboxInput(ns("c_concb"), "Conc B (%)", FALSE),
      shiny::checkboxInput(ns("c_frac"), "Fractions", TRUE)),
    shiny::uiOutput(ns("curve_note"))
  )

  toolbar <- shiny::tagList(
    shiny::span(class = "t", "Chromatogram"),
    shiny::span(class = "hint", "Drag to zoom · double-click for the whole run · click a peak to select it"),
    shiny::div(class = "r",
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
      shiny::downloadButton(ns("dl_traces"), "Traces CSV", class = "cg-btn"))
  )

  # Apply sends the boxes' current text with the click, so a value typed just
  # before pressing Enter is never missed.
  apply_js <- sprintf(paste0("(function(){var g=function(i){var v=document.getElementById(i).value;",
    "return v===''?null:Number(v);};Shiny.setInputValue('%s',{x1:g('%s'),x2:g('%s'),y1:g('%s'),y2:g('%s'),",
    "n:Math.random()},{priority:'event'});})()"),
    ns("ax_apply"), ns("ax_x1"), ns("ax_x2"), ns("ax_y1"), ns("ax_y2"))

  props <- shiny::tagList(
    pp_group("Axes",
      shiny::div(style = "display:grid; gap:0.35rem",
        onkeydown = sprintf("if (event.key === 'Enter') { event.preventDefault(); %s; }", apply_js),
        pp_fld("Volume (mL)", .akta_range_inputs(ns("ax_x1"), ns("ax_x2"), "start", "end", "Volume")),
        pp_fld(shiny::textOutput(ns("ax_y_label"), inline = TRUE),
               .akta_range_inputs(ns("ax_y1"), ns("ax_y2"), "auto", "auto", "UV"))),
      shiny::div(class = "row-btns",
        shiny::tags$button(type = "button", class = "cg-btn primary", onclick = apply_js, "Apply"),
        shiny::actionButton(ns("ax_full"), "Whole run", class = "cg-btn")),
      shiny::div(class = "hint", "Type a volume range to make figures you can compare (e.g. 5–15 mL). Blank UV limits fit the data in that range. Zooming on the plot fills in the volume.")),
    pp_group("Selected run", shiny::uiOutput(ns("run_props"))),
    pp_group("Integration",
      pp_fld("Min. peak height (%)", shiny::numericInput(ns("min_h"), NULL, 3, min = 0.5, max = 50, step = 0.5)),
      pp_fld("Baseline", shiny::selectInput(ns("baseline"), NULL,
        c("Run start" = "start", "Zero" = "zero", "Line under each peak" = "line"), width = "150px", selectize = FALSE)),
      pp_fld("Elution volume (Ve) from", shiny::div(class = "seg", shiny::radioButtons(ns("ve_mode"), NULL,
        c("Peak maximum" = "apex", "Centroid" = "centroid"), selected = "apex", inline = TRUE)), wide = TRUE),
      shiny::div(class = "hint", "Min. height is a % of the tallest peak in the run."),
      shiny::uiOutput(ns("peak_editor")),
      shiny::div(class = "row-btns",
        shiny::actionButton(ns("peak_add"), "Add peak from zoom", class = "cg-btn"),
        shiny::actionButton(ns("peak_redetect"), "Re-detect", class = "cg-btn"))),
    pp_group("Column calibration",
      pp_fld("Preset", shiny::selectInput(ns("cal_preset"), NULL,
        stats::setNames(names(AKTA_CALIBRATIONS), vapply(AKTA_CALIBRATIONS, `[[`, "", "label")), width = "150px", selectize = FALSE)),
      pp_fld("Vo, void volume (mL)", shiny::numericInput(ns("cal_vo"), NULL, cal$vo, step = 0.01)),
      pp_fld("Vt, total volume (mL)", shiny::numericInput(ns("cal_vt"), NULL, cal$vt, step = 0.01)),
      pp_fld("Slope", shiny::numericInput(ns("cal_slope"), NULL, round(cal$slope, 4), step = 0.0001)),
      pp_fld("Intercept", shiny::numericInput(ns("cal_int"), NULL, round(cal$intercept, 4), step = 0.0001)),
      shiny::checkboxInput(ns("show_vovt"), "Show Vo and Vt on the plot", FALSE),
      shiny::div(class = "hint", "log₁₀ MW (Da) = slope × Kav + intercept, Kav = (Ve − Vo) / (Vt − Vo). Valid for this column only; peaks outside Vo–Vt get no MW.")),
    pp_group("Fractions",
      shiny::checkboxInput(ns("frac_labels"), "Label fractions", TRUE),
      shiny::checkboxInput(ns("frac_lines"), "Dashed line up from each fraction", TRUE),
      shiny::checkboxInput(ns("pool_sel"), "Mark fractions under the selected peak", TRUE),
      shiny::div(class = "hint", style = "margin-top:.2rem", "Highlight fractions, one colour per row:"),
      shiny::uiOutput(ns("hl_rows")),
      shiny::uiOutput(ns("hl_note")),
      shiny::div(class = "row-btns", shiny::actionButton(ns("hl_add"), "+ Add colour", class = "cg-btn")),
      shiny::div(class = "hint", "Single (B8), list (B8, B9), or a range in collection order (A4-A8). Use a row per gel-lane colour to match a gel.")),
    pp_group("Display",
      shiny::checkboxInput(ns("peak_lbl_on"), "Label peaks", TRUE),
      shiny::div(class = "sub-opts", shiny::checkboxGroupInput(ns("peak_parts"), NULL,
        c("Peak number" = "num", "Elution volume (Ve)" = "ve", "MW (kDa)" = "mw", "Height (mAU)" = "h"),
        selected = c("num", "ve"))),
      shiny::div(class = "hint", "Peaks are numbered 1, 2, … within the view; a lone peak isn't numbered. Peaks outside Vo–Vt have no MW."),
      shiny::checkboxInput(ns("shade"), "Shade integrated peaks", TRUE),
      shiny::checkboxInput(ns("normalise"), "Scale each run to its own maximum (overlays)", FALSE),
      pp_fld("Line width", shiny::numericInput(ns("lw"), NULL, 1.6, min = 0.5, max = 4, step = 0.1)),
      shiny::div(class = "hint", "Peak labels and fraction lines look the same in exported figures."))
  )

  ws_layout(
    nav = nav, toolbar = toolbar,
    plot = plotly::plotlyOutput(ns("plot"), height = "100%"),
    dock_title = shiny::textOutput(ns("dock_title"), inline = TRUE),
    dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_peaks_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_peaks_xlsx"), "Excel", class = "cg-btn"),
      cg_table_button(ns)),
    dock = reactable::reactableOutput(ns("peaks")),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server =======================================================================
akta_ws_server <- function(id, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    src <- ns("plot")                                   # plotly event source

    runs        <- shiny::reactiveVal(list())          # run id -> run
    sel_run     <- shiny::reactiveVal(NULL)
    peaks_store <- shiny::reactiveVal(list())          # run id -> data.frame(start, end, manual)
    sel_peak    <- shiny::reactiveVal(1L)
    # Plot ranges. x, y, y2, y3: what the plot shows (NULL = whole run / fit).
    # yt: UV limits typed under Axes (NA = fit), also used for figures.
    view        <- shiny::reactiveVal(list())
    view_rev    <- shiny::reactiveVal(0L)              # bump to redraw with `view`
    hl_groups   <- shiny::reactiveVal(list(h1 = list(spec = "", colour = AKTA_HL_COLOURS[1])))
    hl_struct   <- shiny::reactiveVal(0L)              # bump when rows are added or removed
    counter     <- new.env(parent = emptyenv()); counter$n <- 0L; counter$h <- 1L

    run_colour <- function(r, tok) {
      if (!is.null(r$colour) && !is.na(r$colour) && nzchar(r$colour)) r$colour
      else tok$data[((r$col_idx - 1L) %% length(tok$data)) + 1L]
    }

    # ---- Opening files ---------------------------------------------------------
    add_runs <- function(files, example = FALSE) {
      cur <- runs()
      if (!example && length(cur) && all(vapply(cur, function(r) isTRUE(r$example), TRUE))) {
        cur <- list(); peaks_store(list())
      }
      used <- vapply(cur, `[[`, 0L, "col_idx")
      added <- character(0); errs <- character(0)
      for (i in seq_len(nrow(files))) {
        r <- tryCatch(.akta_read_file(files$datapath[i]), error = function(e) e)
        if (inherits(r, "error")) { errs <- c(errs, sprintf("%s: %s", files$name[i], conditionMessage(r))); next }
        counter$n <- counter$n + 1L; rid <- paste0("r", counter$n)
        ci <- setdiff(seq_len(8), used)[1]; if (is.na(ci)) ci <- (length(used) %% 8) + 1L
        used <- c(used, ci)
        cur[[rid]] <- list(id = rid, name = tools::file_path_sans_ext(files$name[i]), file = files$name[i],
                           col_idx = ci, colour = NA_character_, visible = TRUE, example = example,
                           data = r, draw = .akta_decimate(r$uv280),
                           n = nrow(r$uv280), vmax = max(r$uv280$v))
        added <- c(added, rid)
      }
      runs(cur)
      if (length(added) && (is.null(sel_run()) || !(sel_run() %in% names(cur)))) { sel_run(added[1]); sel_peak(1L) }
      if (length(errs)) shiny::showNotification(paste("Couldn't open:", paste(errs, collapse = "; ")),
                                                type = "error", duration = 10)
      invisible(added)
    }
    load_example <- function() {
      p <- .akta_example_path()
      if (is.null(p)) { shiny::showNotification("The example file is missing from inst/examples.", type = "error"); return() }
      runs(list()); peaks_store(list()); sel_run(NULL)
      add_runs(data.frame(name = "CGAS_Akta_Example_Data.csv", datapath = p, stringsAsFactors = FALSE), example = TRUE)
    }

    shiny::observeEvent(input$files, add_runs(input$files), ignoreInit = TRUE)
    shiny::observeEvent(input$load_example, load_example(), ignoreInit = TRUE)
    shiny::observeEvent(input$clear, {
      reset_view()
      counter$h <- 1L; hl_groups(list(h1 = list(spec = "", colour = AKTA_HL_COLOURS[1]))); hl_struct(hl_struct() + 1L)
      load_example()
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$close_all, { runs(list()); peaks_store(list()); sel_run(NULL); reset_view() }, ignoreInit = TRUE)
    first <- shiny::observe({ first$destroy(); tryCatch(load_example(), error = function(e)
      message("[Chromatography] example load failed: ", conditionMessage(e))) })

    # ---- Navigator ---------------------------------------------------------------
    output$n_runs <- shiny::renderText(length(runs()))
    output$run_list <- shiny::renderUI({
      rs <- runs(); tok <- cg_tokens(dark())
      if (!length(rs)) return(shiny::div(class = "nv-note", "No runs open."))
      shiny::tagList(lapply(rs, function(r) {
        shiny::div(class = paste("nv-row", if (identical(r$id, sel_run())) "sel"),
          onclick = .js_event(ns("pick_run"), sprintf("'%s'", r$id)), title = r$file,
          shiny::tags$input(type = "checkbox", checked = if (isTRUE(r$visible)) NA else NULL,
            `aria-label` = paste("Show", r$name), onclick = "event.stopPropagation()",
            onchange = .js_event(ns("run_vis"), sprintf("{id:'%s', on:this.checked}", r$id))),
          shiny::span(class = "sw", style = sprintf("background:%s", run_colour(r, tok))),
          shiny::span(class = "nm", r$name),
          if (isTRUE(r$example)) shiny::span(class = "tag-example", "EXAMPLE")
          else shiny::span(class = "mt", sprintf("%.1f mL", r$vmax)))
      }))
    })
    shiny::observeEvent(input$pick_run, {
      if (!identical(input$pick_run, sel_run()) && input$pick_run %in% names(runs())) { sel_run(input$pick_run); sel_peak(1L) }
    })
    shiny::observeEvent(input$run_vis, {
      rs <- runs(); e <- input$run_vis
      if (!is.null(rs[[e$id]])) { rs[[e$id]]$visible <- isTRUE(e$on); runs(rs) }
    })
    sel <- shiny::reactive({ rs <- runs(); id <- sel_run(); if (is.null(id)) NULL else rs[[id]] })

    output$curve_note <- shiny::renderUI({
      r <- sel(); if (is.null(r)) return(NULL)
      miss <- c(if (is.null(r$data$uv260)) "UV 260 nm", if (is.null(r$data$cond)) "conductance",
                if (is.null(r$data$concb)) "Conc B", if (is.null(r$data$fractions)) "fractions")
      if (length(miss)) shiny::div(class = "nv-note", paste("Not in this file:", paste(miss, collapse = ", ")))
    })

    output$run_props <- shiny::renderUI({
      r <- sel(); tok <- cg_tokens(dark())
      if (is.null(r)) return(shiny::div(class = "hint", "Open a run to see its settings."))
      shiny::tagList(
        pp_fld("Name", shiny::tags$input(type = "text", value = r$name, `aria-label` = "Run name",
          style = "width:100%", onchange = .js_event(ns("run_rename"), sprintf("{id:'%s', v:this.value}", r$id))), wide = TRUE),
        pp_fld("Colour", shiny::tags$input(type = "color", value = run_colour(r, tok), `aria-label` = "Run colour",
          onchange = .js_event(ns("run_colour"), sprintf("{id:'%s', v:this.value}", r$id)))),
        shiny::div(class = "hint", sprintf("%s · %s points · 0–%.1f mL", r$file,
          format(r$n, big.mark = " "), r$vmax)))
    })
    shiny::observeEvent(input$run_rename, {
      rs <- runs(); e <- input$run_rename; v <- trimws(e$v %||% "")
      if (!is.null(rs[[e$id]]) && nzchar(v)) { rs[[e$id]]$name <- v; runs(rs) }
    })
    shiny::observeEvent(input$run_colour, {
      rs <- runs(); e <- input$run_colour
      if (!is.null(rs[[e$id]])) { rs[[e$id]]$colour <- e$v; runs(rs) }
    })

    # ---- Calibration -----------------------------------------------------------------
    shiny::observeEvent(input$cal_preset, {
      p <- AKTA_CALIBRATIONS[[input$cal_preset]]; if (is.null(p)) return()
      shiny::updateNumericInput(session, "cal_vo", value = p$vo)
      shiny::updateNumericInput(session, "cal_vt", value = p$vt)
      shiny::updateNumericInput(session, "cal_slope", value = round(p$slope, 4))
      shiny::updateNumericInput(session, "cal_int", value = round(p$intercept, 4))
    }, ignoreInit = TRUE)
    calib <- shiny::reactive({
      p <- AKTA_CALIBRATIONS$lab_sec
      num <- function(x, d) { x <- suppressWarnings(as.numeric(x)); if (length(x) && is.finite(x)) x else d }
      list(vo = num(input$cal_vo, p$vo), vt = num(input$cal_vt, p$vt),
           slope = num(input$cal_slope, p$slope), intercept = num(input$cal_int, p$intercept))
    })

    # ---- Peaks ------------------------------------------------------------------------
    detect_for <- function(rid) {
      r <- runs()[[rid]]; if (is.null(r)) return()
      ps <- peaks_store()
      ps[[rid]] <- .akta_detect_peaks(r$data$uv280, (input$min_h %||% 3) / 100)
      peaks_store(ps)
    }
    shiny::observeEvent(sel_run(), {
      id <- sel_run(); if (!is.null(id) && is.null(peaks_store()[[id]])) detect_for(id)
    }, ignoreNULL = TRUE)
    shiny::observeEvent(input$min_h, { id <- sel_run(); if (!is.null(id)) { detect_for(id); sel_peak(1L) } }, ignoreInit = TRUE)
    shiny::observeEvent(input$peak_redetect, { id <- sel_run(); if (!is.null(id)) { detect_for(id); sel_peak(1L) } })

    peak_tab <- shiny::reactive({
      r <- sel(); if (is.null(r)) return(NULL)
      st <- peaks_store()[[r$id]]; if (is.null(st) || !nrow(st)) return(st[0, ])
      d <- r$data$uv280; bm <- input$baseline %||% "start"
      b0 <- .akta_baseline_value(d, if (identical(bm, "zero")) "zero" else "start")
      cal <- calib(); fr <- r$data$fractions
      rows <- lapply(seq_len(nrow(st)), function(i) {
        m <- .akta_integrate(d, st$start[i], st$end[i], bm, b0)
        if (is.null(m)) return(NULL)
        ve <- if (identical(input$ve_mode, "centroid")) m$centroid else m$apex
        kav <- (ve - cal$vo) / (cal$vt - cal$vo)
        mw <- if (is.finite(kav) && kav >= 0 && kav <= 1) 10^(cal$slope * kav + cal$intercept) / 1000 else NA_real_
        note <- if (!is.finite(kav)) "Check Vo / Vt"
          else if (kav < 0) "Before Vo: no MW"
          else if (kav > 1) "After Vt: no MW"
          else if (kav < 0.05) "Near Vo"
          else ""
        if (isTRUE(st$manual[i])) note <- paste0(note, if (nzchar(note)) "; ", "bounds edited")
        data.frame(peak = i, ve = ve, start = st$start[i], end = st$end[i], height = m$height,
                   area = m$area, kav = kav, mw = mw, pool = .akta_pool_label(fr, st$start[i], st$end[i]),
                   note = note, b1 = m$base_start, b2 = m$base_end, stringsAsFactors = FALSE)
      })
      t <- do.call(rbind, Filter(Negate(is.null), rows))
      if (is.null(t)) return(NULL)
      t$pct <- 100 * t$area / sum(t$area)
      t
    })

    # Peaks numbered within the view (NA = out of view), shared by the plot,
    # the table and the editor. Updated only when the numbering changes, so a
    # zoom redraws the plot only if it changes which peaks are in view.
    peak_nums <- shiny::reactiveVal(integer(0))
    shiny::observe({
      t <- peak_tab(); r <- sel(); v <- view()
      n <- if (is.null(t) || !nrow(t) || is.null(r)) integer(0) else {
        scale <- if (isTRUE(input$normalise)) 100 / max(r$data$uv280$y) else 1
        .akta_view_numbers(t$ve, pmax(t$height + t$b1, 0) * scale, v$x %||% c(-Inf, Inf), .akta_view_ylim(v))
      }
      if (!identical(n, shiny::isolate(peak_nums()))) peak_nums(n)
    }, priority = 5)

    # Selecting a peak: table row, plot click
    shiny::observeEvent(reactable::getReactableState("peaks", "selected"), {
      i <- reactable::getReactableState("peaks", "selected")
      if (length(i) && !identical(as.integer(i), sel_peak())) sel_peak(as.integer(i))
    }, ignoreNULL = TRUE)
    shiny::observeEvent(suppressWarnings(plotly::event_data("plotly_click", source = src, priority = "event")), {
      x <- plotly::event_data("plotly_click", source = src)$x[1]; t <- peak_tab()
      if (is.null(t) || !nrow(t) || is.null(x)) return()
      hit <- which(t$start <= x & t$end >= x)
      if (length(hit)) sel_peak(hit[1])
    })
    shiny::observeEvent(sel_peak(), {
      t <- shiny::isolate(peak_tab())
      if (!is.null(t) && nrow(t)) reactable::updateReactable("peaks", selected = min(sel_peak(), nrow(t)))
    }, ignoreInit = TRUE)

    # ---- View range ----------------------------------------------------------------------
    rng2 <- function(z) {
      z <- suppressWarnings(as.numeric(unlist(z)))
      if (length(z) == 2 && all(is.finite(z)) && z[1] != z[2]) sort(z) else NULL
    }
    num1 <- function(z) { z <- suppressWarnings(as.numeric(unlist(z))); if (length(z) == 1 && is.finite(z)) z else NA_real_ }
    blank_or <- function(v, d) if (length(v) != 1 || !is.finite(v)) "" else round(v, d)
    set_fields <- function(x = NULL, yt = NULL, y_too = TRUE) {
      shiny::updateNumericInput(session, "ax_x1", value = blank_or(x[1], 2))
      shiny::updateNumericInput(session, "ax_x2", value = blank_or(x[2], 2))
      if (y_too) {
        shiny::updateNumericInput(session, "ax_y1", value = blank_or(yt[1], 1))
        shiny::updateNumericInput(session, "ax_y2", value = blank_or(yt[2], 1))
      }
    }
    reset_view <- function() { view(list()); set_fields(); view_rev(view_rev() + 1L) }

    # Zoom, pan or double-click on the plot (from .akta_view_js). The plot already
    # shows the new range, so this only records it; a double-click redraws.
    shiny::observeEvent(input$view_evt, {
      e <- input$view_evt
      if (isTRUE(e$reset)) { reset_view(); return() }
      v <- view()
      v$x <- rng2(e$x); v$y <- rng2(e$y); v$y2 <- rng2(e$y2); v$y3 <- rng2(e$y3)
      view(v); set_fields(v$x, y_too = FALSE)
    })
    shiny::observeEvent(input$ax_apply, {
      e <- input$ax_apply; vis <- Filter(function(x) isTRUE(x$visible), runs())
      full <- .akta_x_extent(if (length(vis)) vis else runs())
      x <- c(num1(e$x1), num1(e$x2)); y <- c(num1(e$y1), num1(e$y2))
      if (all(is.na(x))) xr <- NULL else {
        xr <- ifelse(is.na(x), full, x)
        if (xr[2] <= xr[1]) { shiny::showNotification("The volume range must end after it starts.", type = "warning"); return() }
      }
      if (all(is.finite(y)) && y[2] <= y[1]) {
        shiny::showNotification("The UV range must end above where it starts.", type = "warning"); return()
      }
      view(list(x = xr, yt = if (all(is.na(y))) NULL else y))
      set_fields(xr, y); view_rev(view_rev() + 1L)
    })
    shiny::observeEvent(input$ax_full, reset_view())
    # Scaling to % changes the UV units, so drop UV limits. Runs before the redraw.
    shiny::observeEvent(input$normalise, {
      v <- view(); v$y <- NULL; v$yt <- NULL; view(v)
      shiny::updateNumericInput(session, "ax_y1", value = ""); shiny::updateNumericInput(session, "ax_y2", value = "")
    }, ignoreInit = TRUE, priority = 10)
    output$ax_y_label <- shiny::renderText(if (isTRUE(input$normalise)) "UV (%)" else "UV (mAU)")

    # ---- Fraction highlight groups ---------------------------------------------------------
    # Rows are redrawn only when one is added or removed, so typing isn't interrupted.
    output$hl_rows <- shiny::renderUI({
      hl_struct(); gs <- shiny::isolate(hl_groups())
      if (!length(gs)) return(NULL)
      shiny::tagList(lapply(names(gs), function(id) {
        g <- gs[[id]]
        send <- function(field, val) .js_event(ns("hl_set"), sprintf("{id:'%s', %s:%s}", id, field, val))
        later <- function(field) sprintf("var s=this; clearTimeout(s._t); s._t=setTimeout(function(){%s}, 300)", send(field, "s.value"))
        shiny::div(class = "hl-row",
          shiny::tags$input(type = "color", value = g$colour, `aria-label` = "Highlight colour",
            oninput = later("colour"), onchange = send("colour", "this.value")),
          shiny::tags$input(type = "text", value = g$spec, placeholder = "e.g. B8-B12, C3", `aria-label` = "Fractions to highlight",
            oninput = later("spec"), onchange = send("spec", "this.value")),
          shiny::tags$button(type = "button", class = "cg-btn icon", title = "Remove this colour", `aria-label` = "Remove highlight",
            onclick = .js_event(ns("hl_del"), sprintf("'%s'", id)), "×"))
      }))
    })
    shiny::observeEvent(input$hl_set, {
      e <- input$hl_set; gs <- hl_groups(); if (is.null(gs[[e$id]])) return()
      if (!is.null(e$spec)) gs[[e$id]]$spec <- as.character(e$spec)
      if (!is.null(e$colour)) gs[[e$id]]$colour <- as.character(e$colour)
      if (!identical(gs, hl_groups())) hl_groups(gs)
    })
    shiny::observeEvent(input$hl_add, {
      gs <- hl_groups(); used <- toupper(vapply(gs, `[[`, "", "colour"))
      col <- setdiff(AKTA_HL_COLOURS, used)[1]
      if (is.na(col)) col <- AKTA_HL_COLOURS[(length(gs) %% length(AKTA_HL_COLOURS)) + 1L]
      counter$h <- counter$h + 1L; gs[[paste0("h", counter$h)]] <- list(spec = "", colour = col)
      hl_groups(gs); hl_struct(hl_struct() + 1L)
    })
    shiny::observeEvent(input$hl_del, {
      gs <- hl_groups(); gs[[input$hl_del]] <- NULL; hl_groups(gs); hl_struct(hl_struct() + 1L)
    })
    # Say when a row matches nothing, so a typo doesn't fail silently.
    output$hl_note <- shiny::renderUI({
      gs <- hl_groups(); fr <- sel()$data$fractions
      specs <- vapply(gs, `[[`, "", "spec"); specs <- specs[nzchar(trimws(specs))]
      if (!length(specs)) return(NULL)
      if (is.null(fr) || !nrow(fr)) return(shiny::div(class = "hint", "This run has no fractions."))
      miss <- unique(unlist(lapply(specs, function(s) {
        toks <- .tokenize_highlight_spec(s)
        bad <- toks[vapply(toks, function(tk) !length(.resolve_token(tk, fr)), TRUE)]
        vapply(bad, function(tk) if (tk$kind == "range") paste0(tk$from, "-", tk$to) else tk$term, "")
      })))
      if (length(miss)) shiny::div(class = "hint note-w", sprintf("No fractions match: %s", paste(miss, collapse = ", ")))
    })

    # Editing the selected peak
    output$peak_editor <- shiny::renderUI({
      t <- peak_tab(); r <- sel(); k <- sel_peak()
      if (is.null(t) || !nrow(t) || is.null(r) || k > nrow(t))
        return(shiny::div(class = "hint", "No peaks. Zoom to a region and use “Add peak from zoom”."))
      nums <- peak_nums(); in_view <- length(nums) == nrow(t) && !is.na(nums[k])
      name <- if (in_view) sprintf("Peak %d", nums[k]) else "Selected peak"
      num_in <- function(field, val) shiny::tags$input(type = "number", step = "0.01", class = "num",
        value = sprintf("%.2f", val), `aria-label` = paste(name, field),
        onchange = .js_event(ns("peak_edit"), sprintf("{run:'%s', peak:%d, field:'%s', v:this.value}", r$id, k, field)))
      shiny::tagList(
        shiny::div(class = "hint", style = "margin-top:.3rem",
          sprintf("%s bounds (mL)%s", name, if (in_view) "" else " · out of view")),
        pp_fld("Start", num_in("start", t$start[k])), pp_fld("End", num_in("end", t$end[k])),
        shiny::div(class = "row-btns", shiny::actionButton(ns("peak_del"),
          if (in_view) sprintf("Delete peak %d", nums[k]) else "Delete selected peak", class = "cg-btn")))
    })
    shiny::observeEvent(input$peak_edit, {
      e <- input$peak_edit; ps <- peaks_store(); st <- ps[[e$run]]
      v <- suppressWarnings(as.numeric(e$v)); k <- as.integer(e$peak)
      if (is.null(st) || !is.finite(v) || k < 1 || k > nrow(st)) return()
      st[[e$field]][k] <- v; st$manual[k] <- TRUE
      if (st$end[k] <= st$start[k]) {
        shiny::showNotification("A peak's end must be after its start.", type = "warning"); return()
      }
      key <- st$start[k]; st <- st[order(st$start), , drop = FALSE]
      ps[[e$run]] <- st; peaks_store(ps); sel_peak(which(st$start == key)[1])
    })
    shiny::observeEvent(input$peak_del, {
      id <- sel_run(); ps <- peaks_store(); st <- ps[[id]]; k <- sel_peak()
      if (is.null(st) || k > nrow(st)) return()
      ps[[id]] <- st[-k, , drop = FALSE]; peaks_store(ps); sel_peak(max(1L, k - 1L))
    })
    shiny::observeEvent(input$peak_add, {
      id <- sel_run(); r <- sel(); vx <- view()$x
      if (is.null(r)) return()
      if (is.null(vx) || diff(vx) >= 0.9 * diff(range(r$data$uv280$v))) {
        shiny::showNotification("Zoom in on the region first (drag across it on the plot), then add the peak.",
                                type = "message", duration = 6); return()
      }
      ps <- peaks_store(); st <- ps[[id]] %||% data.frame(start = numeric(0), end = numeric(0), manual = logical(0))
      st <- rbind(st, data.frame(start = min(vx), end = max(vx), manual = TRUE))
      st <- st[order(st$start), , drop = FALSE]; ps[[id]] <- st; peaks_store(ps)
      sel_peak(which(st$start == min(vx))[1])
    })

    # ---- Plot ---------------------------------------------------------------------------
    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); rs <- runs()
      view_rev(); v <- shiny::isolate(view())       # zooming alone doesn't redraw
      base_layout <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2),
        margin = list(l = 64, r = 20, t = 30, b = 46))
      if (!length(rs)) {
        p <- plotly::plot_ly(source = src, type = "scatter", mode = "lines")
        return(do.call(plotly::layout, c(list(p), base_layout, list(
          xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
          annotations = list(list(text = "No runs open. Use Open… or Load example in the navigator.",
            showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      }
      r <- sel(); vis <- Filter(function(x) isTRUE(x$visible), rs)
      norm <- isTRUE(input$normalise); lw <- input$lw %||% 1.6
      t <- peak_tab(); k <- sel_peak(); cal <- calib()
      show_cond <- isTRUE(input$c_cond) && !is.null(r$data$cond)
      show_concb <- isTRUE(input$c_concb) && !is.null(r$data$concb)
      p <- plotly::plot_ly(source = src)
      ymax_all <- 0
      for (x in vis) {
        d <- x$draw; y <- if (norm) 100 * d$y / max(x$data$uv280$y) else d$y
        ymax_all <- max(ymax_all, y, na.rm = TRUE)
        p <- plotly::add_trace(p, x = d$v, y = y, type = "scatter", mode = "lines", name = x$name,
          line = list(color = run_colour(x, tok), width = lw),
          hovertemplate = paste0("%{y:.1f} ", if (norm) "%" else "mAU", "<extra>", x$name, "</extra>"))
      }
      shapes <- list(); ann <- list(); lbl_n <- 0L
      primary_visible <- !is.null(r) && isTRUE(r$visible)
      if (primary_visible) {
        scale <- if (norm) 100 / max(r$data$uv280$y) else 1
        if (isTRUE(input$c_uv260) && !is.null(r$data$uv260)) {
          d2 <- .akta_decimate(r$data$uv260)
          p <- plotly::add_trace(p, x = d2$v, y = d2$y * scale, type = "scatter", mode = "lines",
            name = paste(r$name, "· UV 260"), line = list(color = tok$uv260, width = lw * 0.8, dash = "dot"),
            hovertemplate = "%{y:.1f} (260 nm)<extra></extra>")
        }
        if (isTRUE(input$shade) && !is.null(t) && nrow(t)) {
          d <- r$data$uv280
          for (i in seq_len(nrow(t))) {
            seg <- r$draw[r$draw$v >= t$start[i] & r$draw$v <= t$end[i], , drop = FALSE]
            if (nrow(seg) < 2) next
            xs <- c(t$start[i], seg$v, t$end[i], t$end[i], t$start[i])
            ys <- c(t$b1[i], seg$y, t$b2[i], t$b2[i], t$b1[i]) * scale
            p <- plotly::add_trace(p, x = xs, y = ys, type = "scatter", mode = "lines", fill = "toself",
              fillcolor = if (i == k) tok$peak_sel else tok$peak, line = list(width = 0),
              hoverinfo = "skip", showlegend = FALSE)
          }
        }
        # Labels for the peaks in view, numbered within the view. The box sits
        # on a short stem above the peak.
        if (!is.null(t) && nrow(t)) {
          nums <- peak_nums(); if (length(nums) != nrow(t)) nums <- seq_len(nrow(t))
          lab_lines <- .akta_peak_lines(t, nums, .akta_label_parts(input))
          for (i in seq_len(nrow(t))) if (length(lab_lines[[i]])) {
            ann[[length(ann) + 1]] <- list(x = t$ve[i], y = (max(t$height[i] + t$b1[i], 0)) * scale, xref = "x", yref = "y",
              text = paste(lab_lines[[i]], collapse = "<br>"), showarrow = TRUE, arrowhead = 0, arrowwidth = 1,
              arrowcolor = tok$ink3, ax = 0, ay = -12, yanchor = "bottom",
              font = list(size = 11, color = if (i == k) tok$accent else tok$ink),
              bgcolor = tok$surface, bordercolor = if (i == k) tok$accent else tok$line_strong, borderpad = 2)
          }
          lbl_n <- max(0L, lengths(lab_lines))
        }
        fr <- r$data$fractions
        if (isTRUE(input$c_frac) && !is.null(fr) && nrow(fr)) {
          pool <- if (isTRUE(input$pool_sel) && !is.null(t) && nrow(t) && k <= nrow(t)) c(t$start[k], t$end[k]) else NULL
          groups <- .compile_highlight_groups(hl_groups(), fr)
          lit <- unique(unlist(lapply(groups, `[[`, "labels")))
          for (g in groups) {
            rects <- .fraction_rects(fr, g$labels)
            if (!is.null(rects)) for (j in seq_len(nrow(rects)))
              shapes[[length(shapes) + 1]] <- list(type = "rect", x0 = rects$xmin[j], x1 = rects$xmax[j], y0 = 0, y1 = 1,
                xref = "x", yref = "paper", fillcolor = g$colour, opacity = 0.28, line = list(width = 0), layer = "below")
          }
          # Every fraction is labelled; plotly hides the ones outside the view.
          for (i in seq_len(nrow(fr))) {
            fv <- fr$volume[i]
            in_pool <- !is.null(pool) && fv < pool[2] && (if (i < nrow(fr)) fr$volume[i + 1] else Inf) > pool[1]
            shapes[[length(shapes) + 1]] <- list(type = "line", x0 = fv, x1 = fv, y0 = 0, y1 = 0.035, xref = "x", yref = "paper",
              line = list(color = if (in_pool) tok$accent else tok$line_strong, width = 1))
            if (!isFALSE(input$frac_lines))
              shapes[[length(shapes) + 1]] <- list(type = "line", x0 = fv, x1 = fv, y0 = 0.035, y1 = 1, xref = "x", yref = "paper",
                layer = "below", line = list(color = tok$line_strong, width = 0.8, dash = "dot"))
            if (isTRUE(input$frac_labels)) {
              lab <- .akta_short_frac(fr$label[i])
              ann[[length(ann) + 1]] <- list(x = fv, y = 0.045, xref = "x", yref = "paper",
                text = if (fr$label[i] %in% lit) paste0("<b>", lab, "</b>") else lab,
                showarrow = FALSE, textangle = -90, xanchor = "left", yanchor = "bottom",
                font = list(size = 9, color = if (in_pool) tok$accent else if (fr$label[i] %in% lit) tok$ink else tok$ink3,
                            family = "IBM Plex Mono, monospace"))
            }
          }
        }
        if (show_cond) {
          d3 <- .akta_decimate(r$data$cond, 1500)
          p <- plotly::add_trace(p, x = d3$v, y = d3$y, type = "scatter", mode = "lines", yaxis = "y2",
            name = "Conductance", line = list(color = tok$cond, width = lw * 0.8), hovertemplate = "%{y:.2f} mS/cm<extra></extra>")
        }
        if (show_concb) {
          d4 <- .akta_decimate(r$data$concb, 1500)
          p <- plotly::add_trace(p, x = d4$v, y = d4$y, type = "scatter", mode = "lines", yaxis = "y3",
            name = r$data$concb_label, line = list(color = tok$concb, width = lw * 0.8, dash = "dash"),
            hovertemplate = "%{y:.1f} %<extra></extra>")
        }
      }
      if (isTRUE(input$show_vovt)) for (vv in list(c("Vo", cal$vo), c("Vt", cal$vt))) {
        x0 <- as.numeric(vv[2]); if (!is.finite(x0)) next
        shapes[[length(shapes) + 1]] <- list(type = "line", x0 = x0, x1 = x0, y0 = 0, y1 = 1, xref = "x", yref = "paper",
          line = list(color = tok$ink3, width = 1, dash = "dash"))
        ann[[length(ann) + 1]] <- list(x = x0, y = 1, xref = "x", yref = "paper", text = sprintf("%s %.2f", vv[1], x0),
          showarrow = FALSE, xanchor = "right", yanchor = "top", textangle = -90,
          font = list(size = 10, color = tok$ink3, family = "IBM Plex Mono, monospace"))
      }
      axis <- function(title, extra = list()) c(list(title = list(text = title, font = list(color = tok$ink2, size = 12)),
        gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, tickfont = list(color = tok$ink3, size = 11),
        showline = TRUE, ticks = "outside", tickcolor = tok$line_strong), extra)
      both <- show_cond && show_concb

      # Ranges: the stored view, else the whole run with the UV fitted to it.
      # The fit leaves room above peaks for their labels and below the
      # baseline for fraction labels, so neither sits on the trace.
      xr <- v$x %||% .akta_x_extent(if (length(vis)) vis else rs)
      yr <- v$y
      if (is.null(yr)) {
        h_px <- max(120, (shiny::isolate(session$clientData[[paste0("output_", ns("plot"), "_height")]]) %||% 380) - 76)
        fr <- if (primary_visible) r$data$fractions else NULL
        frac_on <- isTRUE(input$c_frac) && !is.null(fr) && nrow(fr) > 0
        lab_px <- if (frac_on && isTRUE(input$frac_labels)) {
          inside <- fr$label[fr$volume >= xr[1] & fr$volume <= xr[2]]
          if (length(inside)) max(nchar(.akta_short_frac(inside))) * 5.6 + 4 else 0
        } else 0
        bot_px <- if (frac_on) 0.045 * h_px + lab_px + 3 else 6
        top_px <- if (lbl_n > 0) 12 + lbl_n * 14.5 + 16 else 10
        fit <- .akta_y_extent(vis, r, norm, isTRUE(input$c_uv260), xr)
        yr <- .akta_merge_limits(.akta_pad_range(fit, top_px, bot_px, h_px), v$yt)
      }

      lay <- c(base_layout, list(
        xaxis = axis("Volume (mL)", list(domain = c(0, if (both) 0.93 else 1), range = xr, autorange = FALSE)),
        yaxis = axis(if (norm) "UV 280 nm (% of run maximum)" else "UV 280 nm (mAU)", list(range = yr, autorange = FALSE)),
        hovermode = "x unified", dragmode = "zoom", shapes = shapes, annotations = ann,
        legend = list(orientation = "h", x = 0, y = 1.02, yanchor = "bottom", font = list(size = 11, color = tok$ink2),
                      bgcolor = "rgba(0,0,0,0)"),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11))))
      if (show_cond) lay$yaxis2 <- axis("Conductance (mS/cm)", list(overlaying = "y", side = "right", showgrid = FALSE,
        tickfont = list(color = tok$cond, size = 11), title = list(text = "Conductance (mS/cm)", font = list(color = tok$cond, size = 12)),
        range = v$y2, autorange = is.null(v$y2)))
      if (show_concb) lay$yaxis3 <- axis(r$data$concb_label, list(overlaying = "y", side = "right", showgrid = FALSE,
        range = v$y3 %||% c(0, 100), anchor = if (both) "free" else "x", position = if (both) 1 else NULL,
        tickfont = list(color = tok$concb, size = 11), title = list(text = paste0(r$data$concb_label, " (%)"),
        font = list(color = tok$concb, size = 12))))
      if (show_cond || show_concb) lay$margin$r <- if (both) 110 else 64
      p <- do.call(plotly::layout, c(list(p), lay))
      # Double-click and the autoscale button go to the whole run (not back to
      # the range of the last redraw); the hook then records it.
      p <- plotly::config(p, displaylogo = FALSE, scrollZoom = FALSE, doubleClick = "autosize",
        modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "resetScale2d", "hoverCompareCartesian", "hoverClosestCartesian"))
      p <- plotly::event_register(p, "plotly_click")
      htmlwidgets::onRender(p, .akta_view_js, data = ns("view_evt"))
    })

    # ---- Peak table -----------------------------------------------------------------------
    output$dock_title <- shiny::renderText({ r <- sel(); if (is.null(r)) "Peak table" else paste("Peak table ·", r$name) })
    output$dock_sub <- shiny::renderText({
      t <- peak_tab(); if (is.null(t)) return("")
      nv <- sum(!is.na(peak_nums()))
      sprintf("%d peak%s%s · Ve = %s · baseline: %s", nrow(t), if (nrow(t) == 1) "" else "s",
              if (nrow(t) && nv < nrow(t)) sprintf(" (%d in view)", nv) else "",
              if (identical(input$ve_mode, "centroid")) "UV-weighted centroid" else "peak maximum",
              switch(input$baseline %||% "start", start = "run start", zero = "zero", line = "line under each peak"))
    })
    output$peaks <- reactable::renderReactable({
      t <- peak_tab()
      if (is.null(t) || !nrow(t)) t <- data.frame(peak = integer(0), ve = numeric(0), start = numeric(0), end = numeric(0),
        height = numeric(0), area = numeric(0), pct = numeric(0), kav = numeric(0), mw = numeric(0), pool = character(0), note = character(0))
      df <- t[, c("peak", "ve", "start", "end", "height", "area", "pct", "kav", "mw", "pool", "note")]
      # Numbered as on the plot: within the view, with "–" for peaks out of view.
      nums <- peak_nums(); out_view <- rep(FALSE, nrow(df))
      if (nrow(df) && length(nums) == nrow(df)) {
        out_view <- is.na(nums); df$peak <- ifelse(out_view, "–", as.character(nums))
      }
      num <- function(name, d, w = 70) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num",
        cell = function(v) cg_fmt(v, d))
      reactable::reactable(df, selection = "single", onClick = "select", defaultSelected = if (nrow(df)) min(shiny::isolate(sel_peak()), nrow(df)),
        compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE,
        rowClass = function(i) if (isTRUE(out_view[i])) "out-view",
        rowStyle = reactable::JS("function(row){ if (row && row.selected) return {background:'var(--cg-accent-soft)'} }"),
        theme = reactable::reactableTheme(color = "var(--cg-ink)", backgroundColor = "var(--cg-surface)",
          borderColor = "var(--cg-line)", highlightColor = "var(--cg-sel)", cellPadding = "5px 8px",
          headerStyle = list(background = "var(--cg-surface)", color = "var(--cg-ink-3)", fontWeight = 500, fontSize = "11px")),
        language = reactable::reactableLang(noData = "No peaks in this run"),
        columns = list(
          .selection = reactable::colDef(show = FALSE),
          peak = reactable::colDef(name = "Peak", width = 48, align = "left", class = "cg-num"),
          ve = num(if (identical(shiny::isolate(input$ve_mode), "centroid")) "Ve, centroid (mL)" else "Ve, max (mL)", 2, 88),
          start = num("Start (mL)", 2), end = num("End (mL)", 2),
          height = num("Height (mAU)", 1, 82), area = num("Area (mL·mAU)", 1, 94),
          pct = num("% area", 1, 58), kav = num("Kav", 3, 56), mw = num("MW (kDa)", 1, 70),
          pool = reactable::colDef(name = "Fractions", minWidth = 92, class = "cg-num"),
          note = reactable::colDef(name = "Note", minWidth = 130, cell = function(v) {
            if (!nzchar(v)) return("")
            shiny::span(class = if (grepl("^After|^Before|^Check", v)) "note-w" else "note-m", title = v, v) })))
    })
    output$copy_btn <- shiny::renderUI({
      t <- peak_tab(); if (is.null(t) || !nrow(t)) return(NULL)
      tsv <- paste(c(paste(c("Peak", "Ve (mL)", "Start (mL)", "End (mL)", "Height (mAU)", "Area (mL*mAU)", "% area", "Kav", "MW (kDa)", "Fractions", "Note"), collapse = "\t"),
        apply(data.frame(t$peak, cg_fmt(t$ve, 2), cg_fmt(t$start, 2), cg_fmt(t$end, 2), cg_fmt(t$height, 1),
          cg_fmt(t$area, 1), cg_fmt(t$pct, 1), cg_fmt(t$kav, 3), cg_fmt(t$mw, 1), t$pool, t$note), 1, paste, collapse = "\t")), collapse = "\n")
      cg_copy_button(tsv)
    })

    # ---- Status bar ---------------------------------------------------------------------------
    output$status <- shiny::renderUI({
      rs <- runs(); r <- sel(); t <- peak_tab(); cal <- calib()
      shiny::div(
        shiny::span(shiny::tags$i(class = "dot"), "Ready"),
        if (!is.null(r) && isTRUE(r$example)) shiny::span("Example data") else NULL,
        shiny::span(sprintf("%d run%s open", length(rs), if (length(rs) == 1) "" else "s")),
        if (!is.null(r)) shiny::span(sprintf("%s · %s points", r$name, format(r$n, big.mark = " "))),
        if (!is.null(t)) shiny::span(sprintf("%d peaks", nrow(t))),
        if (!is.null(view()$x)) shiny::span(sprintf("View %.2f–%.2f mL", view()$x[1], view()$x[2])),
        shiny::span(sprintf("Calibration: Vo %.2f / Vt %.2f mL", cal$vo, cal$vt)),
        shiny::span("Chromatography · v2 preview"))
    })

    # ---- Exports ------------------------------------------------------------------------------
    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export chromatogram",
      range_choices = c("Volume range on screen" = "view", "Whole run" = "full"),
      hint = "Figures are drawn white with black axes. The UV axis fits the data in the range, unless you typed UV limits under Axes.")))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(
      filename = function() ts_filename("AKTA_chromatogram", input$exp_fmt %||% "tiff"),
      content = function(file) {
        rs <- Filter(function(x) isTRUE(x$visible), runs())
        if (!length(rs)) stop("No visible runs to export.")
        v <- view()
        xr <- if (identical(input$exp_range, "full")) NULL else v$x
        g <- .akta_figure(rs, sel(), peak_tab(), sel_peak(), input, calib(), xr, v$yt,
                          as.numeric(input$exp_pt %||% 8), hl_groups(), as.numeric(input$exp_h %||% 100),
                          as.numeric(input$exp_w %||% 180))
        export_save(file, g, input)
        shiny::removeModal()
      })
    peak_export_df <- function() {
      t <- peak_tab(); r <- sel(); cal <- calib()
      if (is.null(t) || !nrow(t)) return(data.frame(Note = "No peaks"))
      data.frame(Run = r$name, File = r$file, Peak = t$peak,
        Ve_mL = round(t$ve, 3), Ve_method = if (identical(input$ve_mode, "centroid")) "UV-weighted centroid" else "peak maximum",
        Start_mL = round(t$start, 3), End_mL = round(t$end, 3), Height_mAU = round(t$height, 2),
        Area_mL_mAU = round(t$area, 2), Area_pct = round(t$pct, 2), Kav = round(t$kav, 4), MW_kDa = round(t$mw, 2),
        Fractions = t$pool, Note = t$note, Baseline = input$baseline %||% "start",
        Vo_mL = cal$vo, Vt_mL = cal$vt, Cal_slope = cal$slope, Cal_intercept = cal$intercept,
        Exported = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), check.names = FALSE, stringsAsFactors = FALSE)
    }
    # ---- The peaks as a publication table --------------------------------------------------------
    # Essential is where each peak came off and how big it is; full detail keeps every column of
    # the CSV that changes from peak to peak.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      t <- peak_tab(); if (is.null(t) || !nrow(t)) return(NULL)
      if (identical(style, "full")) {
        e <- peak_export_df()
        for (k in c("Run", "File", "Ve_method", "Baseline", "Vo_mL", "Vt_mL", "Cal_slope", "Cal_intercept", "Exported")) e[[k]] <- NULL
        return(cg_tbl_from_df(e))
      }
      mw <- any(is.finite(t$mw))
      d <- data.frame(Peak = t$peak, Ve_mL = round(t$ve, 3), Height_mAU = round(t$height, 1),
                      Area_mL_mAU = round(t$area, 1), Area_pct = round(t$pct, 1),
                      stringsAsFactors = FALSE, check.names = FALSE)
      if (mw) { d$Kav <- round(t$kav, 4); d$MW_kDa <- round(t$mw, 1) }
      cg_tbl_from_df(d, cols = c(Peak = "Peak", Ve_mL = "Ve (mL)", Height_mAU = "Height (mAU)", Area_mL_mAU = "Area (mL mAU)",
                                 Area_pct = "Area (%)", if (mw) c(Kav = "Kav", MW_kDa = "MW (kDa)")))
    }
    cg_table_wire(input, output, session, tbl_spec, "AKTA_peaks", "Export the peaks as a table")

    output$dl_peaks_csv <- shiny::downloadHandler(
      filename = function() ts_filename("AKTA_peaks", "csv"),
      content = function(file) utils::write.csv(peak_export_df(), file, row.names = FALSE))
    output$dl_peaks_xlsx <- shiny::downloadHandler(
      filename = function() ts_filename("AKTA_peaks", "xlsx"),
      content = function(file) {
        wb <- openxlsx::createWorkbook(); openxlsx::addWorksheet(wb, "Peaks")
        openxlsx::writeData(wb, "Peaks", peak_export_df(), headerStyle = openxlsx::createStyle(textDecoration = "bold"))
        openxlsx::setColWidths(wb, "Peaks", cols = 1:21, widths = "auto")
        openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
      })
    output$dl_traces <- shiny::downloadHandler(
      filename = function() ts_filename("AKTA_traces", "csv"),
      content = function(file) {
        rs <- runs(); r <- sel()
        if (is.null(r)) { utils::write.csv(data.frame(Note = "No runs"), file, row.names = FALSE); return() }
        grid <- r$data$uv280$v
        out <- data.frame(Volume_mL = round(grid, 4))
        for (x in rs) out[[paste0("UV280_mAU_", x$name)]] <- round(stats::approx(x$data$uv280$v, x$data$uv280$y, grid, rule = 2, ties = mean)$y, 3)
        for (nm in c("uv260", "cond", "concb")) if (!is.null(r$data[[nm]]))
          out[[paste0(c(uv260 = "UV260_mAU", cond = "Cond_mS_cm", concb = "ConcB_pct")[[nm]], "_", r$name)]] <-
            round(stats::approx(r$data[[nm]]$v, r$data[[nm]]$y, grid, rule = 2, ties = mean)$y, 3)
        utils::write.csv(out, file, row.names = FALSE)
      })

    shiny::reactive(list(runs = runs(), peaks = peak_tab()))
  })
}

# ---- Publication figure (ggplot) ---------------------------------------------------
# A figure peak label: a white box holding one line per entry (plotmath),
# sized to its text, `stem_mm` above the point it is drawn at.
.akta_label_grob <- function(lines, pt, stem_mm) {
  lh <- grid::unit(pt * 1.2, "pt"); pad <- grid::unit(pt * 0.3, "pt"); n <- length(lines)
  y0 <- grid::unit(0, "npc") + grid::unit(stem_mm, "mm")
  txt <- lapply(seq_len(n), function(i) grid::textGrob(parse(text = lines[i])[[1]], y = y0 + pad + lh * (n - i + 0.5),
    gp = grid::gpar(fontsize = pt, col = "black")))
  box <- grid::rectGrob(y = y0, width = do.call(max, lapply(txt, grid::grobWidth)) + pad * 2.4,
    height = lh * n + pad * 2, just = c("centre", "bottom"), gp = grid::gpar(fill = "white", col = "grey45", lwd = 0.6))
  grid::gTree(children = do.call(grid::gList, c(list(box), txt)))
}
# The line from a peak up to its label box.
.akta_stem_grob <- function(stem_mm) {
  grid::segmentsGrob(0.5, 0, 0.5, grid::unit(stem_mm, "mm"), gp = grid::gpar(col = "grey45", lwd = 0.6))
}

# `xr`: volume range (NULL = whole run). `yt`: typed UV limits (NA = fit to the
# data in xr). `groups`: fraction highlight groups. `h_mm`: figure height, used
# to size the band under the trace that holds the fraction labels.
.akta_figure <- function(vis, r, t, k, input, cal, xr, yt, pt, groups = list(), h_mm = 100, w_mm = 180) {
  tok <- cg_tokens(FALSE); norm <- isTRUE(input$normalise); lw <- (input$lw %||% 1.6) * 0.35
  col_of <- function(x) if (!is.null(x$colour) && !is.na(x$colour) && nzchar(x$colour)) x$colour
                        else tok$data[((x$col_idx - 1L) %% length(tok$data)) + 1L]
  if (is.null(xr)) xr <- .akta_x_extent(vis)
  inx <- function(v) v >= xr[1] & v <= xr[2]
  uv <- do.call(rbind, lapply(vis, function(x) {
    d <- x$data$uv280; d <- d[inx(d$v), , drop = FALSE]
    data.frame(v = d$v, y = if (norm) 100 * d$y / max(x$data$uv280$y) else d$y, run = rep(x$name, nrow(d)))
  }))
  uv$run <- factor(uv$run, levels = vapply(vis, `[[`, "", "name"))
  cols <- stats::setNames(vapply(vis, col_of, ""), vapply(vis, `[[`, "", "name"))
  prim <- !is.null(r) && isTRUE(r$visible)
  scale <- if (prim && norm) 100 / max(r$data$uv280$y) else 1
  show260 <- prim && isTRUE(input$c_uv260) && !is.null(r$data$uv260)
  yl <- .akta_merge_limits(.akta_y_extent(vis, r, norm, show260, xr), yt); ys <- diff(yl)

  fr <- if (prim && isTRUE(input$c_frac)) r$data$fractions else NULL
  if (!is.null(fr) && !nrow(fr)) fr <- NULL
  fr_in <- if (is.null(fr)) NULL else fr[inx(fr$volume), , drop = FALSE]
  has_fr <- !is.null(fr_in) && nrow(fr_in) > 0
  # Peak labels, numbered within this figure's range as on screen.
  lab_lines <- if (prim && !is.null(t) && nrow(t)) {
    nums <- .akta_view_numbers(t$ve, pmax(t$height + t$b1, 0) * scale, xr, .akta_view_ylim(list(yt = yt)))
    .akta_peak_lines(t, nums, .akta_label_parts(input), html = FALSE)
  } else list()
  lbl_n <- max(0L, lengths(lab_lines))
  # Room in mm: under the data for fraction ticks and labels, above it for
  # peak labels. Turned into expansion fractions of the UV range.
  panel_mm <- max(25, h_mm - 18)
  txt <- pt * 0.75
  lab_mm <- if (has_fr && isTRUE(input$frac_labels)) max(nchar(.akta_short_frac(fr_in$label))) * 0.62 * txt * 0.3528 + 0.6 else 0
  band_mm <- if (has_fr) 1.2 + 0.6 + lab_mm + 0.6 else 0.03 * panel_mm
  pt_mm <- pt * 0.3528; stem_mm <- pt_mm * 1.1
  top_mm <- if (lbl_n) stem_mm + (lbl_n * 1.2 + 0.6) * pt_mm + 1 else 0.04 * panel_mm
  free <- max(0.4, 1 - (band_mm + top_mm) / panel_mm)
  mb <- band_mm / panel_mm / free; mt <- top_mm / panel_mm / free
  u <- ys * (1 + mb + mt) / panel_mm                         # data units per mm

  g <- ggplot2::ggplot()
  lit <- character(0)
  if (!is.null(fr)) for (grp in .compile_highlight_groups(groups, fr)) {
    lit <- c(lit, grp$labels); rects <- .fraction_rects(fr, grp$labels)
    if (!is.null(rects)) g <- g + ggplot2::annotate("rect", xmin = rects$xmin, xmax = rects$xmax, ymin = -Inf, ymax = Inf,
      fill = grp$colour, alpha = 0.3)
  }
  if (has_fr && !isFALSE(input$frac_lines)) g <- g +
    ggplot2::annotate("segment", x = fr_in$volume, xend = fr_in$volume, y = yl[1], yend = Inf,
                      linetype = "22", linewidth = 0.2, colour = "grey65")
  if (prim && isTRUE(input$shade) && !is.null(t) && nrow(t)) for (i in seq_len(nrow(t))) {
    d <- r$data$uv280; seg <- d[d$v >= max(t$start[i], xr[1]) & d$v <= min(t$end[i], xr[2]), , drop = FALSE]
    if (nrow(seg) < 2) next
    base <- stats::approx(c(t$start[i], t$end[i]), c(t$b1[i], t$b2[i]), seg$v, rule = 2)$y
    g <- g + ggplot2::geom_ribbon(data = data.frame(v = seg$v, lo = base * scale, hi = seg$y * scale),
      ggplot2::aes(x = v, ymin = lo, ymax = hi), fill = "grey55", alpha = if (i == k) 0.45 else 0.25)
  }
  if (isTRUE(input$show_vovt)) {
    vv <- c(Vo = cal$vo, Vt = cal$vt); vv <- vv[is.finite(vv) & inx(vv)]
    if (length(vv)) g <- g +
      ggplot2::geom_vline(xintercept = vv, linetype = "22", linewidth = 0.3, colour = "grey40") +
      ggplot2::annotate("text", x = vv, y = yl[2], label = names(vv), hjust = 1.2, vjust = 1,
                        size = pt / ggplot2::.pt * 0.9, colour = "grey30")
  }
  g <- g + ggplot2::geom_line(data = uv, ggplot2::aes(x = v, y = y, colour = run), linewidth = lw) +
    ggplot2::scale_colour_manual(values = cols)
  if (show260) {
    d <- r$data$uv260; d <- d[inx(d$v), , drop = FALSE]
    g <- g + ggplot2::geom_line(data = data.frame(v = d$v, y = d$y * scale), ggplot2::aes(x = v, y = y),
                                linetype = "13", linewidth = lw * 0.8, colour = tok$uv260)
  }
  sec <- ggplot2::waiver()
  if (prim && isTRUE(input$c_cond) && !is.null(r$data$cond)) {
    cd <- r$data$cond; cd <- cd[inx(cd$v), , drop = FALSE]
    if (nrow(cd) > 1) {
      cr <- range(cd$y); cr <- if (diff(cr) == 0) cr + c(-1, 1) else cr
      f <- function(y) (y - cr[1]) / diff(cr) * ys + yl[1]
      g <- g + ggplot2::geom_line(data = data.frame(v = cd$v, y = f(cd$y)), ggplot2::aes(x = v, y = y),
                                  linewidth = lw * 0.8, colour = tok$cond)
      sec <- ggplot2::sec_axis(~ (. - yl[1]) / ys * diff(cr) + cr[1], name = "Conductance (mS/cm)")
    }
  }
  if (prim && isTRUE(input$c_concb) && !is.null(r$data$concb)) {
    cb <- r$data$concb; cb <- cb[inx(cb$v), , drop = FALSE]
    g <- g + ggplot2::geom_line(data = data.frame(v = cb$v, y = cb$y / 100 * ys + yl[1]), ggplot2::aes(x = v, y = y),
                                linetype = "42", linewidth = lw * 0.8, colour = tok$concb)
  }
  for (i in which(lengths(lab_lines) > 0)) {
    # Same text as on screen, in a box on a stem. A box near the panel edge
    # slides inwards so it isn't cut off; the stem stays on the peak.
    l <- lab_lines[[i]]; y0 <- max(t$height[i] + t$b1[i], 0) * scale
    chars <- max(nchar(gsub('"|bold\\(|\\)', "", gsub("~~", "  ", l, fixed = TRUE))))
    half <- (chars * 0.55 * pt_mm / 2 + 0.4 * pt_mm) * diff(xr) / max(20, w_mm - 22)
    lx <- min(max(t$ve[i], xr[1] + half), xr[2] - half)
    g <- g + ggplot2::annotation_custom(.akta_stem_grob(stem_mm), xmin = t$ve[i], xmax = t$ve[i], ymin = y0, ymax = y0) +
      ggplot2::annotation_custom(.akta_label_grob(l, pt, stem_mm), xmin = lx, xmax = lx, ymin = y0, ymax = y0)
  }
  if (has_fr) {
    g <- g + ggplot2::annotate("segment", x = fr_in$volume, xend = fr_in$volume, y = yl[1] - 1.2 * u, yend = yl[1],
                               linewidth = 0.25, colour = "grey30")
    if (isTRUE(input$frac_labels)) {
      # Each label sits in the middle of its own fraction (tick to next tick).
      nxt <- c(fr$volume[-1], fr$volume[nrow(fr)] + if (nrow(fr) > 1) mean(diff(fr$volume)) else 1)
      mid <- (fr$volume + nxt)[inx(fr$volume)] / 2
      keep <- mid <= xr[2]                                  # a fraction running off the end has no room
      g <- g + ggplot2::annotate("text", x = mid[keep], y = yl[1] - 1.8 * u, label = .akta_short_frac(fr_in$label[keep]),
                                 angle = 90, hjust = 1, vjust = 0.5, size = txt / ggplot2::.pt, colour = "grey20",
                                 fontface = ifelse(fr_in$label[keep] %in% lit, "bold", "plain"))
    }
  }
  g + ggplot2::scale_y_continuous(sec.axis = sec, expand = ggplot2::expansion(mult = c(mb, mt))) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0)) +
    ggplot2::coord_cartesian(xlim = xr, ylim = yl, clip = "on") +
    ggplot2::labs(x = "Volume (mL)", y = if (norm) "UV 280 nm (% of run maximum)" else "UV 280 nm (mAU)") +
    theme_cg_figure(pt) + ggplot2::theme(legend.position = if (length(vis) > 1) "top" else "none",
      # Room for the last x tick label, which sits on the panel edge.
      plot.margin = ggplot2::margin(4, if (inherits(sec, "waiver")) 3 * pt else 6, 4, 4))
}
