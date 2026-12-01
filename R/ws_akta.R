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
################################################################################

AKTA_CALIBRATIONS <- list(
  lab_sec = list(label = "Lab SEC column", vo = 8.23, vt = 24.00,
                 slope = -3.22448969353114, intercept = 5.92750021160459))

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
    shiny::span(class = "hint", "Drag to zoom · double-click to reset · click a peak to select it"),
    shiny::div(class = "r",
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
      shiny::downloadButton(ns("dl_traces"), "Traces CSV", class = "cg-btn"))
  )

  props <- shiny::tagList(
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
      shiny::checkboxInput(ns("show_vovt"), "Show Vo and Vt on the plot", TRUE),
      shiny::div(class = "hint", "log₁₀ MW (Da) = slope × Kav + intercept, Kav = (Ve − Vo) / (Vt − Vo). Valid for this column only; peaks outside Vo–Vt get no MW.")),
    pp_group("Fractions",
      shiny::checkboxInput(ns("frac_labels"), "Label fractions", TRUE),
      shiny::checkboxInput(ns("pool_sel"), "Highlight fractions under the selected peak", TRUE),
      pp_fld("Highlight", shiny::textInput(ns("hl_spec"), NULL, placeholder = "e.g. B8-B12, C3"), wide = TRUE),
      pp_fld("Highlight colour", shiny::tags$input(type = "color", id = ns("hl_col_pick"), value = "#E9B949",
        onchange = .js_event(ns("hl_col"), "this.value"), oninput = .js_event(ns("hl_col"), "this.value"))),
      shiny::div(class = "hint", "Single (B8), list (B8, B9), or a range in collection order (A4-A8)."),
      open = FALSE),
    pp_group("Display",
      shiny::checkboxInput(ns("shade"), "Shade integrated peaks", TRUE),
      shiny::checkboxInput(ns("normalise"), "Scale each run to its own maximum (overlays)", FALSE),
      pp_fld("Line width", shiny::numericInput(ns("lw"), NULL, 1.6, min = 0.5, max = 4, step = 0.1)),
      open = FALSE)
  )

  ws_layout(
    nav = nav, toolbar = toolbar,
    plot = plotly::plotlyOutput(ns("plot"), height = "100%"),
    dock_title = shiny::textOutput(ns("dock_title"), inline = TRUE),
    dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_peaks_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_peaks_xlsx"), "Excel", class = "cg-btn")),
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
    view_x      <- shiny::reactiveVal(NULL)
    counter     <- new.env(parent = emptyenv()); counter$n <- 0L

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
    shiny::observeEvent(input$clear, load_example(), ignoreInit = TRUE)
    shiny::observeEvent(input$close_all, { runs(list()); peaks_store(list()); sel_run(NULL); view_x(NULL) }, ignoreInit = TRUE)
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
    shiny::observeEvent(suppressWarnings(plotly::event_data("plotly_relayout", source = src)), {
      e <- plotly::event_data("plotly_relayout", source = src)
      if (!is.null(e[["xaxis.range[0]"]])) view_x(c(e[["xaxis.range[0]"]], e[["xaxis.range[1]"]]))
      else if (isTRUE(e[["xaxis.autorange"]])) view_x(NULL)
    })

    # Editing the selected peak
    output$peak_editor <- shiny::renderUI({
      t <- peak_tab(); r <- sel(); k <- sel_peak()
      if (is.null(t) || !nrow(t) || is.null(r) || k > nrow(t))
        return(shiny::div(class = "hint", "No peaks. Zoom to a region and use “Add peak from zoom”."))
      num_in <- function(field, val) shiny::tags$input(type = "number", step = "0.01", class = "num",
        value = sprintf("%.2f", val), `aria-label` = paste("Peak", k, field),
        onchange = .js_event(ns("peak_edit"), sprintf("{run:'%s', peak:%d, field:'%s', v:this.value}", r$id, k, field)))
      shiny::tagList(
        shiny::div(class = "hint", style = "margin-top:.3rem", sprintf("Peak %d bounds (mL)", k)),
        pp_fld("Start", num_in("start", t$start[k])), pp_fld("End", num_in("end", t$end[k])),
        shiny::div(class = "row-btns", shiny::actionButton(ns("peak_del"), sprintf("Delete peak %d", k), class = "cg-btn")))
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
      id <- sel_run(); r <- sel(); vx <- view_x()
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
      base_layout <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2),
        margin = list(l = 64, r = 20, t = 30, b = 46), uirevision = "akta")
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
      shapes <- list(); ann <- list()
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
        if (!is.null(t) && nrow(t)) for (i in seq_len(nrow(t))) {
          ann[[length(ann) + 1]] <- list(x = t$ve[i], y = (max(t$height[i] + t$b1[i], 0)) * scale, xref = "x", yref = "y",
            text = sprintf("<b>%d</b> %.2f mL", i, t$ve[i]), showarrow = TRUE, arrowhead = 0, arrowwidth = 1,
            arrowcolor = tok$ink3, ax = 0, ay = -22, font = list(size = 11, color = if (i == k) tok$accent else tok$ink),
            bgcolor = tok$surface, bordercolor = if (i == k) tok$accent else tok$line_strong, borderpad = 2)
        }
        fr <- r$data$fractions
        if (isTRUE(input$c_frac) && !is.null(fr) && nrow(fr)) {
          step_lbl <- max(1L, ceiling(nrow(fr) / 32))
          pool <- if (isTRUE(input$pool_sel) && !is.null(t) && nrow(t) && k <= nrow(t)) c(t$start[k], t$end[k]) else NULL
          for (i in seq_len(nrow(fr))) {
            v <- fr$volume[i]
            in_pool <- !is.null(pool) && v < pool[2] && (if (i < nrow(fr)) fr$volume[i + 1] else Inf) > pool[1]
            shapes[[length(shapes) + 1]] <- list(type = "line", x0 = v, x1 = v, y0 = 0, y1 = 0.035, xref = "x", yref = "paper",
              line = list(color = if (in_pool) tok$accent else tok$line_strong, width = 1))
            if (isTRUE(input$frac_labels) && (i %% step_lbl == 1 || step_lbl == 1 || in_pool))
              ann[[length(ann) + 1]] <- list(x = v, y = 0.045, xref = "x", yref = "paper", text = .akta_short_frac(fr$label[i]),
                showarrow = FALSE, textangle = -90, xanchor = "left", yanchor = "bottom",
                font = list(size = 9, color = if (in_pool) tok$accent else tok$ink3, family = "IBM Plex Mono, monospace"))
          }
          groups <- .compile_highlight_groups(list(list(spec = input$hl_spec, colour = input$hl_col %||% "#E9B949")), fr)
          for (g in groups) {
            rects <- .fraction_rects(fr, g$labels)
            if (!is.null(rects)) for (j in seq_len(nrow(rects)))
              shapes[[length(shapes) + 1]] <- list(type = "rect", x0 = rects$xmin[j], x1 = rects$xmax[j], y0 = 0, y1 = 1,
                xref = "x", yref = "paper", fillcolor = g$colour, opacity = 0.22, line = list(width = 0), layer = "below")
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
      lay <- c(base_layout, list(
        xaxis = axis("Volume (mL)", list(domain = c(0, if (both) 0.93 else 1))),
        yaxis = axis(if (norm) "UV 280 nm (% of run maximum)" else "UV 280 nm (mAU)"),
        hovermode = "x unified", dragmode = "zoom", shapes = shapes, annotations = ann,
        legend = list(orientation = "h", x = 0, y = 1.02, yanchor = "bottom", font = list(size = 11, color = tok$ink2),
                      bgcolor = "rgba(0,0,0,0)"),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11))))
      if (show_cond) lay$yaxis2 <- axis("Conductance (mS/cm)", list(overlaying = "y", side = "right", showgrid = FALSE,
        tickfont = list(color = tok$cond, size = 11), title = list(text = "Conductance (mS/cm)", font = list(color = tok$cond, size = 12))))
      if (show_concb) lay$yaxis3 <- axis(r$data$concb_label, list(overlaying = "y", side = "right", showgrid = FALSE,
        range = c(0, 100), anchor = if (both) "free" else "x", position = if (both) 1 else NULL,
        tickfont = list(color = tok$concb, size = 11), title = list(text = paste0(r$data$concb_label, " (%)"),
        font = list(color = tok$concb, size = 12))))
      if (show_cond || show_concb) lay$margin$r <- if (both) 110 else 64
      p <- do.call(plotly::layout, c(list(p), lay))
      p <- plotly::config(p, displaylogo = FALSE, scrollZoom = FALSE,
        modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "autoScale2d", "hoverCompareCartesian", "hoverClosestCartesian"))
      p <- plotly::event_register(p, "plotly_click"); plotly::event_register(p, "plotly_relayout")
    })

    # ---- Peak table -----------------------------------------------------------------------
    output$dock_title <- shiny::renderText({ r <- sel(); if (is.null(r)) "Peak table" else paste("Peak table ·", r$name) })
    output$dock_sub <- shiny::renderText({
      t <- peak_tab(); if (is.null(t)) return("")
      sprintf("%d peak%s · Ve = %s · baseline: %s", nrow(t), if (nrow(t) == 1) "" else "s",
              if (identical(input$ve_mode, "centroid")) "UV-weighted centroid" else "peak maximum",
              switch(input$baseline %||% "start", start = "run start", zero = "zero", line = "line under each peak"))
    })
    output$peaks <- reactable::renderReactable({
      t <- peak_tab()
      if (is.null(t) || !nrow(t)) t <- data.frame(peak = integer(0), ve = numeric(0), start = numeric(0), end = numeric(0),
        height = numeric(0), area = numeric(0), pct = numeric(0), kav = numeric(0), mw = numeric(0), pool = character(0), note = character(0))
      df <- t[, c("peak", "ve", "start", "end", "height", "area", "pct", "kav", "mw", "pool", "note")]
      num <- function(name, d, w = 70) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num",
        cell = function(v) cg_fmt(v, d))
      reactable::reactable(df, selection = "single", onClick = "select", defaultSelected = if (nrow(df)) min(shiny::isolate(sel_peak()), nrow(df)),
        compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE,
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
        shiny::span(sprintf("Calibration: Vo %.2f / Vt %.2f mL", cal$vo, cal$vt)),
        shiny::span("Chromatography · v2 preview"))
    })

    # ---- Exports ------------------------------------------------------------------------------
    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export chromatogram")))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(
      filename = function() ts_filename("AKTA_chromatogram", input$exp_fmt %||% "tiff"),
      content = function(file) {
        rs <- Filter(function(x) isTRUE(x$visible), runs())
        if (!length(rs)) stop("No visible runs to export.")
        xr <- if (identical(input$exp_range, "view") && !is.null(view_x())) sort(view_x()) else NULL
        g <- .akta_figure(rs, sel(), peak_tab(), sel_peak(), input, calib(), xr, as.numeric(input$exp_pt %||% 8))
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
.akta_figure <- function(vis, r, t, k, input, cal, xr, pt) {
  tok <- cg_tokens(FALSE); norm <- isTRUE(input$normalise); lw <- (input$lw %||% 1.6) * 0.35
  col_of <- function(x) if (!is.null(x$colour) && !is.na(x$colour) && nzchar(x$colour)) x$colour
                        else tok$data[((x$col_idx - 1L) %% length(tok$data)) + 1L]
  uv <- do.call(rbind, lapply(vis, function(x) {
    d <- x$data$uv280; y <- if (norm) 100 * d$y / max(d$y) else d$y
    data.frame(v = d$v, y = y, run = x$name)
  }))
  uv$run <- factor(uv$run, levels = vapply(vis, `[[`, "", "name"))
  cols <- stats::setNames(vapply(vis, col_of, ""), vapply(vis, `[[`, "", "name"))
  yl <- range(uv$y, na.rm = TRUE); ys <- diff(yl)
  g <- ggplot2::ggplot()
  prim <- !is.null(r) && isTRUE(r$visible)
  scale <- if (prim && norm) 100 / max(r$data$uv280$y) else 1
  fr <- if (prim) r$data$fractions else NULL
  if (prim && isTRUE(input$c_frac) && !is.null(fr) && nrow(fr)) {
    groups <- .compile_highlight_groups(list(list(spec = input$hl_spec, colour = input$hl_col %||% "#E9B949")), fr)
    for (grp in groups) { rects <- .fraction_rects(fr, grp$labels)
      if (!is.null(rects)) g <- g + ggplot2::annotate("rect", xmin = rects$xmin, xmax = rects$xmax, ymin = -Inf, ymax = Inf,
        fill = grp$colour, alpha = 0.25) }
  }
  if (prim && isTRUE(input$shade) && !is.null(t) && nrow(t)) for (i in seq_len(nrow(t))) {
    d <- r$data$uv280; seg <- d[d$v >= t$start[i] & d$v <= t$end[i], , drop = FALSE]
    if (nrow(seg) < 2) next
    base <- seq(t$b1[i], t$b2[i], length.out = nrow(seg))
    g <- g + ggplot2::geom_ribbon(data = data.frame(v = seg$v, lo = base * scale, hi = seg$y * scale),
      ggplot2::aes(x = v, ymin = lo, ymax = hi), fill = "grey55", alpha = if (i == k) 0.45 else 0.25)
  }
  if (isTRUE(input$show_vovt)) g <- g +
    ggplot2::geom_vline(xintercept = c(cal$vo, cal$vt), linetype = "22", linewidth = 0.3, colour = "grey40") +
    ggplot2::annotate("text", x = c(cal$vo, cal$vt), y = yl[2], label = c("Vo", "Vt"), hjust = 1.2, vjust = 1,
                      size = pt / ggplot2::.pt * 0.9, colour = "grey30")
  g <- g + ggplot2::geom_line(data = uv, ggplot2::aes(x = v, y = y, colour = run), linewidth = lw) +
    ggplot2::scale_colour_manual(values = cols)
  if (prim && isTRUE(input$c_uv260) && !is.null(r$data$uv260)) g <- g +
    ggplot2::geom_line(data = data.frame(v = r$data$uv260$v, y = r$data$uv260$y * scale), ggplot2::aes(x = v, y = y),
                       linetype = "13", linewidth = lw * 0.8, colour = tok$uv260)
  sec <- ggplot2::waiver()
  if (prim && isTRUE(input$c_cond) && !is.null(r$data$cond)) {
    cd <- r$data$cond; cr <- range(cd$y); cr <- if (diff(cr) == 0) cr + c(-1, 1) else cr
    f <- function(y) (y - cr[1]) / diff(cr) * ys + yl[1]
    g <- g + ggplot2::geom_line(data = data.frame(v = cd$v, y = f(cd$y)), ggplot2::aes(x = v, y = y),
                                linewidth = lw * 0.8, colour = tok$cond)
    sec <- ggplot2::sec_axis(~ (. - yl[1]) / ys * diff(cr) + cr[1], name = "Conductance (mS/cm)")
  }
  if (prim && isTRUE(input$c_concb) && !is.null(r$data$concb)) {
    cb <- r$data$concb
    g <- g + ggplot2::geom_line(data = data.frame(v = cb$v, y = cb$y / 100 * ys + yl[1]), ggplot2::aes(x = v, y = y),
                                linetype = "42", linewidth = lw * 0.8, colour = tok$concb)
  }
  if (prim && !is.null(t) && nrow(t)) g <- g +
    ggplot2::annotate("text", x = t$ve, y = (t$height + t$b1) * scale, label = t$peak, vjust = -0.6,
                      size = pt / ggplot2::.pt, fontface = "bold")
  if (prim && isTRUE(input$c_frac) && !is.null(fr) && nrow(fr)) {
    tick <- 0.025 * ys
    g <- g + ggplot2::annotate("segment", x = fr$volume, xend = fr$volume, y = yl[1] - tick, yend = yl[1],
                               linewidth = 0.25, colour = "grey30")
    if (isTRUE(input$frac_labels)) {
      stp <- max(1L, ceiling(nrow(fr) / 24)); keep <- seq(1, nrow(fr), by = stp)
      g <- g + ggplot2::annotate("text", x = fr$volume[keep], y = yl[1] - tick * 1.4, label = .akta_short_frac(fr$label[keep]),
                                 angle = 90, hjust = 1, vjust = -0.2, size = pt / ggplot2::.pt * 0.75, colour = "grey25")
    }
  }
  g + ggplot2::scale_y_continuous(sec.axis = sec, expand = ggplot2::expansion(mult = c(0.12, 0.08))) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::coord_cartesian(xlim = xr, clip = "off") +
    ggplot2::labs(x = "Volume (mL)", y = if (norm) "UV 280 nm (% of run maximum)" else "UV 280 nm (mAU)") +
    theme_cg_figure(pt) + ggplot2::theme(legend.position = if (length(vis) > 1) "top" else "none")
}
