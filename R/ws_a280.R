################################################################################
#  ws_a280.R  --  Protein quantification: A280 from UV-Vis spectra (redesign)
################################################################################
#
#  Reads a DS-11 / NanoDrop CSV export: metadata columns, then one column per
#  wavelength. Two kinds of export are recognised:
#    protein A280   A280, 260/280, E1%, Concentration; usually 220-350 nm
#    UV-Vis scan    absorbances at chosen wavelengths in "nm 1" / "Abs 1" ...
#                   pairs, no E1% or concentration; e.g. 220-750 nm
#  The whole range in the file is plotted unless a range is typed. The key
#  wavelengths are the ones the file quotes (the nm columns, or 280 and 260).
#  Spectra are overlaid; each sample's concentration is
#
#      Conc (mg/mL) = A280 × 100 / (E1% × pathlength in mm)
#
#  with E1% and pathlength editable per sample (e.g. a ProtParam value), and
#  the instrument's own concentration shown as a cross-check.
#
#  Lives inside the Protein quantification workspace (R/ws_quant.R).
#
################################################################################

# ---- Reading the file ------------------------------------------------------------
# DS-11 CSV -> list(meta, wl, abs (samples x wavelengths), keys, kind,
# instrument). Wavelength columns are those headed by a bare number. `keys`:
# the absorbances the file quotes (row, wl, abs).
.a280_read_file <- function(path) {
  raw <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  cn <- names(raw)
  wl_cols <- cn[grepl("^[0-9]+$", cn)]
  if (!length(wl_cols)) stop("No wavelength columns (expected headers like 220, 221, …).")
  if (!nrow(raw)) stop("The file has no samples.")
  ab <- as.matrix(raw[, wl_cols, drop = FALSE]); storage.mode(ab) <- "double"
  label <- if ("Sample Name" %in% cn) trimws(as.character(raw[["Sample Name"]])) else rep("", nrow(raw))
  label[is.na(label) | !nzchar(label)] <- paste("Sample", which(is.na(label) | !nzchar(label)))
  if (anyDuplicated(label)) label <- make.unique(label, sep = " ")
  num <- function(col) if (col %in% cn) suppressWarnings(as.numeric(raw[[col]])) else rep(NA_real_, nrow(raw))
  chr <- function(col) if (col %in% cn) trimws(as.character(raw[[col]])) else rep("", nrow(raw))
  pl <- num("Pathlength (mm)"); pl[!is.finite(pl) | pl <= 0] <- 10
  meta <- data.frame(label = label, number = if ("Sample Number" %in% cn) as.character(raw[["Sample Number"]]) else as.character(seq_len(nrow(raw))),
                     a280 = num("A280"), e1 = num("E1%"), path = pl, ratio = num("260/280"), reported = num("Concentration"),
                     alert = chr("260/280 Alert"), when = chr("Date/Time"), stringsAsFactors = FALSE)
  meta$alert[is.na(meta$alert)] <- ""
  d <- list(meta = meta, wl = as.numeric(wl_cols), abs = ab)
  # Quoted absorbances: "nm N" / "Abs N" pairs in a UV-Vis scan. An A280 export
  # has no such pairs; it quotes A280 and, through 260/280, A260.
  k <- intersect(as.integer(sub("nm ", "", grep("^nm [0-9]+$", cn, value = TRUE))),
                 as.integer(sub("Abs ", "", grep("^Abs [0-9]+$", cn, value = TRUE))))
  saved <- do.call(rbind, lapply(seq_len(nrow(raw)), function(r) do.call(rbind, lapply(k, function(j) {
    w <- suppressWarnings(as.numeric(raw[[paste0("nm ", j)]][r])); a <- suppressWarnings(as.numeric(raw[[paste0("Abs ", j)]][r]))
    if (is.finite(w) && is.finite(a)) data.frame(row = r, wl = w, abs = a) else NULL
  }))))
  keys <- do.call(rbind, lapply(seq_len(nrow(raw)), function(r) {
    x <- if (is.null(saved)) NULL else saved[saved$row == r, , drop = FALSE]
    if (is.null(x) || !nrow(x)) x <- data.frame(row = r, wl = c(280, 260), abs = .a280_abs_at(d, r, c(280, 260)))
    x <- x[is.finite(x$abs) & !duplicated(x$wl), , drop = FALSE]
    x[order(x$wl), , drop = FALSE]
  }))
  # A scan has no A280 or 260/280 column: take them from its readings.
  at <- function(r, w) { v <- keys$abs[keys$row == r & keys$wl == w]; if (length(v)) v[1] else .a280_abs_at(d, r, w) }
  for (r in seq_len(nrow(meta))) {
    if (!is.finite(meta$a280[r])) meta$a280[r] <- at(r, 280)
    if (!is.finite(meta$ratio[r]) && is.finite(meta$a280[r]) && meta$a280[r] > 0) meta$ratio[r] <- at(r, 260) / meta$a280[r]
  }
  inst <- unique(chr("Instrument")); inst <- inst[nzchar(inst)]
  d$meta <- meta; d$keys <- keys; d$kind <- if (is.null(saved)) "a280" else "scan"
  d$instrument <- if (!length(inst)) "" else {
    x <- strsplit(inst[1], ":", fixed = TRUE)[[1]]             # "S-03287:DS11:v5.1.1:..." -> "DS11 S-03287"
    if (length(x) > 2) paste(x[2], x[1]) else inst[1]
  }
  d
}

# Absorbance of sample `row` at any wavelengths, read off its spectrum (NA
# outside it).
.a280_abs_at <- function(d, row, wl) {
  y <- d$abs[row, ]; ok <- is.finite(y)
  if (sum(ok) < 2) return(rep(NA_real_, length(wl)))
  stats::approx(d$wl[ok], y[ok], xout = wl, rule = 1)$y
}
# The wavelengths over which any of these samples has data.
.a280_extent <- function(d, rows = seq_len(nrow(d$abs))) {
  ok <- colSums(is.finite(d$abs[rows, , drop = FALSE])) > 0
  if (any(ok)) range(d$wl[ok]) else range(d$wl)
}
# "280, 494" -> c(280, 494)
.a280_parse_wl <- function(x) {
  v <- suppressWarnings(as.numeric(unlist(strsplit(gsub("nm", "", x %||% "", ignore.case = TRUE), "[,; ]+"))))
  sort(unique(v[is.finite(v)]))
}

# Conc (mg/mL) from A280, E1% (absorbance of 10 mg/mL over 10 mm) and pathlength.
.a280_conc <- function(a280, e1, path) ifelse(is.finite(a280) & is.finite(e1) & is.finite(path) & e1 > 0 & path > 0,
                                              a280 * 100 / (e1 * path), NA_real_)

.a280_example_path <- function() {
  base <- if (exists("app_dir", envir = globalenv())) get("app_dir", envir = globalenv()) else getwd()
  p <- unique(c(file.path(base, "inst", "examples", "uvvis_a280_example.csv"), file.path("inst", "examples", "uvvis_a280_example.csv")))
  p <- p[file.exists(p)][1]
  if (is.na(p)) NULL else p
}

# Y-axis title: "10 mm Absorbance" when the shown samples share a pathlength.
.a280_y_title <- function(paths) {
  pl <- unique(paths[is.finite(paths)])
  if (length(pl) == 1) sprintf("%g mm Absorbance", pl) else "Absorbance"
}

# Values beside a single spectrum (the figure layout the group uses).
A280_PANEL <- list(head = "#1F5D8C", label = "#B7DBEE", border = "#1F5D8C")
# `k`: the sample's key absorbances (wl, abs). Wavelengths beyond the usual
# 260 and 280 are listed too; E1% and concentration are
# left out when a scan has no E1%.
.a280_panel_rows <- function(r, k = NULL) {
  f <- function(v, d = 2) if (is.finite(v)) sprintf("%.*f", d, v) else "—"
  rows <- if (!is.null(k) && any(!(k$wl %in% c(260, 280)))) {
    if (!any(k$wl == 280)) k <- rbind(k, data.frame(wl = 280, abs = r$a280))
    k <- k[order(k$wl), , drop = FALSE]
    lapply(seq_len(nrow(k)), function(i) c(sprintf("A%g", k$wl[i]), f(k$abs[i])))
  } else list(c("A280", f(r$a280)))
  if (is.finite(r$e1) || length(rows) == 1) rows <- c(rows, list(c("E1%", f(r$e1)), c("Conc.\n(mg/mL)", f(r$conc))))
  rows <- c(rows, list(c("260/280", f(r$ratio))))
  if (is.finite(r$um)) rows <- c(rows, list(c("Conc.\n(µM)", f(r$um, 1))))
  rows
}

# ---- Key-absorbance labels ----------------------------------------------------------------
# Where to put a label box for each point so it stays inside the panel and off
# the spectra, the points and the other labels. Used with pixels on screen and
# millimetres in figures. px, py: points from the bottom-left corner; bw, bh:
# box size; W, H: panel size; cv: the spectra as a list of (x, y) in the same
# units. Returns each box centre's offset from its point.
.a280_place_labels <- function(px, py, bw, bh, W, H, cv, gap) {
  n <- length(px); if (!n) return(data.frame(dx = numeric(0), dy = numeric(0)))
  seg <- do.call(rbind, lapply(cv, function(c) {
    x <- seq(min(c$x), max(c$x), length.out = 700); y <- stats::approx(c$x, c$y, x)$y
    data.frame(x = (x[-1] + x[-700]) / 2, w = x[2] - x[1], lo = pmin(y[-1], y[-700]), hi = pmax(y[-1], y[-700]))
  }))
  seg$lo <- pmax(seg$lo, 0); seg$hi <- pmin(seg$hi, H)
  # Straight up first, then up-right and round, at growing distances.
  ang <- c(45, 70, 90, 110, 135, 20, 0, 160, 180, -20, -45, -90, -135, -160) * pi / 180
  cand <- expand.grid(a = seq_along(ang), r = c(1, 1.8, 3, 4.6, 6.5, 9))
  cand$dx <- cos(ang[cand$a]) * (bw / 2 + gap * cand$r); cand$dy <- sin(ang[cand$a]) * (bh / 2 + gap * cand$r)
  cand$base <- cand$r * 4 + cand$a * 0.8
  out <- data.frame(dx = rep(0, n), dy = rep(0, n)); bx <- by <- numeric(0)
  for (i in order(px, -py)) {
    cost <- vapply(seq_len(nrow(cand)), function(j) {
      cx <- px[i] + cand$dx[j]; cy <- py[i] + cand$dy[j]
      x0 <- cx - bw / 2; x1 <- cx + bw / 2; y0 <- cy - bh / 2; y1 <- cy + bh / 2
      off <- max(0, -x0) + max(0, x1 - W) + max(0, -y0) + max(0, y1 - H)
      ov <- if (length(bx)) sum(pmax(0, bw - abs(bx - cx)) * pmax(0, bh - abs(by - cy))) / (bw * bh) else 0
      q <- seg[seg$x >= x0 & seg$x <= x1 & seg$hi >= y0 & seg$lo <= y1, , drop = FALSE]
      hit <- sum(q$w + pmin(q$hi, y1) - pmax(q$lo, y0)) / bw
      pts <- sum(px > x0 - gap / 2 & px < x1 + gap / 2 & py > y0 - gap / 2 & py < y1 + gap / 2)
      cand$base[j] + 1000 * (off > 0) + 50 * off / bw + 500 * ov + 120 * hit + 90 * pts
    }, 0)
    j <- which.min(cost); out$dx[i] <- cand$dx[j]; out$dy[i] <- cand$dy[j]
    bx <- c(bx, px[i] + cand$dx[j]); by <- c(by, py[i] + cand$dy[j])
  }
  out
}
# UV range for a set of spectra, with a little room above and below.
.a280_yrange <- function(y) {
  y <- y[is.finite(y)]; if (!length(y)) return(c(0, 1))
  r <- range(y); if (diff(r) <= 0) r <- r + c(-0.5, 0.5)
  r + c(-0.03, 0.08) * diff(r)
}


# ==== UI ===============================================================================
a280_ws_ui <- function(id, method_switch = NULL) {
  ns <- shiny::NS(id)
  nav <- shiny::tagList(
    shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")),
    shiny::div(class = "nv-head", shiny::span("Samples"), shiny::span(shiny::textOutput(ns("n_samples"), inline = TRUE))),
    shiny::uiOutput(ns("sample_list")),
    shiny::div(class = "nv-open",
      shiny::fileInput(ns("file"), NULL, accept = ".csv", buttonLabel = "Open…", placeholder = "DS-11 / NanoDrop CSV")),
    shiny::div(class = "nv-links",
      shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example"),
      shiny::tags$a(onclick = .js_event(ns("close_all"), "Math.random()"), "Close")),
    shiny::div(class = "nv-note", "Tick samples to overlay their spectra; click one to see and edit its values. Opening a file replaces the one open.")
  )

  toolbar <- shiny::tagList(
    method_switch,
    shiny::span(class = "t", "Spectrum"),
    shiny::span(class = "hint", "Hover for absorbance · drag to zoom · double-click to reset"),
    shiny::div(class = "r",
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
      shiny::downloadButton(ns("dl_spectra"), "Spectra CSV", class = "cg-btn"))
  )

  props <- shiny::tagList(
    pp_group("Selected sample", shiny::uiOutput(ns("sample_editor"))),
    pp_group("Spectrum",
      pp_fld("Range (nm)", .akta_range_inputs(ns("wl_min"), ns("wl_max"), "start", "end", "Wavelength")),
      shiny::div(class = "hint", shiny::textOutput(ns("range_note"), inline = TRUE)),
      shiny::checkboxInput(ns("show_keys"), "Label key absorbances", FALSE),
      pp_fld("At (nm)", shiny::textInput(ns("key_wl"), NULL, "", placeholder = "from the file", width = "130px")),
      shiny::div(class = "hint", shiny::textOutput(ns("key_note"), inline = TRUE)),
      shiny::checkboxInput(ns("mark_260_280"), "Mark 260 and 280 nm", TRUE),
      pp_fld("Line width", shiny::numericInput(ns("lw"), NULL, 1.6, min = 0.5, max = 4, step = 0.1))),
    pp_group("Figure",
      shiny::checkboxInput(ns("panel"), "Values panel beside the spectrum", TRUE),
      shiny::div(class = "hint", style = "margin-top:-.2rem", "Shown when one sample is ticked."),
      pp_fld("Title", shiny::textInput(ns("title"), NULL, "", placeholder = "e.g. Post-purification", width = "150px")),
      shiny::checkboxInput(ns("show_title"), "Show the title", FALSE),
      shiny::div(class = "hint", "Exported figures show the same as the screen."))
  )

  ws_layout(
    nav = nav, toolbar = toolbar,
    plot = shiny::div(class = "a280-area",
      plotly::plotlyOutput(ns("plot"), height = "100%"),
      shiny::uiOutput(ns("values_panel"))),
    dock_title = "Concentrations",
    dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(
      shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"),
      cg_table_button(ns)),
    dock = reactable::reactableOutput(ns("results_tbl")),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server ===========================================================================
a280_ws_server <- function(id, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    spec <- shiny::reactiveVal(NULL)       # .a280_read_file() + name, file, example
    smp  <- shiny::reactiveVal(list())     # id -> list(id, row, name, visible, colour, col_idx, e1, path, mw)
    sel  <- shiny::reactiveVal(NULL)
    win  <- shiny::reactiveVal(c(NA_real_, NA_real_))   # typed range; NA = the file's own

    smp_colour <- function(s, tok) if (!is.na(s$colour) && nzchar(s$colour)) s$colour
                                   else tok$data[((s$col_idx - 1L) %% length(tok$data)) + 1L]

    # ---- Opening a file ------------------------------------------------------------
    open_file <- function(path, name, example = FALSE) {
      d <- tryCatch(.a280_read_file(path), error = function(e) e)
      if (inherits(d, "error")) {
        shiny::showNotification(paste0("Couldn't open ", name, ": ", conditionMessage(d)), type = "error", duration = 10)
        return(invisible(FALSE))
      }
      d$name <- tools::file_path_sans_ext(name); d$file <- name; d$example <- example
      m <- d$meta
      s <- lapply(seq_len(nrow(m)), function(i) list(id = paste0("u", i), row = i, name = m$label[i], visible = i == 1,
        colour = NA_character_, col_idx = i, e1 = NA_real_, path = NA_real_, mw = NA_real_))
      names(s) <- vapply(s, `[[`, "", "id")
      spec(d); smp(s); sel(names(s)[1])
      # A new file starts at its own full range and its own key wavelengths.
      win(c(NA_real_, NA_real_))
      shiny::updateNumericInput(session, "wl_min", value = ""); shiny::updateNumericInput(session, "wl_max", value = "")
      shiny::updateTextInput(session, "key_wl", value = "")
      invisible(TRUE)
    }
    load_example <- function() {
      p <- .a280_example_path()
      if (is.null(p)) { shiny::showNotification("The example file is missing from inst/examples.", type = "error"); return() }
      open_file(p, "uvvis_a280_example.csv", example = TRUE)
    }
    shiny::observeEvent(input$file, open_file(input$file$datapath[1], input$file$name[1]), ignoreInit = TRUE)
    shiny::observeEvent(input$load_example, load_example(), ignoreInit = TRUE)
    shiny::observeEvent(input$close_all, { spec(NULL); smp(list()); sel(NULL) }, ignoreInit = TRUE)
    shiny::observeEvent(input$clear, {
      shiny::updateTextInput(session, "title", value = "")
      shiny::updateCheckboxInput(session, "show_keys", value = FALSE)
      load_example()
    }, ignoreInit = TRUE)
    first <- shiny::observe({ first$destroy(); tryCatch(load_example(), error = function(e)
      message("[A280] example load failed: ", conditionMessage(e))) })

    # ---- Values per sample ------------------------------------------------------------
    results <- shiny::reactive({
      d <- spec(); s <- smp(); if (is.null(d) || !length(s)) return(NULL)
      m <- d$meta
      do.call(rbind, lapply(s, function(x) {
        i <- x$row
        e1 <- if (is.finite(x$e1)) x$e1 else m$e1[i]; path <- if (is.finite(x$path)) x$path else m$path[i]
        conc <- .a280_conc(m$a280[i], e1, path)
        own <- !is.finite(x$e1) && !is.finite(x$path)
        differs <- own && is.finite(m$reported[i]) && is.finite(conc) && m$reported[i] > 0 &&
          abs(conc - m$reported[i]) > max(0.02 * m$reported[i], 0.005)
        notes <- c(if (!is.finite(e1)) if (d$kind == "scan") "No E1% in a scan: enter one for a concentration" else "No E1%: enter one",
                   if (differs) "Differs from the instrument: is A280 already per 10 mm?",
                   if (!own && is.finite(m$e1[i])) "E1% or pathlength changed",
                   if (nzchar(m$alert[i]) && !identical(toupper(m$alert[i]), "OK")) paste("Instrument alert:", m$alert[i]))
        data.frame(id = x$id, name = x$name, a280 = m$a280[i], ratio = m$ratio[i], e1 = e1, e1_file = m$e1[i], path = path,
                   conc = conc, reported = m$reported[i], mw = x$mw,
                   um = if (is.finite(x$mw) && x$mw > 0) conc / x$mw * 1000 else NA_real_,
                   note = paste(notes, collapse = "; "), stringsAsFactors = FALSE)
      }))
    })
    shiny::observeEvent(list(input$wl_min, input$wl_max), {
      n <- function(v) { v <- suppressWarnings(as.numeric(v)); if (length(v) == 1 && is.finite(v)) v else NA_real_ }
      w <- c(n(input$wl_min), n(input$wl_max)); if (!identical(w, win())) win(w)
    }, ignoreInit = TRUE)
    # The range plotted: what the ticked samples cover, unless one is typed.
    full_range <- shiny::reactive({
      d <- spec(); if (is.null(d)) return(c(220, 350))
      rows <- vapply(Filter(function(x) isTRUE(x$visible), smp()), `[[`, 0L, "row")
      .a280_extent(d, if (length(rows)) rows else seq_len(nrow(d$abs)))
    })
    wl_window <- shiny::reactive({
      full <- full_range(); w <- win()
      lo <- if (is.finite(w[1])) max(w[1], full[1]) else full[1]; hi <- if (is.finite(w[2])) min(w[2], full[2]) else full[2]
      if (hi <= lo) full else c(lo, hi)
    })
    output$range_note <- shiny::renderText({
      d <- spec(); if (is.null(d)) return("")
      f <- full_range(); sprintf("Blank shows all the data: %g–%g nm in this file.", f[1], f[2])
    })
    # Key absorbances: at the file's own wavelengths, or the ones typed.
    keys <- shiny::reactive({
      d <- spec(); if (is.null(d)) return(NULL)
      typed <- .a280_parse_wl(input$key_wl); if (!length(typed)) return(d$keys)
      k <- do.call(rbind, lapply(seq_len(nrow(d$abs)), function(r) data.frame(row = r, wl = typed, abs = .a280_abs_at(d, r, typed))))
      k <- k[is.finite(k$abs), , drop = FALSE]
      if (nrow(k)) k else d$keys
    })
    output$key_note <- shiny::renderText({
      d <- spec(); if (is.null(d)) return("")
      own <- paste(sort(unique(d$keys$wl)), collapse = ", ")
      typed <- .a280_parse_wl(input$key_wl); f <- .a280_extent(d); off <- typed[typed < f[1] | typed > f[2]]
      paste0(if (d$kind == "scan") sprintf("This file quotes %s nm.", own)
             else sprintf("This A280 file quotes %s nm (from A280 and 260/280).", own),
             if (length(off)) sprintf(" Outside the spectrum: %s.", paste(off, collapse = ", ")) else " Type others to read them off the spectrum.")
    })
    visible_ids <- shiny::reactive(names(Filter(function(x) isTRUE(x$visible), smp())))

    # ---- Navigator ------------------------------------------------------------------------
    output$n_samples <- shiny::renderText(length(smp()))
    output$sample_list <- shiny::renderUI({
      s <- smp(); d <- spec(); tok <- cg_tokens(dark()); r <- results()
      if (!length(s)) return(shiny::div(class = "nv-note", "No samples open."))
      shiny::tagList(lapply(s, function(x) {
        conc <- r$conc[match(x$id, r$id)]
        shiny::div(class = paste("nv-row", if (identical(x$id, sel())) "sel"),
          onclick = .js_event(ns("pick"), sprintf("'%s'", x$id)), title = d$meta$label[x$row],
          shiny::tags$input(type = "checkbox", checked = if (isTRUE(x$visible)) NA else NULL,
            `aria-label` = paste("Show", x$name), onclick = "event.stopPropagation()",
            onchange = .js_event(ns("vis"), sprintf("{id:'%s', on:this.checked}", x$id))),
          shiny::span(class = "sw", style = sprintf("background:%s", smp_colour(x, tok))),
          shiny::span(class = "nm", x$name),
          if (isTRUE(d$example)) shiny::span(class = "tag-example", "EXAMPLE")
          else shiny::span(class = "mt", if (is.finite(conc)) sprintf("%.3f mg/mL", conc) else "—"))
      }))
    })
    shiny::observeEvent(input$pick, if (input$pick %in% names(smp())) sel(input$pick))
    shiny::observeEvent(input$vis, {
      s <- smp(); e <- input$vis
      if (!is.null(s[[e$id]])) { s[[e$id]]$visible <- isTRUE(e$on); smp(s) }
    })

    # ---- Selected sample ------------------------------------------------------------------------
    output$sample_editor <- shiny::renderUI({
      s <- smp(); x <- s[[sel() %||% ""]]; d <- spec(); tok <- cg_tokens(dark())
      if (is.null(x)) return(shiny::div(class = "hint", "Select a sample in the navigator or the table."))
      m <- d$meta[x$row, ]
      send <- function(field) .js_event(ns("edit"), sprintf("{id:'%s', field:'%s', v:this.value}", x$id, field))
      numbox <- function(field, val, ph, label) shiny::tags$input(type = "number", step = "any", min = "0", class = "num",
        value = if (is.finite(val)) val else NULL, placeholder = ph, `aria-label` = label, onchange = send(field))
      shiny::tagList(
        pp_fld("Name", shiny::tags$input(type = "text", value = x$name, `aria-label` = "Sample name", style = "width:150px",
                                         onchange = send("name"))),
        pp_fld("Colour", shiny::tags$input(type = "color", value = smp_colour(x, tok), `aria-label` = "Line colour",
                                           onchange = send("colour"))),
        pp_fld("E1%", numbox("e1", x$e1, if (is.finite(m$e1)) sprintf("%g", m$e1) else "—", "E1 percent")),
        pp_fld("Pathlength (mm)", numbox("path", x$path, sprintf("%g", m$path), "Pathlength in mm")),
        pp_fld("MW (kDa)", numbox("mw", x$mw, "optional", "Molecular weight in kDa")),
        shiny::div(class = "hint", "Blank E1% and pathlength use the file's values (shown faint). MW gives the molar concentration."),
        if (is.finite(x$e1) || is.finite(x$path))
          shiny::div(class = "row-btns", shiny::actionButton(ns("use_file"), "Use the file's E1% and pathlength", class = "cg-btn")))
    })
    shiny::observeEvent(input$edit, {
      e <- input$edit; s <- smp(); x <- s[[e$id]]; if (is.null(x)) return()
      v <- e$v %||% ""
      if (e$field == "name") { if (nzchar(trimws(v))) x$name <- trimws(v) }
      else if (e$field == "colour") x$colour <- v
      else {
        n <- suppressWarnings(as.numeric(v))
        if (!nzchar(trimws(v))) n <- NA_real_
        else if (!is.finite(n) || n <= 0) { shiny::showNotification("Enter a number above 0, or leave it blank.", type = "warning"); return() }
        x[[e$field]] <- n
      }
      s[[e$id]] <- x; smp(s)
    })
    shiny::observeEvent(input$use_file, {
      s <- smp(); id <- sel(); if (is.null(s[[id %||% ""]])) return()
      s[[id]]$e1 <- NA_real_; s[[id]]$path <- NA_real_; smp(s)
    })

    # ---- Plot -------------------------------------------------------------------------------------
    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); d <- spec()
      base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2),
        margin = list(l = 64, r = 20, t = 24, b = 50))
      ids <- visible_ids(); s <- smp()
      if (is.null(d) || !length(ids)) {
        pl <- plotly::plot_ly(type = "scatter", mode = "lines")
        return(do.call(plotly::layout, c(list(pl), base, list(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
          annotations = list(list(text = if (is.null(d)) "No file open. Use Open… or Load example in the navigator."
                                         else "Tick a sample in the navigator to show its spectrum.",
            showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      }
      w <- wl_window(); keep <- d$wl >= w[1] & d$wl <= w[2]; lw <- input$lw %||% 1.6
      pl <- plotly::plot_ly()
      ys <- numeric(0)
      for (id in ids) {
        x <- s[[id]]; y <- d$abs[x$row, keep]; ys <- c(ys, y)
        pl <- plotly::add_trace(pl, x = d$wl[keep], y = y, type = "scatter", mode = "lines", name = x$name,
          line = list(color = smp_colour(x, tok), width = lw, simplify = FALSE),
          hovertemplate = paste0("%{y:.3f}<extra>", x$name, "</extra>"))
      }
      shapes <- list(); ann <- list()
      if (isTRUE(input$mark_260_280)) for (m in c(260, 280)) if (m >= w[1] && m <= w[2]) {
        shapes[[length(shapes) + 1]] <- list(type = "line", x0 = m, x1 = m, y0 = 0, y1 = 1, xref = "x", yref = "paper",
          layer = "below", line = list(color = tok$line_strong, width = 1, dash = "dot"))
        ann[[length(ann) + 1]] <- list(x = m, y = 1, xref = "x", yref = "paper", text = sprintf("%d", m), showarrow = FALSE,
          xanchor = if (diff(w) < 250) "center" else if (m == 260) "right" else "left",
          yanchor = "bottom", font = list(size = 10, color = tok$ink3, family = "IBM Plex Mono, monospace"))
      }
      yr <- .a280_yrange(ys)
      if (isTRUE(input$show_keys)) {
        rows <- vapply(ids, function(id) s[[id]]$row, 0L)
        kp <- keys(); kp <- kp[kp$row %in% rows & kp$wl >= w[1] & kp$wl <= w[2], , drop = FALSE]
        if (nrow(kp)) {
          # Panel size in px: the plot less its margins (set in `base`).
          size <- function(x, dflt) session$clientData[[paste0("output_", ns("plot"), "_", x)]] %||% dflt
          W <- max(150, size("width", 700) - 84); H <- max(100, size("height", 360) - 74)
          X <- function(v) (v - w[1]) / diff(w) * W; Y <- function(v) (v - yr[1]) / diff(yr) * H
          off <- .a280_place_labels(X(kp$wl), Y(kp$abs), 58, 30, W, H,
            lapply(rows, function(r) list(x = X(d$wl[keep]), y = Y(d$abs[r, keep]))), 9)
          col <- vapply(kp$row, function(r) smp_colour(s[[ids[match(r, rows)]]], tok), "")
          pl <- plotly::add_trace(pl, x = kp$wl, y = kp$abs, type = "scatter", mode = "markers", showlegend = FALSE,
            marker = list(size = 8, color = col), hoverinfo = "skip")
          for (j in seq_len(nrow(kp))) ann[[length(ann) + 1]] <- list(x = kp$wl[j], y = kp$abs[j], xref = "x", yref = "y",
            text = sprintf("<b>%g nm<br>A=%.3f</b>", kp$wl[j], kp$abs[j]), showarrow = TRUE, arrowhead = 0, arrowwidth = 1,
            arrowcolor = tok$ink3, ax = off$dx[j], ay = -off$dy[j], xanchor = "center", yanchor = "middle",
            font = list(size = 11, color = col[j]), bgcolor = .cg_alpha(tok$surface, 0.8), borderpad = 1)
        }
      }
      axis <- function(title, extra = list()) c(list(title = list(text = title, font = list(color = tok$ink2, size = 12)),
        gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, showline = TRUE, ticks = "outside",
        tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11)), extra)
      paths <- d$meta$path[vapply(ids, function(id) s[[id]]$row, 0L)]
      ttl <- trimws(input$title %||% "")
      pl <- do.call(plotly::layout, c(list(pl), base, list(
        xaxis = axis("Wavelength (nm)", list(range = w)), yaxis = axis(.a280_y_title(paths), list(range = yr)),
        shapes = shapes, annotations = ann, hovermode = "x unified", showlegend = length(ids) > 1,
        title = if (isTRUE(input$show_title) && nzchar(ttl)) list(text = ttl, font = list(size = 14, color = tok$ink)) else NULL,
        legend = list(x = 0.99, y = 0.99, xanchor = "right", yanchor = "top", bgcolor = tok$surface, bordercolor = tok$line,
                      borderwidth = 1, font = list(size = 11, color = tok$ink2)),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))))
      plotly::config(pl, displaylogo = FALSE,
        modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # The values panel: shown beside the spectrum when one sample is ticked.
    panel_row <- shiny::reactive({
      ids <- visible_ids(); r <- results()
      if (!isTRUE(input$panel) || length(ids) != 1 || is.null(r)) return(NULL)
      r[match(ids, r$id), , drop = FALSE]
    })
    # Key absorbances of the one sample in the panel.
    panel_keys <- shiny::reactive({
      r <- panel_row(); if (is.null(r)) return(NULL)
      k <- keys(); k[k$row == smp()[[r$id]]$row, c("wl", "abs"), drop = FALSE]
    })
    output$values_panel <- shiny::renderUI({
      r <- panel_row(); if (is.null(r)) return(NULL)
      rows <- .a280_panel_rows(r, panel_keys())
      shiny::div(class = paste("a280-panel", if (length(rows) > 5) "dense"), role = "table", `aria-label` = paste("Values for", r$name),
        shiny::div(class = "hd", role = "row", r$name),
        lapply(rows, function(x) shiny::div(class = "rw", role = "row",
          shiny::span(class = "k", shiny::HTML(gsub("\n", "<br>", htmltools::htmlEscape(x[1])))), shiny::span(class = "v", x[2]))))
    })

    # ---- Results table -------------------------------------------------------------------------------
    output$dock_sub <- shiny::renderText({
      d <- spec(); if (is.null(d)) return("")
      w <- wl_window()
      sprintf("%s · %d sample%s · %g–%g nm shown · Conc. = A280 × 100 / (E1%% × pathlength mm)",
              if (d$kind == "scan") "UV-Vis scan" else "A280 file", nrow(d$meta), if (nrow(d$meta) == 1) "" else "s", w[1], w[2])
    })
    # One column per key wavelength, in order; A280 is always among them.
    key_cols <- function(r) {
      k <- keys(); s <- smp()
      if (is.null(r) || is.null(k) || !nrow(r)) return(NULL)
      w <- sort(union(k$wl, 280)); rows <- vapply(r$id, function(id) s[[id]]$row, 0L)
      stats::setNames(lapply(w, function(x) if (x == 280) r$a280 else k$abs[match(paste(rows, x), paste(k$row, k$wl))]),
                      sprintf("A%g", w))
    }
    output$results_tbl <- reactable::renderReactable({
      r <- results()
      if (is.null(r)) r <- data.frame(id = character(0), name = character(0), a280 = numeric(0), ratio = numeric(0),
        e1 = numeric(0), e1_file = numeric(0), path = numeric(0), conc = numeric(0), reported = numeric(0), mw = numeric(0),
        um = numeric(0), note = character(0))
      df <- r[, c("name", "a280", "ratio", "e1", "path", "conc", "reported", "mw", "um", "note")]
      rownames(df) <- NULL                                   # else reactable shows the ids as a column
      num <- function(name, d, w = 70, show = TRUE) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num",
        show = show, cell = function(v) cg_fmt(v, d))
      kc <- key_cols(r); has <- function(v) any(is.finite(v))
      if (is.null(kc)) kc <- list(A280 = df$a280)
      df <- cbind(df["name"], as.data.frame(kc, optional = TRUE), df[setdiff(names(df), c("name", "a280"))])
      reactable::reactable(df, selection = "single", onClick = "select",
        defaultSelected = { i <- match(shiny::isolate(sel()) %||% "", r$id); if (is.na(i)) NULL else i },
        compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE,
        rowStyle = reactable::JS("function(row){ if (row && row.selected) return {background:'var(--cg-accent-soft)'} }"),
        theme = reactable::reactableTheme(color = "var(--cg-ink)", backgroundColor = "var(--cg-surface)",
          borderColor = "var(--cg-line)", highlightColor = "var(--cg-sel)", cellPadding = "5px 8px",
          headerStyle = list(background = "var(--cg-surface)", color = "var(--cg-ink-3)", fontWeight = 500, fontSize = "11px")),
        language = reactable::reactableLang(noData = "No samples"),
        columns = c(lapply(stats::setNames(names(kc), names(kc)), function(x) num(x, 3, 58)), list(
          .selection = reactable::colDef(show = FALSE),
          name = reactable::colDef(name = "Sample", minWidth = 150),
          ratio = num("260/280", 2, 58), e1 = num("E1%", 2, 50), path = num("Path (mm)", 1, 50),
          conc = num("Conc. (mg/mL)", 3, 66), reported = num("Instrument (mg/mL)", 3, 78, has(r$reported)),
          mw = num("MW (kDa)", 1, 56, has(r$mw)), um = num("Conc. (µM)", 2, 62, has(r$um)),
          note = reactable::colDef(name = "Note", minWidth = 170, cell = function(v) {
            if (!nzchar(v)) return("")
            shiny::span(class = if (grepl("Differs|No E1%: enter", v)) "note-w" else "note-m", title = v, v) }))))
    })
    shiny::observeEvent(reactable::getReactableState("results_tbl", "selected"), {
      i <- reactable::getReactableState("results_tbl", "selected"); r <- results()
      if (length(i) && !is.null(r) && i <= nrow(r) && !identical(r$id[i], sel())) sel(r$id[i])
    }, ignoreNULL = TRUE)
    shiny::observeEvent(sel(), {
      r <- shiny::isolate(results()); i <- match(sel() %||% "", r$id)
      if (!is.na(i)) reactable::updateReactable("results_tbl", selected = i)
    }, ignoreInit = TRUE)

    # ---- Status bar --------------------------------------------------------------------------------
    output$status <- shiny::renderUI({
      d <- spec()
      shiny::div(
        shiny::span(shiny::tags$i(class = "dot"), "Ready"),
        if (isTRUE(d$example)) shiny::span("Example data") else NULL,
        if (!is.null(d)) shiny::span(d$file) else shiny::span("No file"),
        if (!is.null(d)) shiny::span(sprintf("%d sample%s · %g–%g nm", nrow(d$meta), if (nrow(d$meta) == 1) "" else "s",
                                             min(d$wl), max(d$wl))) else NULL,
        if (!is.null(d) && nzchar(d$instrument)) shiny::span(d$instrument) else NULL,
        shiny::span("Protein quantification · A280 · v2 preview"))
    })

    # ---- Exports -------------------------------------------------------------------------------------
    export_df <- function() {
      r <- results(); d <- spec()
      if (is.null(r)) return(data.frame(Note = "No samples"))
      kc <- key_cols(r)
      out <- data.frame(Sample = r$name, Ratio_260_280 = round(r$ratio, 4), E1_pct = r$e1, E1_pct_file = r$e1_file,
                 Pathlength_mm = r$path, Concentration_mg_mL = round(r$conc, 4), Instrument_mg_mL = r$reported,
                 MW_kDa = r$mw, Concentration_uM = round(r$um, 3), Note = r$note, File = d$file,
                 Exported = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), check.names = FALSE, stringsAsFactors = FALSE)
      cbind(out["Sample"], lapply(kc, round, 4), out[-1])
    }
    output$copy_btn <- shiny::renderUI({
      r <- results(); if (is.null(r)) return(NULL)
      kc <- key_cols(r)
      tsv <- paste(c(paste(c("Sample", names(kc), "260/280", "E1%", "Path (mm)", "Conc. (mg/mL)", "Instrument (mg/mL)",
                             "MW (kDa)", "Conc. (uM)", "Note"), collapse = "\t"),
        apply(cbind(data.frame(r$name), as.data.frame(lapply(kc, cg_fmt, 3)), data.frame( cg_fmt(r$ratio, 2), cg_fmt(r$e1, 2), cg_fmt(r$path, 2), cg_fmt(r$conc, 3),
          cg_fmt(r$reported, 3), cg_fmt(r$mw, 1), cg_fmt(r$um, 2), r$note)), 1, paste, collapse = "\t")), collapse = "\n")
      cg_copy_button(tsv)
    })
    # ---- The results as a publication table ------------------------------------------------------
    # Essential is the concentration and the purity ratio; full detail keeps every absorbance
    # read.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      r <- results(); if (is.null(r) || !nrow(r)) return(NULL)
      if (identical(style, "full")) {
        e <- export_df(); e$File <- NULL; e$Exported <- NULL
        return(cg_tbl_from_df(e))
      }
      um <- any(is.finite(r$um))
      d <- data.frame(Sample = r$name, A260_A280 = round(r$ratio, 3),
                      Concentration_mg_mL = round(r$conc, 4), stringsAsFactors = FALSE, check.names = FALSE)
      if (um) d$Concentration_uM <- round(r$um, 3)
      cg_tbl_from_df(d, cols = c(Sample = "Sample", A260_A280 = "A260/A280", Concentration_mg_mL = "Concentration (mg/mL)",
                                 if (um) c(Concentration_uM = "Concentration (µM)")))
    }
    cg_table_wire(input, output, session, tbl_spec, "A280_results", "Export the results as a table")

    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename("A280_results", "csv"),
      content = function(file) utils::write.csv(export_df(), file, row.names = FALSE))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename("A280_results", "xlsx"),
      content = function(file) {
        wb <- openxlsx::createWorkbook(); openxlsx::addWorksheet(wb, "A280")
        openxlsx::writeData(wb, "A280", export_df(), headerStyle = openxlsx::createStyle(textDecoration = "bold"))
        openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
      })
    output$dl_spectra <- shiny::downloadHandler(filename = function() ts_filename("A280_spectra", "csv"),
      content = function(file) {
        d <- spec(); s <- smp(); ids <- visible_ids()
        if (is.null(d) || !length(ids)) { utils::write.csv(data.frame(Note = "No spectra shown"), file, row.names = FALSE); return() }
        w <- wl_window(); keep <- d$wl >= w[1] & d$wl <= w[2]
        out <- data.frame(Wavelength_nm = d$wl[keep])
        for (id in ids) out[[s[[id]]$name]] <- d$abs[s[[id]]$row, keep]
        utils::write.csv(out, file, row.names = FALSE)
      })

    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export spectrum", show_range = FALSE,
      hint = "Figures are drawn white with black axes and show the same as the screen, values panel included.")))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(
      filename = function() ts_filename("A280_spectrum", input$exp_fmt %||% "tiff"),
      content = function(file) {
        d <- spec(); ids <- visible_ids()
        if (is.null(d) || !length(ids)) stop("No spectra shown.")
        g <- .a280_figure(d, smp()[ids], wl_window(), panel_row(), input, as.numeric(input$exp_pt %||% 8),
                          keys(), panel_keys(), as.numeric(input$exp_w %||% 180), as.numeric(input$exp_h %||% 100))
        export_save(file, g, input)
        shiny::removeModal()
      })

    shiny::reactive(list(spec = spec(), results = results()))
  })
}

# ---- Figure ---------------------------------------------------------------------------------
# Spectra as on screen; with `panel` (one sample's values), the values panel
# sits to the right, a quarter of the width. `keys`: key absorbances (row, wl,
# abs), labelled when the option is on. w_mm, h_mm: figure size, used to place
# the labels.
.a280_figure <- function(d, s, w, panel, input, pt, keys = d$keys, panel_keys = NULL, w_mm = 180, h_mm = 100) {
  tok <- cg_tokens(FALSE); keep <- d$wl >= w[1] & d$wl <= w[2]
  col_of <- function(x) if (!is.na(x$colour) && nzchar(x$colour)) x$colour else tok$data[((x$col_idx - 1L) %% length(tok$data)) + 1L]
  long <- do.call(rbind, lapply(s, function(x) data.frame(wl = d$wl[keep], abs = d$abs[x$row, keep], sample = x$name)))
  long$sample <- factor(long$sample, levels = vapply(s, `[[`, "", "name"))
  cols <- stats::setNames(vapply(s, col_of, ""), vapply(s, `[[`, "", "name"))
  g <- ggplot2::ggplot(long, ggplot2::aes(x = wl, y = abs, colour = sample))
  if (isTRUE(input$mark_260_280)) {
    m <- c(260, 280); m <- m[m >= w[1] & m <= w[2]]
    if (length(m)) g <- g + ggplot2::geom_vline(xintercept = m, linetype = "22", linewidth = 0.25, colour = "grey65")
  }
  g <- g + ggplot2::geom_line(linewidth = (input$lw %||% 1.6) * 0.35) + ggplot2::scale_colour_manual(values = cols)
  yr <- .a280_yrange(long$abs)
  if (isTRUE(input$show_keys)) {
    rows <- vapply(s, `[[`, 0L, "row")
    kp <- keys[keys$row %in% rows & keys$wl >= w[1] & keys$wl <= w[2], , drop = FALSE]
    if (nrow(kp)) {
      mm <- pt * 0.3528 * 0.9                                # label text height
      W <- max(30, (w_mm - if (is.null(panel)) 4 else 6) * (if (is.null(panel)) 1 else 0.75) - pt * 1.5)
      H <- max(20, h_mm - pt * 1.5 - if (isTRUE(input$show_title) && nzchar(trimws(input$title %||% ""))) pt * 0.6 else 0)
      X <- function(v) (v - w[1]) / diff(w) * W; Y <- function(v) (v - yr[1]) / diff(yr) * H
      off <- .a280_place_labels(X(kp$wl), Y(kp$abs), 5.2 * mm, 2.5 * mm, W, H,
        lapply(rows, function(r) list(x = X(d$wl[keep]), y = Y(d$abs[r, keep]))), 0.8 * mm)
      kp$lx <- kp$wl + off$dx / W * diff(w); kp$ly <- kp$abs + off$dy / H * diff(yr)
      # The line stops at the label's edge.
      cut <- 1 - pmin(1, 2.6 * mm / pmax(abs(off$dx), 1e-9), 1.25 * mm / pmax(abs(off$dy), 1e-9))
      kp$col <- vapply(kp$row, function(r) col_of(s[[match(r, rows)]]), "")
      g <- g + ggplot2::annotate("segment", x = kp$wl, y = kp$abs, xend = kp$wl + cut * (kp$lx - kp$wl),
                                 yend = kp$abs + cut * (kp$ly - kp$abs), colour = "grey55", linewidth = 0.25) +
        ggplot2::annotate("point", x = kp$wl, y = kp$abs, colour = kp$col, size = pt * 0.2) +
        ggplot2::annotate("label", x = kp$lx, y = kp$ly, label = sprintf("%g nm\nA=%.3f", kp$wl, kp$abs), colour = kp$col,
          fill = scales::alpha("white", 0.85), label.size = NA, label.padding = grid::unit(0.15 * mm, "mm"),
          size = pt * 0.9 / ggplot2::.pt, fontface = "bold", lineheight = 0.9)
    }
  }
  span <- diff(w); step <- if (span <= 150) 20 else if (span <= 300) 50 else 100
  br <- seq(ceiling(w[1] / step) * step, w[2], by = step)
  g <- g + ggplot2::scale_x_continuous(breaks = br, expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0)) + ggplot2::coord_cartesian(ylim = yr, clip = "off") +
    ggplot2::labs(x = "Wavelength (nm)", y = .a280_y_title(d$meta$path[vapply(s, `[[`, 0L, "row")]), colour = NULL) +
    theme_cg_figure(pt) +
    ggplot2::theme(legend.position = if (length(s) > 1) c(0.98, 0.98) else "none", legend.justification = c(1, 1),
                   legend.background = ggplot2::element_rect(fill = "white", colour = "grey80", linewidth = 0.3),
                   legend.margin = ggplot2::margin(0.3 * pt, 0.6 * pt, 0.3 * pt, 0.4 * pt))
  ttl <- trimws(input$title %||% "")
  if (isTRUE(input$show_title) && nzchar(ttl))
    g <- g + ggplot2::labs(title = ttl) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = pt + 2))
  if (is.null(panel)) return(g)
  patchwork::wrap_plots(g, .a280_panel_figure(panel, pt, panel_keys), widths = c(3, 1))
}

# The values panel as a ggplot: sample name on a blue header, then label/value rows.
.a280_panel_figure <- function(r, pt, k = NULL) {
  rows <- .a280_panel_rows(r, k); n <- length(rows); ys <- rev(seq_len(n)); P <- A280_PANEL
  rects <- rbind(data.frame(xmin = 0, xmax = 1, ymin = n + 0.5, ymax = n + 1.5, fill = P$head),
                 data.frame(xmin = 0, xmax = 0.5, ymin = ys - 0.5, ymax = ys + 0.5, fill = P$label),
                 data.frame(xmin = 0.5, xmax = 1, ymin = ys - 0.5, ymax = ys + 0.5, fill = "#FFFFFF"))
  txt <- rbind(data.frame(x = 0.5, y = n + 1, label = r$name, colour = "#FFFFFF", face = "bold", size = pt * 1.15),
               data.frame(x = 0.25, y = ys, label = vapply(rows, `[`, "", 1), colour = P$head, face = "bold", size = pt),
               data.frame(x = 0.75, y = ys, label = vapply(rows, `[`, "", 2), colour = "#000000", face = "plain", size = pt * 1.1))
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = rects, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
                       colour = P$border, linewidth = 0.3) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_text(data = txt, ggplot2::aes(x = x, y = y, label = label, colour = colour, fontface = face),
                       size = txt$size / ggplot2::.pt, lineheight = 0.85) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(-0.02, 1.02), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(-0.6, n + 2.6), expand = c(0, 0)) +
    ggplot2::theme_void() + ggplot2::theme(plot.margin = ggplot2::margin(4, 4, 4, 4))
}
