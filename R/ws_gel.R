################################################################################
#  ws_gel.R  --  Gels & blots: Annotate (Dec 2026 redesign)
################################################################################
#
#  Turns a gel, with any blots below it, into a labelled figure. What is on
#  screen is the figure: R/gel_figure.R lays it out, www/gel.js draws it here
#  and .gel_export() draws the same layout to a file.
#
#  Everything the user does is one `doc` (panels, lanes, rows, highlights),
#  changed only through change(), which keeps the undo history. Images are
#  never altered: crop, rotation and levels are settings applied when drawing.
#
################################################################################

# ---- Example -------------------------------------------------------------------------
# The bundled Coomassie gel and Western, already labelled. Bands are read as
# Precision Plus from 250 kDa (first band, row 171) down to 15; log10(MW)
# against distance fits with R2 = 0.999. 10 kDa has run off. Lane positions
# are the wells.
GEL_EXAMPLE <- list(
  band_x = 90, band_y = c(171, 249, 324, 376, 469, 538, 634, 679, 763),
  lane_x = c(90, 194, 297, 395, 497, 600, 702, 800, 900), lane_y = 5, size = c(1093, 800))   # the ladder's lane first
.gel_example <- function(file) {
  base <- if (exists("app_dir", envir = globalenv())) get("app_dir", envir = globalenv()) else getwd()
  p <- unique(c(file.path(base, "inst", "examples", file), file.path("inst", "examples", file))); p <- p[file.exists(p)][1]
  if (is.na(p)) NULL else p
}
.gel_no_lanes <- function() data.frame(id = character(0), x = numeric(0), y = numeric(0), name = character(0), stringsAsFactors = FALSE)
# Where the ladder's lane crosses height t of the view, from its marked bands. NULL with fewer than two.
.gel_ladder_lane <- function(p, lad, t) {
  if (is.null(lad)) return(NULL); v <- gel_to_view(p, lad$x, lad$y); k <- is.finite(v$x) & is.finite(v$y); if (sum(k) < 2) return(NULL)
  x <- if (diff(range(v$y[k])) > 1) stats::predict(stats::lm(x ~ y, data.frame(x = v$x[k], y = v$y[k])), data.frame(y = t))[[1]] else mean(v$x[k])
  gel_from_view(p, x, t)
}
.gel_new_doc <- function() list(panels = list(), lanes = .gel_no_lanes(), rows = list(), hl = list(h1 = list(spec = "", colour = GEL_HL_COLOURS[1])))

# The figure on screen (drawn by www/gel.js).
gel_canvas_output <- function(id) shiny::div(id = id, class = "gel-canvas", `aria-label` = "Gel figure")
render_gel_canvas <- function(expr, env = parent.frame(), quoted = FALSE) {
  shiny::installExprFunction(expr, "func", env, quoted)
  shiny::createRenderFunction(func, function(value, session, name, ...) value, gel_canvas_output)
}


# ==== UI ===============================================================================
gel_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  nav <- shiny::tagList(
    shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")),
    shiny::div(class = "nv-head", shiny::span("Images")),
    shiny::uiOutput(ns("panel_list")),
    shiny::div(class = "nv-open", shiny::fileInput(ns("file"), NULL, accept = GEL_FILES,
      buttonLabel = "Open gel…", placeholder = "scn, TIFF, JPEG")),
    shiny::div(class = "nv-open add", shiny::fileInput(ns("blot"), NULL, multiple = TRUE, accept = GEL_FILES,
      buttonLabel = "Add blot…", placeholder = "goes below the gel")),
    shiny::div(class = "nv-links", shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example")),
    shiny::uiOutput(ns("take_ui")),
    shiny::div(class = "nv-note", "Click an image to change its settings. Crop each blot so its lanes line up with the gel's: all images are drawn at the same width.")
  )

  toolbar <- shiny::tagList(
    shiny::div(class = "seg", shiny::radioButtons(ns("tool"), NULL,
      c("Move" = "select", "Crop" = "crop", "Straighten" = "level", "Ladder" = "ladder", "Lanes" = "lanes"), inline = TRUE)),
    shiny::span(class = "hint", shiny::textOutput(ns("hint"), inline = TRUE)),
    shiny::div(class = "r",
      shiny::actionButton(ns("undo"), "Undo", class = "cg-btn", title = "Ctrl+Z"),
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"))
  )

  lads <- stats::setNames(names(GEL_LADDERS), vapply(GEL_LADDERS, `[[`, "", "name"))
  props <- shiny::tagList(
    pp_group("Figure",
      pp_fld("Width", shiny::selectInput(ns("w_preset"), NULL,
        c("1 column (85 mm)" = 85, "1.5 columns (120 mm)" = 120, "2 columns (180 mm)" = 180, "Slide (254 mm)" = 254, "Other" = "other"),
        selected = 120, width = "160px", selectize = FALSE)),
      shiny::conditionalPanel("input.w_preset == 'other'", ns = ns, style = "display:none",
        pp_fld("Width (mm)", shiny::numericInput(ns("w_mm"), NULL, 120, min = 40, max = 400, step = 5))),
      pp_fld("Text size (pt)", shiny::numericInput(ns("pt"), NULL, GEL_OPTS$pt, min = 4, max = 30, step = 1)),
      shiny::checkboxInput(ns("bold"), "Bold text", FALSE),
      shiny::checkboxInput(ns("ticks"), "Ticks", TRUE),
      shiny::checkboxInput(ns("outline"), "Outline the images", FALSE),
      pp_fld("Gap between images (mm)", shiny::numericInput(ns("gap"), NULL, GEL_OPTS$gap, min = 0, max = 20, step = 0.5))),
    pp_group("Selected image", shiny::uiOutput(ns("panel_editor"))),
    pp_group("Ladder and lanes", shiny::uiOutput(ns("auto_ui"))),
    pp_group("Ladder",
      shiny::uiOutput(ns("ladder_ui")),
      pp_fld("Units", shiny::selectInput(ns("unit"), NULL, c("kDa on each" = "each", "kDa at the top" = "top", "Numbers only" = "none"),
                                         width = "130px", selectize = FALSE)),
      pp_fld("Side", shiny::div(class = "seg", shiny::radioButtons(ns("side"), NULL, c("Left" = "left", "Right" = "right"), inline = TRUE)))),
    pp_group("Lanes",
      pp_fld("Names", shiny::selectInput(ns("orient"), NULL, c("Diagonal" = "45", "Horizontal" = "0", "Vertical" = "90"), width = "110px", selectize = FALSE)),
      shiny::checkboxInput(ns("number"), "Number lanes that have no name", TRUE),
      pp_fld("Total lanes", shiny::div(class = "rng",
        shiny::numericInput(ns("fill_n"), NULL, 10, min = 2, max = 60, step = 1),
        shiny::actionButton(ns("fill_go"), "Space evenly", class = "cg-btn"))),
      shiny::div(class = "hint", "Mark the first and last lane with the Lanes tool, then space the rest evenly between them."),
      shiny::div(class = "row-btns", shiny::actionButton(ns("lanes_clear"), "Remove all lanes", class = "cg-btn"))),
    pp_group("Highlight lanes",
      shiny::uiOutput(ns("hl_rows")), shiny::uiOutput(ns("hl_note")),
      shiny::div(class = "row-btns", shiny::actionButton(ns("hl_add"), "+ Add colour", class = "cg-btn")),
      pp_fld("Style", shiny::selectInput(ns("hl_style"), NULL, c("Shade the lane" = "shade", "Outline the lane" = "outline", "Bar above the lane" = "bar"),
                                         width = "140px", selectize = FALSE)),
      shiny::div(class = "hint", "Lanes by name or number, e.g. 5-8, 10 or B8-B10. The colours are the same as for fractions in Chromatography."))
  )

  ws_layout(
    nav = nav, toolbar = toolbar, plot = gel_canvas_output(ns("canvas")),
    dock_title = "Lane labels",
    dock_sub = "Paste a row from Excel into any box to fill along the lanes",
    dock_actions = shiny::actionButton(ns("row_add"), "+ Label row", class = "cg-btn", title = "e.g. GDP with + and − under each lane"),
    dock = shiny::uiOutput(ns("lane_grid")),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server ===========================================================================
gel_ws_server <- function(id, dark = shiny::reactive(FALSE), share = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    doc    <- shiny::reactiveVal(.gel_new_doc())
    sel    <- shiny::reactiveVal(NULL)                   # selected image
    active <- shiny::reactiveVal(list())                 # image id -> ladder band to place next (NULL = the next one down)
    redraw <- shiny::reactiveVal(0L)                     # bump to redraw the boxes the user types in
    n_undo <- shiny::reactiveVal(0L)
    h <- new.env(parent = emptyenv()); h$stack <- list(); h$key <- NULL; h$t <- 0; h$n <- 0L
    imgs <- new.env(parent = emptyenv())                 # image id -> magick image as opened
    dat <- new.env(parent = emptyenv())                  # image id -> its full data, and the photo with its ladder if it has one
    found <- shiny::reactiveVal(list())                  # what the last search found
    urls <- new.env(parent = emptyenv())                 # previews sent to the browser

    uid <- function(p) { h$n <- h$n + 1L; paste0(p, h$n) }
    bump <- function() redraw(shiny::isolate(redraw()) + 1L)
    # Every change goes through here. `boxes`: text boxes need redrawing too.
    # `key`: repeated changes to one control (a slider) undo as one step.
    change <- function(new, boxes = FALSE, key = NULL) {
      old <- shiny::isolate(doc()); if (identical(new, old)) return(invisible())
      now <- as.numeric(Sys.time())
      if (is.null(key) || !identical(key, h$key) || now - h$t > 1.5) h$stack <- c(utils::tail(h$stack, 49), list(list(doc = old, sel = shiny::isolate(sel()))))
      h$key <- key; h$t <- now; n_undo(length(h$stack)); doc(new); if (boxes) bump()
    }
    undo <- function() {
      k <- length(h$stack); if (!k) return()
      s <- h$stack[[k]]; h$stack <- h$stack[-k]; h$key <- NULL; n_undo(k - 1L)
      doc(s$doc); active(list()); sel(if (length(s$sel) && s$sel %in% names(s$doc$panels)) s$sel else names(s$doc$panels)[1]); bump()
    }
    shiny::observeEvent(input$undo, undo()); shiny::observeEvent(input$canvas_undo, undo())
    shiny::observe(shinyjs::toggleState("undo", condition = n_undo() > 0))
    note <- function(msg, type = "warning") shiny::showNotification(msg, type = type, duration = 6)

    cur <- function() { s <- sel(); if (is.null(s)) NULL else doc()$panels[[s]] }
    set_panel <- function(p, ...) { d <- shiny::isolate(doc()); if (!identical(d$panels[[p$id]]$ladder, p$ladder)) d$touched <- TRUE; d$panels[[p$id]] <- p; change(d, ...) }

    # ---- Opening images -------------------------------------------------------------
    read_panel <- function(path, name, role, example = FALSE) {
      G <- tryCatch(gel_open(path, name), error = function(e) e)
      if (inherits(G, "error")) { note(sprintf("Couldn't open %s: %s", name, conditionMessage(G)), "error"); return(NULL) }
      # A two-channel file is a blot and the photo of its membrane: show the blot, read the ladder from the photo.
      ph <- grepl("olorim", vapply(G, `[[`, "", "what")); g <- G[[if (length(G) > 1 && any(!ph)) which(!ph)[1] else 1]]; pid <- uid("p"); assign(pid, g$img, envir = imgs); assign(pid, list(g = g, lad = if (length(G) > 1 && any(ph) && any(!ph)) G[[which(ph)[1]]]), envir = dat)
      p <- .gel_panel(pid, role, g$W, g$H, name, example = example); if (g$kind == "raw") p$black <- gel_auto_levels(g$sig); p
    }
    # ---- Finding the ladder and the lanes ---------------------------------------------
    # Only while marks are automatic and none has been put right by hand. Lanes come from the first image.
    auto_on <- function(d) !isFALSE(d$auto)
    find_marks <- function(d, ids = names(d$panels)) {
      shiny::withProgress(message = "Finding the ladder and lanes", value = 0.4, for (i in ids) {
        p <- d$panels[[i]]; z <- dat[[i]]; mw <- p$ladder$bands$mw; if (is.null(z)) next; main <- identical(i, names(d$panels)[1]); a <- tryCatch(gel_auto(z$g, p, mw, ladder = length(mw) > 3), error = function(e) { message("[Gel] finding failed: ", conditionMessage(e)); NULL }); if (is.null(a)) next
        if (is.null(a$ladder) && !is.null(z$lad)) { b <- tryCatch(gel_auto(z$lad, .gel_panel("l", "", z$lad$W, z$lad$H), mw), error = function(e) NULL); if (!is.null(b$ladder)) { s <- z$g$W / z$lad$W; a$ladder <- transform(b$ladder, x = x * s, y = y * s); w <- b$lanes$w[b$lanes$ladder]; if (length(w)) a$lanes <- tryCatch(gel_auto(z$g, p, mw, width = w[1] / 1.1 * s)$lanes, error = function(e) a$lanes) } }
        if (!is.null(a$ladder)) p$ladder$bands[, c("x", "y")] <- a$ladder[, c("x", "y")] else p$ladder$bands[, c("x", "y")] <- NA_real_
        if (main) { L <- a$lanes; if (p$rot == 0 && a$turn != 0) p$rot <- a$turn; d$panels[[i]] <- p; old <- d$lanes
          # Every lane, the ladder's too, so it can be labelled. A ladder read from the membrane's photo may not show
          # on the blot, and a faint one may not be found as a lane: then its lane is put where its bands are.
          t <- 0.03 * .gel_view(p)[4]; q <- lapply(seq_len(NROW(L)), function(k) gel_from_view(p, gel_lane_x(p, L[k, ], t), t))
          x <- vapply(q, `[[`, 0, "x"); y <- vapply(q, `[[`, 0, "y"); w <- if (NROW(L)) L$w else numeric(0)
          m <- .gel_ladder_lane(p, a$ladder, t); wl <- if (length(w)) stats::median(w) else 0.04 * .gel_view(p)[3]
          if (!is.null(m) && !any(sqrt((x - m$x)^2 + (y - m$y)^2) < 0.5 * wl)) { x <- c(x, m$x); y <- c(y, m$y); w <- c(w, wl) }
          N <- data.frame(id = vapply(seq_along(x), function(k) uid("l"), ""), x = x, y = y, name = rep("", length(x)), stringsAsFactors = FALSE)
          for (k in seq_len(nrow(N))) if (nrow(old)) { j <- which.min(abs(old$x - N$x[k])); if (abs(old$x[j] - N$x[k]) < 0.4 * w[k]) N[k, c("id", "name")] <- old[j, c("id", "name")] }
          d$lanes <- N; found(list(id = i, n = sum(is.finite(p$ladder$bands$y)), lanes = nrow(N), boxes = a$boxes, turn = a$turn)) }
        d$panels[[i]] <- p })
      d$touched <- FALSE; d
    }
    output$auto_ui <- shiny::renderUI({ redraw(); d <- doc(); f <- found(); on <- auto_on(d); b <- function(v, l) shiny::tags$button(type = "button", `aria-pressed` = if (v == on) "true" else "false", onclick = .js_event(ns("auto"), if (v) "1" else "0"), l)
      shiny::tagList(pp_fld("Marks", shiny::div(class = "method-sw", b(TRUE, "Automatic"), b(FALSE, "By hand"))),
        if (on && length(f$boxes) > 1) shiny::tagList(shiny::div(class = "hint note-w", sprintf("There are %d gels in this photo. Crop to one:", length(f$boxes))), shiny::div(class = "row-btns", lapply(seq_along(f$boxes), function(i) shiny::tags$button(type = "button", class = "cg-btn", onclick = .js_event(ns("gel_box"), i), paste("Gel", i))))),
        shiny::div(class = "hint", if (!on) "Click each ladder band and lane with the tools above the figure." else if (length(f) && f$n < 5 && identical(f$id, names(d$panels)[1])) "No ladder was recognised. Mark it with the Ladder tool." else "Found when an image is opened or cropped. Drag a mark to move it, double-click to remove it."),
        if (on && length(d$panels)) shiny::div(class = "row-btns", shiny::tags$button(type = "button", class = "cg-btn", title = "Replaces the marks there are", onclick = .js_event(ns("again"), "Math.random()"), "Find again"), if (gel_box_small(d$panels[[1]], f$boxes)) shiny::tags$button(type = "button", class = "cg-btn", onclick = .js_event(ns("gel_box"), 1), "Crop to the gel"))) })
    shiny::observeEvent(input$auto, { d <- doc(); on <- input$auto == 1; if (on == auto_on(d)) return(); d$auto <- on; if (on) d <- find_marks(d) else { if (!isTRUE(d$touched)) { d$lanes <- .gel_no_lanes(); for (i in names(d$panels)) d$panels[[i]]$ladder$bands[, c("x", "y")] <- NA_real_ }; found(list()); shiny::updateRadioButtons(session, "tool", selected = "ladder") }; active(list()); change(d, boxes = TRUE) })
    shiny::observeEvent(input$again, { active(list()); change(find_marks(doc()), boxes = TRUE) })
    shiny::observeEvent(input$gel_box, { d <- doc(); p <- d$panels[[1]]; b <- found()$boxes[[as.integer(input$gel_box)]]; if (is.null(b)) return(); v <- .gel_view(p); m <- gel_from_view(p, (b[["x"]] + b[["w"]] / 2) * v[3], (b[["y"]] + b[["h"]] / 2) * v[4]); p$crop <- c(m$x, m$y, b[["w"]] * v[3], b[["h"]] * v[4]); d$panels[[p$id]] <- p; change(find_marks(d, p$id), boxes = TRUE) })
    # ---- Between here and Measure -------------------------------------------------------
    if (!is.null(share)) shiny::observe({ d <- doc(); p <- if (length(d$panels)) d$panels[[1]]; share$annotate <- if (is.null(p) || p$example || is.null(dat[[p$id]])) NULL else list(name = p$file, g = dat[[p$id]]$g, p = p, lanes = d$lanes, lad = p$ladder$bands, ltype = p$ladder$type) })
    output$take_ui <- shiny::renderUI(if (!is.null(share) && !is.null(share$measure)) shiny::div(class = "nv-links other", shiny::tags$a(onclick = .js_event(ns("take"), "Math.random()"), "Use the gel open in Measure")))
    shiny::observeEvent(input$take, { s <- share$measure; if (is.null(s)) return(); pid <- uid("p"); assign(pid, s$g$img, envir = imgs); assign(pid, list(g = s$g, lad = NULL), envir = dat); p <- .gel_panel(pid, "Gel", s$g$W, s$g$H, s$name); for (k in c("rot", "flip", "black", "white", "invert")) p[[k]] <- s$p[[k]]; p["crop"] <- list(s$p$crop); p$ladder <- .gel_ladder(s$ltype, s$lad$mw); p$ladder$bands[, c("x", "y")] <- s$lad[, c("x", "y")]
      d <- .gel_new_doc(); L <- s$lanes; d$panels[[pid]] <- p; if (nrow(L)) d$lanes <- data.frame(id = vapply(seq_len(nrow(L)), function(k) uid("l"), ""), x = L$x, y = L$y, name = L$name, stringsAsFactors = FALSE); d$touched <- TRUE; active(list()); found(list()); change(d, boxes = TRUE); sel(pid) })
    load_example <- function() {
      fg <- .gel_example("gel_example.tif"); fb <- .gel_example("western_example.jpg")
      if (is.null(fg)) { note("The example image is missing from inst/examples.", "error"); return() }
      g <- read_panel(fg, "gel_example.tif", "Gel", TRUE); if (is.null(g)) return()
      d <- .gel_new_doc(); E <- GEL_EXAMPLE
      if (identical(c(g$W, g$H) + 0, E$size)) {             # positions were measured on this very image
        g$ladder$bands[seq_along(E$band_y), c("x", "y")] <- cbind(E$band_x, E$band_y)
        d$lanes <- data.frame(id = vapply(E$lane_x, function(x) uid("l"), ""), x = E$lane_x, y = E$lane_y, name = "", stringsAsFactors = FALSE)
      }
      d$panels[[g$id]] <- g
      b <- if (is.null(fb)) NULL else read_panel(fb, "western_example.jpg", "Blot", TRUE)
      if (!is.null(b)) d$panels[[b$id]] <- b
      h$stack <- list(); n_undo(0L); active(list()); doc(d); sel(g$id); bump()
    }
    shiny::observeEvent(input$file, {
      d <- doc(); p <- read_panel(input$file$datapath[1], input$file$name[1], "Gel"); if (is.null(p)) return()
      old <- d$panels
      if (length(old) && isTRUE(old[[1]]$example)) d <- .gel_new_doc() else if (length(old)) {
        p$ladder <- .gel_ladder(old[[1]]$ladder$type, old[[1]]$ladder$bands$mw); d$panels <- old[-1]; d$lanes <- .gel_no_lanes()
      }
      d$panels <- c(stats::setNames(list(p), p$id), d$panels); if (auto_on(d)) d <- find_marks(d, p$id)
      active(list()); change(d, boxes = TRUE); sel(p$id)
      shiny::updateRadioButtons(session, "tool", selected = "select")
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$blot, {
      d <- doc()
      if (length(d$panels) && isTRUE(d$panels[[1]]$example)) note("Added below the example gel. Open your own gel to replace it.", "message")
      for (i in seq_len(nrow(input$blot))) {
        p <- read_panel(input$blot$datapath[i], input$blot$name[i], "Blot"); if (is.null(p)) next
        if (length(d$panels)) { l <- d$panels[[1]]$ladder; p$ladder <- .gel_ladder(l$type, l$bands$mw) }
        d$panels[[p$id]] <- p; last <- p$id; if (auto_on(d) && length(d$panels) > 1) { t <- d$touched; d <- find_marks(d, p$id); d$touched <- t }
      }
      if (exists("last", inherits = FALSE)) { change(d, boxes = TRUE); sel(last) }
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$load_example, load_example(), ignoreInit = TRUE)
    shiny::observeEvent(input$clear, {
      shiny::updateRadioButtons(session, "tool", selected = "select"); shiny::updateSelectInput(session, "w_preset", selected = 120)
      shiny::updateNumericInput(session, "pt", value = GEL_OPTS$pt); shiny::updateNumericInput(session, "gap", value = GEL_OPTS$gap)
      for (x in c("bold", "outline")) shiny::updateCheckboxInput(session, x, value = FALSE)
      for (x in c("ticks", "number")) shiny::updateCheckboxInput(session, x, value = TRUE)
      shiny::updateSelectInput(session, "unit", selected = "each"); shiny::updateSelectInput(session, "orient", selected = "45")
      shiny::updateRadioButtons(session, "side", selected = "left"); shiny::updateSelectInput(session, "hl_style", selected = "shade")
      load_example()
    }, ignoreInit = TRUE)
    first <- shiny::observe({ first$destroy(); tryCatch(shiny::isolate(load_example()), error = function(e)
      message("[Gel] example load failed: ", conditionMessage(e))) })

    # ---- The figure ----------------------------------------------------------------------
    num <- function(v, lo, hi, dflt) { v <- suppressWarnings(as.numeric(v)); if (length(v) == 1 && is.finite(v)) min(hi, max(lo, v)) else dflt }
    opts <- shiny::reactive(list(
      width = if (identical(input$w_preset, "other")) num(input$w_mm, 40, 400, 120) else num(input$w_preset, 40, 400, GEL_OPTS$width),
      pt = num(input$pt, 4, 30, GEL_OPTS$pt), bold = isTRUE(input$bold), gap = num(input$gap, 0, 20, GEL_OPTS$gap),
      orient = input$orient %||% "45", number = !isFALSE(input$number), unit = input$unit %||% "each", side = input$side %||% "left",
      ticks = !isFALSE(input$ticks), outline = isTRUE(input$outline), hl_style = input$hl_style %||% "shade"))
    scene <- shiny::reactive(.gel_scene(doc(), opts()))
    tool <- shiny::reactive(input$tool %||% "select")

    # A preview for the browser, made once per setting. A few recent ones are
    # kept per image, so undoing doesn't make them again.
    preview <- function(p, whole = FALSE) {
      key <- paste(p$id, whole, p$rot, p$flip, if (whole) "" else paste(p$crop, collapse = ","), p$black, p$white, p$invert)
      if (!is.null(urls[[key]])) return(urls[[key]]$url)
      f <- tempfile(fileext = ".jpg"); on.exit(unlink(f))
      magick::image_write(magick::image_convert(.gel_pixels(imgs[[p$id]], p, 1500, whole), depth = 8), f, format = "jpeg", quality = 90)
      urls$.slot <- ((urls$.slot %||% 0L) %% 16L) + 1L; slot <- urls$.slot
      for (k in setdiff(ls(urls), ".slot")) if (identical(urls[[k]]$slot, slot)) rm(list = k, envir = urls)
      u <- session$registerDataObj(paste0("gel_", slot), readBin(f, "raw", file.size(f)),
                                   function(data, req) shiny::httpResponse(200L, "image/jpeg", data)) %||% paste0("img:", key)
      urls[[key]] <- list(url = u, slot = slot); u
    }
    next_band <- function(p) {
      b <- p$ladder$bands; if (!nrow(b)) return(NA_integer_)
      a <- active()[[p$id]]; if (!is.null(a) && a <= nrow(b)) return(a)
      done <- which(is.finite(b$y)); free <- setdiff(seq_len(nrow(b)), done); if (!length(free)) return(NA_integer_)
      below <- free[free > max(done, 0)]; if (length(below)) below[1] else free[1]
    }
    band_name <- function(p, i) paste(format(p$ladder$bands$mw[i], trim = TRUE, drop0trailing = TRUE), "kDa")

    output$canvas <- render_gel_canvas({
      d <- doc(); s <- sel(); tl <- tool(); p <- cur()
      if (!length(d$panels)) return(list(W = 0, msg = "Use Open gel… or Load example in the navigator."))
      if (tl == "crop" && !is.null(p)) {                     # the whole image, with the crop box on it
        cv <- .gel_canvas(p); k <- 150 / max(cv); v <- .gel_view(p)
        return(list(W = cv[1] * k, H = cv[2] * k, pt = 9, tool = tl, sel = p$id, handles = list(), rects = list(), lines = list(), texts = list(),
          panels = list(list(id = paste0("whole_", p$id), x = 0, y = 0, w = cv[1] * k, h = cv[2] * k, href = preview(p, TRUE))),
          crop = list(x = v[1] / cv[1], y = v[2] / cv[2], w = v[3] / cv[1], h = v[4] / cv[2])))
      }
      sc <- scene(); if (is.null(sc)) return(list(W = 0, msg = "Every image is hidden. Tick one in the navigator."))
      sc$panels <- lapply(sc$panels, function(x) c(x, href = preview(d$panels[[x$id]])))
      nb <- if (is.null(p)) NA else next_band(p)
      c(sc, list(tool = tl, sel = s, `next` = if (is.na(nb)) NULL else band_name(p, nb)))
    })

    output$hint <- shiny::renderText({
      p <- cur(); if (is.null(p)) return("")
      multi <- length(doc()$panels) > 1; nm <- if (multi) tolower(p$name) else "image"
      switch(tool(),
        select = "Drag a marker to move it · double-click one to remove it",
        crop = sprintf("Drag a box on the %s, or drag its edges · labels stay on their bands", nm),
        level = "Draw a line along something that should be level or upright",
        ladder = { i <- next_band(p); if (!nrow(p$ladder$bands)) "Choose a ladder, or type your own kDa values, under Ladder"
                   else if (is.na(i)) "All bands are marked · drag one to move it, or click its kDa under Ladder to mark it again"
                   else sprintf("Click the %s band%s · to skip it, pick another under Ladder", band_name(p, i), if (multi) paste(" on the", nm) else "") },
        lanes = "Click the top of each lane · or mark the first and last, then Space evenly")
    })

    # ---- What was done on the figure ----------------------------------------------------------
    shiny::observeEvent(input$canvas_evt, {
      e <- input$canvas_evt; d <- doc(); n <- function(v) as.numeric(v %||% NA)
      pid <- e$panel %||% ""; p <- d$panels[[pid]]; main <- if (length(d$panels)) d$panels[[1]] else NULL
      if (identical(e$type, "crop")) {
        p <- cur(); if (is.null(p)) return()
        p$crop <- if (n(e$w) > 0.995 && n(e$h) > 0.995) NULL else .gel_crop_from(p, n(e$x), n(e$y), n(e$w), n(e$h))
        d$panels[[p$id]]["crop"] <- list(p$crop); if (auto_on(d) && !isTRUE(d$touched) && !p$example) d <- find_marks(d, p$id); change(d, boxes = TRUE); return()
      }
      if (is.null(p)) return()
      switch(e$type,
        pick = sel(pid),
        level = { p$rot <- .gel_level(p$rot, n(e$dx), n(e$dy)); sel(pid); set_panel(p, boxes = TRUE)
                  shiny::updateRadioButtons(session, "tool", selected = "select") },
        ladder = {
          if (!identical(sel(), pid)) { sel(pid); if (!nrow(p$ladder$bands)) return() }
          i <- next_band(p); if (is.na(i)) { note("Every band is marked. Click a kDa under Ladder to mark it again.", "message"); return() }
          q <- .gel_from_frac(p, n(e$u), n(e$v)); p$ladder$bands[i, c("x", "y")] <- c(q$x, q$y)
          a <- active(); a[[pid]] <- NULL; active(a); set_panel(p)
        },
        lanes = {
          v <- if (identical(pid, main$id)) n(e$v) else 0.02; q <- .gel_from_frac(main, n(e$u), v)
          d$lanes <- rbind(d$lanes, data.frame(id = uid("l"), x = q$x, y = q$y, name = "", stringsAsFactors = FALSE)); d$touched <- TRUE; change(d, boxes = TRUE)
        },
        move = {
          if (identical(e$kind, "ladder")) {
            i <- as.integer(e$id); b <- p$ladder$bands; f <- .gel_to_frac(p, b$x[i], b$y[i]); q <- .gel_from_frac(p, f$u, n(e$f))
            p$ladder$bands[i, c("x", "y")] <- c(q$x, q$y); set_panel(p)
          } else {
            i <- match(e$id, d$lanes$id); if (is.na(i)) return()
            before <- .gel_lane_order(d)$id; f <- .gel_to_frac(main, d$lanes$x[i], d$lanes$y[i]); q <- .gel_from_frac(main, n(e$f), f$v)
            d$lanes$x[i] <- q$x; d$lanes$y[i] <- q$y; d$touched <- TRUE; change(d, boxes = !identical(before, .gel_lane_order(d)$id))
          }
        },
        remove = if (identical(e$kind, "ladder")) unmark(pid, as.integer(e$id)) else drop_lane(e$id))
    })
    unmark <- function(pid, i) { p <- doc()$panels[[pid]]; if (is.null(p)) return(); p$ladder$bands[i, c("x", "y")] <- NA_real_; set_panel(p) }
    drop_lane <- function(id) {
      d <- doc(); d$lanes <- d$lanes[d$lanes$id != id, , drop = FALSE]; d$touched <- TRUE; for (r in names(d$rows)) d$rows[[r]]$vals[[id]] <- NULL; change(d, boxes = TRUE)
    }

    # ---- Navigator -------------------------------------------------------------------------------
    output$panel_list <- shiny::renderUI({
      d <- doc(); if (!length(d$panels)) return(shiny::div(class = "nv-note", "No image open."))
      nb <- 0
      shiny::tagList(lapply(d$panels, function(p) {
        main <- identical(p$id, d$panels[[1]]$id); if (!main) nb <<- nb + 1
        shiny::div(class = paste("nv-row", if (identical(p$id, sel())) "sel"), title = p$file, onclick = .js_event(ns("pick"), sprintf("'%s'", p$id)),
          shiny::tags$input(type = "checkbox", checked = if (p$visible) NA else NULL, `aria-label` = paste("Show", p$file), onclick = "event.stopPropagation()",
            onchange = .js_event(ns("vis"), sprintf("{id:'%s', on:this.checked}", p$id))),
          shiny::span(class = "nm", if (nzchar(trimws(p$label))) p$label else p$file),
          if (p$example) shiny::span(class = "tag-example", "EXAMPLE") else shiny::span(class = "mt", p$name),
          if (!main) shiny::tags$button(type = "button", class = "nv-x", title = "Remove this blot", `aria-label` = paste("Remove", p$file),
            onclick = paste0("event.stopPropagation();", .js_event(ns("blot_del"), sprintf("'%s'", p$id))), "×"))
      }))
    })
    shiny::observeEvent(input$pick, if (input$pick %in% names(doc()$panels)) sel(input$pick))
    shiny::observeEvent(input$vis, { p <- doc()$panels[[input$vis$id]]; if (!is.null(p)) { p$visible <- isTRUE(input$vis$on); set_panel(p) } })
    shiny::observeEvent(input$blot_del, {
      d <- doc(); if (!(input$blot_del %in% names(d$panels)[-1])) return()
      d$panels[[input$blot_del]] <- NULL; if (identical(sel(), input$blot_del)) sel(names(d$panels)[1]); change(d, boxes = TRUE)
    })

    # ---- Selected image -----------------------------------------------------------------------------
    output$panel_editor <- shiny::renderUI({
      redraw(); sel(); p <- shiny::isolate(cur()); if (is.null(p)) return(shiny::div(class = "hint", "Open an image first."))
      send <- function(f, v = "this.value") .js_event(ns("pedit"), sprintf("{id:'%s', f:'%s', v:%s}", p$id, f, v))
      slow <- function(f) sprintf("var s=this; clearTimeout(s._t); s._t=setTimeout(function(){%s}, 150)", send(f, "s.value"))
      slider <- function(f, label, val) pp_fld(label, shiny::div(class = "lvl",
        shiny::tags$input(type = "range", min = 0, max = 100, step = 0.5, value = val, `aria-label` = label, oninput = slow(f), onchange = send(f))))
      btn <- function(txt, f, v, title) shiny::tags$button(type = "button", class = "cg-btn", title = title, onclick = send(f, v), txt)
      shiny::tagList(
        shiny::div(class = "hint", sprintf("%s · %d × %d px", p$file, p$W, p$H)),
        pp_fld("Side label", shiny::tags$input(type = "text", value = p$label, placeholder = "e.g. anti-HsUCP1", `aria-label` = "Label beside the image",
          style = "width:150px", oninput = slow("label"), onchange = send("label"))),
        pp_fld("Rotate (°)", shiny::tags$input(type = "number", class = "num", step = "0.1", min = "-180", max = "180", value = p$rot, `aria-label` = "Rotation in degrees",
          onchange = send("rot"))),
        shiny::div(class = "row-btns", btn("⟲ 90°", "turn", "-90", "Turn left"), btn("⟳ 90°", "turn", "90", "Turn right"),
                   btn("Mirror", "flip", "1", "Swap left and right")),
        slider("black", "Black point", p$black), slider("white", "White point", p$white),
        shiny::tags$label(class = "chk", shiny::tags$input(type = "checkbox", checked = if (p$invert) NA else NULL, onchange = send("invert", "this.checked")), "Invert"),
        shiny::div(class = "row-btns", btn("Auto contrast", "auto", "1", "Spread the levels over the full range"), btn("Original levels", "levels0", "1", "Undo all contrast changes"),
                   if (!is.null(p$crop)) btn("Remove crop", "crop0", "1", "Show the whole image")),
        shiny::div(class = "hint", "Contrast is a straight-line change to the whole image, as journals require. Say so in the figure legend."))
    })
    shiny::observeEvent(input$pedit, {
      e <- input$pedit; p <- doc()$panels[[e$id]]; if (is.null(p)) return()
      v <- suppressWarnings(as.numeric(e$v)); boxes <- TRUE; key <- paste(e$id, e$f)
      switch(e$f,
        label = { p$label <- as.character(e$v %||% ""); boxes <- FALSE },
        rot = { if (!is.finite(v)) return(); p$rot <- ((v + 180) %% 360) - 180; boxes <- p$rot != v },
        turn = { r <- (p$rot + v) %% 360; p$rot <- if (r > 180) r - 360 else r; if (!is.null(p$crop)) p$crop[3:4] <- p$crop[4:3]; key <- NULL },
        flip = { p$flip <- !p$flip; p$rot <- -p$rot; key <- NULL },
        black = { if (!is.finite(v)) return(); p$black <- min(v, p$white - 1); boxes <- p$black != v },
        white = { if (!is.finite(v)) return(); p$white <- max(v, p$black + 1); boxes <- p$white != v },
        invert = { p$invert <- isTRUE(e$v); boxes <- FALSE },
        auto = { q <- .gel_auto_levels(imgs[[p$id]], p); p$black <- q[1]; p$white <- q[2]; key <- NULL },
        levels0 = { p$black <- 0; p$white <- 100; p$invert <- FALSE; key <- NULL },
        crop0 = { p["crop"] <- list(NULL); key <- NULL })
      set_panel(p, boxes = boxes, key = key)
    })

    # ---- Ladder ------------------------------------------------------------------------------------------
    output$ladder_ui <- shiny::renderUI({
      redraw(); p <- cur(); if (is.null(p)) return(NULL)
      b <- p$ladder$bands; nx <- next_band(p); tl <- tool(); lads <- vapply(GEL_LADDERS, `[[`, "", "name")
      shiny::tagList(
        if (length(doc()$panels) > 1) shiny::div(class = "hint", sprintf("For the selected image: %s", if (nzchar(trimws(p$label))) p$label else p$file)),
        pp_fld("Ladder", shiny::tags$select(`aria-label` = "Ladder", style = "width:150px", onchange = .js_event(ns("lad_type"), "this.value"),
          lapply(names(lads), function(k) shiny::tags$option(value = k, selected = if (k == p$ladder$type) NA else NULL, lads[[k]])))),
        if (p$ladder$type == "custom") pp_fld("kDa", shiny::tags$input(type = "text", style = "width:150px", placeholder = "250, 130, 72, 55 …", `aria-label` = "Ladder kDa, top to bottom",
          value = paste(format(b$mw, trim = TRUE, drop0trailing = TRUE), collapse = ", "), onchange = .js_event(ns("lad_custom"), "this.value"))),
        if (nrow(b)) shiny::div(class = "chips", lapply(seq_len(nrow(b)), function(i) {
          on <- is.finite(b$y[i]); m <- format(b$mw[i], trim = TRUE, drop0trailing = TRUE)
          shiny::span(class = paste("chip", if (on) "on", if (identical(i, nx) && tl == "ladder") "next"),
            shiny::tags$button(type = "button", class = "c", title = if (on) sprintf("Mark %s kDa again", m) else sprintf("Mark %s kDa next", m),
              onclick = .js_event(ns("lad_pick"), i), m),
            if (on) shiny::tags$button(type = "button", class = "x", `aria-label` = sprintf("Unmark %s kDa", m), title = "Unmark", onclick = .js_event(ns("lad_off"), i), "×"))
        })),
        if (nrow(b)) shiny::div(class = "hint", sprintf("%d of %d bands marked. Click a kDa to mark it next.", sum(is.finite(b$y)), nrow(b))),
        if (any(is.finite(b$y))) shiny::div(class = "row-btns", shiny::actionButton(ns("lad_clear"), "Unmark all", class = "cg-btn")))
    })
    reset_active <- function() { a <- active(); a[[sel()]] <- NULL; active(a) }
    shiny::observeEvent(input$lad_type, {
      p <- cur(); if (is.null(p) || is.null(GEL_LADDERS[[input$lad_type]])) return()
      mw <- if (input$lad_type == "custom") p$ladder$bands$mw else GEL_LADDERS[[input$lad_type]]$mw
      p$ladder <- .gel_ladder(input$lad_type, mw, p$ladder$bands); reset_active(); set_panel(p, boxes = TRUE)
    })
    shiny::observeEvent(input$lad_custom, {
      p <- cur(); if (is.null(p) || p$ladder$type != "custom") return()
      mw <- suppressWarnings(as.numeric(unlist(strsplit(gsub("kda", "", input$lad_custom, ignore.case = TRUE), "[,; ]+")))); mw <- mw[is.finite(mw) & mw > 0]
      p$ladder <- .gel_ladder("custom", mw, p$ladder$bands); reset_active(); set_panel(p, boxes = TRUE)
    })
    shiny::observeEvent(input$lad_pick, { a <- active(); a[[sel()]] <- as.integer(input$lad_pick); active(a); shiny::updateRadioButtons(session, "tool", selected = "ladder") })
    shiny::observeEvent(input$lad_off, unmark(sel(), as.integer(input$lad_off)))
    shiny::observeEvent(input$lad_clear, { p <- cur(); p$ladder$bands[, c("x", "y")] <- NA_real_; reset_active(); set_panel(p) })

    # ---- Lanes: spacing and the label table ------------------------------------------------------------------
    shiny::observeEvent(input$fill_go, {
      d <- doc(); L <- .gel_lane_order(d); n <- suppressWarnings(as.integer(input$fill_n))
      if (is.null(L) || nrow(L) < 2) { note("Mark the first and last lane first, with the Lanes tool."); return() }
      if (length(n) != 1 || is.na(n) || n < 2 || n > 60) { note("Total lanes must be between 2 and 60."); return() }
      if (n < nrow(L)) { note(sprintf("There are already %d lanes. Remove some first.", nrow(L))); return() }
      k <- nrow(L); t <- seq(0, 1, length.out = n)           # keep the lanes there are (and their labels), first to last
      at <- round(seq(1, n, length.out = k)); if (k > 2) at <- c(seq_len(k - 1), n)
      ids <- character(n); ids[at] <- L$id; nm <- character(n); nm[at] <- L$name; new <- !nzchar(ids); ids[new] <- vapply(which(new), function(i) uid("l"), "")
      d$lanes <- data.frame(id = ids, x = L$x[1] + t * (L$x[k] - L$x[1]), y = L$y[1] + t * (L$y[k] - L$y[1]), name = nm, stringsAsFactors = FALSE)
      change(d, boxes = TRUE)
    })
    shiny::observeEvent(input$lanes_clear, {
      d <- doc(); if (!nrow(d$lanes)) return()
      d$lanes <- .gel_no_lanes(); for (r in names(d$rows)) d$rows[[r]]$vals <- list(); change(d, boxes = TRUE)
    })
    output$lane_grid <- shiny::renderUI({
      redraw(); d <- shiny::isolate(doc()); L <- .gel_lane_order(d)
      if (is.null(L)) return(shiny::div(class = "ws-empty", shiny::div(shiny::tags$b("No lanes yet"), "Choose the Lanes tool and click the top of each lane.")))
      cell <- function(row, id, v, ph = "", lab) shiny::tags$td(shiny::tags$input(type = "text", value = v, placeholder = ph, `data-row` = row, `data-lane` = id, `aria-label` = lab,
        onchange = .js_event(ns("cell"), "{row:this.dataset.row, lane:this.dataset.lane, v:this.value}")))
      shiny::tags$table(class = "lane-grid", `data-input` = ns("cells"),
        shiny::tags$thead(shiny::tags$tr(shiny::tags$th("Lane"), lapply(seq_len(nrow(L)), function(i) shiny::tags$th(i,
          shiny::tags$button(type = "button", class = "nv-x", title = "Remove this lane", `aria-label` = paste("Remove lane", i), onclick = .js_event(ns("lane_del"), sprintf("'%s'", L$id[i])), "×"))))),
        shiny::tags$tbody(
          shiny::tags$tr(shiny::tags$th("Name"), lapply(seq_len(nrow(L)), function(i) cell("name", L$id[i], L$name[i], i, paste("Name of lane", i)))),
          lapply(names(d$rows), function(r) shiny::tags$tr(
            shiny::tags$th(shiny::div(class = "rt", shiny::tags$input(type = "text", value = d$rows[[r]]$title, placeholder = "e.g. GDP", `aria-label` = "Title of this label row",
              onchange = .js_event(ns("row_title"), sprintf("{id:'%s', v:this.value}", r))),
              shiny::tags$button(type = "button", class = "nv-x", title = "Remove this row", `aria-label` = "Remove this label row", onclick = .js_event(ns("row_del"), sprintf("'%s'", r)), "×"))),
            lapply(seq_len(nrow(L)), function(i) cell(r, L$id[i], d$rows[[r]]$vals[[L$id[i]]] %||% "", "", paste("Label for lane", i)))))))
    })
    put <- function(d, row, lane, v) {
      v <- gsub("[\r\n\t]+", " ", as.character(v %||% ""))
      if (identical(row, "name")) d$lanes$name[d$lanes$id == lane] <- v
      else if (!is.null(d$rows[[row]]) && lane %in% d$lanes$id) d$rows[[row]]$vals[[lane]] <- if (nzchar(v)) v else NULL
      d
    }
    shiny::observeEvent(input$cell, { e <- input$cell; change(put(doc(), e$row, e$lane, e$v)) })
    shiny::observeEvent(input$cells, {                       # several pasted at once
      e <- input$cells; d <- doc(); L <- .gel_lane_order(d); rw <- c("name", names(d$rows)); r0 <- match(e$row, rw); c0 <- match(e$lane, L$id)
      m <- tryCatch(jsonlite::fromJSON(e$m, simplifyVector = FALSE), error = function(x) NULL); if (is.null(m) || is.na(r0) || is.na(c0)) return()
      while (length(rw) < r0 + length(m) - 1) { id <- uid("r"); d$rows[[id]] <- list(title = "", vals = list()); rw <- c(rw, id) }
      for (i in seq_along(m)) for (j in seq_along(m[[i]])) if (c0 + j - 1 <= nrow(L)) d <- put(d, rw[r0 + i - 1], L$id[c0 + j - 1], trimws(m[[i]][[j]]))
      change(d, boxes = TRUE)
      if (max(lengths(m)) > nrow(L) - c0 + 1) note("More labels than lanes: the extra ones were left out.")
    })
    shiny::observeEvent(input$lane_del, drop_lane(input$lane_del))
    shiny::observeEvent(input$row_add, { d <- doc(); d$rows[[uid("r")]] <- list(title = "", vals = list()); change(d, boxes = TRUE) })
    shiny::observeEvent(input$row_del, { d <- doc(); d$rows[[input$row_del]] <- NULL; change(d, boxes = TRUE) })
    shiny::observeEvent(input$row_title, { d <- doc(); e <- input$row_title; if (!is.null(d$rows[[e$id]])) { d$rows[[e$id]]$title <- trimws(e$v %||% ""); change(d) } })

    # ---- Lane highlights -------------------------------------------------------------------------------------------
    output$hl_rows <- shiny::renderUI({
      redraw(); hs <- shiny::isolate(doc()$hl); if (!length(hs)) return(NULL)
      shiny::tagList(lapply(names(hs), function(id) {
        send <- function(f, v) .js_event(ns("hl_set"), sprintf("{id:'%s', f:'%s', v:%s}", id, f, v))
        slow <- function(f) sprintf("var s=this; clearTimeout(s._t); s._t=setTimeout(function(){%s}, 300)", send(f, "s.value"))
        shiny::div(class = "hl-row",
          shiny::tags$input(type = "color", value = hs[[id]]$colour, `aria-label` = "Highlight colour", oninput = slow("colour"), onchange = send("colour", "this.value")),
          shiny::tags$input(type = "text", value = hs[[id]]$spec, placeholder = "e.g. 5-8, 10", `aria-label` = "Lanes to highlight", oninput = slow("spec"), onchange = send("spec", "this.value")),
          shiny::tags$button(type = "button", class = "cg-btn icon", title = "Remove this colour", `aria-label` = "Remove highlight", onclick = .js_event(ns("hl_del"), sprintf("'%s'", id)), "×"))
      }))
    })
    output$hl_note <- shiny::renderUI({
      d <- doc(); L <- .gel_lane_order(d); sp <- vapply(d$hl, `[[`, "", "spec"); if (!any(nzchar(trimws(sp)))) return(NULL)
      if (is.null(L)) return(shiny::div(class = "hint note-w", "There are no lanes yet."))
      bad <- unique(unlist(lapply(sp, function(s) .gel_find_lanes(s, L)$bad)))
      if (length(bad)) shiny::div(class = "hint note-w", paste("No lane matches:", paste(bad, collapse = ", ")))
    })
    shiny::observeEvent(input$hl_set, {
      e <- input$hl_set; d <- doc(); if (is.null(d$hl[[e$id]])) return(); d$hl[[e$id]][[e$f]] <- as.character(e$v); change(d, key = paste("hl", e$id, e$f))
    })
    shiny::observeEvent(input$hl_add, {
      d <- doc(); used <- toupper(vapply(d$hl, `[[`, "", "colour")); col <- setdiff(GEL_HL_COLOURS, used)[1]
      if (is.na(col)) col <- GEL_HL_COLOURS[length(d$hl) %% length(GEL_HL_COLOURS) + 1]
      d$hl[[uid("h_")]] <- list(spec = "", colour = col); change(d, boxes = TRUE)
    })
    shiny::observeEvent(input$hl_del, { d <- doc(); d$hl[[input$hl_del]] <- NULL; change(d, boxes = TRUE) })

    # ---- Status bar ------------------------------------------------------------------------------------------------------
    output$status <- shiny::renderUI({
      d <- doc(); sc <- scene(); p <- if (length(d$panels)) d$panels[[1]] else NULL
      shiny::div(
        shiny::span(shiny::tags$i(class = "dot"), "Ready"),
        if (isTRUE(p$example)) shiny::span("Example data") else NULL,
        if (is.null(p)) shiny::span("No image") else shiny::span(p$file),
        if (!is.null(p)) shiny::span(sprintf("%d lanes · %d ladder bands", nrow(d$lanes), sum(vapply(d$panels, function(x) sum(is.finite(x$ladder$bands$y)), 0L)))),
        if (!is.null(sc)) shiny::span(sprintf("Figure %.0f × %.0f mm", sc$W, sc$H)),
        # Pixels of the scan itself per inch of figure: what limits sharpness.
        if (!is.null(sc) && !is.null(p) && p$visible) shiny::span(sprintf("Gel scan %.0f dpi at this size", .gel_view(p)[3] / (sc$panels[[1]]$w / 25.4))),
        shiny::span("Gels & blots · Annotate · v2 preview"))
    })

    # ---- Export ------------------------------------------------------------------------------------------------------------
    shiny::observeEvent(input$export_open, {
      sc <- scene(); if (is.null(sc)) { note("There is nothing to export yet."); return() }
      shiny::showModal(export_modal(ns, "Export figure", show_range = FALSE, show_size = FALSE,
        extra = pp_fld("Background", shiny::selectInput(ns("exp_bg"), NULL, c("Transparent" = "transparent", "White" = "white"), width = "220px", selectize = FALSE)),
        hint = sprintf("%.0f × %.0f mm, %g pt text, exactly as on screen. Change these under Figure.", sc$W, sc$H, sc$pt)))
    })
    output$exp_go <- shiny::downloadHandler(
      filename = function() ts_filename(if (sum(vapply(doc()$panels, `[[`, TRUE, "visible")) > 1) "gel_western" else "gel_labelled", input$exp_fmt %||% "tiff"),
      content = function(file) {
        sc <- scene(); if (is.null(sc)) stop("Nothing to export.")
        d <- doc(); .gel_export(file, sc, function(id, px) .gel_pixels(imgs[[id]], d$panels[[id]], px),
          input$exp_fmt %||% "tiff", as.numeric(input$exp_dpi %||% 600), input$exp_bg %||% "transparent")
        shiny::removeModal()
      })

    shiny::reactive(list(doc = doc(), scene = scene()))
  })
}
