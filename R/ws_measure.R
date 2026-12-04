################################################################################
#  ws_measure.R  --  Gels & blots: Measure (Dec 2026 redesign)
################################################################################
#
#  One page, two tools, switched from the toolbar:
#    MW estimation    R/ws_mw.R     the ladder, and the size of any band
#    Densitometry     R/ws_dens.R   how much is in a band, lane by lane
#  They replace mod_gel_analysis.R, and share what is here: the open images, their crop
#  and rotation, the lanes and the ladder. Switching keeps all of it.
#
#  Images are opened at full depth (gel_open() in R/gel_image.R) and never changed. Marks
#  are found automatically (R/gel_find.R) and can always be corrected; "By hand" turns
#  the finding off. Everything measured comes from R/gel_measure.R.
#
################################################################################

# The ChemiDoc starts every name with the lab's; the date is what tells them apart.
gm_name <- function(s) sub("^crichton ?lab[ _-]*", "", s, ignore.case = TRUE)
GEL_ROLES <- c("Sample" = "sample", "Ladder" = "ladder", "Standard" = "std", "Leave out" = "off")
.gm_no_lanes <- function() data.frame(id = character(0), x = numeric(0), y = numeric(0), x2 = numeric(0), y2 = numeric(0), w = numeric(0), name = character(0), role = character(0), amount = numeric(0), loaded = numeric(0), total = numeric(0), stringsAsFactors = FALSE)
.gm_no_bands <- function() data.frame(id = character(0), lane = character(0), x = numeric(0), y = numeric(0), auto = logical(0), name = character(0), stringsAsFactors = FALSE)
.gm_no_ladder <- function(type = "precision", mw = GEL_LADDERS[[type]]$mw) data.frame(mw = mw, x = rep(NA_real_, length(mw)), y = rep(NA_real_, length(mw)))
.gm_num <- function(v, lo = -Inf, hi = Inf) { v <- suppressWarnings(as.numeric(v)); if (length(v) == 1 && is.finite(v) && v >= lo && v <= hi) v else NA_real_ }

# The MW | Densitometry switch at the left of each tool's toolbar.
measure_switch <- function(ns, active) {
  b <- function(v, label) shiny::tags$button(type = "button", `aria-pressed` = if (v == active) "true" else "false", onclick = sprintf("Shiny.setInputValue('%s', '%s')", ns("method"), v), label)
  shiny::div(class = "method-sw", role = "group", `aria-label` = "Tool", b("mw", "MW estimation"), b("dens", "Densitometry"))
}
measure_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::div(class = "quant html-fill-item html-fill-container", shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")),
    shiny::conditionalPanel("input.method != 'dens'", ns = ns, class = "html-fill-item html-fill-container", mw_ws_ui(ns("mw"), measure_switch(ns, "mw"))),
    shiny::conditionalPanel("input.method == 'dens'", ns = ns, class = "html-fill-item html-fill-container", style = "display:none", dens_ws_ui(ns("dens"), measure_switch(ns, "dens"))))
}
measure_ws_server <- function(id, dark = shiny::reactive(FALSE), share = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    st <- measure_store(session, share); mw <- mw_ws_server("mw", st, dark); de <- dens_ws_server("dens", st, dark)
    shiny::observeEvent(input$clear, { st$reset(shiny::isolate(st$reset()) + 1L); st$example() }, ignoreInit = TRUE)
    first <- shiny::observe({ first$destroy(); tryCatch(shiny::isolate(st$example()), error = function(e) message("[Measure] example load failed: ", conditionMessage(e))) })
    shiny::reactive(list(method = input$method %||% "mw", doc = st$doc(), mw = mw(), dens = de()))
  })
}

# ==== The store ===========================================================================
# doc: list(im = the images, by id; cur = the one on screen). The pixels are kept apart.
measure_store <- function(session, share = NULL) {
  doc <- shiny::reactiveVal(list(im = list(), cur = NULL)); lane <- shiny::reactiveVal(NULL); n_undo <- shiny::reactiveVal(0L); redraw <- shiny::reactiveVal(0L); reset <- shiny::reactiveVal(0L)
  px <- new.env(parent = emptyenv()); cache <- new.env(parent = emptyenv()); h <- new.env(parent = emptyenv()); h$stack <- list(); h$key <- NULL; h$t <- 0; h$n <- 0L
  uid <- function(p) { h$n <- h$n + 1L; paste0(p, h$n) }; bump <- function() redraw(shiny::isolate(redraw()) + 1L); note <- function(msg, type = "warning") shiny::showNotification(msg, type = type, duration = 7, session = session)
  cur <- function() { d <- doc(); if (is.null(d$cur)) NULL else d$im[[d$cur]] }
  # Every change goes through here, so it can be undone. key: a run of changes to one control is one step.
  change <- function(new, boxes = TRUE, key = NULL) {
    old <- shiny::isolate(doc()); if (identical(new, old)) return(invisible()); now <- as.numeric(Sys.time())
    if (is.null(key) || !identical(key, h$key) || now - h$t > 1.5) h$stack <- c(utils::tail(h$stack, 39), list(old)); h$key <- key; h$t <- now; n_undo(length(h$stack)); doc(new); if (boxes) bump()
  }
  undo <- function() { k <- length(h$stack); if (!k) return(); s <- h$stack[[k]]; h$stack <- h$stack[-k]; h$key <- NULL; n_undo(k - 1L); doc(s); bump() }
  put <- function(r, ...) { d <- shiny::isolate(doc()); d$im[[r$id]] <- r; change(d, ...) }

  # A copy small enough to draw quickly, made once.
  small <- function(id) { k <- paste0("small_", id); if (is.null(px[[k]])) { g <- px[[id]]; px[[k]] <- if (max(g$W, g$H) > 1600) magick::image_resize(g$img, "1600x1600") else g$img }; px[[k]] }

  # ---- Opening --------------------------------------------------------------------------
  record <- function(g, example = FALSE) {
    id <- uid("g"); assign(id, g, envir = px); p <- .gel_panel(id, "Gel", g$W, g$H, g$file, example = example); if (g$kind == "raw") p$black <- gel_auto_levels(g$sig)
    list(id = id, name = g$name, file = g$file, kind = g$kind, what = g$what, exposure = g$exposure, example = example, p = p, lanes = .gm_no_lanes(), ltype = "precision", lad = .gm_no_ladder(), from = "", auto = TRUE, touched = FALSE, found = list(), bands = .gm_no_bands(), most = "1", rows = list(), at = NULL, wells = NULL, front = NULL)
  }
  open <- function(paths, names, example = FALSE) {
    d <- shiny::isolate(doc()); if (length(d$im) && all(vapply(d$im, `[[`, TRUE, "example"))) d <- list(im = list(), cur = NULL); new <- character(0)
    for (i in seq_along(paths)) { G <- tryCatch(gel_open(paths[i], names[i]), error = function(e) e); if (inherits(G, "error")) { note(sprintf("Couldn't open %s: %s.", names[i], sub("[.]$", "", conditionMessage(G))), "error"); next }
      for (g in G) { r <- record(g, example); d$im[[r$id]] <- r; new <- c(new, r$id) } }
    if (!length(new)) return(invisible()); d <- find_all(d, new); best <- new[which.max(vapply(d$im[new], function(r) sum(r$lanes$role == "sample") + (if (nzchar(r$from)) 50 else 0), 0))]; d$cur <- best; change(d); invisible(new)
  }
  # A blot and the photo of its membrane are taken with the camera in one place. The photo goes first: it has the
  # ladder, which also says how wide a lane is.
  photo_of <- function(d, r, ids) { o <- Filter(function(x) x$id != r$id && sum(is.finite(x$lad$y)) >= 5 && !nzchar(x$from) && abs(x$p$W / x$p$H - r$p$W / r$p$H) < 0.01, d$im[ids]); if (length(o) == 1) o[[1]] }
  with_photo <- function(r, o) { r$from <- o$id; w <- o$lanes$w[o$lanes$role == "ladder"]; find(r, width = if (length(w)) w[1] / 1.1 * r$p$W / o$p$W) }
  find_all <- function(d, ids) {
    ids <- ids[order(!grepl("olorim", vapply(d$im[ids], `[[`, "", "what")))]; go <- function(step) { for (i in seq_along(ids)) { step(i); r <- d$im[[ids[i]]]; o <- if (grepl("hemi", r$what)) photo_of(d, r, ids[seq_len(i - 1)]); d$im[[ids[i]]] <<- if (is.null(o)) find(r) else with_photo(r, o) }
      for (i in ids) { r <- d$im[[i]]; if (!nzchar(r$from) && sum(is.finite(r$lad$y)) < 3 && !is.null(o <- photo_of(d, r, ids))) d$im[[i]] <<- with_photo(r, o) } }
    if (length(ids) && !is.null(session$sendProgress)) shiny::withProgress(message = "Finding the ladder and lanes", value = 0.05, session = session, go(function(i) shiny::setProgress((i - 0.5) / length(ids), session = session))) else go(function(i) NULL); d
  }
  # ---- Finding the marks -------------------------------------------------------------------
  # Lanes already named keep their names and settings if they are still there.
  find <- function(r, width = NULL) {
    g <- px[[r$id]]; a <- tryCatch(gel_auto(g, r$p, r$lad$mw, ladder = length(r$lad$mw) > 3 && !nzchar(r$from), width = width), error = function(e) { message("[Measure] finding failed: ", conditionMessage(e)); NULL }); if (is.null(a)) { r$found <- list(failed = TRUE); return(r) }
    L <- a$lanes; old <- r$lanes; N <- .gm_no_lanes(); if (NROW(L)) { N <- data.frame(id = vapply(seq_len(nrow(L)), function(i) uid("l"), ""), L[c("x", "y", "x2", "y2", "w")], name = "", role = ifelse(L$ladder, "ladder", "sample"), amount = NA_real_, loaded = NA_real_, total = NA_real_, stringsAsFactors = FALSE); if (nrow(old)) for (i in seq_len(nrow(N))) { j <- which.min(abs((old$x + old$x2) / 2 - (N$x[i] + N$x2[i]) / 2)); if (abs((old$x[j] + old$x2[j]) / 2 - (N$x[i] + N$x2[i]) / 2) < 0.5 * N$w[i]) N[i, c("id", "name", "amount", "loaded", "total")] <- old[j, c("id", "name", "amount", "loaded", "total")] } }
    r$lanes <- N; if (grepl("olorim", r$what) && any(N$role == "ladder")) r$lanes <- N[N$role == "ladder", , drop = FALSE]        # a photo of a membrane shows only the ladder
    r$lad[, c("x", "y")] <- if (is.null(a$ladder)) NA_real_ else a$ladder[, c("x", "y")]; r$found <- a[c("conf", "gels", "boxes", "tilt")]; r$found$n <- sum(is.finite(r$lad$y)); r$found$lanes <- nrow(N); r$touched <- FALSE; r$rows <- list(); r$at <- NULL; r$bands <- .gm_no_bands()
    if (r$p$rot == 0 && a$turn != 0) { r$p$rot <- a$turn; r$found$turned <- a$turn }
    sample_bands(r)
  }
  again <- function() { r <- cur(); if (is.null(r)) return(); d <- shiny::isolate(doc()); d$im[[r$id]]$auto <- TRUE; o <- if (nzchar(r$from)) d$im[[r$from]]; d$im[[r$id]] <- shiny::withProgress(message = "Finding the ladder and lanes", value = 0.4, session = session, { q <- d$im[[r$id]]; if (is.null(o)) find(q) else with_photo(q, o) }); change(d); f <- d$im[[r$id]]$found; if (!isTRUE(f$n >= 5) && !nzchar(d$im[[r$id]]$from)) note("No ladder could be recognised. Mark it with the Ladder tool.") }

  # ---- Measuring (kept until something it depends on changes) ---------------------------------
  geo <- function(r) paste(r$id, r$p$rot, r$p$flip, paste(round(as.numeric(r$p$crop), 2), collapse = ","))
  profile <- function(r, i) { l <- r$lanes[i, ]; k <- paste(geo(r), paste(round(unlist(l[c("x", "y", "x2", "y2", "w")]), 2), collapse = ",")); if (is.null(cache[[k]])) { if (length(ls(cache)) > 150) rm(list = ls(cache), envir = cache); cache[[k]] <- gel_profile(px[[r$id]], r$p, l) }; cache[[k]] }
  # How thick a band is, in view pixels: about 1.2% of the ladder's length, or of the gel's.
  thick <- function(r) { q <- ladder_view(r); s <- if (sum(is.finite(q)) > 2) diff(range(q, na.rm = TRUE)) else 0.75 * .gel_view(r$p)[4]; max(3, 0.013 * s) }
  # The ladder's bands as heights in this image's view; the ladder may be on another photo of the same membrane.
  ladder_of <- function(r) { o <- if (nzchar(r$from)) shiny::isolate(doc())$im[[r$from]] else NULL; if (is.null(o)) r$lad else { s <- r$p$W / o$p$W; transform(o$lad, x = x * s, y = y * r$p$H / o$p$H) } }
  ladder_view <- function(r) { l <- ladder_of(r); gel_to_view(r$p, l$x, l$y)$y }
  # Where a protein can be: from the top of the ladder to a little below 15 kDa, above the dye front.
  span <- function(r) { l <- ladder_of(r); lv <- gel_to_view(r$p, l$x, l$y)$y; k <- is.finite(lv); if (sum(k) < 3) return(c(0.02, 0.93) * .gel_view(r$p)[4]); len <- diff(range(lv[k])); low <- lv[k & l$mw >= 14.4 & l$mw < 16]; c(min(lv[k]) - 0.03 * len, if (length(low)) low[1] + 0.05 * len else max(lv[k]) + 0.02 * len) }
  # The clearest band, or bands, of each sample lane.
  sample_bands <- function(r, most = r$most) {
    B <- r$bands[!r$bands$auto & !r$bands$lane %in% r$lanes$id[r$lanes$role == "ladder"], , drop = FALSE]; r$most <- most; if (!nrow(r$lanes)) { r$bands <- B; return(r) }; lv <- ladder_view(r); th <- thick(r); rg <- span(r); n <- if (most == "all") 40L else as.integer(most)
    for (i in which(r$lanes$role %in% c("sample", "std"))) { pr <- profile(r, i); b <- gel_bands(pr, th, if (most == "all") 0.06 else 0.12, rg[1], rg[2]); b <- b[b$snr > 7, , drop = FALSE]; if (!nrow(b)) next; b <- b[order(-b$prom), ][seq_len(min(n, nrow(b))), , drop = FALSE]; q <- gel_from_view(r$p, gel_lane_x(r$p, r$lanes[i, ], b$v), b$v); near <- vapply(q$y, function(y) any(B$lane == r$lanes$id[i] & abs(B$y - y) < th), TRUE); if (any(!near)) B <- rbind(B, data.frame(id = vapply(which(!near), function(k) uid("b"), ""), lane = r$lanes$id[i], x = q$x[!near], y = q$y[!near], auto = TRUE, name = "", stringsAsFactors = FALSE)) }
    r$bands <- B; r
  }

  # ---- Between this page and the annotator -------------------------------------------------------
  if (!is.null(share)) shiny::observe({ r <- cur(); share$measure <- if (is.null(r) || r$example) NULL else list(name = r$name, g = px[[r$id]], p = r$p, lanes = r$lanes, lad = r$lad, ltype = r$ltype) })
  take <- function() { s <- if (is.null(share)) NULL else shiny::isolate(share$annotate); if (is.null(s)) return(); d <- shiny::isolate(doc()); if (length(d$im) && all(vapply(d$im, `[[`, TRUE, "example"))) d <- list(im = list(), cur = NULL)
    r <- record(s$g); r$p[c("rot", "flip", "crop")] <- list(s$p$rot, s$p$flip, s$p$crop); r$ltype <- s$ltype; r$lad <- s$lad; r <- find(r); if (sum(is.finite(s$lad$y)) > 2) r$lad <- s$lad; if (nrow(s$lanes) && nrow(r$lanes)) for (i in seq_len(nrow(r$lanes))) { j <- which.min(abs(s$lanes$x - r$lanes$x[i])); if (abs(s$lanes$x[j] - r$lanes$x[i]) < 0.6 * r$lanes$w[i]) r$lanes$name[i] <- s$lanes$name[j] }; d$im[[r$id]] <- r; d$cur <- r$id; change(d) }
  example <- function() { f <- .gel_example("gel_example.tif"); if (is.null(f)) { note("The example image is missing from inst/examples.", "error"); return() }; doc(list(im = list(), cur = NULL)); open(f, "gel_example.tif", TRUE); h$stack <- list(); n_undo(0L); lane(NULL); bump() }
  list(small = small, reset = reset, doc = doc, cur = cur, put = put, change = change, undo = undo, n_undo = n_undo, redraw = redraw, bump = bump, note = note, uid = uid, px = px, lane = lane, open = open, again = again, find = find, profile = profile, thick = thick, span = span, ladder_view = ladder_view, ladder_of = ladder_of, sample_bands = sample_bands, example = example, take = take, share = share)
}

# ==== What both tools show =====================================================================
gm_nav_ui <- function(ns) shiny::tagList(
  shiny::div(class = "nv-head", shiny::span("Images"), shiny::span(shiny::textOutput(ns("n_im"), inline = TRUE))),
  shiny::uiOutput(ns("im_list")),
  shiny::div(class = "nv-open", shiny::fileInput(ns("file"), NULL, multiple = TRUE, accept = GEL_FILES, buttonLabel = "Open…", placeholder = "scn, TIFF, JPEG")),
  shiny::div(class = "nv-links", shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example"), shiny::tags$a(onclick = .js_event(ns("close_all"), "Math.random()"), "Close all")),
  shiny::uiOutput(ns("take_ui")),
  shiny::div(class = "nv-note", "For a blot, open it with the photo of its membrane: the ladder is read from the photo."))
gm_toolbar_l <- function(ns, switch, tools) shiny::tagList(switch, shiny::div(class = "seg", shiny::radioButtons(ns("tool"), NULL, tools, inline = TRUE)), shiny::span(class = "hint", shiny::textOutput(ns("hint"), inline = TRUE)))
gm_image_props <- function(ns) pp_group("Image", shiny::uiOutput(ns("im_ui")))
gm_marks_props <- function(ns) pp_group("Lanes and ladder", shiny::uiOutput(ns("marks_ui")))

# Everything the two tools do the same way. tool_hint: what each tool's own buttons say. click: what a
# click does with them. busy: a click is wanted for something else, whatever the tool. -> list(tool, preview, lane_marks, pick)
gm_common <- function(input, output, session, st, dark, tool_hint, click, moved = function(e, r) FALSE, busy = function() FALSE) {
  ns <- session$ns; tool <- shiny::reactive(input$tool %||% "select"); to_select <- function() shiny::updateRadioButtons(session, "tool", selected = "select"); urls <- new.env(parent = emptyenv()); nxt <- shiny::reactiveVal(NULL)
  shiny::observeEvent(input$file, st$open(input$file$datapath, input$file$name), ignoreInit = TRUE); shiny::observeEvent(input$load_example, st$example(), ignoreInit = TRUE); shiny::observeEvent(input$take, st$take(), ignoreInit = TRUE)
  shiny::observeEvent(input$close_all, { st$change(list(im = list(), cur = NULL)); st$lane(NULL) }, ignoreInit = TRUE)
  shiny::observeEvent(input$undo, st$undo()); shiny::observeEvent(input$canvas_undo, st$undo()); shiny::observe(shinyjs::toggleState("undo", condition = st$n_undo() > 0))

  # ---- Navigator
  output$n_im <- shiny::renderText(length(st$doc()$im))
  output$im_list <- shiny::renderUI({ d <- st$doc(); if (!length(d$im)) return(shiny::div(class = "nv-note", "No image open.")); shiny::tagList(lapply(d$im, function(r) shiny::div(class = paste("nv-row", if (identical(r$id, d$cur)) "sel"), title = r$file, onclick = .js_event(ns("pick"), sprintf("'%s'", r$id)), shiny::span(class = "nm", gm_name(r$name)), if (r$example) shiny::span(class = "tag-example", "EXAMPLE") else shiny::span(class = "mt", if (grepl("hemi", r$what)) "blot" else if (grepl("olorim", r$what)) "photo" else if (r$kind == "raw") "16-bit" else "picture"),
    shiny::tags$button(type = "button", class = "nv-x", title = "Close this image", `aria-label` = paste("Close", r$file), onclick = paste0("event.stopPropagation();", .js_event(ns("close"), sprintf("'%s'", r$id))), "×")))) })
  shiny::observeEvent(input$pick, { d <- st$doc(); if (input$pick %in% names(d$im) && !identical(d$cur, input$pick)) { d$cur <- input$pick; st$doc(d); st$lane(NULL); st$bump() } })
  shiny::observeEvent(input$close, { d <- st$doc(); d$im[[input$close]] <- NULL; for (i in names(d$im)) if (d$im[[i]]$from == input$close) d$im[[i]]$from <- ""; if (identical(d$cur, input$close)) d["cur"] <- list(if (length(d$im)) names(d$im)[1]); st$change(d) })
  output$take_ui <- shiny::renderUI({ s <- if (is.null(st$share)) NULL else st$share$annotate; if (!is.null(s)) shiny::div(class = "nv-links other", shiny::tags$a(onclick = .js_event(ns("take"), "Math.random()"), "Use the gel open in Annotate")) })

  # ---- The picture
  preview <- function(r, whole = FALSE) { p <- r$p; key <- paste(p$id, whole, p$rot, p$flip, if (whole) "" else paste(p$crop, collapse = ","), p$black, p$white, p$invert); if (!is.null(urls[[key]])) return(urls[[key]]$url)
    f <- tempfile(fileext = ".jpg"); on.exit(unlink(f)); magick::image_write(magick::image_convert(.gel_pixels(if (whole || is.null(p$crop)) st$small(r$id) else st$px[[r$id]]$img, p, 1500, whole), depth = 8), f, format = "jpeg", quality = 91); urls$.slot <- ((urls$.slot %||% 0L) %% 14L) + 1L; slot <- urls$.slot; for (k in setdiff(ls(urls), ".slot")) if (identical(urls[[k]]$slot, slot)) rm(list = k, envir = urls)
    u <- session$registerDataObj(paste0("gm_", slot), readBin(f, "raw", file.size(f)), function(data, req) shiny::httpResponse(200L, "image/jpeg", data)) %||% paste0("img:", key); urls[[key]] <- list(url = u, slot = slot); u }
  canvas <- function(marks, guide = NULL) {
    r <- st$cur(); tl <- tool(); if (is.null(r)) return(list(W = 0, msg = "Use Open… or Load example in the navigator."))
    if (tl == "crop") { cv <- .gel_canvas(r$p); k <- 150 / max(cv); v <- .gel_view(r$p); return(list(W = cv[1] * k, H = cv[2] * k, pt = 9, tool = tl, sel = r$id, handles = list(), rects = list(), lines = list(), texts = list(), panels = list(list(id = paste0("whole_", r$id), x = 0, y = 0, w = cv[1] * k, h = cv[2] * k, href = preview(r, TRUE))), crop = list(x = v[1] / cv[1], y = v[2] / cv[2], w = v[3] / cv[1], h = v[4] / cv[2]))) }
    # The margins are fixed, so the picture stays still while it is being marked.
    v <- .gel_view(r$p); k <- 150 / max(v[3:4]); top <- 9; L <- Filter(function(m) m$k == "band" && m$side %in% c("l", "r"), marks); out <- function(s) { a <- vapply(Filter(function(m) m$side == s, L), function(m) if (s == "l") m$x - m$w / 2 else 1 - m$x - m$w / 2, 0); if (length(a)) max(2, 10 - min(a) * v[3] * k) else 2 }; lf <- 10
    list(W = v[3] * k + lf + out("r"), H = v[4] * k + top + 2, pt = 9, tool = tl, sel = r$id, handles = list(), rects = list(), lines = list(), texts = list(), panels = list(list(id = r$id, x = lf, y = top, w = v[3] * k, h = v[4] * k, href = preview(r))), marks = marks, guide = guide)
  }
  # Lanes as marks; fractions of the view.
  lane_marks <- function(r) { v <- .gel_view(r$p); L <- r$lanes; o <- order(L$x); num <- match(seq_len(nrow(L)), o); lapply(seq_len(nrow(L)), function(i) { l <- L[i, ]; a <- gel_to_view(r$p, l$x, l$y); b <- gel_to_view(r$p, l$x2, l$y2); list(k = "lane", id = l$id, x1 = a$x / v[3], y1 = max(0.002, a$y / v[4]), x2 = b$x / v[3], y2 = min(0.998, b$y / v[4]), w = l$w / v[3], s = if (nzchar(l$name)) cpm_short(l$name, 14) else if (l$role == "ladder") "L" else as.character(num[i]), c = if (l$role == "ladder") "ladder" else if (l$role == "off") "off" else "", sel = identical(l$id, st$lane())) }) }
  # The labels go outside the gel: on the right only if the ladder is its last lane.
  ladder_marks <- function(r) { l <- st$ladder_of(r); k <- which(is.finite(l$y)); if (!length(k)) return(list()); v <- .gel_view(r$p); q <- gel_to_view(r$p, l$x, l$y); w <- c(r$lanes$w[r$lanes$role == "ladder"], 0.05 * v[3])[1]; o <- r$lanes[r$lanes$role != "ladder", , drop = FALSE]; sd <- if (nrow(o) && mean(q$x[k]) > max(gel_to_view(r$p, o$x, o$y)$x)) "r" else "l"; lapply(k, function(i) list(k = "band", id = paste0("L", i), x = q$x[i] / v[3], y = q$y[i] / v[4], w = w / v[3], s = format(l$mw[i], trim = TRUE, drop0trailing = TRUE), c = "ladder", side = sd)) }
  next_band <- function(r) { a <- nxt(); y <- r$lad$y; if (!is.null(a) && a <= length(y)) return(a); done <- which(is.finite(y)); free <- setdiff(seq_along(y), done); if (!length(free)) return(NA_integer_); below <- free[free > max(done, 0)]; if (length(below)) below[1] else free[1] }
  # The band a click at height y must be, if the next one down would be out of order (one in the middle was removed).
  fits <- function(r, y) { i <- next_band(r); if (is.na(i) || !is.null(nxt())) return(i); q <- gel_to_view(r$p, r$lad$x, r$lad$y)$y; ok <- function(k) all(q[seq_len(k - 1)] < y, na.rm = TRUE) && all(q[-seq_len(k)] > y, na.rm = TRUE); if (ok(i)) return(i); f <- Filter(ok, which(!is.finite(q))); if (length(f)) f[1] else i }
  lane_at <- function(r, x, v) { if (!nrow(r$lanes)) return(NA_integer_); d <- vapply(seq_len(nrow(r$lanes)), function(i) abs(gel_lane_x(r$p, r$lanes[i, ], v) - x) / r$lanes$w[i], 0); i <- which.min(d); if (d[i] < 0.75) i else NA_integer_ }
  add_lane <- function(r, x) { v <- .gel_view(r$p); L <- r$lanes; y <- if (nrow(L)) { a <- gel_to_view(r$p, L$x, L$y)$y; b <- gel_to_view(r$p, L$x2, L$y2)$y; c(stats::median(a), stats::median(b)) } else c(0.04, 0.97) * v[4]; w <- if (nrow(L)) stats::median(L$w) else 0.055 * v[3]
    dx <- if (nrow(L)) { i <- which.min(abs(L$x - gel_from_view(r$p, x, mean(y))$x)); diff(gel_lane_x(r$p, L[i, ], y)) } else 0; a <- gel_from_view(r$p, x - dx / 2, y[1]); b <- gel_from_view(r$p, x + dx / 2, y[2]); id <- st$uid("l"); r$lanes <- rbind(L, data.frame(id = id, x = a$x, y = a$y, x2 = b$x, y2 = b$y, w = w, name = "", role = "sample", amount = NA_real_, loaded = NA_real_, total = NA_real_, stringsAsFactors = FALSE)); r$touched <- TRUE; st$lane(id); r }
  drop_lane <- function(r, id) { r$lanes <- r$lanes[r$lanes$id != id, , drop = FALSE]; r$bands <- r$bands[r$bands$lane != id, , drop = FALSE]; r$touched <- TRUE; r }

  shiny::observeEvent(input$canvas_evt, {
    e <- input$canvas_evt; r <- st$cur(); if (is.null(r)) return(); n <- function(x) as.numeric(x %||% NA); v <- .gel_view(r$p)
    if (identical(e$type, "crop")) { r$p["crop"] <- list(if (n(e$w) > 0.995 && n(e$h) > 0.995) NULL else .gel_crop_from(r$p, n(e$x), n(e$y), n(e$w), n(e$h))); recut(r); return() }
    if (identical(e$type, "level")) { r$p$rot <- .gel_level(r$p$rot, n(e$dx), n(e$dy)); st$put(r); to_select(); return() }
    if (identical(e$type, "pick")) { if (identical(e$k, "lane")) st$lane(e$id) else { if (!is.null(e$lane)) st$lane(e$lane); moved(e, r) }; return() }
    if (identical(e$type, "remove")) { if (identical(e$k, "lane")) st$put(drop_lane(r, e$id)) else if (grepl("^L[0-9]+$", e$id) && !nzchar(r$from)) { r$lad[as.integer(sub("L", "", e$id)), c("x", "y")] <- NA_real_; r$touched <- TRUE; st$put(r) } else moved(e, r); return() }
    if (identical(e$type, "move")) {
      if (identical(e$k, "lane")) { i <- match(e$id, r$lanes$id); if (is.na(i)) return(); d <- n(e$u) * v[3]; a <- gel_to_view(r$p, r$lanes$x[i], r$lanes$y[i]); b <- gel_to_view(r$p, r$lanes$x2[i], r$lanes$y2[i]); a <- gel_from_view(r$p, a$x + d, a$y); b <- gel_from_view(r$p, b$x + d, b$y); r$lanes[i, c("x", "y", "x2", "y2")] <- c(a$x, a$y, b$x, b$y); r$touched <- TRUE; st$lane(e$id); st$put(r) }
      else if (grepl("^L[0-9]+$", e$id %||% "")) { if (nzchar(r$from)) { st$note("This ladder is on another photo. Open that one to move it."); st$bump(); return() }; i <- as.integer(sub("L", "", e$id)); q <- gel_to_view(r$p, r$lad$x[i], r$lad$y[i]); q <- gel_from_view(r$p, q$x, n(e$v) * v[4]); r$lad[i, c("x", "y")] <- c(q$x, q$y); r$touched <- TRUE; st$put(r) } else moved(e, r)
      return() }
    if (identical(e$type, "click")) { x <- n(e$u) * v[3]; y <- n(e$v) * v[4]; if (busy()) { click(e, r, x, y, lane_at(r, x, y)); return() }
      switch(tool(),
        lanes = st$put(add_lane(r, x)),
        ladder = { if (nzchar(r$from)) r$from <- ""; i <- fits(r, y); if (is.na(i)) { st$note("Every band is marked. Click a kDa under Lanes and ladder to mark it again.", "message"); return() }; j <- lane_at(r, x, y); if (!is.na(j)) { y <- gel_snap(st$profile(r, j), y, 1.6 * st$thick(r)); x <- gel_lane_x(r$p, r$lanes[j, ], y); if (!any(r$lanes$role == "ladder")) r$lanes$role[j] <- "ladder" }; q <- gel_from_view(r$p, x, y); r$lad[i, c("x", "y")] <- c(q$x, q$y); r$touched <- TRUE; nxt(NULL); st$put(st$sample_bands(r)) },
        { j <- lane_at(r, x, y); if (!click(e, r, x, y, j) && !is.na(j)) st$lane(r$lanes$id[j]) }); return() }
    click(e, r, n(e$u) * v[3], NA, NA)
  })
  # After a crop: look again, unless marks were put right by hand.
  recut <- function(r) { if (r$auto && !r$touched) { d <- shiny::isolate(st$doc()); r$lad[, c("x", "y")] <- NA_real_; shiny::withProgress(message = "Finding the ladder and lanes", value = 0.5, r <- st$find(r)) }; st$put(r); to_select() }

  output$hint <- shiny::renderText({ r <- st$cur(); if (is.null(r)) return(""); switch(tool(), crop = "Drag a box round one gel, or drag its edges", level = "Draw a line along something that should be level or upright", lanes = "Click each lane · drag its arrow to move it", ladder = { i <- next_band(r); if (is.na(i)) "All marked · drag one to move it" else sprintf("Click the %s kDa band", format(r$lad$mw[i], trim = TRUE)) }, tool_hint(tool())) })

  # ---- Properties both have
  output$im_ui <- shiny::renderUI({ st$redraw(); r <- shiny::isolate(st$cur()); st$doc()$cur; if (is.null(r)) return(shiny::div(class = "hint", "Open an image first.")); p <- r$p; send <- function(f, v = "this.value") .js_event(ns("ied"), sprintf("{f:'%s', v:%s}", f, v)); btn <- function(t, f, v = "1", title = NULL) shiny::tags$button(type = "button", class = "cg-btn", title = title, onclick = send(f, v), t)
    sl <- function(f, lab, val) pp_fld(lab, shiny::div(class = "lvl", shiny::tags$input(type = "range", min = 0, max = 100, step = 0.5, value = val, `aria-label` = lab, oninput = sprintf("var s=this; clearTimeout(s._t); s._t=setTimeout(function(){%s}, 180)", send(f, "s.value")), onchange = send(f))))
    shiny::tagList(shiny::div(class = "hint", paste(c(r$file, sprintf("%d × %d px", r$p$W, r$p$H), if (is.finite(r$exposure)) sprintf("%s s exposure", format(signif(r$exposure, 3)))), collapse = " · ")),
      pp_fld("Rotate (°)", shiny::tags$input(type = "number", class = "num", step = "0.1", min = "-180", max = "180", value = p$rot, `aria-label` = "Rotation in degrees", onchange = send("rot"))),
      shiny::div(class = "row-btns", btn("⟲ 90°", "turn", "-90", "Turn left"), btn("⟳ 90°", "turn", "90", "Turn right"), btn("Mirror", "flip", "1", "Swap left and right"), if (!is.null(p$crop)) btn("Remove crop", "crop0")),
      sl("black", "Darker", p$black), sl("white", "Lighter", 100 - p$white), shiny::div(class = "hint", "For viewing only: measurements use the image's own numbers.")) })
  shiny::observeEvent(input$ied, { e <- input$ied; r <- st$cur(); if (is.null(r)) return(); p <- r$p; v <- suppressWarnings(as.numeric(e$v)); key <- paste(r$id, e$f); boxes <- TRUE
    switch(e$f, rot = { if (!is.finite(v)) return(); p$rot <- ((v + 180) %% 360) - 180 }, turn = { q <- (p$rot + v) %% 360; p$rot <- if (q > 180) q - 360 else q; if (!is.null(p$crop)) p$crop[3:4] <- p$crop[4:3]; key <- NULL }, flip = { p$flip <- !p$flip; p$rot <- -p$rot; key <- NULL }, black = { if (!is.finite(v)) return(); p$black <- min(v, p$white - 1); boxes <- FALSE }, white = { if (!is.finite(v)) return(); p$white <- max(100 - v, p$black + 1); boxes <- FALSE }, crop0 = { p["crop"] <- list(NULL); r$p <- p; recut(r); return() })
    r$p <- p; if (e$f == "turn" && r$auto && !r$touched) recut(r) else st$put(r, boxes = boxes, key = key) })

  output$marks_ui <- shiny::renderUI({ st$redraw(); nxt(); d <- st$doc(); r <- shiny::isolate(st$cur()); if (is.null(r)) return(NULL); b <- r$lad; nx <- next_band(r); tl <- tool(); lads <- vapply(GEL_LADDERS, `[[`, "", "name"); oth <- Filter(function(o) o$id != r$id && sum(is.finite(o$lad$y)) >= 3, d$im)
    shiny::tagList(
      pp_fld("Marks", shiny::div(class = "method-sw", lapply(c("Automatic" = "auto", "By hand" = "hand"), function(v) shiny::tags$button(type = "button", `aria-pressed` = if ((v == "auto") == r$auto) "true" else "false", onclick = .js_event(ns("marks"), sprintf("'%s'", v)), if (v == "auto") "Automatic" else "By hand")))),
      shiny::div(class = "hint", if (r$auto) "Found for you. Drag a mark to move it, double-click to remove it, or add your own with the tools above." else "Use the Ladder and Lanes tools above."),
      if (r$auto) shiny::div(class = "row-btns", shiny::tags$button(type = "button", class = "cg-btn", title = "Replaces the marks there are", onclick = .js_event(ns("again"), "Math.random()"), "Find again"), if (gel_box_small(r$p, r$found$boxes)) shiny::tags$button(type = "button", class = "cg-btn", onclick = .js_event(ns("gel_box"), 1), "Crop to the gel")),
      if (length(oth)) pp_fld("Ladder from", shiny::tags$select(`aria-label` = "Image the ladder is read from", style = "width:150px", onchange = .js_event(ns("from"), "this.value"), shiny::tags$option(value = "", selected = if (!nzchar(r$from)) NA, "This image"), lapply(oth, function(o) shiny::tags$option(value = o$id, selected = if (identical(r$from, o$id)) NA, cpm_short(gm_name(o$name), 28))))),
      if (!nzchar(r$from)) shiny::tagList(
        pp_fld("Ladder", shiny::tags$select(`aria-label` = "Ladder", style = "width:150px", onchange = .js_event(ns("lad_type"), "this.value"), lapply(names(lads), function(k) shiny::tags$option(value = k, selected = if (k == r$ltype) NA else NULL, lads[[k]])))),
        if (r$ltype == "custom") pp_fld("kDa", shiny::tags$input(type = "text", style = "width:150px", placeholder = "250, 130, 72, 55 …", `aria-label` = "Ladder kDa, top to bottom", value = paste(format(b$mw, trim = TRUE, drop0trailing = TRUE), collapse = ", "), onchange = .js_event(ns("lad_custom"), "this.value"))),
        if (nrow(b)) shiny::div(class = "chips", lapply(seq_len(nrow(b)), function(i) { on <- is.finite(b$y[i]); m <- format(b$mw[i], trim = TRUE, drop0trailing = TRUE); shiny::span(class = paste("chip", if (on) "on", if (identical(i, nx) && tl == "ladder") "next"), shiny::tags$button(type = "button", class = "c", title = if (on) sprintf("Mark %s kDa again", m) else sprintf("Mark %s kDa next", m), onclick = .js_event(ns("lad_pick"), i), m), if (on) shiny::tags$button(type = "button", class = "x", `aria-label` = sprintf("Unmark %s kDa", m), title = "Unmark", onclick = .js_event(ns("lad_off"), i), "×")) })),
        if (sum(is.finite(b$y)) > 1) shiny::div(class = "row-btns", shiny::tags$button(type = "button", class = "cg-btn", title = "The top band marked is really the one below", onclick = .js_event(ns("lad_shift"), 1), "Shift kDa down"), shiny::tags$button(type = "button", class = "cg-btn", title = "The top band marked is really the one above", onclick = .js_event(ns("lad_shift"), -1), "Shift kDa up"))),
      pp_fld("Lane width", shiny::tags$input(type = "range", min = 30, max = 160, step = 2, value = round(100 * stats::median(c(r$lanes$w, NA), na.rm = TRUE) / (r$w0 %||% stats::median(c(r$lanes$w, 1), na.rm = TRUE))), `aria-label` = "Lane width", style = "width:120px", onchange = .js_event(ns("lane_w"), "this.value"))),
      pp_fld("Lanes in all", shiny::div(class = "rng", shiny::tags$input(type = "number", id = ns("fill_n_box"), class = "num", min = 2, max = 60, value = max(2, nrow(r$lanes)), style = "width:56px", `aria-label` = "Number of lanes"), shiny::tags$button(type = "button", class = "cg-btn", onclick = .js_event(ns("fill"), sprintf("document.getElementById('%s').value", ns("fill_n_box"))), "Space evenly"))),
      shiny::div(class = "hint", "Space evenly keeps the first and last lane and puts the rest between them.")) })
  shiny::observeEvent(input$marks, { r <- st$cur(); if (is.null(r)) return(); if (input$marks == "auto") { if (!r$auto) st$again() } else if (r$auto) { r$auto <- FALSE; if (!r$touched) { r$lanes <- .gm_no_lanes(); r$lad[, c("x", "y")] <- NA_real_; r$bands <- .gm_no_bands(); r$rows <- list(); r$at <- NULL }; r$found <- list(); st$put(r); shiny::updateRadioButtons(session, "tool", selected = "ladder") } })
  shiny::observeEvent(input$again, st$again())
  shiny::observeEvent(input$from, { r <- st$cur(); if (is.null(r)) return(); r$from <- input$from; st$put(st$sample_bands(r)) })
  relad <- function(r, mw) { o <- r$lad; n <- min(nrow(o), length(mw)); r$lad <- .gm_no_ladder(mw = mw); if (r$auto && !r$touched) { q <- st$find(r); if (sum(is.finite(q$lad$y)) >= 4) return(q) }; if (n) r$lad[seq_len(n), c("x", "y")] <- o[seq_len(n), c("x", "y")]; r }
  shiny::observeEvent(input$lad_type, { r <- st$cur(); if (is.null(r) || is.null(GEL_LADDERS[[input$lad_type]])) return(); r$ltype <- input$lad_type; st$put(if (r$ltype == "custom") r else relad(r, GEL_LADDERS[[r$ltype]]$mw)) })
  shiny::observeEvent(input$lad_custom, { r <- st$cur(); mw <- suppressWarnings(as.numeric(unlist(strsplit(gsub("kda", "", input$lad_custom, ignore.case = TRUE), "[,; ]+")))); mw <- sort(mw[is.finite(mw) & mw > 0], decreasing = TRUE); if (length(mw)) st$put(relad(r, mw)) })
  shiny::observeEvent(input$lad_pick, { nxt(as.integer(input$lad_pick)); shiny::updateRadioButtons(session, "tool", selected = "ladder") })
  shiny::observeEvent(input$lad_off, { r <- st$cur(); r$lad[as.integer(input$lad_off), c("x", "y")] <- NA_real_; r$touched <- TRUE; st$put(r) })
  shiny::observeEvent(input$lad_shift, { r <- st$cur(); s <- as.integer(input$lad_shift); b <- r$lad; n <- nrow(b); i <- seq_len(n) - s; q <- b[ifelse(i >= 1 & i <= n, i, NA), c("x", "y")]; if (sum(is.finite(q$y)) < 2) return(); r$lad$x <- q$x; r$lad$y <- q$y; r$touched <- TRUE; st$put(r) })
  shiny::observeEvent(input$lane_w, { r <- st$cur(); v <- .gm_num(input$lane_w, 10, 300); if (is.null(r) || is.na(v) || !nrow(r$lanes)) return(); r$w0 <- r$w0 %||% stats::median(r$lanes$w); r$lanes$w <- r$w0 * v / 100; st$put(r, key = "w") })
  shiny::observeEvent(input$fill, { r <- st$cur(); n <- .gm_num(input$fill, 2, 60); if (is.null(r) || nrow(r$lanes) < 2 || is.na(n)) { st$note("Mark the first and last lane first."); return() }; L <- r$lanes[order(r$lanes$x), ]; k <- nrow(L); t <- seq(0, 1, length.out = n); z <- function(a, b) a + t * (b - a); N <- data.frame(id = vapply(t, function(i) st$uid("l"), ""), x = z(L$x[1], L$x[k]), y = z(L$y[1], L$y[k]), x2 = z(L$x2[1], L$x2[k]), y2 = z(L$y2[1], L$y2[k]), w = min(stats::median(L$w), 0.92 * abs(L$x[k] - L$x[1]) / (n - 1)), name = "", role = "sample", amount = NA_real_, loaded = NA_real_, total = NA_real_, stringsAsFactors = FALSE)
    for (i in seq_len(k)) { j <- which.min(abs(N$x - L$x[i])); if (abs(N$x[j] - L$x[i]) < 0.5 * N$w[j]) N[j, c("id", "name", "role", "amount", "loaded", "total")] <- L[i, c("id", "name", "role", "amount", "loaded", "total")] }; r$lanes <- N; r$touched <- TRUE; r$bands <- r$bands[r$bands$lane %in% N$id, , drop = FALSE]; st$put(st$sample_bands(r)) })
  shiny::observeEvent(input$led, { e <- input$led; r <- st$cur(); i <- match(e$id, r$lanes$id); if (is.na(i)) return(); v <- trimws(as.character(e$v %||% "")); if (e$f == "name") r$lanes$name[i] <- v else if (e$f == "role") { if (v == "ladder") r$lanes$role[r$lanes$role == "ladder"] <- "sample"; r$lanes$role[i] <- v; r <- st$sample_bands(r) } else if (e$f %in% c("amount", "loaded", "total")) { n <- .gm_num(v, 0); if (nzchar(v) && is.na(n)) { st$note("Enter a number, 0 or above."); st$bump(); return() }; r$lanes[[e$f]][i] <- n } else if (e$f == "del") r <- drop_lane(r, e$id); st$lane(e$id); st$put(r) })
  shiny::observeEvent(input$gel_box, { r <- st$cur(); b <- r$found$boxes[[as.integer(input$gel_box)]]; if (is.null(b)) return(); v <- .gel_view(r$p); m <- gel_from_view(r$p, (b[["x"]] + b[["w"]] / 2) * v[3], (b[["y"]] + b[["h"]] / 2) * v[4]); r$p$crop <- c(m$x, m$y, b[["w"]] * v[3], b[["h"]] * v[4]); r$touched <- FALSE; recut(r) })
  # What is worth saying about how the marks were found.
  found_note <- function(r) { f <- r$found; if (length(f$boxes) > 1) return(shiny::tagList(shiny::span(class = "note-w", sprintf("There are %d gels in this photo. Crop to one:", length(f$boxes))), lapply(seq_along(f$boxes), function(i) shiny::tags$button(type = "button", class = "cg-btn", onclick = .js_event(ns("gel_box"), i), paste("Gel", i)))))
    if (r$auto && isTRUE(f$turned != 0)) shiny::span(class = "note-m", sprintf("straightened by %g°", abs(f$turned))) }
  status <- function(extra) shiny::renderUI({ r <- st$cur(); shiny::div(shiny::span(shiny::tags$i(class = "dot"), "Ready"), if (isTRUE(r$example)) shiny::span("Example data"), if (is.null(r)) shiny::span("No image") else shiny::span(r$file), if (!is.null(r)) shiny::span(sprintf("%d lanes · %s", nrow(r$lanes), if (r$kind == "raw") "16-bit data" else "picture, 8-bit")), shiny::span(extra)) })
  list(tool = tool, to_select = to_select, canvas = canvas, lane_marks = lane_marks, ladder_marks = ladder_marks, lane_at = lane_at, found_note = found_note, status = status, next_band = next_band)
}
# The gel with its marks, for export.
gm_gel_plot <- function(img, r, marks, pt, names = TRUE) {
  v <- .gel_view(r$p); a <- grDevices::as.raster(magick::image_convert(.gel_pixels(img, r$p, 2400), depth = 8)); H <- v[4]; W <- v[3]; g <- ggplot2::ggplot() + ggplot2::annotation_raster(a, 0, W, -H, 0); col <- c(ladder = "#A8360A", sample = "#0B6B49", faint = "#0B6B49"); L <- Filter(function(m) m$k == "lane", marks); B <- Filter(function(m) m$k == "band", marks); X <- Filter(function(m) m$k == "box", marks)
  if (length(B)) { b <- data.frame(x = vapply(B, `[[`, 0, "x") * W, y = -vapply(B, `[[`, 0, "y") * H, w = vapply(B, `[[`, 0, "w") * W, s = vapply(B, `[[`, "", "s"), c = unname(col[vapply(B, `[[`, "", "c")]), l = vapply(B, function(m) m$side, "")); g <- g + ggplot2::geom_segment(data = b, ggplot2::aes(x = x - w / 2, xend = x + w / 2, y = y, yend = y), colour = b$c, linewidth = 0.45) + ggplot2::geom_label(data = b, ggplot2::aes(x = x + ifelse(l == "l", -1, ifelse(l == "r", 1, 0)) * (w / 2 + 0.004 * W), y = y + ifelse(l == "t", 0.008 * H, 0), label = s, hjust = ifelse(l == "l", 1, ifelse(l == "r", 0, 0.5)), vjust = ifelse(l == "t", 0, 0.5)), colour = b$c, size = pt * 0.85 / ggplot2::.pt, label.size = 0, label.padding = ggplot2::unit(0.6, "pt"), fill = grDevices::adjustcolor("white", 0.82)) }
  if (length(X)) { b <- data.frame(x = vapply(X, `[[`, 0, "x") * W, y = -vapply(X, `[[`, 0, "y") * H, w = vapply(X, `[[`, 0, "w") * W, h = vapply(X, `[[`, 0, "h") * H, c = ifelse(vapply(X, `[[`, "", "c") == "cut", "#C83C28", "#0B6B49")); g <- g + ggplot2::geom_rect(data = b, ggplot2::aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2), fill = NA, colour = b$c, linewidth = 0.35) }
  if (names && length(L)) { b <- data.frame(x = vapply(L, `[[`, 0, "x1") * W, s = vapply(L, `[[`, "", "s")); long <- max(nchar(b$s)) > 4; g <- g + ggplot2::geom_text(data = b, ggplot2::aes(x = x, y = 0.012 * H, label = s), angle = if (long) 45 else 0, hjust = if (long) 0 else 0.5, vjust = 0, size = pt * 0.95 / ggplot2::.pt) }
  out <- function(s) { a <- vapply(Filter(function(m) identical(m$side, s), B), function(m) if (s == "l") m$x - m$w / 2 else 1 - m$x - m$w / 2, 0); if (length(a)) max(0.02, 0.085 - min(a)) else 0.02 }
  g + ggplot2::coord_fixed(xlim = c(-out("l"), 1 + max(out("r"), if (names && length(L) && max(nchar(vapply(L, `[[`, "", "s"))) > 4) 0.08 else 0.02)) * W, ylim = c(-H, if (names && length(L)) (if (max(nchar(vapply(L, `[[`, "", "s"))) > 4) 0.2 else 0.06) * H else 0), expand = FALSE, clip = "off") + ggplot2::theme_void(base_size = pt) + ggplot2::theme(plot.margin = ggplot2::margin(4, 4, 4, 4))
}
gm_input <- function(ns, id, f, v, type = "text", ph = "", lab = "") shiny::tags$input(type = type, value = if (length(v) && !is.na(v)) v, placeholder = ph, `aria-label` = lab, step = if (type == "number") "any", min = if (type == "number") 0, onclick = "event.stopPropagation()", onchange = .js_event(ns("led"), sprintf("{id:'%s', f:'%s', v:this.value}", id, f)))
gm_role <- function(ns, id, v, roles = GEL_ROLES) shiny::tags$select(`aria-label` = "What this lane is", onclick = "event.stopPropagation()", onchange = .js_event(ns("led"), sprintf("{id:'%s', f:'role', v:this.value}", id)), lapply(names(roles), function(k) shiny::tags$option(value = roles[[k]], selected = if (identical(roles[[k]], v)) NA else NULL, k)))
