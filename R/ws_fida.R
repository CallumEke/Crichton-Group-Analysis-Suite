################################################################################
#  ws_fida.R  --  FIDA: three tools over one set of runs (Dec 2026)
################################################################################
#
#  Three tools with a tab each, and a switch between them at the left of all three:
#    Peak fitting     R/ws_fida_fit.R    fit each run's peak and check it
#    Peak plotting    R/ws_fida_plot.R   the Taylorgram figure, repeats averaged
#    Binding curve    R/ws_fida_bind.R   Rh against concentration, and Kd
#
#  They share what is here: the open runs, the samples they group into, the fit
#  settings and the fits themselves. So a peak fitted in the first tool is already
#  there to plot in the second and to build a curve from in the third, with nothing
#  to transfer; switching tool keeps all of it. The same runs can instead come with
#  the instrument's auto report, and the binding curve will also take a table typed
#  or pasted in, so none of the three needs the other two.
#
#  Reading runs and reports, fitting peaks and fitting binding curves, and what each
#  was checked against: R/fida.R.
#
################################################################################

# The page of one tool. which: "fit", "plot" or "bind". The button "Reset tool"
# presses is on the first page, and resets what all three share.
fida_page <- function(id, which) {
  ns <- shiny::NS(id); sw <- cg_tool_switch(c("FIDAFIT", "FIDAPLOT", "FIDABIND"), c(fit = "FIDAFIT", plot = "FIDAPLOT", bind = "FIDABIND")[[which]], "Tool")
  body <- switch(which, plot = fida_plot_ui(ns("plot"), sw), bind = fida_bind_ui(ns("bind"), sw), fida_fit_ui(ns("fit"), sw))
  if (which != "fit") body else shiny::div(class = "quant html-fill-item html-fill-container", shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")), body)
}

fida_ws_server <- function(id, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    st <- fida_store(session)
    ft <- fida_fit_server("fit", st, dark); pl <- fida_plot_server("plot", st, dark); bd <- fida_bind_server("bind", st, dark)
    shiny::observeEvent(input$clear, { st$reset(); st$example() }, ignoreInit = TRUE)
    first <- shiny::observe({ first$destroy(); tryCatch(shiny::isolate(st$example()), error = function(e) message("[FIDA] example load failed: ", conditionMessage(e))) })
    shiny::reactive(list(files = st$files(), groups = st$groups(), bind = bd()))
  })
}

# ==== The store ===========================================================================
#  files:  id -> list(id, file, t, y, s (smoothed), note, use, fit, conc, unit, name,
#          base, when, key). A run the report has a fit for but that isn't open has no
#          t, y or s until it is.
#  groups: id -> list(id, key, on, label ("" = automatic), col ("" = automatic)), in
#          legend order. One group is one sample: the runs whose names match.
#  set:    the fit settings, which the Peak fitting tool owns and the other two read
#          (fida_set0). from and to are the two markers, NA where automatic.
fida_set0 <- function() list(src = "report", species = "one", from = NA_real_, to = NA_real_, frac = 0.5,
                             diam = NA_real_, temp = NA_real_, eta = NA_real_, vc = TRUE, trref = FIDA$trref,
                             base = c(NA_real_, NA_real_), despike = TRUE, r2min = 0.99)
fida_store <- function(session) {
  files <- shiny::reactiveVal(list()); groups <- shiny::reactiveVal(list())
  sel <- shiny::reactiveVal(NULL); is_ex <- shiny::reactiveVal(FALSE); made <- 0L
  set <- shiny::reactiveVal(fida_set0())
  sp_cache <- new.env(parent = emptyenv())   # each run's spikes: its trace never changes once open
  note <- function(x, type = "warning") shiny::showNotification(x, type = type, duration = 9, session = session)
  has_trace <- function(f) length(f$t) > 0
  has_fit <- function(f) !is.null(f$fit)
  fname <- function(x) gsub("Âµ", "µ", basename(x), fixed = TRUE)
  same_run <- function(f, file, nm) identical(fname(f$file), fname(file)) ||
    (is.finite(as.numeric(nm$when)) && identical(f$key, nm$key) && identical(as.numeric(f$when), as.numeric(nm$when)))

  # A sample's runs, in the order they were made.
  runs_of <- function(g, F, used = TRUE) {
    f <- Filter(function(x) identical(x$key, g$key) && (!used || isTRUE(x$use)), F); if (!length(f)) return(list())
    w <- vapply(f, function(x) { v <- as.numeric(x$when); if (is.finite(v)) v else Inf }, 0)
    f[order(w, vapply(f, `[[`, "", "file"))]
  }
  order_groups <- function(G, F) {
    if (length(G) < 2) return(G)
    first <- lapply(G, function(g) runs_of(g, F, FALSE)[[1]])
    b <- vapply(first, `[[`, "", "base"); m <- vapply(first, function(f) { v <- fida_molar(f$conc, f$unit); if (is.finite(v)) v else if (is.finite(f$conc)) f$conc else Inf }, 0)
    G[order(match(b, unique(b)), m)]
  }

  # ---- Opening and closing ------------------------------------------------------------
  open <- function(q, example = FALSE) {
    F <- files(); G <- groups(); if (example || isTRUE(is_ex())) { F <- list(); G <- list() }   # the example makes way for your own runs
    bad <- character(0); dup <- 0L; refit <- 0L; new <- character(0)
    add_group <- function(nm) if (!any(vapply(G, function(g) identical(g$key, nm$key), TRUE))) {
      made <<- made + 1L; gid <- paste0("g", made)
      G[[gid]] <<- list(id = gid, key = nm$key, on = !grepl("^wash$", nm$base, ignore.case = TRUE), label = "", col = "")
    }
    rep <- vapply(q$datapath, function(p) isTRUE(tryCatch(fida_is_report(p), error = function(e) FALSE)), TRUE)
    for (i in which(!rep)) {
      r <- tryCatch(fida_read(q$datapath[i]), error = function(e) e)
      if (inherits(r, "error")) { bad <- c(bad, sprintf("%s: %s", q$name[i], conditionMessage(r))); next }
      if (any(vapply(F, function(f) identical(f$file, q$name[i]) && identical(f$y, r$y), TRUE))) { dup <- dup + 1L; next }
      nm <- fida_name(q$name[i])
      wait <- Find(function(f) !has_trace(f) && same_run(f, q$name[i], nm), F)          # a report's fit was waiting for this run
      if (!is.null(wait)) { wait[c("file", "t", "y", "s", "note")] <- list(q$name[i], r$t, r$y, fida_smooth(r$y), r$note); F[[wait$id]] <- wait; new <- c(new, wait$id); next }
      made <<- made + 1L; id <- paste0("f", made); new <- c(new, id)
      F[[id]] <- c(list(id = id, file = q$name[i], t = r$t, y = r$y, s = fida_smooth(r$y), note = r$note, use = TRUE, fit = NULL), nm)
      add_group(nm)
    }
    # A run stopped early would cut its sample's average short (repeats are averaged as far
    # as the shortest goes), so one less than half as long as the sample's longest is left out.
    short <- character(0)
    for (g in G) {
      r <- Filter(has_trace, runs_of(g, F, FALSE)); if (length(r) < 2) next; len <- vapply(r, function(x) max(x$t), 0)
      for (j in which(len < 0.5 * max(len))) if (r[[j]]$id %in% new) {
        F[[r[[j]]$id]]$use <- FALSE
        short <- c(short, sprintf("%s%s (%s s long)", r[[j]]$name, if (is.finite(as.numeric(r[[j]]$when))) format(r[[j]]$when, " at %H:%M") else "", round(len[j] * 60)))
      }
    }
    for (i in which(rep)) {
      R <- tryCatch(fida_report(q$datapath[i], q$name[i]), error = function(e) e)
      if (inherits(R, "error")) { bad <- c(bad, sprintf("%s: %s", q$name[i], conditionMessage(R))); next }
      for (fit in R) {
        nm <- fida_name(fit$file); hit <- Find(function(f) same_run(f, fit$file, nm), F)
        if (!is.null(hit)) { if (has_fit(hit)) refit <- refit + 1L; hit$fit <- fit; F[[hit$id]] <- hit; next }
        made <<- made + 1L; id <- paste0("f", made)
        F[[id]] <- c(list(id = id, file = fit$file, t = NULL, y = NULL, s = NULL, note = "", use = TRUE, fit = fit), nm)
        add_group(nm)
      }
    }
    G <- order_groups(G, F); files(F); groups(G); is_ex(example && length(F) > 0)
    if (!isTRUE(sel() %in% names(G))) sel(if (length(G)) names(G)[1])
    if (length(bad)) note(paste0("Couldn't open ", paste(bad, collapse = "; "), "."), "error")
    if (dup) note(sprintf("%d file%s already open.", dup, if (dup == 1) " was" else "s were"), "message")
    if (length(short)) note(sprintf("Left out, as stopped early: %s. Tick it in the list to use it.", paste(short, collapse = "; ")), "message")
    if (refit) note(sprintf("%d run%s already had a fit: the newer report's %s used.", refit, if (refit == 1) "" else "s", if (refit == 1) "is" else "are"), "message")
  }
  example <- function() {
    d <- cpm_example_path("fida"); if (is.null(d)) return(note("The example files are missing from inst/examples.", "error"))
    f <- list.files(d, "[.]txt$", full.names = TRUE); open(data.frame(name = basename(f), datapath = f, stringsAsFactors = FALSE), TRUE)
  }
  close_all <- function() { files(list()); groups(list()); sel(NULL); is_ex(FALSE); rm(list = ls(sp_cache), envir = sp_cache) }
  reset <- function() { close_all(); set(fida_set0()) }
  # One setting at a time, from whichever page owns it.
  # Isolated, so an observer that writes settings doesn't also re-run whenever they change.
  put <- function(...) { s0 <- shiny::isolate(set()); s <- s0; n <- list(...); for (k in names(n)) s[[k]] <- n[[k]]; if (!identical(s, s0)) set(s) }

  # Everything that changes a sample or a run, from the list, the table and the side panel.
  edit <- function(e) {
    F <- files(); G <- groups(); v <- e$v
    if (identical(e$f, "use")) { f <- F[[e$id %||% ""]]; if (is.null(f)) return(); f$use <- isTRUE(v); F[[f$id]] <- f; files(F); return() }
    g <- G[[e$id %||% ""]]; if (is.null(g)) return()
    if (e$f == "pick") return(sel(g$id))
    if (e$f == "close") {
      files(Filter(function(f) !identical(f$key, g$key), F)); G[[g$id]] <- NULL; groups(G)
      if (identical(sel(), g$id)) sel(if (length(G)) names(G)[1]); if (!length(G)) is_ex(FALSE); return()
    }
    if (e$f %in% c("up", "down")) {
      k <- names(G); i <- match(g$id, k); j <- i + if (e$f == "up") -1L else 1L; if (j < 1 || j > length(k)) return()
      k[c(i, j)] <- k[c(j, i)]; groups(G[k]); return()
    }
    if (e$f == "on") g$on <- isTRUE(v)
    else if (e$f == "name") g$label <- trimws(as.character(v %||% ""))
    else if (e$f == "col") { if (!grepl("^#[0-9A-Fa-f]{6}$", v %||% "")) return(); g$col <- v }
    else if (e$f == "colauto") g$col <- ""
    else return()
    G[[g$id]] <- g; groups(G)
  }

  # ---- The fits ---------------------------------------------------------------------------
  # The instrument's settings, from an open report where there is one.
  rep_set <- shiny::reactive({ fl <- Filter(fida_fit_ok, lapply(Filter(has_fit, files()), `[[`, "fit")); if (!length(fl)) NULL else fl[[1]][c("diam", "temp", "eta")] })
  rep_from <- shiny::reactive({ v <- vapply(lapply(Filter(has_fit, files()), `[[`, "fit"), function(f) f$fi[1], 0); v <- v[is.finite(v)]; if (length(v)) stats::median(v) else NA_real_ })
  has_report <- shiny::reactive(any(vapply(files(), function(f) !is.null(f$fit) && !isTRUE(f$fit$ours), TRUE)))
  # Fitted here when asked, and when there is no report to fit from.
  fitsrc <- shiny::reactive(if (identical(set()$src, "here") || !has_report()) "here" else "report")
  fitset <- shiny::reactive({ s <- set(); r <- rep_set()
    list(diam = s$diam %|NA|% (r$diam %||% FIDA$diam), temp = s$temp %|NA|% (r$temp %||% FIDA$temp), eta = s$eta %|NA|% (r$eta %||% FIDA$eta)) })
  trref <- shiny::reactive(if (isTRUE(set()$vc)) set()$trref %|NA|% FIDA$trref else NA_real_)
  # Each run's fit: the report's, or one made here from the trace. A run with no trace
  # keeps the report's, as there is nothing here to fit.
  fitted <- shiny::reactive({
    F <- files(); if (fitsrc() == "report") return(F)
    s <- set(); cfg <- fitset(); two <- identical(s$species, "two")
    from <- s$from %|NA|% rep_from(); to <- s$to %|NA|% NA_real_; frac <- min(0.9, max(0.2, s$frac %|NA|% 0.5))
    for (id in names(F)) if (has_trace(F[[id]])) {
      f <- F[[id]]
      F[[id]]$fit <- tryCatch(fida_fit_peak(list(t = f$t, y = f$y), cfg, two, from, frac, f$file, "fitted here", to = to,
                                            despike = !isFALSE(s$despike), sp = spikes(f)), error = function(e) NULL)
    }
    F
  })
  # A run's spikes and noise (fida_spikes), worked out once.
  spikes <- function(f) { if (!has_trace(f)) return(NULL); k <- paste(f$id, length(f$t))
    if (is.null(sp_cache[[k]])) sp_cache[[k]] <- fida_spikes(f$t, f$y); sp_cache[[k]] }
  r2min <- shiny::reactive(set()$r2min %|NA|% 0.99)
  poor <- function(f) !is.null(f$fit) && isTRUE(f$fit$r2 < r2min())
  fit_rh <- function(f) if (is.null(f) || !is.finite(f$rh)) NA_real_ else fida_vc(f$rh, f$tr, trref())
  hasfit <- shiny::reactive(any(vapply(fitted(), has_fit, TRUE)))

  # ---- What the pages all need --------------------------------------------------------------
  shown <- function() Filter(function(g) isTRUE(g$on), groups())
  shown_runs <- shiny::reactive({ F <- fitted(); Filter(has_trace, unlist(lapply(shown(), function(g) runs_of(g, F)), recursive = FALSE)) })
  shown_fits <- shiny::reactive({ F <- fitted(); lapply(Filter(has_fit, unlist(lapply(shown(), function(g) runs_of(g, F)), recursive = FALSE)), `[[`, "fit") })
  info <- shiny::reactive({ F <- fitted(); lapply(groups(), function(g) { f <- runs_of(g, F, FALSE)[[1]]; list(base = f$base, conc = f$conc, unit = f$unit, name = f$name) }) })
  labels <- shiny::reactive(fida_labels(groups(), info()))
  auto_base <- shiny::reactive(fida_auto_base(shown_runs()))
  win <- shiny::reactive({ a <- auto_base(); b <- set()$base
    w <- c(if (is.finite(b[1])) b[1] else a[1], if (is.finite(b[2])) b[2] else a[2]); if (all(is.finite(w)) && w[2] > w[1]) w else a })
  base_set <- shiny::reactive(any(is.finite(set()$base)))
  # Each sample's runs: baseline, peak time and height from the traces, and the fitted values.
  measures <- shiny::reactive({
    F <- fitted(); w <- win(); if (!all(is.finite(w))) w <- c(0, 0)
    lapply(groups(), function(g) {
      r <- runs_of(g, F); tr <- Filter(has_trace, r); ft <- lapply(Filter(has_fit, r), `[[`, "fit")
      list(n = length(r), of = length(runs_of(g, F, FALSE)), p = if (length(tr)) t(vapply(tr, fida_peak, c(base = 0, tp = 0, h = 0), win = w)) else NULL,
           fit = if (length(ft)) t(vapply(ft, function(f) c(rh = fit_rh(f), r2 = f$r2, area = f$area, tr = f$tr), c(rh = 0, r2 = 0, area = 0, tr = 0))) else NULL,
           nofit = sum(!vapply(r, has_fit, TRUE)), notrace = sum(!vapply(r, has_trace, TRUE)), reports = unique(vapply(ft, `[[`, "", "report")))
    })
  })
  # Rh against concentration: a point per sample with fits and a concentration, in the
  # first one's unit; series by name. The error is left to the page to take from sd and n.
  rh_data <- shiny::reactive({
    I <- info(); lab <- labels(); M <- measures(); rows <- list(); each <- list(); noconc <- character(0)
    for (g in groups()) {
      if (!isTRUE(g$on)) next; v <- M[[g$id]]$fit; if (is.null(v)) next; rh <- v[, "rh"]; rh <- rh[is.finite(rh)]; if (!length(rh)) next
      i <- I[[g$id]]; if (!is.finite(i$conc)) { noconc <- c(noconc, lab[[g$id]]); next }
      r2 <- v[, "r2"]; r2 <- r2[is.finite(r2)]
      rows[[g$id]] <- data.frame(id = g$id, series = i$base, label = lab[[g$id]], conc = i$conc, unit = i$unit, mean = mean(rh), sd = if (length(rh) > 1) stats::sd(rh) else NA_real_,
                                 n = length(rh), r2 = if (length(r2)) min(r2) else NA_real_, stringsAsFactors = FALSE)
      each[[g$id]] <- data.frame(series = i$base, conc = i$conc, unit = i$unit, rh = rh, stringsAsFactors = FALSE)
    }
    if (!length(rows)) return(list(pts = NULL, noconc = noconc, unit = ""))
    P <- do.call(rbind, rows); E <- do.call(rbind, each); u0 <- P$unit[1]
    fx <- function(u) vapply(u, function(x) if (identical(x, u0)) 1 else { a <- unname(fida_molar(1, x)); b <- unname(fida_molar(1, u0)); if (isTRUE(is.finite(a) && is.finite(b))) a / b else NA_real_ }, 0)
    P$x <- P$conc * fx(P$unit); E$x <- E$conc * fx(E$unit); drop <- P$label[!is.finite(P$x)]
    P <- P[is.finite(P$x), , drop = FALSE]; E <- E[is.finite(E$x), , drop = FALSE]
    list(pts = P, each = E, unit = u0, noconc = noconc, drop = drop, series = unique(P$series))
  })
  colours <- function(dk, pal = "dist") {
    G <- groups(); tok <- cg_tokens(dk); if (!length(G)) return(character(0)); on <- names(G)[vapply(G, function(g) isTRUE(g$on), TRUE)]
    out <- stats::setNames(rep(tok$ink3, length(G)), names(G))
    if (length(on)) out[on] <- if (identical(pal, "grad")) fida_graded(length(on)) else rep_len(tok$data, length(on))
    for (k in names(G)) if (nzchar(G[[k]]$col %||% "")) out[[k]] <- G[[k]]$col
    out
  }

  list(files = files, groups = groups, sel = sel, is_ex = is_ex, set = set, put = put,
       open = open, example = example, close_all = close_all, reset = reset, edit = edit,
       has_trace = has_trace, has_fit = has_fit, runs_of = runs_of, fitted = fitted, hasfit = hasfit,
       fitsrc = fitsrc, fitset = fitset, trref = trref, fit_rh = fit_rh, rep_from = rep_from, has_report = has_report,
       info = info, labels = labels, auto_base = auto_base, win = win, base_set = base_set,
       measures = measures, rh_data = rh_data, shown_runs = shown_runs, shown_fits = shown_fits, colours = colours,
       spikes = spikes, r2min = r2min, poor = poor)
}

# ==== Shared pieces of the pages ============================================================

# The event a row in the list or the table sends back.
fida_js <- function(ns, id, f, v = "0") .js_event(ns("ed"), sprintf("{id:'%s', f:'%s', v:%s, r:Math.random()}", id, f, v))

# The samples list, the same in all three tools. rh: show each run's Rh beside it.
fida_nav_ui <- function(ns, st, rh = TRUE) {
  G <- st$groups(); if (!length(G)) return(shiny::div(class = "nv-note", "No runs open."))
  F <- st$fitted(); lab <- st$labels(); col <- st$colours(FALSE); s0 <- st$sel(); hf <- st$hasfit()
  rp <- unique(unlist(lapply(F, function(f) f$fit$report)))
  nm_rh <- function(f) { v <- st$fit_rh(f); if (isTRUE(is.finite(v))) sprintf("%.2f nm", v) else "no Rh" }
  when <- function(f, days) if (is.finite(as.numeric(f$when))) format(f$when, if (days > 1) "%d %b %H:%M" else "%H:%M") else f$file
  shiny::tagList(lapply(unname(G), function(g) {
    fs <- st$runs_of(g, F, FALSE); here <- identical(g$id, s0); nu <- sum(vapply(fs, function(f) isTRUE(f$use), TRUE))
    bad <- sum(vapply(fs, function(f) isTRUE(f$use) && st$poor(f), TRUE))
    days <- length(unique(stats::na.omit(as.Date(do.call(c, lapply(fs, `[[`, "when"))))))
    shiny::tagList(
      shiny::div(class = paste("nv-row", if (here) "sel", if (!g$on) "na"), style = "cursor:pointer", title = fs[[1]]$name, onclick = fida_js(ns, g$id, "pick"),
        shiny::tags$input(type = "checkbox", checked = if (g$on) NA, `aria-label` = paste("Show", lab[[g$id]]), onclick = "event.stopPropagation()", onchange = fida_js(ns, g$id, "on", "this.checked")),
        shiny::span(class = "sw", style = sprintf("background:%s", if (g$on) col[[g$id]] else "transparent")),
        shiny::span(class = "nm", lab[[g$id]], if (bad) shiny::span(class = "fd-flag", title = sprintf("%d fit%s below R² %s", bad, if (bad == 1) "" else "s", fida_num(st$r2min())), "!")),
        shiny::span(class = "mt", if (nu == length(fs)) sprintf("×%d", nu) else sprintf("%d of %d", nu, length(fs))),
        shiny::tags$button(type = "button", class = "nv-x", `aria-label` = paste("Close", lab[[g$id]]), onclick = paste0("event.stopPropagation();", fida_js(ns, g$id, "close")), "×")),
      if (here) lapply(fs, function(f) shiny::div(class = paste("nv-row member", if (!isTRUE(f$use)) "na"), title = f$file,
        shiny::tags$input(type = "checkbox", checked = if (isTRUE(f$use)) NA, `aria-label` = paste("Use", f$file), onchange = fida_js(ns, f$id, "use", "this.checked")),
        shiny::span(class = "nm", when(f, days)),
        if (rh && hf) shiny::span(class = paste("mt", if (st$poor(f)) "note-w"), title = if (st$poor(f)) sprintf("R² %.4f, below %s", f$fit$r2, fida_num(st$r2min())),
                                  if (!st$has_fit(f)) "no fit" else if (!st$has_trace(f)) paste("fit only ·", nm_rh(f$fit)) else nm_rh(f$fit)))))
  }),
  if (length(rp)) shiny::div(class = "nv-note", paste("Fits from", paste(rp, collapse = ", "))),
  if (st$is_ex()) shiny::div(class = "nv-note", shiny::span(class = "tag-example", "EXAMPLE"), " Anonymised runs: one protein at five concentrations, three repeats each."))
}

# The block at the top of the list: open, the example, close.
fida_nav_open <- function(ns, note) shiny::tagList(
  shiny::div(class = "nv-open", shiny::fileInput(ns("file"), NULL, accept = ".txt", multiple = TRUE, buttonLabel = "Open…", placeholder = "runs and auto reports (.txt)")),
  shiny::div(class = "nv-links", shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example"), shiny::tags$a(onclick = .js_event(ns("close_all"), "Math.random()"), "Close all")),
  shiny::div(class = "nv-note", note))

# Opening, closing and editing: the same in all three tools.
fida_wire <- function(input, st) {
  shiny::observeEvent(input$file, st$open(input$file), ignoreInit = TRUE)
  shiny::observeEvent(input$load_example, st$example(), ignoreInit = TRUE)
  shiny::observeEvent(input$close_all, st$close_all(), ignoreInit = TRUE)
  shiny::observeEvent(input$ed, st$edit(input$ed), ignoreInit = TRUE)
}

# "Carry on in…": the link that sends you to the next tool with everything still open.
fida_next <- function(to, text) shiny::tags$button(type = "button", class = "cg-btn", onclick = cg_go(to), text)

# A number, or the default when it is missing.
`%|NA|%` <- function(a, b) if (length(a) == 1 && is.finite(a)) a else b
