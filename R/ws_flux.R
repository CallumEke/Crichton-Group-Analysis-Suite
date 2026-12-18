################################################################################
#  ws_flux.R  --  Proton conductance workspace (Dec 2026 redesign)
################################################################################
#
#  From a batch's fluorimeter files to a workbook ready for the rates. Replaces
#  mod_ucp1.R. The reading and calibrating are in R/flux.R, the workbook in R/flux_xlsx.R.
#
#    Navigator    the batches open, and the calibrations and samples of the current one
#    Plot         Traces ([H+] or fluorescence) | Proton calibration | Capacity calibration
#    Table        the samples, or the calibration's steps
#    Properties   Prism and Excel, the batch, the amounts used in the assay
#
#  A batch is one preparation of liposomes, and is only ever calibrated with its own
#  calibrations. Files opened together are sorted into batches by the start of their
#  names. Two batches of one day can have the same names, so files that bring their own
#  proton calibration always make a new batch.
#
#  The rates are fitted in Prism, by hand, on purpose: where to start, how much of the
#  trace to use and which points to leave out are decided trace by trace.
#
################################################################################

# Files opened together -> a list of batches: list(name, date, tr = traces).
# q: data.frame(name, datapath). Files that can't be read are passed to `bad(name, why)`.
flux_open <- function(q, bad = function(name, why) NULL) {
  T <- list()
  for (i in seq_len(nrow(q))) {
    r <- tryCatch(flux_read(q$datapath[i]), error = function(e) e); if (inherits(r, "error")) { bad(q$name[i], conditionMessage(r)); next }
    n <- flux_name(q$name[i])
    for (s in r) { own <- nzchar(s$label) && !grepl("^sample ?[0-9]*$", s$label, ignore.case = TRUE); lab <- if (nzchar(n$label) && length(r) == 1) n$label else if (own) s$label else if (!is.na(n$num)) paste("Sample", n$num) else n$label
      T[[length(T) + 1]] <- list(file = q$name[i], batch = n$batch, num = n$num, kind = flux_kind(paste(n$label, if (own) s$label), s$t, s$y), name = trimws(gsub("_", " ", lab)), t = s$t, y = s$y, on = TRUE) }
  }
  if (!length(T)) return(list())
  # Names without numbers ("WT_GDP", "KO_GDP") don't say what the batch is. With one proton
  # calibration between them, or none, they are one batch, and keep their whole names.
  v <- function(k) vapply(T, `[[`, "", k); no <- is.na(vapply(T, function(s) as.numeric(s$num), 0)); no <- no & !v("batch") %in% v("batch")[!no]
  if (length(unique(v("batch")[no & v("kind") == "sample"])) > 1 && sum(no & v("kind") == "proton") <= 1) {
    x <- strsplit(unique(v("batch")[no & v("kind") == "sample"]), ""); n <- min(lengths(x)); k <- sum(cumprod(vapply(seq_len(n), function(i) length(unique(vapply(x, `[`, "", i))) == 1, TRUE))); one <- sub("[ _-]+$", "", paste(x[[1]][seq_len(k)], collapse = "")); if (nchar(one) < 3) one <- "Batch"
    for (i in which(no)) { T[[i]]$batch <- one; if (T[[i]]$kind == "sample") T[[i]]$name <- trimws(gsub("_", " ", sub("[.][A-Za-z]+$", "", T[[i]]$file))) }
  }
  G <- split(T, factor(vapply(T, `[[`, "", "batch"), unique(vapply(T, `[[`, "", "batch")))); has <- vapply(G, function(g) any(vapply(g, `[[`, "", "kind") == "sample"), TRUE)
  # Calibrations whose names match no samples go with the batch whose name starts the same way.
  same <- function(a, b) { k <- min(nchar(a), nchar(b)); x <- strsplit(substr(c(a, b), 1, k), "")[[1]]; y <- strsplit(substr(b, 1, k), "")[[1]]; sum(cumprod(x == y)) }
  if (any(has)) for (k in names(G)[!has]) { w <- names(G)[has]; s <- vapply(w, same, 0, b = k); if (length(w) == 1 || max(s) >= 4) { j <- w[which.max(s)]; G[[j]] <- c(G[[j]], G[[k]]); G[[k]] <- NULL } }
  lapply(names(G), function(k) { g <- G[[k]]; g <- g[order(vapply(g, function(s) if (is.na(s$num)) 1e6 else s$num, 0), seq_along(g))]; list(name = k, date = flux_date(k), tr = g) })
}
# Which of a batch's calibrations to use: the proton one with the most steps on its straight
# part, and the last capacity one that rises in a straight line.
flux_best <- function(tr, kind) {
  k <- names(Filter(function(s) s$kind == kind, tr)); if (!length(k)) return(NULL); p <- lapply(tr[k], function(s) flux_steps(s$t, s$y))
  v <- if (kind == "proton") vapply(p, function(x) if (nrow(x) < 3) 0 else sum(flux_use(x$F)), 0) else vapply(p, function(x) { c <- if (nrow(x) > 2) flux_capacity(x, TRUE, FLUX_DEFAULTS); if (is.null(c) || !is.finite(c$r2)) 0 else if (c$r2 > 0.98) 1 else c$r2 }, 0); k[max(which(v == max(v)))]
}

# ==== UI ===============================================================================
flux_ws_ui <- function(id) {
  ns <- shiny::NS(id); n <- function(id, v, ...) shiny::numericInput(ns(id), NULL, v, min = 0, width = "90px", ...); D <- FLUX_DEFAULTS
  ws_layout(
    nav = shiny::tagList(
      shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")),
      shiny::div(class = "nv-head", shiny::span("Batches"), shiny::span(shiny::textOutput(ns("n_batches"), inline = TRUE))),
      shiny::uiOutput(ns("list")),
      shiny::div(class = "nv-open", shiny::fileInput(ns("file"), NULL, accept = ".csv", multiple = TRUE, buttonLabel = "Open…", placeholder = "a batch's CSVs")),
      shiny::div(class = "nv-links", shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example"), shiny::tags$a(onclick = .js_event(ns("close_all"), "Math.random()"), "Close all")),
      shiny::div(class = "nv-note", "Open a batch's calibrations and samples together. Each batch is calibrated with its own.")),
    toolbar = shiny::tagList(
      cpm_switch(ns, "view", c("Traces" = "tr", "Proton calibration" = "proton", "Capacity calibration" = "cap"), "View"),
      shiny::conditionalPanel("!input.view || input.view == 'tr'", ns = ns, cpm_switch(ns, "y", c("[H⁺]" = "h", "Fluorescence" = "f"), "Shown as")),
      shiny::span(class = "hint", shiny::textOutput(ns("hint"), inline = TRUE)),
      shiny::div(class = "r", shiny::uiOutput(ns("copy_h"), inline = TRUE), shiny::downloadButton(ns("dl_xlsx"), "Excel workbook", class = "cg-btn primary"), shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn"))),
    plot = shiny::div(class = "ct-area",
      shiny::uiOutput(ns("verdict"), class = "dcv-verdict"),
      shiny::conditionalPanel("!input.view || input.view == 'tr'", ns = ns, class = "fx-plot", plotly::plotlyOutput(ns("plot"), height = "100%")),
      shiny::conditionalPanel("input.view && input.view != 'tr'", ns = ns, class = "fx-plot", style = "display:none", shiny::div(class = "fx-cols", shiny::plotOutput(ns("cal_trace"), height = "100%"), shiny::plotOutput(ns("cal_curve"), height = "100%", click = ns("curve_click"))))),
    dock_title = shiny::textOutput(ns("dock_title"), inline = TRUE), dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(shiny::uiOutput(ns("auto_btn"), inline = TRUE), shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"), cg_table_button(ns)),
    dock = shiny::uiOutput(ns("table")),
    props = shiny::tagList(
      pp_group("Prism and Excel", shiny::tags$ol(class = "fx-steps",
        shiny::tags$li("Copy the [H⁺] and paste it into Processed Data in the lab's Prism template, on the first title cell. ", shiny::uiOutput(ns("copy_h2"), inline = TRUE)),
        shiny::tags$li("The same for Raw Data, if you want it. ", shiny::uiOutput(ns("copy_f"), inline = TRUE)),
        shiny::tags$li("Fit the traces in Prism as usual."),
        shiny::tags$li("Download the Excel workbook. On its Rates sheet, paste Plateau, Top and K into the yellow rows: the mM [H⁺]/s chart fills in."),
        shiny::tags$li("Copy the OA rate you want to use into the yellow box for the % of OA chart."))),
      pp_group("Batch", shiny::uiOutput(ns("batch_ui"))),
      pp_group("Selected file", shiny::uiOutput(ns("file_ui"))),
      pp_group("Proton calibration",
        pp_fld("Acid per step (µL)", n("acid_ul", D$acid_ul, step = 0.5)), pp_fld("Acid stock (mM)", n("acid_mM", D$acid_mM, step = 100)), pp_fld("Reaction (µL)", n("vol_ul", D$vol_ul, step = 10)), shiny::div(class = "hint", shiny::textOutput(ns("acid_note"), inline = TRUE))),
      pp_group("Capacity and protein", open = FALSE,
        pp_fld("SPQ per step (µM)", n("spq_step", D$spq_step, step = 0.5)), pp_fld("SPQ inside (µM)", n("spq_in", D$spq_in, step = 100)), pp_fld("Protein in the batch (µg)", n("prot_ug", D$prot_ug, step = 1)), pp_fld("Batch volume (µL)", n("prot_ul", D$prot_ul, step = 50)), pp_fld("Liposomes per run (µL)", n("lipo_ul", D$lipo_ul, step = 5)), shiny::div(class = "hint", shiny::textOutput(ns("prot_note"), inline = TRUE))),
      pp_group("Figure",
        shiny::checkboxInput(ns("marks"), "Mark the additions", TRUE), pp_fld("First", shiny::textInput(ns("add1"), NULL, "valinomycin", width = "130px")), pp_fld("Second", shiny::textInput(ns("add2"), NULL, "CCCP", width = "130px")),
        pp_fld("Time (s)", .akta_range_inputs(ns("t_lo"), ns("t_hi"), "all", "all", "Time")), pp_fld("Line width", shiny::numericInput(ns("lw"), NULL, 1.4, min = 0.5, max = 4, step = 0.1, width = "90px")), pp_fld("Title", shiny::textInput(ns("title"), NULL, "", placeholder = "none", width = "150px")))),
    status = shiny::uiOutput(ns("status")))
}

# ==== Server ===========================================================================
flux_ws_server <- function(id, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns; note <- function(x, type = "warning") shiny::showNotification(x, type = type, duration = 9)
    batches <- shiny::reactiveVal(list())       # id -> list(id, name, date, example, tr, pc, cc, pu, cu); tr: id -> a trace; pc, cc: the calibrations used; pu, cu: their steps, or NULL for automatic
    cur <- shiny::reactiveVal(NULL); sel <- shiny::reactiveVal(NULL); made <- 0L
    view <- shiny::reactive(if (isTRUE(input$view %in% c("proton", "cap"))) input$view else "tr"); as_h <- shiny::reactive(!identical(input$y, "f"))
    batch <- shiny::reactive({ b <- batches(); k <- cur(); if (length(k) && k %in% names(b)) b[[k]] else if (length(b)) b[[1]] }); change <- function(b) { B <- batches(); B[[b$id]] <- b; batches(B) }

    # ---- Opening and closing ------------------------------------------------------------
    settle <- function(b) { if (is.null(b$pc) || is.null(b$tr[[b$pc]]) || b$tr[[b$pc]]$kind != "proton") { b["pc"] <- list(flux_best(b$tr, "proton")); b["pu"] <- list(NULL) }; if (is.null(b$cc) || is.null(b$tr[[b$cc]]) || b$tr[[b$cc]]$kind != "cap") { b["cc"] <- list(flux_best(b$tr, "cap")); b["cu"] <- list(NULL) }; b }
    put <- function(G, example = FALSE) {
      B <- batches(); if (!example) B <- Filter(function(b) !b$example, B); first <- NULL; any_of <- function(x, kind) any(vapply(x$tr, `[[`, "", "kind") == kind)
      for (g in G) {
        made <<- made + 1L; ids <- sprintf("b%dt%d", made, seq_along(g$tr)); names(g$tr) <- ids; for (i in ids) g$tr[[i]]$id <- i
        k <- names(Filter(function(b) identical(b$key, g$name), B)); if (!any_of(g, "sample") && !length(k) && length(cur()) && cur() %in% names(B)) k <- cur()          # calibrations opened after their samples
        if (length(k)) { k <- k[length(k)]; if (any_of(g, "proton") && any_of(B[[k]], "proton") && any_of(g, "sample")) k <- character(0) }
        if (length(k)) { b <- B[[k]]; b$tr <- c(b$tr, g$tr); b$tr <- b$tr[order(vapply(b$tr, function(s) if (is.na(s$num)) 1e6 else s$num, 0))]; if (any_of(g, "proton")) b["pc"] <- list(NULL); if (any_of(g, "cap")) b["cc"] <- list(NULL); B[[k]] <- settle(b) }
        else { k <- paste0("b", made); n <- vapply(B, `[[`, "", "name"); nm <- utils::tail(flux_names(c(unname(n), g$name)), 1); B[[k]] <- settle(list(id = k, key = g$name, name = nm, date = g$date, example = example, tr = g$tr)) }
        if (is.null(first)) first <- k
      }
      batches(B); if (!is.null(first)) { cur(first); sel(names(Filter(function(s) s$kind == "sample", B[[first]]$tr))[1]) }
    }
    open <- function(q, example = FALSE) { G <- flux_open(q, function(n, why) note(paste0("Couldn't open ", n, ": ", why), "error")); if (length(G)) put(G, example); if (length(G) > 1) note(sprintf("These files are from %d batches: %s.", length(G), paste(vapply(G, `[[`, "", "name"), collapse = ", ")), "message") }
    example <- function() { d <- cpm_example_path("ucp1"); if (is.null(d)) return(note("The example files are missing from inst/examples.", "error")); f <- list.files(d, "[.]csv$", full.names = TRUE); G <- flux_open(data.frame(name = basename(f), datapath = f)); batches(list()); put(G, TRUE) }
    shiny::observeEvent(input$file, open(input$file), ignoreInit = TRUE); shiny::observeEvent(input$load_example, example(), ignoreInit = TRUE); shiny::observeEvent(input$close_all, { batches(list()); cur(NULL); sel(NULL) }, ignoreInit = TRUE)
    shiny::observeEvent(input$close, { B <- batches(); B[[input$close]] <- NULL; batches(B); if (!isTRUE(cur() %in% names(B))) { cur(names(B)[1]); sel(NULL) } }, ignoreInit = TRUE)
    shiny::observeEvent(input$clear, { for (i in names(FLUX_DEFAULTS)) shiny::updateNumericInput(session, i, value = FLUX_DEFAULTS[[i]]); shiny::updateCheckboxInput(session, "marks", value = TRUE); shiny::updateTextInput(session, "add1", value = "valinomycin"); shiny::updateTextInput(session, "add2", value = "CCCP"); shiny::updateTextInput(session, "title", value = ""); for (i in c("t_lo", "t_hi")) shiny::updateNumericInput(session, i, value = ""); shiny::updateNumericInput(session, "lw", value = 1.4); example() }, ignoreInit = TRUE)
    start <- shiny::observe({ start$destroy(); tryCatch(example(), error = function(e) message("[Flux] example load failed: ", conditionMessage(e))) })
    shiny::observeEvent(input$pick_batch, { cur(input$pick_batch); b <- batches()[[input$pick_batch]]; sel(names(Filter(function(s) s$kind == "sample", b$tr))[1]) }, ignoreInit = TRUE)
    # Everything that changes one trace: ticking, naming, moving, and what it is.
    shiny::observeEvent(input$ed, {
      e <- input$ed; b <- batch(); s <- b$tr[[e$id %||% ""]]; if (is.null(s)) return(); v <- e$v
      if (e$f == "pick") { sel(e$id); if (s$kind != "sample") { if (s$kind == "proton" && !identical(b$pc, e$id)) { b$pc <- e$id; b["pu"] <- list(NULL); change(b) } else if (s$kind == "cap" && !identical(b$cc, e$id)) { b$cc <- e$id; b["cu"] <- list(NULL); change(b) } }; return() }
      if (e$f %in% c("up", "down")) { k <- names(b$tr); w <- names(Filter(function(x) x$kind == "sample", b$tr)); i <- match(e$id, w); j <- i + (if (e$f == "up") -1L else 1L); if (is.na(i) || j < 1 || j > length(w)) return(); a <- match(w[c(i, j)], k); k[a] <- k[rev(a)]; b$tr <- b$tr[k]; change(b); return() }
      if (e$f == "on") s$on <- isTRUE(v) else if (e$f == "name") { v <- trimws(as.character(v %||% "")); if (!nzchar(v)) return(); s$name <- v } else if (e$f == "kind" && v %in% c("sample", "proton", "cap")) s$kind <- v else return()
      b$tr[[e$id]] <- s; change(if (e$f == "kind") settle(b) else b)
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$bname, { b <- batch(); v <- trimws(input$bname$v %||% ""); if (is.null(b) || !nzchar(v)) return(); b$name <- v; if (is.na(b$date)) b$date <- flux_date(v); change(b) }, ignoreInit = TRUE)

    # ---- Calibrating -----------------------------------------------------------------------
    set <- shiny::debounce(shiny::reactive({ S <- FLUX_DEFAULTS; for (i in names(S)) { v <- suppressWarnings(as.numeric(input[[i]] %||% S[[i]])); if (length(v) == 1 && is.finite(v) && v > 0) S[[i]] <- v }; S }), 400)
    # Twelve steps at most: the workbook's tables have room for that many.
    step <- shiny::reactive(set()$acid_ul * set()$acid_mM / set()$vol_ul)
    P <- shiny::reactive({ b <- batch(); s <- if (!is.null(b$pc)) b$tr[[b$pc]]; if (is.null(s)) return(NULL); p <- utils::head(flux_steps(s$t, s$y), 12); a <- flux_use(p$F); u <- if (length(b$pu) == nrow(p)) b$pu else a; list(s = s, p = p, use = u, auto = a, cal = if (nrow(p) > 1) flux_proton(p, u, step())) })
    C <- shiny::reactive({ b <- batch(); s <- if (!is.null(b$cc)) b$tr[[b$cc]]; if (is.null(s)) return(NULL); p <- utils::head(flux_steps(s$t, s$y), 12); a <- rep(TRUE, nrow(p)); u <- if (length(b$cu) == nrow(p)) b$cu else a; list(s = s, p = p, use = u, auto = a, cal = if (nrow(p) > 1) flux_capacity(p, u, set())) })
    use_step <- function(i) { b <- batch(); w <- if (view() == "proton") P() else C(); if (is.null(w) || i < 1 || i > nrow(w$p)) return(); u <- w$use; u[i] <- !u[i]; if (sum(u) < 2) return(note("A line needs at least two steps.", "message")); b[[if (view() == "proton") "pu" else "cu"]] <- u; change(b) }
    shiny::observeEvent(input$use, use_step(as.integer(input$use$i)), ignoreInit = TRUE); shiny::observeEvent(input$auto, { b <- batch(); b[if (view() == "proton") "pu" else "cu"] <- list(NULL); change(b) }, ignoreInit = TRUE)
    samples <- shiny::reactive(Filter(function(s) s$kind == "sample", batch()$tr)); shown <- shiny::reactive(Filter(function(s) s$on, samples()))
    labels <- shiny::reactive({ s <- shown(); stats::setNames(flux_names(vapply(s, `[[`, "", "name")), names(s)) })
    raw <- shiny::reactive({ s <- shown(); if (!length(s)) return(NULL); names(s) <- labels(); flux_table(s) })
    hplus <- shiny::reactive({ r <- raw(); p <- P()$cal; if (is.null(r) || is.null(p)) return(NULL); r[-1] <- lapply(r[-1], flux_H, cal = p); r })
    colours <- shiny::reactive({ s <- samples(); tok <- cg_tokens(dark()); n <- length(tok$data); i <- seq_along(s) - 1L; list(col = stats::setNames(tok$data[i %% n + 1L], names(s)), dash = stats::setNames(i >= n, names(s))) })
    levels_ <- shiny::reactive({ p <- P()$cal; s <- samples(); if (is.null(p) || !length(s)) return(NULL); t(vapply(s, function(x) flux_levels(x$t, flux_H(x$y, p)), c(start = 0, drift = 0, end = 0))) })
    warn <- shiny::reactive({ p <- P(); c <- C(); list(p = if (is.null(p)) "No proton calibration in this batch: open its file" else flux_proton_notes(p$cal), c = if (is.null(c)) "No capacity calibration in this batch, so no inside volume" else flux_capacity_notes(c$cal)) })

    # ---- Navigator ---------------------------------------------------------------------------
    js <- function(id, f, v = "0") .js_event(ns("ed"), sprintf("{id:'%s', f:'%s', v:%s, r:Math.random()}", id, f, v))
    output$n_batches <- shiny::renderText(length(batches()))
    output$list <- shiny::renderUI({
      B <- batches(); if (!length(B)) return(shiny::div(class = "nv-note", "No batch open.")); c0 <- batch()$id; col <- colours()$col
      shiny::tagList(lapply(unname(B), function(b) { here <- identical(b$id, c0); n <- sum(vapply(b$tr, function(s) s$kind == "sample", TRUE))
        shiny::tagList(shiny::div(class = "nv-run", title = b$name, style = if (here) NULL else "cursor:pointer", onclick = if (!here) .js_event(ns("pick_batch"), sprintf("'%s'", b$id)), shiny::span(class = "nm", b$name), if (b$example) shiny::span(class = "tag-example", "EXAMPLE") else if (!here) shiny::span(class = "note-m", n),
            shiny::tags$button(type = "button", class = "nv-x", `aria-label` = paste("Close", b$name), onclick = paste0("event.stopPropagation();", .js_event(ns("close"), sprintf("'%s'", b$id))), "×")),
          if (here) lapply(unname(b$tr[order(match(vapply(b$tr, `[[`, "", "kind"), c("proton", "cap", "sample")))]), function(s) { cal <- s$kind != "sample"; used <- identical(s$id, b$pc) || identical(s$id, b$cc)
            shiny::div(class = paste("nv-row member", if (identical(s$id, sel())) "sel", if ((cal && !used) || (!cal && !s$on)) "na"), title = s$file, style = "cursor:pointer", onclick = js(s$id, "pick"),
              if (cal) shiny::tags$input(type = "radio", checked = if (used) NA, name = ns(paste0("cal_", s$kind)), `aria-label` = paste("Use", s$file)) else shiny::tagList(shiny::tags$input(type = "checkbox", checked = if (s$on) NA, `aria-label` = paste("Use", s$name), onclick = "event.stopPropagation()", onchange = js(s$id, "on", "this.checked")), shiny::span(class = "sw", style = sprintf("background:%s", if (s$on) col[[s$id]] else "transparent"))),
              shiny::span(class = "nm", if (s$kind == "proton") "Proton calibration" else if (s$kind == "cap") "Capacity calibration" else s$name), shiny::span(class = "mt", if (is.na(s$num)) "" else paste0("#", s$num))) })) }))
    })

    # ---- Verdict, hints and the side panel --------------------------------------------------------
    output$hint <- shiny::renderText(if (view() == "tr") "Drag to zoom · double-click to reset" else "Click a point to leave it out or use it")
    output$verdict <- shiny::renderUI({
      if (is.null(batch())) return(NULL); p <- P()$cal; c <- C()$cal; w <- warn(); g <- function(x) shiny::span(class = "note-w", paste0(x, "."))
      pt <- if (!is.null(p)) shiny::tagList(shiny::span("Proton calibration"), shiny::span(class = paste("dcv-tag", if (length(w$p)) "broad"), sprintf("%d of %d steps%s", p$n, p$of, if (is.finite(p$r2)) sprintf(" · R² %.3f", p$r2) else ""))); ct <- if (!is.null(c)) shiny::tagList(shiny::span("Inside volume"), shiny::span(class = paste("dcv-tag", if (length(w$c)) "broad"), sprintf("%.2f µL", c$vol)))
      shiny::tagList(shiny::tags$b(batch()$name), if (view() != "cap") pt, if (view() != "proton") ct, if (view() != "cap") lapply(w$p, g), if (view() != "proton") lapply(w$c, g))
    })
    output$acid_note <- shiny::renderText(sprintf("%s mM per step. The lab adds 2 µL of 1 M H₂SO₄ to 500 µL: 4 mM. The rates are in proportion to this.", format(signif(step(), 4))))
    output$prot_note <- shiny::renderText(sprintf("%.2f µg of protein in each run, assuming none is lost.", set()$prot_ug / (set()$prot_ul / set()$lipo_ul)))
    output$batch_ui <- shiny::renderUI({ b <- batch(); if (is.null(b)) return(shiny::div(class = "hint", "No batch open.")); shiny::tagList(pp_fld("Name", shiny::tags$input(type = "text", value = b$name, `aria-label` = "Batch name", style = "width:190px", onchange = .js_event(ns("bname"), "{v:this.value, r:Math.random()}")), wide = TRUE), shiny::div(class = "hint", if (is.na(b$date)) "The workbook takes this name." else sprintf("%s. The workbook takes this name.", format(b$date, "%d %B %Y")))) })
    output$file_ui <- shiny::renderUI({ s <- batch()$tr[[sel() %||% ""]]; if (is.null(s)) return(shiny::div(class = "hint", "Select a file in the list."))
      shiny::tagList(shiny::div(class = "hint", style = "word-break:break-all", s$file), if (s$kind == "sample") pp_fld("Name", shiny::tags$input(type = "text", value = s$name, `aria-label` = "Sample name", style = "width:150px", onchange = js(s$id, "name", "this.value"))), pp_fld("This is", shiny::tags$select(class = "form-select", `aria-label` = "What the file is", style = "width:170px", onchange = js(s$id, "kind", "this.value"), lapply(c("A sample" = "sample", "Proton calibration" = "proton", "Capacity calibration" = "cap"), function(v) shiny::tags$option(value = v, selected = if (v == s$kind) NA, c(sample = "A sample", proton = "Proton calibration", cap = "Capacity calibration")[[v]]))))) })

    # ---- Traces -----------------------------------------------------------------------------------------
    win <- shiny::debounce(shiny::reactive({ lo <- cpm_num(input$t_lo); hi <- cpm_num(input$t_hi); c(if (is.finite(lo)) lo else 0, if (is.finite(hi)) hi else Inf) }), 400)
    adds <- shiny::reactive({ s <- shown(); if (!length(s) || isFALSE(input$marks)) return(NULL); g <- function(at) { v <- vapply(s, function(x) mean(flux_dip(x$t, x$y, at)), 0); if (sum(is.finite(v)) < 0.5 * length(v)) at else stats::median(v, na.rm = TRUE) }; d <- data.frame(t = c(g(40), g(100)), name = trimws(c(input$add1 %||% "valinomycin", input$add2 %||% "CCCP")), stringsAsFactors = FALSE); d[nzchar(d$name), , drop = FALSE] })
    what <- shiny::reactive({ d <- if (as_h()) hplus() else raw(); if (is.null(d)) return(NULL); w <- win(); d <- d[d$Time >= w[1] & d$Time <= w[2], , drop = FALSE]; if (nrow(d) < 5) return(NULL); q <- range(vapply(d[-1], function(v) { v <- v[is.finite(v)]; if (length(v) < 5) c(NA, NA) else { m <- stats::runmed(v, min(41, 2 * ((length(v) - 1) %/% 2) + 1)); k <- 3 * stats::mad(v - m); range(m) + c(-k, k) } }, c(0, 0)), na.rm = TRUE); r <- max(diff(q), 1e-9); list(d = d, lim = unname(c(q[1] - .03 * r, q[2] + .07 * r)), ids = names(shown()), name = if (as_h()) "[H⁺] (mM)" else "Fluorescence (a.u.)") })   # the moments of addition don't stretch the axis
    why <- shiny::reactive(if (!length(batches())) "No batch open. Use Open… or Load example in the list." else if (!length(shown())) "Tick a sample in the list." else if (as_h() && is.null(P()$cal)) "There is no proton calibration to turn fluorescence into [H⁺]. Open the batch's own, or show the fluorescence." else "Nothing to show in this time range.")
    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); W <- what(); base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)", font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2), margin = list(l = 62, r = 12, t = 26, b = 46))
      if (is.null(W)) return(do.call(plotly::layout, c(list(plotly::plot_ly(type = "scatter", mode = "lines")), base, list(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE), annotations = list(list(text = why(), showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      pl <- plotly::plot_ly(); cc <- colours(); n <- labels(); lw <- input$lw %||% 1.4
      for (i in seq_along(W$ids)) { k <- W$ids[i]; pl <- plotly::add_trace(pl, x = W$d$Time, y = W$d[[i + 1]], type = "scatter", mode = "lines", name = n[[k]], line = list(color = cc$col[[k]], width = lw, dash = if (cc$dash[[k]]) "dot" else "solid", simplify = FALSE), opacity = if (identical(sel(), k)) 1 else 0.85, hovertemplate = paste0("%{x:.1f} s · %{y:.1f}<extra>", htmltools::htmlEscape(n[[k]]), "</extra>")) }
      a <- adds(); sh <- lapply(seq_len(NROW(a)), function(i) list(type = "line", x0 = a$t[i], x1 = a$t[i], y0 = 0, y1 = 1, xref = "x", yref = "paper", layer = "below", line = list(color = tok$line_strong, width = 1, dash = "dot"))); an <- lapply(seq_len(NROW(a)), function(i) list(x = a$t[i], y = 1, xref = "x", yref = "paper", text = htmltools::htmlEscape(a$name[i]), showarrow = FALSE, yanchor = "bottom", font = list(size = 11, color = tok$ink3)))
      ax <- function(t, ...) list(title = list(text = t, font = list(color = tok$ink2, size = 12)), gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, showline = TRUE, ticks = "outside", tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11), ...)
      pl <- do.call(plotly::layout, c(list(pl), base, list(xaxis = ax("Time (s)", range = range(W$d$Time)), yaxis = ax(W$name, range = W$lim), shapes = sh, annotations = an, hovermode = "closest", showlegend = length(W$ids) > 1, legend = list(font = list(size = 11, color = tok$ink2), bgcolor = "rgba(0,0,0,0)"), hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))))
      plotly::config(pl, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # ---- Calibrations ----------------------------------------------------------------------------------------
    cal_now <- shiny::reactive({ w <- if (view() == "cap") C() else P(); if (is.null(w) || nrow(w$p) < 2) NULL else c(w, list(kind = if (view() == "cap") "cap" else "proton")) }); need <- function() shiny::validate(shiny::need(!is.null(cal_now()), if (!length(batches())) "No batch open." else if (view() == "cap") "No capacity calibration in this batch. Open its file, or set “This is” for one that wasn't recognised." else "No proton calibration in this batch. Open its file, or set “This is” for one that wasn't recognised."))
    output$cal_trace <- shiny::renderPlot({ need(); .flux_trace_fig(cal_now(), 11, cg_tokens(dark()), FALSE) }, bg = "transparent", res = 96); output$cal_curve <- shiny::renderPlot({ need(); .flux_curve_fig(cal_now(), 11, cg_tokens(dark()), FALSE) }, bg = "transparent", res = 96)
    shiny::observeEvent(input$curve_click, { w <- cal_now(); e <- input$curve_click; if (is.null(w) || is.null(e)) return(); q <- .flux_points(w); d <- abs(q$x - e$x) / max(diff(range(q$x)), 1e-9) + abs(q$y - e$y) / max(diff(range(q$y)), 1e-9); i <- which.min(d); if (d[i] < 0.12) use_step(i) })

    # ---- Tables -----------------------------------------------------------------------------------------------
    output$dock_title <- shiny::renderText(c(tr = "Samples", proton = "Proton calibration", cap = "Capacity calibration")[[view()]])
    output$dock_sub <- shiny::renderText({ if (view() == "tr") { n <- length(shown()); sprintf("%d in the workbook · the order here is the order in Prism and Excel", n) } else if (view() == "proton") { p <- P()$cal; if (is.null(p)) "" else sprintf("1/F = %.3g × [H⁺] + %.4g", p$a, p$b) } else { c <- C()$cal; if (is.null(c)) "" else sprintf("%.1f FU per µM SPQ · %.2f µM in the cuvette at the start", c$a, c$um) } })
    output$auto_btn <- shiny::renderUI({ w <- cal_now(); if (view() == "tr" || is.null(w) || identical(w$use, w$auto)) NULL else shiny::tags$button(type = "button", class = "cg-btn", onclick = .js_event(ns("auto"), "Math.random()"), "Choose the steps for me") })
    tips <- shiny::reactive({ l <- levels_(); if (is.null(l)) NULL else flux_tips(l, step()) })
    output$table <- shiny::renderUI({
      td <- shiny::tags$td; th <- shiny::tags$th; f1 <- function(v) if (is.finite(v)) sprintf("%.1f", v) else "—"
      if (view() == "tr") { s <- samples(); if (!length(s)) return(shiny::div(class = "nv-note", "No samples.")); l <- levels_(); w <- tips(); n <- vapply(s, `[[`, "", "name")
        return(shiny::tags$table(class = "gm-tbl fx-tbl", shiny::tags$thead(shiny::tags$tr(th("Use"), th("No."), th("Name"), th(class = "n", "Start (mM)"), th(class = "n", "End (mM)"), th("Note"), th("File"), th(""))), shiny::tags$tbody(lapply(seq_along(s), function(i) { x <- s[[i]]
          shiny::tags$tr(class = if (identical(x$id, sel())) "sel", onclick = js(x$id, "pick"), td(shiny::tags$input(type = "checkbox", checked = if (x$on) NA, `aria-label` = paste("Use", x$name), onclick = "event.stopPropagation()", onchange = js(x$id, "on", "this.checked"))), td(if (is.na(x$num)) "" else x$num), td(shiny::tags$input(type = "text", value = x$name, `aria-label` = paste("Name of", x$name), style = "width:210px", onclick = "event.stopPropagation()", onchange = js(x$id, "name", "this.value"))),
            td(class = "n", if (is.null(l)) "—" else f1(l[i, "start"])), td(class = "n", if (is.null(l)) "—" else f1(l[i, "end"])), td(class = "note-w", if (length(w)) w[i]), td(class = "note-m", title = x$file, cpm_short(x$file, 44)), td(class = "fx-mv", shiny::tags$button(type = "button", disabled = if (i == 1) NA, `aria-label` = paste("Move", x$name, "up"), onclick = paste0("event.stopPropagation();", js(x$id, "up")), "↑"), shiny::tags$button(type = "button", disabled = if (i == length(s)) NA, `aria-label` = paste("Move", x$name, "down"), onclick = paste0("event.stopPropagation();", js(x$id, "down")), "↓"))) })))) }
      w <- cal_now(); if (is.null(w)) return(NULL); pr <- w$kind == "proton"; q <- .flux_points(w); z <- if (pr) c(NA, 100 * -diff(q$y) / q$y[1]) else c(NA, diff(q$y))
      shiny::tags$table(class = "gm-tbl fx-tbl", style = "max-width:760px", shiny::tags$thead(shiny::tags$tr(th("Use"), th("Step"), th(class = "n", if (pr) "[H⁺] (mM)" else "SPQ (µM)"), th(class = "n", "FU"), if (pr) th(class = "n", "1/FU"), th(class = "n", if (pr) "Change in 1/FU" else "Change"), th("Time (s)"))), shiny::tags$tbody(lapply(seq_len(nrow(w$p)), function(i) shiny::tags$tr(
        td(shiny::tags$input(type = "checkbox", checked = if (w$use[i]) NA, `aria-label` = paste("Use step", i - 1), onchange = .js_event(ns("use"), sprintf("{i:%d, r:Math.random()}", i)))), td(i - 1), td(class = "n", format(signif(q$x[i], 5))), td(class = "n", sprintf("%.1f", w$p$F[i])), if (pr) td(class = "n", sprintf("%.6f", q$y[i])), td(class = "n", if (is.na(z[i])) "" else if (pr) sprintf("%+.1f%%", -z[i]) else sprintf("%+.1f", z[i])), td(class = "note-m", sprintf("%.0f–%.0f", w$p$from[i], w$p$to[i]))))))
    })

    # ---- Prism, Excel, CSV and figures ------------------------------------------------------------------------------
    # As the lab's Prism template takes it: names, then numbers, without the time.
    prism <- function(d) { d <- d[-1]; paste(c(paste(gsub("\t", " ", names(d)), collapse = "\t"), do.call(paste, c(unname(lapply(d, function(v) ifelse(is.finite(v), sprintf("%.7g", v), ""))), sep = "\t"))), collapse = "\n") }
    cb <- function(d, label) { x <- d(); if (is.null(x)) shiny::tags$button(type = "button", class = "cg-btn", disabled = NA, label) else cg_copy_button(prism(x), label) }
    output$copy_h <- shiny::renderUI(cb(hplus, "Copy [H⁺] for Prism")); output$copy_h2 <- shiny::renderUI(cb(hplus, "Copy [H⁺]")); output$copy_f <- shiny::renderUI(cb(raw, "Copy fluorescence"))
    safe <- function(s) { s <- gsub("[^A-Za-z0-9+._-]+", "_", s); if (nzchar(s)) s else "Batch" }
    output$dl_xlsx <- shiny::downloadHandler(filename = function() paste0(safe(batch()$name %||% ""), "_IL_Analysis.xlsx"), content = function(file) {
      b <- batch(); p <- P(); c <- C(); r <- raw()
      if (is.null(b) || is.null(r) || is.null(p$cal)) { wb <- openxlsx::createWorkbook(); openxlsx::addWorksheet(wb, "Nothing to export"); openxlsx::writeData(wb, 1, if (is.null(b) || is.null(r)) "Tick at least one sample first." else "The batch needs a proton calibration first."); openxlsx::saveWorkbook(wb, file, overwrite = TRUE); note("The workbook needs a proton calibration and at least one sample."); return() }
      shiny::withProgress(message = "Writing the workbook", value = 0.5, flux_workbook(file, b$name, b$date, r, p$s, p$cal, if (!is.null(c$cal)) c$s, c$cal, set()))
    })
    # ---- The table as a publication table --------------------------------------------------------
    # The samples with where each run started and finished, or the calibration points, in two
    # levels of detail.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      full <- identical(style, "full")
      if (view() == "tr") {
        sm <- samples(); if (!length(sm)) return(NULL)
        l <- levels_(); w <- tips()
        d <- data.frame(No = vapply(sm, function(x) if (is.na(x$num)) NA_integer_ else as.integer(x$num), 0L),
          Sample = vapply(sm, `[[`, "", "name"),
          Start_mM = if (is.null(l)) NA_real_ else l[, "start"], End_mM = if (is.null(l)) NA_real_ else l[, "end"],
          Used = vapply(sm, function(x) isTRUE(x$on), TRUE),
          Note = if (length(w) == length(sm)) w else "", File = vapply(sm, `[[`, "", "file"), stringsAsFactors = FALSE)
        if (!full && any(d$Used)) d <- d[d$Used, , drop = FALSE]
        if (!nrow(d)) return(NULL)
        d$Change_mM <- d$End_mM - d$Start_mM
        return(cg_tbl_from_df(d,
          cols = if (full) c(No = "No.", Sample = "Sample", Start_mM = "Start (mM)", End_mM = "End (mM)",
                             Change_mM = "Change (mM)", Used = "Used", Note = "Note", File = "File")
                 else c(No = "No.", Sample = "Sample", Start_mM = "Start (mM)", End_mM = "End (mM)", Change_mM = "Change (mM)")))
      }
      w <- cal_now(); if (is.null(w)) return(NULL)
      pr <- w$kind == "proton"; q <- .flux_points(w)
      d <- data.frame(Step = seq_along(q$x) - 1L, X = q$x, FU = w$p$F,
                      Inv = if (pr) q$y else NA_real_, Used = w$use,
                      Time_s = sprintf("%.0f–%.0f", w$p$from, w$p$to), stringsAsFactors = FALSE)
      if (!full && any(d$Used)) d <- d[d$Used, , drop = FALSE]
      if (!nrow(d)) return(NULL)
      xh <- if (pr) "[H⁺] (mM)" else "SPQ (µM)"
      cg_tbl_from_df(d,
        cols = c(Step = "Step", X = xh, FU = "FU", if (pr && full) c(Inv = "1/FU"),
                 if (full) c(Used = "Used", Time_s = "Time (s)")))
    }
    cg_table_wire(input, output, session, tbl_spec, "Proton_flux", "Export the table as a figure")

    output$dl_csv <- shiny::downloadHandler(filename = function() paste0(safe(batch()$name %||% ""), "_", if (view() != "tr") view() else if (as_h()) "H" else "fluorescence", ".csv"), content = function(file) {
      d <- if (view() == "tr") (if (as_h()) hplus() else raw()) else { w <- cal_now(); if (!is.null(w)) { q <- .flux_points(w); x <- data.frame(Step = seq_along(q$x) - 1, q$x, FU = w$p$F, Used = ifelse(w$use, "yes", "no")); names(x)[2] <- if (w$kind == "cap") "SPQ_uM" else "H_mM"; x } }; utils::write.csv(if (is.null(d)) data.frame(Note = "Nothing to export") else { if ("Time" %in% names(d)) d$Time <- round(d$Time, 1); d }, file, row.names = FALSE, na = "") })
    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, c(tr = "Export the traces", proton = "Export the proton calibration", cap = "Export the capacity calibration")[[view()]], show_range = FALSE, size = if (view() == "tr") c(150, 90) else c(170, 75), hint = "Figures are drawn white with black axes and show the same as the screen."))); export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(filename = function() ts_filename(c(tr = "Proton_flux", proton = "Proton_calibration", cap = "Capacity_calibration")[[view()]], input$exp_fmt %||% "tiff"), content = function(file) {
      tok <- cg_tokens(FALSE); pt <- as.numeric(input$exp_pt %||% 8); g <- if (view() == "tr") { W <- what(); if (is.null(W)) stop("Nothing to export."); n <- length(tok$data); i <- match(W$ids, names(samples())) - 1L; .flux_traces_fig(W, unname(labels()[W$ids]), tok$data[i %% n + 1L], i >= n, adds(), trimws(input$title %||% ""), (input$lw %||% 1.4) * 0.3, pt) } else { w <- cal_now(); if (is.null(w)) stop("Nothing to export."); patchwork::wrap_plots(.flux_trace_fig(w, pt, tok, TRUE), .flux_curve_fig(w, pt, tok, TRUE), widths = c(1.45, 1)) }
      export_save(file, g, input); shiny::removeModal() })
    output$status <- shiny::renderUI({ b <- batch(); p <- P()$cal; shiny::div(shiny::span(shiny::tags$i(class = "dot"), "Ready"), if (isTRUE(b$example)) shiny::span("Example data"), shiny::span(if (is.null(b)) "No batch" else sprintf("%s · %d samples", b$name, length(samples()))), if (!is.null(p)) shiny::span(sprintf("%s mM H⁺ per step", format(signif(step(), 4)))), shiny::span("Membrane transport · Proton conductance · v2 preview")) })
    shiny::reactive(list(batch = batch(), raw = raw(), hplus = hplus(), proton = P()$cal, capacity = C()$cal))
  })
}

# ---- Figures ------------------------------------------------------------------------------------
.flux_points <- function(w) if (w$kind == "cap") data.frame(x = if (is.null(w$cal)) seq_len(nrow(w$p)) - 1 else w$cal$q, y = w$p$F) else data.frame(x = if (is.null(w$cal)) seq_len(nrow(w$p)) - 1 else w$cal$h, y = 1 / w$p$F)
# A calibration's trace, with its steps.
.flux_trace_fig <- function(w, pt, tok, export) {
  ink <- if (export) "black" else tok$ink2; d <- data.frame(t = w$s$t, y = w$s$y); p <- w$p; p$use <- w$use; p$k <- seq_len(nrow(p)) - 1; acc <- if (export) "#0072B2" else tok$data[1]; off <- if (export) "grey55" else tok$ink3
  ggplot2::ggplot(d, ggplot2::aes(t, y)) + ggplot2::geom_line(colour = if (export) "grey35" else tok$ink3, linewidth = pt * 0.035) + ggplot2::geom_segment(data = p, ggplot2::aes(x = from, xend = to, y = F, yend = F), colour = ifelse(p$use, acc, off), linewidth = pt * 0.12) + ggplot2::geom_text(data = p, ggplot2::aes(x = (from + to) / 2, y = F, label = k), vjust = 1.9, size = pt * 0.95 / ggplot2::.pt, colour = ifelse(p$use, acc, off), fontface = "bold") +
    ggplot2::scale_y_continuous(limits = c(min(0, min(d$y)), NA), expand = ggplot2::expansion(mult = c(0, 0.1))) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) + ggplot2::labs(x = "Time (s)", y = "Fluorescence (a.u.)") + cpm_theme(pt, tok, export)
}
# Its curve: the points used, the line through them, and the points left out.
.flux_curve_fig <- function(w, pt, tok, export) {
  q <- .flux_points(w); q$use <- w$use; q$k <- seq_len(nrow(q)) - 1; acc <- if (export) "#0072B2" else tok$data[1]; off <- if (export) "grey55" else tok$ink3; c <- w$cal; pr <- w$kind == "proton"; g <- ggplot2::ggplot(q, ggplot2::aes(x, y))
  if (!is.null(c)) { r <- range(q$x[q$use]); e <- range(q$x); g <- g + ggplot2::annotate("segment", x = e[1], xend = e[2], y = c$a * e[1] + c$b, yend = c$a * e[2] + c$b, colour = acc, linewidth = pt * 0.045, linetype = "22") + ggplot2::annotate("segment", x = r[1], xend = r[2], y = c$a * r[1] + c$b, yend = c$a * r[2] + c$b, colour = acc, linewidth = pt * 0.08) +
    ggplot2::annotate("text", x = if (pr) Inf else -Inf, y = Inf, hjust = if (pr) 1.05 else -0.05, vjust = 1.3, size = pt * 0.95 / ggplot2::.pt, colour = if (export) "black" else tok$ink, label = paste0(if (pr) sprintf("y = %.3g x + %.4g", c$a, c$b) else sprintf("y = %.2f x + %.1f", c$a, c$b), if (is.finite(c$r2)) sprintf("\nR² = %.4f", c$r2) else "")) }
  g + ggplot2::geom_point(shape = 21, size = pt * 0.28, stroke = pt * 0.08, colour = ifelse(q$use, acc, off), fill = ifelse(q$use, acc, if (export) "white" else tok$surface)) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.16))) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.05)) + ggplot2::labs(x = if (pr) "[H⁺] added (mM)" else "SPQ added (µM)", y = if (pr) "1/F" else "Fluorescence (a.u.)") + cpm_theme(pt, tok, export) + ggplot2::theme(plot.margin = ggplot2::margin(pt * 0.6, pt * 1.6, pt * 0.4, pt * 0.6))
}
.flux_traces_fig <- function(W, names, col, dash, adds, title, lw, pt) {
  d <- do.call(rbind, lapply(seq_along(W$ids), function(i) data.frame(t = W$d$Time, y = W$d[[i + 1]], s = factor(names[i], names)))); g <- ggplot2::ggplot(d, ggplot2::aes(t, y, colour = s, linetype = s))
  if (NROW(adds)) { a <- adds[adds$t >= min(d$t) & adds$t <= max(d$t), , drop = FALSE]; if (nrow(a)) g <- g + ggplot2::geom_vline(xintercept = a$t, linetype = "22", linewidth = 0.25, colour = "grey60") + ggplot2::annotate("text", x = a$t, y = W$lim[2], label = a$name, hjust = 1.05, vjust = 1.2, size = pt * 0.9 / ggplot2::.pt, colour = "grey30") }
  g + ggplot2::geom_line(linewidth = lw, na.rm = TRUE) + ggplot2::scale_colour_manual(values = stats::setNames(col, names)) + ggplot2::scale_linetype_manual(values = stats::setNames(ifelse(dash, "21", "solid"), names)) + ggplot2::coord_cartesian(ylim = W$lim, expand = FALSE) + ggplot2::scale_x_continuous(breaks = scales::breaks_extended(7)) + ggplot2::labs(x = "Time (s)", y = W$name, title = if (nzchar(title)) title) + theme_cg_figure(pt) +
    ggplot2::theme(legend.position = if (length(names) > 1) "right" else "none", legend.justification = "top", legend.key.width = ggplot2::unit(pt * 1.6, "pt"), plot.title = ggplot2::element_text(face = "bold", size = pt + 1))
}
