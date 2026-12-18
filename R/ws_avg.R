################################################################################
#  ws_avg.R  --  Peak averaging workspace (Dec 2026 redesign)
################################################################################
#
#  One Tm for a split or shouldered melt: the centre of the area under the
#  dF/dT trace, above a straight baseline across the range. The method, and what
#  it was checked on, is in R/peak_avg.R. Replaces mod_cpm.R ("CPM Peak").
#
#    Navigator    runs and their samples; tick = measured
#    Plot         one sample, with the range's two ends to drag, or every
#                 sample at a glance
#    Tables       Samples, and Repeats (mean of the same protein and condition)
#    Properties   the selected sample, its condition's range, what is shown
#
#  Samples with the same protein and condition share one range, so repeats are
#  measured alike. ΔTm is against the standard in the sample's own run.
#
#  Files, names and the sample list are shared with the other CPM workspaces:
#  R/cpm_runs.R.
#
################################################################################

# ==== UI ===========================================================================
avg_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  sw <- function(input_id, choices, label) cpm_switch(ns, input_id, choices, label)

  nav <- cpm_nav_ui(ns, "Ticked samples are measured. Samples with the same protein and condition share one range, and their repeats are averaged.")

  toolbar <- shiny::tagList(
    sw("view", c("One sample" = "one", "All samples" = "all"), "View"),
    shiny::span(class = "hint", shiny::textOutput(ns("plot_hint"), inline = TRUE)),
    shiny::div(class = "r",
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
      shiny::downloadButton(ns("dl_curves"), "Curves CSV", class = "cg-btn"))
  )

  props <- shiny::tagList(
    pp_group("Selected sample", shiny::uiOutput(ns("sample_editor"))),
    pp_group("Range", shiny::uiOutput(ns("range_editor"))),
    pp_group("Show",
      shiny::checkboxInput(ns("show_tm"), "Tm on the plot", TRUE),
      shiny::checkboxInput(ns("show_std"), "The standard's trace", TRUE),
      pp_fld("Title", shiny::textInput(ns("title"), NULL, "", placeholder = "none", width = "150px")),
      shiny::div(class = "hint", "Exported figures show the same as the screen.")),
    pp_group("About the numbers", open = FALSE,
      shiny::div(class = "hint", style = "display:grid;gap:.45rem",
        shiny::span("The Tm is the centre of the area under the trace and above a straight line joining the trace at the two ends of the range. A melt in two parts gets one Tm between them, weighted by how much of the signal each part holds."),
        shiny::span("Choose a range that takes in the whole melt and stops where the trace levels out on each side. “Moves by” says how far the Tm shifts when either end moves 2 °C: a large value means the range matters."),
        shiny::span("Checked on 403 of the lab's UCP1 samples and on mixtures of known make-up: about 0.5 °C from the right value when the range covers the whole melt, and 97% of a real shift reported. For one clean melt it sits within about 1 °C of the peak's top."),
        shiny::span("To separate the parts of a melt, use Peak deconvolution. For the RotorGene's own Tm, use QC compare.")))
  )

  ws_layout(
    nav = nav, toolbar = toolbar,
    plot = shiny::div(class = "dcv-area",
      shiny::conditionalPanel("input.view != 'all'", ns = ns, class = "dcv-view",
        shiny::uiOutput(ns("verdict"), class = "dcv-verdict"),
        shiny::div(class = "dcv-plot", plotly::plotlyOutput(ns("plot"), height = "100%"))),
      shiny::conditionalPanel("input.view == 'all'", ns = ns, class = "dcv-view", style = "display:none",
        shiny::div(class = "dcv-grid", shiny::uiOutput(ns("grid_box"))))),
    dock_title = "Results",
    dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(
      sw("tab", c("Samples" = "smp", "Repeats" = "reps"), "Table"),
      shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"),
      cg_table_button(ns)),
    dock = shiny::tagList(
      shiny::conditionalPanel("input.tab != 'reps'", ns = ns, reactable::reactableOutput(ns("smp_tbl"))),
      shiny::conditionalPanel("input.tab == 'reps'", ns = ns, style = "display:none", reactable::reactableOutput(ns("rep_tbl")))),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server ===========================================================================
avg_ws_server <- function(id, dark = shiny::reactive(FALSE), share = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    store <- cpm_store(input, session, "avg", "Peak averaging", share = share,
      example = function() { p <- cpm_example_path("cpm_deconv_example.csv"); if (!is.null(p)) list(list(path = p, name = "WT.csv")) })
    runs <- store$runs; smp <- store$smp; sel <- store$sel; active <- store$active
    store$edits()
    ranges <- shiny::reactiveVal(list())          # condition -> c(from, to), for the ranges set by hand
    memo <- new.env(parent = emptyenv())          # main peaks already found, by run and column

    shiny::observeEvent(input$clear, {
      ranges(list()); for (i in c("show_tm", "show_std")) shiny::updateCheckboxInput(session, i, value = TRUE)
      shiny::updateTextInput(session, "title", value = ""); store$load_example()
    }, ignoreInit = TRUE)
    start <- shiny::observe({ start$destroy(); tryCatch(store$load_example(), error = function(e)
      message("[Peak averaging] example load failed: ", conditionMessage(e))) })

    # ---- Conditions and their ranges -------------------------------------------------------
    # Samples share a range when they have the same protein and condition (spellings don't matter).
    .key <- function(s) paste(s$role, cpm_key(s$prot), if (s$role == "std") "" else cpm_cond_key(s$cond), sep = "\r")
    .label <- function(s) if (s$role == "std") paste(s$prot, "standard") else if (s$role == "lig") s$cond else paste(s$prot, s$cond)
    top <- function(s, R) {                       # the sample's main peak, as QC compare finds it
      k <- paste(s$run, s$col)
      if (is.null(memo[[k]])) { r <- R[[s$run]]; memo[[k]] <- cpm_main_peak(cpm_peaks(r$T, r$Y[, s$col], cpm_threshold(r)))$tm }
      memo[[k]]
    }
    groups <- shiny::reactive({
      S <- active(); R <- runs(); U <- ranges(); if (!length(S)) return(list())
      k <- vapply(S, .key, ""); G <- split(names(S), factor(k, unique(k)))
      lapply(stats::setNames(names(G), names(G)), function(key) {
        ids <- G[[key]]; s1 <- S[[ids[1]]]; sug <- pa_suggest(vapply(ids, function(i) top(S[[i]], R), 0), R[[s1$run]]$T); u <- U[[key]]
        list(key = key, ids = ids, label = .label(s1), sug = sug, r = if (!is.null(u)) u else sug, set = !is.null(u))
      })
    })
    set_range <- function(id, end, v) {
      s <- smp()[[id %||% ""]]; if (is.null(s)) return(); g <- groups()[[.key(s)]]; v <- cpm_num(v)
      if (is.null(g) || !is.finite(v) || !end %in% 1:2) return()
      T <- runs()[[s$run]]$T; r <- g$r; if (!all(is.finite(r))) r <- range(T); r[end] <- round(min(max(v, min(T)), max(T)), 2); r <- sort(r)
      if (r[2] - r[1] < 4) { shiny::showNotification("A range needs to span at least 4 °C.", type = "warning", duration = 4); r <- g$r }
      U <- ranges(); U[[g$key]] <- r; ranges(U)
    }
    shiny::observeEvent(input$range_edit, { e <- input$range_edit; set_range(e$id, as.integer(e$end), e$v) })
    shiny::observeEvent(input$range_reset, { s <- smp()[[input$range_reset]]; if (is.null(s)) return(); U <- ranges(); U[[.key(s)]] <- NULL; ranges(U) })
    shiny::observeEvent(input$drag, { e <- input$drag; set_range(sel(), as.integer(e$i) + 1L, e$x) })   # a line dragged on the plot

    # ---- Measurements ---------------------------------------------------------------------------
    meas <- shiny::reactive({
      S <- active(); R <- runs(); out <- list()
      for (g in groups()) for (id in g$ids) {
        s <- S[[id]]; r <- R[[s$run]]; m <- pa_measure(r$T, r$Y[, s$col], g$r[1], g$r[2])
        m$key <- g$key; m$r <- if (!is.null(m$a)) c(m$a$lo, m$a$hi) else g$r; out[[id]] <- m
      }
      out
    })
    stds_of <- function(s, S) Filter(function(x) x$role == "std" && x$run == s$run && x$prot == s$prot, S)
    results <- shiny::reactive({
      S <- active(); M <- meas(); R <- runs(); G <- groups(); ids <- intersect(names(S), names(M)); if (!length(ids)) return(NULL)
      do.call(rbind, lapply(ids, function(id) {
        s <- S[[id]]; m <- M[[id]]; g <- G[[m$key]]; st <- if (s$role == "sample") stds_of(s, S) else list()
        t0 <- vapply(st, function(x) M[[x$id]]$tm, 0); t0 <- if (length(t0) && any(is.finite(t0))) mean(t0, na.rm = TRUE) else NA_real_
        note <- c(if (nzchar(s$flag)) s$flag, pa_notes(m, m$r[1], m$r[2]),
                  if (s$role == "sample" && !length(st)) "No standard for this protein in the run" else if (s$role == "sample" && !is.finite(t0)) "The standard has no Tm")
        data.frame(id = id, run = R[[s$run]]$name, name = s$name, prot = if (s$role == "lig") "" else s$prot, cond = s$cond, role = s$role, group = g$label, key = m$key,
          lo = m$r[1], hi = m$r[2], set = g$set, n_group = length(g$ids), tm = m$tm, dtm = if (s$role == "sample") m$tm - t0 else NA_real_, moves = m$moves,
          area = m$area, note = paste(note, collapse = "; "), stringsAsFactors = FALSE)
      }))
    })
    # Samples with the same protein and condition, averaged.
    repeats <- shiny::reactive({
      r <- results(); if (is.null(r)) return(NULL); r <- r[r$role != "lig", , drop = FALSE]; if (!nrow(r)) return(NULL)
      ms <- function(v) { v <- v[is.finite(v)]; c(if (length(v)) mean(v) else NA_real_, if (length(v) > 1) stats::sd(v) else NA_real_) }
      do.call(rbind, lapply(split(r, factor(r$key, unique(r$key))), function(q) {
        t <- ms(q$tm); d <- ms(q$dtm)
        data.frame(group = q$group[1], prot = q$prot[1], cond = q$cond[1], role = q$role[1], n = nrow(q), lo = q$lo[1], hi = q$hi[1], set = q$set[1],
          tm = t[1], tm_sd = t[2], each = paste(cg_fmt(q$tm, 1), collapse = ", "), dtm = d[1], dtm_sd = d[2],
          note = if (any(nzchar(q$note))) sprintf("%d of %d with a note", sum(nzchar(q$note)), nrow(q)) else "", row.names = NULL, stringsAsFactors = FALSE)
      }))
    })

    # ---- Navigator ----------------------------------------------------------------------------
    output$n_runs <- shiny::renderText(length(runs()))
    output$sample_list <- shiny::renderUI({
      M <- meas()
      cpm_nav_list(ns, runs(), smp(), sel(), function(s) {
        m <- M[[s$id]]; if (is.null(m) || !is.finite(m$tm)) return("no Tm")
        sprintf("%.1f °C", m$tm)
      })
    })
    output$other_runs <- shiny::renderUI(cpm_other_runs(ns, store$others()))

    # ---- Selected sample and its range --------------------------------------------------------------
    output$sample_editor <- shiny::renderUI({
      s <- smp()[[sel() %||% ""]]
      if (is.null(s)) return(shiny::div(class = "hint", "Select a sample in the navigator or the table."))
      shiny::tagList(
        pp_fld("Name", cpm_box(ns, s, "name", "Sample name")),
        pp_fld("This is", cpm_pick(ns, s, "role", "What the sample is", CPM_ROLES)),
        if (s$role != "lig") cpm_protein_field(ns, s),
        if (s$role == "sample") pp_fld("Condition", cpm_box(ns, s, "cond", "Condition")),
        shiny::div(class = "hint", switch(s$role,
          std = "Protein on its own. Samples of the same protein in this run are compared with it.",
          lig = "The ligand on its own. It has a range of its own and isn't compared with a standard.",
          "Samples with the same protein and condition share a range and are averaged under Repeats.")),
        cpm_flag_note(s))
    })
    output$range_editor <- shiny::renderUI({
      s <- smp()[[sel() %||% ""]]
      if (is.null(s)) return(shiny::div(class = "hint", "Select a sample."))
      if (!isTRUE(s$on)) return(shiny::div(class = "hint", "Tick the sample to measure it."))
      g <- groups()[[.key(s)]]; if (is.null(g)) return(NULL); n <- length(g$ids)
      box <- function(end, v) shiny::tags$input(type = "number", step = "0.5", class = "num", value = if (is.finite(v)) sprintf("%.1f", v),
        `aria-label` = if (end == 1) "Range from" else "Range to", onchange = .js_event(ns("range_edit"), sprintf("{id:'%s', end:%d, v:this.value}", s$id, end)))
      shiny::tagList(
        pp_fld("From – to (°C)", shiny::div(class = "rng", box(1, g$r[1]), shiny::span("–"), box(2, g$r[2]))),
        shiny::div(class = "hint", if (n == 1) sprintf("Used by this sample only (%s).", g$label) else sprintf("Shared by the %d samples of %s.", n, g$label)),
        shiny::div(class = "hint", if (g$set) shiny::tagList(sprintf("Set by you. The suggested one is %.1f–%.1f °C. ", g$sug[1], g$sug[2]),
            shiny::tags$a(onclick = .js_event(ns("range_reset"), sprintf("'%s'", s$id)), style = "cursor:pointer", "Use it"))
          else sprintf("Suggested: %g °C either side of the main peak%s. Drag the blue lines on the plot or type, so it takes in the whole melt.", PA$pad, if (n > 1) "s of its samples" else "")))
    })

    # ---- One sample ---------------------------------------------------------------------------------
    shown <- shiny::reactive({
      s <- smp()[[sel() %||% ""]]; if (is.null(s)) return(NULL)
      r <- runs()[[s$run]]; if (is.null(r)) return(NULL)
      on <- isTRUE(s$on); st <- if (s$role == "sample") stds_of(s, active()) else list()
      list(s = s, run = r$name, T = r$T, y = r$Y[, s$col], m = if (on) meas()[[s$id]], g = if (on) groups()[[.key(s)]],
           std = if (length(st)) r$Y[, st[[1]]$col], std_name = if (length(st)) st[[1]]$name)
    })
    output$verdict <- shiny::renderUI({
      d <- shown(); if (is.null(d)) return(NULL)
      if (is.null(d$m)) return(shiny::tagList(shiny::tags$b(d$s$name), shiny::span(paste0(if (nzchar(d$s$flag)) paste0(d$s$flag, ". "), "Tick the sample to measure it."))))
      r <- results(); i <- match(d$s$id, r$id); dt <- if (!is.na(i)) r$dtm[i] else NA_real_
      shiny::tagList(shiny::tags$b(d$s$name),
        if (is.finite(d$m$tm)) shiny::span(class = "dcv-tag", sprintf("Tm %.1f °C", d$m$tm)) else shiny::span(class = "dcv-tag broad", "No Tm"),
        if (is.finite(dt)) shiny::span(sprintf("%s °C against the standard.", cpm_sign(dt))),
        shiny::span(sprintf("Range %.1f–%.1f °C%s.", d$m$r[1], d$m$r[2], if (length(d$g$ids) > 1) sprintf(", shared by %d samples", length(d$g$ids)) else "")),
        if (!is.na(i) && nzchar(r$note[i])) shiny::span(class = "note-w", paste0(r$note[i], ".")))
    })
    output$plot_hint <- shiny::renderText(if (identical(input$view, "all")) "Click a sample to open it" else "Drag the blue lines to move the range · drag elsewhere to zoom · double-click to reset")

    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); d <- shown()
      base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2), margin = list(l = 64, r = 20, t = 30, b = 46))
      if (is.null(d)) return(do.call(plotly::layout, c(list(plotly::plot_ly(type = "scatter", mode = "lines")), base, list(
        xaxis = list(visible = FALSE), yaxis = list(visible = FALSE), annotations = list(list(text = "No run open. Use Open… or Load example in the navigator.",
          showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      v <- .pa_view(d); a <- d$m$a; tm <- d$m$tm %||% NA_real_; ann <- list(); shapes <- list(); pl <- plotly::plot_ly()
      line <- function(pl, x, y, name, col, w = 1.6, dash = "solid", hover = TRUE, legend = TRUE) plotly::add_trace(pl, x = x, y = y, type = "scatter", mode = "lines", name = name,
        line = list(color = col, width = w, dash = dash), showlegend = legend, hoverinfo = if (hover) "y" else "skip", hovertemplate = if (hover) paste0("%{y:.3f}<extra>", htmltools::htmlEscape(name), "</extra>"))
      if (isTRUE(input$show_std) && !is.null(d$std)) pl <- line(pl, d$T, d$std, d$std_name, tok$ink3, 1.4, "dash")
      if (!is.null(a)) {
        pl <- plotly::add_trace(pl, x = c(a$T, rev(a$T)), y = c(pmax(a$y, a$base), rev(a$base)), type = "scatter", mode = "lines", fill = "toself",
          fillcolor = .cg_alpha(tok$data[1], 0.2), line = list(width = 0), name = "Area above the baseline", hoverinfo = "skip")
        pl <- line(pl, a$T, a$base, "Baseline", tok$ink3, 1.2, "dot", hover = FALSE)
        if (is.finite(tm)) {
          yt <- stats::approx(a$T, a$y, tm)$y; yb <- stats::approx(a$T, a$base, tm)$y
          pl <- line(pl, c(tm, tm), c(yb, yt), "Tm", tok$data[2], 2, "dash", hover = FALSE, legend = FALSE)
          if (isTRUE(input$show_tm)) ann[[length(ann) + 1]] <- list(x = tm, y = yt, xref = "x", yref = "y", text = sprintf("<b>Tm %.1f °C</b>", tm), showarrow = TRUE,
            arrowhead = 0, arrowwidth = 1, arrowcolor = tok$line_strong, ax = 0, ay = -28, font = list(size = 12, color = tok$ink),
            bgcolor = .cg_alpha(tok$surface, 0.88), bordercolor = tok$data[2], borderwidth = 1, borderpad = 3)
        }
        for (x in c(a$lo, a$hi)) {
          shapes[[length(shapes) + 1]] <- list(type = "line", x0 = x, x1 = x, y0 = 0, y1 = 1, xref = "x", yref = "paper", line = list(color = tok$accent, width = 2.5))
          ann[[length(ann) + 1]] <- list(x = x, y = 1, xref = "x", yref = "paper", yanchor = "bottom", showarrow = FALSE, text = sprintf("%.1f", x), font = list(size = 11, color = tok$accent))
        }
      }
      pl <- plotly::add_trace(pl, x = d$T, y = d$y, type = "scatter", mode = "lines+markers", name = "Measured", marker = list(size = 5, color = tok$ink),
        line = list(color = .cg_alpha(tok$ink, 0.35), width = 1), hovertemplate = "%{y:.3f}<extra>Measured</extra>")
      ax <- function(title, extra = list()) c(list(title = list(text = title, font = list(color = tok$ink2, size = 12)), gridcolor = tok$line, linecolor = tok$line_strong,
        zeroline = FALSE, showline = TRUE, ticks = "outside", tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11)), extra)
      ttl <- trimws(input$title %||% "")
      lay <- list(xaxis = ax("Temperature (°C)", list(range = v$x)), yaxis = ax("dF/dT", list(range = v$y)), annotations = ann, shapes = shapes,
        hovermode = "x unified", showlegend = TRUE, dragmode = "zoom",
        legend = list(x = 0.995, y = 0.995, xanchor = "right", yanchor = "top", bgcolor = .cg_alpha(tok$surface, 0.9), bordercolor = tok$line, borderwidth = 1, font = list(size = 11, color = tok$ink2)),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))
      if (nzchar(ttl)) lay$title <- list(text = htmltools::htmlEscape(ttl), font = list(size = 14, color = tok$ink))
      pl <- do.call(plotly::layout, c(list(pl), base, lay))
      pl <- plotly::config(pl, displaylogo = FALSE, edits = list(shapePosition = TRUE),
        modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
      htmlwidgets::onRender(pl, .pa_drag_js, data = ns("drag"))
    })

    # ---- All samples ------------------------------------------------------------------------------------
    grid_data <- shiny::reactive({
      S <- active(); R <- runs(); M <- meas(); many <- length(R) > 1
      lapply(unname(Filter(function(s) !is.null(M[[s$id]]$a), S)), function(s) {
        r <- R[[s$run]]; list(id = s$id, title = s$name, sub = if (many) r$name else "", T = r$T, y = r$Y[, s$col], m = M[[s$id]])
      })
    })
    grid_cols <- shiny::reactive({
      w <- session$clientData[[paste0("output_", ns("grid"), "_width")]] %||% 900
      max(1L, min(6L, as.integer(w %/% 230), length(grid_data())))
    })
    output$grid_box <- shiny::renderUI({
      n <- length(grid_data())
      shiny::plotOutput(ns("grid"), height = sprintf("%dpx", 200L * max(1L, as.integer(ceiling(n / grid_cols()))) + 40L), click = ns("grid_click"))
    })
    output$grid <- shiny::renderPlot({
      g <- grid_data(); shiny::validate(shiny::need(length(g) > 0, "Tick samples in the navigator to measure them."))
      .pa_grid_figure(g, cg_tokens(dark()), grid_cols(), 10, isTRUE(input$show_tm))
    }, bg = "transparent", res = 96)
    shiny::observeEvent(input$grid_click, {
      k <- input$grid_click$panelvar1; if (is.null(k) || !k %in% names(smp())) return()
      sel(k); shinyjs::runjs(sprintf("document.querySelector('#%s button').click()", ns("view_sw")))
    })

    # ---- Tables --------------------------------------------------------------------------------------------
    look <- cpm_table_theme()
    pm <- function(v, s, d) ifelse(is.finite(v), ifelse(is.finite(s), sprintf("%.*f ± %.*f", d, v, d, s), sprintf("%.*f", d, v)), "—")
    rng <- function(a, b) ifelse(is.finite(a) & is.finite(b), sprintf("%.1f–%.1f", a, b), "—")
    right <- function(name, w, ...) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num", ...)
    note_col <- reactable::colDef(name = "Note", minWidth = 160, cell = function(v) if (!nzchar(v)) "" else shiny::span(class = "note-w", title = v, v))
    output$dock_sub <- shiny::renderText({
      r <- results(); if (is.null(r)) return("")
      if (identical(input$tab, "reps")) return("Mean ± SD of samples with the same protein and condition · ΔTm against the standard in each sample's run")
      n <- nrow(r); sprintf("%d sample%s%s · Tm = centre of the area above the baseline · Moves by = change when an end of the range moves %g °C",
        n, if (n == 1) "" else "s", if (length(runs()) > 1) sprintf(" from %d runs", length(runs())) else "", PA$nudge)
    })
    output$smp_tbl <- reactable::renderReactable({
      r <- results(); many <- length(runs()) > 1
      df <- if (is.null(r)) data.frame(name = character(0), run = character(0), group = character(0), range = character(0), tm = numeric(0), dtm = numeric(0), moves = numeric(0), note = character(0))
        else data.frame(name = r$name, run = r$run, group = r$group, range = paste0(rng(r$lo, r$hi), ifelse(r$set, " (set)", "")), tm = r$tm, dtm = r$dtm, moves = r$moves, note = r$note, stringsAsFactors = FALSE)
      reactable::reactable(df, selection = "single", onClick = "select", defaultSelected = { i <- match(shiny::isolate(sel()) %||% "", r$id); if (is.na(i)) NULL else i },
        compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = look, language = reactable::reactableLang(noData = "No samples measured"),
        rowStyle = reactable::JS("function(row){ return row && row.selected ? {background: 'var(--cg-accent-soft)'} : {}; }"),
        columns = list(.selection = reactable::colDef(show = FALSE), name = reactable::colDef(name = "Sample", minWidth = 136),
          run = reactable::colDef(name = "Run", minWidth = 112, show = many, class = "note-m", cell = function(v) shiny::span(class = "dcv-run", title = v, cpm_short(v, 16))),
          group = reactable::colDef(name = "Protein and condition", minWidth = 140), range = right("Range (°C)", 116),
          tm = right("Tm (°C)", 50, cell = function(v) cg_fmt(v, 1)), dtm = right("ΔTm vs standard", 66, cell = function(v) cpm_sign(v)),
          moves = right("Moves by (°C)", 60, cell = function(v) if (is.finite(v)) sprintf("±%.1f", v) else "—"), note = note_col))
    })
    shiny::observeEvent(reactable::getReactableState("smp_tbl", "selected"), {
      i <- reactable::getReactableState("smp_tbl", "selected"); r <- results()
      if (length(i) && !is.null(r) && i <= nrow(r) && !identical(r$id[i], sel())) sel(r$id[i])
    }, ignoreNULL = TRUE)
    shiny::observeEvent(sel(), {
      r <- shiny::isolate(results()); i <- shiny::isolate(reactable::getReactableState("smp_tbl", "selected")); j <- match(sel() %||% "", r$id)
      if (!is.na(j) && !(length(i) && i <= nrow(r) && identical(r$id[i], sel()))) reactable::updateReactable("smp_tbl", selected = j)
    }, ignoreInit = TRUE)
    output$rep_tbl <- reactable::renderReactable({
      q <- repeats()
      df <- if (is.null(q)) data.frame(prot = character(0), cond = character(0), range = character(0), n = integer(0), tm = character(0), each = character(0), dtm = character(0), note = character(0))
        else data.frame(prot = q$prot, cond = q$cond, range = paste0(rng(q$lo, q$hi), ifelse(q$set, " (set)", "")), n = q$n, tm = pm(q$tm, q$tm_sd, 1), each = q$each,
                        dtm = ifelse(q$role == "std", "", pm(q$dtm, q$dtm_sd, 1)), note = q$note, stringsAsFactors = FALSE)
      reactable::reactable(df, compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = look, language = reactable::reactableLang(noData = "No samples measured"),
        columns = list(prot = reactable::colDef(name = "Protein", minWidth = 96), cond = reactable::colDef(name = "Condition", minWidth = 108), range = right("Range (°C)", 116), n = right("n", 34),
          tm = right("Tm (°C)", 104), each = right("Each repeat (°C)", 150), dtm = right("ΔTm vs standard (°C)", 112), note = note_col))
    })

    # ---- Status bar ----------------------------------------------------------------------------------------------
    output$status <- shiny::renderUI({
      R <- runs(); S <- smp(); off <- sum(!vapply(S, function(s) isTRUE(s$on), TRUE)); n_set <- length(ranges())
      shiny::div(
        shiny::span(shiny::tags$i(class = "dot"), "Ready"),
        if (store$is_example()) shiny::span("Example data"),
        shiny::span(if (length(R)) sprintf("%d run%s · %d samples%s", length(R), if (length(R) == 1) "" else "s", length(S), if (off) sprintf(" (%d not measured)", off) else "") else "No run"),
        shiny::span(if (n_set) sprintf("%d range%s set by you", n_set, if (n_set == 1) "" else "s") else "Suggested ranges"),
        shiny::span("Thermal stability · Peak averaging · v2 preview"))
    })

    # ---- Exports ------------------------------------------------------------------------------------------------
    samples_df <- function() {
      r <- results(); if (is.null(r)) return(data.frame(Note = "No samples measured"))
      data.frame(Run = r$run, Sample = r$name, Protein = r$prot, Condition = r$cond, Sample_type = unname(c(std = "Standard", sample = "Protein + ligand", lig = "Ligand only")[r$role]),
        Range_from_C = round(r$lo, 2), Range_to_C = round(r$hi, 2), Range_set_by = ifelse(r$set, "you", "suggested"), Samples_sharing_range = r$n_group,
        Tm_C = round(r$tm, 2), dTm_vs_standard_C = round(r$dtm, 2), Moves_by_C = round(r$moves, 2), Area = signif(r$area, 4), Note = r$note, row.names = NULL, stringsAsFactors = FALSE)
    }
    reps_df <- function() {
      q <- repeats(); if (is.null(q)) return(data.frame(Note = "No samples measured"))
      data.frame(Protein = q$prot, Condition = q$cond, Range_from_C = round(q$lo, 2), Range_to_C = round(q$hi, 2), n = q$n, Tm_C = round(q$tm, 2), Tm_SD = round(q$tm_sd, 2),
        Each_repeat_C = q$each, dTm_vs_standard_C = round(q$dtm, 2), dTm_SD = round(q$dtm_sd, 2), Note = q$note, row.names = NULL, stringsAsFactors = FALSE)
    }
    set_df <- function() data.frame(Setting = c("Tm", "Baseline", "Range", "Suggested range", "Moves by", "Exported"),
      Value = c("Centre of the area under the dF/dT trace and above the baseline", "Straight line joining the trace at the two ends of the range",
                "One per protein and condition, shared by its repeats", sprintf("%g C either side of the main peaks of its samples", PA$pad),
                sprintf("Largest change in Tm when either end of the range moves %g C", PA$nudge), format(Sys.time(), "%Y-%m-%d %H:%M:%S")), stringsAsFactors = FALSE)
    output$copy_btn <- shiny::renderUI(cg_copy_button(cpm_tsv(if (identical(input$tab, "reps")) reps_df() else samples_df())))
    # ---- The table as a publication table --------------------------------------------------------
    # Whichever tab is showing. Essential keeps the melting point and the shift; full detail
    # keeps every column.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      reps <- identical(input$tab, "reps")
      d <- if (reps) reps_df() else samples_df()
      if (is.null(d) || !nrow(d) || (!is.null(d$Note) && ncol(d) == 1)) return(NULL)
      if (identical(style, "full")) return(cg_tbl_from_df(d))
      cg_tbl_from_df(d, cols = if (reps)
        c(Protein = "Protein", Condition = "Condition", n = "n", Tm_C = "Tm (°C)", Tm_SD = "SD",
          dTm_vs_standard_C = "ΔTm (°C)", dTm_SD = "SD")
        else c(Sample = "Sample", Protein = "Protein", Condition = "Condition", Tm_C = "Tm (°C)",
               dTm_vs_standard_C = "ΔTm (°C)"))
    }
    cg_table_wire(input, output, session, tbl_spec, "CPM_peak_averaging", "Export the table as a figure")

    output$dl_csv <- shiny::downloadHandler(
      filename = function() ts_filename(if (identical(input$tab, "reps")) "CPM_peak_averaging_repeats" else "CPM_peak_averaging", "csv"),
      content = function(file) utils::write.csv(if (identical(input$tab, "reps")) reps_df() else samples_df(), file, row.names = FALSE, na = ""))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename("CPM_peak_averaging", "xlsx"),
      content = function(file) {
        wb <- openxlsx::createWorkbook(); bold <- openxlsx::createStyle(textDecoration = "bold")
        for (n in c("Samples", "Repeats", "Settings")) { openxlsx::addWorksheet(wb, n); openxlsx::writeData(wb, n, switch(n, Samples = samples_df(), Repeats = reps_df(), set_df()), headerStyle = bold) }
        openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
      })
    output$dl_curves <- shiny::downloadHandler(filename = function() ts_filename("CPM_peak_averaging_curve", "csv"),
      content = function(file) {
        d <- shown(); if (is.null(d)) { utils::write.csv(data.frame(Note = "No sample selected"), file, row.names = FALSE); return() }
        out <- data.frame(Temperature_C = d$T, Measured_dFdT = d$y); a <- d$m$a
        if (!is.null(a)) { k <- d$T >= a$lo & d$T <= a$hi; b <- stats::approx(a$T, a$base, d$T)$y; out$Baseline <- ifelse(k, signif(b, 6), NA); out$Above_baseline <- ifelse(k, signif(pmax(d$y - b, 0), 6), NA) }
        utils::write.csv(out, file, row.names = FALSE, na = "")
      })

    panels <- function(w, n) max(1L, min(6L, as.integer(w %/% 42), n))                # panels across, about 42 mm each
    shiny::observeEvent(input$export_open, {
      all <- identical(input$view, "all"); n <- if (all) length(grid_data()) else 0L
      shiny::showModal(export_modal(ns, if (all) "Export all samples" else "Export this sample", show_range = FALSE,
        size = if (n > 0) c(180, min(600, 12 + 36 * ceiling(n / panels(180, n)))),
        hint = "Figures are drawn white with black axes and show the same as the screen."))
    })
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_peak_averaging", input$exp_fmt %||% "tiff"),
      content = function(file) {
        pt <- as.numeric(input$exp_pt %||% 8); w <- as.numeric(input$exp_w %||% 180)
        g <- if (identical(input$view, "all")) {
          q <- grid_data(); if (!length(q)) stop("No samples measured.")
          .pa_grid_figure(q, cg_tokens(FALSE), panels(w, length(q)), pt, isTRUE(input$show_tm), TRUE)
        } else {
          d <- shown(); if (is.null(d)) stop("No sample selected.")
          .pa_figure(d, pt, isTRUE(input$show_tm), isTRUE(input$show_std), trimws(input$title %||% ""))
        }
        export_save(file, g, input)
        shiny::removeModal()
      })

    shiny::reactive(list(results = results(), repeats = repeats()))
  })
}

# ---- Dragging the range ------------------------------------------------------------------------
# The range's two ends are the plot's only shapes, and can be dragged (config edits.shapePosition).
# A drag is sent as {i: 0 for the lower end or 1 for the upper, x}. Plotly is rebuilt on
# every redraw, so the listener is attached again each time.
.pa_drag_js <- "function(el, x, id) {
  el.on('plotly_relayout', function(e) {
    if (!e) return;
    var got = {};
    Object.keys(e).forEach(function(k) {
      var m = /^shapes\\[(\\d+)\\]\\.x[01]$/.exec(k);
      if (m) (got[m[1]] = got[m[1]] || []).push(+e[k]);
    });
    Object.keys(got).forEach(function(i) {
      var v = got[i].reduce(function(a, b) { return a + b; }, 0) / got[i].length;
      Shiny.setInputValue(id, {i: +i, x: v, n: Math.random()}, {priority: 'event'});
    });
  });
}"

# ---- Drawing ------------------------------------------------------------------------------------
# Axis limits: 30-85 C, or wider to show the whole range; the traces inside.
.pa_view <- function(d) {
  a <- d$m$a; lo <- if (!is.null(a)) a$lo - 5 else 30; hi <- if (!is.null(a)) a$hi + 5 else 85
  x <- c(max(min(d$T), min(30, lo)), min(max(d$T), max(85, hi))); k <- d$T >= x[1] & d$T <= x[2]
  r <- range(c(d$y[k], if (!is.null(d$std)) d$std[k]), finite = TRUE); if (diff(r) <= 0) r <- r + c(-1, 1)
  list(x = x, y = r + c(-0.06, 0.22) * diff(r))
}

# One sample, for export.
.pa_figure <- function(d, pt, lab, std, title) {
  tok <- cg_tokens(FALSE); v <- .pa_view(d); a <- d$m$a; tm <- d$m$tm %||% NA_real_; g <- ggplot2::ggplot()
  if (!is.null(a)) g <- g + ggplot2::geom_ribbon(data = data.frame(x = a$T, lo = a$base, hi = pmax(a$y, a$base)), ggplot2::aes(x, ymin = lo, ymax = hi), fill = tok$data[1], alpha = 0.25) +
    ggplot2::annotate("line", x = a$T, y = a$base, linetype = "11", linewidth = 0.3, colour = "grey45")
  if (std && !is.null(d$std)) g <- g + ggplot2::geom_line(data = data.frame(x = d$T, y = d$std, l = d$std_name), ggplot2::aes(x, y, linetype = l), colour = "grey55", linewidth = 0.4) +
    ggplot2::scale_linetype_manual(values = "42")
  g <- g + ggplot2::geom_line(data = data.frame(x = d$T, y = d$y), ggplot2::aes(x, y), colour = "grey35", linewidth = 0.3) +
    ggplot2::geom_point(data = data.frame(x = d$T, y = d$y), ggplot2::aes(x, y), size = pt * 0.09, colour = "black")
  if (!is.null(a) && is.finite(tm)) {
    yt <- stats::approx(a$T, a$y, tm)$y; yb <- stats::approx(a$T, a$base, tm)$y
    g <- g + ggplot2::annotate("segment", x = tm, xend = tm, y = yb, yend = yt, colour = tok$data[2], linetype = "22", linewidth = 0.5)
    if (lab) g <- g + ggplot2::annotate("label", x = tm, y = yt + 0.04 * diff(v$y), label = sprintf("Tm %.1f °C", tm), vjust = 0, size = pt * 0.95 / ggplot2::.pt,
      fill = scales::alpha("white", 0.85), colour = "black", label.size = 0.2, label.padding = grid::unit(0.18, "lines"))
  }
  g + ggplot2::coord_cartesian(xlim = v$x, ylim = v$y, expand = FALSE) + ggplot2::labs(x = "Temperature (°C)", y = "dF/dT", title = if (nzchar(title)) title) + theme_cg_figure(pt) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = pt + 2))
}

# Every measured sample in small panels, on screen and for export.
.pa_grid_figure <- function(L, tok, ncol, pt, lab, export = FALSE) {
  ink <- if (export) "black" else tok$ink; ink2 <- if (export) "black" else tok$ink2; ids <- vapply(L, `[[`, "", "id")
  each <- function(f) { q <- do.call(rbind, lapply(L, function(d) { x <- f(d); if (is.null(x)) NULL else cbind(x, id = d$id) })); if (!is.null(q)) q$id <- factor(q$id, ids); q }
  P <- each(function(d) { v <- .pa_view(d); k <- d$T >= v$x[1] & d$T <= v$x[2]; data.frame(x = d$T[k], y = d$y[k]) })
  A <- each(function(d) { a <- d$m$a; data.frame(x = a$T, lo = a$base, hi = pmax(a$y, a$base)) })
  Q <- each(function(d) { a <- d$m$a; tm <- d$m$tm; if (!is.finite(tm)) return(NULL); data.frame(x = tm, y0 = stats::approx(a$T, a$base, tm)$y, y1 = stats::approx(a$T, a$y, tm)$y, t = sprintf("%.1f", tm)) })
  names_ <- stats::setNames(vapply(L, function(d) if (nzchar(d$sub)) paste0(d$title, "\n", d$sub) else d$title, ""), ids)
  g <- ggplot2::ggplot() + ggplot2::geom_ribbon(data = A, ggplot2::aes(x, ymin = lo, ymax = hi), fill = tok$data[1], alpha = 0.3) +
    ggplot2::geom_line(data = A, ggplot2::aes(x, lo), linetype = "11", linewidth = 0.3, colour = if (export) "grey45" else tok$ink3) +
    ggplot2::geom_line(data = P, ggplot2::aes(x, y), colour = ink, linewidth = if (export) 0.3 else 0.5)
  if (!is.null(Q)) {
    g <- g + ggplot2::geom_segment(data = Q, ggplot2::aes(x = x, xend = x, y = y0, yend = y1), colour = tok$data[2], linetype = "22", linewidth = 0.5)
    if (lab) { Q$y1 <- Q$y1 + 0.06 * vapply(split(P$y, P$id), function(v) diff(range(v)), 0)[as.character(Q$id)]
      g <- g + ggplot2::geom_text(data = Q, ggplot2::aes(x, y1, label = t), vjust = 0, size = pt * 0.8 / ggplot2::.pt, colour = ink) }
  }
  g + ggplot2::facet_wrap(~ id, ncol = ncol, scales = "free_y", labeller = ggplot2::as_labeller(names_)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, if (lab) 0.25 else 0.06)), breaks = scales::breaks_extended(4)) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(x = "Temperature (°C)", y = "dF/dT") + theme_cg_figure(pt) +
    ggplot2::theme(text = ggplot2::element_text(colour = ink), axis.text = ggplot2::element_text(colour = ink2, size = pt * 0.85), axis.title = ggplot2::element_text(colour = ink2),
      axis.line = ggplot2::element_line(colour = ink2), axis.ticks = ggplot2::element_line(colour = ink2), strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = ink, face = "bold", size = pt * 0.9, hjust = 0),
      plot.background = ggplot2::element_rect(fill = if (export) "white" else tok$surface, colour = NA), panel.background = ggplot2::element_blank())
}
