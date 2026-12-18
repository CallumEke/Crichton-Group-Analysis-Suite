################################################################################
#  ws_qc.R  --  CPM QC workspace (Dec 2026 redesign)
################################################################################
#
#  The routine check after a purification: does the protein melt cleanly, and
#  does its Tm move with GDP? Replaces mod_cpm_qc.R and its two modes (two
#  samples, or three to ten): tick the samples you want, in any number.
#
#    Navigator    runs and samples; tick = shown
#    Plot         raw fluorescence over dF/dT, beside the Tm and ΔTm charts
#    Tables       Samples (one row each) and Averages (repeats of a condition)
#    Properties   the selected sample, the Tm, what is shown
#
#  Tm is the temperature at the top of a dF/dT peak, found the way the RotorGene
#  software finds it (cpm_peaks() in R/cpm_runs.R), with the run's own threshold.
#  When a trace has several peaks the one that stands out most is used; another
#  can be picked.
#  This tool deliberately does nothing cleverer: for split or shouldered peaks use
#  Peak averaging or Peak deconvolution.
#
################################################################################

QC_LEGEND <- c("Above the plot" = "above", "Inside, top left" = "tl", "Inside, top right" = "tr", "None" = "none")

# ==== UI ===========================================================================
qc_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  toolbar <- shiny::tagList(
    cpm_switch(ns, "view", c("Everything" = "all", "Traces" = "traces", "Tm" = "tm"), "View"),
    shiny::span(class = "hint", "Hover for values · drag to zoom · double-click to reset"),
    shiny::div(class = "r",
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
      shiny::downloadButton(ns("dl_traces"), "Traces CSV", class = "cg-btn"))
  )
  props <- shiny::tagList(
    pp_group("Selected sample", shiny::uiOutput(ns("sample_editor"))),
    pp_group("Tm",
      pp_fld("Compare with", shiny::uiOutput(ns("ref_ui"), inline = TRUE)),
      pp_fld("Temperature range (°C)", .akta_range_inputs(ns("t_lo"), ns("t_hi"), "all", "all", "Temperature")),
      pp_fld("Peak threshold", shiny::numericInput(ns("th"), NULL, NA, step = 0.05)),
      shiny::div(class = "hint", shiny::textOutput(ns("th_note"), inline = TRUE))),
    pp_group("Traces",
      shiny::checkboxInput(ns("show_raw"), "Raw fluorescence", TRUE),
      shiny::checkboxInput(ns("show_dfdt"), "dF/dT", TRUE),
      shiny::checkboxInput(ns("show_tm"), "Tm on the dF/dT peaks", TRUE),
      shiny::checkboxInput(ns("show_th"), "The threshold", FALSE),
      shiny::checkboxInput(ns("fit_f"), "Fit the fluorescence axis to the data", FALSE),
      pp_fld("Legend", shiny::selectInput(ns("legend"), NULL, QC_LEGEND, width = "150px", selectize = FALSE)),
      pp_fld("Line width", shiny::numericInput(ns("lw"), NULL, 1.8, min = 0.5, max = 4, step = 0.1))),
    pp_group("Tm charts",
      shiny::checkboxInput(ns("bar_lab"), "Tm on the bars", TRUE),
      shiny::checkboxInput(ns("bracket"), "ΔTm bracket beside two bars", FALSE),
      shiny::checkboxInput(ns("avg"), "Average repeats", TRUE),
      pp_fld("Title", shiny::textInput(ns("title"), NULL, "", placeholder = "none", width = "150px")),
      shiny::div(class = "hint", "Exported figures show the same as the screen."))
  )
  ws_layout(
    nav = cpm_nav_ui(ns, "Ticked samples are shown. Open the repeats of an experiment together to average them."),
    toolbar = toolbar,
    plot = shiny::div(class = "qc-area", id = ns("area"), `data-view` = "all",
      shiny::uiOutput(ns("verdict"), class = "dcv-verdict"),
      shiny::div(class = "qc-cols",
        shiny::div(class = "qc-traces", plotly::plotlyOutput(ns("traces"), height = "100%")),
        shiny::div(class = "qc-charts", shiny::plotOutput(ns("charts"), height = "100%")))),
    dock_title = "Tm",
    dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(
      cpm_switch(ns, "tab", c("Samples" = "smp", "Averages" = "avg"), "Table"),
      shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"),
      cg_table_button(ns)),
    dock = shiny::tagList(
      shiny::conditionalPanel("input.tab != 'avg'", ns = ns, reactable::reactableOutput(ns("tbl"))),
      shiny::conditionalPanel("input.tab == 'avg'", ns = ns, style = "display:none", reactable::reactableOutput(ns("avg_tbl")))),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server ===========================================================================
qc_ws_server <- function(id, dark = shiny::reactive(FALSE), share = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    store <- cpm_store(input, session, "qc", "QC compare", extra = list(tm = NA_real_, colour = NA_character_), share = share,
      example = function() Filter(Negate(is.null), lapply(1:3, function(k) { p <- cpm_example_path(sprintf("cpm_qc_rep%d.csv", k)); if (!is.null(p)) list(path = p, name = sprintf("HsUCP1 repeat %d.csv", k)) })))
    runs <- store$runs; smp <- store$smp; sel <- store$sel; active <- store$active

    shiny::observeEvent(input$clear, {
      for (i in c("t_lo", "t_hi")) shiny::updateNumericInput(session, i, value = "")
      shiny::updateNumericInput(session, "th", value = NA); shiny::updateNumericInput(session, "lw", value = 1.8)
      for (i in c("show_raw", "show_dfdt", "show_tm", "bar_lab", "avg")) shiny::updateCheckboxInput(session, i, value = TRUE)
      for (i in c("show_th", "fit_f", "bracket")) shiny::updateCheckboxInput(session, i, value = FALSE)
      shiny::updateSelectInput(session, "legend", selected = "above"); shiny::updateTextInput(session, "title", value = "")
      store$load_example()
    }, ignoreInit = TRUE)
    start <- shiny::observe({ start$destroy(); tryCatch(store$load_example(), error = function(e) message("[QC] example load failed: ", conditionMessage(e))) })

    # The view switch only changes the layout, which the stylesheet does.
    shiny::observeEvent(input$view, shinyjs::runjs(sprintf("document.getElementById('%s').setAttribute('data-view','%s');setTimeout(function(){window.dispatchEvent(new Event('resize'))},30)",
      ns("area"), if (input$view %in% c("all", "traces", "tm")) input$view else "all")), ignoreInit = TRUE)

    # ---- Settings ------------------------------------------------------------------------
    range_t <- shiny::debounce(shiny::reactive({
      lo <- cpm_num(input$t_lo); hi <- cpm_num(input$t_hi); lo <- if (is.finite(lo)) lo else -Inf; hi <- if (is.finite(hi)) hi else Inf
      if (hi - lo < 5) c(-Inf, Inf) else c(lo, hi)
    }), 500)
    typed_th <- shiny::debounce(shiny::reactive(cpm_num(input$th)), 500)
    thresholds <- shiny::reactive({
      R <- runs(); S <- smp(); t <- typed_th()
      vapply(R, function(r) if (is.finite(t)) t else cpm_threshold(r, vapply(Filter(function(s) s$run == r$id && !nzchar(s$flag), S), `[[`, 0L, "col")), 0)
    })

    # ---- Samples: peaks and Tm ---------------------------------------------------------------
    cond_key <- function(s) paste(s$prot, s$cond, s$role, sep = "\r")
    group_key <- function(s) if (isFALSE(input$avg)) s$id else cond_key(s)
    colours <- shiny::reactive({                       # id -> colour; a colour belongs to the condition, ticked or not
      S <- smp(); tok <- cg_tokens(dark()); if (!length(S)) return(character(0))
      on <- vapply(S, function(s) s$on || !nzchar(s$flag), TRUE); g <- vapply(S, group_key, ""); k <- if (length(unique(g[on])) > length(tok$data)) vapply(S, cond_key, "") else g     # too many for one each: repeats share
      u <- unique(k[order(!on)]); own <- unname(tapply(vapply(S, function(s) s$colour, ""), g, function(v) c(v[!is.na(v)], NA)[1])[g])
      stats::setNames(ifelse(is.na(own), tok$data[(match(k, u) - 1L) %% length(tok$data) + 1L], own), names(S))
    })
    peaks <- shiny::reactive({
      R <- runs(); th <- thresholds(); rg <- range_t()
      lapply(active(), function(s) {
        r <- R[[s$run]]; p <- cpm_peaks(r$T, r$Y[, s$col], th[[s$run]], rg[1], rg[2]); m <- cpm_main_peak(p)
        list(p = p, auto = m$tm, below = m$below, tm = if (is.finite(s$tm)) s$tm else m$tm)
      })
    })
    # The names shown: a sample's own, with its run when two would look the same.
    shown_names <- shiny::reactive({
      S <- active(); R <- runs(); n <- vapply(S, `[[`, "", "name"); d <- n %in% n[duplicated(n)]
      n[d] <- paste0(n[d], " · ", vapply(S[d], function(s) R[[s$run]]$name, "")); n
    })
    ref_id <- shiny::reactive({ r <- input$ref %||% ""; if (r %in% names(active())) r else "" })
    results <- shiny::reactive({
      S <- active(); P <- peaks(); R <- runs(); if (!length(S)) return(NULL); rf <- ref_id(); tm <- vapply(P, `[[`, 0, "tm"); nm <- shown_names(); k <- vapply(S, group_key, "")
      base <- vapply(S, function(s) {
        if (nzchar(rf)) return(tm[[rf]])
        if (s$role != "sample") return(NA_real_)
        i <- names(Filter(function(x) x$role == "std" && x$run == s$run && x$prot == s$prot, S)); if (length(i)) mean(tm[i], na.rm = TRUE) else NA_real_
      }, 0)
      do.call(rbind, lapply(names(S), function(id) {
        s <- S[[id]]; r <- R[[s$run]]; p <- P[[id]]; y <- r$Y[, s$col]; raw <- if (!is.null(r$raw)) r$raw[, s$col]
        oth <- p$p$T[p$p$above & abs(p$p$T - p$tm) > 0.3]; n_oth <- length(oth)
        note <- c(if (nzchar(s$flag)) s$flag, if (!is.finite(p$tm)) "No peak found" else if (!is.finite(s$tm) && p$below) "Below the threshold: the RotorGene wouldn't report it",
                  if (is.finite(s$tm)) "Tm chosen by you", if (n_oth > 4) "Many peaks: noisy, or the threshold is low", if (!nzchar(rf) && s$role == "sample" && !is.finite(base[[id]])) "No standard for this protein in the run")
        data.frame(id = id, key = k[[id]], name = nm[[id]], own = s$name, run = r$name, prot = s$prot, cond = s$cond, role = s$role, tm = p$tm, dtm = p$tm - base[[id]],
          other = if (n_oth > 4) sprintf("%s … (%d)", paste(sprintf("%.1f", oth[1:3]), collapse = ", "), n_oth) else paste(sprintf("%.1f", oth), collapse = ", "),
          h = if (is.finite(p$tm)) stats::splinefun(r$T, y, "natural")(p$tm) else NA_real_, th = thresholds()[[s$run]],
          f_lo = if (is.null(raw)) NA_real_ else min(raw, na.rm = TRUE), f_hi = if (is.null(raw)) NA_real_ else max(raw, na.rm = TRUE), note = paste(note, collapse = "; "), stringsAsFactors = FALSE)
      }))
    })
    # One row per bar: a condition's repeats, or a single sample.
    groups <- shiny::reactive({
      r <- results(); if (is.null(r)) return(NULL); col <- colours()
      ms <- function(v) { v <- v[is.finite(v)]; c(if (length(v)) mean(v) else NA_real_, if (length(v) > 1) stats::sd(v) else NA_real_) }
      q <- do.call(rbind, lapply(split(r, factor(r$key, unique(r$key))), function(g) { t <- ms(g$tm); d <- ms(g$dtm)
        data.frame(key = g$key[1], label = if (nrow(g) > 1) g$own[1] else g$name[1], prot = g$prot[1], cond = g$cond[1], role = g$role[1], n = sum(is.finite(g$tm)), tm = t[1], tm_sd = t[2], dtm = d[1], dtm_sd = d[2],
                   each = paste(ifelse(is.finite(g$tm), sprintf("%.1f", g$tm), "–"), collapse = ", "), col = col[[g$id[1]]], row.names = NULL, stringsAsFactors = FALSE) }))
      q$label <- make.unique(q$label, sep = " "); q$vals <- lapply(q$key, function(k) r$tm[r$key == k]); q
    })

    # ---- Navigator ----------------------------------------------------------------------------
    output$n_runs <- shiny::renderText(length(runs()))
    output$sample_list <- shiny::renderUI({
      P <- peaks(); col <- colours()
      cpm_nav_list(ns, runs(), smp(), sel(), function(s) { t <- P[[s$id]]$tm; if (isTRUE(is.finite(t))) sprintf("%.1f °C", t) else "no peak" }, function(s) col[[s$id]])
    })
    output$other_runs <- shiny::renderUI(cpm_other_runs(ns, store$others()))

    # ---- Selected sample ------------------------------------------------------------------------
    output$sample_editor <- shiny::renderUI({
      s <- smp()[[sel() %||% ""]]; if (is.null(s)) return(shiny::div(class = "hint", "Select a sample in the list or the table."))
      p <- peaks()[[s$id]]
      shiny::tagList(
        pp_fld("Name", cpm_box(ns, s, "name", "Sample name")),
        pp_fld("Colour", shiny::tags$input(type = "color", value = colours()[[s$id]], `aria-label` = "Colour", onchange = cpm_send(ns, s$id, "colour"))),
        pp_fld("This is", cpm_pick(ns, s, "role", "What the sample is", CPM_ROLES)),
        if (s$role != "lig") cpm_protein_field(ns, s),
        if (s$role == "sample") pp_fld("Condition", cpm_box(ns, s, "cond", "Condition")),
        if (!is.null(p)) cpm_peak_field(ns, s, p$p, p$auto, s$tm, "Main peak"),
        cpm_flag_note(s))
    })
    store$edits(function(x, field, v) {
      if (field == "colour") x$colour <- if (nzchar(v)) v else NA_character_
      else if (field == "tm") { t <- cpm_num(v); if (nzchar(v) && (!is.finite(t) || t < 0 || t > 110)) { shiny::showNotification("Enter a Tm in °C, or leave it blank.", type = "warning"); return(NULL) }; x$tm <- t }
      else return(NULL)
      x
    })
    output$ref_ui <- shiny::renderUI({
      S <- active(); n <- shown_names(); ch <- c("Its own standard" = "", if (length(S)) stats::setNames(names(S), n))
      shiny::selectInput(ns("ref"), NULL, ch, selected = shiny::isolate(ref_id()), width = "150px", selectize = FALSE)
    })

    # ---- What the figures draw ------------------------------------------------------------------------
    traces_df <- shiny::reactive({
      S <- active(); R <- runs(); rg <- range_t(); n <- shown_names(); col <- colours(); if (!length(S)) return(NULL)
      g <- groups(); k <- vapply(S, group_key, ""); lab <- stats::setNames(g$label[match(k, g$key)], names(S))
      one <- function(id, kind) { s <- S[[id]]; r <- R[[s$run]]; x <- if (kind == "raw") r$Tr else r$T; y <- if (kind == "raw") r$raw else r$Y; if (is.null(y)) return(NULL); k <- x >= rg[1] & x <= rg[2]; data.frame(id = id, kind = kind, name = n[[id]], group = lab[[id]], x = x[k], y = y[k, s$col], col = col[[id]]) }
      do.call(rbind, c(lapply(names(S), one, "raw"), lapply(names(S), one, "dfdt")))
    })
    look <- shiny::reactive({
      d <- traces_df(); has_raw <- any(d$kind == "raw"); raw <- has_raw && !isFALSE(input$show_raw); der <- !isFALSE(input$show_dfdt) || !raw
      list(raw = raw, dfdt = der, tm = !isFALSE(input$show_tm), th = if (isTRUE(input$show_th)) unique(thresholds()[unique(vapply(active(), `[[`, "", "run"))]), full = !isTRUE(input$fit_f),
           legend = input$legend %||% "above", lw = { w <- cpm_num(input$lw); if (is.finite(w)) min(max(w, 0.3), 6) else 1.8 }, title = trimws(input$title %||% ""), bar_lab = !isFALSE(input$bar_lab), bracket = isTRUE(input$bracket),
           ref = if (nzchar(ref_id())) shown_names()[[ref_id()]] else { g <- groups(); k <- g$role == "std"; if (sum(k) == 1) g$label[k] else if (length(unique(g$prot[k])) == 1) "the standard in each run" else "each protein's standard" })
    })

    output$verdict <- shiny::renderUI({
      g <- groups(); if (is.null(g)) return(NULL)
      if (nzchar(ref_id())) { q <- g[is.finite(g$dtm) & abs(g$dtm) > 1e-9, , drop = FALSE]; what <- paste("compared with", shown_names()[[ref_id()]]) } else { q <- g[g$role == "sample" & is.finite(g$dtm), , drop = FALSE]; what <- "compared with its standard" }
      if (!nrow(q)) return(shiny::span("Tick a standard and a sample with ligand to see the shift."))
      m <- utils::head(q[order(-abs(q$dtm)), , drop = FALSE], 3)
      shiny::tagList(lapply(seq_len(nrow(m)), function(i) shiny::tagList(
        shiny::span(class = "dcv-tag", paste(cpm_sign(m$dtm[i]), "°C")), shiny::tags$b(m$label[i]), shiny::span(sprintf("Tm %.1f °C%s", m$tm[i], if (m$n[i] > 1) sprintf(", n = %d", m$n[i]) else "")))),
        shiny::span(paste0("(", what, if (nrow(q) > 3) sprintf("; largest 3 of %d", nrow(q)), ")")))
    })

    # ---- Traces ----------------------------------------------------------------------------------------
    output$traces <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); d <- traces_df(); L <- look()
      if (length(unique(d$group)) > 12) L$legend <- "none"                      # it would fill the plot; the list on the left has the colours
      base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)", font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2), margin = list(l = 64, r = 20, t = if (L$legend == "above") 14 else 24, b = 46))
      if (is.null(d)) return(do.call(plotly::layout, c(list(plotly::plot_ly(type = "scatter", mode = "lines")), base, list(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE), annotations = list(list(
        text = if (length(runs())) "Tick samples in the list to show them." else "No run open. Use Open… or Load example in the list.", showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      both <- L$raw && L$dfdt; r <- results(); pl <- plotly::plot_ly(); ax2 <- if (L$raw) "y2" else "y"; ann <- list(); shp <- list(); seen <- character(0)
      for (id in unique(d$id)) {
        for (k in c(if (L$raw) "raw", if (L$dfdt) "dfdt")) {
          q <- d[d$id == id & d$kind == k, ]; if (!nrow(q)) next
          pl <- plotly::add_trace(pl, x = q$x, y = q$y, type = "scatter", mode = "lines", name = q$group[1], legendgroup = q$group[1], yaxis = if (k == "dfdt") ax2 else "y", showlegend = !q$group[1] %in% seen,
            line = list(color = q$col[1], width = L$lw), hovertemplate = paste0(if (k == "raw") "%{y:.1f}" else "%{y:.3f}", "<extra>", htmltools::htmlEscape(q$name[1]), "</extra>")); seen <- c(seen, q$group[1])
        }
        m <- r[r$id == id, ]
        if (L$dfdt && L$tm && is.finite(m$tm) && is.finite(m$h)) {
          col <- d$col[d$id == id][1]; pl <- plotly::add_trace(pl, x = m$tm, y = m$h, type = "scatter", mode = "markers", yaxis = ax2, legendgroup = d$group[d$id == id][1], showlegend = FALSE, hoverinfo = "skip", marker = list(size = 8, color = col, line = list(color = tok$surface, width = 1.5)))
        }
      }
      if (L$dfdt && L$tm) { q <- .qc_labels(d, r); for (i in seq_len(nrow(q))) ann[[length(ann) + 1]] <- list(x = q$x[i], y = q$y[i], xref = "x", yref = if (ax2 == "y") "y" else "y2", text = sprintf("<b>%.1f</b>", q$tm[i]), showarrow = FALSE, yanchor = "bottom", yshift = 4,
        font = list(size = 12, color = tok$ink), bgcolor = .cg_alpha(tok$surface, 0.75)) }
      rx <- range(d$x); yr <- function(v, up) { z <- range(v, finite = TRUE); if (diff(z) <= 0) z <- z + c(-1, 1); z + c(-0.05, up) * diff(z) }
      ax <- function(title, extra = list()) c(list(title = list(text = title, font = list(color = tok$ink2, size = 12)), gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, showline = TRUE, ticks = "outside", tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11)), extra)
      lay <- list(xaxis = ax("Temperature (°C)", list(range = rx, anchor = if (both) "y2" else "y")), hovermode = "x unified", showlegend = L$legend != "none", annotations = ann,
        legend = if (L$legend == "above") list(orientation = "h", x = 0, y = 1.02, xanchor = "left", yanchor = "bottom", font = list(size = 11, color = tok$ink2))
          else list(x = if (L$legend == "tl") 0.01 else 0.99, y = 0.99, xanchor = if (L$legend == "tl") "left" else "right", yanchor = "top", bgcolor = .cg_alpha(tok$surface, 0.9), bordercolor = tok$line, borderwidth = 1, font = list(size = 11, color = tok$ink2)),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))
      if (L$raw) lay$yaxis <- ax("Fluorescence", list(domain = if (both) c(0.54, 1) else c(0, 1), range = if (L$full) c(0, max(100, d$y[d$kind == "raw"])) * c(1, 1.02) else yr(d$y[d$kind == "raw"], 0.06)))
      if (L$dfdt) {
        y <- d$y[d$kind == "dfdt"]; a <- ax("dF/dT", list(domain = if (both) c(0, 0.46) else c(0, 1), range = yr(c(y, 0, if (L$tm) .qc_labels(d, r)$y), 0.13), zeroline = TRUE, zerolinecolor = tok$line_strong)); if (L$raw) lay$yaxis2 <- a else lay$yaxis <- a
        for (t in L$th) shp[[length(shp) + 1]] <- list(type = "line", x0 = 0, x1 = 1, xref = "paper", y0 = t, y1 = t, yref = if (L$raw) "y2" else "y", line = list(color = tok$ink3, width = 1, dash = "dash"))
      }
      lay$shapes <- shp; if (nzchar(L$title)) { lay$title <- list(text = htmltools::htmlEscape(L$title), font = list(size = 14, color = tok$ink), x = 0.02, xanchor = "left"); base$margin$t <- 46 }
      pl <- do.call(plotly::layout, c(list(pl), base, lay))
      plotly::config(pl, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # ---- Tm charts ----------------------------------------------------------------------------------------
    output$charts <- shiny::renderPlot({
      g <- groups(); shiny::validate(shiny::need(!is.null(g) && any(is.finite(g$tm)), "No Tm to show.")); tok <- cg_tokens(dark()); L <- look(); L$title <- ""
      .qc_charts(g, L, 9.5, tok, FALSE, (session$clientData[[paste0("output_", ns("charts"), "_width")]] %||% 320) / 96, identical(input$view, "tm"))
    }, bg = "transparent", res = 96)

    # ---- Tables --------------------------------------------------------------------------------------------
    pm <- function(v, s, d) ifelse(is.finite(v), ifelse(is.finite(s), sprintf("%.*f ± %.*f", d, v, d, s), sprintf("%.*f", d, v)), "—")
    right <- function(name, w, ...) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num", ...)
    sgn <- cpm_sign
    output$dock_sub <- shiny::renderText({
      r <- results(); if (is.null(r)) return("")
      if (identical(input$tab, "avg")) "Mean ± SD of samples with the same protein and condition" else sprintf("%d sample%s · the same peaks as the RotorGene software", nrow(r), if (nrow(r) == 1) "" else "s")
    })
    output$tbl <- reactable::renderReactable({
      r <- results(); col <- colours(); many <- length(runs()) > 1
      df <- if (is.null(r)) data.frame(own = character(0), run = character(0), tm = numeric(0), dtm = numeric(0), other = character(0), h = numeric(0), f = character(0), note = character(0))
        else data.frame(own = r$own, run = r$run, tm = r$tm, dtm = r$dtm, other = r$other, h = r$h, f = ifelse(is.finite(r$f_lo), sprintf("%.0f–%.0f", r$f_lo, r$f_hi), "—"), note = r$note, stringsAsFactors = FALSE)
      reactable::reactable(df, selection = "single", onClick = "select", defaultSelected = { i <- match(shiny::isolate(sel()) %||% "", r$id); if (is.na(i)) NULL else i },
        compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = cpm_table_theme(), language = reactable::reactableLang(noData = "No samples ticked"),
        rowStyle = reactable::JS("function(row){ if (row && row.selected) return {background:'var(--cg-accent-soft)'} }"),
        columns = list(.selection = reactable::colDef(show = FALSE),
          own = reactable::colDef(name = "Sample", minWidth = 150, cell = function(v, i) shiny::span(shiny::span(style = sprintf("display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:6px;background:%s", col[[r$id[i]]])), v)),
          run = reactable::colDef(name = "Run", minWidth = 112, show = many, class = "note-m", cell = function(v) shiny::span(class = "dcv-run", title = v, cpm_short(v, 16))),
          tm = right("Tm (°C)", 60, cell = function(v) cg_fmt(v, 1)), dtm = right("ΔTm (°C)", 62, cell = sgn), other = right("Other peaks (°C)", 110), h = right("Height (dF/dT)", 76, cell = function(v) cg_fmt(v, 2)),
          f = right("Fluorescence", 84), note = reactable::colDef(name = "Note", minWidth = 180, cell = function(v) if (!nzchar(v)) "" else shiny::span(class = if (grepl("ceiling|No peak|Below|Many", v)) "note-w" else "note-m", title = v, v))))
    })
    shiny::observeEvent(reactable::getReactableState("tbl", "selected"), {
      i <- reactable::getReactableState("tbl", "selected"); r <- results(); if (length(i) && !is.null(r) && i <= nrow(r) && !identical(r$id[i], sel())) sel(r$id[i])
    }, ignoreNULL = TRUE)
    shiny::observeEvent(sel(), { i <- match(sel() %||% "", shiny::isolate(results())$id); if (length(i) && !is.na(i)) reactable::updateReactable("tbl", selected = i) }, ignoreInit = TRUE)
    avg_df <- shiny::reactive({                                    # always by condition, whatever the charts show
      r <- results(); if (is.null(r)) return(NULL); r <- r[r$role != "lig", , drop = FALSE]; if (!nrow(r)) return(NULL)
      k <- paste(r$prot, r$cond, sep = "\r"); ms <- function(v) { v <- v[is.finite(v)]; c(if (length(v)) mean(v) else NA_real_, if (length(v) > 1) stats::sd(v) else NA_real_) }
      do.call(rbind, lapply(split(r, factor(k, unique(k))), function(g) { t <- ms(g$tm); d <- ms(g$dtm); data.frame(prot = g$prot[1], cond = g$cond[1], n = sum(is.finite(g$tm)), tm = t[1], tm_sd = t[2], each = paste(ifelse(is.finite(g$tm), sprintf("%.1f", g$tm), "–"), collapse = ", "), dtm = d[1], dtm_sd = d[2], row.names = NULL, stringsAsFactors = FALSE) }))
    })
    output$avg_tbl <- reactable::renderReactable({
      q <- avg_df()
      df <- if (is.null(q)) data.frame(prot = character(0), cond = character(0), n = integer(0), tm = character(0), each = character(0), dtm = character(0))
        else data.frame(prot = q$prot, cond = q$cond, n = q$n, tm = pm(q$tm, q$tm_sd, 1), each = q$each, dtm = ifelse(is.finite(q$dtm) & is.finite(q$dtm_sd), sprintf("%s ± %.1f", cpm_sign(q$dtm), q$dtm_sd), cpm_sign(q$dtm)), stringsAsFactors = FALSE)
      reactable::reactable(df, compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = cpm_table_theme(), language = reactable::reactableLang(noData = "No samples ticked"),
        columns = list(prot = reactable::colDef(name = "Protein", minWidth = 120), cond = reactable::colDef(name = "Condition", minWidth = 120), n = right("n", 40), tm = right("Tm (°C)", 100), each = right("Each repeat (°C)", 140), dtm = right("ΔTm (°C)", 100)))
    })

    # ---- Notes and status -------------------------------------------------------------------------------------
    output$th_note <- shiny::renderText({
      R <- runs(); t <- thresholds(); if (!length(R)) return("")
      if (is.finite(typed_th())) return("Your threshold is used for every run. Clear it to go back to the file's own.")
      own <- vapply(R, function(r) isTRUE(is.finite(r$th)), TRUE); s <- paste(unique(sprintf("%.2f", t)), collapse = ", ")
      if (all(own)) sprintf("Blank uses the one set in the RotorGene software, from the file (%s). Peaks below it aren't reported.", s) else sprintf("Not every file gives one, so a fifth of the tallest peak is used there (%s).", s)
    })
    output$status <- shiny::renderUI({
      R <- runs(); S <- smp(); off <- sum(!vapply(S, function(s) isTRUE(s$on), TRUE))
      shiny::div(shiny::span(shiny::tags$i(class = "dot"), "Ready"), if (store$is_example()) shiny::span("Example data"),
        shiny::span(if (length(R)) sprintf("%d run%s · %d samples%s", length(R), if (length(R) == 1) "" else "s", length(S), if (off) sprintf(" (%d not shown)", off) else "") else "No run"),
        shiny::span("Tm at the peak maximum, as the RotorGene"), shiny::span("Thermal stability · QC compare · v2 preview"))
    })

    # ---- Exports ------------------------------------------------------------------------------------------------
    smp_df <- function() {
      r <- results(); if (is.null(r)) return(data.frame(Note = "No samples ticked"))
      data.frame(Run = r$run, Sample = r$own, Protein = r$prot, Condition = r$cond, Tm_C = r$tm, dTm_C = round(r$dtm, 2), Compared_with = if (nzchar(ref_id())) shown_names()[[ref_id()]] else "own standard", Other_peaks_C = r$other,
        Peak_height_dFdT = signif(r$h, 4), Threshold_dFdT = signif(r$th, 4), Fluorescence_min = round(r$f_lo, 1), Fluorescence_max = round(r$f_hi, 1), Note = r$note, row.names = NULL, stringsAsFactors = FALSE)
    }
    avg_out <- function() { q <- avg_df(); if (is.null(q)) return(data.frame(Note = "No samples ticked")); data.frame(Protein = q$prot, Condition = q$cond, n = q$n, Tm_C = round(q$tm, 2), Tm_SD = round(q$tm_sd, 2), Each_repeat_C = q$each, dTm_C = round(q$dtm, 2), dTm_SD = round(q$dtm_sd, 2), stringsAsFactors = FALSE) }
    output$copy_btn <- shiny::renderUI(cg_copy_button(cpm_tsv(if (identical(input$tab, "avg")) avg_out() else smp_df())))
    # ---- The table as a publication table --------------------------------------------------------
    # Whichever tab is showing. Essential keeps the melting point and the shift; full detail
    # keeps every column.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      avg <- identical(input$tab, "avg")
      d <- if (avg) avg_out() else smp_df()
      if (is.null(d) || !nrow(d) || (!is.null(d$Note) && ncol(d) == 1)) return(NULL)
      if (identical(style, "full")) return(cg_tbl_from_df(d))
      cg_tbl_from_df(d, cols = if (avg)
        c(Protein = "Protein", Condition = "Condition", n = "n", Tm_C = "Tm (°C)", Tm_SD = "SD", dTm_C = "ΔTm (°C)", dTm_SD = "SD")
        else c(Sample = "Sample", Protein = "Protein", Condition = "Condition", Tm_C = "Tm (°C)", dTm_C = "ΔTm (°C)"))
    }
    cg_table_wire(input, output, session, tbl_spec, "CPM_QC", "Export the table as a figure")

    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename(if (identical(input$tab, "avg")) "CPM_QC_averages" else "CPM_QC", "csv"),
      content = function(file) utils::write.csv(if (identical(input$tab, "avg")) avg_out() else smp_df(), file, row.names = FALSE, na = ""))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename("CPM_QC", "xlsx"), content = function(file) {
      rg <- range_t(); set <- data.frame(Setting = c("Tm", "Temperature range (C)", "Threshold", "Exported"), Value = c("Highest point of a peak in dF/dT, as the RotorGene software (cubic spline, read every 0.25 C)",
        if (all(is.infinite(rg))) "all" else sprintf("%g to %g", rg[1], rg[2]), if (is.finite(typed_th())) format(typed_th()) else "each run's own", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
      wb <- openxlsx::createWorkbook(); bold <- openxlsx::createStyle(textDecoration = "bold")
      for (n in c("Samples", "Averages", "Settings")) { openxlsx::addWorksheet(wb, n); openxlsx::writeData(wb, n, switch(n, Samples = smp_df(), Averages = avg_out(), set), headerStyle = bold) }
      openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    })
    output$dl_traces <- shiny::downloadHandler(filename = function() ts_filename("CPM_QC_traces", "csv"), content = function(file) {
      d <- traces_df(); if (is.null(d)) { utils::write.csv(data.frame(Note = "No samples ticked"), file, row.names = FALSE); return() }
      w <- lapply(c(raw = "raw", dfdt = "dfdt"), function(k) { q <- d[d$kind == k, ]; if (!nrow(q)) return(NULL); x <- sort(unique(q$x)); o <- data.frame(x); for (id in unique(q$id)) { z <- q[q$id == id, ]; o[[z$name[1]]] <- z$y[match(x, z$x)] }; names(o)[1] <- "Temperature_C"; o })
      if (is.null(w$raw)) { utils::write.csv(w$dfdt, file, row.names = FALSE, na = ""); return() }
      n <- max(nrow(w$raw), nrow(w$dfdt)); pad <- function(z, p) { z <- z[seq_len(n), , drop = FALSE]; names(z) <- paste0(p, names(z)); z }
      utils::write.csv(cbind(pad(w$raw, "Fluorescence: "), pad(w$dfdt, "dF/dT: ")), file, row.names = FALSE, na = "")
    })
    shiny::observeEvent(input$export_open, {
      d <- traces_df(); raw <- any(d$kind == "raw"); v <- input$view %||% "all"
      ch <- c("Everything" = "all", if (raw) c("Fluorescence and dF/dT" = "traces", "Fluorescence" = "raw"), "dF/dT" = "dfdt", "Tm chart" = "tm", "ΔTm chart" = "dtm")
      shiny::showModal(export_modal(ns, "Export figure", show_range = FALSE, extra = pp_fld("Show", shiny::selectInput(ns("exp_what"), NULL, ch, selected = if (v == "tm") "tm" else if (v == "traces" && raw) "traces" else if (v == "traces") "dfdt" else "all", width = "220px", selectize = FALSE)),
        hint = "Figures are drawn white with black axes, with the same samples, colours and labels as the screen."))
    })
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(filename = function() ts_filename(paste0("CPM_QC_", input$exp_what %||% "all"), input$exp_fmt %||% "tiff"), content = function(file) {
      d <- traces_df(); g <- groups(); if (is.null(d)) stop("No samples ticked."); export_save(file, .qc_figure(d, results(), g, look(), input$exp_what %||% "all", as.numeric(input$exp_pt %||% 8), as.numeric(input$exp_w %||% 180) / 25.4), input); shiny::removeModal()
    })

    shiny::reactive(list(results = results(), groups = groups()))
  })
}

# ---- Charts and figures ----------------------------------------------------------------------------
# The figure theme, in the screen's colours when it isn't for export.
cpm_theme <- function(pt, tok, export) {
  t <- theme_cg_figure(pt); if (export) return(t)
  t + ggplot2::theme(text = ggplot2::element_text(colour = tok$ink), plot.title = ggplot2::element_text(colour = tok$ink), axis.title = ggplot2::element_text(colour = tok$ink2), axis.text = ggplot2::element_text(colour = tok$ink2), axis.line = ggplot2::element_line(colour = tok$line_strong),
    axis.ticks = ggplot2::element_line(colour = tok$line_strong), legend.text = ggplot2::element_text(colour = tok$ink2), legend.background = ggplot2::element_blank(), legend.key = ggplot2::element_blank(), plot.background = ggplot2::element_rect(fill = tok$surface, colour = NA), panel.background = ggplot2::element_rect(fill = NA, colour = NA))
}
# One Tm label per condition, above its tallest peak, moved up where two would overlap.
# None for more than 12: they would cover the peaks.
.qc_labels <- function(d, r) {
  m <- r[is.finite(r$tm) & is.finite(r$h), , drop = FALSE]; if (!nrow(m) || length(unique(m$key)) > 12) return(data.frame(x = numeric(0), y = numeric(0), tm = numeric(0)))
  q <- do.call(rbind, lapply(split(m, factor(m$key, unique(m$key))), function(g) { i <- which.max(g$h); data.frame(x = g$tm[i], y = g$h[i], tm = mean(g$tm)) }))
  v <- d[d$kind == "dfdt", ]; step <- 0.085 * diff(range(v$y)); wide <- 0.065 * diff(range(v$x)); q <- q[order(q$y), , drop = FALSE]
  for (i in seq_len(nrow(q))[-1]) repeat { b <- q[seq_len(i - 1), ]; k <- abs(b$x - q$x[i]) < wide & abs(b$y - q$y[i]) < step * 0.98; if (!any(k)) break; q$y[i] <- max(b$y[k]) + step }
  q
}
# ---- Sample names under a chart --------------------------------------------------------
# Rough width of some text in inches (Arial or similar), and the names wrapped to fit the
# room each sample has; when they can't, they are tilted, and upright for very many.
.qc_w <- function(s, pt) vapply(strsplit(s, ""), function(v) sum(ifelse(grepl("[0-9+]", v), 0.57, ifelse(grepl("[mwMW%@]", v), 0.86, ifelse(grepl("[A-Z]", v), 0.69, ifelse(grepl("[ .,:;il|'()-]", v), 0.31, 0.55))))), 0) * pt / 72
.qc_wrap <- function(s, size, room) {
  s <- gsub("([0-9.]) ([munp\u00b5]?M)\\b", "\\1\001\\2", gsub("\\+ ", "+\001", s), perl = TRUE)            # "+ 1 mM" stays in one piece
  L <- lapply(strsplit(s, " +"), function(v) { o <- v[1]; for (x in v[-1]) { k <- length(o); if (.qc_w(paste(o[k], x), size) <= room) o[k] <- paste(o[k], x) else o <- c(o, x) }; gsub("\001", " ", o) })
  fits <- all(lengths(L) <= 3) && max(unlist(lapply(L, .qc_w, pt = size))) <= room
  if (fits) vapply(L, paste, "", collapse = "\n") else NULL
}
.qc_x <- function(lab, slot, pt, export) {
  size <- pt * 0.95; w <- .qc_wrap(lab, size, slot * 0.94); none <- ggplot2::element_blank()
  if (!is.null(w)) return(list(lab = w, left = 0, theme = ggplot2::theme(axis.title.x = none, axis.text.x = ggplot2::element_text(size = size, lineheight = 0.9))))
  if (!export) lab <- cpm_short(lab, 24); up <- slot < 1.3 * size / 72 / sin(40 * pi / 180); if (up) size <- max(4, min(size, slot * 72 / 1.1))
  over <- if (up) 0 else max(0, .qc_w(lab, size) * cos(40 * pi / 180) - (seq_along(lab) - 0.5) * slot - pt * 3.2 / 72)      # how far the first names reach past the axis
  list(lab = lab, left = over, theme = ggplot2::theme(axis.title.x = none, axis.text.x = if (up) ggplot2::element_text(size = size, angle = 90, hjust = 1, vjust = 0.5) else ggplot2::element_text(size = size, angle = 40, hjust = 1, vjust = 1)))
}
# Width of one sample's place, in inches, in a chart `wide` inches across.
.qc_slot <- function(n, wide, pt, right = 0.55) max(0.05, wide - pt * 4.2 / 72) / (n + right - 0.45)

# ---- The two Tm charts ------------------------------------------------------------------
# The values are left out when there isn't room for them (they are in the table).
# names = FALSE leaves the sample names out, for a chart with another one under it.
# Bars from 25 °C, where the melt starts; wider if the data need it.
.qc_bracket <- function(g, L) L$bracket && sum(is.finite(g$tm)) == 2
.qc_tm_chart <- function(g, L, pt, tok, export, wide, names = TRUE) {
  g <- g[is.finite(g$tm), , drop = FALSE]; n <- nrow(g); if (!n) return(NULL); ink <- if (export) "black" else tok$ink; g$top <- mapply(function(m, s, v) max(m + if (is.finite(s)) s else 0, v, na.rm = TRUE), g$tm, g$tm_sd, g$vals); top <- max(g$top)
  br <- .qc_bracket(g, L); right <- if (br) 1.15 else 0.55; slot <- .qc_slot(n, wide, pt, right); ax <- .qc_x(g$label, slot, pt, export); fit <- min(1, slot / .qc_w("88.88", pt * 0.95))
  lo <- min(25, 5 * floor((min(g$tm) - 5) / 5)); hi <- max(75, 5 * ceiling((top + 5) / 5)); g$x <- seq_len(n); w <- if (n < 4) 0.28 else 0.34
  P <- do.call(rbind, lapply(seq_len(n), function(i) { v <- g$vals[[i]]; v <- v[is.finite(v)]; if (length(v) < 2) return(NULL); data.frame(x = i + seq(-0.1, 0.1, length.out = length(v)), y = v) }))
  p <- ggplot2::ggplot(g) + ggplot2::geom_rect(ggplot2::aes(xmin = x - w, xmax = x + w, ymin = lo, ymax = tm), fill = g$col, colour = ink, linewidth = 0.35)
  if (any(is.finite(g$tm_sd))) p <- p + ggplot2::geom_errorbar(data = g[is.finite(g$tm_sd), ], ggplot2::aes(x = x, ymin = tm - tm_sd, ymax = tm + tm_sd), width = 0.16, colour = ink, linewidth = 0.4)
  if (!is.null(P)) p <- p + ggplot2::geom_point(data = P, ggplot2::aes(x, y), shape = 21, fill = if (export) "white" else tok$surface, colour = ink, size = pt * 0.16, stroke = 0.4)
  if (L$bar_lab && fit >= 0.6) p <- p + ggplot2::geom_text(ggplot2::aes(x = x, y = top + (hi - lo) * 0.025, label = sprintf("%.1f", tm)), vjust = 0, size = fit * pt * 0.95 / ggplot2::.pt, colour = ink, fontface = "bold")
  if (br) { d <- g$tm[2] - g$tm[1]; b <- data.frame(x = 2 + w + 0.12, y = range(g$tm))
    p <- p + ggplot2::annotate("segment", x = b$x[1], xend = b$x[1], y = b$y[1], yend = b$y[2], colour = ink, linewidth = 0.4) + ggplot2::annotate("segment", x = b$x[1] - 0.05, xend = b$x[1], y = b$y, yend = b$y, colour = ink, linewidth = 0.4) +
      ggplot2::annotate("text", x = b$x[1] + 0.06, y = mean(b$y), label = sprintf("ΔTm\n%s °C", cpm_sign(d)), hjust = 0, size = pt * 0.95 / ggplot2::.pt, lineheight = 0.95, colour = ink) }
  p + ggplot2::scale_x_continuous(breaks = g$x, labels = if (names) ax$lab else NULL, limits = c(0.45, n + right), expand = c(0, 0)) + ggplot2::scale_y_continuous(breaks = seq(lo, hi, 10), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = c(lo, hi), clip = "off") + ggplot2::labs(y = "Tm (°C)", title = if (nzchar(L$title)) L$title) + cpm_theme(pt, tok, export) + ax$theme +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = pt + 1), plot.margin = ggplot2::margin(6, 6, 4, 4 + 72 * ax$left))
}
# Every sample's shift from its standard, with the standard itself at zero.
.qc_dtm_chart <- function(g, L, pt, tok, export, wide, right = 0.55) {
  g <- g[is.finite(g$tm), , drop = FALSE]; g$ref <- !is.finite(g$dtm) & g$role == "std" & g$prot %in% g$prot[is.finite(g$dtm)]; if (!any(is.finite(g$dtm))) return(NULL); g$dtm[g$ref] <- 0
  n <- nrow(g); g$x <- seq_len(n); ink <- if (export) "black" else tok$ink; slot <- .qc_slot(n, wide, pt, right); ax <- .qc_x(g$label, slot, pt, export); fit <- min(1, slot / .qc_w("+88.88", pt * 0.95)); k <- is.finite(g$dtm)
  s <- ifelse(is.finite(g$dtm_sd), g$dtm_sd, 0); down <- k & g$dtm <= -0.05; r <- range(c(0, (g$dtm - s)[k], (g$dtm + s)[k])); pad <- max(1, 0.2 * diff(r)); r <- c(if (any(down)) r[1] - pad else r[1] - 0.45 * pad, r[2] + pad); g$ly <- g$dtm + ifelse(down, -1, 1) * (s + 0.06 * diff(r))
  p <- ggplot2::ggplot(g[k, ]) + ggplot2::geom_hline(yintercept = 0, linetype = "22", linewidth = 0.4, colour = if (export) "grey55" else tok$ink3)
  if (any(is.finite(g$dtm_sd))) p <- p + ggplot2::geom_errorbar(data = g[is.finite(g$dtm_sd), ], ggplot2::aes(x = x, ymin = dtm - dtm_sd, ymax = dtm + dtm_sd), width = 0.14, colour = ink, linewidth = 0.4)
  p + ggplot2::geom_point(ggplot2::aes(x, dtm), shape = 21, fill = g$col[k], colour = ink, size = pt * 0.42 * max(0.5, fit), stroke = 0.5) +
    (if (fit >= 0.6) ggplot2::geom_text(ggplot2::aes(x = x, y = ly, label = cpm_sign(dtm), vjust = ifelse(ly < dtm, 1, 0)), size = fit * pt * 0.95 / ggplot2::.pt, fontface = "bold", colour = ink)) +
    ggplot2::scale_x_continuous(breaks = g$x, labels = ax$lab, limits = c(0.45, n + right), expand = c(0, 0)) + ggplot2::scale_y_continuous(breaks = scales::breaks_extended(5), expand = c(0, 0)) + ggplot2::coord_cartesian(ylim = r, clip = "off") +
    ggplot2::labs(y = "ΔTm (°C)", title = paste("ΔTm vs", L$ref)) + cpm_theme(pt, tok, export) + ax$theme +
    ggplot2::theme(plot.title = ggplot2::element_text(size = pt, colour = ink, face = "bold"), plot.margin = ggplot2::margin(6, 6, 4, 4 + 72 * ax$left))
}
# Both, one over the other (sharing the sample names) or side by side.
.qc_charts <- function(g, L, pt, tok, export, wide, side = FALSE) {
  right <- if (.qc_bracket(g, L) && !side) 1.15 else 0.55; each <- if (side) wide / 2 else wide; b <- .qc_dtm_chart(g, L, pt, tok, export, each, right); a <- .qc_tm_chart(g, L, pt, tok, export, each, names = side || is.null(b)); if (is.null(a) || is.null(b)) return(a)
  p <- patchwork::wrap_plots(a, b, ncol = if (side) 2 else 1); if (export) p else p + patchwork::plot_annotation(theme = ggplot2::theme(plot.background = ggplot2::element_rect(fill = tok$surface, colour = NA)))
}
# One set of traces, for export.
.qc_trace_fig <- function(d, r, L, kind, pt, title = L$title, legend = L$legend) {
  q <- d[d$kind == kind, ]; u <- unique(d$group); q$group <- factor(q$group, u); col <- tapply(d$col, factor(d$group, u), `[`, 1); g <- ggplot2::ggplot(q, ggplot2::aes(x, y, colour = group, group = id))
  if (kind == "dfdt") { g <- g + ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60"); if (length(L$th)) g <- g + ggplot2::geom_hline(yintercept = unname(L$th), linewidth = 0.3, linetype = "22", colour = "grey45") }
  g <- g + ggplot2::geom_line(linewidth = L$lw * 0.35) + ggplot2::scale_colour_manual(values = col)
  if (kind == "dfdt" && L$tm) {
    m <- r[is.finite(r$tm) & is.finite(r$h), ]; l <- .qc_labels(d, r); m$col <- d$col[match(m$id, d$id)]
    if (nrow(m)) g <- g + ggplot2::geom_point(data = m, ggplot2::aes(tm, h), colour = m$col, size = pt * 0.18, inherit.aes = FALSE) +
      ggplot2::geom_text(data = l, ggplot2::aes(x, y + 0.025 * diff(range(q$y)), label = sprintf("%.1f", tm)), vjust = 0, size = pt * 0.95 / ggplot2::.pt, colour = "black", inherit.aes = FALSE)
  }
  g + ggplot2::scale_x_continuous(breaks = scales::breaks_width(10), expand = ggplot2::expansion(mult = 0.01)) +
    (if (kind == "raw" && L$full) ggplot2::scale_y_continuous(limits = c(0, max(100, q$y)), breaks = seq(0, 100, 20), expand = ggplot2::expansion(mult = c(0, 0.02))) else ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, if (kind == "dfdt") 0.14 else 0.05)))) +
    ggplot2::labs(x = "Temperature (°C)", y = if (kind == "raw") "Fluorescence" else "dF/dT", title = if (nzchar(title)) title) + theme_cg_figure(pt) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = pt + 1), legend.position = switch(legend, above = "top", tl = c(0.02, 0.98), tr = c(0.98, 0.98), "none"), legend.justification = switch(legend, above = "left", tl = c(0, 1), c(1, 1)), legend.background = ggplot2::element_blank()) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = if (legend == "above") max(1, ceiling(sum(nchar(names(col)) + 5) / 75)) else NULL, byrow = TRUE))
}
.qc_figure <- function(d, r, g, L, what, pt, wide) {                # wide: the figure, in inches
  tok <- cg_tokens(FALSE); L0 <- L; L0$title <- ""; bare <- ggplot2::theme(axis.title.x = ggplot2::element_blank(), axis.text.x = ggplot2::element_blank())
  stack <- function() { if (!L$raw && L$dfdt) return(.qc_trace_fig(d, r, L, "dfdt", pt)); if (L$raw && !L$dfdt) return(.qc_trace_fig(d, r, L, "raw", pt)); patchwork::wrap_plots(.qc_trace_fig(d, r, L, "raw", pt) + bare, .qc_trace_fig(d, r, L, "dfdt", pt, "", "none"), ncol = 1) }
  tm <- function(l) { p <- .qc_tm_chart(g, l, pt, tok, TRUE, wide); if (is.null(p)) stop("No Tm to show."); p }
  switch(what, raw = .qc_trace_fig(d, r, L, "raw", pt), dfdt = .qc_trace_fig(d, r, L, "dfdt", pt), traces = stack(), tm = tm(L), dtm = { p <- .qc_dtm_chart(g, L, pt, tok, TRUE, wide); if (is.null(p)) stop("No shift to show: tick a standard and a sample with ligand."); p },
    { b <- .qc_charts(g, L0, pt, tok, TRUE, wide / 2.7); if (is.null(b)) return(stack())                  # the two halves are laid out on their own
      patchwork::wrap_plots(patchwork::wrap_elements(full = stack()), patchwork::wrap_elements(full = b), ncol = 2, widths = c(1.7, 1)) })
}
