################################################################################
#  ws_fida_bind.R  --  FIDA: Binding curve (Dec 2026)
################################################################################
#
#  Apparent Rh against concentration, and the binding model fitted to it: Kd, the
#  size of the free indicator and of the complex, each with its error.
#
#  The points come either from the fits the other two tools are using — made here or
#  read from the instrument's auto report — or from a table typed or pasted in, so a
#  curve can be fitted with no runs open at all.
#
#  The models, and what they were checked against: R/fida.R. Both "1:1" and "Excess
#  indicator" return the instrument's own binding reports value for value.
#
################################################################################

fida_bind_ui <- function(id, switcher = NULL) {
  ns <- shiny::NS(id)
  sel <- function(id, choices, selected = NULL, w = "150px") shiny::selectInput(ns(id), NULL, choices, selected = selected, width = w, selectize = FALSE)
  fix <- function(p, label, ph = "") shiny::div(class = "pp-fld fd-fix",
    shiny::checkboxInput(ns(paste0("fx_", p)), label, FALSE), shiny::textInput(ns(paste0("fv_", p)), NULL, "", placeholder = ph, width = "92px"))
  ws_layout(
    nav = shiny::tagList(
      shiny::div(class = "nv-head", shiny::span("Samples"), shiny::span(shiny::textOutput(ns("n_groups"), inline = TRUE))),
      shiny::uiOutput(ns("list")),
      fida_nav_open(ns, "Each sample with a concentration in its name becomes one point. Untick a sample to leave it out of the curve. With no runs to hand, switch Points to “Typed or pasted” and paste a table instead.")),
    toolbar = shiny::tagList(
      switcher,
      cpm_switch(ns, "src", c("From the runs open" = "runs", "Typed or pasted" = "paste"), "Points"),
      shiny::span(class = "hint", "Drag to zoom"),
      shiny::div(class = "r",
        fida_next("FIDAFIT", "← Peak fitting"),
        shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
        shiny::downloadButton(ns("dl_pts"), "Points CSV", class = "cg-btn"))),
    plot = shiny::div(class = "ct-area",
      shiny::uiOutput(ns("verdict"), class = "dcv-verdict"),
      shiny::div(class = "fx-plot", plotly::plotlyOutput(ns("plot"), height = "100%"))),
    dock_title = "The fit", dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(cg_table_button(ns), shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn")),
    dock = shiny::uiOutput(ns("table")),
    props = shiny::tagList(
      pp_group("Model",
        pp_fld("Binding", sel("model", c("Excess indicator" = "excess", "1:1" = "1to1", "1:2" = "1to2", "None, just the points" = "none"), "excess")),
        pp_fld("Indicator (nM)", shiny::numericInput(ns("ci"), NULL, 500, min = 1e-4, step = 50, width = "100px")),
        shiny::checkboxInput(ns("fitci"), "Fit the indicator's concentration too", FALSE),
        shiny::div(class = "hint", shiny::uiOutput(ns("note")))),
      pp_group("Hold parameters",
        fix("ri", "Rh indicator (nm)", "0 µM point"),
        fix("rc", "Rh complex (nm)"),
        shiny::conditionalPanel("input.model == '1to2'", ns = ns, fix("rc2", "Rh complex 1:2 (nm)")),
        fix("kd", "Kd"),
        shiny::conditionalPanel("input.model == '1to2'", ns = ns, fix("kd2", "Kd 2")),
        shiny::div(class = "hint", "Tick one to hold it at the value beside it instead of fitting it, as the instrument's Fix indicator and Fix complex do: a size measured on its own, say. Kd is in the points' unit. Rh indicator left blank is held at the mean of the samples at 0.")),
      pp_group("How sure is Kd",
        shiny::checkboxInput(ns("cis"), "95% interval for Kd", FALSE),
        shiny::div(class = "hint", "Asks how far Kd can be moved, letting the other parameters follow, before the fit is measurably worse. The instrument's ± assumes the error is symmetric and usually reads too small; on simulated titrations it held the true Kd 91% of the time against a nominal 95, where this interval held it 98%. It refits the curve many times, so it takes a moment.")),
      pp_group("The points",
        pp_fld("Error bars", sel("err", c("SD" = "sd", "SEM" = "sem", "None" = "none"), "sd", "110px")),
        shiny::checkboxInput(ns("reps"), "Show each run", FALSE),
        shiny::checkboxInput(ns("refs"), "Curves at other Kd values", FALSE),
        shiny::div(class = "hint", "The fitted curve again with Kd 100, 10, 1/10 and 1/100 times as large, dashed: points that would sit as well on a neighbour don't fix Kd."),
        pp_fld("Concentration", sel("xscale", c("Log axis" = "log", "Linear axis" = "lin"), "log", "120px")),
        shiny::div(class = "hint", "A log axis can't show 0, so samples at 0 are drawn as a dashed line across with their error as a band.")),
      pp_group("Typed or pasted points",
        shiny::div(class = "hint", "Paste three columns from Excel or a report — concentration, Rh, and the SD if you have it. A header row is ignored. Used when Points is set to “Typed or pasted”."),
        shiny::textAreaInput(ns("paste"), NULL, "", rows = 8, width = "100%", placeholder = "0\t0.85\t0.02\n1\t1.10\t0.03\n5\t2.40\t0.05"),
        pp_fld("Unit", shiny::textInput(ns("punit"), NULL, "µM", width = "80px")),
        pp_fld("Name", shiny::textInput(ns("pname"), NULL, "", placeholder = "Pasted", width = "150px")),
        shiny::div(class = "hint", shiny::textOutput(ns("paste_note"), inline = TRUE))),
      pp_group("Figure",
        pp_fld("Line width (pt)", shiny::numericInput(ns("lw"), NULL, 2, min = 0.5, max = 6, step = 0.25, width = "90px")),
        pp_fld("Band opacity", shiny::numericInput(ns("alpha"), NULL, 0.25, min = 0.05, max = 0.8, step = 0.05, width = "90px")),
        pp_fld("X axis", shiny::textInput(ns("xlab"), NULL, "", placeholder = "automatic", width = "150px")),
        pp_fld("Y axis", shiny::textInput(ns("ylab"), NULL, "", placeholder = "automatic", width = "150px")),
        pp_fld("Legend", sel("legend", c("Right" = "right", "Inside, top right" = "inside", "Above" = "top", "None" = "none"), "right")),
        shiny::checkboxInput(ns("bold"), "Bold numbers and heavy axes, as in Prism", TRUE),
        pp_fld("Title", shiny::textInput(ns("title"), NULL, "", placeholder = "none", width = "150px"))),
      pp_group("About the models", open = FALSE,
        shiny::div(class = "hint", style = "display:grid;gap:.45rem",
          shiny::span("The apparent size is the reciprocal average of the free indicator and the complex, 1/Rh = f/Rh_complex + (1 − f)/Rh_indicator, with f the fraction of indicator bound."),
          shiny::span("1:1 takes the analyte to be in excess, f = C/(Kd + C), and never uses the indicator's concentration. Excess indicator allows for the analyte being used up by binding, which needs it. Because the average is reciprocal, Kd is not where the curve is halfway up."),
          shiny::span("The indicator's concentration is held at what you type, since you know it. Letting it float can push it to an unphysical value: on a titration the instrument's own export did exactly that, running to its bound at twice the true figure."),
          shiny::span("Fitting is unweighted least squares — the error bars are not weights — and the ± comes from the Jacobian scaled by RSS/(n − p), as the instrument does. Checked against its binding reports: both 1:1 and excess indicator gave every value and every ± back to four figures."),
          shiny::span("1:2 adds a second site, with its own Kd and complex size. It has five parameters, so on a plain saturating curve the middle species often isn't pinned down; anything that ends against a bound is reported as such rather than printed as if it were measured. This model has not been checked against the instrument.")))),
    status = shiny::uiOutput(ns("status")))
}

# Three columns pasted from a spreadsheet -> concentration, Rh and SD. A header is skipped,
# and so is anything that isn't two or three numbers. Tabs separate the columns where a line
# has any, then semicolons, so a decimal comma is still read as part of its number; only in a
# line with neither is a comma taken as a separator.
fida_parse_points <- function(txt) {
  if (!nzchar(trimws(txt %||% ""))) return(NULL)
  ln <- strsplit(txt, "\r?\n")[[1]]; ln <- ln[nzchar(trimws(ln))]
  out <- lapply(ln, function(s) {
    s <- trimws(s)
    sep <- if (grepl("\t", s, fixed = TRUE)) "\t" else if (grepl(";", s, fixed = TRUE)) ";" else "[ ,]+"
    v <- trimws(strsplit(s, sep)[[1]]); v <- v[nzchar(v)]
    if (length(v) < 2) return(NULL)
    n <- suppressWarnings(as.numeric(sub(",", ".", v, fixed = TRUE)))
    if (length(n) < 2 || !all(is.finite(n[1:2]))) return(NULL)
    data.frame(x = n[1], rh = n[2], sd = if (length(n) > 2 && is.finite(n[3])) n[3] else NA_real_)
  })
  out <- do.call(rbind, Filter(Negate(is.null), out))
  if (is.null(out) || !nrow(out)) NULL else out[order(out$x), , drop = FALSE]
}

fida_bind_server <- function(id, st, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    fida_wire(input, st)
    src <- shiny::reactive(if (identical(input$src, "paste")) "paste" else "runs")
    err <- shiny::reactive(if (isTRUE(input$err %in% c("sem", "none"))) input$err else "sd")
    xlog <- shiny::reactive(!identical(input$xscale, "lin"))
    model <- shiny::reactive(if (isTRUE(input$model %in% names(fida_bind_models()))) input$model else "none")
    pasted <- shiny::debounce(shiny::reactive(fida_parse_points(input$paste)), 600)

    # The points to fit: one row per concentration, with an error and a series.
    pts <- shiny::reactive({
      if (src() == "paste") {
        P <- pasted(); if (is.null(P)) return(NULL)
        nm <- trimws(input$pname %||% ""); if (!nzchar(nm)) nm <- "Pasted"
        u <- trimws(input$punit %||% "µM"); if (!nzchar(u)) u <- ""
        e <- if (err() == "none") rep(NA_real_, nrow(P)) else P$sd
        list(pts = data.frame(series = nm, label = paste(fida_num(P$x), u), x = P$x, mean = P$rh, sd = P$sd, n = NA_integer_, err = e,
                              r2 = NA_real_, stringsAsFactors = FALSE),
             each = NULL, unit = u, series = nm, noconc = character(0), drop = character(0))
      } else {
        D <- st$rh_data(); P <- D$pts; if (is.null(P) || !nrow(P)) return(NULL)
        P$err <- if (err() == "none") NA_real_ else if (err() == "sem") P$sd / sqrt(P$n) else P$sd
        list(pts = P, each = D$each, unit = D$unit, series = D$series, noconc = D$noconc, drop = D$drop)
      }
    })
    zero <- shiny::reactive({ D <- pts(); if (is.null(D)) return(NULL); P <- D$pts; Z <- P[P$x == 0, , drop = FALSE]
      if (!nrow(Z)) return(NULL); data.frame(series = Z$series, m = Z$mean, e = Z$err, lab = rep(trimws(paste("0", D$unit)), nrow(Z)), stringsAsFactors = FALSE) })

    # One fit per series.
    bind <- shiny::reactive({
      m <- model(); if (m == "none") return(NULL)
      D <- pts(); if (is.null(D)) return(NULL); P <- D$pts
      f <- unname(fida_molar(1, "nM") / fida_molar(1, D$unit %||% "")); if (!is.finite(f)) f <- 1e-3
      ci <- (cpm_num(input$ci) %|NA|% 500) * f
      out <- list()
      for (s in unique(P$series)) {
        d <- P[P$series == s, , drop = FALSE]; fix <- numeric(0)
        for (p in c("ri", "rc", "rc2", "kd", "kd2")) if (isTRUE(input[[paste0("fx_", p)]])) {
          v <- cpm_num(input[[paste0("fv_", p)]])
          if (!is.finite(v) && p == "ri") { z <- d$mean[d$x == 0]; if (length(z)) v <- mean(z) }
          if (is.finite(v)) fix[p] <- v
        }
        g <- tryCatch(fida_bind_fit(d$x, d$mean, m, ci = ci, fit_ci = isTRUE(input$fitci), fix = fix), error = function(e) list(err = conditionMessage(e)))
        if (!is.null(g)) { g$series <- s; g$unit <- D$unit; out[[s]] <- g }
      }
      if (length(out)) out else NULL
    })
    # The fitted curve; with k, the same with Kd (and Kd 2) scaled by 10^k, for the dashed
    # curves either side that show how firmly the points fix Kd.
    curves <- function(ks = 0) {
      B <- bind(); if (is.null(B)) return(NULL); D <- pts(); if (is.null(D)) return(NULL); P <- D$pts
      do.call(rbind, lapply(B, function(g) {
        if (!is.null(g$err)) return(NULL); d <- P[P$series == g$series, , drop = FALSE]; px <- d$x[d$x > 0]; if (!length(px)) return(NULL)
        xs <- if (xlog()) 10^seq(log10(min(px) / 3), log10(max(px) * 3), length.out = 240) else seq(0, max(px) * 1.05, length.out = 240)
        do.call(rbind, lapply(ks, function(k) { p <- g$par; for (n in intersect(c("kd", "kd2"), names(p))) p[[n]] <- p[[n]] * 10^k
          data.frame(series = g$series, k = k, x = xs, y = fida_bind_curve(g$model, p, xs), stringsAsFactors = FALSE) }))
      }))
    }
    # The 95% interval for Kd (and Kd 2), by error-surface projection. Slower than the fit
    # itself, so only when asked for and only for the parameters that matter.
    cis <- shiny::reactive({
      if (!isTRUE(input$cis)) return(NULL)
      B <- bind(); if (is.null(B)) return(NULL)
      lapply(B, function(g) { if (!is.null(g$err)) return(NULL)
        r <- list(); for (n in intersect(c("kd", "kd2"), names(g$par))) {
          v <- tryCatch(fida_bind_ci(g, n), error = function(e) NULL); if (!is.null(v)) r[[n]] <- v }
        r })
    })
    checks <- shiny::reactive({
      B <- bind(); if (is.null(B)) return(NULL); Z <- zero()
      lapply(B, function(g) { if (!is.null(g$err)) return(character(0))
        z <- if (!is.null(Z) && g$series %in% Z$series) Z$m[match(g$series, Z$series)] else NA_real_
        tryCatch(fida_bind_checks(g, z), error = function(e) character(0)) })
    })
    fitc <- shiny::reactive(curves(0))
    refc <- shiny::reactive(if (isTRUE(input$refs)) curves(c(-2, -1, 1, 2)) else NULL)
    cols <- function(dk, fig = FALSE) { D <- pts(); S <- if (is.null(D)) character(0) else D$series
      stats::setNames(if (length(S) == 1) (if (fig) "black" else cg_tokens(dk)$ink) else rep_len(cg_tokens(dk)$data, length(S)), S) }
    xlab <- shiny::reactive({ v <- trimws(input$xlab %||% ""); if (nzchar(v)) return(v); u <- pts()$unit %||% ""; if (nzchar(u)) sprintf("Concentration (%s)", u) else "Concentration" })
    ylab <- shiny::reactive({ v <- trimws(input$ylab %||% ""); if (nzchar(v)) v else "Hydrodynamic radius (nm)" })

    # One line per parameter, saying what was held and what the points don't fix.
    par_text <- function(g) {
      if (!is.null(g$err)) return(g$err)
      u <- g$unit %||% ""
      v <- vapply(names(g$par), function(n) {
        val <- g$par[[n]]; sd <- g$sd[[n]]; un <- if (n %in% c("ri", "rc", "rc2")) " nm" else paste0(" ", u)
        if (n %in% g$fixed) sprintf("%s %s%s (held)", g$lab[[n]], fida_num(signif(val, 4)), un)
        else if (n %in% g$at_bound) sprintf("%s %s%s (not pinned down by these points)", g$lab[[n]], fida_num(signif(val, 4)), un)
        else sprintf("%s %s ± %s%s", g$lab[[n]], fida_num(signif(val, 4)), fida_num(signif(sd, 2)), un)
      }, "")
      sprintf("%s — %s. R² %.4f, %d points.", g$name, paste(v, collapse = "; "), g$r2, g$n)
    }

    output$n_groups <- shiny::renderText(length(st$groups()))
    output$list <- shiny::renderUI(fida_nav_ui(ns, st))
    output$paste_note <- shiny::renderText({
      P <- pasted()
      if (is.null(P)) "Nothing read yet." else sprintf("%d point%s read, %s to %s. %s", nrow(P), if (nrow(P) == 1) "" else "s", fida_num(min(P$x)), fida_num(max(P$x)),
        if (all(is.na(P$sd))) "No SD column, so no error bars." else sprintf("%d with an SD.", sum(!is.na(P$sd))))
    })
    output$note <- shiny::renderUI({
      if (model() == "none") return(shiny::span("Just the points, with no curve through them."))
      B <- bind()
      if (is.null(B)) return(shiny::span(if (src() == "paste") "Paste a table of concentration and Rh below." else "No points yet: fit some peaks, or open the instrument's auto report."))
      shiny::tagList(lapply(B, function(g) shiny::div(style = "margin-bottom:.35rem", par_text(g))),
        if (isTRUE(input$fitci) && model() == "excess") shiny::div(class = "note-w", "The indicator's concentration is being fitted, not held. It is usually known, and letting it float can push it to an unphysical value."),
        if (model() == "1to2") shiny::div(class = "note-w", "1:2 hasn't been checked against the instrument."))
    })

    # ---- Verdict ---------------------------------------------------------------------------------
    output$verdict <- shiny::renderUI({
      D <- pts(); if (is.null(D)) return(NULL); P <- D$pts; B <- bind()
      shiny::tagList(
        shiny::tags$b(sprintf("%d concentration%s", nrow(P), if (nrow(P) == 1) "" else "s")),
        if (src() == "paste") shiny::span("Typed or pasted") else shiny::tagList(
          shiny::span(sprintf("%d fits", sum(P$n, na.rm = TRUE))),
          if (isTRUE(st$set()$vc)) shiny::span("Viscosity compensated")),
        shiny::span(class = "dcv-tag", c(sd = "Mean ± SD", sem = "Mean ± SEM", none = "Mean")[[err()]]),
        if (!is.null(B)) lapply(B, function(g) if (!is.null(g$err)) shiny::span(class = "note-w", g$err) else
          shiny::span(sprintf("%s: Kd %s %s%s · R² %.3f", g$name, fida_num(signif(g$par[["kd"]], 3)), g$unit,
                              if (is.finite(g$sd[["kd"]])) sprintf(" ± %s", fida_num(signif(g$sd[["kd"]], 2))) else "", g$r2))),
        if (!is.null(B) && any(vapply(B, function(g) length(g$at_bound) > 0, TRUE)))
          shiny::span(class = "note-w", "A parameter ran to its bound: these points don't fix it."),
        if (src() == "runs" && length(D$noconc)) shiny::span(class = "note-w", sprintf("No concentration in the name, so not plotted: %s.", paste(D$noconc, collapse = ", "))),
        if (src() == "runs" && length(D$drop)) shiny::span(class = "note-w", sprintf("In a unit that doesn't convert to %s: %s.", D$unit, paste(D$drop, collapse = ", "))),
        if (src() == "runs" && any(P$n == 1, na.rm = TRUE)) shiny::span(class = "note-w", sprintf("One fit only, so no error bar: %s.", paste(P$label[P$n == 1], collapse = ", "))))
    })

    # ---- The plot ---------------------------------------------------------------------------------
    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark())
      base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)", font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2), margin = list(l = 64, r = 16, t = 26, b = 46))
      ax <- function(t, ...) list(title = list(text = t, font = list(color = tok$ink2, size = 12)), gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, showline = TRUE,
        ticks = "outside", tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11), ...)
      D <- pts()
      if (is.null(D)) return(do.call(plotly::layout, c(list(plotly::plot_ly(type = "scatter", mode = "markers")), base, list(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
        annotations = list(list(text = if (src() == "paste") "Paste a table of concentration and Rh in the panel on the right."
                                       else if (!st$hasfit()) "No fits yet. Fit the peaks in Peak fitting, or open the instrument's auto report."
                                       else "No sample shown has both a fit and a concentration in its name.",
                                showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      P <- D$pts; S <- D$series; cl <- cols(dark()); lgx <- xlog(); a <- min(0.8, max(0.05, cpm_num(input$alpha) %|NA|% 0.25))
      lw <- max(0.5, cpm_num(input$lw) %|NA|% 2) * 1.33
      lg <- switch(input$legend %||% "right", none = NULL, inside = list(x = 0.99, y = 0.99, xanchor = "right", yanchor = "top"), top = list(orientation = "h", x = 0, y = 1.02, yanchor = "bottom"), list(x = 1.01, y = 1, xanchor = "left", yanchor = "top"))
      pl <- plotly::plot_ly(); shapes <- list(); ann <- list(); BC <- fitc(); Z <- zero(); RC <- refc()
      if (!is.null(RC) && nrow(RC)) for (q in split(RC, interaction(RC$series, RC$k, drop = TRUE))) { q <- q[!lgx | q$x > 0, , drop = FALSE]
        if (nrow(q)) pl <- plotly::add_trace(pl, x = q$x, y = q$y, type = "scatter", mode = "lines", showlegend = FALSE, hoverinfo = "skip",
                                             line = list(color = .cg_alpha(tok$ink3, 0.6), width = 1, dash = "dash")) }
      for (s in S) {
        d <- P[P$series == s & (!lgx | P$x > 0), , drop = FALSE]
        if (!is.null(BC) && nrow(BC)) { b <- BC[BC$series == s & (!lgx | BC$x > 0), , drop = FALSE]
          if (nrow(b)) pl <- plotly::add_trace(pl, x = b$x, y = b$y, type = "scatter", mode = "lines", name = paste(s, "fit"), legendgroup = s, showlegend = FALSE,
            line = list(color = cl[[s]], width = lw), hoverinfo = "skip") }
        if (isTRUE(input$reps) && !is.null(D$each)) { e <- D$each[D$each$series == s & (!lgx | D$each$x > 0), , drop = FALSE]
          if (nrow(e)) pl <- plotly::add_trace(pl, x = e$x, y = e$rh, type = "scatter", mode = "markers", hoverinfo = "skip", showlegend = FALSE, legendgroup = s,
            marker = list(symbol = "circle-open", size = 7, color = .cg_alpha(cl[[s]], 0.7), line = list(width = 1.2))) }
        if (nrow(d)) pl <- plotly::add_trace(pl, x = d$x, y = d$mean, type = "scatter", mode = "markers", name = s, legendgroup = s, marker = list(color = cl[[s]], size = 9),
          error_y = list(type = "data", array = ifelse(is.finite(d$err), d$err, 0), color = cl[[s]], thickness = 1.5, width = 5),
          text = sprintf("%s<br>Rh %.2f%s nm%s", htmltools::htmlEscape(d$label), d$mean, ifelse(is.finite(d$err), sprintf(" ± %.2f", d$err), ""),
                         ifelse(is.finite(d$n), sprintf(" · %d fit%s", d$n, ifelse(d$n == 1, "", "s")), "")),
          hovertemplate = "%{text}<extra></extra>")
        if (lgx && !is.null(Z)) { z <- Z[Z$series == s, , drop = FALSE]
          for (j in seq_len(nrow(z))) {
            if (is.finite(z$e[j]) && z$e[j] > 0) shapes[[length(shapes) + 1L]] <- list(type = "rect", xref = "paper", x0 = 0, x1 = 1, y0 = z$m[j] - z$e[j], y1 = z$m[j] + z$e[j], fillcolor = .cg_alpha(cl[[s]], a), line = list(width = 0), layer = "below")
            shapes[[length(shapes) + 1L]] <- list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = z$m[j], y1 = z$m[j], line = list(color = cl[[s]], dash = "dash", width = 1.5))
            ann[[length(ann) + 1L]] <- list(xref = "paper", x = 0.99, xanchor = "right", y = z$m[j], yanchor = "bottom", text = z$lab[j], showarrow = FALSE, font = list(color = cl[[s]], size = 11))
          } }
      }
      lay <- list(xaxis = ax(xlab(), type = if (lgx) "log" else "linear"), yaxis = ax(ylab(), rangemode = "tozero"), hovermode = "closest", dragmode = "zoom", shapes = shapes, annotations = ann,
        showlegend = length(S) > 1 && !is.null(lg), legend = c(lg, list(bgcolor = .cg_alpha(tok$surface, 0.85), font = list(size = 11, color = tok$ink2))),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))
      ttl <- trimws(input$title %||% "")
      if (nzchar(ttl)) { lay$title <- list(text = htmltools::htmlEscape(ttl), font = list(size = 14, color = tok$ink)); base$margin$t <- 40 }
      pl <- do.call(plotly::layout, c(list(pl), base, lay))
      plotly::config(pl, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # ---- The table ---------------------------------------------------------------------------------
    output$dock_sub <- shiny::renderText({ B <- bind(); if (is.null(B)) "No model fitted." else
      paste0("Fitted by unweighted least squares; ± from the Jacobian scaled by RSS/(n − p), as the instrument does",
             if (isTRUE(input$cis)) "; the 95% interval instead asks how far each value can move before the fit is measurably worse" else "",
             if (src() == "paste") ", on the pasted points" else "", ".") })
    output$table <- shiny::renderUI({
      B <- bind(); td <- shiny::tags$td; th <- shiny::tags$th
      if (is.null(B)) return(shiny::div(class = "nv-note", if (model() == "none") "No model chosen." else "Nothing to fit yet."))
      CI <- cis(); CH <- checks()
      shiny::tagList(lapply(seq_along(B), function(bi) {
        g <- B[[bi]]
        if (!is.null(g$err)) return(shiny::div(class = "nv-note note-w", sprintf("%s: %s", g$series, g$err)))
        ci <- CI[[g$series]]; ch <- CH[[bi]]
        shiny::tagList(
          if (length(B) > 1) shiny::div(class = "nv-head", g$series),
          shiny::tags$table(class = "gm-tbl fx-tbl",
            shiny::tags$thead(shiny::tags$tr(th("Parameter"), th(class = "n", "Value"), th(class = "n", "±"),
              if (isTRUE(input$cis)) th(class = "n", "95% interval"), th("Unit"), th("Note"))),
            shiny::tags$tbody(lapply(names(g$par), function(n) {
              u <- if (n %in% c("ri", "rc", "rc2")) "nm" else g$unit
              iv <- if (!is.null(ci)) ci[[n]] else NULL
              shiny::tags$tr(td(g$lab[[n]]), td(class = "n", fida_num(signif(g$par[[n]], 5))),
                td(class = "n", if (n %in% g$fixed || !is.finite(g$sd[[n]])) "—" else fida_num(signif(g$sd[[n]], 3))),
                if (isTRUE(input$cis)) td(class = "n", if (is.null(iv)) "—" else
                  sprintf("%s to %s", if (is.finite(iv[["lo"]])) fida_num(signif(iv[["lo"]], 3)) else "0",
                          if (is.finite(iv[["hi"]])) fida_num(signif(iv[["hi"]], 3)) else "∞")),
                td(u),
                td(class = if (n %in% g$at_bound) "note-w", if (n %in% g$fixed) (if (n == "ri" && isTRUE(input$fx_ri) && !is.finite(cpm_num(input$fv_ri))) "Held at the samples at 0" else "Held at what you typed") else if (n %in% g$at_bound) "Ran to its bound: these points don't fix it" else ""))
            }),
            shiny::tags$tr(td(shiny::tags$b("R²")), td(class = "n", sprintf("%.4f", g$r2)), td(class = "n", "—"),
              if (isTRUE(input$cis)) td(class = "n", "—"), td(""), td(sprintf("%d points, %d fitted parameters", g$n, g$npar))))),
          if (length(ch)) shiny::div(class = "nv-note note-w",
            shiny::tags$b("Worth knowing: "), paste0(paste(ch, collapse = "; "), ".")))
      }))
    })

    output$status <- shiny::renderUI({
      D <- pts(); B <- bind()
      shiny::div(shiny::span(shiny::tags$i(class = "dot"), "Ready"), if (st$is_ex() && src() == "runs") shiny::span("Example data"),
        shiny::span(if (is.null(D)) "No points" else sprintf("%d points", nrow(D$pts))),
        shiny::span(if (src() == "paste") "Typed or pasted" else "From the runs open"),
        if (!is.null(B)) shiny::span(sprintf("%s fitted", B[[1]]$name)),
        shiny::span("FIDA · Binding curve"))
    })

    # ---- Exports -------------------------------------------------------------------------------------
    pts_df <- function() {
      D <- pts(); if (is.null(D)) return(data.frame(Note = "No points")); P <- D$pts
      data.frame(Series = P$series, Concentration = P$x, Unit = D$unit, Rh_nm = signif(P$mean, 6), Rh_SD = signif(P$sd, 4),
                 Fits = P$n, Lowest_fit_R2 = signif(P$r2, 6), stringsAsFactors = FALSE, check.names = FALSE)
    }
    fit_df <- function() {
      B <- bind(); if (is.null(B)) return(data.frame(Note = "No model fitted"))
      CI <- cis(); CH <- checks()
      do.call(rbind, lapply(seq_along(B), function(bi) {
        g <- B[[bi]]
        if (!is.null(g$err)) return(data.frame(Series = g$series, Model = "", Parameter = "", Value = NA, SD = NA,
                                               CI_low = NA, CI_high = NA, Unit = "", Note = g$err, stringsAsFactors = FALSE))
        ci <- CI[[g$series]]
        rbind(do.call(rbind, lapply(names(g$par), function(n) { iv <- if (!is.null(ci)) ci[[n]] else NULL
          data.frame(Series = g$series, Model = g$name, Parameter = g$lab[[n]], Value = signif(g$par[[n]], 6),
              SD = if (n %in% g$fixed) NA else signif(g$sd[[n]], 4),
              CI_low = if (is.null(iv)) NA else signif(iv[["lo"]], 4), CI_high = if (is.null(iv)) NA else signif(iv[["hi"]], 4),
              Unit = if (n %in% c("ri", "rc", "rc2")) "nm" else g$unit,
              Note = if (n %in% g$fixed) "held" else if (n %in% g$at_bound) "ran to its bound; not fixed by these points" else "", stringsAsFactors = FALSE) })),
          data.frame(Series = g$series, Model = g$name, Parameter = "R2", Value = signif(g$r2, 6), SD = NA, CI_low = NA, CI_high = NA, Unit = "",
                     Note = sprintf("%d points, %d fitted parameters", g$n, g$npar), stringsAsFactors = FALSE),
          if (length(CH[[bi]])) data.frame(Series = g$series, Model = g$name, Parameter = "Worth knowing", Value = NA, SD = NA,
                     CI_low = NA, CI_high = NA, Unit = "", Note = paste(CH[[bi]], collapse = "; "), stringsAsFactors = FALSE))
      }))
    }
    # ---- The fit as a publication table ---------------------------------------------------------
    # Essential: one row per series, a column per parameter, the way a result is quoted in a
    # paper. Full detail: a row per parameter with its ±, its interval, its unit and what was
    # held, and the R² with how many points and parameters went into it.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      B <- bind(); if (is.null(B)) return(NULL)
      G <- B[vapply(B, function(g) is.null(g$err), TRUE)]
      if (!length(G)) return(NULL)
      multi <- length(G) > 1
      # The interval is slow, so it is only worked out when it is wanted: either it is already
      # on screen, or the dialog asked for it.
      want <- isTRUE(input$cis) || (identical(style, "full") && isTRUE(input$tb_ci))
      CI <- if (!want) NULL else if (isTRUE(input$cis)) cis() else
        lapply(G, function(g) { r <- list()
          for (n in intersect(c("kd", "kd2"), names(g$par))) {
            v <- tryCatch(fida_bind_ci(g, n), error = function(e) NULL); if (!is.null(v)) r[[n]] <- v }
          r })
      uof <- function(g, n) if (n %in% c("ri", "rc", "rc2")) "nm" else (g$unit %||% "")
      num <- function(v, d = 4) if (isTRUE(is.finite(v))) fida_num(signif(v, d)) else "—"
      pn <- unique(unlist(lapply(G, function(g) names(g$par))))
      pn <- pn[order(match(pn, c("kd", "kd2", "ri", "rc", "rc2", "ci"), nomatch = 99L))]
      ivl <- function(iv) if (is.null(iv)) "—" else sprintf("%s to %s",
        if (is.finite(iv[["lo"]])) num(iv[["lo"]], 3) else "0", if (is.finite(iv[["hi"]])) num(iv[["hi"]], 3) else "∞")

      if (identical(style, "full")) {
        rows <- do.call(rbind, lapply(G, function(g) {
          ci <- CI[[g$series]]
          do.call(rbind, lapply(pn[pn %in% names(g$par)], function(n) data.frame(
            Series = g$series, Parameter = g$lab[[n]], Value = num(g$par[[n]], 5),
            SD = if (n %in% g$fixed || !is.finite(g$sd[[n]])) "—" else cg_tbl_sd(g$sd[[n]], 3),
            Interval = ivl(if (is.null(ci)) NULL else ci[[n]]), Unit = uof(g, n),
            Note = if (n %in% g$fixed) "held" else if (n %in% g$at_bound) "at bound" else "",
            stringsAsFactors = FALSE)))
        }))
        rows <- rbind(rows, do.call(rbind, lapply(G, function(g) data.frame(Series = g$series, Parameter = "R²",
          Value = sprintf("%.4f", g$r2), SD = "—", Interval = "—", Unit = "",
          Note = sprintf("%d points, %d fitted parameters", g$n, g$npar), stringsAsFactors = FALSE))))
        rows <- rows[order(match(rows$Series, vapply(G, function(g) g$series, ""))), , drop = FALSE]
        gp <- if (multi) rows$Series else NULL
        if (!want) rows$Interval <- NULL
        rows$Series <- NULL
        hd <- c("Parameter", "Value", "±", if (want) "95% interval", "Unit", "Note")
        al <- c("l", "r", "r", if (want) "r", "l", "l")
        mo <- c(FALSE, TRUE, TRUE, if (want) TRUE, FALSE, FALSE)
        return(cg_tbl(rows, hd, align = al, mono = mo, bold = c(FALSE, TRUE, rep(FALSE, length(hd) - 2)), group = gp))
      }

      # Essential. The indicator's concentration is a setting, not a result, unless it was
      # fitted: a held one is left to the full-detail table.
      pe <- pn[pn != "ci" | !all(vapply(G, function(g) "ci" %in% g$fixed, TRUE))]
      cells <- lapply(pe, function(n) vapply(G, function(g) {
        if (!(n %in% names(g$par))) return("—")
        v <- num(g$par[[n]], 4)
        if (n %in% g$fixed) paste0(v, " (held)")
        else if (n %in% g$at_bound) paste0(v, " (at bound)")
        else if (is.finite(g$sd[[n]])) paste0(v, " ± ", cg_tbl_sd(g$sd[[n]], 2)) else v
      }, ""))
      names(cells) <- pe
      hd <- vapply(pe, function(n) { h <- NULL
        for (g in G) if (n %in% names(g$par)) { u <- uof(g, n); h <- if (nzchar(u)) sprintf("%s (%s)", g$lab[[n]], u) else g$lab[[n]]; break }
        h }, "")
      if (want) {
        kds <- intersect(c("kd", "kd2"), pe)
        for (n in kds) { cells[[paste0(n, "_ci")]] <- vapply(G, function(g) ivl(CI[[g$series]][[n]]), "")
          hd <- append(hd, stats::setNames(sprintf("%s, 95%% interval", hd[[n]]), paste0(n, "_ci")), after = match(n, names(hd))) }
        cells <- cells[names(hd)]
      }
      rows <- as.data.frame(c(if (multi) list(Series = vapply(G, function(g) g$series, "")) else NULL,
        cells, list(R2 = vapply(G, function(g) sprintf("%.4f", g$r2), ""))), stringsAsFactors = FALSE)
      cg_tbl(rows, c(if (multi) "Series", unname(hd), "R²"),
             align = c(if (multi) "l", rep("r", length(hd) + 1)),
             mono = c(if (multi) FALSE, rep(TRUE, length(hd) + 1)))
    }
    cg_table_wire(input, output, session, tbl_spec, "FIDA_binding_fit", "Export the fit as a table",
      extra = function() if (isTRUE(input$cis)) NULL else shiny::div(class = "tb-chk",
        shiny::checkboxInput(ns("tb_ci"), "Work out the 95% interval for Kd (full detail; takes a moment)", FALSE)))

    output$dl_pts <- shiny::downloadHandler(filename = function() ts_filename("FIDA_binding_points", "csv"), content = function(file) utils::write.csv(pts_df(), file, row.names = FALSE, na = ""))
    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename("FIDA_binding_fit", "csv"), content = function(file) utils::write.csv(fit_df(), file, row.names = FALSE, na = ""))
    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export the binding curve", show_range = FALSE, size = c(110, 80),
      hint = "Drawn white with black axes, and shows what is on the screen: the points, their error, the fitted curve and the axis.")))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(filename = function() ts_filename("FIDA_binding", input$exp_fmt %||% "tiff"), content = function(file) {
      D <- pts(); if (is.null(D)) stop("Nothing to export.")
      o <- list(pt = as.numeric(input$exp_pt %||% 8), lw = max(0.5, cpm_num(input$lw) %|NA|% 2), alpha = min(0.8, max(0.05, cpm_num(input$alpha) %|NA|% 0.25)), reps = isTRUE(input$reps),
        log = xlog(), xlab = xlab(), ylab = ylab(), title = trimws(input$title %||% ""), legend = input$legend %||% "right", bold = isTRUE(input$bold))
      g <- fida_rh_figure(list(pts = D$pts, each = D$each, zero = zero(), curve = fitc(), ref = refc(), cols = cols(FALSE, TRUE), labs = stats::setNames(D$series, D$series)), o)
      export_save(file, g, input); shiny::removeModal()
    })

    shiny::reactive(list(points = pts(), fit = bind()))
  })
}
