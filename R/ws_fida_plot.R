################################################################################
#  ws_fida_plot.R  --  FIDA: Peak plotting (Dec 2026)
################################################################################
#
#  The figure: each sample's Taylorgram with its repeats averaged, the error as a
#  pale band behind the mean, and the fit drawn thick over the thinned trace as the
#  instrument's own plots do. The fits are whatever Peak fitting is using — made
#  here or read from the auto report — so nothing needs transferring.
#
#  Averaging and the figure itself: R/fida.R. The runs and fits: R/ws_fida.R.
#
################################################################################

fida_plot_ui <- function(id, switcher = NULL) {
  ns <- shiny::NS(id)
  sel <- function(id, choices, selected = NULL, w = "150px") shiny::selectInput(ns(id), NULL, choices, selected = selected, width = w, selectize = FALSE)
  ws_layout(
    nav = shiny::tagList(
      shiny::div(class = "nv-head", shiny::span("Samples"), shiny::span(shiny::textOutput(ns("n_groups"), inline = TRUE))),
      shiny::uiOutput(ns("list")),
      fida_nav_open(ns, "Runs with the same name, made at different times, are repeats and are averaged. Click a sample to see its runs; untick one to leave it out. Drag the samples into the order you want in the legend.")),
    toolbar = shiny::tagList(
      switcher,
      cpm_switch(ns, "view", c("Whole run" = "all", "Around the peaks" = "peak"), "Show"),
      cpm_switch(ns, "mode", c("Raw" = "raw", "Baseline at 0" = "base", "Normalised" = "norm"), "Signal"),
      shiny::span(class = "hint", "Drag to zoom"),
      shiny::div(class = "r",
        fida_next("FIDABIND", "Binding curve →"),
        shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
        shiny::downloadButton(ns("dl_traces"), "Traces CSV", class = "cg-btn"))),
    plot = shiny::div(class = "ct-area",
      shiny::uiOutput(ns("verdict"), class = "dcv-verdict"),
      shiny::div(class = "fx-plot", plotly::plotlyOutput(ns("plot"), height = "100%"))),
    dock_title = "Samples", dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(cg_table_button(ns), shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn")),
    dock = shiny::uiOutput(ns("table")),
    props = shiny::tagList(
      pp_group("Selected sample", shiny::uiOutput(ns("group_ui"))),
      pp_group("Error",
        pp_fld("Band", sel("err", c("SD" = "sd", "SEM" = "sem", "None" = "none"), "sd", "110px")),
        pp_fld("Band opacity", shiny::numericInput(ns("alpha"), NULL, 0.25, min = 0.05, max = 0.8, step = 0.05, width = "90px")),
        shiny::checkboxInput(ns("reps"), "Show each run", FALSE)),
      pp_group("Fits",
        pp_fld("Fit line", sel("fitshow", c("Over the range fitted" = "range", "Over the whole run" = "all", "Hidden" = "none"), "range")),
        shiny::div(class = "hint", shiny::textOutput(ns("fit_note"), inline = TRUE))),
      pp_group("Figure",
        pp_fld("Colours", sel("pal", c("Distinct" = "dist", "Graded, in order" = "grad"), "dist")),
        pp_fld("Line width (pt)", shiny::numericInput(ns("lw"), NULL, 2, min = 0.5, max = 6, step = 0.25, width = "90px")),
        pp_fld("Time (min)", .akta_range_inputs(ns("t_lo"), ns("t_hi"), "auto", "auto", "Time")),
        pp_fld("X axis", shiny::textInput(ns("xlab"), NULL, "", placeholder = "automatic", width = "150px")),
        pp_fld("Y axis", shiny::textInput(ns("ylab"), NULL, "", placeholder = "automatic", width = "150px")),
        pp_fld("Legend", sel("legend", c("Right" = "right", "Inside, top right" = "inside", "Above" = "top", "None" = "none"), "right")),
        shiny::checkboxInput(ns("bold"), "Bold numbers and heavy axes, as in Prism", TRUE),
        pp_fld("Title", shiny::textInput(ns("title"), NULL, "", placeholder = "none", width = "150px")),
        shiny::div(class = "hint", "Exported figures show what is on the screen, drawn white with black axes.")),
      pp_group("About the averaging", open = FALSE,
        shiny::div(class = "hint", style = "display:grid;gap:.45rem",
          shiny::span("Repeats are runs with the same name in the file name, made at different times. They are put on the first run's time points, as far as the shortest run goes, and averaged point by point. The line is the mean; the band is the SD (n − 1), or the SEM (SD/√n)."),
          shiny::span("Baseline at 0: each run's own baseline, its median signal over the baseline window before the peak, is taken off before averaging, so a baseline that drifts between repeats doesn't widen the band. Normalised: each run is then divided by its own peak height, so the shapes can be compared. The baseline window is set in Peak fitting."),
          shiny::span("Peak time and height in the table are read from each run, smoothed over about 1 s. They are not the fitted values."),
          shiny::span("Each fit goes through the same baseline and normalising steps as its run, and the repeats' fits are averaged. A sample whose runs aren't open is drawn whole from its fits.")))),
    status = shiny::uiOutput(ns("status")))
}

fida_plot_server <- function(id, st, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    fida_wire(input, st)
    view <- shiny::reactive(if (identical(input$view, "peak")) "peak" else "all")
    mode <- shiny::reactive(if (isTRUE(input$mode %in% c("base", "norm"))) input$mode else "raw")
    err <- shiny::reactive(if (isTRUE(input$err %in% c("sem", "none"))) input$err else "sd")
    fitshow <- shiny::reactive(if (isTRUE(input$fitshow %in% c("all", "none"))) input$fitshow else "range")
    typed_t <- shiny::debounce(shiny::reactive(c(cpm_num(input$t_lo), cpm_num(input$t_hi))), 500)

    # Each sample shown: its runs averaged, and its fits through the same steps. A sample
    # whose runs aren't open (only the report is) is drawn from its fits (fitonly).
    stacks <- shiny::reactive({
      F <- st$fitted(); m <- mode(); w <- st$win(); wv <- if (m != "raw" && all(is.finite(w))) w; out <- list()
      for (g in st$groups()) {
        if (!isTRUE(g$on)) next; r <- st$runs_of(g, F); if (!length(r)) next
        tr <- Filter(st$has_trace, r); s <- if (length(tr)) fida_stack(tr, wv, m == "norm")
        fl <- list(); bb <- numeric(0); hh <- numeric(0)
        for (j in seq_along(tr)) if (st$has_fit(tr[[j]])) { fl[[length(fl) + 1L]] <- tr[[j]]$fit; bb <- c(bb, s$b[j]); hh <- c(hh, s$h[j]) }
        for (x in r) if (!st$has_trace(x) && st$has_fit(x)) { fl[[length(fl) + 1L]] <- x$fit; bb <- c(bb, NA); hh <- c(hh, NA) }
        fs <- if (length(fl)) fida_fit_stack(fl, if (!is.null(s)) s$t else fida_fit_grid(fl), bb, hh, m)
        if (is.null(s)) { if (is.null(fs)) next; s <- c(fs[c("t", "Y", "mean", "sd", "n")], list(fitonly = TRUE)) }
        s$fit <- fs; out[[g$id]] <- s
      }
      out
    })
    colours <- shiny::reactive(st$colours(dark(), input$pal %||% "dist"))
    errv <- function(s) if (s$n < 2 || err() == "none") rep(NA_real_, length(s$t)) else if (err() == "sem") s$sd / sqrt(s$n) else s$sd
    fig_data <- function(dk) {
      S <- stacks(); lab <- st$labels(); col <- st$colours(dk, input$pal %||% "dist"); fs <- fitshow()
      lapply(names(S), function(k) {
        s <- S[[k]]; f <- s$fit; fit <- NULL; fo <- isTRUE(s$fitonly)
        if (!fo && !is.null(f) && fs != "none") { kk <- if (fs == "range") f$t >= f$rng[1] & f$t <= f$rng[2] else rep(TRUE, length(f$t)); fit <- list(t = f$t[kk], m = f$mean[kk]) }
        list(id = k, label = lab[[k]], col = col[[k]], t = s$t, mean = s$mean, err = errv(s), sd = s$sd, Y = s$Y, n = s$n, fit = fit, fitonly = fo)
      })
    }
    peaks <- shiny::reactive({ p <- fida_peak_window(st$shown_runs(), st$win()); if (is.null(p)) fida_fit_window(st$shown_fits()) else p })
    xlim <- shiny::reactive({
      S <- stacks(); if (!length(S)) return(c(0, 1)); full <- c(0, max(vapply(S, function(s) max(s$t), 0)))
      a <- if (view() == "peak" && !is.null(peaks())) { p <- peaks(); c(max(p[1], full[1]), min(p[2], full[2])) } else full; x <- typed_t()
      x <- c(if (is.finite(x[1])) x[1] else a[1], if (is.finite(x[2])) x[2] else a[2]); if (x[2] > x[1]) x else a
    })
    ylab <- shiny::reactive({ v <- trimws(input$ylab %||% ""); if (nzchar(v)) v else switch(mode(), norm = "Normalised fluorescence", base = "Fluorescence above baseline (a.u.)", "Fluorescence (a.u.)") })
    xlab <- shiny::reactive({ v <- trimws(input$xlab %||% ""); if (nzchar(v)) v else "Time (min)" })
    fitname <- function() if (st$fitsrc() == "here") "Fitted here" else "Instrument's fit"

    output$n_groups <- shiny::renderText(length(st$groups()))
    output$list <- shiny::renderUI(fida_nav_ui(ns, st))
    output$fit_note <- shiny::renderText({
      fl <- lapply(Filter(st$has_fit, st$fitted()), `[[`, "fit")
      if (!length(fl)) return("No fits yet. Fit the peaks in Peak fitting, or open the instrument's auto report.")
      sprintf("%d fit%s, %s. The fit is the thick line over the thinned trace, as the instrument draws it. Change how they are made in Peak fitting.",
              length(fl), if (length(fl) == 1) "" else "s", if (st$fitsrc() == "here") "fitted here" else "from the auto report")
    })

    # ---- Selected sample ------------------------------------------------------------------------
    pm <- function(p, col, d) { if (is.null(p)) return("—"); v <- p[, col]; v <- v[is.finite(v)]; if (!length(v)) "—" else if (length(v) == 1) sprintf("%.*f", d, v) else sprintf("%.*f ± %.*f", d, mean(v), d, stats::sd(v)) }
    output$group_ui <- shiny::renderUI({
      g <- st$groups()[[st$sel() %||% ""]]; if (is.null(g)) return(shiny::div(class = "hint", "Select a sample in the list."))
      i <- st$info()[[g$id]]; fs <- st$runs_of(g, st$fitted(), FALSE)
      auto <- fida_labels(lapply(st$groups(), function(x) { x$label <- ""; x }), st$info())[[g$id]]
      k <- match(g$id, names(st$groups())); n <- length(st$groups()); col <- colours()[[g$id]]; mf <- st$measures()[[g$id]]$fit
      cap <- fs[[1]]$note %||% ""; if (!nzchar(cap)) cap <- fs[[1]]$fit$cap %||% ""
      shiny::tagList(
        pp_fld("Name in the legend", wide = TRUE, shiny::tags$input(type = "text", value = g$label, placeholder = auto, `aria-label` = "Name in the legend", style = "width:100%", onchange = fida_js(ns, g$id, "name", "this.value"))),
        pp_fld("Colour", shiny::div(style = "display:flex;gap:.5rem;align-items:center",
          if (nzchar(g$col)) shiny::tags$a(style = "cursor:pointer;font-size:12px", onclick = fida_js(ns, g$id, "colauto"), "Automatic"),
          shiny::tags$input(type = "color", value = substr(col, 1, 7), `aria-label` = "Colour", style = "width:44px;height:24px;padding:0;border:1px solid var(--cg-line-strong);border-radius:3px;background:none", onchange = fida_js(ns, g$id, "col", "this.value")))),
        pp_fld("Order", shiny::div(class = "fx-mv",
          shiny::tags$button(type = "button", disabled = if (k == 1) NA, `aria-label` = "Move up", onclick = fida_js(ns, g$id, "up"), "↑"),
          shiny::tags$button(type = "button", disabled = if (k == n) NA, `aria-label` = "Move down", onclick = fida_js(ns, g$id, "down"), "↓"))),
        shiny::div(class = "hint", sprintf("%d run%s of “%s”%s.", length(fs), if (length(fs) == 1) "" else "s", i$name, if (is.finite(i$conc)) sprintf(" at %s %s", fida_num(i$conc), i$unit) else "")),
        if (!is.null(mf)) shiny::div(class = "hint", sprintf("Fitted Rh %s nm, from %d run%s used.", pm(mf, "rh", 2), nrow(mf), if (nrow(mf) == 1) "" else "s")),
        if (nzchar(cap)) shiny::div(class = "hint", paste("Capillary:", cap)),
        if (!g$on) shiny::div(class = "hint", "Hidden: tick it in the list to show it."))
    })

    # ---- Verdict ---------------------------------------------------------------------------------
    output$verdict <- shiny::renderUI({
      lab <- st$labels(); tag <- shiny::span(class = "dcv-tag", c(sd = "Mean ± SD", sem = "Mean ± SEM", none = "Mean")[[err()]])
      S <- stacks(); if (!length(S)) return(NULL); n <- vapply(S, `[[`, 0, "n"); M <- st$measures(); on <- names(S)
      # The repeats' baselines differ by more than their peaks do (and by more than 2% of the height).
      spread <- vapply(on, function(k) { p <- M[[k]]$p; if (is.null(p) || nrow(p) < 2) return(FALSE); h <- stats::median(p[, "h"]); sb <- stats::sd(p[, "base"])
        isTRUE(is.finite(h) && h > 0 && is.finite(sb) && sb > max(stats::sd(p[, "h"]), 0.02 * h, na.rm = TRUE)) }, TRUE)
      nf <- sum(vapply(on, function(k) if (is.null(M[[k]]$fit)) 0L else nrow(M[[k]]$fit), 0L))
      miss <- if (st$hasfit()) sum(vapply(on, function(k) M[[k]]$nofit, 0L)) else 0L
      fo <- on[vapply(S, function(s) isTRUE(s$fitonly), TRUE)]
      shiny::tagList(
        shiny::tags$b(sprintf("%d sample%s", length(S), if (length(S) == 1) "" else "s")), shiny::span(sprintf("%d runs", sum(n))), tag,
        if (mode() != "raw" && all(is.finite(st$win()))) shiny::span(sprintf("Baseline %s–%s min", fida_num(st$win()[1]), fida_num(st$win()[2]))),
        if (nf) shiny::span(sprintf("%d fit%s%s%s", nf, if (nf == 1) "" else "s", if (st$fitsrc() == "here") ", fitted here" else "", if (fitshow() == "none") ", hidden" else "")),
        if (any(n == 1)) shiny::span(class = "note-w", sprintf("One run only, so no band: %s.", paste(lab[on[n == 1]], collapse = ", "))),
        if (miss) shiny::span(class = "note-w", sprintf("%d run%s shown %s no fit.", miss, if (miss == 1) "" else "s", if (miss == 1) "has" else "have")),
        if (length(fo)) shiny::span(class = "note-w", sprintf("No runs open for %s: the fits are drawn alone.", paste(lab[fo], collapse = ", "))),
        if (mode() == "raw" && any(spread)) shiny::span(class = "note-w", sprintf("The repeats' baselines differ (%s), which widens the band: Baseline at 0 takes that out.", paste(lab[on[spread]], collapse = ", "))))
    })

    # ---- The plot ---------------------------------------------------------------------------------
    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); x <- xlim()
      base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)", font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2), margin = list(l = 64, r = 16, t = 26, b = 46))
      ax <- function(t, ...) list(title = list(text = t, font = list(color = tok$ink2, size = 12)), gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, showline = TRUE,
        ticks = "outside", tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11), ...)
      L <- fig_data(dark())
      if (!length(L)) return(do.call(plotly::layout, c(list(plotly::plot_ly(type = "scatter", mode = "lines")), base, list(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
        annotations = list(list(text = if (!length(st$files())) "No runs open. Use Open… or Load example in the list." else "Tick a sample in the list to show it.",
                                showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      lw <- max(0.5, cpm_num(input$lw) %|NA|% 2) * 1.33; a <- min(0.8, max(0.05, cpm_num(input$alpha) %|NA|% 0.25))
      lg <- switch(input$legend %||% "right", none = NULL, inside = list(x = 0.99, y = 0.99, xanchor = "right", yanchor = "top"), top = list(orientation = "h", x = 0, y = 1.02, yanchor = "bottom"), list(x = 1.01, y = 1, xanchor = "left", yanchor = "top"))
      pl <- plotly::plot_ly(); fits <- list()
      for (i in seq_along(L)) {
        d <- L[[i]]; k <- d$t >= x[1] & d$t <= x[2]; t <- d$t[k]; m <- d$mean[k]; e <- d$err[k]; g <- paste0("g", i)
        if (any(is.finite(e))) pl <- plotly::add_trace(pl, x = c(t, rev(t)), y = c(m + e, rev(m - e)), type = "scatter", mode = "lines", fill = "toself", fillcolor = .cg_alpha(d$col, a),
          line = list(width = 0), hoverinfo = "skip", showlegend = FALSE, legendgroup = g)
        if (isTRUE(input$reps) && d$n > 1) for (j in seq_len(d$n)) pl <- plotly::add_trace(pl, x = t, y = d$Y[k, j], type = "scatter", mode = "lines",
          line = list(color = .cg_alpha(d$col, 0.6), width = max(0.6, lw * 0.3)), hoverinfo = "skip", showlegend = FALSE, legendgroup = g)
        pl <- plotly::add_trace(pl, x = t, y = m, type = "scatter", mode = "lines", name = paste0(d$label, if (d$fitonly) " (fit)"), legendgroup = g,
          line = list(color = d$col, width = if (is.null(d$fit)) lw else max(0.6, lw * 0.45)),
          hovertemplate = paste0("%{y:.4g}<extra>", htmltools::htmlEscape(d$label), "</extra>"))
        if (!is.null(d$fit)) { kf <- d$fit$t >= x[1] & d$fit$t <= x[2]; if (any(kf)) fits[[length(fits) + 1L]] <- list(t = d$fit$t[kf], m = d$fit$m[kf], label = d$label, col = d$col) }
      }
      for (j in seq_along(fits)) pl <- plotly::add_trace(pl, x = fits[[j]]$t, y = fits[[j]]$m, type = "scatter", mode = "lines", name = fitname(), legendgroup = "fit", showlegend = j == 1,
        line = list(color = fits[[j]]$col, width = max(1.2, lw * 1.5)), opacity = 0.75,
        hovertemplate = paste0("%{y:.4g}<extra>", htmltools::htmlEscape(fits[[j]]$label), " fit</extra>"))
      lay <- list(xaxis = ax(xlab(), range = x), yaxis = ax(ylab()), hovermode = "x unified", dragmode = "zoom", showlegend = !is.null(lg),
        legend = c(lg, list(bgcolor = .cg_alpha(tok$surface, 0.85), font = list(size = 11, color = tok$ink2))),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))
      ttl <- trimws(input$title %||% "")
      if (nzchar(ttl)) { lay$title <- list(text = htmltools::htmlEscape(ttl), font = list(size = 14, color = tok$ink)); base$margin$t <- 40 }
      pl <- do.call(plotly::layout, c(list(pl), base, lay))
      plotly::config(pl, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # ---- Table -------------------------------------------------------------------------------------
    sig <- function(h) max(0L, 2L - floor(log10(max(abs(h), 1e-9))))
    output$dock_sub <- shiny::renderText(if (!length(st$groups())) "" else paste0("Mean ± SD of the runs used · peak, height and baseline read from the traces (smoothed over about 1 s)", if (st$hasfit()) "; Rh and R² from the fits" else ", no fits yet"))
    output$table <- shiny::renderUI({
      G <- st$groups(); if (!length(G)) return(shiny::div(class = "nv-note", "No runs open."))
      M <- st$measures(); lab <- st$labels(); col <- colours(); I <- st$info(); hf <- st$hasfit(); td <- shiny::tags$td; th <- shiny::tags$th
      shiny::tags$table(class = "gm-tbl fx-tbl", shiny::tags$thead(shiny::tags$tr(th("Show"), th("Sample"), th(class = "n", "Concentration"), th(class = "n", "Runs used"),
          th(class = "n", "Peak at (min)"), th(class = "n", "Height above baseline"), th(class = "n", "Baseline"), if (hf) th(class = "n", "Rh (nm)"), if (hf) th(class = "n", "Lowest fit R²"), th("Note"))),
        shiny::tags$tbody(lapply(unname(G), function(g) { m <- M[[g$id]]; i <- I[[g$id]]; h <- if (!is.null(m$p)) stats::median(m$p[, "h"]) else NA; dh <- if (is.finite(h)) sig(h) else 2L
          r2 <- if (is.null(m$fit)) numeric(0) else m$fit[is.finite(m$fit[, "r2"]), "r2"]
          nt <- c(if (m$n == 0) "No runs used", if (m$n == 1) "One run: no error band", if (!is.null(m$p) && nrow(m$p) > 1 && diff(range(m$p[, "tp"])) > 0.05) "Peak times differ by more than 3 s",
                  if (m$n > 0 && m$notrace == m$n) "Fits only: no runs open" else if (m$notrace > 0) sprintf("%d run%s not open", m$notrace, if (m$notrace == 1) "" else "s"),
                  if (hf && m$nofit > 0 && m$n > 0) sprintf("%d run%s not fitted", m$nofit, if (m$nofit == 1) "" else "s"))
          shiny::tags$tr(class = if (identical(g$id, st$sel())) "sel", onclick = fida_js(ns, g$id, "pick"), style = "cursor:pointer",
            td(shiny::tags$input(type = "checkbox", checked = if (g$on) NA, `aria-label` = paste("Show", lab[[g$id]]), onclick = "event.stopPropagation()", onchange = fida_js(ns, g$id, "on", "this.checked"))),
            td(shiny::span(class = "sw", style = sprintf("display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:.45rem;background:%s", if (g$on) col[[g$id]] else "transparent")), lab[[g$id]]),
            td(class = "n", if (is.finite(i$conc)) paste(fida_num(i$conc), i$unit) else "—"), td(class = "n", if (m$n == m$of) m$n else sprintf("%d of %d", m$n, m$of)),
            td(class = "n", pm(m$p, "tp", 3)), td(class = "n", pm(m$p, "h", dh)), td(class = "n", pm(m$p, "base", dh)),
            if (hf) td(class = "n", pm(m$fit, "rh", 2)), if (hf) td(class = "n", if (length(r2)) sprintf("%.4f", min(r2)) else "—"),
            td(class = "note-w", paste(nt, collapse = "; ")))
        })))
    })

    output$status <- shiny::renderUI({
      F <- st$fitted(); w <- st$win(); nt <- sum(vapply(F, st$has_trace, TRUE)); nf <- sum(vapply(F, st$has_fit, TRUE))
      shiny::div(shiny::span(shiny::tags$i(class = "dot"), "Ready"), if (st$is_ex()) shiny::span("Example data"),
        shiny::span(if (length(st$groups())) sprintf("%d samples · %d runs", length(st$groups()), nt) else "No runs"), if (nf) shiny::span(sprintf("%d fits", nf)),
        shiny::span(c(raw = "Raw signal", base = "Baseline at 0", norm = "Normalised")[[mode()]]),
        if (all(is.finite(w))) shiny::span(sprintf("Baseline %s–%s min%s", fida_num(w[1]), fida_num(w[2]), if (st$base_set()) "" else " (automatic)")),
        shiny::span("FIDA · Peak plotting"))
    })

    # ---- Exports ------------------------------------------------------------------------------------
    stem <- function() c(raw = "raw", base = "baseline_at_0", norm = "normalised")[[mode()]]
    traces_df <- function() {
      L <- fig_data(FALSE); if (!length(L)) return(data.frame(Note = "Nothing to export")); x <- xlim()
      tt <- sort(unique(round(unlist(lapply(L, function(d) d$t[d$t >= x[1] & d$t <= x[2]])), 5))); out <- data.frame(Time_min = tt)
      nm <- make.unique(vapply(L, function(d) paste0(d$label, if (d$fitonly) " (fit)"), ""), sep = " ")
      for (i in seq_along(L)) { d <- L[[i]]; k <- match(tt, round(d$t, 5))
        out[[paste(nm[i], "mean")]] <- signif(d$mean[k], 6); out[[paste(nm[i], "SD")]] <- signif(d$sd[k], 6); out[[paste(nm[i], "n")]] <- ifelse(is.na(k), NA, d$n)
        if (!is.null(d$fit)) out[[paste(nm[i], "fit")]] <- signif(d$fit$m[match(tt, round(d$fit$t, 5))], 6) }
      out
    }
    output$dl_traces <- shiny::downloadHandler(filename = function() ts_filename(paste0("FIDA_traces_", stem()), "csv"),
      content = function(file) utils::write.csv(traces_df(), file, row.names = FALSE, na = ""))
    table_df <- function() {
      G <- st$groups(); if (!length(G)) return(data.frame(Note = "No runs open")); M <- st$measures(); I <- st$info(); lab <- st$labels(); w <- st$win(); hf <- st$hasfit()
      ms <- function(p, col, f) if (is.null(p)) NA_real_ else { v <- p[, col]; v <- v[is.finite(v)]; if (!length(v)) NA_real_ else if (f == "mean") mean(v) else if (f == "min") min(v) else if (length(v) > 1) stats::sd(v) else NA_real_ }
      do.call(rbind, lapply(unname(G), function(g) { m <- M[[g$id]]; i <- I[[g$id]]
        d <- data.frame(Sample = lab[[g$id]], Name_in_files = i$name, Concentration = if (is.finite(i$conc)) i$conc else NA, Unit = i$unit, Shown = g$on, Runs_used = m$n, Runs = m$of,
          Peak_at_min = signif(ms(m$p, "tp", "mean"), 5), Peak_at_SD = signif(ms(m$p, "tp", "sd"), 3), Height = signif(ms(m$p, "h", "mean"), 5), Height_SD = signif(ms(m$p, "h", "sd"), 3),
          Baseline = signif(ms(m$p, "base", "mean"), 5), Baseline_SD = signif(ms(m$p, "base", "sd"), 3), Baseline_window_min = if (all(is.finite(w))) sprintf("%s-%s", fida_num(w[1]), fida_num(w[2])) else "",
          stringsAsFactors = FALSE, check.names = FALSE)
        if (hf) d <- cbind(d, data.frame(Fits_used = if (is.null(m$fit)) 0L else nrow(m$fit), Rh_nm = signif(ms(m$fit, "rh", "mean"), 4), Rh_SD = signif(ms(m$fit, "rh", "sd"), 3),
          Fit_R2_lowest = signif(ms(m$fit, "r2", "min"), 6), Fit_area_RFU_min = signif(ms(m$fit, "area", "mean"), 5), Fit_residence_time_min = signif(ms(m$fit, "tr", "mean"), 5),
          Source = paste(m$reports, collapse = "; "), stringsAsFactors = FALSE, check.names = FALSE))
        d }))
    }
    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename("FIDA_samples", "csv"), content = function(file) utils::write.csv(table_df(), file, row.names = FALSE, na = ""))

    # ---- The samples as a publication table -------------------------------------------------------
    # Essential is the sample, what was in it and how big it came out, as mean ± SD of the
    # runs used; full detail keeps every column of the CSV.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      G <- st$groups(); if (!length(G)) return(NULL)
      d <- table_df(); if (is.null(d) || !nrow(d) || !is.null(d$Note)) return(NULL)
      if (identical(style, "full")) return(cg_tbl_from_df(d))
      hf <- st$hasfit()
      # The SD is given to two significant figures, not to a fixed number of decimals: an
      # Rh that repeats to within 0.0012 nm should not be written down as 0.00.
      pm <- function(m, s) ifelse(is.finite(m), paste0(cg_tbl_num(m, 4),
        ifelse(is.finite(s) & s > 0, paste0(" ± ", cg_tbl_sd(s, 2)), "")), "—")
      d <- d[d$Runs_used > 0, , drop = FALSE]; if (!nrow(d)) return(NULL)
      # One unit throughout is a heading, not something to repeat down the column.
      u <- unique(d$Unit[is.finite(d$Concentration) & nzchar(d$Unit)])
      one <- length(u) == 1
      rows <- data.frame(Sample = d$Sample,
        Conc = ifelse(is.finite(d$Concentration),
                      if (one) cg_tbl_num(d$Concentration, 4) else paste(cg_tbl_num(d$Concentration, 4), d$Unit), "—"),
        N = d$Runs_used, Peak = pm(d$Peak_at_min, d$Peak_at_SD), stringsAsFactors = FALSE)
      hd <- c("Sample", if (one) sprintf("Concentration (%s)", u) else "Concentration", "Runs", "Peak at (min)")
      if (hf) { rows$Rh <- pm(d$Rh_nm, d$Rh_SD); hd <- c(hd, "Rₕ (nm)") }
      cg_tbl(rows, hd, align = c("l", "r", "r", "r", if (hf) "r"), mono = c(FALSE, TRUE, TRUE, TRUE, if (hf) TRUE))
    }
    cg_table_wire(input, output, session, tbl_spec, "FIDA_samples", "Export the samples as a table")
    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export the traces", show_range = FALSE, size = c(120, 80),
      hint = "Drawn white with black axes, and show what is on the screen: the samples, signal, error, fits, time range and colours.")))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(filename = function() ts_filename(paste0("FIDA_", stem()), input$exp_fmt %||% "tiff"), content = function(file) {
      o <- list(pt = as.numeric(input$exp_pt %||% 8), lw = max(0.5, cpm_num(input$lw) %|NA|% 2), alpha = min(0.8, max(0.05, cpm_num(input$alpha) %|NA|% 0.25)), reps = isTRUE(input$reps),
        xlim = xlim(), xlab = xlab(), ylab = ylab(), title = trimws(input$title %||% ""), legend = input$legend %||% "right", bold = isTRUE(input$bold))
      L <- fig_data(FALSE); if (!length(L)) stop("Nothing to export.")
      export_save(file, fida_figure(L, o), input); shiny::removeModal()
    })

    shiny::reactive(list(stacks = stacks(), labels = st$labels()))
  })
}
