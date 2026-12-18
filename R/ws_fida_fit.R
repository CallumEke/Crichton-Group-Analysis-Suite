################################################################################
#  ws_fida_fit.R  --  FIDA: Peak fitting (Dec 2026)
################################################################################
#
#  A working view, one sample at a time, laid out like the instrument's own: on the
#  left the whole of each run with the two markers, "Data start" and "Data end", which
#  you drag (or click to move the nearer one); on the right the stretch between them,
#  with the fit drawn thick over the readings and the residuals underneath, refitted as
#  the markers move. A row per run below says what the fit found and flags what to
#  check: a poor R², spikes, a low signal. It is for getting the fit right, not for a
#  figure; that is Peak plotting, which reads the same fits.
#
#  The fits themselves, and what they were checked against: R/fida.R. The settings live
#  in the shared store (R/ws_fida.R), so the other two tools use the same fits.
#
################################################################################

FIDA_MARK <- "#E8710A"   # the markers, orange as in the instrument's software

fida_fit_ui <- function(id, switcher = NULL) {
  ns <- shiny::NS(id)
  sel <- function(id, choices, selected = NULL, w = "150px") shiny::selectInput(ns(id), NULL, choices, selected = selected, width = w, selectize = FALSE)
  ws_layout(
    nav = shiny::tagList(
      shiny::div(class = "nv-head", shiny::span("Samples"), shiny::span(shiny::textOutput(ns("n_groups"), inline = TRUE))),
      shiny::uiOutput(ns("list")),
      fida_nav_open(ns, "Runs with the same name, made at different times, are repeats. Click a sample to fit and check its runs; untick one to leave it out. A ! marks a sample with a poor fit. Opening the instrument's auto report instead reads its fits.")),
    toolbar = shiny::tagList(
      switcher,
      shiny::span(class = "hint", shiny::textOutput(ns("head"), inline = TRUE)),
      shiny::div(class = "r",
        fida_next("FIDAPLOT", "Plot these peaks →"), fida_next("FIDABIND", "Binding curve →"),
        shiny::downloadButton(ns("dl_fits"), "Fits CSV", class = "cg-btn"))),
    plot = shiny::div(class = "ct-area",
      shiny::uiOutput(ns("verdict"), class = "dcv-verdict"),
      shiny::div(class = "fx-plot", shiny::div(class = "fd-two",
        shiny::div(class = "fd-pane",
          shiny::div(class = "fd-pane-h", "Select data for analysis", shiny::span(class = "hint", "drag the orange markers, or click to move the nearer one")),
          plotly::plotlyOutput(ns("raw"), height = "100%")),
        shiny::div(class = "fd-pane",
          shiny::div(class = "fd-pane-h", "Data selected for analysis", shiny::span(class = "hint", shiny::textOutput(ns("sel_note"), inline = TRUE))),
          plotly::plotlyOutput(ns("plot"), height = "100%"))))),
    dock_title = "Runs of this sample", dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(cg_table_button(ns), shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn")),
    dock = shiny::uiOutput(ns("table")),
    props = shiny::tagList(
      pp_group("Fits",
        pp_fld("From", sel("src", c("Fitted here" = "here", "The auto report" = "report"), "report")),
        pp_fld("Peak shape", sel("species", c("One species" = "one", "Two species" = "two"), "one", "130px")),
        shiny::div(class = "hint", shiny::textOutput(ns("src_note"), inline = TRUE))),
      pp_group("Where to fit",
        pp_fld("Data start (min)", shiny::textInput(ns("from"), NULL, "", placeholder = "start of run", width = "110px")),
        pp_fld("Data end (min)", shiny::textInput(ns("to"), NULL, "", placeholder = "end of run", width = "110px")),
        pp_fld("Falls to (%)", shiny::numericInput(ns("frac"), NULL, 50, min = 20, max = 90, step = 5, width = "90px")),
        shiny::div(class = "hint", "The markers, as in the instrument: the peak is looked for between them, and the fit runs from Data start to where the signal has fallen back to half the peak's height, or to Data end if that comes first. They apply to every run, as the instrument's batch fit does. Moving them while the fits come from the auto report switches to fitting here.")),
      pp_group("Checks",
        pp_fld("Flag fits below R²", shiny::numericInput(ns("r2min"), NULL, 0.99, min = 0.5, max = 1, step = 0.005, width = "90px")),
        shiny::checkboxInput(ns("despike"), "Leave spikes out of the fit", TRUE),
        shiny::div(class = "hint", "A poor fit is marked red in the table and with a ! in the list: the instrument marks R² red below about 0.99, and an air bubble or a dirty capillary shows up this way. A spike is a reading more than 0.5% above a running median 4 s wide, the instrument's own rule; spikes are dust or aggregates going past the detector. Left out, fits on spiky runs came closer to the instrument's.")),
      pp_group("The capillary",
        pp_fld("Diameter (µm)", shiny::numericInput(ns("diam"), NULL, FIDA$diam, min = 1, step = 5, width = "90px")),
        pp_fld("Temperature (°C)", shiny::numericInput(ns("temp"), NULL, FIDA$temp, min = -20, max = 100, step = 1, width = "90px")),
        pp_fld("Viscosity (Pa s)", shiny::numericInput(ns("eta"), NULL, FIDA$eta, min = 1e-6, step = 1e-5, width = "110px")),
        shiny::div(class = "hint", "Rh comes from the fitted width through these, so they must match the method. A report fills them in.")),
      pp_group("Viscosity compensation",
        shiny::checkboxInput(ns("vc"), "Scale Rh by the reference residence time", TRUE),
        pp_fld("Reference tR (min)", shiny::numericInput(ns("trref"), NULL, FIDA$trref, min = 0.1, step = 0.1, width = "90px")),
        shiny::div(class = "hint", "A thicker sample takes longer through the capillary, so Rh is scaled by this over each run's own residence time. It reproduces the instrument's compensated column exactly, and its binding curves use it. The auto report's Rh column is the uncompensated value. Each run's viscosity in the table is the buffer's scaled the same way.")),
      pp_group("Baseline",
        pp_fld("From – to (min)", .akta_range_inputs(ns("b_lo"), ns("b_hi"), "auto", "auto", "Baseline")),
        shiny::div(class = "hint", shiny::textOutput(ns("base_note"), inline = TRUE))),
      pp_group("Show",
        shiny::checkboxInput(ns("resid"), "Residuals under the fit", TRUE),
        shiny::checkboxInput(ns("shade"), "Shade the stretch fitted", TRUE),
        shiny::checkboxInput(ns("spk"), "Mark the spikes", TRUE),
        pp_fld("Line width (pt)", shiny::numericInput(ns("lw"), NULL, 2, min = 0.5, max = 6, step = 0.25, width = "90px"))),
      pp_group("About the fit", open = FALSE,
        shiny::div(class = "hint", style = "display:grid;gap:.45rem",
          shiny::span("A Gaussian in time is fitted to the raw readings: a baseline, an area, a residence time and a width. Rh follows from the width by Taylor dispersion, σ² = a²t_R/24D with D = kT/6πηR_h, using the capillary, temperature and viscosity above."),
          shiny::span("Checked against the 149 runs in the lab's auto reports fitted without baseline-drift correction: between each report's own markers this gives back its Rh to 0.013 nm (median 0.003), where its fit ends to 0.01 min and its area to 0.02%."),
          shiny::span("The instrument's baseline-drift correction isn't reproduced. Runs fitted with it on come back to a median 0.009 nm, but up to 0.6 nm on wide peaks; none of six straight-line corrections tried came closer than this flat baseline does."),
          shiny::span("Two species fits two Gaussians sharing a residence time; the narrower is reported as Rh 1. The auto report's second species is drawn the same way."),
          shiny::span("Signal to noise is the fitted peak's height over the scatter of the readings about the smoothed signal away from the peak. The instrument reports one too, by a rule that isn't known, so the two needn't agree."),
          shiny::span("From the auto report: the report holds each run's fitted values, not the curve, so the curve is rebuilt from them. Rebuilt like this it gives the instrument's R² back to 4 decimal places.")))),
    status = shiny::uiOutput(ns("status")))
}

fida_fit_server <- function(id, st, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    fida_wire(input, st)
    src_raw <- ns("raw")

    # The settings this tool owns, written through to the store the other two read.
    typed <- shiny::debounce(shiny::reactive(list(from = cpm_num(input$from), to = cpm_num(input$to), frac = cpm_num(input$frac), diam = cpm_num(input$diam),
                                                  temp = cpm_num(input$temp), eta = cpm_num(input$eta), trref = cpm_num(input$trref), r2min = cpm_num(input$r2min),
                                                  b = c(cpm_num(input$b_lo), cpm_num(input$b_hi)))), 500)
    shiny::observe({
      t <- typed()
      st$put(src = if (identical(input$src, "here")) "here" else "report", species = if (identical(input$species, "two")) "two" else "one",
             from = t$from, to = t$to, frac = min(0.9, max(0.2, (t$frac %|NA|% 50) / 100)), diam = t$diam, temp = t$temp, eta = t$eta,
             vc = isTRUE(input$vc), trref = t$trref, base = t$b, despike = !isFALSE(input$despike), r2min = min(1, max(0, t$r2min %|NA|% 0.99)))
    })
    # A report filling the capillary settings in shows them, rather than leaving them blank.
    shiny::observeEvent(st$files(), {
      r <- shiny::isolate(st$fitset())
      if (!is.finite(cpm_num(input$diam))) shiny::updateNumericInput(session, "diam", value = r$diam)
      if (!is.finite(cpm_num(input$temp))) shiny::updateNumericInput(session, "temp", value = r$temp)
      if (!is.finite(cpm_num(input$eta))) shiny::updateNumericInput(session, "eta", value = r$eta)
    }, ignoreInit = TRUE)

    # ---- The sample on screen -----------------------------------------------------------------
    cur <- shiny::reactive({ G <- st$groups(); g <- G[[st$sel() %||% ""]]; if (is.null(g)) g <- if (length(G)) G[[1]] else NULL; g })
    # Its runs as read, for the left panel: these don't change as the markers move, so it
    # isn't redrawn while you drag.
    traces <- shiny::reactive({ g <- cur(); if (is.null(g)) return(list()); Filter(st$has_trace, st$runs_of(g, st$files())) })
    # ... and with their fits, for the right.
    runs <- shiny::reactive({ g <- cur(); if (is.null(g)) return(list()); Filter(st$has_trace, st$runs_of(g, st$fitted())) })
    # Where the markers are: yours when fitting here (the report's median start, then the run's
    # ends, where left blank); the report's own when its fits are shown.
    marks <- shiny::reactive({
      R <- traces(); if (!length(R)) return(c(NA_real_, NA_real_))
      beg <- min(vapply(R, function(f) min(f$t), 0)); end <- max(vapply(R, function(f) max(f$t), 0)); s <- st$set()
      if (st$fitsrc() == "report") {
        mk <- do.call(rbind, lapply(Filter(st$has_fit, st$runs_of(cur(), st$files())), function(f) f$fit$mk))
        med <- function(v) { v <- v[is.finite(v)]; if (length(v)) stats::median(v) else NA_real_ }
        return(c(if (is.null(mk)) beg else med(mk[, 1]) %|NA|% beg, if (is.null(mk)) end else med(mk[, 2]) %|NA|% end))
      }
      c(max(beg, s$from %|NA|% st$rep_from() %|NA|% beg), min(end, s$to %|NA|% end))
    })
    # Each run: its trace, its fit over the stretch fitted, the residuals there, and its spikes.
    rows <- shiny::reactive({
      R <- runs(); if (!length(R)) return(list())
      lapply(R, function(f) {
        fit <- f$fit; yf <- NULL; res <- NULL; rng <- NULL
        if (!is.null(fit) && fida_fit_ok(fit)) {
          rng <- if (all(is.finite(fit$fi))) fit$fi else range(f$t)
          k <- f$t >= rng[1] & f$t <= rng[2]
          if (any(k)) { yf <- list(t = f$t[k], y = fida_fit_curve(fit, f$t[k])); res <- list(t = f$t[k], r = f$y[k] - yf$y) }
        }
        list(id = f$id, file = f$file, when = f$when, t = f$t, y = f$y, fit = yf, res = res, rng = rng, f = fit, sp = st$spikes(f))
      })
    })
    lw <- shiny::reactive(max(0.5, cpm_num(input$lw) %|NA|% 2) * 1.33)
    # Runs of one sample, told apart by shade rather than by colour.
    run_cols <- function(n, dk) { tok <- cg_tokens(dk); if (n <= 1) tok$data else grDevices::colorRampPalette(c(tok$data, "#9CA3AF"))(n) }
    run_name <- function(d) if (is.finite(as.numeric(d$when))) format(d$when, "%H:%M") else d$file
    plot_base <- function(tok) list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)", font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2),
                                     margin = list(l = 60, r = 12, t = 22, b = 44), showlegend = FALSE,
                                     hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))
    plot_ax <- function(tok, t, ...) list(title = list(text = t, font = list(color = tok$ink2, size = 12)), gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, showline = TRUE,
                                          ticks = "outside", tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11), ...)
    plot_empty <- function(tok, msg) do.call(plotly::layout, c(list(plotly::plot_ly(type = "scatter", mode = "lines")), plot_base(tok), list(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
      annotations = list(list(text = msg, showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 13))))))
    no_runs <- function() if (!length(st$files())) "No runs open. Use Open… or Load example in the list." else if (!length(st$groups())) "No samples." else "This sample has no runs open to fit."

    # ---- The markers ------------------------------------------------------------------------------
    fmt <- function(v) if (is.finite(v)) format(round(v, 3), nsmall = 3) else ""
    proxy <- plotly::plotlyProxy("raw", session)
    # Put both markers where they are now, upright and full height: a drag can tilt one or shift it up.
    snap <- function(m) plotly::plotlyProxyInvoke(proxy, "relayout", list(
      "shapes[0].x0" = m[1], "shapes[0].x1" = m[1], "shapes[0].y0" = 0, "shapes[0].y1" = 1,
      "shapes[1].x0" = m[2], "shapes[1].x1" = m[2], "shapes[1].y0" = 0, "shapes[1].y1" = 1,
      "annotations[0].x" = m[1], "annotations[1].x" = m[2]))
    # A marker moved by hand: keep them in order and on the runs, then refit with them.
    move <- function(m) {
      R <- traces(); if (!length(R)) return()
      beg <- min(vapply(R, function(f) min(f$t), 0)); end <- max(vapply(R, function(f) max(f$t), 0)); gap <- (end - beg) / 50
      m <- round(pmin(end, pmax(beg, m)), 3); if (m[2] - m[1] < gap) { snap(shiny::isolate(marks())); return() }
      if (st$fitsrc() == "report") {
        shiny::updateSelectInput(session, "src", selected = "here"); st$put(src = "here")
        shiny::showNotification("Fitting here now, between your markers. Switch Fits back to the auto report to see its own.", type = "message", duration = 6, session = session)
      }
      st$put(from = m[1], to = m[2]); shiny::updateTextInput(session, "from", value = fmt(m[1])); shiny::updateTextInput(session, "to", value = fmt(m[2]))
      snap(m)
    }
    dragged <- 0   # when a marker last moved: plotly also reports a click where a drag began
    shiny::observeEvent(plotly::event_data("plotly_relayout", source = src_raw), {
      e <- plotly::event_data("plotly_relayout", source = src_raw); m <- shiny::isolate(marks()); if (!all(is.finite(m))) return()
      if ("annotations[0].x" %in% names(e)) return()   # our own snap coming back: a drag moves one marker and no labels
      if (any(grepl("^shapes\\[", names(e)))) dragged <<- as.numeric(Sys.time())
      nv <- m; tilted <- FALSE
      for (i in 0:1) {
        kx <- intersect(sprintf("shapes[%d].x%d", i, 0:1), names(e)); ky <- intersect(sprintf("shapes[%d].y%d", i, 0:1), names(e))
        if (length(kx)) nv[i + 1] <- mean(as.numeric(unlist(e[kx])))
        if (length(ky) && any(abs(as.numeric(unlist(e[ky])) - c(0, 1)[seq_along(ky)]) > 1e-6)) tilted <- TRUE
      }
      if (all(abs(nv - m) < 5e-4)) { if (tilted) snap(m); return() }
      move(nv)
    }, ignoreInit = TRUE)
    shiny::observeEvent(plotly::event_data("plotly_click", source = src_raw), {
      e <- plotly::event_data("plotly_click", source = src_raw); x <- suppressWarnings(as.numeric(e$x[1])); m <- shiny::isolate(marks())
      if (!is.finite(x) || !all(is.finite(m)) || as.numeric(Sys.time()) - dragged < 1.5) return()
      R <- traces(); span <- diff(range(unlist(lapply(R, `[[`, "t"))))
      if (min(abs(m - x)) < 0.02 * span) return()   # on a marker: the start of a drag, not a click to move one
      j <- which.min(abs(m - x)); m[j] <- x; move(m)
    }, ignoreInit = TRUE)
    # Typed values move the markers on the plot without redrawing it.
    shiny::observeEvent(marks(), { m <- marks(); if (all(is.finite(m))) snap(m) }, ignoreInit = TRUE)

    # ---- Text -------------------------------------------------------------------------------------
    output$n_groups <- shiny::renderText(length(st$groups()))
    output$list <- shiny::renderUI(fida_nav_ui(ns, st))
    output$head <- shiny::renderText({ g <- cur(); if (is.null(g)) return("")
      R <- traces(); sprintf("%s · %d run%s", st$labels()[[g$id]], length(R), if (length(R) == 1) "" else "s") })
    output$sel_note <- shiny::renderText({ m <- marks(); if (!all(is.finite(m))) return("")
      sprintf("%s – %s min%s", fida_num(round(m[1], 3)), fida_num(round(m[2], 3)), if (st$fitsrc() == "report") ", the report's markers" else "") })
    output$src_note <- shiny::renderText({
      if (!st$has_report()) "No auto report open, so the peaks are fitted here."
      else if (st$fitsrc() == "here") "Fitted here, ignoring the fits in the open report. Switch to the auto report to use its values instead."
      else "Read from the open auto report. Switch to Fitted here, or move a marker, to fit the raw readings yourself."
    })
    output$base_note <- shiny::renderText({
      a <- st$auto_base(); w <- st$win(); if (!all(is.finite(w))) return("Open some runs first.")
      paste0(if (st$base_set()) sprintf("Set by you: %s–%s min. Automatic would be %s–%s min. ", fida_num(w[1]), fida_num(w[2]), fida_num(a[1]), fida_num(a[2]))
             else sprintf("Automatic: %s–%s min, before the peaks. ", fida_num(w[1]), fida_num(w[2])),
             "Used for the peak read off the trace, and by Peak plotting for Baseline at 0. The fit finds its own.")
    })

    # ---- Verdict ---------------------------------------------------------------------------------
    output$verdict <- shiny::renderUI({
      g <- cur(); if (is.null(g)) return(NULL); R <- rows(); if (!length(R)) return(NULL)
      fl <- Filter(Negate(is.null), lapply(R, `[[`, "f")); if (!length(fl)) return(shiny::span(class = "note-w", "No fits for this sample yet: check the markers take in the peak."))
      rh <- vapply(fl, st$fit_rh, 0); r2 <- vapply(fl, function(f) f$r2 %|NA|% NA_real_, 0); lim <- st$r2min()
      two <- any(vapply(fl, function(f) isTRUE(is.finite(f$rh2)), TRUE)); nsp <- sum(vapply(R, function(d) d$sp$n %||% 0L, 0L))
      shiny::tagList(
        shiny::tags$b(sprintf("Rh %.2f%s nm", mean(rh, na.rm = TRUE), if (length(rh) > 1) sprintf(" ± %.2f", stats::sd(rh)) else "")),
        shiny::span(sprintf("%d fit%s · %s", length(fl), if (length(fl) == 1) "" else "s", if (st$fitsrc() == "here") "fitted here" else "from the report")),
        if (isTRUE(st$set()$vc)) shiny::span("Viscosity compensated"),
        shiny::span(sprintf("lowest R² %.4f", min(r2, na.rm = TRUE))),
        if (two) shiny::span(sprintf("second species %.2f nm", mean(vapply(fl, function(f) f$rh2 %|NA|% NA_real_, 0), na.rm = TRUE))),
        if (any(r2 < lim, na.rm = TRUE)) shiny::span(class = "note-w", sprintf("%d fit%s below R² %s: look for a bubble or a cut-off peak, check the markers, or try two species.",
                                                                              sum(r2 < lim, na.rm = TRUE), if (sum(r2 < lim, na.rm = TRUE) == 1) "" else "s", fida_num(lim))),
        if (nsp) shiny::span(class = "note-w", sprintf("%d spike%s across these runs%s.", nsp, if (nsp == 1) "" else "s", if (isTRUE(st$set()$despike) && st$fitsrc() == "here") ", left out of the fits" else "")),
        if (length(rh) > 1 && stats::sd(rh) > 0.1 * mean(rh, na.rm = TRUE)) shiny::span(class = "note-w", "The repeats' Rh differ by more than a tenth: look at the runs one by one."))
    })

    # ---- Left: the whole runs and the markers -------------------------------------------------------
    output$raw <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); R <- traces(); w <- lw()
      if (!length(R)) return(plot_empty(tok, no_runs()))
      m <- shiny::isolate(marks()); cl <- run_cols(length(R), dark())
      pl <- plotly::plot_ly(source = src_raw)
      for (i in seq_along(R)) {
        d <- R[[i]]; nm <- run_name(d)
        pl <- plotly::add_trace(pl, x = d$t, y = d$y, type = "scatter", mode = "lines", name = nm, line = list(color = cl[i], width = max(0.6, w * 0.5)),
                                hovertemplate = paste0("%{y:.4g}<extra>", htmltools::htmlEscape(nm), "</extra>"))
        sp <- st$spikes(d)
        if (isTRUE(input$spk) && !is.null(sp) && sp$n > 0) { k <- sp$drop
          pl <- plotly::add_trace(pl, x = d$t[k], y = d$y[k], type = "scatter", mode = "markers", name = paste(nm, "spikes"), hoverinfo = "skip",
                                  marker = list(color = tok$bad %||% "#C2410C", size = 5, symbol = "x-thin", line = list(width = 1.5, color = tok$bad %||% "#C2410C"))) }
      }
      mk <- function(x) list(type = "line", xref = "x", yref = "paper", x0 = x, x1 = x, y0 = 0, y1 = 1, line = list(color = FIDA_MARK, width = 3))
      lab <- function(x, t) list(x = x, y = 1, xref = "x", yref = "paper", yanchor = "bottom", xanchor = "center", text = t, showarrow = FALSE, font = list(color = FIDA_MARK, size = 11))
      lay <- list(xaxis = plot_ax(tok, "Time (min)"), yaxis = plot_ax(tok, "Fluorescence (a.u.)"), hovermode = "x unified", dragmode = "zoom",
                  shapes = list(mk(m[1]), mk(m[2])), annotations = list(lab(m[1], "Data start"), lab(m[2], "Data end")))
      pl <- do.call(plotly::layout, c(list(pl), plot_base(tok), lay))
      pl <- plotly::event_register(plotly::event_register(pl, "plotly_relayout"), "plotly_click")
      plotly::config(pl, displaylogo = FALSE, edits = list(shapePosition = TRUE),
                     modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # ---- Right: the stretch selected, the fit and the residuals ------------------------------------
    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); R <- rows(); x <- marks(); w <- lw(); resid <- isTRUE(input$resid)
      if (!length(R)) return(plot_empty(tok, no_runs()))
      if (!all(is.finite(x)) || x[2] <= x[1]) return(plot_empty(tok, "Data start must come before Data end."))
      cl <- run_cols(length(R), dark()); has_res <- resid && any(vapply(R, function(d) !is.null(d$res), TRUE))
      pl <- plotly::plot_ly(); shapes <- list()
      if (isTRUE(input$shade)) for (d in R) if (!is.null(d$rng))
        shapes[[length(shapes) + 1L]] <- list(type = "rect", xref = "x", yref = "paper", x0 = d$rng[1], x1 = d$rng[2], y0 = if (has_res) 0.3 else 0, y1 = 1,
                                              fillcolor = .cg_alpha(tok$ink3, 0.07), line = list(width = 0), layer = "below")
      for (i in seq_along(R)) {
        d <- R[[i]]; k <- d$t >= x[1] & d$t <= x[2]; nm <- run_name(d)
        pl <- plotly::add_trace(pl, x = d$t[k], y = d$y[k], type = "scatter", mode = "lines", name = nm,
          line = list(color = cl[i], width = if (is.null(d$fit)) w else max(0.6, w * 0.45)), hovertemplate = paste0("%{y:.4g}<extra>", htmltools::htmlEscape(nm), "</extra>"))
        if (isTRUE(input$spk) && !is.null(d$sp) && d$sp$n > 0) { ks <- k & d$sp$drop
          if (any(ks)) pl <- plotly::add_trace(pl, x = d$t[ks], y = d$y[ks], type = "scatter", mode = "markers", name = paste(nm, "spikes"), hoverinfo = "skip",
                                               marker = list(color = tok$bad %||% "#C2410C", size = 5, symbol = "x-thin", line = list(width = 1.5, color = tok$bad %||% "#C2410C"))) }
        if (!is.null(d$fit)) pl <- plotly::add_trace(pl, x = d$fit$t, y = d$fit$y, type = "scatter", mode = "lines", name = paste(nm, "fit"),
            line = list(color = cl[i], width = max(1.2, w * 1.5)), opacity = 0.75, hovertemplate = paste0("%{y:.4g}<extra>", htmltools::htmlEscape(nm), " fit</extra>"))
        if (has_res && !is.null(d$res)) pl <- plotly::add_trace(pl, x = d$res$t, y = d$res$r, type = "scatter", mode = "lines", name = paste(nm, "residuals"),
            yaxis = "y2", line = list(color = cl[i], width = max(0.6, w * 0.45)), hovertemplate = paste0("%{y:.3g}<extra>", htmltools::htmlEscape(nm), " residual</extra>"))
      }
      lay <- list(xaxis = plot_ax(tok, "Time (min)", range = x, anchor = if (has_res) "y2" else "y"), hovermode = "x unified", dragmode = "zoom", shapes = shapes)
      if (has_res) {
        lay$yaxis <- c(plot_ax(tok, "Fluorescence (a.u.)"), list(domain = c(0.3, 1), anchor = "free", position = 0))
        lay$yaxis2 <- c(plot_ax(tok, "Residual"), list(domain = c(0, 0.2), anchor = "x", zeroline = TRUE, zerolinecolor = tok$line_strong))
      } else lay$yaxis <- plot_ax(tok, "Fluorescence (a.u.)")
      pl <- do.call(plotly::layout, c(list(pl), plot_base(tok), lay))
      plotly::config(pl, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # ---- The table -------------------------------------------------------------------------------------
    # Each run's own numbers beyond the fit: spikes and signal to noise from its trace, and
    # its viscosity, the buffer's scaled by its residence time over the reference.
    qc <- function(f) {
      ft <- f$fit; sp <- st$spikes(f); s <- st$set(); cfg <- st$fitset(); ref <- s$trref %|NA|% FIDA$trref
      list(spikes = if (is.null(sp)) NA_integer_ else sp$n, snr = if (is.null(sp) || !fida_fit_ok(ft)) NA_real_ else fida_fit_height(ft) / sp$noise,
           visc = if (is.null(ft) || !is.finite(ft$tr)) NA_real_ else cfg$eta * 1000 * ft$tr / ref,
           share = if (is.null(ft) || !isTRUE(is.finite(ft$area2))) NA_real_ else ft$area / (ft$area + ft$area2))
    }
    output$dock_sub <- shiny::renderText({ g <- cur(); if (is.null(g)) "" else
      paste0("Each run of ", st$labels()[[g$id]], if (st$fitsrc() == "here") ", fitted here" else ", from the auto report", if (isTRUE(st$set()$vc)) "; Rh compensated for viscosity" else "") })
    output$table <- shiny::renderUI({
      g <- cur(); if (is.null(g)) return(shiny::div(class = "nv-note", "No sample selected."))
      F <- st$fitted(); R <- st$runs_of(g, F, FALSE); if (!length(R)) return(shiny::div(class = "nv-note", "No runs."))
      td <- shiny::tags$td; th <- shiny::tags$th; two <- any(vapply(R, function(f) isTRUE(is.finite(f$fit$rh2)), TRUE)); lim <- st$r2min()
      n4 <- function(v, d = 4) if (!isTRUE(is.finite(v))) "—" else sprintf(paste0("%.", d, "f"), v)
      shiny::tags$table(class = "gm-tbl fx-tbl", shiny::tags$thead(shiny::tags$tr(th("Use"), th("Run"), th(class = "n", "Rh (nm)"),
          if (two) th(class = "n", "Rh 2 (nm)"), if (two) th(class = "n", title = "Species 1's share of the area", "Share 1"),
          th(class = "n", "R²"), th(class = "n", "Area"), th(class = "n", "tR (min)"), th(class = "n", title = "The buffer's viscosity scaled by this run's residence time over the reference", "Viscosity (mPa s)"),
          th(class = "n", title = "Spikes away from the peak", "Spikes"), th(class = "n", title = "The fitted peak's height over the noise", "S/N"),
          th(class = "n", "Baseline"), th(class = "n", "Fitted over (min)"), th("Note"))),
        shiny::tags$tbody(lapply(R, function(f) {
          ft <- f$fit; q <- qc(f); nm <- if (is.finite(as.numeric(f$when))) format(f$when, "%d %b %H:%M") else f$file; bad <- st$poor(f)
          n2 <- c(if (!st$has_trace(f)) "Run not open: fit only", if (is.null(ft)) "No fit", if (bad) sprintf("R² below %s", fida_num(lim)),
                  if (isTRUE(ft$despiked)) "spikes left out of the fit")
          shiny::tags$tr(class = if (!isTRUE(f$use)) "na", title = f$file,
            td(shiny::tags$input(type = "checkbox", checked = if (isTRUE(f$use)) NA, `aria-label` = paste("Use", f$file), onchange = fida_js(ns, f$id, "use", "this.checked"))),
            td(nm),
            td(class = "n", if (is.null(ft)) "—" else n4(st$fit_rh(ft), 2)),
            if (two) td(class = "n", if (is.null(ft) || !is.finite(ft$rh2)) "—" else n4(fida_vc(ft$rh2, ft$tr, st$trref()), 2)),
            if (two) td(class = "n", if (is.finite(q$share)) sprintf("%.0f%%", 100 * q$share) else "—"),
            td(class = paste("n", if (bad) "bad"), if (is.null(ft)) "—" else n4(ft$r2)),
            td(class = "n", if (is.null(ft)) "—" else n4(ft$area)),
            td(class = "n", if (is.null(ft)) "—" else n4(ft$tr)),
            td(class = "n", n4(q$visc, 3)),
            td(class = paste("n", if (isTRUE(q$spikes > 0)) "note-w"), if (is.na(q$spikes)) "—" else q$spikes),
            td(class = "n", if (is.finite(q$snr)) format(round(q$snr), big.mark = ",") else "—"),
            td(class = "n", if (is.null(ft)) "—" else n4(ft$base)),
            td(class = "n", if (is.null(ft) || !all(is.finite(ft$fi))) "—" else sprintf("%s – %s", fida_num(round(ft$fi[1], 3)), fida_num(round(ft$fi[2], 3)))),
            td(class = "note-w", paste(n2, collapse = "; ")))
        })))
    })

    output$status <- shiny::renderUI({
      F <- st$fitted(); nt <- sum(vapply(F, st$has_trace, TRUE)); nf <- sum(vapply(F, st$has_fit, TRUE)); nb <- sum(vapply(F, function(f) isTRUE(f$use) && st$poor(f), TRUE))
      shiny::div(shiny::span(shiny::tags$i(class = "dot"), "Ready"), if (st$is_ex()) shiny::span("Example data"),
        shiny::span(if (length(st$groups())) sprintf("%d samples · %d runs", length(st$groups()), nt) else "No runs"),
        if (nf) shiny::span(sprintf("%d fits%s", nf, if (st$fitsrc() == "here") ", fitted here" else ", from the report")),
        if (nb) shiny::span(sprintf("%d below R² %s", nb, fida_num(st$r2min()))),
        if (isTRUE(st$set()$vc)) shiny::span("Viscosity compensated"),
        shiny::span("FIDA · Peak fitting"))
    })

    # ---- Out -------------------------------------------------------------------------------------------
    # Every run of every sample, with what its fit found.
    fits_df <- function() {
      F <- st$fitted(); G <- st$groups(); if (!length(G)) return(data.frame(Note = "No runs open"))
      lab <- st$labels(); I <- st$info(); lim <- st$r2min()
      out <- do.call(rbind, lapply(unname(G), function(g) {
        R <- st$runs_of(g, F, FALSE); i <- I[[g$id]]
        do.call(rbind, lapply(R, function(f) { ft <- f$fit; q <- qc(f); nf <- is.null(ft)
          data.frame(Sample = lab[[g$id]], Concentration = if (is.finite(i$conc)) i$conc else NA, Unit = i$unit,
            Run = f$file, Time = if (is.finite(as.numeric(f$when))) format(f$when, "%Y-%m-%d %H:%M") else "", Used = isTRUE(f$use),
            Rh_nm = if (nf) NA else signif(st$fit_rh(ft), 5), Rh2_nm = if (nf || !is.finite(ft$rh2)) NA else signif(fida_vc(ft$rh2, ft$tr, st$trref()), 5),
            Species1_area_share = if (is.finite(q$share)) signif(q$share, 4) else NA, Rh_uncompensated_nm = if (nf) NA else signif(ft$rh, 5),
            R2 = if (nf) NA else signif(ft$r2, 6), Below_R2_limit = !nf && isTRUE(ft$r2 < lim), Area = if (nf) NA else signif(ft$area, 6),
            Residence_time_min = if (nf) NA else signif(ft$tr, 6), Viscosity_mPa_s = if (is.finite(q$visc)) signif(q$visc, 4) else NA,
            Spikes = q$spikes, Signal_to_noise = if (is.finite(q$snr)) round(q$snr) else NA, Spikes_left_out = isTRUE(ft$despiked),
            Baseline = if (nf) NA else signif(ft$base, 6),
            Data_start_min = if (nf) NA else signif(ft$mk[1], 5), Data_end_min = if (nf) NA else signif(ft$mk[2], 5),
            Fitted_from_min = if (nf) NA else signif(ft$fi[1], 5), Fitted_to_min = if (nf) NA else signif(ft$fi[2], 5),
            Model = if (nf) "" else ft$model %||% "", Source = if (nf) "" else ft$report %||% "",
            stringsAsFactors = FALSE, check.names = FALSE) }))
      }))
      s <- st$set(); cfg <- st$fitset()
      out$Capillary_um <- cfg$diam; out$Temperature_C <- cfg$temp; out$Viscosity_Pa_s <- cfg$eta
      out$Viscosity_compensated <- isTRUE(s$vc); out$Reference_tR_min <- if (isTRUE(s$vc)) st$trref() else NA
      out
    }
    dl <- function() shiny::downloadHandler(filename = function() ts_filename("FIDA_fits", "csv"), content = function(file) utils::write.csv(fits_df(), file, row.names = FALSE, na = ""))
    output$dl_fits <- dl(); output$dl_csv <- dl()

    # ---- The runs of this sample as a publication table ------------------------------------------
    # Essential is the size and how well the peak fitted; full detail adds everything the
    # dock shows.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      g <- cur(); if (is.null(g)) return(NULL)
      F <- st$fitted(); R <- st$runs_of(g, F, FALSE); if (!length(R)) return(NULL)
      full <- identical(style, "full"); lim <- st$r2min()
      two <- any(vapply(R, function(f) isTRUE(is.finite(f$fit$rh2)), TRUE))
      nm <- function(f) if (is.finite(as.numeric(f$when))) format(f$when, "%d %b %H:%M") else f$file
      d <- do.call(rbind, lapply(R, function(f) { ft <- f$fit; q <- qc(f); nf <- is.null(ft)
        data.frame(Run = nm(f), Used = isTRUE(f$use),
          Rh = if (nf) NA_real_ else st$fit_rh(ft),
          Rh2 = if (nf || !is.finite(ft$rh2)) NA_real_ else fida_vc(ft$rh2, ft$tr, st$trref()),
          Share = if (is.finite(q$share)) 100 * q$share else NA_real_,
          R2 = if (nf) NA_real_ else ft$r2, Area = if (nf) NA_real_ else ft$area,
          tR = if (nf) NA_real_ else ft$tr, Visc = q$visc, Spikes = q$spikes,
          SN = if (is.finite(q$snr)) round(q$snr) else NA_real_, Base = if (nf) NA_real_ else ft$base,
          Window = if (nf || !all(is.finite(ft$fi))) "" else sprintf("%s–%s", fida_num(round(ft$fi[1], 3)), fida_num(round(ft$fi[2], 3))),
          Note = paste(c(if (!st$has_trace(f)) "fit only, run not open", if (nf) "no fit",
                         if (st$poor(f)) sprintf("R² below %s", fida_num(lim)),
                         if (isTRUE(ft$despiked)) "spikes left out"), collapse = "; "),
          stringsAsFactors = FALSE) }))
      if (!full && any(d$Used)) d <- d[d$Used, , drop = FALSE]
      if (!nrow(d)) return(NULL)
      cols <- if (full) c(Run = "Run", Used = "Used", Rh = "Rₕ (nm)",
                          if (two) c(Rh2 = "Rₕ 2 (nm)", Share = "Share 1 (%)"),
                          R2 = "R²", Area = "Area", tR = "tR (min)", Visc = "Viscosity (mPa s)",
                          Spikes = "Spikes", SN = "S/N", Base = "Baseline", Window = "Fitted over (min)", Note = "Note")
              else c(Run = "Run", Rh = "Rₕ (nm)", if (two) c(Rh2 = "Rₕ 2 (nm)", Share = "Share 1 (%)"), R2 = "R²")
      cg_tbl_from_df(d, cols = cols)
    }
    cg_table_wire(input, output, session, tbl_spec, "FIDA_fits", "Export the runs as a table")

    shiny::reactive(list(fits = fits_df(), marks = marks()))
  })
}
