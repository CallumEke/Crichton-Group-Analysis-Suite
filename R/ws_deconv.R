################################################################################
#  ws_deconv.R  --  Peak deconvolution workspace (Dec 2026 redesign)
################################################################################
#
#  Splits CPM melts into their separate melts: how many, the Tm of each, and
#  how the signal is shared. The fitting is in R/melt_fit.R (read its header for
#  the method and what it was tested on). Replaces mod_cpm_deconv.R.
#
#    Navigator    runs and their samples; tick = fitted
#    Plot         one sample with its melts, or every sample at a glance
#    Tables       Melts (one row per melt) and Repeats (mean of the same
#                 condition across runs)
#    Properties   the selected sample, the fit, what is shown
#
#  Files, sample names and the sample list are shared with the other CPM
#  workspaces: R/cpm_runs.R.
#
#  Each run needs a protein-only standard: it gives the Tm shifts and the total
#  signal to compare with. It does not set where the unbound melt is in a +ligand
#  sample, because that melt usually sits a little away from the standard.
#
#  Shares are shares of melt signal, not of protein (see melt_fit.R).
#
################################################################################

# ---- Words and names for a fit --------------------------------------------------------
DCV_VERDICT <- c(one = "One melt", broad = "Broad", two = "Two melts", three = "Three melts", set = "Set by you")

# The melts of one fit, with names and colours, for tables and plots. `Tu`: where
# the unbound melt is; a ligand sample's lone melt well above it has shifted.
.dcv_melts <- function(f, lim, role, Tu = NA_real_) {
  n <- nrow(lim); np <- n - isTRUE(f$lig); kind <- rep("main", n)
  if (np > 1) kind[seq_len(np)] <- if (role == "sample") ifelse(seq_len(np) %in% f$ub, "unbound", "shifted") else "part"
  if (np == 1 && role == "sample" && is.finite(Tu) && f$verdict != "broad" && lim$Tm[1] > Tu + 5) kind[1] <- "shifted"
  if (isTRUE(f$lig)) kind[n] <- "ligand"
  nm <- unname(c(main = "Main", unbound = "Unbound", shifted = "Shifted", part = "Melt", ligand = "Ligand alone")[kind])
  for (k in c("shifted", "part")) { i <- which(kind == k); if (length(i) > 1) nm[i] <- paste(nm[i], seq_along(i)) }
  # Unbound (and a lone melt) take the first colour, the ligand always the fourth.
  slot <- integer(n); slot[kind == "ligand"] <- 4L; i <- which(kind != "ligand")
  slot[i] <- (if ("shifted" %in% kind && !"unbound" %in% kind) 1L else 0L) + seq_along(i)
  cbind(lim, kind = kind, label = nm, slot = pmin(slot, 5L), stringsAsFactors = FALSE)
}
# Share of the protein's signal that has moved off the unbound melt; NA when it can't be told.
.dcv_shifted <- function(m, f, Tu) {
  p <- m[m$kind != "ligand", , drop = FALSE]
  if (f$verdict == "broad") return(NA_real_)
  if (nrow(p) == 1) return(if (p$Tm > Tu + 5) 1 else if (p$Tm < Tu + 2.5) 0 else NA_real_)
  if ("unbound" %in% p$kind) 1 - p$share[p$kind == "unbound"] else if (min(p$Tm) > Tu + 2.5) 1 else NA_real_
}
.dcv_verdict_text <- function(f, m) {
  p <- m[m$kind != "ligand", , drop = FALSE]; gap <- if (nrow(p) > 1) diff(p$Tm)
  switch(f$verdict,
    one = sprintf("One melt at %.1f °C. A second one holding about 5%% of the signal or less would not show.", p$Tm[1]),
    broad = sprintf("One broad melt at %.1f °C, or two less than about %.0f °C apart. The fit can't tell which, so one is shown. Set Melts to 2 to split it.",
                    p$Tm[1], MELT$min_gap * MELT$width),
    two = sprintf("%.1f °C apart.%s", gap[1], if (max(p$share_hi - p$share_lo) > 0.5) sprintf(" The split is loose: the %s share could be anywhere from %.0f to %.0f%%.", tolower(p$label[2]), 100 * p$share_lo[2], 100 * p$share_hi[2]) else ""),
    three = sprintf("%.1f and %.1f °C apart.", gap[1], gap[2]),
    set = sprintf("%s, as you set.%s", c("One melt", "Two melts", "Three melts")[f$n],
      if (length(gap) && min(gap) < 0.75 * mean(p$width)) " They are too close for the fit to tell apart on its own, so the split rests on the expected widths." else ""))
}


# ==== UI ===========================================================================
deconv_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  sw <- function(input_id, choices, label) cpm_switch(ns, input_id, choices, label)

  nav <- cpm_nav_ui(ns, "Ticked samples are fitted. Open the repeats of an experiment together to average them.")

  toolbar <- shiny::tagList(
    sw("view", c("One sample" = "one", "All samples" = "all"), "View"),
    shiny::span(class = "hint", shiny::textOutput(ns("plot_hint"), inline = TRUE)),
    shiny::div(class = "r",
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
      shiny::downloadButton(ns("dl_curves"), "Curves CSV", class = "cg-btn"))
  )

  props <- shiny::tagList(
    pp_group("Selected sample", shiny::uiOutput(ns("sample_editor"))),
    pp_group("Fit",
      pp_fld("Unbound melt near (°C)", shiny::numericInput(ns("tu"), NULL, MELT$Tu, min = 30, max = 80, step = 0.5)),
      shiny::div(class = "hint", shiny::textOutput(ns("tu_note"), inline = TRUE)),
      pp_fld("Fitted range (°C)", .akta_range_inputs(ns("t_lo"), ns("t_hi"), "auto", MELT$hi, "Temperature")),
      shiny::div(class = "hint", "Automatic starts at the dip before the melt, and leaves out a signal that is still climbing at the hot end."),
      pp_fld("Look for up to", shiny::selectInput(ns("most"), NULL, c("1 melt" = 1, "2 melts" = 2, "3 melts" = 3), selected = 3, width = "110px", selectize = FALSE))),
    pp_group("Show",
      shiny::checkboxInput(ns("show_lab"), "Tm and share on the melts", TRUE),
      shiny::checkboxInput(ns("show_std"), "The standard's trace", TRUE),
      shiny::checkboxInput(ns("show_fit"), "Fitted line", TRUE),
      shiny::checkboxInput(ns("show_res"), "Misfit strip below", TRUE),
      pp_fld("Title", shiny::textInput(ns("title"), NULL, "", placeholder = "none", width = "150px")),
      shiny::div(class = "hint", "Exported figures show the same as the screen.")),
    pp_group("About the numbers", open = FALSE,
      shiny::div(class = "hint", style = "display:grid;gap:.45rem",
        shiny::span("Share of melt signal is each melt's part of the rise in dye signal. It isn't the amount of protein: ligand can move between molecules during the melt, and states can differ in signal."),
        shiny::span("Ranges hold the true share about 9 times in 10. That was checked on mixtures of known make-up, built from the lab's own UCP1 melts."),
        shiny::span("Typical error of a share: 3–4 points when the melts are 12 °C or more apart, 6 at 9 °C, 8 at 7 °C and 13 at 5 °C.")))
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
      sw("tab", c("Melts" = "melts", "Repeats" = "reps"), "Table"),
      shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"),
      cg_table_button(ns)),
    dock = shiny::tagList(
      shiny::conditionalPanel("input.tab != 'reps'", ns = ns, reactable::reactableOutput(ns("melt_tbl"))),
      shiny::conditionalPanel("input.tab == 'reps'", ns = ns, style = "display:none", reactable::reactableOutput(ns("rep_tbl")))),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server ===========================================================================
deconv_ws_server <- function(id, dark = shiny::reactive(FALSE), share = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    store <- cpm_store(input, session, "deconv", "Peak deconvolution", extra = list(n = "auto"), share = share,
      example = function() { p <- cpm_example_path("cpm_deconv_example.csv"); if (!is.null(p)) list(list(path = p, name = "WT.csv")) },
      check = function(run) tryCatch({ melt_grid(run$T); NULL }, error = conditionMessage))
    runs <- store$runs; smp <- store$smp; sel <- store$sel; active <- store$active
    memo <- new.env(parent = emptyenv())   # fits already done

    shiny::observeEvent(input$clear, {
      shiny::updateNumericInput(session, "tu", value = MELT$Tu)
      for (i in c("t_lo", "t_hi")) shiny::updateNumericInput(session, i, value = "")
      shiny::updateSelectInput(session, "most", selected = 3); shiny::updateTextInput(session, "title", value = "")
      for (i in c("show_lab", "show_std", "show_fit", "show_res")) shiny::updateCheckboxInput(session, i, value = TRUE)
      store$load_example()
    }, ignoreInit = TRUE)
    start <- shiny::observe({ start$destroy(); tryCatch(store$load_example(), error = function(e)
      message("[Deconvolution] example load failed: ", conditionMessage(e))) })

    # ---- Settings ------------------------------------------------------------------------
    num <- cpm_num
    settings <- shiny::debounce(shiny::reactive({
      cfg <- MELT; tu <- if (is.null(input$tu)) MELT$Tu else num(input$tu); lo <- num(input$t_lo); hi <- num(input$t_hi); note <- NULL
      if (is.finite(tu)) cfg$Tu <- tu else { cfg$Tu <- 54; cfg$Tu_sd <- 8 }       # blank: no expected position
      if (is.finite(lo)) { cfg$lo <- lo; cfg["dip"] <- list(NULL) }             # blank: each trace starts at its dip
      if (is.finite(hi)) cfg$hi <- hi
      if (cfg$hi - cfg$lo < 15) { note <- "The range needs to span at least 15 °C, so the automatic one is used."; cfg$lo <- MELT$lo; cfg$hi <- MELT$hi; cfg$dip <- MELT$dip }
      list(cfg = cfg, most = as.integer(input$most %||% 3), free = !is.finite(tu), note = note)
    }), 600)

    # ---- Fits ------------------------------------------------------------------------------
    fits <- shiny::reactive({
      S <- active(); R <- runs(); st <- settings(); if (!length(S)) return(list())
      cfg <- st$cfg; ck <- paste(cfg$lo, cfg$hi, length(cfg$dip), st$most, cfg$Tu, cfg$Tu_sd)
      # Each fit is kept, so a change to one sample doesn't refit the others. The
      # progress bar appears only when something has to be fitted.
      bar <- NULL; done <- 0; on.exit(if (!is.null(bar)) bar$close(), add = TRUE)
      recall <- function(key, make) {
        if (!is.null(v <- memo[[key]])) return(v$v)
        if (is.null(bar)) bar <<- tryCatch({ b <- shiny::Progress$new(session, min = 0, max = 1); b$set(0, "Fitting the melts…"); b }, error = function(e) NULL)
        done <<- done + 1; if (!is.null(bar)) bar$set(min(0.95, done / (3 * length(S))))
        v <- make(); if (length(ls(memo)) > 4000) rm(list = ls(memo), envir = memo)
        memo[[key]] <- list(v = v); v
      }
      item <- function(s) list(id = s$id, g = R[[s$run]]$g, y = R[[s$run]]$Y[, s$col], n = s$n)
      out <- list(); alone <- list()
      # Ligands measured on their own: their melt is looked for in that ligand's samples.
      for (s in Filter(function(s) s$role == "lig", S)) {
        i <- item(s); wide <- utils::modifyList(cfg, list(Tu_sd = 8))
        f <- recall(paste("L", s$id, ck, s$n), function() tryCatch(melt_sample(i$g, i$y, if (s$n == "auto") 1 else s$n, st$most, wide), error = function(e) NULL))
        if (is.null(f)) next
        if (s$n == "auto") f$verdict <- "one"
        b <- which.max(f$a); out[[s$id]] <- list(f = f, Tu = NA_real_, clear = 0L)
        alone[[length(alone) + 1]] <- list(run = s$run, name = cpm_ligand(s$name), size = f$a[b], v = c(f$Q[b, 1] + 1, f$Q[b, 2]))
      }
      own <- function(s) {                                   # measured alone in the same run, or else in another
        if (s$role == "std") return(NULL)
        hit <- Filter(function(a) nzchar(a$name) && grepl(a$name, s$cond, fixed = TRUE), alone); if (!length(hit)) return(NULL)
        same <- Filter(function(a) a$run == s$run, hit); if (length(same)) hit <- same
        hit[[which.max(vapply(hit, `[[`, 0, "size"))]]$v
      }
      P <- Filter(function(s) s$role != "lig", S)
      for (G in split(P, factor(vapply(P, `[[`, "", "prot")))) {
        z <- melt_group(lapply(G, function(s) c(item(s), list(lig = own(s)))), st$most, cfg, fit = function(i, Tu, sd)
          recall(paste("F", i$id, ck, i$n, sprintf("%.3f %.2f", Tu, sd), paste(format(i$lig, digits = 5), collapse = ",")),
                 function() melt_sample(i$g, i$y, i$n, st$most, cfg, Tu, sd, i$lig)))
        for (j in seq_along(G)) if (!is.null(z$fits[[j]])) out[[G[[j]]$id]] <- list(f = z$fits[[j]], Tu = z$Tu, clear = z$clear)
      }
      for (id in names(out)) {
        s <- S[[id]]; i <- item(s); f <- out[[id]]$f
        lim <- recall(paste("R", id, ck, paste(signif(c(f$Q, f$mu[, 1], f$sd[, 1]), 6), collapse = " ")),
                      function() melt_limits(f, melt_range(i$g, i$y, f, cfg), cfg))
        out[[id]]$m <- .dcv_melts(f, lim, s$role, out[[id]]$Tu)
      }
      out
    })

    # ---- Numbers for the tables ----------------------------------------------------------------
    # The protein-only standards of a sample: same run, same protein.
    std_of <- function(s, S, F) Filter(function(x) x$role == "std" && x$run == s$run && x$prot == s$prot && !is.null(F[[x$id]]), S)
    results <- shiny::reactive({
      S <- active(); F <- fits(); R <- runs(); cfg <- settings()$cfg; if (!length(F)) return(NULL)
      size <- function(z) sum(z$m$size[z$m$kind != "ligand"])
      main <- function(z) { m <- z$m[z$m$kind != "ligand", , drop = FALSE]; m$Tm[which.max(m$size)] }
      avg <- function(st, f) if (length(st)) mean(vapply(st, function(x) f(F[[x$id]]), 0)) else NA_real_
      do.call(rbind, lapply(Filter(function(s) !is.null(F[[s$id]]), S), function(s) {
        z <- F[[s$id]]; m <- z$m; st <- std_of(s, S, F); lig <- s$role == "lig"; std <- s$role == "std"
        t0 <- avg(st, main); a0 <- avg(st, size); mis <- z$f$rms / z$f$h; p <- m[m$kind != "ligand", , drop = FALSE]
        note <- c(if (nzchar(s$flag)) s$flag, if (mis > 0.06) sprintf("Poor fit (misfit %.0f%% of the peak)", 100 * mis),
                  if (any(m$Tm > z$f$hi - 3 | m$Tm < z$f$lo + 3)) "A melt is at the edge of the fitted range",
                  if (z$f$hi < cfg$hi) sprintf("Rise above %.0f °C left out", z$f$hi),
                  if (!lig && nrow(p) > 1 && max(p$share_hi - p$share_lo, na.rm = TRUE) > 0.5) "The split is loose",
                  if (!lig && !std && !length(st)) "No standard for this protein in the run")
        data.frame(id = s$id, run = R[[s$run]]$name, name = s$name, prot = if (lig) "" else s$prot, cond = s$cond, role = s$role,
          verdict = z$f$verdict, n = z$f$n, melt = m$label, kind = m$kind, slot = m$slot, Tm = m$Tm, Tm_lo = m$Tm_lo, Tm_hi = m$Tm_hi,
          dTm = if (lig || std) NA_real_ else ifelse(m$kind == "ligand", NA_real_, m$Tm - t0),
          share = if (lig) NA_real_ else m$share, share_lo = m$share_lo, share_hi = m$share_hi, width = m$width, size = m$size,
          rel = if (lig || std) NA_real_ else size(z) / a0, shifted = if (lig || std) NA_real_ else .dcv_shifted(m, z$f, z$Tu),
          misfit = mis, from = z$f$lo, to = z$f$hi, note = paste(note, collapse = "; "), first = seq_len(nrow(m)) == 1, stringsAsFactors = FALSE)
      }))
    })
    # Samples with the same protein and condition, averaged.
    repeats <- shiny::reactive({
      r <- results(); if (is.null(r)) return(NULL)
      r <- r[r$role != "lig", , drop = FALSE]; if (!nrow(r)) return(NULL)
      one <- do.call(rbind, lapply(split(r, factor(r$id, unique(r$id))), function(q) {
        p <- q[q$kind != "ligand", , drop = FALSE]; ub <- p$Tm[p$kind == "unbound"]; up <- p[p$kind != "unbound", , drop = FALSE]
        data.frame(prot = q$prot[1], cond = q$cond[1], role = q$role[1], broad = q$verdict[1] == "broad", shifted = q$shifted[1],
                   lower = if (length(ub)) ub[1] else NA_real_, upper = up$Tm[which.max(up$size)], rel = q$rel[1], stringsAsFactors = FALSE)
      }))
      ms <- function(v) { v <- v[is.finite(v)]; c(if (length(v)) mean(v) else NA_real_, if (length(v) > 1) stats::sd(v) else NA_real_) }
      k <- paste(one$prot, one$cond, sep = "\r")
      do.call(rbind, lapply(split(one, factor(k, unique(k))), function(q) {
        s <- ms(q$shifted); l <- ms(q$lower); u <- ms(q$upper); e <- ms(q$rel); std <- q$role[1] == "std"; off <- sum(is.na(q$shifted))
        data.frame(prot = q$prot[1], cond = q$cond[1], role = q$role[1], n = nrow(q), shifted = s[1], shifted_sd = s[2], used = nrow(q) - off,
          each = if (std) "" else paste(ifelse(is.na(q$shifted), "–", sprintf("%.0f", 100 * q$shifted)), collapse = ", "),
          lower = l[1], lower_sd = l[2], upper = u[1], upper_sd = u[2], rel = e[1], rel_sd = e[2],
          note = if (!std && off) sprintf("%d of %d left out of the share: %s", off, nrow(q), if (any(q$broad)) "broad melt" else "can't tell shifted from unbound") else "",
          row.names = NULL, stringsAsFactors = FALSE)
      }))
    })

    # ---- Navigator ----------------------------------------------------------------------------
    output$n_runs <- shiny::renderText(length(runs()))
    output$sample_list <- shiny::renderUI({
      F <- fits()
      cpm_nav_list(ns, runs(), smp(), sel(), function(s) {
        z <- F[[s$id]]
        if (is.null(z)) "no fit" else if (s$role == "std") "standard" else if (s$role == "lig") "ligand only"
        else if (z$f$verdict == "broad") "broad" else sprintf("%d melt%s", z$f$n, if (z$f$n > 1) "s" else "")
      })
    })
    output$other_runs <- shiny::renderUI(cpm_other_runs(ns, store$others()))

    # ---- Selected sample ------------------------------------------------------------------------
    output$sample_editor <- shiny::renderUI({
      s <- smp()[[sel() %||% ""]]
      if (is.null(s)) return(shiny::div(class = "hint", "Select a sample in the navigator or the table."))
      shiny::tagList(
        pp_fld("Name", cpm_box(ns, s, "name", "Sample name")),
        pp_fld("Melts", cpm_pick(ns, s, "n", "Number of melts", list("Automatic" = "auto", "1" = "1", "2" = "2", "3" = "3"))),
        pp_fld("This is", cpm_pick(ns, s, "role", "What the sample is", CPM_ROLES)),
        if (s$role != "lig") cpm_protein_field(ns, s),
        if (s$role == "sample") pp_fld("Condition", cpm_box(ns, s, "cond", "Condition")),
        shiny::div(class = "hint", switch(s$role,
          std = "Protein on its own. Samples of the same protein in this run are compared with it.",
          lig = "Its melt is fitted as a separate part in this ligand's samples and kept out of the protein's shares.",
          "Samples with the same protein and condition are averaged under Repeats.")),
        cpm_flag_note(s))
    })
    store$edits(function(x, field, v) if (field == "n" && v %in% c("auto", "1", "2", "3")) { x$n <- v; x })

    # ---- One sample ---------------------------------------------------------------------------------
    shown <- shiny::reactive({                     # everything the plot and the figure draw for the selected sample
      s <- smp()[[sel() %||% ""]]; if (is.null(s)) return(NULL)
      r <- runs()[[s$run]]; if (is.null(r)) return(NULL)
      F <- fits(); z <- if (s$on) F[[s$id]]; st <- if (s$role == "sample") std_of(s, active(), F); cfg <- settings()$cfg; if (!is.null(z)) { cfg$lo <- z$f$lo; cfg$hi <- z$f$hi }
      d <- list(s = s, run = r$name, T = r$g$T, y = r$Y[, s$col], z = z, cfg = cfg,
                std = if (length(st)) r$Y[, st[[1]]$col], std_name = if (length(st)) st[[1]]$name)
      if (!is.null(z)) {
        p <- melt_parts(r$g, z$f, cfg); d$base <- p$base; d$parts <- p$melts; d$sum <- p$base + rowSums(p$melts); d$k <- r$g$T >= cfg$lo & r$g$T <= cfg$hi
      }
      d
    })
    output$verdict <- shiny::renderUI({
      d <- shown(); if (is.null(d)) return(NULL)
      if (is.null(d$z)) return(shiny::tagList(shiny::tags$b(d$s$name), shiny::span(
        if (d$s$on) "This trace couldn't be fitted." else paste0(if (nzchar(d$s$flag)) paste0(d$s$flag, ". "), "Tick the sample to fit it."))))
      f <- d$z$f; cut <- if (f$hi < settings()$cfg$hi) sprintf("The signal is still climbing at the hot end, so only %.0f–%.0f °C is fitted.", d$cfg$lo, f$hi)
      shiny::tagList(shiny::tags$b(d$s$name), shiny::span(class = paste("dcv-tag", f$verdict), DCV_VERDICT[[f$verdict]]), shiny::span(.dcv_verdict_text(f, d$z$m)), if (!is.null(cut)) shiny::span(cut))
    })
    output$plot_hint <- shiny::renderText(if (identical(input$view, "all")) "Click a sample to open it" else "Hover for values · drag to zoom · double-click to reset")

    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); d <- shown()
      base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2), margin = list(l = 64, r = 20, t = 24, b = 46))
      if (is.null(d)) return(do.call(plotly::layout, c(list(plotly::plot_ly(type = "scatter", mode = "lines")), base, list(
        xaxis = list(visible = FALSE), yaxis = list(visible = FALSE), annotations = list(list(text = "No run open. Use Open… or Load example in the navigator.",
          showarrow = FALSE, x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      fit <- !is.null(d$z); res <- fit && isTRUE(input$show_res); v <- .dcv_view(d); ann <- list(); pl <- plotly::plot_ly()
      line <- function(pl, x, y, name, col, w = 1.6, dash = "solid", hover = TRUE, legend = TRUE) plotly::add_trace(pl, x = x, y = y, type = "scatter", mode = "lines", name = name,
        line = list(color = col, width = w, dash = dash), showlegend = legend, hoverinfo = if (hover) "y" else "skip", hovertemplate = if (hover) paste0("%{y:.3f}<extra>", htmltools::htmlEscape(name), "</extra>"))
      if (isTRUE(input$show_std) && !is.null(d$std)) pl <- line(pl, d$T, d$std, d$std_name, tok$ink3, 1.4, "dash")
      if (fit) {
        fine <- .dcv_fine(d); m <- d$z$m
        for (i in seq_len(nrow(m))) {
          col <- tok$data[m$slot[i]]
          pl <- plotly::add_trace(pl, x = c(fine$x, rev(fine$x)), y = c(fine$base + fine$parts[, i], rev(fine$base)), type = "scatter", mode = "lines",
            fill = "toself", fillcolor = .cg_alpha(col, 0.22), line = list(color = col, width = 1.2), name = m$label[i], hoverinfo = "skip")
        }
        pl <- line(pl, fine$x, fine$base, "Baseline", tok$ink3, 1, "dot", FALSE, FALSE)
        if (isTRUE(input$show_fit)) pl <- line(pl, fine$x, fine$sum, "Fit", tok$accent, 2, hover = FALSE)
        if (isTRUE(input$show_lab)) for (a in .dcv_labels(d, fine)) ann[[length(ann) + 1]] <- list(x = a$x, y = a$y, xref = "x", yref = "y",
          text = paste0("<b>", a$l1, "</b>", if (nzchar(a$l2)) paste0("<br>", a$l2)), showarrow = TRUE, arrowhead = 0, arrowwidth = 1, arrowcolor = tok$line_strong, ax = 0, ay = -30,
          font = list(size = 12, color = tok$ink), bgcolor = .cg_alpha(tok$surface, 0.88), bordercolor = tok$data[a$slot], borderwidth = 1, borderpad = 3)
      }
      pl <- plotly::add_trace(pl, x = d$T, y = d$y, type = "scatter", mode = "lines+markers", name = "Measured", marker = list(size = 5, color = tok$ink),
        line = list(color = .cg_alpha(tok$ink, 0.3), width = 1), hovertemplate = "%{y:.3f}<extra>Measured</extra>")
      if (res) pl <- plotly::add_trace(pl, x = d$T[d$k], y = (d$y - d$sum)[d$k], type = "scatter", mode = "lines+markers", yaxis = "y2", name = "Misfit", showlegend = FALSE,
        line = list(color = tok$ink3, width = 1.2), marker = list(size = 3.5, color = tok$ink3), hovertemplate = "%{y:.3f}<extra>Misfit</extra>")
      ax <- function(title, extra = list()) c(list(title = list(text = title, font = list(color = tok$ink2, size = 12)), gridcolor = tok$line, linecolor = tok$line_strong,
        zeroline = FALSE, showline = TRUE, ticks = "outside", tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11)), extra)
      ttl <- trimws(input$title %||% "")
      off <- if (fit) Filter(function(s) s[2] > s[1], list(c(v$x[1], d$cfg$lo), c(d$cfg$hi, v$x[2])))        # outside the fitted range
      lay <- list(
        xaxis = ax("Temperature (°C)", list(range = v$x, anchor = if (res) "y2" else "y")), yaxis = ax("dF/dT", list(range = v$y, domain = c(if (res) 0.25 else 0, 1))),
        annotations = ann, shapes = lapply(off, function(s) list(type = "rect", x0 = s[1], x1 = s[2], y0 = 0, y1 = 1, xref = "x", yref = "paper", layer = "below",
                                                                  line = list(width = 0), fillcolor = .cg_alpha(tok$ink3, 0.09))),
        hovermode = "x unified", showlegend = TRUE,
        legend = list(x = 0.995, y = 0.995, xanchor = "right", yanchor = "top", bgcolor = .cg_alpha(tok$surface, 0.9), bordercolor = tok$line, borderwidth = 1, font = list(size = 11, color = tok$ink2)),
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))
      if (res) lay$yaxis2 <- ax("Misfit", list(range = v$r, domain = c(0, 0.16), tickvals = v$tick, zeroline = TRUE, zerolinecolor = tok$line_strong))
      if (nzchar(ttl)) lay$title <- list(text = htmltools::htmlEscape(ttl), font = list(size = 14, color = tok$ink))
      pl <- do.call(plotly::layout, c(list(pl), base, lay))
      plotly::config(pl, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
    })

    # ---- All samples ------------------------------------------------------------------------------------
    grid_data <- shiny::reactive({
      S <- active(); R <- runs(); F <- fits(); cfg <- settings()$cfg; many <- length(R) > 1
      lapply(unname(Filter(function(s) !is.null(F[[s$id]]), S)), function(s) {
        r <- R[[s$run]]; z <- F[[s$id]]; cfg$lo <- z$f$lo; cfg$hi <- z$f$hi; p <- melt_parts(r$g, z$f, cfg)
        list(id = s$id, title = s$name, sub = if (many) r$name else "", T = r$g$T, y = r$Y[, s$col], base = p$base, parts = p$melts, sum = p$base + rowSums(p$melts),
             k = r$g$T >= cfg$lo & r$g$T <= cfg$hi, z = z, cfg = cfg)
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
      g <- grid_data(); shiny::validate(shiny::need(length(g) > 0, "Tick samples in the navigator to fit them."))
      .dcv_grid_figure(g, cg_tokens(dark()), grid_cols(), 10, isTRUE(input$show_lab))
    }, bg = "transparent", res = 96)
    shiny::observeEvent(input$grid_click, {
      k <- input$grid_click$panelvar1; if (is.null(k) || !k %in% names(smp())) return()
      sel(k); shinyjs::runjs(sprintf("document.querySelector('#%s button').click()", ns("view_sw")))
    })

    # ---- Tables --------------------------------------------------------------------------------------------
    look <- cpm_table_theme()
    pm <- function(v, s, d) ifelse(is.finite(v), ifelse(is.finite(s), sprintf("%.*f ± %.*f", d, v, d, s), sprintf("%.*f", d, v)), "—")
    rng <- function(a, b, d) ifelse(is.finite(a) & is.finite(b), sprintf("%.*f–%.*f", d, a, d, b), "—")
    right <- function(name, w, ...) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num", ...)
    note_col <- reactable::colDef(name = "Note", minWidth = 150, cell = function(v) if (!nzchar(v)) "" else
      shiny::span(class = if (grepl("ceiling|Poor|edge|loose", v)) "note-w" else "note-m", title = v, v))
    output$dock_sub <- shiny::renderText({
      r <- results(); if (is.null(r)) return("")
      if (identical(input$tab, "reps")) return("Mean ± SD of samples with the same protein and condition · Shifted = signal that has moved off the unbound melt")
      n <- length(unique(r$id)); sprintf("%d sample%s%s · ranges hold the true value about 9 times in 10", n, if (n == 1) "" else "s", if (length(runs()) > 1) sprintf(" from %d runs", length(runs())) else "")
    })
    output$melt_tbl <- reactable::renderReactable({
      r <- results(); tok <- cg_tokens(dark()); many <- length(runs()) > 1
      df <- if (is.null(r)) data.frame(name = character(0), run = character(0), verdict = character(0), melt = character(0), Tm = numeric(0), Tm_r = character(0), dTm = numeric(0),
                                       share = numeric(0), share_r = character(0), width = numeric(0), rel = numeric(0), note = character(0))
        else data.frame(name = ifelse(r$first, r$name, ""), run = ifelse(r$first, r$run, ""), verdict = ifelse(r$first, DCV_VERDICT[r$verdict], ""), melt = r$melt,
                        Tm = r$Tm, Tm_r = rng(r$Tm_lo, r$Tm_hi, 1), dTm = r$dTm, share = 100 * r$share, share_r = rng(100 * r$share_lo, 100 * r$share_hi, 0),
                        width = r$width, rel = ifelse(r$first, r$rel, NA), note = ifelse(r$first, r$note, ""), stringsAsFactors = FALSE)
      reactable::reactable(df, selection = "single", onClick = "select", defaultSelected = { i <- match(shiny::isolate(sel()) %||% "", r$id); if (is.na(i)) NULL else i },
        compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = look, language = reactable::reactableLang(noData = "No samples fitted"),
        rowStyle = reactable::JS("function(row){ if (!row) return {}; var s = {}; if (row.selected) s.background = 'var(--cg-accent-soft)'; if (row.index > 0 && row.values.name !== '') s.borderTop = '1px solid var(--cg-line-strong)'; return s; }"),
        columns = list(.selection = reactable::colDef(show = FALSE), name = reactable::colDef(name = "Sample", minWidth = 136),
          run = reactable::colDef(name = "Run", minWidth = 112, show = many, class = "note-m", cell = function(v) shiny::span(class = "dcv-run", title = v, cpm_short(v, 16))), verdict = reactable::colDef(name = "Verdict", minWidth = 78),
          melt = reactable::colDef(name = "Melt", minWidth = 86, cell = function(v, i) shiny::span(
            shiny::span(style = sprintf("display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:6px;background:%s", tok$data[r$slot[i]])), v)),
          Tm = right("Tm (°C)", 46, cell = function(v) cg_fmt(v, 1)), Tm_r = right("Range", 74),
          dTm = right("ΔTm vs standard", 66, cell = function(v) if (is.finite(v)) sprintf("%+.1f", v) else "—"),
          share = right("Share of signal (%)", 70, cell = function(v) cg_fmt(v, 0)), share_r = right("Range (%)", 54), width = right("Width (°C)", 46, cell = function(v) cg_fmt(v, 1)),
          rel = right("Signal vs standard", 66, cell = function(v) if (is.finite(v)) sprintf("%.2f ×", v) else ""), note = note_col))
    })
    shiny::observeEvent(reactable::getReactableState("melt_tbl", "selected"), {
      i <- reactable::getReactableState("melt_tbl", "selected"); r <- results()
      if (length(i) && !is.null(r) && i <= nrow(r) && !identical(r$id[i], sel())) sel(r$id[i])
    }, ignoreNULL = TRUE)
    shiny::observeEvent(sel(), {
      r <- shiny::isolate(results()); i <- shiny::isolate(reactable::getReactableState("melt_tbl", "selected")); j <- match(sel() %||% "", r$id)
      if (!is.na(j) && !(length(i) && i <= nrow(r) && identical(r$id[i], sel()))) reactable::updateReactable("melt_tbl", selected = j)
    }, ignoreInit = TRUE)
    output$rep_tbl <- reactable::renderReactable({
      q <- repeats()
      df <- if (is.null(q)) data.frame(prot = character(0), cond = character(0), n = integer(0), shifted = character(0), each = character(0), lower = character(0), upper = character(0), rel = character(0), note = character(0))
        else data.frame(prot = q$prot, cond = q$cond, n = q$n, shifted = pm(100 * q$shifted, 100 * q$shifted_sd, 0), each = q$each, lower = pm(q$lower, q$lower_sd, 1),
                        upper = pm(q$upper, q$upper_sd, 1), rel = pm(q$rel, q$rel_sd, 2), note = q$note, stringsAsFactors = FALSE)
      reactable::reactable(df, compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = look, language = reactable::reactableLang(noData = "No samples fitted"),
        columns = list(prot = reactable::colDef(name = "Protein", minWidth = 96), cond = reactable::colDef(name = "Condition", minWidth = 108), n = right("n", 34),
          shifted = right("Shifted (% of signal)", 92), each = right("Each repeat (%)", 96), lower = right("Unbound Tm (°C)", 88), upper = right("Main or shifted Tm (°C)", 104),
          rel = right("Signal vs standard", 88), note = note_col))
    })

    # ---- Notes and status bar ----------------------------------------------------------------------------------
    output$tu_note <- shiny::renderText({
      st <- settings(); s <- smp()[[sel() %||% ""]]; z <- fits()[[sel() %||% ""]]
      paste0(if (!is.null(st$note)) paste0(st$note, " "),
        if (st$free) "Blank: the unbound melt may be anywhere, which makes close melts harder to split."
        else if (!is.null(z) && isTRUE(z$clear >= 2)) sprintf("For %s, %.1f °C is used: that is where its %d samples with two clear melts put it.", s$prot, z$Tu, z$clear)
        else "52 °C is where it sits in the lab's UCP1 samples with nucleotides, wherever the standard peaks. Change it for another protein.")
    })
    output$status <- shiny::renderUI({
      R <- runs(); S <- smp(); off <- sum(!vapply(S, function(s) isTRUE(s$on), TRUE)); cfg <- settings()$cfg
      shiny::div(
        shiny::span(shiny::tags$i(class = "dot"), "Ready"),
        if (any(vapply(R, function(r) isTRUE(r$example), TRUE))) shiny::span("Example data"),
        shiny::span(if (length(R)) sprintf("%d run%s · %d samples%s", length(R), if (length(R) == 1) "" else "s", length(S), if (off) sprintf(" (%d not fitted)", off) else "") else "No run"),
        shiny::span(if (is.null(cfg$dip)) sprintf("Fitted %g–%g °C", cfg$lo, cfg$hi) else sprintf("Fitted from the dip to %g °C", cfg$hi)), shiny::span("Thermal stability · Peak deconvolution · v2 preview"))
    })

    # ---- Exports ------------------------------------------------------------------------------------------------
    melts_df <- function() {
      r <- results(); if (is.null(r)) return(data.frame(Note = "No samples fitted"))
      p <- function(v) round(100 * v, 1)
      data.frame(Run = r$run, Sample = r$name, Fitted_from_C = r$from, Fitted_to_C = r$to, Protein = r$prot, Condition = r$cond, Sample_type = unname(c(std = "Standard", sample = "Protein + ligand", lig = "Ligand only")[r$role]),
        Verdict = unname(DCV_VERDICT[r$verdict]), Melts = r$n, Melt = r$melt, Tm_C = round(r$Tm, 2), Tm_low_C = round(r$Tm_lo, 2), Tm_high_C = round(r$Tm_hi, 2), dTm_vs_standard_C = round(r$dTm, 2),
        Share_of_signal_pct = p(r$share), Share_low_pct = p(r$share_lo), Share_high_pct = p(r$share_hi), Width_C = round(r$width, 2), Size = signif(r$size, 4),
        Signal_vs_standard = round(r$rel, 3), Shifted_share_pct = p(r$shifted), Misfit_pct_of_peak = p(r$misfit), Note = r$note, row.names = NULL, stringsAsFactors = FALSE)
    }
    reps_df <- function() {
      q <- repeats(); if (is.null(q)) return(data.frame(Note = "No samples fitted"))
      data.frame(Protein = q$prot, Condition = q$cond, n = q$n, n_in_share = ifelse(q$role == "std", NA, q$used), Shifted_share_pct = round(100 * q$shifted, 1), Shifted_share_SD = round(100 * q$shifted_sd, 1),
        Each_repeat_pct = q$each, Unbound_Tm_C = round(q$lower, 2), Unbound_Tm_SD = round(q$lower_sd, 2), Main_or_shifted_Tm_C = round(q$upper, 2), Main_or_shifted_Tm_SD = round(q$upper_sd, 2),
        Signal_vs_standard = round(q$rel, 3), Signal_vs_standard_SD = round(q$rel_sd, 3), Note = q$note, row.names = NULL, stringsAsFactors = FALSE)
    }
    set_df <- function() {
      st <- settings(); cfg <- st$cfg
      data.frame(Setting = c("Unbound melt expected at (C)", "Fitted range (C)", "Most melts considered", "Expected width at half height (C)", "Ranges", "Share of signal", "Exported"),
        Value = c(if (st$free) "anywhere" else format(cfg$Tu), if (is.null(cfg$dip)) sprintf("%g to %g", cfg$lo, cfg$hi) else sprintf("the dip before the melt (35-42) to %g", cfg$hi), st$most, cfg$width, "90%, from refitting with the trace and the limits moved about",
                  "Share of the rise in dye signal, not of protein", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), stringsAsFactors = FALSE)
    }
    output$copy_btn <- shiny::renderUI({
      cg_copy_button(cpm_tsv(if (identical(input$tab, "reps")) reps_df() else melts_df()))
    })
    # ---- The table as a publication table --------------------------------------------------------
    # Whichever tab is showing. Essential keeps each melt's Tm and share of the signal; full
    # detail keeps every column.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      reps <- identical(input$tab, "reps")
      d <- if (reps) reps_df() else melts_df()
      if (is.null(d) || !nrow(d) || (!is.null(d$Note) && ncol(d) == 1)) return(NULL)
      if (identical(style, "full")) return(cg_tbl_from_df(d))
      cg_tbl_from_df(d, cols = if (reps)
        c(Protein = "Protein", Condition = "Condition", n = "n", Shifted_share_pct = "Shifted share (%)",
          Shifted_share_SD = "SD", Unbound_Tm_C = "Unbound Tm (°C)", Main_or_shifted_Tm_C = "Shifted Tm (°C)")
        else c(Sample = "Sample", Melt = "Melt", Tm_C = "Tm (°C)", Share_of_signal_pct = "Share (%)",
               Width_C = "Width (°C)"))
    }
    cg_table_wire(input, output, session, tbl_spec, "CPM_melts", "Export the table as a figure")

    output$dl_csv <- shiny::downloadHandler(
      filename = function() ts_filename(if (identical(input$tab, "reps")) "CPM_melt_repeats" else "CPM_melts", "csv"),
      content = function(file) utils::write.csv(if (identical(input$tab, "reps")) reps_df() else melts_df(), file, row.names = FALSE, na = ""))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename("CPM_melts", "xlsx"),
      content = function(file) {
        wb <- openxlsx::createWorkbook(); bold <- openxlsx::createStyle(textDecoration = "bold")
        for (n in c("Melts", "Repeats", "Settings")) {
          openxlsx::addWorksheet(wb, n); openxlsx::writeData(wb, n, switch(n, Melts = melts_df(), Repeats = reps_df(), set_df()), headerStyle = bold)
        }
        openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
      })
    output$dl_curves <- shiny::downloadHandler(filename = function() ts_filename("CPM_melt_curves", "csv"),
      content = function(file) {
        d <- shown(); if (is.null(d)) { utils::write.csv(data.frame(Note = "No sample selected"), file, row.names = FALSE); return() }
        out <- data.frame(Temperature_C = d$T, Measured_dFdT = d$y)
        if (!is.null(d$z)) {
          inr <- function(v) ifelse(d$k, signif(v, 6), NA); out$Fit <- inr(d$sum); out$Baseline <- inr(d$base)
          for (i in seq_len(ncol(d$parts))) out[[gsub(" ", "_", d$z$m$label[i])]] <- inr(d$parts[, i])
          out$Misfit <- inr(d$y - d$sum)
        }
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
      filename = function() ts_filename("CPM_deconvolution", input$exp_fmt %||% "tiff"),
      content = function(file) {
        pt <- as.numeric(input$exp_pt %||% 8); w <- as.numeric(input$exp_w %||% 180)
        g <- if (identical(input$view, "all")) {
          q <- grid_data(); if (!length(q)) stop("No samples fitted.")
          .dcv_grid_figure(q, cg_tokens(FALSE), panels(w, length(q)), pt, isTRUE(input$show_lab), TRUE)
        } else {
          d <- shown(); if (is.null(d)) stop("No sample selected.")
          .dcv_figure(d, pt, as.numeric(input$exp_h %||% 100), isTRUE(input$show_lab), isTRUE(input$show_std), isTRUE(input$show_fit), isTRUE(input$show_res), trimws(input$title %||% ""))
        }
        export_save(file, g, input)
        shiny::removeModal()
      })

    shiny::reactive(list(results = results(), repeats = repeats(), fits = fits()))
  })
}

# ---- Drawing ------------------------------------------------------------------------------------
# Axis limits: the fitted range with some room, the trace inside it, its misfit.
.dcv_view <- function(d) {
  x <- c(max(min(d$T), min(d$cfg$lo, MELT$lo) - 6), min(max(d$T), max(d$cfg$hi, MELT$hi) + 6)); k <- d$T >= x[1] & d$T <= x[2]
  r <- range(c(d$y[k], 0, if (!is.null(d$sum)) c(d$base[d$k], (d$base + d$parts)[d$k, ])), finite = TRUE); if (diff(r) <= 0) r <- r + c(-1, 1)
  m <- if (is.null(d$sum)) 1 else max(1.25 * max(abs((d$y - d$sum)[d$k])), 0.04 * diff(r))
  list(x = x, y = r + c(-0.05, 0.22) * diff(r), r = c(-m, m), tick = signif(0.7 * m, 1) * -1:1)
}
# The fit drawn smoothly between the readings, inside the fitted range.
.dcv_fine <- function(d) {
  x <- seq(max(d$cfg$lo, min(d$T)), min(d$cfg$hi, max(d$T)), by = 0.2); s <- function(y) stats::spline(d$T, y, xout = x)$y
  list(x = x, base = s(d$base), parts = vapply(seq_len(ncol(d$parts)), function(i) s(d$parts[, i]), x), sum = s(d$sum))
}
# A label for each melt, at its top.
.dcv_labels <- function(d, fine) {
  m <- d$z$m; np <- sum(m$kind != "ligand")
  lapply(which(m$size > 0), function(i) {
    j <- which.max(fine$parts[, i])
    list(x = fine$x[j], y = max(fine$sum[j], (fine$base + fine$parts[, i])[j]), slot = m$slot[i], l1 = sprintf("%.1f °C", m$Tm[i]),
         l2 = if (m$kind[i] == "ligand") "ligand" else if (np > 1) sprintf("%.0f%%", 100 * m$share[i]) else "")
  })
}
.dcv_fills <- function(fine, m) do.call(rbind, lapply(seq_len(nrow(m)), function(i)
  data.frame(x = fine$x, lo = fine$base, hi = fine$base + fine$parts[, i], melt = m$label[i], slot = m$slot[i])))

# One sample, for export.
.dcv_figure <- function(d, pt, h_mm, lab, std, line, res, title) {
  tok <- cg_tokens(FALSE); v <- .dcv_view(d); fit <- !is.null(d$z); g <- ggplot2::ggplot()
  if (fit) {
    fine <- .dcv_fine(d); m <- d$z$m; F <- .dcv_fills(fine, m); F$melt <- factor(F$melt, m$label); cols <- stats::setNames(tok$data[m$slot], m$label)
    g <- g + ggplot2::geom_ribbon(data = F, ggplot2::aes(x, ymin = lo, ymax = hi, fill = melt), alpha = 0.3) +
      ggplot2::geom_line(data = F, ggplot2::aes(x, hi, colour = melt), linewidth = 0.35, show.legend = FALSE) +
      ggplot2::scale_fill_manual(values = cols) + ggplot2::scale_colour_manual(values = cols) +
      ggplot2::annotate("line", x = fine$x, y = fine$base, linetype = "11", linewidth = 0.3, colour = "grey45")
  }
  if (std && !is.null(d$std)) g <- g + ggplot2::geom_line(data = data.frame(x = d$T, y = d$std, l = d$std_name), ggplot2::aes(x, y, linetype = l), colour = "grey55", linewidth = 0.4) +
    ggplot2::scale_linetype_manual(values = "42")
  if (fit && line) g <- g + ggplot2::annotate("line", x = fine$x, y = fine$sum, colour = tok$accent, linewidth = 0.6)
  g <- g + ggplot2::geom_point(data = data.frame(x = d$T, y = d$y), ggplot2::aes(x, y), size = pt * 0.09, colour = "black")
  if (fit && lab) {
    q <- do.call(rbind, lapply(.dcv_labels(d, fine), as.data.frame)); q$t <- ifelse(nzchar(q$l2), paste0(q$l1, "\n", q$l2), q$l1); q$y <- q$y + 0.025 * diff(v$y)
    g <- g + ggplot2::geom_label(data = q, ggplot2::aes(x, y, label = t), vjust = 0, size = pt * 0.95 / ggplot2::.pt, lineheight = 0.95,
      fill = scales::alpha("white", 0.85), colour = "black", label.size = 0.2, label.padding = grid::unit(0.18, "lines"))
  }
  g <- g + ggplot2::coord_cartesian(xlim = v$x, ylim = v$y, expand = FALSE) + ggplot2::labs(x = "Temperature (°C)", y = "dF/dT", title = if (nzchar(title)) title) + theme_cg_figure(pt) +
    ggplot2::guides(fill = ggplot2::guide_legend(order = 1)) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = pt + 2))
  if (!fit || !res || h_mm < 45) return(g)
  b <- ggplot2::ggplot(data.frame(x = d$T[d$k], y = (d$y - d$sum)[d$k]), ggplot2::aes(x, y)) + ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    ggplot2::geom_line(linewidth = 0.3, colour = "grey35") + ggplot2::geom_point(size = pt * 0.06, colour = "grey35") +
    ggplot2::coord_cartesian(xlim = v$x, ylim = v$r, expand = FALSE) + ggplot2::scale_y_continuous(breaks = v$tick) +
    ggplot2::labs(x = "Temperature (°C)", y = "Misfit") + theme_cg_figure(pt)
  patchwork::wrap_plots(g + ggplot2::theme(axis.title.x = ggplot2::element_blank(), axis.text.x = ggplot2::element_blank()), b, ncol = 1, heights = c(4.2, 1))
}

# Every fitted sample in small panels, on screen and for export.
.dcv_grid_figure <- function(L, tok, ncol, pt, lab, export = FALSE) {
  ink <- if (export) "black" else tok$ink; ink2 <- if (export) "black" else tok$ink2; ids <- vapply(L, `[[`, "", "id")
  each <- function(f) { q <- do.call(rbind, lapply(L, function(d) { x <- f(d, .dcv_fine(d)); if (is.null(x)) NULL else cbind(x, id = d$id) })); q$id <- factor(q$id, ids); q }
  P <- each(function(d, n) { v <- .dcv_view(d); k <- d$T >= v$x[1] & d$T <= v$x[2]; data.frame(x = d$T[k], y = d$y[k]) })
  F <- each(function(d, n) .dcv_fills(n, d$z$m)); F$slot <- factor(F$slot, 1:5); S <- each(function(d, n) data.frame(x = n$x, y = n$sum))
  names_ <- stats::setNames(vapply(L, function(d) if (nzchar(d$sub)) paste0(d$title, "\n", d$sub) else d$title, ""), ids)
  g <- ggplot2::ggplot() + ggplot2::geom_ribbon(data = F, ggplot2::aes(x, ymin = lo, ymax = hi, fill = slot, group = melt), alpha = 0.35) +
    ggplot2::scale_fill_manual(values = stats::setNames(tok$data[1:5], 1:5), guide = "none") +
    ggplot2::geom_line(data = S, ggplot2::aes(x, y), colour = tok$accent, linewidth = if (export) 0.4 else 0.6) +
    ggplot2::geom_point(data = P, ggplot2::aes(x, y), size = if (export) pt * 0.05 else 0.8, colour = ink)
  if (lab) {
    Q <- each(function(d, n) do.call(rbind, lapply(.dcv_labels(d, n), as.data.frame))); Q$t <- ifelse(nzchar(Q$l2), paste0(Q$l1, "\n", Q$l2), Q$l1)
    Q$y <- Q$y + 0.07 * vapply(split(P$y, P$id), function(v) diff(range(v)), 0)[as.character(Q$id)]          # clear of the points
    g <- g + ggplot2::geom_text(data = Q, ggplot2::aes(x, y, label = t), vjust = 0, size = pt * 0.8 / ggplot2::.pt, lineheight = 0.9, colour = ink)
  }
  g + ggplot2::facet_wrap(~ id, ncol = ncol, scales = "free_y", labeller = ggplot2::as_labeller(names_)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, if (lab) 0.3 else 0.06)), breaks = scales::breaks_extended(4)) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::labs(x = "Temperature (°C)", y = "dF/dT") + theme_cg_figure(pt) +
    ggplot2::theme(text = ggplot2::element_text(colour = ink), axis.text = ggplot2::element_text(colour = ink2, size = pt * 0.85), axis.title = ggplot2::element_text(colour = ink2),
      axis.line = ggplot2::element_line(colour = ink2), axis.ticks = ggplot2::element_line(colour = ink2), strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = ink, face = "bold", size = pt * 0.9, hjust = 0),
      plot.background = ggplot2::element_rect(fill = if (export) "white" else tok$surface, colour = NA), panel.background = ggplot2::element_blank())
}
