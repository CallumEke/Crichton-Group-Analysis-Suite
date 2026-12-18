################################################################################
#  ws_mw.R  --  Molecular weight estimation (Dec 2026 redesign)
################################################################################
#
#  The size of a band, from how far it ran against the ladder. Half of the Measure page:
#  R/ws_measure.R has the images, lanes, ladder and everything shared with Densitometry.
#
#  log10(MW) is fitted against distance down the gel; the wells and the dye front aren't
#  needed (they only give Rf, if you mark them). The error shown is an honest one: each
#  ladder band is hidden in turn and predicted from the others (gel_mw_fit()).
#
#  MWs are apparent. Membrane proteins often run lower than their true mass.
#
################################################################################

MW_CURVES <- c("Automatic" = "auto", "Straight line" = "1", "Quadratic" = "2", "Cubic" = "3")

mw_ws_ui <- function(id, switch) {
  ns <- shiny::NS(id)
  ws_layout(
    nav = gm_nav_ui(ns),
    toolbar = shiny::tagList(gm_toolbar_l(ns, switch, c("Move" = "select", "Crop" = "crop", "Straighten" = "level", "Ladder" = "ladder", "Lanes" = "lanes", "Bands" = "band")),
      shiny::div(class = "r", shiny::actionButton(ns("undo"), "Undo", class = "cg-btn", title = "Ctrl+Z"), shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"))),
    plot = shiny::div(class = "gm-area", shiny::uiOutput(ns("verdict"), class = "dcv-verdict"), shiny::div(class = "gm-cols", gel_canvas_output(ns("canvas")), shiny::div(class = "gm-side", shiny::plotOutput(ns("curve"), height = "100%")))),
    dock_title = "Molecular weights", dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(cpm_switch(ns, "tab", c("Bands" = "bands", "Ladder" = "lad"), "Table"), shiny::uiOutput(ns("copy_btn"), inline = TRUE), shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"), shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"), cg_table_button(ns)),
    dock = shiny::uiOutput(ns("tbl")),
    props = shiny::tagList(
      pp_group("Bands to measure",
        pp_fld("In each lane", shiny::selectInput(ns("most"), NULL, c("The clearest" = "1", "Up to 3" = "3", "All clear ones" = "all", "Only mine" = "0"), width = "130px", selectize = FALSE)),
        shiny::div(class = "hint", "Click a band with the Bands tool to add it. Double-click one to remove it.")),
      gm_marks_props(ns),
      pp_group("Calibration",
        pp_fld("Curve", shiny::selectInput(ns("degree"), NULL, MW_CURVES, width = "130px", selectize = FALSE)),
        shiny::div(class = "hint", shiny::textOutput(ns("curve_note"), inline = TRUE)),
        shiny::uiOutput(ns("rf_ui"))),
      gm_image_props(ns)),
    status = shiny::uiOutput(ns("status")))
}

mw_ws_server <- function(id, st, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns; sel <- shiny::reactiveVal(NULL)
    cm <- gm_common(input, output, session, st, dark,
      tool_hint = function(t) switch(t, band = "Click a band to measure it", wells = "Click the bottom of the wells", front = "Click the dye front", "Drag marks · double-click to remove"),
      click = function(e, r, x, y, j) {
        if (!identical(e$type, "click")) return(TRUE); t <- shiny::isolate(tool2())
        if (t %in% c("wells", "front")) { q <- gel_from_view(r$p, x, y); r[[t]] <- c(q$x, q$y); rf(NULL); st$put(r); return(TRUE) }
        if (t != "band") return(FALSE); if (is.na(j)) { st$note("Click on a lane. Add one with the Lanes tool if it isn't marked."); return(TRUE) }
        v <- gel_snap(st$profile(r, j), y, 1.8 * st$thick(r)); q <- gel_from_view(r$p, gel_lane_x(r$p, r$lanes[j, ], v), v); id <- st$uid("b"); r$bands <- rbind(r$bands, data.frame(id = id, lane = r$lanes$id[j], x = q$x, y = q$y, auto = FALSE, name = "", stringsAsFactors = FALSE)); sel(id); st$lane(r$lanes$id[j]); st$put(r); TRUE },
      moved = function(e, r) { i <- match(e$id, r$bands$id); if (is.na(i)) return(); sel(e$id); if (identical(e$type, "remove")) { r$bands <- r$bands[-i, , drop = FALSE]; st$put(r) } else if (identical(e$type, "move")) { v <- as.numeric(e$v) * .gel_view(r$p)[4]; l <- r$lanes[match(r$bands$lane[i], r$lanes$id), ]; q <- gel_from_view(r$p, gel_lane_x(r$p, l, v), v); r$bands[i, c("x", "y")] <- list(q$x, q$y); r$bands$auto[i] <- FALSE; st$put(r) } },
      busy = function() !is.null(shiny::isolate(rf())))
    rf <- shiny::reactiveVal(NULL); tool2 <- shiny::reactive(rf() %||% cm$tool())
    shiny::observeEvent(input$tool, rf(NULL)); shiny::observeEvent(input$rf_mark, rf(input$rf_mark)); shiny::observeEvent(input$rf_off, { r <- st$cur(); r["wells"] <- list(NULL); r["front"] <- list(NULL); st$put(r) })
    shiny::observeEvent(input$most, { r <- st$cur(); if (!is.null(r) && !identical(r$most, input$most)) st$put(st$sample_bands(r, input$most), key = "most") }, ignoreInit = TRUE)
    shiny::observe({ r <- st$cur(); if (!is.null(r)) shiny::updateSelectInput(session, "most", selected = r$most) })

    shiny::observeEvent(st$reset(), { shiny::updateSelectInput(session, "degree", selected = "auto"); cm$to_select(); rf(NULL) }, ignoreInit = TRUE)

    # ---- The calibration and the bands -----------------------------------------------------------
    lad <- shiny::reactive({ r <- st$cur(); if (is.null(r)) return(NULL); l <- st$ladder_of(r); st$doc(); data.frame(mw = l$mw, v = gel_to_view(r$p, l$x, l$y)$y) })
    fit <- shiny::reactive({ l <- lad(); if (is.null(l)) NULL else gel_mw_fit(l$v, l$mw, input$degree %||% "auto") })
    rf_of <- function(r, v) { if (is.null(r$wells) || is.null(r$front)) return(rep(NA_real_, length(v))); a <- gel_to_view(r$p, r$wells[1], r$wells[2])$y; b <- gel_to_view(r$p, r$front[1], r$front[2])$y; if (abs(b - a) < 2) rep(NA_real_, length(v)) else (v - a) / (b - a) }
    bands <- shiny::reactive({
      r <- st$cur(); if (is.null(r) || !nrow(r$bands)) return(NULL); f <- fit(); B <- r$bands; L <- r$lanes[order(r$lanes$x), ]; k <- match(B$lane, L$id); B <- B[!is.na(k), , drop = FALSE]; k <- k[!is.na(k)]; if (!length(k)) return(NULL); v <- gel_to_view(r$p, B$x, B$y)$y; o <- order(k, v); B <- B[o, , drop = FALSE]; k <- k[o]; v <- v[o]
      mw <- if (is.null(f)) rep(NA_real_, length(v)) else f$predict(v); out <- if (is.null(f)) rep(FALSE, length(v)) else v < f$range[1] - 1 | v > f$range[2] + 1; far <- if (is.null(f)) out else v < f$range[1] - 0.08 * diff(f$range) | v > f$range[2] + 0.08 * diff(f$range); mw[far] <- NA
      data.frame(id = B$id, lane = B$lane, n = k, name = L$name[k], v = v, mw = mw, rf = rf_of(r, v), auto = B$auto, note = ifelse(far, "Too far outside the ladder", ifelse(out, "Outside the ladder: rough", "")), stringsAsFactors = FALSE) })

    # ---- The gel ------------------------------------------------------------------------------------
    marks <- shiny::reactive({ r <- st$cur(); if (is.null(r)) return(list()); v <- .gel_view(r$p); B <- bands(); s <- sel(); X <- if (is.null(B)) list() else lapply(seq_len(nrow(B)), function(i) { l <- r$lanes[match(B$lane[i], r$lanes$id), ]; list(k = "band", id = B$id[i], lane = B$lane[i], x = gel_lane_x(r$p, l, B$v[i]) / v[3], y = B$v[i] / v[4], w = 0.86 * l$w / v[3], s = if (is.finite(B$mw[i])) .mw_txt(B$mw[i]) else "?", c = if (nzchar(B$note[i])) "faint" else "sample", side = "t", sel = identical(B$id[i], s)) })
      ln <- function(q, t) if (!is.null(q)) list(list(k = "line", id = t, y = gel_to_view(r$p, q[1], q[2])$y / v[4], s = t)); c(cm$lane_marks(r), cm$ladder_marks(r), X, ln(r$wells, "Wells"), ln(r$front, "Dye front")) })
    output$canvas <- render_gel_canvas({ r <- st$cur(); t <- tool2(); g <- switch(t, lanes = "Add lane", band = "Measure this band", wells = "Wells", front = "Dye front", ladder = if (!is.null(r)) { i <- cm$next_band(r); if (!is.na(i)) paste(format(r$lad$mw[i], trim = TRUE), "kDa") }); d <- cm$canvas(marks(), g); if (t %in% c("wells", "front")) { d$tool <- "band"; d$grab <- FALSE }; d })

    output$verdict <- shiny::renderUI({ r <- st$cur(); if (is.null(r)) return(NULL); f <- fit(); B <- bands(); n <- sum(is.finite(st$ladder_of(r)$y)); m <- B$mw[is.finite(B$mw)]
      shiny::tagList(if (is.null(f)) shiny::span(class = "note-w", if (n) "Mark at least three ladder bands." else if (r$auto) "No ladder was recognised. Mark it with the Ladder tool, or open the photo that has it." else "Mark the ladder with the Ladder tool.") else shiny::tagList(shiny::span(class = "dcv-tag", sprintf("± %s%%", .mw_pct(f$typical))), shiny::span(sprintf("typical error, from %d ladder bands (%g to %g kDa)%s", f$n, f$mw[2], f$mw[1], if (nzchar(r$from)) " on the other photo" else ""))), cm$found_note(r)) })
    output$curve_note <- shiny::renderText({ f <- fit(); if (is.null(f)) return("Needs at least three ladder bands."); sprintf("%s, R² %.4f. Hiding each ladder band in turn and predicting it: typically %s%% out, at worst %s%%.", c("Straight line", "Quadratic", "Cubic")[f$degree], f$r2, .mw_pct(f$typical), .mw_pct(f$worst)) })
    output$rf_ui <- shiny::renderUI({ r <- st$cur(); t <- rf(); if (is.null(r)) return(NULL); b <- function(k, l) shiny::tags$button(type = "button", class = paste("cg-btn", if (identical(t, k)) "primary"), onclick = .js_event(ns("rf_mark"), sprintf("'%s'", k)), l); shiny::tagList(pp_fld("Rf (optional)", shiny::div(class = "row-btns", b("wells", "Wells"), b("front", "Dye front"), if (!is.null(r$wells) || !is.null(r$front)) shiny::tags$button(type = "button", class = "cg-btn", onclick = .js_event(ns("rf_off"), "Math.random()"), "Clear"))), shiny::div(class = "hint", if (is.null(t)) "Mark both to get relative mobility. Molecular weights don't need them." else if (t == "wells") "Now click the bottom of the wells." else "Now click the dye front.")) })
    output$curve <- shiny::renderPlot({ f <- fit(); shiny::validate(shiny::need(!is.null(f), "The calibration curve appears once three ladder bands are marked.")); .mw_curve_plot(f, bands(), 10, cg_tokens(dark()), FALSE) }, bg = "transparent", res = 96)

    # ---- Tables ------------------------------------------------------------------------------------------
    band_df <- function() { B <- bands(); if (is.null(B)) return(data.frame(Note = "No bands marked")); f <- fit(); d <- data.frame(Lane = B$n, Name = B$name, Apparent_MW_kDa = round(B$mw, 2), Typical_error_pct = if (is.null(f)) NA else round(f$typical, 1), Distance_px = round(B$v, 1), Note = B$note, stringsAsFactors = FALSE); if (any(is.finite(B$rf))) d$Rf <- round(B$rf, 4); d }
    lad_df <- function() { l <- lad(); f <- fit(); if (is.null(l)) return(data.frame(Note = "No image open")); b <- f$bands; k <- match(l$mw, b$mw); data.frame(kDa = l$mw, Distance_px = round(l$v, 1), Predicted_when_hidden_kDa = if (is.null(b)) NA else round(b$hidden[k], 1), Error_pct = if (is.null(b)) NA else round(b$error[k], 1)) }
    output$dock_sub <- shiny::renderText(if (identical(input$tab, "lad")) "Each ladder band predicted from the others" else "Apparent: membrane proteins often run below their true mass")
    output$tbl <- shiny::renderUI({ st$redraw(); r <- shiny::isolate(st$cur()); st$doc()$cur; n <- function(...) shiny::tags$td(class = "n", ...); th <- function(x, c = NULL) shiny::tags$th(class = c, x)
      if (identical(input$tab, "lad")) { d <- lad_df(); if (is.null(d$kDa)) return(NULL); return(shiny::tags$table(class = "gm-tbl", shiny::tags$thead(shiny::tags$tr(th("Ladder band (kDa)", "n"), th("Distance (px)", "n"), th("Predicted when hidden (kDa)", "n"), th("Error (%)", "n"), th(""))), shiny::tags$tbody(lapply(seq_len(nrow(d)), function(i) { e <- d$Error_pct[i]; end <- i %in% range(which(is.finite(d$Distance_px))); shiny::tags$tr(n(d$kDa[i]), n(cg_fmt(d$Distance_px[i], 0)), n(cg_fmt(d$Predicted_when_hidden_kDa[i], 1)), n(if (is.finite(e)) sprintf("%+.1f", e) else "—"), shiny::tags$td(class = if (is.finite(e) && abs(e) > 12 && !end) "note-w" else "note-m", if (!is.finite(d$Distance_px[i])) "Not marked" else if (end) "At the end, so predicted from one side only" else if (is.finite(e) && abs(e) > 12) "Check this band is the right one")) })))) }
      B <- bands(); if (is.null(B)) return(shiny::div(class = "ws-empty", shiny::div(shiny::tags$b("No bands yet"), "Click a band with the Bands tool."))); f <- fit(); s <- sel(); hasrf <- any(is.finite(B$rf))
      shiny::tags$table(class = "gm-tbl", shiny::tags$thead(shiny::tags$tr(th("Lane"), th("Name"), th("Apparent MW (kDa)", "n"), th(if (is.null(f)) "Range (kDa)" else sprintf("Range, ± %s%% (kDa)", .mw_pct(f$typical)), "n"), if (hasrf) th("Rf", "n"), th("Note"), th(""))), shiny::tags$tbody(lapply(seq_len(nrow(B)), function(i) shiny::tags$tr(class = if (identical(B$id[i], s)) "sel", onclick = .js_event(ns("row_pick"), sprintf("'%s'", B$id[i])), shiny::tags$td(B$n[i]), shiny::tags$td(style = "width:30%", gm_input(ns, B$lane[i], "name", B$name[i], ph = paste("Lane", B$n[i]), lab = "Lane name")), n(shiny::tags$b(if (is.finite(B$mw[i])) .mw_txt(B$mw[i]) else "—")), n(if (is.finite(B$mw[i]) && !nzchar(B$note[i])) sprintf("%s–%s", .mw_txt(B$mw[i] * (1 - f$typical / 100)), .mw_txt(B$mw[i] * (1 + f$typical / 100))) else "—"), if (hasrf) n(cg_fmt(B$rf[i], 3)), shiny::tags$td(class = "note-w", B$note[i]), shiny::tags$td(shiny::tags$button(type = "button", class = "nv-x", title = "Remove this band", `aria-label` = "Remove this band", onclick = paste0("event.stopPropagation();", .js_event(ns("band_del"), sprintf("'%s'", B$id[i]))), "×")))))) })
    shiny::observeEvent(input$row_pick, { sel(input$row_pick); B <- bands(); st$lane(B$lane[match(input$row_pick, B$id)]); st$bump() }); shiny::observeEvent(input$band_del, { r <- st$cur(); r$bands <- r$bands[r$bands$id != input$band_del, , drop = FALSE]; st$put(r) })
    output$status <- cm$status("Gels & blots · MW estimation · v2 preview")

    # ---- Exports --------------------------------------------------------------------------------------------
    cur_df <- function() if (identical(input$tab, "lad")) lad_df() else band_df()
    output$copy_btn <- shiny::renderUI(cg_copy_button(cpm_tsv(cur_df())))
    # ---- The bands as a publication table --------------------------------------------------------
    # Essential is the lane and what it weighs, with the range the calibration allows; full
    # detail adds the distance run and the Rf.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      lad_tab <- identical(input$tab, "lad")
      f <- fit(); d <- if (lad_tab) lad_df() else band_df()
      if (is.null(d) || !nrow(d) || (!is.null(d$Note) && ncol(d) == 1) || (lad_tab && is.null(d$kDa))) return(NULL)
      if (identical(style, "full")) return(cg_tbl_from_df(d))
      if (lad_tab) return(cg_tbl_from_df(d,
        cols = c(kDa = "Ladder band (kDa)", Distance_px = "Distance (px)",
                 Predicted_when_hidden_kDa = "Predicted when hidden (kDa)", Error_pct = "Error (%)")))
      B <- bands()
      rng <- if (is.null(f)) rep("—", nrow(B)) else ifelse(is.finite(B$mw) & !nzchar(B$note),
        sprintf("%s–%s", .mw_txt(B$mw * (1 - f$typical / 100)), .mw_txt(B$mw * (1 + f$typical / 100))), "—")
      rows <- data.frame(Lane = B$n, Name = ifelse(nzchar(B$name), B$name, paste("Lane", B$n)),
        MW = ifelse(is.finite(B$mw), .mw_txt(B$mw), "—"), Range = rng, stringsAsFactors = FALSE)
      hd <- c("Lane", "Name", "Apparent MW (kDa)", if (is.null(f)) "Range (kDa)" else sprintf("Range, ± %s%% (kDa)", .mw_pct(f$typical)))
      cg_tbl(rows, hd, align = c("r", "l", "r", "r"),
             mono = c(TRUE, FALSE, TRUE, TRUE), bold = c(FALSE, FALSE, TRUE, FALSE))
    }
    cg_table_wire(input, output, session, tbl_spec, "gel_MW", "Export the table as a figure")

    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename(if (identical(input$tab, "lad")) "gel_ladder" else "gel_MW", "csv"), content = function(file) utils::write.csv(cur_df(), file, row.names = FALSE, na = ""))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename("gel_MW", "xlsx"), content = function(file) { r <- st$cur(); f <- fit(); set <- data.frame(Setting = c("Image", "Ladder", "Curve", "R2", "Typical error when a band is hidden (%)", "Worst (%)", "Exported"), Value = c(r$file %||% "", if (is.null(r)) "" else GEL_LADDERS[[r$ltype]]$name, if (is.null(f)) "" else c("straight line", "quadratic", "cubic")[f$degree], if (is.null(f)) "" else sprintf("%.5f", f$r2), if (is.null(f)) "" else sprintf("%.1f", f$typical), if (is.null(f)) "" else sprintf("%.1f", f$worst), format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
      wb <- openxlsx::createWorkbook(); b <- openxlsx::createStyle(textDecoration = "bold"); for (n in c("Bands", "Ladder", "Settings")) { openxlsx::addWorksheet(wb, n); openxlsx::writeData(wb, n, switch(n, Bands = band_df(), Ladder = lad_df(), set), headerStyle = b) }; openxlsx::saveWorkbook(wb, file, overwrite = TRUE) })
    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export figure", show_range = FALSE, size = c(170, 95), hint = "Drawn white with black axes.", extra = pp_fld("Show", shiny::selectInput(ns("exp_what"), NULL, c("The gel and the curve" = "both", "The gel, with its marks" = "gel", "The calibration curve" = "curve"), width = "220px", selectize = FALSE)))))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(filename = function() ts_filename("gel_MW", input$exp_fmt %||% "tiff"), content = function(file) { r <- st$cur(); if (is.null(r)) stop("No image open."); f <- fit(); pt <- as.numeric(input$exp_pt %||% 8); w <- input$exp_what %||% "both"; g <- if (w != "curve") gm_gel_plot(st$px[[r$id]]$img, r, marks(), pt); c_ <- if (w != "gel") { if (is.null(f)) stop("Mark the ladder first."); .mw_curve_plot(f, bands(), pt, cg_tokens(FALSE), TRUE) }; export_save(file, if (w == "gel") g else if (w == "curve") c_ else patchwork::wrap_plots(patchwork::wrap_elements(full = g), patchwork::wrap_elements(full = c_), ncol = 2, widths = c(1.6, 1)), input); shiny::removeModal() })
    shiny::reactive(list(fit = fit(), bands = bands(), lad = lad()))
  })
}
.mw_txt <- function(v) ifelse(v >= 99.5, sprintf("%.0f", v), sprintf("%.1f", v))
.mw_pct <- function(v) if (!is.finite(v)) "?" else if (v < 9.95) sprintf("%.1f", v) else sprintf("%.0f", v)
.mw_curve_plot <- function(f, B, pt, tok, export) {
  ink <- if (export) "black" else tok$ink; q <- seq(f$range[1], f$range[2], length.out = 200); d <- data.frame(v = q, mw = f$predict(q)); l <- f$bands; B <- B[is.finite(B$mw), , drop = FALSE]; col <- if (export) "#0B6B49" else tok$data[3]; lc <- if (export) "#A8360A" else tok$data[2]
  g <- ggplot2::ggplot() + ggplot2::geom_ribbon(data = d, ggplot2::aes(v, ymin = mw * (1 - f$typical / 100), ymax = mw * (1 + f$typical / 100)), fill = if (export) "grey75" else tok$ink3, alpha = 0.28) + ggplot2::geom_line(data = d, ggplot2::aes(v, mw), colour = ink, linewidth = 0.06 * pt)
  if (NROW(B)) { B$lab <- ifelse(nzchar(B$name), cpm_short(B$name, 12), B$n); g <- g + ggplot2::geom_segment(data = B, ggplot2::aes(x = v, xend = v, y = 0.1, yend = mw), colour = col, linewidth = 0.3, linetype = "22") + ggplot2::geom_point(data = B, ggplot2::aes(v, mw), shape = 23, fill = col, colour = if (export) "black" else tok$surface, size = pt * 0.26, stroke = 0.35) }
  lo <- min(l$mw, B$mw) * 0.8; hi <- max(l$mw, B$mw) * 1.15
  g + ggplot2::geom_point(data = l, ggplot2::aes(v, mw), shape = 21, fill = if (export) "white" else tok$surface, colour = lc, size = pt * 0.27, stroke = 0.7) + ggplot2::scale_y_log10(breaks = l$mw, labels = format(l$mw, trim = TRUE, drop0trailing = TRUE)) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.04)) + ggplot2::coord_cartesian(ylim = c(lo, hi)) + ggplot2::labs(x = "Distance run (px)", y = "Molecular weight (kDa)") + cpm_theme(pt, tok, export) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = pt * 0.95))
}
