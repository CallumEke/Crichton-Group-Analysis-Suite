################################################################################
#  ws_dens.R  --  Densitometry (Dec 2026 redesign)
################################################################################
#
#  How much is in a band, lane by lane. Half of the Measure page: R/ws_measure.R has the
#  images, lanes, ladder and everything shared with MW estimation.
#
#    1. Click a band in one lane. The same band is followed across the gel and every lane
#       gets a box of the same height on its own band, so a tilted gel is no problem
#       (gel_row() in R/gel_measure.R). A lane with no band gets a box where it would be.
#    2. Each box is summed above the ground of its lane (gel_volume()).
#    3. The lanes are compared with one of them. Options: a loading control, standards on the
#       gel (then the results are ng or µg), and how much of each fraction was loaded (then
#       they are the whole fraction, which is what is left at each step of a purification).
#
#  A picture exported for publication has its strongest bands cut off. It can be measured, but
#  the page says so; the camera's own data (.scn, .raw16.tif) is what to use.
#
################################################################################

DENS_GROUND <- c("Rolling ball" = "ball", "Line under the box" = "line", "None" = "none")
DENS_MODELS <- c("Power law (log scales)" = "power", "Straight line" = "line")
GEL_SEEN <- 6                      # a band is there if its peak is this many times the ripple in an empty stretch

dens_ws_ui <- function(id, switch) {
  ns <- shiny::NS(id)
  ws_layout(
    nav = gm_nav_ui(ns),
    toolbar = shiny::tagList(gm_toolbar_l(ns, switch, c("Move" = "select", "Crop" = "crop", "Straighten" = "level", "Ladder" = "ladder", "Lanes" = "lanes", "Band" = "band")),
      shiny::div(class = "r", shiny::actionButton(ns("undo"), "Undo", class = "cg-btn", title = "Ctrl+Z"), shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"))),
    plot = shiny::div(class = "gm-area", shiny::uiOutput(ns("verdict"), class = "dcv-verdict"), shiny::div(class = "gm-cols", gel_canvas_output(ns("canvas")),
      shiny::div(class = "gm-side", cpm_switch(ns, "side", c("Chart" = "chart", "Lane profile" = "prof", "Standard curve" = "std"), "Plot"), shiny::plotOutput(ns("side_plot"), height = "100%")))),
    dock_title = "Lanes", dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(shiny::uiOutput(ns("copy_btn"), inline = TRUE), shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"), shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"), cg_table_button(ns)),
    dock = shiny::uiOutput(ns("tbl")),
    props = shiny::tagList(
      pp_group("Band", shiny::uiOutput(ns("rows_ui"))),
      pp_group("Compare the lanes",
        pp_fld("100% is", shiny::uiOutput(ns("ref_ui"), inline = TRUE)),
        shiny::checkboxInput(ns("loads"), "Correct for how much was loaded", FALSE),
        shiny::conditionalPanel("input.loads", ns = ns, style = "display:none", shiny::div(class = "hint", "For a purification: in the table, type the volume loaded and the volume of the whole fraction. The results are then for the whole fraction, so they show what is left at each step.")),
        shiny::checkboxInput(ns("std"), "There are standards on the gel", FALSE),
        shiny::conditionalPanel("input.std", ns = ns, style = "display:none",
          pp_fld("Amounts in", shiny::selectInput(ns("unit"), NULL, c("ng", "µg"), width = "80px", selectize = FALSE)),
          pp_fld("Curve", shiny::selectInput(ns("model"), NULL, DENS_MODELS, width = "165px", selectize = FALSE)),
          shiny::div(class = "hint", "In the table, set those lanes to Standard and type how much is in each.")),
        pp_fld("Chart shows", shiny::uiOutput(ns("show_ui"), inline = TRUE)),
        shiny::checkboxInput(ns("avg"), "Average lanes with the same name", TRUE)),
      pp_group("Background", open = FALSE,
        pp_fld("Method", shiny::selectInput(ns("ground"), NULL, DENS_GROUND, width = "150px", selectize = FALSE)),
        shiny::div(class = "hint", "A rolling ball follows the lane's own background. Change it only for a smear, where a line under the box may do better.")),
      gm_marks_props(ns), gm_image_props(ns)),
    status = shiny::uiOutput(ns("status")))
}

dens_ws_server <- function(id, st, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    cm <- gm_common(input, output, session, st, dark,
      tool_hint = function(t) if (t == "band") "Click a band in any lane" else "Drag a box if it isn't on its band",
      click = function(e, r, x, y, j) { if (!identical(e$type, "click")) return(TRUE); if (shiny::isolate(cm$tool()) != "band") return(FALSE); if (is.na(j) || !r$lanes$role[j] %in% c("sample", "std")) { st$note("Click on a lane that is a sample or a standard."); return(TRUE) }
        # A clicked band replaces the one found automatically, unless that one has been used.
        rs <- r$rows; id <- st$uid("r"); rs[[id]] <- new_row(r, id, j, y); r$rows <- rs; r$at <- id; st$lane(r$lanes$id[j]); st$put(r); cm$to_select(); TRUE },
      moved = function(e, r) { if (!identical(e$k, "box")) return(); if (identical(e$type, "pick")) return(); rs <- rows_of(r); w <- rs[[e$id]]; if (is.null(w)) return(); if (identical(e$type, "remove")) w$moved[[e$lane]] <- NULL else { v <- as.numeric(e$v) * .gel_view(r$p)[4]; l <- r$lanes[match(e$lane, r$lanes$id), ]; q <- gel_from_view(r$p, gel_lane_x(r$p, l, v), v); w$moved[[e$lane]] <- c(q$x, q$y) }; rs[[e$id]] <- w; r$rows <- rs; r$at <- e$id; st$lane(e$lane); st$put(r) })

    shiny::observeEvent(st$reset(), { for (i in c("loads", "std")) shiny::updateCheckboxInput(session, i, value = FALSE); shiny::updateCheckboxInput(session, "avg", value = TRUE); for (i in list(c("ground", "ball"), c("model", "power"), c("unit", "ng"), c("ref", "max"), c("show", "rel"))) shiny::updateSelectInput(session, i[1], selected = i[2]); cm$to_select() }, ignoreInit = TRUE)

    # ---- Lanes measured, and the bands followed across them ------------------------------------------
    used <- function(r) { L <- r$lanes[r$lanes$role %in% c("sample", "std"), , drop = FALSE]; L[order(L$x), , drop = FALSE] }
    num <- function(r) match(used(r)$id, r$lanes$id[order(r$lanes$x)])
    profs <- function(r) { L <- used(r); lapply(L$id, function(i) st$profile(r, match(i, r$lanes$id))) }
    mid <- function(r, L) vapply(seq_len(nrow(L)), function(i) gel_lane_x(r$p, L[i, ], 0.5 * .gel_view(r$p)[4]), 0)
    new_row <- function(r, id, j, y) { L <- used(r); P <- profs(r); k <- match(r$lanes$id[j], L$id); th <- st$thick(r); v <- gel_snap(P[[k]], y, 1.8 * th); H <- height(P, mid(r, L), v, k, th); q <- gel_from_view(r$p, gel_lane_x(r$p, L[k, ], v), v); list(id = id, label = "", x = q$x, y = q$y, lane = L$id[k], h = H, moved = list()) }
    # A box tall enough for the biggest of the bands.
    height <- function(P, x, v, k, th) { w <- gel_row(P, x, v, k, 5 * th, th); e <- do.call(rbind, lapply(which(w$found), function(i) { b <- gel_bands(P[[i]], th, 0.02, w$v[i] - 1.5 * th, w$v[i] + 1.5 * th); if (nrow(b)) { b <- b[which.max(b$prom), ]; c(b$b - b$a, b$prom) } })); min(10 * th, max(3 * th, 1.15 * (if (is.null(e)) 4 * th else max(e[e[, 2] > 0.2 * max(e[, 2]), 1])))) }
    # With nothing chosen yet: the band that is the main one in the most lanes.
    main_row <- function(r) { L <- used(r); if (nrow(L) < 2) return(NULL); P <- profs(r); top <- vapply(P, function(q) { b <- gel_bands(q, st$thick(r), 0.2, st$span(r)[1], st$span(r)[2]); b <- b[b$snr > 7, , drop = FALSE]; if (nrow(b)) max(b$prom) else Inf }, 0); x <- mid(r, L); th <- st$thick(r); best <- NULL; bs <- 0; rg <- st$span(r); for (k in utils::head(order(!is.finite(top)), 10)) { if (!is.finite(top[k])) next; b <- gel_bands(P[[k]], th, 0.3, rg[1], rg[2]); b <- b[which.max(b$prom), ]; w <- gel_row(P, x, b$v, k, 4 * th, th); s <- sum(vapply(seq_along(P), function(i) { if (!w$found[i]) return(0); q <- gel_bands(P[[i]], th, 0.02, w$v[i] - 2, w$v[i] + 2); if (nrow(q)) max(q$prom) / top[i] else 0 }, 0)); if (s > bs + 0.2) { bs <- s; best <- c(k, b$v) } }; if (is.null(best)) return(NULL); new_row(r, "auto", match(L$id[best[1]], r$lanes$id), best[2]) }
    auto_row <- shiny::reactive({ r <- st$cur(); if (is.null(r) || length(r$rows) || !r$auto) NULL else tryCatch(main_row(r), error = function(e) { message("[Densitometry] ", conditionMessage(e)); NULL }) })
    rows_of <- function(r) if (length(r$rows)) r$rows else { a <- shiny::isolate(auto_row()); if (is.null(a)) list() else list(auto = a) }
    rows <- shiny::reactive({ r <- st$cur(); if (is.null(r)) list() else if (length(r$rows)) r$rows else { a <- auto_row(); if (is.null(a)) list() else list(auto = a) } })
    row_id <- shiny::reactive({ s <- rows(); r <- st$cur(); if (!length(s)) NULL else if (!is.null(r$at) && r$at %in% names(s)) r$at else names(s)[1] })
    row_name <- function(s, i) { k <- match(i, names(s)); if (nzchar(s[[i]]$label)) s[[i]]$label else paste("Band", k) }
    boxes <- shiny::reactive({ r <- st$cur(); s <- rows(); if (is.null(r) || !length(s)) return(list()); L <- used(r); if (!nrow(L)) return(list()); P <- profs(r); x <- mid(r, L); th <- st$thick(r); m <- input$ground %||% "ball"
      lapply(s, function(w) { k <- match(w$lane, L$id); q <- gel_to_view(r$p, w$x, w$y); if (is.na(k)) k <- which.min(abs(x - q$x)); mv <- vapply(L$id, function(i) if (is.null(w$moved[[i]])) NA_real_ else gel_to_view(r$p, w$moved[[i]][1], w$moved[[i]][2])$y, 0); z <- gel_row(P, x, q$y, k, w$h, th, mv); if (is.finite(mv[k])) z$v[k] <- mv[k]; rp <- gel_quiet(P, w$h); M <- t(vapply(seq_along(P), function(i) gel_volume(P[[i]], z$v[i], w$h, m, 3 * w$h, rp), c(volume = 0, snr = 0, cut = 0))); data.frame(id = L$id, x = vapply(seq_len(nrow(L)), function(i) gel_lane_x(r$p, L[i, ], z$v[i]), 0), v = z$v, w = L$w, M, moved = is.finite(mv)) }) })

    # ---- Results ------------------------------------------------------------------------------------------
    ctrl <- shiny::reactive({ s <- rows(); c0 <- input$control %||% ""; if (c0 %in% names(s) && !identical(c0, row_id())) c0 else "" })
    std <- shiny::reactive({ if (!isTRUE(input$std)) return(NULL); r <- st$cur(); b <- boxes()[[row_id() %||% ""]]; if (is.null(b)) return(NULL); L <- used(r); k <- L$role == "std" & is.finite(L$amount) & L$amount > 0 & b$snr >= GEL_SEEN; gel_standard(L$amount[k], b$volume[k], input$model %||% "power") })
    results <- shiny::reactive({
      r <- st$cur(); s <- rows(); i <- row_id(); if (is.null(r) || is.null(i)) return(NULL); b <- boxes()[[i]]; if (is.null(b)) return(NULL); L <- used(r); P <- profs(r); d <- data.frame(id = L$id, n = num(r), name = L$name, role = L$role, amount_in = L$amount, loaded = L$loaded, total = L$total, volume = b$volume, snr = b$snr, cut = b$cut, stringsAsFactors = FALSE); d$seen <- d$snr >= GEL_SEEN & d$volume > 0
      lim <- range(gel_to_view(r$p, L$x, L$y)$y, gel_to_view(r$p, L$x2, L$y2)$y); d$share <- vapply(seq_along(P), function(k) { t <- gel_lane_total(P[[k]], lim[1], lim[2]); if (is.finite(t) && t > 0 && d$seen[k]) min(100, 100 * d$volume[k] / t) else NA_real_ }, 0)
      v <- d$volume; note <- rep("", nrow(d)); if (nzchar(ctrl())) { c0 <- boxes()[[ctrl()]]; ok <- c0$snr >= GEL_SEEN & c0$volume > 0; v <- ifelse(ok, v / c0$volume * mean(c0$volume[ok]), NA); note <- ifelse(ok, note, "No loading control") }
      f <- std(); d$out <- if (is.null(f)) "" else ifelse(!d$seen | !is.finite(v) | d$role != "sample", "", ifelse(v > 1.1 * f$vrange[2], ">", ifelse(v < 0.9 * f$vrange[1], "<", ""))); d$amount <- if (is.null(f)) NA_real_ else ifelse(d$seen, ifelse(nzchar(d$out), NA, f$predict(v)), 0); base <- if (is.null(f)) ifelse(d$seen, pmax(0, v), 0) else d$amount; use <- isTRUE(input$loads); d$whole <- if (use) base * d$total * 1000 / d$loaded else base; d$value <- d$whole
      k <- d$role == "sample"; rf <- input$ref %||% "max"; ref <- if (rf %in% d$id) d$value[d$id == rf] else { z <- d$value[k & is.finite(d$value)]; if (length(z) && !any(d$out == ">")) max(z) else NA }; d$rel <- if (length(ref) == 1 && is.finite(ref) && ref > 0) 100 * d$value / ref else NA_real_
      add <- function(n, w, t) ifelse(w, ifelse(nzchar(n), paste0(n, "; ", t), t), n); note <- add(note, !d$seen, "Not detected"); note <- add(note, is.finite(d$cut) & d$cut > 1, sprintf("%.0f%% of the band is cut off: reads low", d$cut)); note <- add(note, d$out == ">", "Above the standards"); note <- add(note, d$out == "<", "Below the standards"); if (use) note <- add(note, k & !(is.finite(d$loaded) & is.finite(d$total)), "Volumes needed")
      d$note <- note; d$lab <- ifelse(nzchar(d$name), d$name, as.character(d$n)); d })
    units <- shiny::reactive(input$unit %||% "ng")
    shiny::observeEvent(is.null(std()), { s <- input$show %||% "rel"; if (!is.null(std()) && s == "rel") shiny::updateSelectInput(session, "show", selected = "value") }, ignoreInit = TRUE)   # amounts are what standards are for
    no_ref <- shiny::reactive({ d <- results(); k <- if (!is.null(d)) which(d$role == "sample" & d$out == ">"); if (length(k) && !any(is.finite(d$rel[d$role == "sample"]))) sprintf("Lane %s is above the standards, so there is no 100%% to compare with. Choose another lane as 100%%, or untick the standards.", paste(d$n[k], collapse = ", ")) })
    shows <- shiny::reactive({ c("% of reference" = "rel", if (!is.null(std())) stats::setNames("value", if (isTRUE(input$loads)) sprintf("Amount in the fraction (%s)", units()) else sprintf("Amount in the lane (%s)", units())), "Band volume" = "volume", "% of its lane" = "share") })
    show <- shiny::reactive({ s <- input$show %||% "rel"; if (s %in% shows()) s else "rel" })

    # ---- The gel ---------------------------------------------------------------------------------------------
    marks <- shiny::reactive({ r <- st$cur(); if (is.null(r)) return(list()); v <- .gel_view(r$p); B <- boxes(); s <- rows(); now <- row_id(); X <- unlist(lapply(setdiff(c(setdiff(names(B), now), now), NA), function(i) { b <- B[[i]]; if (is.null(b)) return(list()); lapply(seq_len(nrow(b)), function(k) list(k = "box", id = i, lane = b$id[k], x = b$x[k] / v[3], y = b$v[k] / v[4], w = b$w[k] / v[3], h = s[[i]]$h / v[4], s = row_name(s, i), c = if (!identical(i, now)) "other" else if (is.finite(b$cut[k]) && b$cut[k] > 1) "cut" else if (b$snr[k] < GEL_SEEN) "none" else "", sel = identical(b$id[k], st$lane()))) }), recursive = FALSE); c(cm$lane_marks(r), cm$ladder_marks(r), X) })
    output$canvas <- render_gel_canvas(cm$canvas(marks(), switch(cm$tool(), lanes = "Add lane", band = "Measure this band", ladder = { r <- st$cur(); if (!is.null(r)) { i <- cm$next_band(r); if (!is.na(i)) paste(format(r$lad$mw[i], trim = TRUE), "kDa") } })))

    output$verdict <- shiny::renderUI({ r <- st$cur(); if (is.null(r)) return(NULL); d <- results(); k <- if (is.null(d)) integer(0) else which(d$role == "sample"); n_cut <- sum(d$cut[k] > 1, na.rm = TRUE)
      shiny::tagList(if (is.null(d)) shiny::span(class = "note-w", if (!nrow(used(r))) "Mark the lanes first, with the Lanes tool." else "Click a band with the Band tool.") else shiny::tagList(shiny::tags$b(row_name(rows(), row_id())), shiny::span(sprintf("in %d of %d lanes", sum(d$seen[k]), length(k))), if (nzchar(ctrl())) shiny::span(sprintf("over %s", row_name(rows(), ctrl())))),
        if (r$kind == "picture") shiny::span(class = "note-w", title = "The ChemiDoc's Publication export stretches the contrast until the strongest pixels are pure black. Choose Analysis (.raw16.tif) or Image Lab (.scn) when you export.", sprintf("Publication picture%s. For real numbers export as Analysis or Image Lab.", if (n_cut) sprintf(": %d band%s cut off", n_cut, if (n_cut == 1) " is" else "s are") else ", so strong bands may be cut off")) else if (n_cut) shiny::span(class = "note-w", sprintf("%d band%s off the camera's scale: use a shorter exposure", n_cut, if (n_cut == 1) " is" else "s are")), if (!is.null(f <- std()) && !is.na(f$typical) && f$typical > 25) shiny::span(class = "note-w", title = "Each standard was left out in turn and read off a curve through the others.", sprintf("Poor standard curve: standards read %.0f%% out", f$typical)), cm$found_note(r)) })

    # ---- Settings -----------------------------------------------------------------------------------------------
    output$rows_ui <- shiny::renderUI({ st$redraw(); r <- st$cur(); s <- rows(); if (is.null(r)) return(shiny::div(class = "hint", "Open an image first.")); if (!length(s)) return(shiny::div(class = "hint", "Choose the Band tool and click a band in any lane.")); now <- row_id(); w <- s[[now]]; th <- st$thick(r); send <- function(f, v = "this.value") .js_event(ns("red"), sprintf("{id:'%s', f:'%s', v:%s}", now, f, v))
      shiny::tagList(lapply(names(s), function(i) shiny::div(class = paste("nv-row", if (identical(i, now)) "sel"), onclick = .js_event(ns("row_pick"), sprintf("'%s'", i)), shiny::span(class = "nm", row_name(s, i)), if (length(s) > 1 || i != "auto") shiny::tags$button(type = "button", class = "nv-x", title = "Remove", `aria-label` = "Remove this band", onclick = paste0("event.stopPropagation();", .js_event(ns("row_del"), sprintf("'%s'", i))), "×"))),
        pp_fld("Name", shiny::tags$input(type = "text", value = w$label, placeholder = row_name(s, now), style = "width:150px", `aria-label` = "Name of this band", onchange = send("label"))),
        pp_fld("Box height", shiny::tags$input(type = "range", min = round(1.5 * th), max = round(14 * th), step = 1, value = round(w$h), style = "width:130px", `aria-label` = "Box height", onchange = send("h"))),
        if (length(w$moved)) shiny::div(class = "row-btns", shiny::tags$button(type = "button", class = "cg-btn", onclick = send("reset", "1"), "Put moved boxes back")),
        if (length(s) > 1) pp_fld("Loading control", shiny::selectInput(ns("control"), NULL, c("None" = "", stats::setNames(names(s), vapply(names(s), function(i) row_name(s, i), ""))), selected = shiny::isolate(input$control) %||% "", width = "130px", selectize = FALSE)),
        shiny::div(class = "hint", if (length(r$rows)) "Click another band with the Band tool to add it, such as a loading control." else "Found for you. If it isn't the right band, click the right one with the Band tool.")) })
    shiny::observeEvent(input$row_pick, { r <- st$cur(); r$rows <- rows_of(r); r$at <- input$row_pick; st$put(r) })
    shiny::observeEvent(input$row_del, { r <- st$cur(); s <- rows_of(r); s[[input$row_del]] <- NULL; r$rows <- s; r["at"] <- list(if (length(s)) names(s)[1]); st$put(r) })
    shiny::observeEvent(input$red, { e <- input$red; r <- st$cur(); s <- rows_of(r); w <- s[[e$id]]; if (is.null(w)) return(); if (e$f == "label") w$label <- trimws(as.character(e$v)) else if (e$f == "h") { v <- .gm_num(e$v, 3); if (is.na(v)) return(); w$h <- v } else if (e$f == "reset") w$moved <- list(); s[[e$id]] <- w; r$rows <- s; r$at <- e$id; st$put(r) })
    output$ref_ui <- shiny::renderUI({ r <- st$cur(); ch <- c("The strongest lane" = "max"); if (!is.null(r)) { L <- used(r); L$n <- num(r); L <- L[L$role == "sample", , drop = FALSE]; if (nrow(L)) ch <- c(ch, stats::setNames(L$id, ifelse(nzchar(L$name), paste0(L$n, " · ", L$name), paste("Lane", L$n)))) }; s <- shiny::isolate(input$ref) %||% "max"; shiny::selectInput(ns("ref"), NULL, ch, selected = if (s %in% ch) s else "max", width = "160px", selectize = FALSE) })
    output$show_ui <- shiny::renderUI({ ch <- shows(); s <- shiny::isolate(input$show) %||% "rel"; shiny::selectInput(ns("show"), NULL, ch, selected = if (s %in% ch) s else if ("value" %in% ch) "value" else "rel", width = "165px", selectize = FALSE) })

    # ---- Plots beside the gel ---------------------------------------------------------------------------------------
    chart_df <- shiny::reactive({ d <- results(); if (is.null(d)) return(NULL); d <- d[d$role == "sample", , drop = FALSE]; if (!nrow(d)) return(NULL); d$y <- d[[show()]]; if (show() == "volume") d$y <- ifelse(d$seen, d$y, 0); key <- if (isFALSE(input$avg) || !any(duplicated(d$name[nzchar(d$name)]))) make.unique(d$lab, sep = " ") else ifelse(nzchar(d$name), d$name, as.character(d$n)); d$key <- factor(key, unique(key)); d })
    ylab <- shiny::reactive(switch(show(), rel = { r <- input$ref %||% "max"; d <- results(); k <- match(r, d$id); sprintf("%% of %s", if (is.na(k)) "the strongest lane" else if (nzchar(d$name[k])) d$name[k] else paste("lane", d$n[k])) }, value = names(shows())[match("value", shows())], volume = if (nzchar(ctrl())) "Band volume" else "Band volume", share = "% of everything in the lane"))
    prof_df <- function() { r <- st$cur(); i <- row_id(); b <- boxes()[[i %||% ""]]; if (is.null(b)) return(NULL); k <- match(st$lane() %||% "", b$id); if (is.na(k)) k <- which.max(b$volume); pr <- profs(r)[[k]]; h <- rows()[[i]]$h; m <- input$ground %||% "ball"; g <- if (m == "ball") .gel_ground(pr$y, 3 * h) else if (m == "none") 0 * pr$y else { u <- which(abs(pr$v - b$v[k]) <= h / 2); e <- max(2, length(u) %/% 10); q <- c(seq_len(e), length(u) - seq_len(e) + 1); co <- stats::lm.fit(cbind(1, q), pr$y[u[q]])$coefficients; z <- rep(NA_real_, length(pr$y)); z[u] <- co[1] + co[2] * seq_along(u); z }; d <- results(); list(v = pr$v, y = pr$y, g = g, box = b$v[k] + c(-0.5, 0.5) * h, lab = d$lab[k], lad = { l <- st$ladder_of(r); data.frame(mw = l$mw, v = gel_to_view(r$p, l$x, l$y)$y) }) }
    side <- shiny::reactive(input$side %||% "chart")
    output$side_plot <- shiny::renderPlot({ tok <- cg_tokens(dark()); shiny::validate(shiny::need(!is.null(results()), "The results appear once a band is marked.")); wide <- (session$clientData[[paste0("output_", ns("side_plot"), "_width")]] %||% 340) / 96
      if (side() == "chart") { d <- chart_df(); shiny::validate(shiny::need(!is.null(d) && any(is.finite(d$y)), if (show() == "rel" && !is.null(no_ref())) no_ref() else if (isTRUE(input$loads)) "Type the volumes loaded and the fraction volumes in the table." else "Nothing to show for these lanes.")); .dens_chart(d, ylab(), 9.5, tok, FALSE, wide) } else if (side() == "prof") .dens_profile(prof_df(), 9.5, tok, FALSE) else { f <- std(); shiny::validate(shiny::need(!is.null(f), if (isTRUE(input$std)) "Set at least two lanes to Standard in the table and type their amounts." else "Tick “There are standards on the gel” under Compare the lanes.")); .dens_standard(f, results(), units(), 9.5, tok, FALSE) } }, bg = "transparent", res = 96)

    # ---- The table --------------------------------------------------------------------------------------------------------
    output$dock_sub <- shiny::renderText({ f <- std(); if (!is.null(f)) { if (is.na(f$typical)) "Standard curve from 2 standards: run 4 or more to check it" else sprintf("Standard curve: R² %.3f, hidden standards typically %.0f%% out", f$r2, f$typical) } else if (isTRUE(input$loads)) "Results are for the whole fraction" else "Volumes in thousands · type names in the table" })
    output$tbl <- shiny::renderUI({ st$redraw(); r <- st$cur(); if (is.null(r) || !nrow(r$lanes)) return(shiny::div(class = "ws-empty", shiny::div(shiny::tags$b("No lanes yet"), "Choose the Lanes tool and click each lane."))); d <- results(); L <- r$lanes[order(r$lanes$x), ]; k <- match(L$id, d$id); s <- st$lane(); sd <- isTRUE(input$std); lo <- isTRUE(input$loads); n <- function(...) shiny::tags$td(class = "n", ...); th <- function(x, c = NULL) shiny::tags$th(class = c, x); fm <- function(v, dg = 1) if (length(v) == 1 && is.finite(v)) formatC(v, format = "f", digits = dg, big.mark = ",") else "—"; sg <- function(v) if (length(v) == 1 && is.finite(v)) format(signif(v, 3), big.mark = ",", scientific = FALSE, trim = TRUE) else "—"; roles <- if (sd) GEL_ROLES else GEL_ROLES[GEL_ROLES != "std"]; f <- std()
      shiny::tags$table(class = "gm-tbl", shiny::tags$thead(shiny::tags$tr(th("Lane"), th("Name"), th("This is"), if (sd) th(sprintf("Standard (%s)", units()), "n"), if (lo) th("Loaded (µl)", "n"), if (lo) th("Fraction (ml)", "n"), th("Volume", "n"), if (!is.null(f)) th(sprintf("In the lane (%s)", units()), "n"), if (!is.null(f) && lo) th(sprintf("In the fraction (%s)", units()), "n"), th("% of reference", "n"), th("% of its lane", "n"), th("Note"), th(""))),
        shiny::tags$tbody(lapply(seq_len(nrow(L)), function(i) { l <- L[i, ]; q <- if (!is.null(d) && !is.na(k[i])) d[k[i], ]; smp <- l$role == "sample"; shiny::tags$tr(class = if (identical(l$id, s)) "sel", onclick = .js_event(ns("lane_pick"), sprintf("'%s'", l$id)), shiny::tags$td(i), shiny::tags$td(style = "width:24%", gm_input(ns, l$id, "name", l$name, ph = if (l$role == "ladder") "Ladder" else paste("Lane", i), lab = "Lane name")), shiny::tags$td(style = "width:104px", gm_role(ns, l$id, l$role, if (l$role == "std") GEL_ROLES else roles)),
          if (sd) n(if (l$role == "std") gm_input(ns, l$id, "amount", l$amount, "number", lab = "Amount of standard")), if (lo) n(if (smp) gm_input(ns, l$id, "loaded", l$loaded, "number", lab = "Volume loaded in µl")), if (lo) n(if (smp) gm_input(ns, l$id, "total", l$total, "number", lab = "Volume of the fraction in ml")),
          n(if (is.null(q)) "" else sg(q$volume / 1000)), if (!is.null(f)) n(if (is.null(q)) "" else if (nzchar(q$out)) paste(q$out, sg(f$range[if (q$out == ">") 2 else 1])) else if (q$seen) sg(q$amount) else "—"), if (!is.null(f) && lo) n(if (is.null(q) || !smp) "" else sg(q$whole)), n(if (is.null(q) || !smp) "" else if (!q$seen) "n.d." else shiny::tags$b(fm(q$rel))), n(if (is.null(q)) "" else fm(q$share)), shiny::tags$td(class = if (!is.null(q) && grepl("cut off|needed|standards|control", q$note)) "note-w" else "note-m", if (!is.null(q)) q$note),
          shiny::tags$td(shiny::tags$button(type = "button", class = "nv-x", title = "Remove this lane", `aria-label` = paste("Remove lane", i), onclick = paste0("event.stopPropagation();", .js_event(ns("led"), sprintf("{id:'%s', f:'del'}", l$id))), "×"))) }))) })
    shiny::observeEvent(input$lane_pick, if (!identical(st$lane(), input$lane_pick)) { st$lane(input$lane_pick) })
    output$status <- cm$status("Gels & blots · Densitometry · v2 preview")

    # ---- Exports -------------------------------------------------------------------------------------------------------------
    res_df <- function() { d <- results(); if (is.null(d)) return(data.frame(Note = "No band marked")); f <- std(); o <- data.frame(Lane = d$n, Name = d$name, Type = names(GEL_ROLES)[match(d$role, GEL_ROLES)], Band = row_name(rows(), row_id()), Volume = signif(d$volume, 6), Peak_over_noise = round(d$snr, 1), Cut_off_pct = round(d$cut, 1), stringsAsFactors = FALSE); if (isTRUE(input$std)) o[[paste0("Standard_", gsub("µ", "u", units()))]] <- d$amount_in; if (isTRUE(input$loads)) { o$Loaded_ul <- d$loaded; o$Fraction_ml <- d$total }; if (!is.null(f)) { o[[paste0("In_lane_", gsub("µ", "u", units()))]] <- signif(d$amount, 5); if (isTRUE(input$loads)) o[[paste0("In_fraction_", gsub("µ", "u", units()))]] <- signif(d$whole, 5) }; o$Percent_of_reference <- round(ifelse(d$role == "sample", d$rel, NA), 2); o$Percent_of_lane <- round(d$share, 2); o$Note <- d$note; o }
    output$copy_btn <- shiny::renderUI(cg_copy_button(cpm_tsv(res_df())))
    # ---- The bands as a publication table --------------------------------------------------------
    # Essential is the lane, how strong the band is and how that compares with the reference;
    # full detail keeps every column.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      d <- res_df(); if (is.null(d) || !nrow(d) || (!is.null(d$Note) && ncol(d) == 1)) return(NULL)
      if (identical(style, "full")) return(cg_tbl_from_df(d))
      amt <- grep("^In_lane_", names(d), value = TRUE)[1]
      cg_tbl_from_df(d, cols = c(Lane = "Lane", Name = "Sample", Volume = "Volume",
        if (!is.na(amt)) stats::setNames(sprintf("Amount (%s)", sub("^u", "µ", sub("^In_lane_", "", amt))), amt),
        Percent_of_reference = "% of reference", Percent_of_lane = "% of lane"))
    }
    cg_table_wire(input, output, session, tbl_spec, "densitometry", "Export the table as a figure")

    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename("densitometry", "csv"), content = function(file) utils::write.csv(res_df(), file, row.names = FALSE, na = ""))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename("densitometry", "xlsx"), content = function(file) { r <- st$cur(); f <- std(); s <- rows(); all <- if (length(s)) do.call(rbind, lapply(names(s), function(i) { b <- boxes()[[i]]; L <- used(r); data.frame(Band = row_name(s, i), Lane = num(r), Name = L$name, Volume = signif(b$volume, 6), Peak_over_noise = round(b$snr, 1), Cut_off_pct = round(b$cut, 1)) })) else data.frame(Note = "No band marked"); set <- data.frame(Setting = c("Image", "Data", "Background", "Reference (100%)", "Loading control", "Standard curve", "Results are for", "Exported"), Value = c(r$file %||% "", if (is.null(r)) "" else if (r$kind == "raw") "16-bit, as recorded" else "8-bit picture: strong bands may be cut off", names(DENS_GROUND)[match(input$ground %||% "ball", DENS_GROUND)], ylab_ref(), if (nzchar(ctrl())) row_name(s, ctrl()) else "none", if (is.null(f)) "none" else sprintf("%s, %d standards, R2 %.4f", names(DENS_MODELS)[match(f$model, DENS_MODELS)], f$n, f$r2), if (isTRUE(input$loads)) "the whole fraction" else "what was loaded", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
      wb <- openxlsx::createWorkbook(); b <- openxlsx::createStyle(textDecoration = "bold"); for (n in c("Results", "All bands", if (!is.null(f)) "Standards", "Settings")) { openxlsx::addWorksheet(wb, n); openxlsx::writeData(wb, n, switch(n, Results = res_df(), "All bands" = all, Standards = stats::setNames(data.frame(f$points$amount, f$points$volume, round(f$points$hidden, 3), round(f$points$error, 1)), c(paste0("Amount_", units()), "Volume", "Predicted_when_hidden", "Error_pct")), set), headerStyle = b) }; openxlsx::saveWorkbook(wb, file, overwrite = TRUE) })
    ylab_ref <- function() { d <- results(); k <- match(input$ref %||% "max", d$id); if (is.na(k)) "the strongest lane" else d$lab[k] }
    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export figure", show_range = FALSE, size = c(120, 80), hint = "Drawn white with black axes.", extra = pp_fld("Show", shiny::selectInput(ns("exp_what"), NULL, c("The chart" = "chart", "The gel, with its boxes" = "gel", "The gel over the chart" = "both", "The lane profile" = "prof", if (!is.null(std())) c("The standard curve" = "std")), selected = switch(side(), prof = "prof", std = if (!is.null(std())) "std" else "chart", "chart"), width = "220px", selectize = FALSE)))))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(filename = function() ts_filename(paste0("densitometry_", input$exp_what %||% "chart"), input$exp_fmt %||% "tiff"), content = function(file) { r <- st$cur(); d <- chart_df(); if (is.null(d)) stop("No band marked."); pt <- as.numeric(input$exp_pt %||% 8); w <- as.numeric(input$exp_w %||% 120) / 25.4; tok <- cg_tokens(FALSE); gel <- function() gm_gel_plot(st$px[[r$id]]$img, r, Filter(function(m) m$k != "box" || m$id == row_id(), marks()), pt); ch <- function() .dens_chart(d, ylab(), pt, tok, TRUE, w)
      export_save(file, switch(input$exp_what %||% "chart", gel = gel(), prof = .dens_profile(prof_df(), pt, tok, TRUE), std = .dens_standard(std(), results(), units(), pt, tok, TRUE), both = patchwork::wrap_plots(patchwork::wrap_elements(full = gel()), patchwork::wrap_elements(full = ch()), ncol = 1, heights = c(1.3, 1)), ch()), input); shiny::removeModal() })
    shiny::reactive(list(results = results(), rows = rows(), boxes = boxes(), std = std(), chart = chart_df()))
  })
}

# ---- Figures -----------------------------------------------------------------------------------------
.dens_chart <- function(d, ylab, pt, tok, export, wide) {
  ink <- if (export) "black" else tok$ink; q <- do.call(rbind, lapply(split(d, d$key, drop = TRUE), function(g) { v <- g$y[is.finite(g$y)]; data.frame(key = g$key[1], y = if (length(v)) mean(v) else NA, sd = if (length(v) > 1) stats::sd(v) else NA, n = length(v), cut = any(g$cut > 1, na.rm = TRUE), seen = any(g$seen), out = c(setdiff(if (is.null(g$out)) "" else g$out[!is.finite(g$y)], ""), "")[1]) })); q$y[nzchar(q$out)] <- NA; q$sd[nzchar(q$out)] <- NA; q <- q[order(q$key), ]; n <- nrow(q); q$x <- seq_len(n); hi <- max(c(q$y + ifelse(is.finite(q$sd), q$sd, 0), d$y), na.rm = TRUE); if (!is.finite(hi) || hi <= 0) hi <- 1
  slot <- .qc_slot(n, wide, pt); ax <- .qc_x(as.character(q$key), slot, pt, export); lab <- ifelse(q$out == ">", "high", ifelse(q$out == "<", "low", "")); lab <- ifelse(!is.finite(q$y), lab, ifelse(!q$seen, "n.d.", if (hi >= 20) sprintf("%.0f", q$y) else format(signif(q$y, 2), trim = TRUE, drop0trailing = TRUE))); fit <- min(1, slot / .qc_w("888", pt * 0.95)); d$x <- match(d$key, q$key); P <- d[d$key %in% q$key[q$n > 1] & is.finite(d$y), , drop = FALSE]
  g <- ggplot2::ggplot(q[is.finite(q$y), ]) + ggplot2::geom_col(ggplot2::aes(x, y), width = 0.66, fill = ifelse(q$cut[is.finite(q$y)], if (export) "grey75" else tok$ink3, tok$data[1]), colour = ink, linewidth = 0.35)
  if (any(is.finite(q$sd))) g <- g + ggplot2::geom_errorbar(data = q[is.finite(q$sd), ], ggplot2::aes(x = x, ymin = pmax(0, y - sd), ymax = y + sd), width = 0.18, colour = ink, linewidth = 0.4)
  if (nrow(P)) g <- g + ggplot2::geom_point(data = P, ggplot2::aes(x, y), shape = 21, fill = if (export) "white" else tok$surface, colour = ink, size = pt * 0.16, stroke = 0.4)
  if (fit >= 0.55) g <- g + ggplot2::geom_text(data = data.frame(x = q$x, y = ifelse(is.finite(q$y), q$y, 0) + ifelse(is.finite(q$sd), q$sd, 0) + 0.025 * hi, l = lab), ggplot2::aes(x, y, label = l), vjust = 0, size = fit * pt * 0.92 / ggplot2::.pt, colour = ink)
  g + ggplot2::scale_x_continuous(breaks = q$x, labels = ax$lab, limits = c(0.45, n + 0.55), expand = c(0, 0)) + ggplot2::scale_y_continuous(limits = c(0, 1.12 * hi), expand = c(0, 0), breaks = scales::breaks_extended(5)) + ggplot2::labs(y = ylab, caption = if (any(q$cut) || any(nzchar(q$out))) paste(c(if (any(q$cut)) "Grey: part of the band is cut off, so it reads low", if (any(nzchar(q$out))) paste0(paste(c(if (any(q$out == ">")) "high", if (any(q$out == "<")) "low"), collapse = ", "), ": outside the standards")), collapse = "\n")) + cpm_theme(pt, tok, export) + ax$theme + ggplot2::theme(plot.margin = ggplot2::margin(6, 6, 4, 4 + 72 * ax$left), plot.caption = ggplot2::element_text(size = pt * 0.85, hjust = 0, colour = if (export) "grey30" else tok$ink3))
}
.dens_profile <- function(p, pt, tok, export) {
  ink <- if (export) "black" else tok$ink; d <- data.frame(v = p$v, y = p$y, g = p$g); u <- d$v >= p$box[1] & d$v <= p$box[2] & is.finite(d$g); l <- p$lad[is.finite(p$lad$v), ]; col <- tok$data[3]; r <- range(d$y); ax <- if (nrow(l) >= 3) ggplot2::scale_x_continuous(breaks = l$v, labels = format(l$mw, trim = TRUE, drop0trailing = TRUE), expand = c(0.01, 0)) else ggplot2::scale_x_continuous(expand = c(0.01, 0))
  ggplot2::ggplot(d, ggplot2::aes(v, y)) + ggplot2::geom_ribbon(data = d[u, ], ggplot2::aes(ymin = g, ymax = pmax(g, y)), fill = col, alpha = 0.35) + ggplot2::geom_vline(xintercept = p$box, linewidth = 0.3, linetype = "22", colour = col) + ggplot2::geom_line(data = d[is.finite(d$g), ], ggplot2::aes(y = g), colour = if (export) "grey45" else tok$ink3, linewidth = 0.35) + ggplot2::geom_line(colour = ink, linewidth = 0.05 * pt) + ax + ggplot2::scale_y_continuous(limits = r + c(-0.02, 0.06) * diff(r), expand = c(0, 0), labels = scales::label_comma()) + ggplot2::labs(x = if (nrow(l) >= 3) "Ladder (kDa)" else "Distance run (px)", y = "Signal", title = paste("Lane", p$lab)) + cpm_theme(pt, tok, export) + ggplot2::theme(plot.title = ggplot2::element_text(size = pt, face = "bold", colour = ink), axis.text.x = ggplot2::element_text(angle = if (nrow(l) >= 3) 90 else 0, vjust = 0.5, hjust = if (nrow(l) >= 3) 1 else 0.5, size = pt * 0.85))
}
.dens_standard <- function(f, d, unit, pt, tok, export) {
  ink <- if (export) "black" else tok$ink; lg <- f$model == "power"; s <- d[d$role == "sample" & d$seen & is.finite(d$amount), , drop = FALSE]; a <- range(c(f$range, s$amount)); a <- pmax(a, f$range[1] / 5); q <- if (lg) 10^seq(log10(a[1]), log10(a[2]), length.out = 100) else seq(0, a[2], length.out = 100); C <- data.frame(a = q, v = f$signal(q) / 1000); C <- C[C$v > 0, ]
  g <- ggplot2::ggplot() + ggplot2::geom_line(data = C, ggplot2::aes(a, v), colour = ink, linewidth = 0.05 * pt); if (nrow(s)) g <- g + ggplot2::geom_point(data = transform(s, v = f$signal(amount) / 1000), ggplot2::aes(amount, v), shape = 23, fill = tok$data[3], colour = if (export) "black" else tok$surface, size = pt * 0.26, stroke = 0.35)
  g <- g + ggplot2::geom_point(data = transform(f$points, v = volume / 1000), ggplot2::aes(amount, v), shape = 21, fill = if (export) "white" else tok$surface, colour = tok$data[2], size = pt * 0.27, stroke = 0.7); if (lg) g <- g + ggplot2::scale_x_log10(labels = function(x) format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)) + ggplot2::scale_y_log10(labels = scales::label_comma())
  g + ggplot2::labs(x = sprintf("Amount (%s)", unit), y = "Band volume", title = sprintf("R² %.3f", f$r2)) + cpm_theme(pt, tok, export) + ggplot2::theme(plot.title = ggplot2::element_text(size = pt, colour = ink, face = "plain"))
}
