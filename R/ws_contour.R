################################################################################
#  ws_contour.R  --  Titration contour workspace (Dec 2026 redesign)
################################################################################
#
#  dF/dT as a heatmap, with the Tm on top: against ligand concentration (a titration),
#  or one column per protein and condition (a panel, such as mutants with and without GDP). Replaces mod_cpm_contour.R, which needed two tables made
#  by hand (dF/dT of every repeat, and their Tm values).
#
#    Navigator    the runs of a titration, one per repeat, opened together, and
#                 the ligand on its own if it was melted in another run
#    Plot         Tm against concentration | Heatmap | Check the Tm
#    Tables       Concentrations (mean ± error) and Samples
#    Properties   the titration, the selected sample, the Tm, the heatmap
#
#  From the files to the figure
#    1. The protein, ligand and concentration come from the sample names.
#       .ct_series() finds the titrations: samples of one protein that differ only
#       in the amount of one ligand. The protein without it is the zero.
#    2. The repeats of a concentration are averaged, then each average is scaled
#       from 0 to 1 over the temperatures shown.
#    3. Tm: each repeat's peaks are found the way the RotorGene software finds them
#       (cpm_peaks()), one is chosen by the rule set in Properties, and the repeats
#       are averaged. Under "Check the Tm" a click on another peak chooses it.
#
#    4. The ligand on its own is drawn beside the titration, and its melt is never
#       taken for the protein's Tm. It is found by name, in the titration's own runs
#       or in files opened with "Ligand alone…". alone() picks the amount nearest the
#       titration's highest, unless another is chosen, and .ct_lig_tm() its melt.
#
#  A panel has the same columns and the same Tm. Its columns come from grid(): the
#  proteins and conditions ticked under Names. Its shifts are worked out as in the QC
#  tool: each sample against the same protein's standard in the same run.
#
#  The old tables still open: a table of dF/dT with repeated sample names, and a
#  table of Tm values (Properties, Tm).
#
################################################################################

CT_PALETTES <- c("Greys (white to black)" = "grayscale", "Inferno" = "inferno", "Magma" = "magma", "Viridis" = "viridis", "Plasma" = "plasma", "Blue, white, red" = "RdBu", "Yellow, orange, red" = "YlOrRd")
CT_TM_COLOURS <- c("Cyan" = "#06B6D4", "Bright cyan" = "#00E5FF", "Magenta" = "#E91E63", "Yellow" = "#FACC15", "Lime" = "#84CC16", "Orange" = "#F97316", "Red" = "#EF4444", "Blue" = "#0072B2", "White" = "#FFFFFF", "Black" = "#000000")
CT_LIG_COLOURS <- c("Same as the heatmap" = "auto", "Red" = "#E41A1C", "Blue" = "#377EB8", "Green" = "#4DAF4A", "Purple" = "#984EA3", "Orange" = "#FF7F00", "Teal" = "#1B9E77", "Magenta" = "#E7298A")
CT_UNITS <- c("nM" = 1e-3, "µM" = 1, "mM" = 1e3, "M" = 1e6)
CT_RULES <- c("Main peak" = "main", "Hottest large peak" = "hot", "Coolest large peak" = "cool")
.ct_palette <- function(name, n = 256) switch(name %||% "grayscale",
  inferno = scales::viridis_pal(option = "inferno")(n), magma = scales::viridis_pal(option = "magma")(n), viridis = scales::viridis_pal(option = "viridis")(n), plasma = scales::viridis_pal(option = "plasma")(n),
  RdBu = rev(grDevices::hcl.colors(n, "RdBu")), YlOrRd = rev(grDevices::hcl.colors(n, "YlOrRd")), grDevices::colorRampPalette(c("#FFFFFF", "#000000"))(n))

# ---- Finding the titrations ------------------------------------------------------------
# What was added to a sample, with the user's own ligand and concentration if given.
.ct_parts <- function(s) {
  a <- if (s$role == "sample") cpm_additives(s$cond) else if (s$role == "lig") cpm_additives(paste("+", s$name)) else cpm_additives("Standard")
  if (s$role == "lig" && !nrow(a)) a <- cpm_additives(paste("+", s$name, "ligand"))                # only an amount was typed
  if (is.na(s$lig) && is.na(s$um)) return(a)
  if (!nrow(a)) return(data.frame(name = if (is.na(s$lig)) "ligand" else s$lig, um = s$um))
  i <- which(is.finite(a$um)); i <- if (length(i)) i[1] else 1L
  if (!is.na(s$lig)) { j <- match(cpm_key(s$lig), cpm_key(a$name)); if (!is.na(j)) i <- j else a$name[i] <- s$lig }
  if (!is.na(s$um)) a$um[i] <- s$um
  a
}
.ct_text <- function(a) if (nrow(a)) paste(sort(ifelse(is.finite(a$um), sprintf("%s %s", .ct_conc(a$um), a$name), a$name)), collapse = " + ") else ""
# "0.1 µM", "1 mM": the unit that reads best.
.ct_conc <- function(um) vapply(um, function(v) if (!is.finite(v)) "" else if (v == 0) "0" else { u <- if (v >= 1e6) "M" else if (v >= 1000) "mM" else if (v < 0.01) "nM" else "µM"; paste(format(signif(v / CT_UNITS[[u]], 4), scientific = FALSE, drop0trailing = TRUE), u) }, "", USE.NAMES = FALSE)

# How well a name fits the ligand: 2 the same, 1 with something added ("Ligand2 - 12MNG"), 0 another one.
.ct_fit <- function(name, ligand) ifelse(cpm_key(name) == cpm_key(ligand), 2, ifelse(grepl(.cpm_rx(ligand, TRUE), cpm_clean(name), ignore.case = TRUE, perl = TRUE), 1, 0))
# -> list of list(key, label, prot, ligand, others, members (id, um)), the fullest first.
.ct_series <- function(S) {
  P <- lapply(S, .ct_parts); C <- list()
  for (id in names(S)) if (S[[id]]$role == "sample") { a <- P[[id]]; for (i in which(is.finite(a$um))) {
    o <- .ct_text(a[-i, , drop = FALSE]); k <- paste(S[[id]]$prot, cpm_key(a$name[i]), cpm_cond_key(o), sep = "\r")
    if (is.null(C[[k]])) C[[k]] <- list(key = k, prot = S[[id]]$prot, ligand = a$name[i], others = o, members = data.frame(id = character(0), um = numeric(0)))
    C[[k]]$members <- rbind(C[[k]]$members, data.frame(id = id, um = a$um[i]))
  } }
  C <- lapply(C, function(x) {                       # the zero: the same protein, with the same other additions, without the ligand
    z <- names(Filter(function(id) { s <- S[[id]]; s$prot == x$prot && if (s$role == "std") !nzchar(x$others) else s$role == "sample" && nzchar(x$others) && cpm_cond_key(.ct_text(P[[id]])) == cpm_cond_key(x$others) }, stats::setNames(names(S), names(S))))
    z <- setdiff(z, x$members$id); if (length(z)) x$members <- rbind(data.frame(id = z, um = 0), x$members); x$n <- length(unique(x$members$um))
    x$label <- paste0(x$prot, if (nzchar(x$others)) paste(" +", x$others), " · ", x$ligand); x })
  C <- Filter(function(x) x$n >= 3 || (x$n == 2 && all(x$members$um > 0)), C); if (!length(C)) return(list())
  C[order(-vapply(C, `[[`, 0L, "n"), -vapply(C, function(x) nrow(x$members), 0L))]
}

# ---- Averages and Tm ------------------------------------------------------------------------
# Average dF/dT of some samples on the first one's temperatures, scaled 0 to 1.
.ct_average <- function(S, R, ids, lo, hi) {
  T <- R[[S[[ids[1]]]$run]]$T; T <- T[T >= lo & T <= hi]
  Y <- vapply(ids, function(id) { r <- R[[S[[id]]$run]]; stats::approx(r$T, r$Y[, S[[id]]$col], T)$y }, numeric(length(T))); Y <- matrix(Y, length(T)); m <- rowMeans(Y, na.rm = TRUE)
  e <- if (ncol(Y) > 1) apply(Y, 1, stats::sd, na.rm = TRUE) / sqrt(ncol(Y)) else rep(NA_real_, length(T)); r <- range(m, finite = TRUE)
  data.frame(T = T, mean = m, sem = e, norm = if (diff(r) > 0) (m - r[1]) / diff(r) else 0)
}
# Which of a trace's peaks is the protein's Tm. Large peaks are at least a third as tall
# as the tallest one in the range. skip: the ligand's own melt, left out.
.ct_choose <- function(p, rule, lo, hi, skip = NA_real_) {
  q <- p[p$above & p$T >= lo & p$T <= hi, , drop = FALSE]; if (is.finite(skip)) q <- q[abs(q$T - skip) > 2.5, , drop = FALSE]
  if (!nrow(q)) return(NA_real_); if (rule == "main") return(q$T[which.max(q$out)])
  q <- q[q$h >= max(q$h) / 3 | q$h == max(q$h), , drop = FALSE]; if (rule == "cool") min(q$T) else max(q$T)
}
# Where a ligand melts on its own, from its wells' traces (y) and peaks (p), or NA. A weak
# ligand has only small bumps from the background, and leaving those out could take away
# the protein's real peak. So the melt must be most of what is in the well: at least half
# its signal from top to bottom (0.55 to 0.9 for the lab's nanobodies, up to 0.4 for
# bumps), and not tiny beside the protein's peaks (ref). Most of the wells must agree.
.ct_lig_tm <- function(y, p, ref = 0) {
  t <- unlist(Map(function(y, p) { a <- p[p$above, , drop = FALSE]; k <- which.max(a$out); if (length(k) && a$out[k] >= 0.5 * diff(range(y, finite = TRUE)) && a$out[k] >= 0.05 * ref) a$T[k] }, y, p))
  if (!length(t)) return(NA_real_); k <- abs(t - stats::median(t)) <= 3; if (mean(k) > 0.5) mean(t[k]) else NA_real_
}
# A table of Tm values made by hand: concentration first, then the repeats.
.ct_read_tm <- function(path) {
  x <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM"); if (ncol(x) < 2) stop("It needs a column of concentrations and at least one of Tm values.")
  h <- tolower(names(x)[1]); u <- if (grepl("nm\\b", h)) 1e-3 else if (grepl("[uµμ]m\\b|micromolar", h)) 1 else if (grepl("mm\\b|millimolar", h)) 1e3 else if (grepl("\\(m\\)|\\bmolar\\b", h)) 1e6 else 1
  um <- suppressWarnings(as.numeric(x[[1]])) * u; V <- suppressWarnings(vapply(x[-1], as.numeric, numeric(nrow(x)))); V <- matrix(V, nrow(x)); k <- is.finite(um) & rowSums(is.finite(V)) > 0
  if (!any(k)) stop("No numbers found in it."); list(um = um[k], V = V[k, , drop = FALSE])
}


# ==== UI ===========================================================================
contour_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  only <- function(what, ...) shiny::conditionalPanel(sprintf("(input.plot == 'panel') == %s", if (what == "panel") "true" else "false"), ns = ns, style = if (what == "panel") "display:none", ...)
  toolbar <- shiny::tagList(
    cpm_switch(ns, "view", c("Heatmap with Tm" = "tm", "Heatmap" = "heat", "Check the Tm" = "check"), "View"),
    shiny::span(class = "hint", shiny::textOutput(ns("plot_hint"), inline = TRUE)),
    shiny::div(class = "r",
      shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"),
      shiny::downloadButton(ns("dl_avg"), "Averages CSV", class = "cg-btn")))
  props <- shiny::tagList(
    pp_group("What to plot",
      pp_fld("Plot", shiny::selectInput(ns("plot"), NULL, c("A titration" = "tit", "A panel" = "panel"), width = "130px", selectize = FALSE)),
      only("tit", shiny::uiOutput(ns("series_ui"))),
      only("panel", shiny::div(class = "hint", "Proteins and conditions side by side, such as mutants with and without GDP. Tick the ones to show below."),
        pp_fld("Grouped by", shiny::selectInput(ns("by"), NULL, c("Protein" = "prot", "Condition" = "cond"), width = "130px", selectize = FALSE))),
      pp_fld("Error bars", shiny::selectInput(ns("err"), NULL, c("SEM" = "sem", "SD" = "sd"), width = "110px", selectize = FALSE))),
    pp_group("Names", shiny::uiOutput(ns("names_ui"))),
    pp_group("Selected sample", shiny::uiOutput(ns("sample_editor"))),
    pp_group("Tm",
      pp_fld("Use the", shiny::selectInput(ns("rule"), NULL, CT_RULES, width = "170px", selectize = FALSE)),
      pp_fld("Between (°C)", .akta_range_inputs(ns("tm_lo"), ns("tm_hi"), 40, 80, "Tm")),
      shiny::div(class = "hint", shiny::textOutput(ns("tm_note"), inline = TRUE)),
      pp_fld("Peak threshold", shiny::numericInput(ns("th"), NULL, NA, step = 0.05)),
      shiny::div(class = "hint", "Blank uses each run's own, as the RotorGene software."),
      only("tit", shiny::uiOutput(ns("tm_file_ui")))),
    pp_group("Heatmap",
      pp_fld("Colours", shiny::selectInput(ns("palette"), NULL, CT_PALETTES, width = "170px", selectize = FALSE)),
      pp_fld("Temperatures (°C)", .akta_range_inputs(ns("t_lo"), ns("t_hi"), "all", "all", "Temperature")),
      shiny::div(class = "hint", "Each column is scaled from 0 to 1 over these temperatures."),
      shiny::sliderInput(ns("cut"), "Leave blank below", min = 0, max = 0.95, value = 0, step = 0.05, width = "100%"),
      pp_fld("Columns", shiny::selectInput(ns("cols"), NULL, c("Separate" = "gap", "Joined" = "join"), width = "110px", selectize = FALSE)),
      shiny::checkboxInput(ns("bar"), "Colour scale", TRUE)),
    pp_group("Tm line and axes",
      only("tit", shiny::checkboxInput(ns("line"), "Tm line", TRUE)),
      only("panel", shiny::checkboxInput(ns("pan_shift"), "ΔTm above the columns", TRUE), shiny::checkboxInput(ns("pan_line"), "Join the Tm within each group", FALSE)),
      shiny::checkboxInput(ns("dots"), "Each repeat", TRUE),
      shiny::checkboxInput(ns("heat_tm"), "Tm on the heatmap view too", FALSE),
      pp_fld("Colour", shiny::selectInput(ns("tm_col"), NULL, CT_TM_COLOURS, width = "130px", selectize = FALSE)),
      only("tit", pp_fld("Concentrations as", shiny::selectInput(ns("xlab"), NULL, c("Log values" = "log", "Amounts" = "conc"), width = "130px", selectize = FALSE)),
        pp_fld("Unit", shiny::selectInput(ns("unit"), NULL, names(CT_UNITS), selected = "µM", width = "90px", selectize = FALSE))),
      pp_fld("Axis title", shiny::textInput(ns("x_title"), NULL, "", placeholder = "automatic", width = "150px")),
      pp_fld("Figure title", shiny::textInput(ns("title"), NULL, "", placeholder = "none", width = "150px"))),
    pp_group("Ligand alone",
      shiny::checkboxInput(ns("lig"), "Show it beside the others", TRUE),
      shiny::uiOutput(ns("lig_ui")),
      pp_fld("Colour", shiny::selectInput(ns("lig_col"), NULL, CT_LIG_COLOURS, width = "170px", selectize = FALSE)))
  )
  ws_layout(
    nav = cpm_nav_ui(ns, "Open the RotorGene files of all the repeats together. Ticked samples are used.",
      add = shiny::div(class = "nv-open add", title = "Runs with only the ligand in them, such as a nanobody without the protein",
        shiny::fileInput(ns("lig_file"), NULL, accept = ".csv", multiple = TRUE, buttonLabel = "Ligand alone…", placeholder = "optional"))),
    toolbar = toolbar,
    plot = shiny::div(class = "ct-area", id = ns("area"),
      shiny::uiOutput(ns("verdict"), class = "dcv-verdict"),
      shiny::conditionalPanel("input.view != 'check'", ns = ns, class = "ct-plot",
        shiny::plotOutput(ns("main"), height = "100%", hover = shiny::hoverOpts(ns("hover"), delay = 80, delayType = "throttle", nullOutside = TRUE))),
      shiny::conditionalPanel("input.view == 'check'", ns = ns, class = "ct-plot scroll", style = "display:none", shiny::uiOutput(ns("check_box")))),
    dock_title = "Tm",
    dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(
      cpm_switch(ns, "tab", c("Averages" = "conc", "Samples" = "smp"), "Table"),
      shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"),
      cg_table_button(ns)),
    dock = shiny::tagList(
      shiny::conditionalPanel("input.tab != 'smp'", ns = ns, reactable::reactableOutput(ns("conc_tbl"))),
      shiny::conditionalPanel("input.tab == 'smp'", ns = ns, style = "display:none", reactable::reactableOutput(ns("smp_tbl")))),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server ===========================================================================
contour_ws_server <- function(id, dark = shiny::reactive(FALSE), share = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    tm_file <- shiny::reactiveVal(NULL)          # a Tm table: list(name, um, V)
    # The example's ligand melts at 72 °C on its own, so its Tm is looked for below 66,
    # and where the unshifted protein is still there the shifted peak is the one wanted.
    tm_rule <- function(rule, hi) { shiny::updateSelectInput(session, "rule", selected = rule); shiny::updateNumericInput(session, "tm_hi", value = hi); tm_file(NULL) }
    store <- cpm_store(input, session, "contour", "Titration contour", extra = list(tm = NA_real_, lig = NA_character_, um = NA_real_), share = share, ligands = TRUE,
      example = function() Filter(Negate(is.null), lapply(1:3, function(k) { p <- cpm_example_path(sprintf("cpm_contour_rep%d.csv", k)); if (!is.null(p)) list(path = p, name = sprintf("Ligand repeat %d.csv", k)) })),
      opened = function(replaced) {
        if (replaced) { tm_rule("main", ""); pan(pan0) } else tm_file(NULL)
        n <- length(found()$prot); if (n && (!length(series()) || (replaced && n >= 3))) shiny::updateSelectInput(session, "plot", selected = "panel") else if (replaced) shiny::updateSelectInput(session, "plot", selected = "tit")     # nothing titrated, or many proteins: a panel
      })
    runs <- store$runs; smp <- store$smp; sel <- store$sel; active <- store$active
    # The panel: the order of the proteins and conditions, the proteins left out, the
    # conditions shown (NULL: automatic) and what the standard is called.
    pan0 <- list(prot = character(0), cond = character(0), off = character(0), on = NULL, std = "Standard"); pan <- shiny::reactiveVal(pan0)
    example <- function() { tm_rule("hot", 66); pan(pan0); shiny::updateSelectInput(session, "plot", selected = "tit") }
    shiny::observeEvent(input$load_example, example(), ignoreInit = TRUE)
    shiny::observeEvent(input$clear, {
      for (i in c("t_lo", "t_hi", "tm_lo")) shiny::updateNumericInput(session, i, value = ""); shiny::updateNumericInput(session, "th", value = NA)
      for (i in list(c("err", "sem"), c("palette", "grayscale"), c("cols", "gap"), c("tm_col", "#06B6D4"), c("xlab", "log"), c("unit", "µM"), c("lig_col", "auto"), c("lig_um", ""), c("by", "prot"))) shiny::updateSelectInput(session, i[1], selected = i[2])
      for (i in c("bar", "line", "dots", "lig", "pan_shift")) shiny::updateCheckboxInput(session, i, value = TRUE); for (i in c("heat_tm", "pan_line")) shiny::updateCheckboxInput(session, i, value = FALSE)
      shiny::updateSliderInput(session, "cut", value = 0); for (i in c("x_title", "title")) shiny::updateTextInput(session, i, value = "")
      example(); store$load_example()
    }, ignoreInit = TRUE)
    start <- shiny::observe({ start$destroy(); tryCatch({ example(); store$load_example() }, error = function(e) message("[Contour] example load failed: ", conditionMessage(e))) })

    # ---- Settings ------------------------------------------------------------------------
    range_t <- shiny::debounce(shiny::reactive({
      lo <- cpm_num(input$t_lo); hi <- cpm_num(input$t_hi); lo <- if (is.finite(lo)) lo else -Inf; hi <- if (is.finite(hi)) hi else Inf; if (hi - lo < 10) c(-Inf, Inf) else c(lo, hi) }), 500)
    range_tm <- shiny::debounce(shiny::reactive({
      lo <- cpm_num(input$tm_lo); hi <- cpm_num(input$tm_hi); lo <- if (is.finite(lo)) lo else 40; hi <- if (is.finite(hi)) hi else 80; if (hi - lo < 3) c(40, 80) else c(lo, hi) }), 500)
    typed_th <- shiny::debounce(shiny::reactive(cpm_num(input$th)), 500)

    # ---- What is plotted ---------------------------------------------------------------------
    panel <- shiny::reactive(identical(input$plot, "panel"))
    series <- shiny::reactive(.ct_series(active()))
    cur <- shiny::reactive({ s <- series(); if (!length(s)) return(NULL); k <- input$series %||% ""; if (k %in% names(s)) s[[k]] else s[[1]] })
    cond_of <- function(s) if (s$role == "std") "Standard" else if (is.na(s$lig) && is.na(s$um)) s$cond else paste("+", .ct_text(.ct_parts(s)))
    # The proteins and conditions in the ticked samples, in the order chosen. To begin with a
    # panel has the standard and the condition that most of the proteins were tried with.
    found <- shiny::reactive({
      S <- Filter(function(s) s$role != "lig", active()); o <- pan(); p <- vapply(S, `[[`, "", "prot"); cc <- vapply(S, cond_of, ""); ord <- function(u, first) c(intersect(first, u), setdiff(u, first))
      pu <- unique(unname(p)); pu <- ord(pu[order(!grepl("\\b(WT|wild)", pu, ignore.case = TRUE))], o$prot); cu <- unique(unname(cc)); cu <- ord(cu[order(cu != "Standard")], o$cond); x <- setdiff(cu, "Standard"); np <- vapply(x, function(k) length(unique(p[cc == k])), 0L)
      list(id = names(S), p = unname(p), c = unname(cc), prot = pu, cond = cu, on_prot = setdiff(pu, o$off), on_cond = intersect(cu, if (is.null(o$on)) c("Standard", x[which.max(np)]) else o$on))
    })
    # The columns of a panel: g is the group a column is in, h what it is within the group.
    grid <- shiny::reactive({
      f <- found(); by <- if (identical(input$by, "cond")) "cond" else "prot"; G <- if (by == "cond") f$on_cond else f$on_prot; H <- if (by == "cond") f$on_prot else f$on_cond; nm <- function(x) ifelse(x == "Standard", pan()$std, x); at <- m <- NULL
      for (g in G) for (h in H) { pr <- if (by == "cond") h else g; co <- if (by == "cond") g else h; i <- f$id[f$p == pr & f$c == co]; if (!length(i)) next
        k <- NROW(at) + 1L; at <- rbind(at, data.frame(k = k, um = NA_real_, name = paste(pr, nm(co)), zero = co == "Standard", prot = pr, cond = co, g = nm(g), h = nm(h), stringsAsFactors = FALSE)); m <- rbind(m, data.frame(id = i, um = NA_real_, k = k, stringsAsFactors = FALSE)) }
      if (!is.null(at)) list(at = at, m = m)
    })
    # The columns, and the samples in each: at (one row per column) and m (one per sample).
    plan <- shiny::reactive({
      if (panel()) return(grid()); c0 <- cur(); if (is.null(c0)) return(NULL); m <- c0$members[order(c0$members$um), , drop = FALSE]; u <- sort(unique(m$um))
      list(at = data.frame(k = seq_along(u), um = u, name = ifelse(u == 0, paste("no", c0$ligand), .ct_conc(u)), zero = u == 0, prot = c0$prot, cond = ifelse(u == 0, "Standard", paste("+", .ct_conc(u), c0$ligand)), stringsAsFactors = FALSE), m = data.frame(id = m$id, um = m$um, k = match(m$um, u), stringsAsFactors = FALSE))
    })
    peaks <- shiny::reactive({
      R <- runs(); S <- smp(); t <- typed_th(); th <- vapply(R, function(r) if (is.finite(t)) t else cpm_threshold(r, vapply(Filter(function(s) s$run == r$id && !nzchar(s$flag), S), `[[`, 0L, "col")), 0)
      lapply(active(), function(s) { r <- R[[s$run]]; cpm_peaks(r$T, r$Y[, s$col], th[[s$run]]) })
    })
    # ---- The ligand on its own, and the Tm -----------------------------------------------------
    # The ligand whose column can be shown: the titrated one, or the first in a panel that was
    # also melted on its own. top: the highest amount it was used at.
    ligs <- shiny::reactive(Filter(function(s) s$role == "lig", active()))
    target <- shiny::reactive({
      pl <- plan(); if (is.null(pl)) return(NULL); if (!panel()) return(list(ligand = cur()$ligand, all = cur()$ligand, top = max(pl$m$um)))
      A <- do.call(rbind, lapply(active()[pl$m$id], .ct_parts)); n <- A$name[!duplicated(cpm_key(A$name))]; L <- unlist(lapply(ligs(), function(s) .ct_parts(s)$name)); hit <- vapply(n, function(x) any(.ct_fit(L, x) > 0), TRUE)
      g <- c(n[hit], n, "")[1]; u <- A$um[cpm_key(A$name) == cpm_key(g)]; u <- u[is.finite(u)]; list(ligand = g, all = n, top = if (length(u)) max(u) else NA_real_)
    })
    # Its samples, the amount shown (um) and the wells it is the average of (ids). The
    # automatic amount is the one nearest the highest it was used at. Where it melts (tm)
    # comes from the highest amount with a clear melt (tm_um), so it doesn't depend on the
    # amount shown. clear: is there a melt in the wells shown?
    alone <- shiny::reactive({
      g <- target(); L <- ligs(); if (is.null(g) || !length(L)) return(NULL); P <- peaks(); S <- active(); R <- runs(); A <- lapply(L, .ct_parts)
      f <- vapply(A, function(a) max(0, .ct_fit(a$name, g$ligand)), 0); k <- f > 0 & f == max(f); if (!any(k)) return(NULL)
      m <- data.frame(id = names(L)[k], um = vapply(A[k], function(a) a$um[which.max(.ct_fit(a$name, g$ligand))], 0), stringsAsFactors = FALSE); u <- sort(unique(m$um[is.finite(m$um) & m$um > 0]))
      auto <- if (!length(u)) NA_real_ else if (is.finite(g$top)) u[which.min(abs(log(u / g$top)))] else max(u); pick <- cpm_num(input$lig_um); j <- which(abs(u - pick) <= 1e-6 * u); use <- if (length(j)) u[j[1]] else auto
      at <- function(v) if (is.finite(v)) m$id[is.finite(m$um) & m$um == v] else m$id; ids <- at(use)
      ref <- stats::median(vapply(plan()$m$id, function(i) { p <- P[[i]]; max(0, p$out[p$above]) }, 0))
      melt <- function(ids) .ct_lig_tm(lapply(ids, function(i) R[[S[[i]]$run]]$Y[, S[[i]]$col]), P[ids], ref); v <- if (length(u)) rev(u) else NA_real_; t <- vapply(v, function(x) melt(at(x)), 0); k <- which(is.finite(t))[1]
      list(members = m, amounts = u, auto = auto, um = use, ids = ids, tm = t[k], tm_um = v[k], clear = is.finite(melt(ids)))
    })
    choose <- function(id, skip = NA_real_) { rg <- range_tm(); .ct_choose(peaks()[[id]], input$rule %||% "main", rg[1], rg[2], skip) }
    # The ligand's melt is left out when a protein's Tm is chosen. Not if it is where the
    # protein melts by itself: the two can't be told apart then. -> a temperature (or NA) for
    # each protein.
    left_out <- shiny::reactive({
      a <- alone(); S <- active(); pr <- unique(vapply(Filter(function(s) s$role != "lig", S), `[[`, "", "prot")); z <- plan()$m$id[plan()$at$zero[plan()$m$k]]; if (panel()) z <- names(Filter(function(s) s$role == "std", S))
      vapply(stats::setNames(pr, pr), function(x) { if (is.null(a) || !is.finite(a$tm)) return(NA_real_); t0 <- vapply(Filter(function(i) S[[i]]$prot == x, z), choose, 0); t0 <- t0[is.finite(t0)]; if (length(t0) && abs(stats::median(t0) - a$tm) <= 2.5) NA_real_ else a$tm }, 0)
    })
    skipped <- shiny::reactive({ x <- left_out()[unique(plan()$at$prot)]; x <- x[is.finite(x)]; if (length(x)) unname(x[1]) else NA_real_ })
    # The Tm of every ticked sample with protein. In a panel the ligand's melt is only left out
    # of the samples that have that ligand.
    tms <- shiny::reactive({
      x <- left_out(); g <- target()$ligand
      lapply(Filter(function(s) s$role != "lig", active()), function(s) { k <- x[[s$prot]]; if (panel() && is.finite(k) && !any(.ct_fit(.ct_parts(s)$name, g) > 0)) k <- NA_real_; a <- choose(s$id, k); list(auto = a, tm = if (is.finite(s$tm)) s$tm else a) })
    })
    members <- shiny::reactive({                             # one row per sample, with its Tm
      pl <- plan(); if (is.null(pl)) return(NULL); S <- active(); R <- runs(); P <- peaks(); X <- tms(); m <- pl$m
      base <- function(s) { i <- names(Filter(function(x) x$role == "std" && x$run == s$run && x$prot == s$prot, S)); t <- vapply(X[i], `[[`, 0, "tm"); t <- t[is.finite(t)]; if (length(t)) mean(t) else NA_real_ }
      do.call(rbind, lapply(seq_len(nrow(m)), function(i) {
        s <- S[[m$id[i]]]; p <- P[[s$id]]; tm <- X[[s$id]]$tm; oth <- p$T[p$above & abs(p$T - (if (is.finite(tm)) tm else -99)) > 0.3]
        data.frame(id = s$id, run = s$run, run_name = R[[s$run]]$name, name = s$name, um = m$um[i], k = m$k[i], prot = s$prot, cond = cond_of(s), tm = tm, auto = X[[s$id]]$auto, picked = is.finite(s$tm), dtm = if (panel() && s$role != "std") tm - base(s) else NA_real_,
          other = if (length(oth) > 4) sprintf("%s … (%d)", paste(sprintf("%.1f", oth[1:3]), collapse = ", "), length(oth)) else paste(sprintf("%.1f", oth), collapse = ", "), flag = s$flag, stringsAsFactors = FALSE)
      }))
    })
    concs <- shiny::reactive({                               # one row per column
      m <- members(); if (is.null(m)) return(NULL); f <- if (!panel()) tm_file(); sdv <- function(v) if (length(v) > 1) stats::sd(v) else NA_real_; mn <- function(v) if (length(v)) mean(v) else NA_real_; at <- plan()$at
      q <- do.call(rbind, lapply(split(m, m$k), function(g) {
        nr <- length(unique(m$run[!panel() | m$prot == g$prot[1]])); v <- if (is.null(f)) g$tm else { i <- which(abs(f$um - g$um[1]) <= 0.01 * max(g$um[1], 1e-9)); if (length(i)) as.vector(f$V[i, ]) else NA_real_ }; w <- v[is.finite(v)]; x <- g$dtm[is.finite(g$dtm)]
        d <- data.frame(um = g$um[1], wells = nrow(g), n = length(w), tm = mn(w), sd = sdv(w), each = paste(ifelse(is.finite(v), sprintf("%.1f", v), "–"), collapse = ", "),
          note = paste(c(if (!is.null(f)) "Tm from the table", if (is.null(f) && any(g$picked)) sprintf("%d chosen by you", sum(g$picked)), if (is.null(f) && any(!is.finite(g$tm))) sprintf("no peak in %d", sum(!is.finite(g$tm))), if (length(unique(g$run)) < nr) sprintf("in %d of %d runs", length(unique(g$run)), nr),
            if (panel() && !at$zero[g$k[1]] && length(x) < length(w)) sprintf("no standard in %s", if (length(x)) sprintf("%d of its runs", length(w) - length(x)) else "its runs, so no ΔTm"), if (any(nzchar(g$flag))) unique(g$flag[nzchar(g$flag)])), collapse = "; "), stringsAsFactors = FALSE)
        d$vals <- list(w); d$k <- g$k[1]; d$shift <- mn(x); d$shift_sd <- sdv(x); d$shift_n <- length(x); d }))
      q$sem <- q$sd / sqrt(q$n); q <- cbind(q, at[match(q$k, at$k), c("name", "zero", "prot", "cond")]); z <- q$tm[q$zero]; q$dtm <- if (panel()) q$shift else if (length(z)) q$tm - z else NA_real_; rownames(q) <- NULL; q
    })
    heat <- shiny::reactive({                                # the averaged, scaled columns
      m <- members(); if (is.null(m)) return(NULL); S <- active(); R <- runs(); rg <- range_t(); g <- lapply(split(m$id, m$k), function(i) .ct_average(S, R, i, rg[1], rg[2])); a <- alone(); at <- plan()$at
      L <- if (!is.null(a) && !isFALSE(input$lig)) list(um = a$um, d = .ct_average(S, R, a$ids, rg[1], rg[2]))
      list(um = at$um, cols = g, lig = L, at = if (panel()) at)
    })
    look <- shiny::reactive({
      u <- input$unit %||% "µM"; unit <- if (u %in% names(CT_UNITS)) u else "µM"; lg <- !identical(input$xlab, "conc"); x <- trimws(input$x_title %||% "")
      list(ligand = target()$ligand, unit = unit, log = lg, x_title = x, title = trimws(input$title %||% ""), palette = input$palette %||% "grayscale", cut = input$cut %||% 0, join = identical(input$cols, "join"), bar = !isFALSE(input$bar), line = !isFALSE(input$line),
           dots = !isFALSE(input$dots), heat_tm = isTRUE(input$heat_tm), tm_col = input$tm_col %||% "#06B6D4", err = input$err %||% "sem", lig_col = input$lig_col %||% "auto", shift = !isFALSE(input$pan_shift), join_tm = isTRUE(input$pan_line))
    })

    # ---- Navigator ----------------------------------------------------------------------------
    output$n_runs <- shiny::renderText(length(runs()))
    output$sample_list <- shiny::renderUI({
      m <- members(); a <- alone()$ids
      cpm_nav_list(ns, runs(), smp(), sel(), function(s) if (s$id %in% m$id) { i <- match(s$id, m$id); if (!panel()) .ct_conc(m$um[i]) else if (is.finite(m$tm[i])) sprintf("%.1f °C", m$tm[i]) else "no peak" } else if (s$id %in% a) "ligand" else if (panel()) "not shown" else "not used")
    })
    output$other_runs <- shiny::renderUI(cpm_other_runs(ns, store$others()))
    output$series_ui <- shiny::renderUI({
      s <- series(); if (!length(s)) return(shiny::div(class = "hint note-w", if (length(active())) "No titration found. The names need an amount, such as “HsUCP1 + 0.5 uM GDP”, for at least two concentrations. You can also type the ligand and its amount for each sample below, or plot a panel instead." else "Open the runs of a titration."))
      ch <- stats::setNames(names(s), vapply(s, function(x) sprintf("%s (%d amounts)", x$label, x$n), "")); c0 <- shiny::isolate(cur())
      pp_fld("Shown", shiny::selectInput(ns("series"), NULL, ch, selected = c0$key, width = "190px", selectize = FALSE), wide = TRUE)
    })

    # ---- Names: what is shown, in what order, and one name for things that are the same ---------------
    ligands <- shiny::reactive({ n <- unlist(lapply(active(), function(s) .ct_parts(s)$name)); if (!length(n)) return(NULL); t <- table(factor(cpm_key(n), unique(cpm_key(n)))); data.frame(name = n[match(names(t), cpm_key(n))], n = as.integer(t), stringsAsFactors = FALSE) })
    output$names_ui <- shiny::renderUI({
      f <- found(); if (!length(f$id)) return(shiny::div(class = "hint", "No samples ticked."))
      send <- function(what, name, do, v = "0") .js_event(ns("nm"), sprintf("{what:'%s', name:%s, do:'%s', v:%s, r:Math.random()}", what, jsonlite::toJSON(name, auto_unbox = TRUE), do, v))
      rows <- function(what, nm, n, on = NULL, shown = nm) shiny::div(class = "ct-names", lapply(seq_along(nm), function(i) shiny::div(class = paste("ct-nm", if (!is.null(on) && !on[i]) "off"),
        if (!is.null(on)) shiny::tags$input(type = "checkbox", checked = if (on[i]) NA, `aria-label` = paste("Show", nm[i]), onchange = send(what, nm[i], "on", "this.checked")),
        shiny::tags$input(type = "text", value = shown[i], `aria-label` = paste("Name of", nm[i]), onchange = send(what, nm[i], "name", "this.value")), shiny::span(class = "n", title = "Samples", n[i]),
        if (!is.null(on)) shiny::tagList(shiny::tags$button(type = "button", disabled = if (i == 1) NA, `aria-label` = paste("Move", nm[i], "up"), onclick = send(what, nm[i], "up"), "↑"), shiny::tags$button(type = "button", disabled = if (i == length(nm)) NA, `aria-label` = paste("Move", nm[i], "down"), onclick = send(what, nm[i], "down"), "↓")))))
      head <- function(x) shiny::div(class = "ct-nh", x); tell <- "Capitals, spaces, hyphens and underscores don't matter. If one thing has two names here, type the same name in both boxes: the files aren't changed."; g <- ligands()
      shiny::tagList(head("Proteins"), rows("prot", f$prot, vapply(f$prot, function(x) sum(f$p == x), 0L), if (panel()) f$prot %in% f$on_prot),
        if (panel()) shiny::tagList(head("Conditions"), rows("cond", f$cond, vapply(f$cond, function(x) sum(f$c == x), 0L), f$cond %in% f$on_cond, ifelse(f$cond == "Standard", pan()$std, f$cond))) else if (!is.null(g)) shiny::tagList(head("Ligands"), rows("lig", g$name, g$n)), shiny::div(class = "hint", tell))
    })
    shiny::observeEvent(input$nm, {
      e <- input$nm; f <- found(); o <- pan(); w <- e$what; x <- e$name; S <- smp(); v <- if (e$do == "name") trimws(as.character(e$v %||% ""))
      if (e$do == "on") { if (w == "prot") o$off <- if (isTRUE(e$v)) setdiff(o$off, x) else union(o$off, x) else o$on <- if (isTRUE(e$v)) union(f$on_cond, x) else setdiff(f$on_cond, x); pan(o); return() }
      if (e$do %in% c("up", "down")) { u <- f[[w]]; i <- match(x, u); j <- i + (if (e$do == "up") -1L else 1L); if (is.na(i) || j < 1 || j > length(u)) return(); u[c(i, j)] <- u[c(j, i)]; o[[w]] <- u; pan(o); return() }
      if (!nzchar(v) || identical(v, x)) return()
      if (w == "cond" && x == "Standard") { o$std <- v; pan(o); return() }
      if (w == "lig") { for (i in names(S)) { s <- S[[i]]; a <- .ct_parts(s)$name; h <- a[cpm_key(a) == cpm_key(x)]; if (!length(h)) next; if (s$role == "lig" || !is.na(s$lig)) s$lig <- v else s$cond <- sub(h[1], v, s$cond, fixed = TRUE); S[[i]] <- s }; smp(S); return() }
      key <- if (w == "prot") cpm_key else cpm_cond_key; now <- unique(if (w == "prot") f$p else f$c); same <- union(x, now[now != "Standard" & key(now) == key(v)])       # also those that differ only in spelling
      for (i in names(S)) { s <- S[[i]]; if (w == "prot") { if (s$prot %in% same) s$prot <- v } else if (s$role == "sample" && cond_of(s) %in% same) { s$cond <- v; s$lig <- NA_character_; s$um <- NA_real_ }; S[[i]] <- s }
      ren <- function(u) unique(ifelse(u %in% same, v, u)); if (w == "cond") o$on <- ren(f$on_cond) else o$off <- if (all(intersect(same, f$prot) %in% o$off)) ren(o$off) else setdiff(o$off, c(same, v)); o[[w]] <- ren(f[[w]]); pan(o); smp(S)
    }, ignoreInit = TRUE)

    # ---- The ligand on its own --------------------------------------------------------------------
    run_names <- function(ids) { n <- unique(vapply(smp()[ids], function(s) runs()[[s$run]]$name, "")); paste(n, collapse = ", ") }
    lig_names <- function(L) { n <- unlist(lapply(L, function(s) .ct_parts(s)$name[1])); unique(n[!is.na(n)]) }
    # Names of ligand-only samples that aren't the ligand being titrated, when none is.
    misfit <- shiny::reactive({ L <- ligs(); if (is.null(target()) || !length(L) || !is.null(alone())) NULL else lig_names(L) })
    output$lig_ui <- shiny::renderUI({
      c0 <- target(); a <- alone(); w <- misfit()
      if (!is.null(a)) { v <- shiny::isolate(input$lig_um) %||% ""; ch <- stats::setNames(c("", format(a$amounts, digits = 15, trim = TRUE, scientific = FALSE, drop0trailing = TRUE)), c(sprintf("Automatic (%s)", .ct_conc(a$auto)), .ct_conc(a$amounts))); ch <- if (length(a$amounts)) ch else NULL
        shiny::tagList(
          if (!is.null(ch)) pp_fld("Amount", shiny::selectInput(ns("lig_um"), NULL, ch, selected = if (v %in% ch) v else "", width = "170px", selectize = FALSE)),
          shiny::div(class = "hint", sprintf("%s, from %s.%s", if (length(a$ids) == 1) "One well" else sprintf("The average of %d wells", length(a$ids)), run_names(a$ids), if (is.finite(a$tm)) sprintf(" %s melts at %.1f °C on its own%s, %s.", c0$ligand, a$tm, if (identical(a$tm_um, a$um) || !is.finite(a$tm_um)) "" else sprintf(" (from %s)", .ct_conc(a$tm_um)),
            if (is.finite(skipped())) "which is never taken for the protein's Tm" else "too close to the protein's own Tm to tell the two apart") else "")),
          if (!a$clear) shiny::div(class = "hint note-w", "No clear melt at this amount. Each column is scaled from 0 to 1, so here the background looks strong."))
      } else if (!is.null(w)) shiny::div(class = "hint note-w", sprintf("The ligand-only samples are %s, not %s. ", paste(w, collapse = ", "), if (length(c0$all)) paste(c0$all, collapse = " or ") else "a ligand shown here"),
          if (!nzchar(c0$ligand)) NULL else if (length(w) == 1) shiny::tags$a(href = "#", onclick = paste0(.js_event(ns("lig_same"), "Math.random()"), ";return false;"), sprintf("It is the same: use it as %s", c0$ligand)) else sprintf("If one of them is %s, select it and type that as its Ligand.", c0$ligand))
      else shiny::div(class = "hint", "Melted in a run of its own? Open that file with “Ligand alone…”, in the list. Wells in the titration's own files are found by their names, such as “10uM Ligand”.")
    })
    shiny::observeEvent(input$lig_same, { w <- misfit(); if (length(w) != 1) return(); s <- smp(); for (i in names(ligs())) s[[i]]$lig <- target()$ligand; smp(s) }, ignoreInit = TRUE)
    # Says what became of a ligand-only file.
    shiny::observeEvent(store$lig_new(), {
      id <- store$lig_new(); a <- alone(); c0 <- target(); mine <- names(Filter(function(s) s$run %in% id, smp())); nm <- paste(vapply(runs()[id], `[[`, "", "name"), collapse = ", "); shiny::updateCheckboxInput(session, "lig", value = TRUE)
      say <- function(x, type = "message") shiny::showNotification(paste0(nm, ": ", x), type = type, duration = if (type == "message") 8 else 12)
      if (is.null(c0)) say("opened as the ligand on its own. Now open the titration.")
      else if (any(mine %in% a$ids)) say(sprintf("%s alone is shown beside the %s.", trimws(paste(.ct_conc(a$um), c0$ligand)), if (panel()) "panel" else "titration"))
      else if (any(mine %in% a$members$id)) say(sprintf("it has %s, but not the amount shown. Choose another under Ligand alone.", c0$ligand))
      else { w <- lig_names(Filter(function(s) s$role == "lig", active()[intersect(mine, names(active()))])); say(if (length(w)) sprintf("it has %s, but the %s. See Ligand alone, on the right.", paste(w, collapse = ", "), if (panel()) paste("panel has", if (length(c0$all)) paste(c0$all, collapse = ", ") else "no ligand") else paste("titration is of", c0$ligand)) else "none of its samples has a signal.", "warning") }
    })

    # ---- Selected sample ------------------------------------------------------------------------
    output$sample_editor <- shiny::renderUI({
      s <- smp()[[sel() %||% ""]]; if (is.null(s)) return(shiny::div(class = "hint", "Select a sample in the list or the table."))
      m <- members(); i <- match(s$id, m$id); a <- .ct_parts(s); c0 <- target(); j <- match(cpm_key(c0$ligand %||% ""), cpm_key(a$name)); if (is.na(j)) j <- if (nrow(a)) 1L else NA_integer_
      shiny::tagList(
        pp_fld("Name", cpm_box(ns, s, "name", "Sample name")),
        pp_fld("This is", cpm_pick(ns, s, "role", "What the sample is", CPM_ROLES)),
        if (s$role != "lig") cpm_protein_field(ns, s),
        if (panel() && s$role == "sample") pp_fld("Condition", cpm_box(ns, s, "cond", "Condition", cond_of(s))),
        if (s$role != "std" && (!panel() || s$role == "lig")) shiny::tagList(
          pp_fld("Ligand", cpm_box(ns, s, "lig", "Ligand", if (is.na(j)) "" else a$name[j])),
          pp_fld("Amount (µM)", shiny::tags$input(type = "number", step = "any", min = "0", class = "num", value = if (!is.na(j) && is.finite(a$um[j])) a$um[j], `aria-label` = "Ligand concentration in µM", onchange = cpm_send(ns, s$id, "um")))),
        if (!is.na(i)) cpm_peak_field(ns, s, peaks()[[s$id]], m$auto[i], s$tm, "Automatic"),
        cpm_flag_note(s))
    })
    store$edits(function(x, field, v) {
      if (field == "lig") x$lig <- if (nzchar(v)) v else NA_character_
      else if (field == "um") { n <- cpm_num(v); if (nzchar(v) && (!is.finite(n) || n < 0)) { shiny::showNotification("Enter an amount in µM, 0 or above.", type = "warning"); return(NULL) }; x$um <- n }
      else if (field == "tm") { t <- cpm_num(v); if (nzchar(v) && (!is.finite(t) || t < 0 || t > 110)) { shiny::showNotification("Enter a Tm in °C, or leave it blank.", type = "warning"); return(NULL) }; x$tm <- t }
      else return(NULL)
      x
    })

    # ---- Tm notes and table ---------------------------------------------------------------------------
    output$tm_note <- shiny::renderText({
      a <- alone(); x <- skipped(); if (!panel() && !is.null(tm_file())) return("The Tm table is used, so these settings have no effect.")
      paste0(switch(input$rule %||% "main", hot = "The hottest of the peaks at least a third as tall as the tallest.", cool = "The coolest of the peaks at least a third as tall as the tallest.", main = "The one that stands out most, as in the QC tool."),
        if (is.finite(x)) sprintf(" The ligand's own melt (%.1f °C) is left out.", x) else if (!is.null(a)) "" else " If the ligand melts too, such as a nanobody near 72 °C, set the upper limit below it.")
    })
    output$tm_file_ui <- shiny::renderUI({
      f <- tm_file()
      if (!is.null(f)) return(shiny::div(class = "hint", sprintf("Tm values from %s. ", f$name), shiny::tags$a(href = "#", onclick = paste0(.js_event(ns("tm_drop"), "Math.random()"), ";return false;"), "Use the traces instead")))
      shiny::div(class = "nv-open add", shiny::fileInput(ns("tm_in"), NULL, accept = ".csv", buttonLabel = "Tm table…", placeholder = "optional"))
    })
    shiny::observeEvent(input$tm_in, {
      f <- tryCatch(.ct_read_tm(input$tm_in$datapath[1]), error = function(e) e)
      if (inherits(f, "error")) { shiny::showNotification(paste("Couldn't read the Tm table:", conditionMessage(f)), type = "error", duration = 10); return() }
      tm_file(c(list(name = input$tm_in$name[1]), f))
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$tm_drop, tm_file(NULL), ignoreInit = TRUE)

    # ---- Plots ----------------------------------------------------------------------------------------------
    output$verdict <- shiny::renderUI({
      q <- concs(); if (is.null(q)) return(NULL)
      if (panel()) { k <- which(!q$zero & is.finite(q$dtm)); k <- utils::head(k[order(-abs(q$dtm[k]))], 3); n <- function(x, w) sprintf("%d %s%s", x, w, if (x == 1) "" else "s"); return(shiny::tagList(shiny::tags$b(paste(n(length(unique(q$prot)), "protein"), n(length(unique(q$cond)), "condition"), sep = ", ")),
        lapply(k, function(i) shiny::tagList(shiny::span(class = "dcv-tag", paste(cpm_sign(q$dtm[i]), "°C")), shiny::span(q$name[i]))))) }
      c0 <- cur(); k <- is.finite(q$dtm) & q$um > 0; i <- which(k)[which.max(abs(q$dtm[k]))]; nr <- length(unique(members()$run))
      shiny::tagList(shiny::tags$b(c0$label), shiny::span(sprintf("%d concentrations, %d repeat%s", nrow(q), nr, if (nr == 1) "" else "s")),
        if (length(i)) shiny::tagList(shiny::span(class = "dcv-tag", paste(cpm_sign(q$dtm[i]), "°C")), shiny::span(sprintf("at %s, the largest shift", .ct_conc(q$um[i])))))
    })
    hover_txt <- shiny::reactive({
      h <- input$hover; H <- heat(); if (is.null(h) || is.null(H)) return(NULL); g <- .ct_layout(H, look(), identical(input$view, "heat")); i <- which(h$x >= g$x0 & h$x <= g$x1); if (!length(i)) return(NULL); d <- c(H$cols, if (!is.null(H$lig)) list(H$lig$d))[[i[1]]]
      j <- which.min(abs(d$T - h$y)); if (!length(j) || abs(d$T[j] - h$y) > 1.5) return(NULL); sprintf("%.1f °C · %s%s · %.2f", d$T[j], g$name[i[1]], if (g$lig[i[1]]) " alone" else "", d$norm[j])
    })
    output$plot_hint <- shiny::renderText(if (identical(input$view, "check")) "Click a peak to use it, or again for automatic" else hover_txt() %||% "Point at a column for its values")
    none <- function() shiny::validate(shiny::need(!is.null(heat()), if (length(runs()) && panel()) "Nothing to show. Tick at least one protein and one condition under Names, on the right." else if (length(runs())) "No titration found in these samples. See What to plot, on the right." else "No run open. Use Open… or Load example in the list."))
    output$main <- shiny::renderPlot({ none(); tok <- cg_tokens(dark()); .ct_figure(heat(), concs(), look(), identical(input$view, "heat"), 11, tok, FALSE, (session$clientData[[paste0("output_", ns("main"), "_width")]] %||% 900) / 96) }, bg = "transparent", res = 96)

    check_data <- shiny::reactive({
      m <- members(); if (is.null(m)) return(NULL); S <- active(); R <- runs(); P <- peaks(); rg <- range_t(); lv <- plan()$at$name; f <- function(k) factor(lv[k], lv); if (panel()) m$run_name <- paste("Repeat", stats::ave(m$k, m$k, FUN = seq_along)); rn <- unique(m$run_name); rn <- rn[order(nchar(rn) * panel())]      # a panel's proteins are in different runs
      list(tr = do.call(rbind, lapply(seq_len(nrow(m)), function(i) { r <- R[[m$run[i]]]; k <- r$T >= rg[1] & r$T <= rg[2]; data.frame(id = m$id[i], panel = f(m$k[i]), run = factor(m$run_name[i], rn), T = r$T[k], y = r$Y[k, S[[m$id[i]]]$col]) })),
           pk = do.call(rbind, lapply(seq_len(nrow(m)), function(i) { p <- P[[m$id[i]]]; p <- p[p$above & p$T >= rg[1] & p$T <= rg[2], , drop = FALSE]; if (!nrow(p)) return(NULL); data.frame(id = m$id[i], panel = f(m$k[i]), run = factor(m$run_name[i], rn), T = p$T, h = p$h, used = is.finite(m$tm[i]) & abs(p$T - m$tm[i]) < 0.01, auto = is.finite(m$auto[i]) & abs(p$T - m$auto[i]) < 0.01) })),
           tm = data.frame(panel = f(m$k), run = factor(m$run_name, rn), tm = m$tm, line = stats::ave(seq_len(nrow(m)), m$k, FUN = seq_along)), lim = range_tm())
    })
    check_cols <- shiny::reactive({ w <- session$clientData[[paste0("output_", ns("check"), "_width")]] %||% 900; max(1L, min(5L, as.integer(w %/% 270), nrow(concs()))) })
    output$check_box <- shiny::renderUI({ n <- nrow(concs()) %||% 1L; shiny::plotOutput(ns("check"), height = sprintf("%dpx", 200L * max(1L, as.integer(ceiling(n / check_cols()))) + 65L), click = ns("check_click")) })
    output$check <- shiny::renderPlot({ none(); .ct_check_figure(check_data(), check_cols(), 10, cg_tokens(dark()), FALSE) }, bg = "transparent", res = 96)
    shiny::observeEvent(input$check_click, {
      e <- input$check_click; p <- check_data()$pk; if (is.null(p) || is.null(e$panelvar1)) return()
      if (!panel() && !is.null(tm_file())) { shiny::showNotification("The Tm table is in use. Choose “Use the traces instead” first.", type = "message"); return() }
      p <- p[p$panel == e$panelvar1, , drop = FALSE]; if (!nrow(p)) return(); yr <- diff(range(check_data()$tr$y[check_data()$tr$panel == e$panelvar1])); d <- sqrt(((p$T - e$x) / 2.5)^2 + ((p$h - e$y) / (0.1 * yr))^2); i <- which.min(d); if (d[i] > 3) return()
      s <- smp(); s[[p$id[i]]]$tm <- if (p$auto[i] || p$used[i]) NA_real_ else p$T[i]; smp(s); sel(p$id[i])
    })

    # ---- Tables --------------------------------------------------------------------------------------------
    right <- function(name, w, ...) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num", ...); sgn <- cpm_sign
    note_col <- reactable::colDef(name = "Note", minWidth = 160, cell = function(v) if (!nzchar(v)) "" else shiny::span(class = if (grepl("no peak|No peak|ceiling", v)) "note-w" else "note-m", title = v, v))
    err_name <- shiny::reactive(if (look()$err == "sd") "SD" else "SEM")
    output$dock_sub <- shiny::renderText({ q <- concs(); if (is.null(q)) "" else if (identical(input$tab, "smp")) "One row per well" else if (panel()) sprintf("Mean ± %s of the repeats · ΔTm against the same protein's standard in the same run", err_name()) else sprintf("Mean ± %s of the repeats", err_name()) })
    output$conc_tbl <- reactable::renderReactable({
      q <- concs(); L <- look(); pm <- function(m, e, f) ifelse(is.finite(m), ifelse(is.finite(e), sprintf("%s ± %.1f", f(m), e), f(m)), "—")
      if (panel()) { e <- if (L$err == "sd") q$shift_sd else q$shift_sd / sqrt(q$shift_n); n1 <- function(v) sprintf("%.1f", v)
        df <- if (is.null(q)) data.frame(prot = character(0), cond = character(0), n = integer(0), tm = character(0), each = character(0), dtm = character(0), note = character(0)) else data.frame(prot = q$prot, cond = ifelse(q$zero, pan()$std, q$cond), n = q$n, tm = pm(q$tm, q[[L$err]], n1), each = q$each, dtm = ifelse(q$zero, "—", pm(q$dtm, e, cpm_sign)), note = q$note, stringsAsFactors = FALSE)
        return(reactable::reactable(df, compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = cpm_table_theme(), language = reactable::reactableLang(noData = "Nothing ticked"),
          columns = list(prot = reactable::colDef(name = "Protein", minWidth = 100), cond = reactable::colDef(name = "Condition", minWidth = 100), n = right("n", 34), tm = right(sprintf("Tm ± %s (°C)", err_name()), 100), each = right("Each repeat (°C)", 140), dtm = right(sprintf("ΔTm ± %s (°C)", err_name()), 100), note = note_col))) }
      df <- if (is.null(q)) data.frame(conc = character(0), n = integer(0), tm = character(0), each = character(0), dtm = numeric(0), note = character(0))
        else { e <- q[[L$err]]; data.frame(conc = .ct_conc(q$um), n = q$n, tm = ifelse(is.finite(q$tm), ifelse(is.finite(e), sprintf("%.1f ± %.1f", q$tm, e), sprintf("%.1f", q$tm)), "—"), each = q$each, dtm = ifelse(q$um == 0, NA_real_, q$dtm), note = q$note, stringsAsFactors = FALSE) }
      reactable::reactable(df, compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = cpm_table_theme(), language = reactable::reactableLang(noData = "No titration found"),
        columns = list(conc = reactable::colDef(name = if (is.null(q)) "Amount" else L$ligand, minWidth = 90), n = right("n", 40), tm = right(sprintf("Tm ± %s (°C)", err_name()), 110), each = right("Each repeat (°C)", 150), dtm = right("ΔTm (°C)", 80, cell = sgn), note = note_col))
    })
    output$smp_tbl <- reactable::renderReactable({
      m <- members(); pn <- panel(); df <- if (is.null(m)) data.frame(name = character(0), run = character(0), conc = character(0), tm = numeric(0), other = character(0), note = character(0))
        else data.frame(name = m$name, run = m$run_name, conc = if (pn) ifelse(m$cond == "Standard", "—", cpm_sign(m$dtm)) else .ct_conc(m$um), tm = m$tm, other = m$other, note = ifelse(m$picked, "Chosen by you", ifelse(is.finite(m$tm), "", "No peak in the range")), stringsAsFactors = FALSE)
      reactable::reactable(df, selection = "single", onClick = "select", defaultSelected = { i <- match(shiny::isolate(sel()) %||% "", m$id); if (length(i) && !is.na(i)) i }, compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = cpm_table_theme(),
        language = reactable::reactableLang(noData = "No titration found"), rowStyle = reactable::JS("function(row){ if (row && row.selected) return {background:'var(--cg-accent-soft)'} }"),
        columns = list(.selection = reactable::colDef(show = FALSE), name = reactable::colDef(name = "Sample", minWidth = 160), run = reactable::colDef(name = "Run", minWidth = 130, class = "note-m", cell = function(v) shiny::span(class = "dcv-run", title = v, cpm_short(v, 20))),
          conc = right(if (pn) "ΔTm (°C)" else "Amount", 80), tm = right("Tm (°C)", 70, cell = function(v) cg_fmt(v, 1)), other = right("Other peaks (°C)", 130), note = note_col))
    })
    shiny::observeEvent(reactable::getReactableState("smp_tbl", "selected"), { i <- reactable::getReactableState("smp_tbl", "selected"); m <- members(); if (length(i) && !is.null(m) && i <= nrow(m) && !identical(m$id[i], sel())) sel(m$id[i]) }, ignoreNULL = TRUE)
    shiny::observeEvent(sel(), { i <- match(sel() %||% "", shiny::isolate(members())$id); if (length(i) && !is.na(i)) reactable::updateReactable("smp_tbl", selected = i) }, ignoreInit = TRUE)

    output$status <- shiny::renderUI({
      R <- runs(); S <- smp(); m <- members()
      shiny::div(shiny::span(shiny::tags$i(class = "dot"), "Ready"), if (store$is_example()) shiny::span("Example data"),
        shiny::span(if (length(R)) sprintf("%d run%s · %d samples%s", length(R), if (length(R) == 1) "" else "s", length(S), if (!is.null(m)) sprintf(" (%d in this %s)", nrow(m), if (panel()) "panel" else "titration") else "") else "No run"), shiny::span("Thermal stability · Titration contour · v2 preview"))
    })

    # ---- Exports ------------------------------------------------------------------------------------------------
    conc_df <- function() { q <- concs(); if (is.null(q)) return(data.frame(Note = if (panel()) "Nothing ticked" else "No titration found"))
      if (panel()) return(data.frame(Protein = q$prot, Condition = ifelse(q$zero, pan()$std, q$cond), n = q$n, Tm_C = round(q$tm, 3), SEM = round(q$sem, 3), SD = round(q$sd, 3), Each_repeat_C = q$each, dTm_C = round(q$dtm, 3), dTm_SEM = round(q$shift_sd / sqrt(q$shift_n), 3), dTm_SD = round(q$shift_sd, 3), dTm_n = q$shift_n, Note = q$note, stringsAsFactors = FALSE))
      c0 <- cur(); data.frame(Protein = c0$prot, Also_present = c0$others, Ligand = c0$ligand, Concentration_uM = q$um, n = q$n, Tm_C = round(q$tm, 3), SEM = round(q$sem, 3), SD = round(q$sd, 3), Each_repeat_C = q$each, dTm_C = round(q$dtm, 3), Note = q$note, stringsAsFactors = FALSE) }
    smp_df <- function() { m <- members(); if (is.null(m)) return(data.frame(Note = if (panel()) "Nothing ticked" else "No titration found"))
      if (panel()) return(data.frame(Run = m$run_name, Sample = m$name, Protein = m$prot, Condition = ifelse(m$cond == "Standard", pan()$std, m$cond), Tm_C = m$tm, dTm_C = round(m$dtm, 3), Chosen_by_hand = ifelse(m$picked, "yes", ""), Automatic_Tm_C = m$auto, Other_peaks_C = m$other, Note = m$flag, stringsAsFactors = FALSE))
      data.frame(Run = m$run_name, Sample = m$name, Concentration_uM = m$um, Tm_C = m$tm, Chosen_by_hand = ifelse(m$picked, "yes", ""), Automatic_Tm_C = m$auto, Other_peaks_C = m$other, Note = m$flag, stringsAsFactors = FALSE) }
    avg_df <- function(what = c("mean", "sem", "norm")) {
      H <- heat(); if (is.null(H)) return(data.frame(Note = if (panel()) "Nothing ticked" else "No titration found")); T <- H$cols[[1]]$T; o <- data.frame(Temperature_C = T); A <- c(H$cols, if (!is.null(H$lig)) list(H$lig$d)); g <- target()$ligand; n <- c(if (panel()) H$at$name else paste(.ct_conc(H$um), g), if (!is.null(H$lig)) trimws(paste(.ct_conc(H$lig$um), g, "alone")))
      for (i in seq_along(A)) for (w in what) o[[paste0(n[i], c(mean = ": mean dF/dT", sem = ": SEM", norm = ": scaled 0-1")[[w]])]] <- { v <- A[[i]][[w]]; if (sum(is.finite(v)) > 1) signif(stats::approx(A[[i]]$T, v, T)$y, 5) else NA_real_ }
      o
    }
    output$copy_btn <- shiny::renderUI(cg_copy_button(cpm_tsv(if (identical(input$tab, "smp")) smp_df() else conc_df())))
    # ---- The table as a publication table --------------------------------------------------------
    # Whichever tab is showing, for a panel or for a titration. Essential keeps the melting
    # point and the shift; full detail keeps every column.
    # Only the table goes in the image: how the numbers were made belongs in the methods.
    tbl_spec <- function(style) {
      smp <- identical(input$tab, "smp"); pn <- panel()
      d <- if (smp) smp_df() else conc_df()
      if (is.null(d) || !nrow(d) || (!is.null(d$Note) && ncol(d) == 1)) return(NULL)
      if (identical(style, "full")) return(cg_tbl_from_df(d))
      cols <- if (smp && pn) c(Sample = "Sample", Protein = "Protein", Condition = "Condition", Tm_C = "Tm (°C)", dTm_C = "ΔTm (°C)")
        else if (smp) c(Sample = "Sample", Concentration_uM = "Concentration (µM)", Tm_C = "Tm (°C)")
        else if (pn) c(Protein = "Protein", Condition = "Condition", n = "n", Tm_C = "Tm (°C)", SEM = "SEM", dTm_C = "ΔTm (°C)")
        else c(Concentration_uM = "Concentration (µM)", n = "n", Tm_C = "Tm (°C)", SEM = "SEM", dTm_C = "ΔTm (°C)")
      cg_tbl_from_df(d, cols = cols)
    }
    cg_table_wire(input, output, session, tbl_spec, "CPM_titration", "Export the table as a figure")

    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename(paste0(if (panel()) "CPM_panel" else "CPM_titration", if (identical(input$tab, "smp")) "_samples" else "_Tm"), "csv"), content = function(file) utils::write.csv(if (identical(input$tab, "smp")) smp_df() else conc_df(), file, row.names = FALSE, na = ""))
    output$dl_avg <- shiny::downloadHandler(filename = function() ts_filename(if (panel()) "CPM_panel_averages" else "CPM_titration_averages", "csv"), content = function(file) utils::write.csv(avg_df(), file, row.names = FALSE, na = ""))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename(if (panel()) "CPM_panel" else "CPM_titration", "xlsx"), content = function(file) {
      rg <- range_t(); rt <- range_tm(); f <- if (!panel()) tm_file(); set <- data.frame(Setting = c("Plot", "Tm", "Tm looked for between (C)", "Threshold", "Temperatures shown (C)", "Scaling", "Ligand alone", "Exported"), Value = c(if (panel()) "a panel; each shift is against the same protein's standard in the same run" else paste("a titration:", cur()$label %||% "none found"), if (is.null(f)) paste0(names(CT_RULES)[match(input$rule %||% "main", CT_RULES)], ", peaks as the RotorGene software") else paste("from the table", f$name),
        sprintf("%g to %g", rt[1], rt[2]), if (is.finite(typed_th())) format(typed_th()) else "each run's own", if (all(is.infinite(rg))) "all" else sprintf("%g to %g", rg[1], rg[2]), "repeats averaged, then each column scaled from 0 to 1", { a <- alone(); if (is.null(a) || isFALSE(input$lig)) "not shown" else sprintf("%s, %d well%s from %s%s", trimws(paste(.ct_conc(a$um), target()$ligand)), length(a$ids), if (length(a$ids) == 1) "" else "s", run_names(a$ids), if (is.finite(a$tm)) sprintf(", melts at %.1f C", a$tm) else "") }, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
      wb <- openxlsx::createWorkbook(); bold <- openxlsx::createStyle(textDecoration = "bold")
      for (n in c("Tm", "Samples", "Heatmap", "Average dFdT", "Settings")) { openxlsx::addWorksheet(wb, n); openxlsx::writeData(wb, n, switch(n, Tm = conc_df(), Samples = smp_df(), Heatmap = avg_df("norm"), "Average dFdT" = avg_df(c("mean", "sem")), set), headerStyle = bold) }
      openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    })
    shiny::observeEvent(input$export_open, {
      ck <- identical(input$view, "check"); n <- nrow(concs()) %||% 1L
      shiny::showModal(export_modal(ns, if (ck) "Export the Tm check" else if (identical(input$view, "heat")) "Export the heatmap" else if (panel()) "Export the panel" else "Export the titration", show_range = FALSE, size = if (ck) c(180, min(600, 18 + 45 * ceiling(n / 3))) else if (panel()) c(max(85, min(260, 50 + 13 * n)), 95) else c(130, 95), hint = "Figures are drawn white with black axes and show the same as the screen."))
    })
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(filename = function() ts_filename("CPM_contour", input$exp_fmt %||% "tiff"), content = function(file) {
      if (is.null(heat())) stop("Nothing to export."); tok <- cg_tokens(FALSE); pt <- as.numeric(input$exp_pt %||% 8)
      export_save(file, if (identical(input$view, "check")) .ct_check_figure(check_data(), max(1L, min(5L, as.integer(as.numeric(input$exp_w %||% 180) %/% 55), nrow(concs()))), pt, tok, TRUE) else .ct_figure(heat(), concs(), look(), identical(input$view, "heat"), pt, tok, TRUE, as.numeric(input$exp_w %||% 130) / 25.4), input); shiny::removeModal()
    })

    shiny::reactive(list(concs = concs(), members = members()))
  })
}

# ---- Figures ----------------------------------------------------------------------------------------------
# Where each column goes. Log axis: at log10 of its amount, with the zero one step to
# the left; heatmap view: evenly spaced. A panel (H$at) is evenly spaced too, with a gap
# between its groups. The ligand on its own follows on the right.
.ct_layout <- function(H, L, even) {
  if (!is.null(H$at)) {
    a <- H$at; gi <- match(a$g, unique(a$g)); x <- seq_len(nrow(a)) + (gi - 1) * (if (max(table(gi)) == 1) 0 else 0.5); w <- if (L$join) 1 else 0.94
    g <- data.frame(x = x, x0 = x - w / 2, x1 = x + w / 2, um = NA_real_, amt = a$h, name = a$name, lig = FALSE, g = a$g, gi = gi, stringsAsFactors = FALSE)
    if (!is.null(H$lig)) { m <- max(g$x1) + 0.5 + w / 2; nm <- trimws(paste(.ct_conc(H$lig$um), L$ligand)); g <- rbind(g, data.frame(x = m, x0 = m - w / 2, x1 = m + w / 2, um = H$lig$um, amt = "", name = nm, lig = TRUE, g = "", gi = 0L)) }
    return(g)
  }
  um <- H$um; n <- length(um); u <- CT_UNITS[[L$unit]]; amt <- ifelse(um == 0, "0", vapply(um / u, function(v) format(signif(v, 4), scientific = FALSE, drop0trailing = TRUE), ""))
  if (even) { x <- seq_len(n); w <- if (L$join) 1 else 0.94; x0 <- x - w / 2; x1 <- x + w / 2 } else {
    p <- um > 0; x <- rep(NA_real_, n); x[p] <- log10(um[p] / u); s <- sort(x[p]); step <- if (length(s) > 1) max(stats::median(diff(s)), 0.3) else 0.5; x[!p] <- min(s) - 1.15 * step; gap <- if (length(s) > 1) min(diff(s)) else step
    w <- 0.85 * gap; x0 <- x - w / 2; x1 <- x + w / 2
    if (L$join && length(s) > 1) { e <- c(s[1] - diff(s)[1] / 2, (s[-1] + s[-length(s)]) / 2, s[length(s)] + diff(s)[length(s) - 1] / 2); i <- match(x[p], s); x0[p] <- e[i]; x1[p] <- e[i + 1] }
  }
  g <- data.frame(x = x, x0 = x0, x1 = x1, um = um, amt = amt, name = .ct_conc(um), lig = FALSE, stringsAsFactors = FALSE); g$name[um == 0] <- paste("no", L$ligand)
  if (!is.null(H$lig)) { wl <- g$x1[n] - g$x0[n]; wl <- if (even) 0.94 else if (L$join) min(g$x1 - g$x0) else wl; m <- max(g$x1) + (if (even) 0.35 else 0.55 * wl) + wl / 2; g <- rbind(g, data.frame(x = m, x0 = m - wl / 2, x1 = m + wl / 2, um = H$lig$um, amt = "", name = trimws(paste(.ct_conc(H$lig$um), L$ligand)), lig = TRUE)) }
  g
}
# wide: the figure's width in inches, to fit the names of a panel's columns.
.ct_figure <- function(H, Q, L, even, pt, tok, export, wide = 6) {
  pan <- !is.null(H$at); ink <- if (export) "black" else tok$ink; g <- .ct_layout(H, L, even); cols <- c(H$cols, if (!is.null(H$lig)) list(H$lig$d)); pal <- .ct_palette(L$palette); lpal <- if (L$lig_col == "auto") pal else grDevices::colorRampPalette(c("#FFFFFF", L$lig_col))(256)
  cutv <- function(v) { v <- ifelse(is.finite(v), v, 0); if (L$cut > 0) ifelse(v < L$cut, 0, (v - L$cut) / (1 - L$cut)) else v }
  # Each tile runs under the next, so no seams show.
  D <- do.call(rbind, lapply(seq_along(cols), function(i) { d <- cols[[i]]; h <- stats::median(diff(d$T)) / 2; k <- seq_along(d$T)
    data.frame(x0 = g$x0[i], x1 = g$x1[i] + (if (i < length(cols) && abs(g$x1[i] - g$x0[i + 1]) < 1e-9) 0.2 * (g$x1[i] - g$x0[i]) else 0), y0 = d$T - h, y1 = d$T + h * (1 + (k < length(k))), v = cutv(d$norm), lig = g$lig[i]) })); D$fill <- ifelse(D$lig, lpal[1 + round(255 * D$v)], pal[1 + round(255 * D$v)])
  yl <- range(D$y0, D$y1); m <- g[!g$lig, ]; xr <- range(g$x0, g$x1); pad <- 0.03 * diff(xr)
  p <- ggplot2::ggplot() + ggplot2::geom_rect(data = D, ggplot2::aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = D$fill, colour = NA)
  if (any(g$lig)) { k <- g[g$lig, ]; p <- p + ggplot2::annotate("rect", xmin = k$x0, xmax = k$x1, ymin = yl[1], ymax = yl[2], fill = NA, colour = if (export) "grey30" else tok$line_strong, linewidth = 0.35) }
  if (L$bar) p <- p + ggplot2::geom_point(data = data.frame(x = mean(xr), y = mean(yl), v = c(0, 1)), ggplot2::aes(x, y, colour = v), alpha = 0) +
    ggplot2::scale_colour_gradientn(colours = pal, limits = c(0, 1), breaks = c(0, 0.5, 1), name = "dF/dT\n(scaled)", labels = if (L$cut > 0) function(b) sprintf("%.2f", L$cut + b * (1 - L$cut)) else ggplot2::waiver()) + ggplot2::guides(colour = ggplot2::guide_colourbar(barwidth = ggplot2::unit(pt * 0.9, "pt"), barheight = ggplot2::unit(pt * 7, "pt"), frame.colour = if (export) "grey40" else tok$line_strong, ticks = FALSE))
  if ((!even && (L$line || L$dots)) || (even && L$heat_tm)) {
    q <- Q[seq_len(nrow(m)), ]; q$x <- m$x; q$gi <- if (pan) m$gi else 1L; q$e <- q[[L$err]]; q <- q[is.finite(q$tm), ]; co <- L$tm_col; s <- pt / 8; k <- q$um > 0
    if (L$dots) { V <- do.call(rbind, lapply(seq_len(nrow(q)), function(i) if (length(q$vals[[i]]) > 1) data.frame(x = q$x[i], y = q$vals[[i]]))); if (!is.null(V)) p <- p + ggplot2::geom_point(data = V, ggplot2::aes(x, y), colour = co, size = 1.1 * s, alpha = 0.6) }
    if (pan) {
      if (L$join_tm) p <- p + ggplot2::geom_line(data = q[q$gi %in% q$gi[duplicated(q$gi)], ], ggplot2::aes(x, tm, group = gi), colour = co, linewidth = 0.65 * s)
    } else if (L$line || even) {
      if (sum(k) > 1) p <- p + ggplot2::geom_line(data = q[k, ], ggplot2::aes(x, tm), colour = co, linewidth = 0.65 * s)
      if (any(!k) && any(k)) p <- p + ggplot2::geom_line(data = q[c(which(!k)[1], which(k)[which.min(q$um[k])]), ], ggplot2::aes(x, tm), colour = co, linewidth = 0.65 * s, linetype = if (even) "solid" else "22")
    }
    if (pan || L$line || even) {
      eb <- q[is.finite(q$e), ]; if (nrow(eb)) p <- p + ggplot2::geom_errorbar(data = eb, ggplot2::aes(x = x, ymin = tm - e, ymax = tm + e), colour = co, width = 0.035 * diff(xr), linewidth = 0.55 * s)
      p <- p + ggplot2::geom_point(data = q, ggplot2::aes(x, tm), shape = 21, fill = co, colour = if (L$tm_col == "#FFFFFF") "grey30" else "white", size = 2.3 * s, stroke = 0.35 * s)
    }
  }
  if (pan) return(.ct_panel_axes(p, g, m, Q, L, even, pt, tok, export, wide, xr, pad, yl, ink))
  # axis
  z <- m$um == 0; ttl <- if (nzchar(L$x_title)) L$x_title else if (!even && L$log) sprintf("log [%s (%s)]", L$ligand, L$unit) else sprintf("%s (%s)", L$ligand, L$unit)
  if (!even && L$log) { lx <- c(min(m$x0[!z]), max(m$x1[!z])); b <- seq(ceiling(lx[1]), floor(lx[2] + 1e-9)); if (lx[2] < ceiling(lx[1]) || length(b) < 2) b <- pretty(lx, 4); b <- b[b >= lx[1] & b <= lx[2]]; br <- c(m$x[z], b); lb <- c(rep(paste0("no\n", L$ligand), sum(z)), format(b, trim = TRUE, drop0trailing = TRUE)) } else { br <- m$x; lb <- m$amt }
  if (any(g$lig)) { br <- c(br, g$x[g$lig]); v <- .ct_conc(g$um[g$lig]); lb <- c(lb, paste(c(if (nzchar(v)) v, L$ligand, "alone"), collapse = "\n")) }
  if (!even && any(z) && any(!z)) { bx <- (max(m$x1[z]) + min(m$x0[!z])) / 2; d <- 0.008 * diff(xr); h <- 0.014 * diff(yl)                 # the axis is broken between the zero and the rest
    p <- p + ggplot2::annotate("segment", x = bx - 2 * d, xend = bx + 2 * d, y = yl[1], yend = yl[1], colour = if (export) "white" else tok$surface, linewidth = 1.6) + ggplot2::annotate("segment", x = bx + c(-2, 0.6) * d - 0.7 * d, xend = bx + c(-2, 0.6) * d + 1.4 * d, y = yl[1] - h, yend = yl[1] + h, colour = ink, linewidth = 0.35) }
  p + ggplot2::scale_x_continuous(breaks = br, labels = lb) + ggplot2::scale_y_continuous(breaks = scales::breaks_extended(7)) + ggplot2::coord_cartesian(xlim = xr + c(-pad, pad), ylim = yl, expand = FALSE, clip = "off") +
    ggplot2::labs(x = ttl, y = "Temperature (°C)", title = if (nzchar(L$title)) L$title) + cpm_theme(pt, tok, export) +
    ggplot2::theme(legend.position = "right", legend.justification = "top", legend.title = ggplot2::element_text(size = pt * 0.95, colour = ink), axis.text.x = ggplot2::element_text(lineheight = 0.9), plot.title = ggplot2::element_text(face = "bold", size = pt + 1), plot.margin = ggplot2::margin(6, 8, 4, 4))
}
# A panel's names: each column's below, its group's above, and the shifts just above the
# columns. With one column per group, the group's name goes below instead.
.ct_panel_axes <- function(p, g, m, Q, L, even, pt, tok, export, wide, xr, pad, yl, ink) {
  one <- max(table(m$gi)) == 1; slot <- max(0.08, wide - pt * ((if (L$bar) 10.5 else 5) / 72)) / (diff(xr) + 2 * pad); lab <- ifelse(g$lig, paste(g$name, "alone"), if (one) g$g else g$amt); ax <- .qc_x(lab, slot, pt, export); none <- ggplot2::element_blank()
  G <- if (one) NULL else do.call(rbind, lapply(split(m, m$gi), function(d) data.frame(x = mean(d$x), n = nrow(d), g = d$g[1], stringsAsFactors = FALSE))); gl <- if (!is.null(G)) .qc_wrap(G$g, pt, slot * (min(G$n) + 0.4)); tilt <- !is.null(G) && is.null(gl); if (tilt) gl <- G$g
  q <- Q[seq_len(nrow(m)), ]; k <- which(!q$zero & is.finite(q$dtm)); sz <- min(pt * 0.9, pt * 0.9 * slot * 0.92 / .qc_w("+88.8", pt * 0.9)); up <- L$shift && (!even || L$heat_tm) && length(k) && sz >= 0.6 * pt
  if (up) p <- p + ggplot2::annotate("text", x = m$x[k], y = yl[2], label = cpm_sign(q$dtm[k]), vjust = -1, size = sz / ggplot2::.pt, colour = ink) + ggplot2::annotate("text", x = xr[1] - pad, y = yl[2], label = "ΔTm", hjust = 1.12, vjust = -1, size = sz / ggplot2::.pt, colour = ink)
  over <- if (up) 2.2 * pt else 3; h <- unique(m$amt); ttl <- if (nzchar(L$x_title)) L$x_title else if (one && length(h) == 1) h
  p + ggplot2::scale_x_continuous(breaks = g$x, labels = ax$lab, sec.axis = if (is.null(G)) ggplot2::waiver() else ggplot2::sec_axis(~ ., breaks = G$x, labels = gl)) + ggplot2::scale_y_continuous(breaks = scales::breaks_extended(7)) +
    ggplot2::coord_cartesian(xlim = xr + c(-pad, pad), ylim = yl, expand = FALSE, clip = "off") + ggplot2::labs(x = ttl, y = "Temperature (°C)", title = if (nzchar(L$title)) L$title) + cpm_theme(pt, tok, export) + ax$theme +
    ggplot2::theme(legend.position = "right", legend.justification = "top", legend.title = ggplot2::element_text(size = pt * 0.95, colour = ink), axis.title.x = if (is.null(ttl)) none else ggplot2::element_text(), axis.title.x.top = none, axis.line.x.top = none, axis.ticks.x.top = none, axis.ticks.length.x.top = ggplot2::unit(0, "pt"),
      axis.text.x.top = if (tilt) ggplot2::element_text(size = pt, face = "bold", colour = ink, angle = 40, hjust = 0, vjust = 0, margin = ggplot2::margin(b = over)) else ggplot2::element_text(size = pt, face = "bold", colour = ink, angle = 0, hjust = 0.5, lineheight = 0.9, vjust = 0, margin = ggplot2::margin(b = over)),
      plot.title = ggplot2::element_text(face = "bold", size = pt + 1, margin = ggplot2::margin(b = if (one) over + 2 else 6)), plot.margin = ggplot2::margin(if (one && !nzchar(L$title)) over + 4 else 6, 8, 4, 4 + 72 * ax$left))
}
# Every repeat's trace, with all its peaks and the one used for the Tm. The Tm isn't
# looked for in the grey parts.
.ct_check_figure <- function(C, ncol, pt, tok, export) {
  ink <- if (export) "black" else tok$ink; col <- stats::setNames(tok$data[(seq_along(levels(C$tr$run)) - 1) %% length(tok$data) + 1], levels(C$tr$run)); xr <- range(C$tr$T); sh <- data.frame(x0 = c(-Inf, C$lim[2]), x1 = c(C$lim[1], Inf)); sh <- sh[c(C$lim[1] > xr[1], C$lim[2] < xr[2]), ]
  p <- ggplot2::ggplot(C$tr, ggplot2::aes(T, y, colour = run)); if (nrow(sh)) p <- p + ggplot2::geom_rect(data = sh, ggplot2::aes(xmin = x0, xmax = x1, ymin = -Inf, ymax = Inf), fill = if (export) "grey92" else .ct_mix(tok$ink3, tok$surface), inherit.aes = FALSE)
  p <- p + ggplot2::geom_line(linewidth = 0.06 * pt, show.legend = TRUE)
  if (!is.null(C$pk)) p <- p + ggplot2::geom_point(data = C$pk[!C$pk$used, ], ggplot2::aes(T, h), shape = 21, fill = if (export) "white" else tok$surface, size = pt * 0.15, stroke = 0.45, show.legend = FALSE) +
    ggplot2::geom_point(data = C$pk[C$pk$used, ], ggplot2::aes(T, h), size = pt * 0.23, show.legend = FALSE)
  p <- p + ggplot2::geom_text(data = C$tm, ggplot2::aes(x = Inf, y = Inf, label = ifelse(is.finite(tm), sprintf("%.1f", tm), "no peak"), vjust = 1.25 * line + 0.1), hjust = 1.15, fontface = "bold", size = pt * 0.95 / ggplot2::.pt, show.legend = FALSE)   # listed in the corner, where they can't overlap
  p + ggplot2::facet_wrap(~ panel, ncol = ncol, scales = "free_y") + ggplot2::scale_colour_manual(values = col) + ggplot2::scale_x_continuous(breaks = scales::breaks_width(10), expand = ggplot2::expansion(mult = 0.01)) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, 0.22)), breaks = scales::breaks_extended(4)) +
    ggplot2::labs(x = "Temperature (°C)", y = "dF/dT") + cpm_theme(pt, tok, export) + ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(colour = ink, face = "bold", hjust = 0, size = pt))
}
.ct_mix <- function(a, b, f = 0.12) { x <- grDevices::col2rgb(a) * f + grDevices::col2rgb(b) * (1 - f); grDevices::rgb(x[1], x[2], x[3], maxColorValue = 255) }
