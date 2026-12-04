################################################################################
#  ws_bca.R  --  Protein quantification: BCA assay (Dec 2026 redesign)
################################################################################
#
#  Reads a SoftMax Pro export: the plate's raw readings and the Standards and
#  unknown groups (read_softmax_bca() in inst/analytics). The standard curve
#  is a straight line through the mean of each standard, the same fit SoftMax
#  Pro uses, so with every well in use its results are reproduced. On top of
#  that, wells can be left out and samples added from any wells on the plate.
#  SoftMax's own result for each of its samples is shown as a cross-check.
#  Several dilutions of one protein can be averaged into one final value.
#
#  Lives inside the Protein quantification workspace (R/ws_quant.R).
#
################################################################################

BCA_TABLE_TITLE <- "BCA Assay Protein Yield Summary"

# ---- Reading the file ------------------------------------------------------------
# "a01 " -> "A1"; anything that isn't a well ID is returned as typed.
.bca_norm_well <- function(w) {
  w <- toupper(gsub("\\s", "", as.character(w)))
  ok <- !is.na(w) & grepl("^[A-P][0-9]{1,2}$", w)
  w[ok] <- paste0(substr(w[ok], 1, 1), as.integer(substring(w[ok], 2)))
  w
}

# Raw readings from the "Plate:" block, in column format (wells across) or
# plate format (one line per plate row). NULL if there is no such block.
.bca_read_plate <- function(lines) {
  i <- which(grepl("^Plate:", trimws(lines)))[1]
  if (is.na(i)) return(NULL)
  split <- function(l) trimws(strsplit(l, "\t", fixed = TRUE)[[1]])
  nums <- suppressWarnings(as.numeric(split(lines[i])))
  wl <- nums[is.finite(nums) & nums >= 230 & nums <= 1000][1]
  block <- lines[seq(i + 1, min(length(lines), i + 60))]
  end <- which(grepl("^~End", trimws(block)))[1]
  if (!is.na(end)) block <- block[seq_len(end - 1)]
  cells <- lapply(block, split)
  if (!length(cells)) return(NULL)
  is_well <- function(x) grepl("^[A-P][0-9]{1,2}$", x)
  h <- which(vapply(cells, function(c) sum(is_well(c)) >= 2, TRUE))[1]
  if (!is.na(h) && h < length(cells)) {
    idx <- which(is_well(cells[[h]]))
    out <- data.frame(well = cells[[h]][idx], value = suppressWarnings(as.numeric(cells[[h + 1]][idx])),
                      stringsAsFactors = FALSE)
  } else {
    h <- which(vapply(cells, function(c) sum(grepl("^[0-9]{1,2}$", c)) >= 2 && "1" %in% c, TRUE))[1]
    if (is.na(h)) return(NULL)
    idx <- which(grepl("^[0-9]{1,2}$", cells[[h]]))
    rows <- list()
    for (j in seq(h + 1, length.out = min(16, length(cells) - h))) {
      v <- suppressWarnings(as.numeric(cells[[j]][idx]))
      if (all(is.na(v))) break
      rows[[length(rows) + 1]] <- data.frame(well = paste0(LETTERS[length(rows) + 1], cells[[h]][idx]), value = v,
                                             stringsAsFactors = FALSE)
    }
    if (!length(rows)) return(NULL)
    out <- do.call(rbind, rows)
  }
  out$well <- .bca_norm_well(out$well)
  list(wells = out, wl = wl)
}

# One SoftMax Pro export -> list(wells, std, samples, wl, plate_ok, meta).
#   wells:   every reading on the plate (well, value, row, col)
#   std:     standard wells (well, conc, value)
#   samples: SoftMax's unknowns, one entry per sample: name, wells, dilution,
#            sm (SoftMax's result, mg/mL)
.bca_read_file <- function(path) {
  # The SoftMax reader lives in inst/analytics. Shiny doesn't source global.R
  # for an app.R app, so load it here if it isn't loaded yet.
  if (!ensure_helper_loaded("softmax_bca_improved.R", c("read_softmax_bca", ".read_file_safe")))
    stop("The SoftMax Pro reader (inst/analytics/softmax_bca_improved.R) could not be loaded.")
  raw <- read_softmax_bca(path)
  g <- raw$groups
  if (is.null(g) || !nrow(g)) stop("No groups found. Is this a SoftMax Pro export?")
  if (!all(c("wells", "value") %in% names(g))) stop("The groups need Wells and Value columns.")
  g$wells <- .bca_norm_well(g$wells)
  is_std <- grepl("standard", g$group, ignore.case = TRUE)
  if (!any(is_std)) stop(sprintf("No Standards group (groups found: %s).", paste(unique(g$group), collapse = ", ")))
  if (!"conc" %in% names(g)) stop("The Standards group has no Conc column.")
  pl <- tryCatch(.bca_read_plate(.read_file_safe(path)), error = function(e) NULL)
  wells <- if (!is.null(pl)) pl$wells else data.frame(well = character(0), value = numeric(0), stringsAsFactors = FALSE)
  # Wells named in the groups but missing from the plate block keep the group's value.
  extra <- g[!is.na(g$wells) & !(g$wells %in% wells$well), , drop = FALSE]
  if (nrow(extra)) wells <- rbind(wells, data.frame(well = extra$wells, value = extra$value, stringsAsFactors = FALSE))
  wells <- wells[!duplicated(wells$well) & grepl("^[A-P][0-9]{1,2}$", wells$well), , drop = FALSE]
  wells$row <- match(substr(wells$well, 1, 1), LETTERS)
  wells$col <- as.integer(substring(wells$well, 2))
  val <- function(w) wells$value[match(w, wells$well)]

  s <- g[is_std & !is.na(g$wells), , drop = FALSE]
  std <- data.frame(well = s$wells, conc = s$conc, value = val(s$wells), stringsAsFactors = FALSE)
  std <- std[is.finite(std$conc), , drop = FALSE]
  if (length(unique(std$conc)) < 2) stop("The Standards group needs at least two concentrations.")

  first <- function(x) { x <- x[is.finite(x)]; if (length(x)) x[1] else NA_real_ }
  u <- g[!is_std & !is.na(g$wells), , drop = FALSE]
  samples <- list()
  for (gn in unique(u$group)) {
    ug <- u[u$group == gn, , drop = FALSE]
    key <- if ("sample" %in% names(ug)) ifelse(is.na(ug$sample), "", ug$sample) else rep("", nrow(ug))
    for (k in unique(key)) {
      rows <- ug[key == k, , drop = FALSE]
      dil <- if ("dilution" %in% names(rows)) first(rows$dilution) else NA_real_
      if (!is.finite(dil) || dil <= 0) dil <- 1
      sm <- if ("adjresult" %in% names(rows)) first(rows$adjresult)
            else if ("meanresult" %in% names(rows)) first(rows$meanresult) * dil else NA_real_
      samples[[length(samples) + 1]] <- list(name = trimws(paste(gn, k)), wells = unique(rows$wells),
                                             dilution = dil, sm = sm)
    }
  }
  list(wells = wells, std = std, samples = samples, wl = if (is.null(pl)) NA_real_ else pl$wl,
       plate_ok = !is.null(pl), meta = raw$meta)
}

# "A1-A3, B4" -> wells. A range is the block between its two corners.
.bca_parse_wells <- function(spec) {
  toks <- trimws(unlist(strsplit(spec %||% "", "[,;]")))
  toks <- toupper(gsub("\\s", "", toks[nzchar(toks)]))
  wells <- character(0); bad <- character(0)
  for (tk in toks) {
    m <- regmatches(tk, regexec("^([A-P])([0-9]{1,2})[-:–]([A-P])([0-9]{1,2})$", tk))[[1]]
    if (length(m)) {
      rr <- seq(match(m[2], LETTERS), match(m[4], LETTERS)); cc <- seq(as.integer(m[3]), as.integer(m[5]))
      wells <- c(wells, as.vector(t(outer(LETTERS[rr], cc, paste0))))
    } else if (grepl("^[A-P][0-9]{1,2}$", tk)) wells <- c(wells, .bca_norm_well(tk))
    else bad <- c(bad, tk)
  }
  list(wells = unique(wells), bad = bad)
}

# ---- Calculation -------------------------------------------------------------------
# One row per standard concentration, from the wells still in use.
.bca_levels <- function(std, ex) {
  if (is.null(std) || !nrow(std)) return(NULL)
  std$used <- !(std$well %in% ex) & is.finite(std$value)
  do.call(rbind, lapply(sort(unique(std$conc)), function(cc) {
    s <- std[std$conc == cc, , drop = FALSE]; v <- s$value[s$used]
    m <- if (length(v)) mean(v) else NA_real_
    data.frame(conc = cc, n = length(v), n_all = nrow(s), wells = paste(s$well, collapse = ", "), mean = m,
               sd = if (length(v) > 1) stats::sd(v) else NA_real_,
               cv = if (length(v) > 1 && m != 0) 100 * stats::sd(v) / m else NA_real_, stringsAsFactors = FALSE)
  }))
}

# Least-squares line through the mean of each standard (as SoftMax Pro).
.bca_fit <- function(lv) {
  if (is.null(lv)) return(NULL)
  lv <- lv[lv$n > 0 & is.finite(lv$mean), , drop = FALSE]
  if (nrow(lv) < 2) return(NULL)
  m <- stats::lm(mean ~ conc, data = lv)
  b <- unname(stats::coef(m))
  if (!all(is.finite(b)) || b[2] == 0) return(NULL)
  list(model = m, intercept = b[1], slope = b[2], r2 = summary(m)$r.squared, n = nrow(lv),
       a_range = range(lv$mean), c_range = range(lv$conc))
}
.bca_inverse <- function(fit, a) (a - fit$intercept) / fit$slope
.bca_equation <- function(fit, d = 4) {
  if (is.null(fit)) return("")
  sprintf("y = %.*fx %s %.*f", d, fit$slope, if (fit$intercept < 0) "−" else "+", d, abs(fit$intercept))
}

# One row per sample: the mean absorbance of its wells in use, read off the
# line, times its dilution.
.bca_results <- function(wells, samples, ex, fit) {
  if (!length(samples)) return(NULL)
  do.call(rbind, lapply(samples, function(s) {
    v <- wells$value[match(s$wells, wells$well)]
    used <- !(s$wells %in% ex) & is.finite(v); a <- v[used]
    ma <- if (length(a)) mean(a) else NA_real_
    res <- if (!is.null(fit) && is.finite(ma)) .bca_inverse(fit, ma) else NA_real_
    conc <- res * s$dilution
    cv <- if (length(a) > 1 && is.finite(ma) && ma != 0) 100 * stats::sd(a) / ma else NA_real_
    off <- !is.null(fit) && length(a) && any(a < fit$a_range[1] | a > fit$a_range[2])
    differs <- is.finite(s$sm) && is.finite(conc) && abs(conc - s$sm) > max(0.02 * abs(s$sm), 0.005)
    notes <- c(if (!length(a)) "No wells in use", if (off) "Outside the standards",
               if (is.finite(cv) && cv > 10) sprintf("CV %.0f%%", cv),
               if (differs) if (length(ex)) "Differs from SoftMax (wells left out)" else "Differs from SoftMax")
    data.frame(id = s$id, name = s$name, wells = paste(s$wells, collapse = ", "), n = length(a), n_all = length(s$wells),
               mean = ma, cv = cv, result = res, dilution = s$dilution, conc = conc, sm = s$sm,
               volume = s$volume, yield = conc * s$volume, note = paste(notes, collapse = "; "),
               stringsAsFactors = FALSE)
  }))
}

# The results table: one row per sample, with averaged samples gathered under
# a row holding their mean. kind: "single", "avg" (the mean) or "member" (one
# dilution in it). Each dilution is corrected for its dilution factor first,
# then the concentrations are averaged with equal weight. Volume and yield
# belong to the undiluted protein, so they sit on the mean, not its members.
# `groups`: id -> list(id, name, members, volume).
.bca_table <- function(res, groups = list()) {
  if (is.null(res) || !nrow(res)) return(NULL)
  res$kind <- "single"; res$group <- ""; res$sd <- NA_real_; res$n_avg <- NA_integer_
  for (g in groups) { i <- res$id %in% g$members; res$kind[i] <- "member"; res$group[i] <- g$id }
  out <- list(); done <- character(0)
  for (k in seq_len(nrow(res))) {
    gid <- res$group[k]
    if (!nzchar(gid)) { out[[length(out) + 1]] <- res[k, ]; next }
    if (gid %in% done) next
    done <- c(done, gid); g <- groups[[gid]]
    m <- res[res$group == gid, , drop = FALSE]
    v <- m$conc[is.finite(m$conc)]; mu <- if (length(v)) mean(v) else NA_real_
    sdv <- if (length(v) > 1) stats::sd(v) else NA_real_
    cv <- if (is.finite(sdv) && mu != 0) 100 * sdv / abs(mu) else NA_real_
    n_out <- sum(grepl("Outside the standards", m$note)); n_skip <- nrow(m) - length(v)
    note <- c(if (is.finite(cv) && cv > 10) sprintf("Dilutions disagree (CV %.0f%%)", cv),
              if (n_out) sprintf("%d of %d outside the standards", n_out, nrow(m)),
              if (n_skip) sprintf("%d not counted: no wells in use", n_skip))
    a <- m[1, ]
    a$id <- gid; a$kind <- "avg"; a$group <- gid; a$name <- g$name; a$wells <- paste(m$wells, collapse = ", ")
    a$n <- sum(m$n); a$n_all <- sum(m$n_all); a$mean <- NA_real_; a$cv <- cv; a$result <- NA_real_; a$dilution <- NA_real_
    a$conc <- mu; a$sd <- sdv; a$n_avg <- length(v); a$volume <- g$volume; a$yield <- mu * g$volume
    a$sm <- if (all(is.finite(m$sm))) mean(m$sm) else NA_real_
    a$note <- paste(note, collapse = "; ")
    m$volume <- NA_real_; m$yield <- NA_real_
    out <- c(out, list(a, m))
  }
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}
# "Mean of 3" for an averaged row.
.bca_mean_of <- function(n) sprintf("mean of %d", n)

# ---- Example file ----------------------------------------------------------------------
.bca_example_path <- function() {
  base <- if (exists("app_dir", envir = globalenv())) get("app_dir", envir = globalenv()) else getwd()
  p <- unique(c(file.path(base, "inst", "examples", "bca_example.xls"), file.path("inst", "examples", "bca_example.xls")))
  p <- p[file.exists(p)][1]
  if (is.na(p)) NULL else p
}


# ==== UI ===============================================================================
bca_ws_ui <- function(id, method_switch = NULL) {
  ns <- shiny::NS(id)
  nav <- shiny::tagList(
    shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")),
    shiny::div(class = "nv-head", shiny::span("Plate")),
    shiny::uiOutput(ns("plate_row")),
    shiny::div(class = "nv-open",
      shiny::fileInput(ns("file"), NULL, accept = c(".xls", ".txt"), buttonLabel = "Open…",
                       placeholder = "SoftMax Pro export")),
    shiny::div(class = "nv-links", shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example")),
    shiny::div(class = "nv-head", shiny::span("Samples"), shiny::span(shiny::textOutput(ns("n_samples"), inline = TRUE))),
    shiny::uiOutput(ns("sample_list")),
    shiny::div(class = "nv-note", "Tick to show a sample on the curve; click to select it. Add samples from any wells under Add a sample.")
  )

  toolbar <- shiny::tagList(
    method_switch,
    shiny::div(class = "seg", shiny::radioButtons(ns("view"), NULL, c("Standard curve" = "curve", "Plate" = "plate"),
                                                  selected = "curve", inline = TRUE)),
    shiny::span(class = "hint", "Click a well, on the curve or the plate, to leave it out"),
    shiny::div(class = "r", shiny::actionButton(ns("export_open"), "Export figure…", class = "cg-btn primary"))
  )

  plot <- shiny::tagList(
    shiny::conditionalPanel("input.view != 'plate'", ns = ns, class = "ws-fill",
      plotly::plotlyOutput(ns("plot"), height = "100%")),
    shiny::conditionalPanel("input.view == 'plate'", ns = ns, class = "ws-fill", style = "display:none",
      shiny::uiOutput(ns("plate_view"), class = "plate-wrap")))

  props <- shiny::tagList(
    pp_group("Standard curve",
      pp_fld("Standard protein", shiny::textInput(ns("std_name"), NULL, "BSA", width = "110px")),
      shiny::uiOutput(ns("fit_readout")),
      shiny::uiOutput(ns("left_out")),
      shiny::div(class = "hint", "A straight line through the mean of each standard, as SoftMax Pro fits it. Click a well on the curve or the plate to leave it out or put it back.")),
    pp_group("Selected sample", shiny::uiOutput(ns("sample_editor"))),
    pp_group("Average dilutions", shiny::uiOutput(ns("avg_ui"))),
    pp_group("Add a sample",
      pp_fld("Name", shiny::textInput(ns("add_name"), NULL, "", placeholder = "e.g. UCP1 prep 2", width = "150px")),
      pp_fld("Wells", shiny::textInput(ns("add_wells"), NULL, "", placeholder = "e.g. G1-G3", width = "150px")),
      pp_fld("Dilution (×)", shiny::numericInput(ns("add_dil"), NULL, 1, min = 0.001, step = 1)),
      shiny::div(class = "row-btns", shiny::actionButton(ns("add_go"), "Add sample", class = "cg-btn primary")),
      shiny::div(class = "hint", "Wells: single (G1), list (G1, G2) or a block between two corners (G1-G3, A1-B3)."),
      open = FALSE),
    pp_group("Results",
      pp_fld("Decimal places", shiny::numericInput(ns("digits"), NULL, 2, min = 0, max = 6, step = 1)),
      pp_fld("Table title", shiny::textInput(ns("tbl_title"), NULL, BCA_TABLE_TITLE, width = "150px")),
      shiny::div(class = "hint", "Concentration = (A − intercept) / slope × dilution. Yield = concentration × volume. An average is the mean of its dilutions' concentrations.")),
    pp_group("Display",
      shiny::checkboxInput(ns("show_wells"), "Show each standard well", TRUE),
      shiny::checkboxInput(ns("show_band"), "95% confidence band", TRUE),
      shiny::checkboxInput(ns("show_samples"), "Show samples on the curve", TRUE),
      shiny::div(class = "hint", "Exported figures show the same as the screen."))
  )

  ws_layout(
    nav = nav, toolbar = toolbar, plot = plot,
    dock_title = shiny::div(class = "seg", shiny::radioButtons(ns("dock_tab"), NULL,
      c("Samples" = "samples", "Standards" = "standards"), selected = "samples", inline = TRUE)),
    dock_sub = shiny::textOutput(ns("dock_sub"), inline = TRUE),
    dock_actions = shiny::tagList(
      shiny::uiOutput(ns("copy_btn"), inline = TRUE),
      shiny::downloadButton(ns("dl_csv"), "CSV", class = "cg-btn"),
      shiny::downloadButton(ns("dl_xlsx"), "Excel", class = "cg-btn"),
      shiny::downloadButton(ns("dl_table_png"), "Table image", class = "cg-btn")),
    dock = shiny::tagList(
      shiny::conditionalPanel("input.dock_tab != 'standards'", ns = ns, reactable::reactableOutput(ns("samples_tbl"))),
      shiny::conditionalPanel("input.dock_tab == 'standards'", ns = ns, style = "display:none",
                              reactable::reactableOutput(ns("std_tbl")))),
    props = props,
    status = shiny::uiOutput(ns("status"))
  )
}


# ==== Server ===========================================================================
bca_ws_server <- function(id, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    src <- ns("plot")

    plate      <- shiny::reactiveVal(NULL)        # .bca_read_file() + name, file, example
    samples    <- shiny::reactiveVal(list())      # id -> list(id, name, wells, dilution, volume, sm, source, col_idx, visible)
    groups     <- shiny::reactiveVal(list())      # averages: id -> list(id, name, members, volume)
    excluded   <- shiny::reactiveVal(character(0))
    sel_sample <- shiny::reactiveVal(NULL)        # a sample id or an average's id
    counter    <- new.env(parent = emptyenv()); counter$n <- 0L; counter$g <- 0L

    group_of <- function(id) { for (g in groups()) if (id %in% g$members) return(g); NULL }
    # Dilutions averaged together share the first one's colour.
    smp_colour <- function(s, tok) {
      g <- group_of(s$id); i <- if (is.null(g)) s$col_idx else samples()[[g$members[1]]]$col_idx
      tok$data[((i + 1L) %% length(tok$data)) + 1L]
    }
    new_sample <- function(name, wells, dilution = 1, sm = NA_real_, source = "added", volume = 1) {
      counter$n <- counter$n + 1L
      used <- vapply(samples(), `[[`, 0L, "col_idx")
      ci <- setdiff(seq_len(6), used)[1]; if (is.na(ci)) ci <- (length(used) %% 6) + 1L
      list(id = paste0("s", counter$n), name = name, wells = wells, dilution = dilution, volume = volume,
           sm = sm, source = source, col_idx = ci, visible = TRUE)
    }

    # ---- Opening a file --------------------------------------------------------
    open_file <- function(path, name, example = FALSE) {
      d <- tryCatch(.bca_read_file(path), error = function(e) e)
      if (inherits(d, "error")) {
        shiny::showNotification(paste0("Couldn't open ", name, ": ", conditionMessage(d)), type = "error", duration = 10)
        return(invisible(FALSE))
      }
      d$name <- tools::file_path_sans_ext(name); d$file <- name; d$example <- example
      samples(list()); groups(list()); excluded(character(0)); counter$n <- 0L
      sm <- list()
      for (s in d$samples) {
        x <- new_sample(s$name, s$wells, s$dilution, s$sm, "file")
        samples(c(samples(), stats::setNames(list(x), x$id))); sm[[x$id]] <- x
      }
      plate(d); sel_sample(if (length(sm)) names(sm)[1] else NULL)
      invisible(TRUE)
    }
    load_example <- function() {
      p <- .bca_example_path()
      if (is.null(p)) { shiny::showNotification("The example file is missing from inst/examples.", type = "error"); return() }
      open_file(p, "251114_CE_HsUCP1_Lipids_Final_Columns.xls", example = TRUE)
    }
    shiny::observeEvent(input$file, open_file(input$file$datapath[1], input$file$name[1]), ignoreInit = TRUE)
    shiny::observeEvent(input$load_example, load_example(), ignoreInit = TRUE)
    shiny::observeEvent(input$clear, {
      shiny::updateTextInput(session, "std_name", value = "BSA")
      shiny::updateTextInput(session, "tbl_title", value = BCA_TABLE_TITLE)
      shiny::updateNumericInput(session, "digits", value = 2)
      load_example()
    }, ignoreInit = TRUE)
    first <- shiny::observe({ first$destroy(); tryCatch(load_example(), error = function(e)
      message("[BCA] example load failed: ", conditionMessage(e))) })

    # ---- Calculation ---------------------------------------------------------------
    std_levels <- shiny::reactive({ p <- plate(); if (is.null(p)) NULL else .bca_levels(p$std, excluded()) })
    fit <- shiny::reactive(.bca_fit(std_levels()))
    results <- shiny::reactive({
      p <- plate(); if (is.null(p)) return(NULL)
      .bca_results(p$wells, samples(), excluded(), fit())
    })
    table_rows <- shiny::reactive(.bca_table(results(), groups()))
    digits <- shiny::reactive({ d <- suppressWarnings(as.integer(input$digits)); if (length(d) && is.finite(d)) max(0L, min(6L, d)) else 2L })
    std_name <- shiny::reactive({ s <- trimws(input$std_name %||% ""); if (nzchar(s)) s else "Standard" })
    wl <- shiny::reactive({ w <- plate()$wl; if (length(w) && is.finite(w)) w else 562 })

    toggle_well <- function(w) {
      p <- plate(); if (is.null(p) || !nzchar(w %||% "")) return()
      known <- c(p$std$well, unlist(lapply(samples(), `[[`, "wells")))
      if (!(w %in% known)) return()
      ex <- excluded(); excluded(if (w %in% ex) setdiff(ex, w) else c(ex, w))
    }
    shiny::observeEvent(input$well_click, toggle_well(input$well_click))
    shiny::observeEvent(suppressWarnings(plotly::event_data("plotly_click", source = src, priority = "event")), {
      e <- plotly::event_data("plotly_click", source = src)
      cd <- e$customdata[1]
      if (!is.null(cd) && grepl("^well:", cd)) toggle_well(sub("^well:", "", cd))
      else if (!is.null(cd) && grepl("^smp:", cd)) sel_sample(sub("^smp:", "", cd))
    })
    shiny::observeEvent(input$use_all, excluded(character(0)))

    # ---- Navigator --------------------------------------------------------------------
    output$plate_row <- shiny::renderUI({
      p <- plate()
      if (is.null(p)) return(shiny::div(class = "nv-note", "No plate open."))
      shiny::div(class = "nv-row sel", title = p$file,
        shiny::span(class = "nm", p$name),
        if (isTRUE(p$example)) shiny::span(class = "tag-example", "EXAMPLE")
        else shiny::span(class = "mt", sprintf("%d wells", sum(is.finite(p$wells$value)))))
    })
    output$n_samples <- shiny::renderText(length(samples()))
    output$sample_list <- shiny::renderUI({
      sm <- samples(); tok <- cg_tokens(dark()); r <- table_rows(); d <- digits()
      if (is.null(r)) return(shiny::div(class = "nv-note", "No samples yet."))
      shiny::tagList(lapply(seq_len(nrow(r)), function(k) {
        conc <- r$conc[k]
        if (r$kind[k] == "avg") return(
          shiny::div(class = paste("nv-row avg", if (identical(r$id[k], sel_sample())) "sel"),
            onclick = .js_event(ns("pick_sample"), sprintf("'%s'", r$id[k])), title = paste(r$name[k], .bca_mean_of(r$n_avg[k])),
            shiny::span(class = "nm", r$name[k]),
            shiny::span(class = "mt", if (is.finite(conc)) sprintf("%.*f mg/mL", d, conc) else "—")))
        s <- sm[[r$id[k]]]
        shiny::div(class = paste("nv-row", if (r$kind[k] == "member") "member", if (identical(s$id, sel_sample())) "sel"),
          onclick = .js_event(ns("pick_sample"), sprintf("'%s'", s$id)), title = paste("Wells", paste(s$wells, collapse = ", ")),
          shiny::tags$input(type = "checkbox", checked = if (isTRUE(s$visible)) NA else NULL,
            `aria-label` = paste("Show", s$name, "on the curve"), onclick = "event.stopPropagation()",
            onchange = .js_event(ns("smp_vis"), sprintf("{id:'%s', on:this.checked}", s$id))),
          shiny::span(class = "sw", style = sprintf("background:%s", smp_colour(s, tok))),
          shiny::span(class = "nm", s$name),
          shiny::span(class = "mt", if (is.finite(conc)) sprintf("%.*f mg/mL", d, conc) else "—"))
      }))
    })
    shiny::observeEvent(input$pick_sample,
      if (input$pick_sample %in% c(names(samples()), names(groups()))) sel_sample(input$pick_sample))
    shiny::observeEvent(input$smp_vis, {
      sm <- samples(); e <- input$smp_vis
      if (!is.null(sm[[e$id]])) { sm[[e$id]]$visible <- isTRUE(e$on); samples(sm) }
    })

    # ---- Samples: edit, add, remove -----------------------------------------------------
    # list(wells) when every well has a reading, else list(msg).
    check_wells <- function(spec) {
      pw <- .bca_parse_wells(spec); p <- plate()
      if (length(pw$bad)) return(list(msg = sprintf("Not a well: %s", paste(pw$bad, collapse = ", "))))
      if (!length(pw$wells)) return(list(msg = "Give at least one well."))
      miss <- setdiff(pw$wells, p$wells$well[is.finite(p$wells$value)])
      if (length(miss)) return(list(msg = sprintf("No reading for %s on this plate.", paste(miss, collapse = ", "))))
      list(wells = pw$wells)
    }
    output$sample_editor <- shiny::renderUI({
      sm <- samples(); g <- groups()[[sel_sample() %||% ""]]
      if (!is.null(g)) {
        gsend <- function(field) .js_event(ns("avg_edit"), sprintf("{id:'%s', field:'%s', v:this.value}", g$id, field))
        return(shiny::tagList(
          pp_fld("Name", shiny::tags$input(type = "text", value = g$name, `aria-label` = "Name of the average",
            style = "width:150px", onchange = gsend("name"))),
          pp_fld("Volume (mL)", shiny::tags$input(type = "number", value = g$volume, min = "0", step = "any", class = "num",
            `aria-label` = "Volume of the undiluted sample", onchange = gsend("volume"))),
          shiny::div(class = "hint", "Averaged from:"),
          lapply(sm[g$members], function(s) shiny::div(class = "avg-mem",
            shiny::span(sprintf("%s (×%g)", s$name, s$dilution)),
            shiny::tags$button(type = "button", class = "cg-btn icon", title = "Take out of the average",
              `aria-label` = paste("Take", s$name, "out of the average"), onclick = .js_event(ns("avg_out"), sprintf("'%s'", s$id)), "×"))),
          shiny::div(class = "row-btns", shiny::actionButton(ns("avg_split"), "Undo average", class = "cg-btn"))))
      }
      s <- sm[[sel_sample() %||% ""]]
      if (is.null(s)) return(shiny::div(class = "hint", "Select a sample in the navigator or the table."))
      mg <- group_of(s$id)
      send <- function(field) .js_event(ns("smp_edit"), sprintf("{id:'%s', field:'%s', v:this.value}", s$id, field))
      shiny::tagList(
        pp_fld("Name", shiny::tags$input(type = "text", value = s$name, `aria-label` = "Sample name",
          style = "width:150px", onchange = send("name"))),
        pp_fld("Wells", shiny::tags$input(type = "text", value = paste(s$wells, collapse = ", "), `aria-label` = "Sample wells",
          style = "width:150px", onchange = send("wells"))),
        pp_fld("Dilution (×)", shiny::tags$input(type = "number", value = s$dilution, min = "0", step = "any",
          class = "num", `aria-label` = "Dilution factor", onchange = send("dilution"))),
        if (is.null(mg)) pp_fld("Volume (mL)", shiny::tags$input(type = "number", value = s$volume, min = "0", step = "any",
          class = "num", `aria-label` = "Sample volume", onchange = send("volume")))
        else shiny::div(class = "hint", sprintf("Averaged into “%s”; the volume is set there.", mg$name)),
        if (is.finite(s$sm)) shiny::div(class = "hint", sprintf("SoftMax Pro reported %.3f mg/mL for this sample.", s$sm)),
        shiny::div(class = "row-btns", shiny::actionButton(ns("smp_del"), "Remove sample", class = "cg-btn"),
          if (!is.null(mg)) shiny::tags$button(type = "button", class = "cg-btn",
            onclick = .js_event(ns("avg_out"), sprintf("'%s'", s$id)), "Take out of average")))
    })

    # ---- Averaging dilutions ------------------------------------------------------------
    # An average needs two samples; one that drops below that is undone.
    set_group <- function(g) {
      gs <- groups(); g$members <- intersect(g$members, names(samples()))
      if (length(g$members) < 2) {
        gs[[g$id]] <- NULL
        if (identical(sel_sample(), g$id)) sel_sample(if (length(g$members)) g$members[1] else names(samples())[1])
      } else gs[[g$id]] <- g
      groups(gs)
    }
    output$avg_ui <- shiny::renderUI({
      sm <- samples(); gs <- groups()
      taken <- unlist(lapply(gs, `[[`, "members"))
      free <- sm[setdiff(names(sm), taken)]
      ch <- c(vapply(gs, `[[`, "", "id"), vapply(free, `[[`, "", "id"))
      if (length(sm) < 2) return(shiny::div(class = "hint",
        "Ran several dilutions of one protein? Add each as a sample, then average them here."))
      if (length(ch) < 2) return(shiny::div(class = "hint", "Every sample is in one average. Select it in the navigator to change it."))
      names(ch) <- c(vapply(gs, function(g) sprintf("%s (average of %d)", g$name, length(g$members)), ""),
                     vapply(free, function(s) sprintf("%s (×%g)", s$name, s$dilution), ""))
      shiny::tagList(
        shiny::div(class = "hint", "Tick the dilutions of one protein:"),
        shiny::checkboxGroupInput(ns("avg_pick"), NULL, ch, selected = intersect(shiny::isolate(input$avg_pick), ch)),
        pp_fld("Name", shiny::textInput(ns("avg_name"), NULL, "", placeholder = "optional", width = "150px")),
        shiny::div(class = "row-btns", shiny::actionButton(ns("avg_go"), "Average ticked samples", class = "cg-btn primary")))
    })
    shiny::observeEvent(input$avg_go, {
      pick <- input$avg_pick; gs <- groups(); sm <- samples()
      if (length(pick) < 2) { shiny::showNotification("Tick at least two samples to average.", type = "warning"); return() }
      old <- gs[intersect(pick, names(gs))]
      members <- names(sm)[names(sm) %in% c(pick, unlist(lapply(old, `[[`, "members")))]
      nm <- trimws(input$avg_name %||% "")
      if (!nzchar(nm)) nm <- if (length(old)) old[[1]]$name else sm[[members[1]]]$name
      counter$g <- counter$g + 1L; id <- paste0("g", counter$g)
      gs[names(old)] <- NULL
      gs[[id]] <- list(id = id, name = nm, members = members, volume = if (length(old)) old[[1]]$volume else sm[[members[1]]]$volume)
      groups(gs); sel_sample(id)
      shiny::updateCheckboxGroupInput(session, "avg_pick", selected = character(0))
      shiny::updateTextInput(session, "avg_name", value = "")
    })
    shiny::observeEvent(input$avg_edit, {
      e <- input$avg_edit; gs <- groups(); g <- gs[[e$id]]; if (is.null(g)) return()
      if (e$field == "name") { if (nzchar(trimws(e$v %||% ""))) g$name <- trimws(e$v) }
      else {
        x <- suppressWarnings(as.numeric(e$v))
        if (!length(x) || !is.finite(x) || x <= 0) { shiny::showNotification("The volume must be a number above 0.", type = "warning"); return() }
        g$volume <- x
      }
      gs[[e$id]] <- g; groups(gs)
    })
    shiny::observeEvent(input$avg_out, {
      g <- group_of(input$avg_out); if (is.null(g)) return()
      g$members <- setdiff(g$members, input$avg_out); set_group(g)
    })
    shiny::observeEvent(input$avg_split, {
      gs <- groups(); g <- gs[[sel_sample() %||% ""]]; if (is.null(g)) return()
      gs[[g$id]] <- NULL; groups(gs); sel_sample(g$members[1])
    })
    shiny::observeEvent(input$smp_edit, {
      e <- input$smp_edit; sm <- samples(); s <- sm[[e$id]]; if (is.null(s)) return()
      v <- e$v %||% ""
      if (e$field == "name") { if (nzchar(trimws(v))) s$name <- trimws(v) }
      else if (e$field == "wells") {
        w <- check_wells(v)
        if (!is.null(w$msg)) { shiny::showNotification(w$msg, type = "warning"); return() }
        s$wells <- w$wells
      } else {
        x <- suppressWarnings(as.numeric(v))
        if (!length(x) || !is.finite(x) || x <= 0) {
          shiny::showNotification(sprintf("The %s must be a number above 0.", e$field), type = "warning"); return()
        }
        s[[e$field]] <- x
      }
      sm[[e$id]] <- s; samples(sm)
    })
    shiny::observeEvent(input$smp_del, {
      sm <- samples(); id <- sel_sample(); if (is.null(sm[[id %||% ""]])) return()
      g <- group_of(id)
      i <- match(id, names(sm)); sm[[id]] <- NULL; samples(sm)
      sel_sample(if (length(sm)) names(sm)[min(i, length(sm))] else NULL)
      if (!is.null(g)) set_group(g)
    })
    shiny::observeEvent(input$add_go, {
      if (is.null(plate())) return()
      w <- check_wells(input$add_wells)
      if (!is.null(w$msg)) { shiny::showNotification(w$msg, type = "warning"); return() }
      dil <- suppressWarnings(as.numeric(input$add_dil))
      if (!length(dil) || !is.finite(dil) || dil <= 0) { shiny::showNotification("The dilution must be above 0.", type = "warning"); return() }
      nm <- trimws(input$add_name %||% "")
      if (!nzchar(nm)) nm <- paste("Sample", length(samples()) + 1)
      x <- new_sample(nm, w$wells, dil)
      samples(c(samples(), stats::setNames(list(x), x$id))); sel_sample(x$id)
      shiny::updateTextInput(session, "add_name", value = ""); shiny::updateTextInput(session, "add_wells", value = "")
    })

    # ---- Properties: curve readout, wells left out ------------------------------------------
    output$fit_readout <- shiny::renderUI({
      f <- fit()
      if (is.null(f)) return(shiny::div(class = "hint note-w", "Fewer than two standards are in use, so there is no curve."))
      row <- function(k, v) shiny::tagList(shiny::span(k), shiny::span(class = "cg-num", v))
      shiny::div(class = "readout",
        row("Slope", sprintf("%.4f", f$slope)), row("Intercept", sprintf("%.4f", f$intercept)),
        row("R²", sprintf("%.4f", f$r2)), row("Standards used", sprintf("%d of %d", f$n, nrow(std_levels()))))
    })
    output$left_out <- shiny::renderUI({
      ex <- excluded()
      if (!length(ex)) return(shiny::div(class = "hint", "All wells are in use."))
      shiny::tagList(
        shiny::div(class = "hint", sprintf("Left out: %s", paste(ex, collapse = ", "))),
        shiny::div(class = "row-btns", shiny::actionButton(ns("use_all"), "Use all wells", class = "cg-btn")))
    })

    # ---- Standard curve ---------------------------------------------------------------------
    output$plot <- plotly::renderPlotly({
      tok <- cg_tokens(dark()); p <- plate()
      base <- list(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
        font = list(family = "IBM Plex Sans, Segoe UI, sans-serif", size = 12, color = tok$ink2),
        margin = list(l = 64, r = 24, t = 24, b = 50))
      if (is.null(p)) {
        pl <- plotly::plot_ly(source = src, type = "scatter", mode = "markers")
        return(do.call(plotly::layout, c(list(pl), base, list(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
          annotations = list(list(text = "No plate open. Use Open… or Load example in the navigator.", showarrow = FALSE,
            x = 0.5, y = 0.5, xref = "paper", yref = "paper", font = list(color = tok$ink3, size = 14)))))))
      }
      lv <- std_levels(); f <- fit(); r <- results(); sm <- samples(); ex <- excluded()
      pl <- plotly::plot_ly(source = src)
      if (!is.null(f) && isTRUE(input$show_band) && f$n > 2) {
        gx <- seq(f$c_range[1], f$c_range[2], length.out = 80)
        ci <- suppressWarnings(stats::predict(f$model, data.frame(conc = gx), interval = "confidence"))
        pl <- plotly::add_trace(pl, x = c(gx, rev(gx)), y = c(ci[, "lwr"], rev(ci[, "upr"])), type = "scatter", mode = "lines",
          fill = "toself", fillcolor = .cg_alpha(tok$data[1], 0.13), line = list(width = 0), hoverinfo = "skip", showlegend = FALSE)
      }
      if (!is.null(f)) {
        pl <- plotly::add_trace(pl, x = f$c_range, y = f$intercept + f$slope * f$c_range, type = "scatter", mode = "lines",
          line = list(color = tok$data[1], width = 2), hoverinfo = "skip", showlegend = FALSE)
      }
      st <- p$std; st$out <- st$well %in% ex
      if (isTRUE(input$show_wells)) {
        for (o in c(FALSE, TRUE)) {
          s <- st[st$out == o & is.finite(st$value), , drop = FALSE]; if (!nrow(s)) next
          pl <- plotly::add_trace(pl, x = s$conc, y = s$value, type = "scatter", mode = "markers",
            marker = if (o) list(symbol = "x-thin-open", size = 9, line = list(color = tok$bad, width = 1.6), color = tok$bad)
                     else list(symbol = "circle-open", size = 8, color = tok$ink3, line = list(width = 1.2)),
            customdata = paste0("well:", s$well), showlegend = FALSE,
            hovertemplate = paste0(s$well, " · %{y:.3f}", if (o) " · left out (click to use)" else " · click to leave out", "<extra></extra>"))
        }
      }
      lm_ <- lv[lv$n > 0, , drop = FALSE]
      if (nrow(lm_)) pl <- plotly::add_trace(pl, x = lm_$conc, y = lm_$mean, type = "scatter", mode = "markers",
        marker = list(size = 10, color = tok$data[2], line = list(color = tok$surface, width = 1)),
        error_y = list(type = "data", array = ifelse(is.finite(lm_$sd), lm_$sd, 0), color = tok$ink2, thickness = 1, width = 4),
        showlegend = FALSE, hovertemplate = sprintf("%s mg/mL · mean %%{y:.3f} of %d well%s<extra>Standard</extra>",
          format(lm_$conc), lm_$n, ifelse(lm_$n == 1, "", "s")))
      if (isTRUE(input$show_samples) && !is.null(r)) {
        for (s in sm) {
          i <- match(s$id, r$id)
          if (!isTRUE(s$visible) || is.na(i) || !is.finite(r$result[i])) next
          pl <- plotly::add_trace(pl, x = r$result[i], y = r$mean[i], type = "scatter", mode = "markers+text",
            text = s$name, textposition = if (.bca_label_left(r$result[i], lv, r)) "middle left" else "middle right", textfont = list(size = 11, color = tok$ink2),
            marker = list(symbol = "diamond", size = if (identical(s$id, sel_sample())) 13 else 11, color = smp_colour(s, tok),
                          line = list(color = tok$surface, width = 1)),
            customdata = paste0("smp:", s$id), showlegend = FALSE,
            hovertemplate = sprintf("%s · A %.3f → %.3f mg/mL × %g = %.3f mg/mL<extra></extra>",
                                    s$name, r$mean[i], r$result[i], r$dilution[i], r$conc[i]))
        }
      }
      ann <- if (!is.null(f)) list(list(x = 0.01, y = 0.99, xref = "paper", yref = "paper", xanchor = "left", yanchor = "top",
        showarrow = FALSE, align = "left", text = sprintf("%s<br>R² = %.4f", .bca_equation(f), f$r2),
        font = list(family = "IBM Plex Mono, monospace", size = 12, color = tok$ink))) else list()
      axis <- function(title) list(title = list(text = title, font = list(color = tok$ink2, size = 12)),
        gridcolor = tok$line, linecolor = tok$line_strong, zeroline = FALSE, showline = TRUE, ticks = "outside",
        tickcolor = tok$line_strong, tickfont = list(color = tok$ink3, size = 11))
      pl <- do.call(plotly::layout, c(list(pl), base, list(
        xaxis = axis(sprintf("%s (mg/mL)", std_name())), yaxis = axis(sprintf("Absorbance at %g nm", wl())),
        annotations = ann, hovermode = "closest",
        hoverlabel = list(bgcolor = tok$surface, bordercolor = tok$line_strong, font = list(color = tok$ink, size = 11)))))
      pl <- plotly::config(pl, displaylogo = FALSE,
        modeBarButtonsToRemove = c("lasso2d", "select2d", "toImage", "hoverCompareCartesian", "hoverClosestCartesian"))
      plotly::event_register(pl, "plotly_click")
    })

    # ---- Plate -------------------------------------------------------------------------------
    output$plate_view <- shiny::renderUI({
      p <- plate(); tok <- cg_tokens(dark())
      if (is.null(p)) return(shiny::div(class = "ws-empty", "No plate open."))
      w <- p$wells; sm <- samples(); ex <- excluded(); sel <- sel_sample() %||% ""
      nr <- max(8L, w$row, na.rm = TRUE); nc <- max(12L, w$col, na.rm = TRUE)
      smp_of <- list(); for (s in sm) for (x in s$wells) smp_of[[x]] <- c(smp_of[[x]], s$id)
      hdr <- c(list(shiny::div(class = "ph")), lapply(seq_len(nc), function(j) shiny::div(class = "ph", j)))
      cells <- list()
      for (i in seq_len(nr)) {
        cells[[length(cells) + 1]] <- shiny::div(class = "ph", LETTERS[i])
        for (j in seq_len(nc)) {
          id <- paste0(LETTERS[i], j); k <- match(id, w$well); v <- if (is.na(k)) NA else w$value[k]
          std_c <- p$std$conc[match(id, p$std$well)]
          sids <- smp_of[[id]]; s1 <- if (length(sids)) sm[[sids[1]]] else NULL
          role <- if (is.finite(std_c)) "std" else if (!is.null(s1)) "smp" else if (is.finite(v)) "none" else "empty"
          out <- id %in% ex
          lab <- if (role == "std") format(std_c) else if (role == "smp") s1$name else ""
          tip <- paste0(id, if (is.finite(v)) sprintf(" · A %.4f", v) else " · no reading",
                        switch(role, std = sprintf(" · standard %s mg/mL", format(std_c)), smp = paste(" ·", s1$name), ""),
                        if (out) " · left out (click to use)" else if (role %in% c("std", "smp")) " · click to leave out" else "")
          active <- role %in% c("std", "smp")
          cells[[length(cells) + 1]] <- (if (active) shiny::tags$button else shiny::div)(
            type = if (active) "button" else NULL,
            class = paste("well", role, if (out) "out", if (!is.null(s1) && sel %in% sids) "hl"),
            style = if (!is.null(s1)) sprintf("--sc:%s", smp_colour(s1, tok)) else NULL,
            title = tip, `aria-label` = if (active) tip else NULL,
            onclick = if (active) .js_event(ns("well_click"), sprintf("'%s'", id)) else NULL,
            shiny::span(class = "v", if (is.finite(v)) sprintf("%.3f", v) else ""), shiny::span(class = "l", lab))
        }
      }
      shiny::tagList(
        shiny::div(class = "plate", style = sprintf("grid-template-columns: 18px repeat(%d, minmax(0, 1fr))", nc),
          hdr, cells),
        shiny::div(class = "plate-key",
          shiny::span(shiny::tags$i(class = "well std")), "Standard (mg/mL)",
          shiny::span(shiny::tags$i(class = "well smp", style = sprintf("--sc:%s", tok$data[3]))), "Sample",
          shiny::span(shiny::tags$i(class = "well std out")), "Left out",
          shiny::span(shiny::tags$i(class = "well none")), "Not used",
          shiny::span(class = "sep"), sprintf("Absorbance at %g nm", wl())))
    })

    # ---- Results tables -----------------------------------------------------------------------------
    output$dock_sub <- shiny::renderText({
      p <- plate(); f <- fit(); if (is.null(p)) return("")
      paste(c(if (!is.null(f)) sprintf("%s · R² %.4f", .bca_equation(f), f$r2) else "No curve",
              sprintf("%d well%s left out", length(excluded()), if (length(excluded()) == 1) "" else "s")), collapse = " · ")
    })
    tbl_theme <- function() reactable::reactableTheme(color = "var(--cg-ink)", backgroundColor = "var(--cg-surface)",
      borderColor = "var(--cg-line)", highlightColor = "var(--cg-sel)", cellPadding = "5px 8px",
      headerStyle = list(background = "var(--cg-surface)", color = "var(--cg-ink-3)", fontWeight = 500, fontSize = "11px"))
    num <- function(name, d, w = 70) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num",
      cell = function(v) cg_fmt(v, d))
    output$samples_tbl <- reactable::renderReactable({
      r <- table_rows(); d <- digits()
      if (is.null(r)) r <- data.frame(id = character(0), kind = character(0), name = character(0), n = integer(0), n_all = integer(0),
        mean = numeric(0), cv = numeric(0), result = numeric(0), dilution = numeric(0), conc = numeric(0), sm = numeric(0),
        volume = numeric(0), yield = numeric(0), note = character(0), sd = numeric(0), n_avg = integer(0))
      df <- data.frame(name = r$name, wells = sprintf("%d/%d", r$n, r$n_all), mean = r$mean, cv = r$cv, result = r$result,
                       dilution = r$dilution, conc = r$conc, sm = r$sm, volume = r$volume, yield = r$yield, note = r$note,
                       stringsAsFactors = FALSE)
      blank <- function(name, dd, w) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num",
        cell = function(v, i) if (r$kind[i] == "avg" && !is.finite(v)) "" else cg_fmt(v, dd))
      of_mean <- function(name, dd, w) reactable::colDef(name = name, minWidth = w, align = "right", class = "cg-num",
        cell = function(v, i) if (r$kind[i] == "member") "" else cg_fmt(v, dd))
      reactable::reactable(df, selection = "single", onClick = "select",
        defaultSelected = { i <- match(shiny::isolate(sel_sample()) %||% "", r$id); if (is.na(i)) NULL else i },
        compact = TRUE, highlight = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = tbl_theme(),
        rowClass = function(i) if (r$kind[i] != "single") paste0("row-", r$kind[i]),
        rowStyle = reactable::JS("function(row){ if (row && row.selected) return {background:'var(--cg-accent-soft)'} }"),
        language = reactable::reactableLang(noData = "No samples. Add one under Add a sample."),
        columns = list(.selection = reactable::colDef(show = FALSE),
          name = reactable::colDef(name = "Sample", minWidth = 150, cell = function(v, i) {
            if (r$kind[i] == "avg") shiny::tagList(v, shiny::span(class = "chip-n", .bca_mean_of(r$n_avg[i]))) else v }),
          wells = reactable::colDef(name = "Wells", width = 50, align = "right", class = "cg-num"),
          mean = blank(sprintf("Mean A%g", wl()), 3, 62), cv = num("CV %", 1, 48),
          result = blank("Curve (mg/mL)", 3, 62), dilution = blank("Dilution", 1, 58),
          conc = reactable::colDef(name = "Conc. (mg/mL)", minWidth = 100, align = "right", class = "cg-num", cell = function(v, i)
            if (r$kind[i] == "avg" && is.finite(r$sd[i])) paste(cg_fmt(v, d), "±", cg_fmt(r$sd[i], d)) else cg_fmt(v, d)),
          sm = num("SoftMax (mg/mL)", d, 66),
          volume = of_mean("Volume (mL)", 2, 60), yield = of_mean("Yield (mg)", d, 58),
          note = reactable::colDef(name = "Note", minWidth = 130, cell = function(v) {
            if (!nzchar(v)) return("")
            shiny::span(class = if (grepl("[Oo]utside|Differs|[Nn]o wells|disagree", v)) "note-w" else "note-m", title = v, v) })))
    })
    shiny::observeEvent(reactable::getReactableState("samples_tbl", "selected"), {
      i <- reactable::getReactableState("samples_tbl", "selected"); r <- table_rows()
      if (length(i) && !is.null(r) && i <= nrow(r) && !identical(r$id[i], sel_sample())) sel_sample(r$id[i])
    }, ignoreNULL = TRUE)
    shiny::observeEvent(sel_sample(), {
      r <- shiny::isolate(table_rows()); i <- match(sel_sample() %||% "", r$id)
      if (!is.na(i)) reactable::updateReactable("samples_tbl", selected = i)
    }, ignoreInit = TRUE)
    output$std_tbl <- reactable::renderReactable({
      lv <- std_levels(); f <- fit()
      if (is.null(lv)) lv <- data.frame(conc = numeric(0), n = integer(0), n_all = integer(0), wells = character(0),
                                        mean = numeric(0), sd = numeric(0), cv = numeric(0))
      back <- if (!is.null(f)) .bca_inverse(f, lv$mean) else rep(NA_real_, nrow(lv))
      df <- data.frame(conc = lv$conc, wells = lv$wells, n = sprintf("%d/%d", lv$n, lv$n_all), mean = lv$mean, sd = lv$sd,
                       cv = lv$cv, back = back, err = ifelse(lv$conc > 0, 100 * (back - lv$conc) / lv$conc, NA_real_),
                       stringsAsFactors = FALSE)
      reactable::reactable(df, compact = TRUE, pagination = FALSE, sortable = FALSE, fullWidth = TRUE, theme = tbl_theme(),
        columns = list(conc = num(sprintf("%s (mg/mL)", std_name()), 3, 90),
          wells = reactable::colDef(name = "Wells", minWidth = 120, class = "cg-num"),
          n = reactable::colDef(name = "In use", width = 60, align = "right", class = "cg-num"),
          mean = num(sprintf("Mean A%g", wl()), 3, 78), sd = num("SD", 3, 60),
          cv = reactable::colDef(name = "CV %", minWidth = 58, align = "right", class = "cg-num", cell = function(v) {
            if (!is.finite(v)) return("—")
            shiny::span(class = if (v > 10) "note-w" else NULL, sprintf("%.1f", v)) }),
          back = num("Back-calc. (mg/mL)", 3, 108), err = num("Error %", 1, 62)))
    })

    # ---- Status bar --------------------------------------------------------------------------------
    output$status <- shiny::renderUI({
      p <- plate(); f <- fit()
      shiny::div(
        shiny::span(shiny::tags$i(class = "dot"), "Ready"),
        if (isTRUE(p$example)) shiny::span("Example data") else NULL,
        if (!is.null(p)) shiny::span(p$file) else shiny::span("No plate"),
        if (!is.null(p)) shiny::span(sprintf("%g nm · %d readings", wl(), sum(is.finite(p$wells$value)))) else NULL,
        if (!is.null(f)) shiny::span(sprintf("%d standards · R² %.4f", f$n, f$r2)) else NULL,
        if (length(excluded())) shiny::span(sprintf("Left out: %s", paste(excluded(), collapse = ", "))) else NULL,
        shiny::span("Protein quantification · BCA · v2 preview"))
    })

    # ---- Exports ---------------------------------------------------------------------------------------
    export_df <- function() {
      r <- table_rows(); p <- plate(); f <- fit(); d <- digits()
      if (is.null(r) || !nrow(r)) return(data.frame(Note = "No samples"))
      gn <- vapply(r$group, function(g) if (nzchar(g)) groups()[[g]]$name else "", "", USE.NAMES = FALSE)
      data.frame(Sample = r$name, Row = c(single = "Sample", avg = "Average", member = "Dilution in average")[r$kind],
        Averaged_into = ifelse(r$kind == "member", gn, ""), Averaged_from_n = r$n_avg,
        Wells = r$wells, Wells_used = r$n, Mean_A = round(r$mean, 4), CV_pct = round(r$cv, 2),
        From_curve_mg_mL = round(r$result, 4), Dilution = r$dilution, Concentration_mg_mL = round(r$conc, d),
        SD_of_average_mg_mL = round(r$sd, d),
        SoftMax_mg_mL = round(r$sm, d), Volume_mL = r$volume, Yield_mg = round(r$yield, d), Note = r$note,
        Slope = if (!is.null(f)) round(f$slope, 6) else NA, Intercept = if (!is.null(f)) round(f$intercept, 6) else NA,
        R_squared = if (!is.null(f)) round(f$r2, 6) else NA, Standards_used = if (!is.null(f)) f$n else NA,
        Wells_left_out = paste(excluded(), collapse = " "), Standard = std_name(), Wavelength_nm = wl(),
        File = p$file, Exported = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
    }
    output$copy_btn <- shiny::renderUI({
      r <- table_rows(); d <- digits(); if (is.null(r) || !nrow(r)) return(NULL)
      r$name <- ifelse(r$kind == "avg", sprintf("%s (%s)", r$name, .bca_mean_of(r$n_avg)), r$name)
      tsv <- paste(c(paste(c("Sample", "Wells", "Mean A", "CV %", "From curve (mg/mL)", "Dilution", "Conc. (mg/mL)", "SD",
                             "SoftMax (mg/mL)", "Volume (mL)", "Yield (mg)", "Note"), collapse = "\t"),
        apply(data.frame(r$name, r$wells, cg_fmt(r$mean, 3), cg_fmt(r$cv, 1), cg_fmt(r$result, 3), r$dilution,
          cg_fmt(r$conc, d), cg_fmt(r$sd, d), cg_fmt(r$sm, d), r$volume, cg_fmt(r$yield, d), r$note), 1, paste, collapse = "\t")), collapse = "\n")
      cg_copy_button(tsv)
    })
    output$dl_csv <- shiny::downloadHandler(filename = function() ts_filename("BCA_results", "csv"),
      content = function(file) utils::write.csv(export_df(), file, row.names = FALSE))
    output$dl_xlsx <- shiny::downloadHandler(filename = function() ts_filename("BCA_results", "xlsx"),
      content = function(file) {
        wb <- openxlsx::createWorkbook(); bold <- openxlsx::createStyle(textDecoration = "bold")
        openxlsx::addWorksheet(wb, "Samples"); openxlsx::writeData(wb, "Samples", export_df(), headerStyle = bold)
        lv <- std_levels(); f <- fit()
        if (!is.null(lv)) {
          openxlsx::addWorksheet(wb, "Standards")
          openxlsx::writeData(wb, "Standards", data.frame(Standard_mg_mL = lv$conc, Wells = lv$wells, Wells_used = lv$n,
            Mean_A = round(lv$mean, 4), SD = round(lv$sd, 4), CV_pct = round(lv$cv, 2),
            Back_calculated_mg_mL = if (!is.null(f)) round(.bca_inverse(f, lv$mean), 4) else NA, check.names = FALSE),
            headerStyle = bold)
        }
        openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
      })
    output$dl_table_png <- shiny::downloadHandler(filename = function() ts_filename("BCA_results_table", "png"),
      content = function(file) {
        r <- table_rows(); shiny::req(r, nrow(r))
        r <- r[r$kind != "member", , drop = FALSE]           # final values only
        title <- trimws(input$tbl_title %||% ""); if (!nzchar(title)) title <- BCA_TABLE_TITLE
        g <- .bca_table_figure(title, r, fit(), digits())
        ggplot2::ggsave(file, g, width = 6, height = 1.6 + 0.32 * nrow(r), dpi = 300, bg = "white")
      })

    shiny::observeEvent(input$export_open, shiny::showModal(export_modal(ns, "Export standard curve", show_range = FALSE,
      hint = "Figures are drawn white with black axes and show the same as the screen.")))
    export_preset_observer(input, session)
    output$exp_go <- shiny::downloadHandler(
      filename = function() ts_filename("BCA_standard_curve", input$exp_fmt %||% "tiff"),
      content = function(file) {
        p <- plate(); if (is.null(p)) stop("No plate open.")
        tok <- cg_tokens(FALSE); cols <- vapply(samples(), smp_colour, "", tok = tok)
        g <- .bca_figure(p$std, std_levels(), fit(), results(), samples(), excluded(), input, std_name(), wl(),
                         as.numeric(input$exp_pt %||% 8), cols)
        export_save(file, g, input)
        shiny::removeModal()
      })

    shiny::reactive(list(plate = plate(), results = table_rows()))
  })
}

# "#0072B2" -> "rgba(0,114,178,a)"
.cg_alpha <- function(hex, a) {
  v <- grDevices::col2rgb(hex)[, 1]
  sprintf("rgba(%d,%d,%d,%.2f)", v[1], v[2], v[3], a)
}

# Is this sample far enough right that its name would run off the plot?
.bca_label_left <- function(x, lv, r) x > 0.75 * max(lv$conc, r$result, na.rm = TRUE)

# ---- Figures -------------------------------------------------------------------------------
# The standard curve as on screen, for export.
# `cols`: sample id -> colour.
.bca_figure <- function(std, lv, f, r, samples, ex, input, std_name, wl, pt, cols) {
  tok <- cg_tokens(FALSE)
  g <- ggplot2::ggplot()
  if (!is.null(f) && isTRUE(input$show_band) && f$n > 2) {
    gx <- seq(f$c_range[1], f$c_range[2], length.out = 80)
    ci <- suppressWarnings(stats::predict(f$model, data.frame(conc = gx), interval = "confidence"))
    g <- g + ggplot2::geom_ribbon(data = data.frame(x = gx, lo = ci[, "lwr"], hi = ci[, "upr"]),
      ggplot2::aes(x = x, ymin = lo, ymax = hi), fill = tok$data[1], alpha = 0.13)
  }
  if (!is.null(f)) g <- g + ggplot2::annotate("segment", x = f$c_range[1], xend = f$c_range[2],
    y = f$intercept + f$slope * f$c_range[1], yend = f$intercept + f$slope * f$c_range[2], colour = tok$data[1], linewidth = 0.6)
  if (isTRUE(input$show_wells)) {
    s <- std[is.finite(std$value), , drop = FALSE]; out <- s$well %in% ex
    if (any(!out)) g <- g + ggplot2::geom_point(data = s[!out, , drop = FALSE], ggplot2::aes(x = conc, y = value),
      shape = 1, size = 1.4, colour = "grey45", stroke = 0.4)
    if (any(out)) g <- g + ggplot2::geom_point(data = s[out, , drop = FALSE], ggplot2::aes(x = conc, y = value),
      shape = 4, size = 1.4, colour = "grey55", stroke = 0.5)
  }
  m <- lv[lv$n > 0, , drop = FALSE]
  if (nrow(m)) {
    m$sd0 <- ifelse(is.finite(m$sd), m$sd, 0)
    g <- g + ggplot2::geom_errorbar(data = m, ggplot2::aes(x = conc, ymin = mean - sd0, ymax = mean + sd0),
      width = 0.015 * max(diff(range(m$conc)), 1e-6), linewidth = 0.3, colour = "grey25") +
      ggplot2::geom_point(data = m, ggplot2::aes(x = conc, y = mean), shape = 21, size = 2.2, stroke = 0.3,
                          fill = tok$data[2], colour = "black")
  }
  if (isTRUE(input$show_samples) && !is.null(r)) {
    vis <- vapply(samples, function(s) isTRUE(s$visible), TRUE)
    ids <- names(samples)[vis]
    ss <- r[r$id %in% ids & is.finite(r$result), , drop = FALSE]
    if (nrow(ss)) {
      ss$hj <- ifelse(.bca_label_left(ss$result, lv, r), 1, 0)
      ss$nx <- ss$result + ifelse(ss$hj == 1, -1, 1) * 0.022 * max(lv$conc, r$result, na.rm = TRUE)
      g <- g + ggplot2::geom_point(data = ss, ggplot2::aes(x = result, y = mean), shape = 23, size = 2.4, stroke = 0.3,
                                   fill = unname(cols[ss$id]), colour = "black") +
        ggplot2::geom_text(data = ss, ggplot2::aes(x = nx, y = mean, label = name, hjust = hj), vjust = 0.5,
                           size = pt * 0.9 / ggplot2::.pt, colour = "grey20")
    }
  }
  # Equation and R², left-aligned in the top-left corner of the panel.
  if (!is.null(f)) g <- g + ggplot2::annotation_custom(grid::textGrob(
    sprintf("%s\nR² = %.4f", .bca_equation(f), f$r2), x = grid::unit(2.5, "mm"), y = grid::unit(1, "npc") - grid::unit(2, "mm"),
    hjust = 0, vjust = 1, gp = grid::gpar(fontsize = pt, lineheight = 1.15)))
  g + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.12))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, 0.10))) +
    ggplot2::labs(x = sprintf("%s (mg/mL)", std_name), y = sprintf("Absorbance at %g nm", wl)) +
    theme_cg_figure(pt)
}

# Results table as an image: one row per final value (an average counts as
# one, as mean ± SD), and the curve underneath.
.bca_table_figure <- function(title, r, f, d) {
  avg <- r$kind == "avg"
  r$name <- ifelse(avg, sprintf("%s (%s)", r$name, .bca_mean_of(r$n_avg)), r$name)
  cols <- c("Sample", "Conc. (mg/mL)", "Volume (mL)", "Yield (mg)")
  conc <- ifelse(avg & is.finite(r$sd), paste(cg_fmt(r$conc, d), "±", cg_fmt(r$sd, d)), cg_fmt(r$conc, d))
  vals <- cbind(r$name, conc, cg_fmt(r$volume, 2), cg_fmt(r$yield, d))
  n <- nrow(vals); xs <- c(0, 0.55, 0.78, 1); hj <- c(0, 1, 1, 1)
  ys <- rev(seq_len(n)) - 0.5; top <- n + 0.9
  cells <- data.frame(x = rep(xs, each = n), y = rep(ys, 4), label = as.vector(vals), hjust = rep(hj, each = n),
                      face = rep(c("plain", "bold", "plain", "bold"), each = n), fam = rep(c("sans", "mono", "mono", "mono"), each = n))
  foot <- if (!is.null(f)) sprintf("Standard curve: %s, R² = %.4f, %d standards", .bca_equation(f), f$r2, f$n) else ""
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = top + 0.75, label = title, hjust = 0, vjust = 0, size = 4.4, fontface = "bold") +
    ggplot2::annotate("segment", x = 0, xend = 1, y = top + 0.55, yend = top + 0.55, linewidth = 0.8) +
    ggplot2::annotate("text", x = xs, y = top, label = cols, hjust = hj, vjust = 0.5, size = 2.9, colour = "grey40") +
    ggplot2::annotate("segment", x = 0, xend = 1, y = n + 0.45, yend = n + 0.45, linewidth = 0.4, colour = "grey60") +
    ggplot2::geom_text(data = cells, ggplot2::aes(x = x, y = y, label = label, hjust = hjust, fontface = face, family = fam),
                       size = 3.3) +
    ggplot2::annotate("segment", x = 0, xend = 1, y = seq_len(n) - 1, yend = seq_len(n) - 1, linewidth = 0.3, colour = "grey85") +
    ggplot2::annotate("text", x = 0, y = -0.45, label = foot, hjust = 0, vjust = 1, size = 2.6, colour = "grey35") +
    ggplot2::scale_x_continuous(limits = c(-0.02, 1.02), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(-1.1, top + 1.5), expand = c(0, 0)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.margin = ggplot2::margin(14, 20, 10, 20))
}
