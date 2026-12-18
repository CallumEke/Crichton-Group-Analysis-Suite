################################################################################
#  table_figure.R  --  Results tables drawn as publication figures
################################################################################
#
#  Every workspace in the suite shows its results in a docked table, and every
#  one of those tables can now be exported as a figure: "Table image…" in the
#  dock bar, beside the CSV and Excel buttons.
#
#  Two levels of detail, the same two everywhere:
#
#    Essential    the headline results and nothing else. For a binding curve
#                 that is Kd, the two sizes and R²; for a gel, the band and its
#                 molecular weight. They fit a single journal column.
#    Full detail  every column the CSV holds that is a result: for a binding
#                 curve, each parameter with its ±, interval and unit, what was
#                 held, and how many points and parameters went into the R².
#
#  The image is the table and nothing else: no notes, no method, no export
#  stamp underneath, and no title unless one is typed in the dialog. How the
#  numbers were made is written up in the methods, not printed under every
#  table.
#
#  The drawing is booktabs style - a heavy rule above and below, a light one
#  under the headings, no vertical lines, numbers in a mono face so the decimal
#  points line up. Nothing is coloured: these go into a manuscript.
#
#  A table is a `cg_tbl()` spec, so a tool only has to say what its columns are;
#  cg_table_figure() lays it out and cg_table_save() writes the file. Widths are
#  measured from the contents, so a wide full-detail table comes out wide rather
#  than squashed.
#
################################################################################

# ---- The spec ----------------------------------------------------------------
#
# `header`  one string per column
# `rows`    a data frame or matrix of cells, already formatted as strings
# `align`   "l", "r" or "c" per column; recycled
# `mono`    per column, draw the cells in the mono face (numbers)
# `bold`    per column, draw the cells bold (the headline value)
# `group`   one string per row; a sub-heading appears wherever it changes
# `title`   drawn above the table; the dialog sets it, and leaves it empty unless typed
cg_tbl <- function(rows, header, title = "", align = "l", mono = FALSE, bold = FALSE,
                   group = NULL) {
  rows <- as.data.frame(rows, stringsAsFactors = FALSE)
  rows[] <- lapply(rows, function(v) { v <- as.character(v); v[is.na(v)] <- "—"; v })
  nc <- length(header)
  if (ncol(rows) != nc) stop("cg_tbl(): ", ncol(rows), " columns of cells for ", nc, " headings.")
  structure(list(title = title %||% "", header = as.character(header), rows = rows,
                 align = rep_len(align, nc), mono = rep_len(mono, nc), bold = rep_len(bold, nc),
                 group = if (is.null(group)) NULL else as.character(group)), class = "cg_tbl")
}

# Is there anything to draw?
cg_tbl_empty <- function(tb) is.null(tb) || !inherits(tb, "cg_tbl") || !nrow(tb$rows)

# ---- Turning a data frame into a spec -----------------------------------------
#
# `cols` maps the columns to keep onto their headings:
#   c(Sample = "Sample", Rh_nm = "Rₕ (nm)")
# Left NULL, every column is kept and its name is tidied into a heading. Numbers
# are formatted a column at a time so the decimal points line up.

# Decimals the whole column needs, so that no value loses a significant figure.
# Taken from the value that needs the most, not from the largest value: a column
# holding 5.812 and an R² of 0.9981 is set to four, and 5.812 is padded to
# 5.8120 rather than the R² being cut to 0.998. Padding is how a table is set;
# dropping a digit is a loss. NA means more than `cap` would be needed.
.cg_dec <- function(v, sig = 4L, cap = 6L) {
  v <- v[is.finite(v) & v != 0]
  if (!length(v)) return(0L)
  d <- vapply(v, function(z) {
    s <- sub("0+$", "", formatC(signif(z, sig), format = "f", digits = cap + 3L))
    nchar(sub("^[^.]*\\.?", "", s))
  }, 0L)
  if (max(d) > cap) NA_integer_ else as.integer(max(d))
}

# One column of numbers, all to the same number of decimals.
#' An uncertainty (SD, SE, the ± of a fit) to a few significant figures, keeping the
#' trailing zeros that are significant: 0.0803 to two figures is 0.080, not 0.08.
cg_tbl_sd <- function(s, sig = 2L) {
  s <- suppressWarnings(as.numeric(s))
  out <- sub("[.]$", "", trimws(formatC(signif(s, sig), digits = sig, format = "fg", flag = "#")))
  out[!is.finite(s)] <- "—"
  out
}

cg_tbl_num <- function(v, sig = 4L) {
  v <- suppressWarnings(as.numeric(v))
  f <- v[is.finite(v)]
  if (!length(f)) return(rep("—", length(v)))
  big <- max(abs(f)); d <- .cg_dec(f, sig)
  out <- if (big >= 1e6 || (big > 0 && big < 1e-4) || is.na(d)) {
    # 4.254e7, not 4.254e+07: a table is read, not parsed.
    sub("e(-?)0*([0-9])", "e\\1\\2", sub("e+", "e", formatC(v, format = "g", digits = sig), fixed = TRUE))
  } else if (all(f == round(f)) && big < 1e5) {
    formatC(v, format = "d", big.mark = ",")
  } else {
    formatC(v, format = "f", digits = d, big.mark = if (big >= 1e4) "," else "")
  }
  out[!is.finite(v)] <- "—"
  trimws(out)
}

# "Rh_nm" -> "Rh (nm)", "R2" -> "R²", "Conc_mg_mL" -> "Conc (mg/mL)". The suffixes are
# tried longest first, so Area_mL_mAU reads "Area (mL mAU)" and not "Area mL (mAU)".
CG_TBL_UNITS <- c(mg_mL = "mg/mL", mL_mAU = "mL mAU", mAU_mL = "mAU mL", RFU_min = "RFU min",
  mPa_s = "mPa s", Pa_s = "Pa s", dFdT = "dF/dT", kDa = "kDa", mAU = "mAU", RFU = "RFU",
  uM = "µM", nM = "nM", mM = "mM", um = "µm", nm = "nm", px = "px",
  uL = "µL", ul = "µL", mL = "mL", mg = "mg", min = "min", pct = "%", C = "°C", s = "s")

cg_tbl_head <- function(n) {
  vapply(n, function(x) {
    x <- sub("^R2$", "R²", x)
    x <- sub("_R2$", "_R²", x)
    for (k in names(CG_TBL_UNITS)) {
      p <- paste0("_", k, "$")
      if (grepl(p, x)) return(paste0(gsub("_", " ", sub(p, "", x)), " (", CG_TBL_UNITS[[k]], ")"))
    }
    gsub("_", " ", x)
  }, "", USE.NAMES = FALSE)
}

#' @param drop_empty leave out a column that has nothing in it, as a person setting the
#'   table by hand would: an SD that is missing throughout, a Note nobody wrote.
cg_tbl_from_df <- function(df, title = "", cols = NULL, group = NULL, sig = 4L, drop_empty = TRUE) {
  if (is.null(df) || !nrow(df)) return(NULL)
  if (is.null(cols)) {
    keep <- names(df); head <- cg_tbl_head(keep)
  } else {
    keep <- names(cols)[names(cols) %in% names(df)]
    if (!length(keep)) return(NULL)
    head <- unname(cols[keep])
  }
  d <- df[, keep, drop = FALSE]
  num <- vapply(d, is.numeric, TRUE)
  lgl <- vapply(d, is.logical, TRUE)
  cells <- as.data.frame(lapply(seq_along(d), function(j) {
    v <- d[[j]]
    if (lgl[j]) ifelse(is.na(v), "—", ifelse(v, "yes", "no"))
    else if (num[j]) cg_tbl_num(v, sig)
    else { v <- as.character(v); v[is.na(v)] <- "—"; v }
  }), stringsAsFactors = FALSE)
  if (isTRUE(drop_empty)) {
    full <- vapply(cells, function(v) any(nzchar(v) & v != "—"), TRUE)
    if (any(full)) { cells <- cells[full]; head <- head[full]; num <- num[full]; lgl <- lgl[full] }
  }
  cg_tbl(cells, head, title = title, align = ifelse(num | lgl, "r", "l"), mono = num | lgl, group = group)
}

# ---- Drawing -------------------------------------------------------------------
#
# x is measured in em of the body text, y in lines. Both map linearly onto the
# panel, so the size the dialog asks for is the size the text comes out.

.CG_EM_SANS <- 0.56     # average advance of the sans face, in em
.CG_EM_MONO <- 0.605    # the mono face is fixed-width
.CG_GUTTER  <- 2.0      # em between columns

# Width of a string in em.
.cg_em <- function(s, mono) nchar(s, type = "width") * (if (mono) .CG_EM_MONO else .CG_EM_SANS)

# The table's width in em, and where each column sits.
.cg_tbl_geom <- function(tb) {
  nc <- length(tb$header)
  w <- vapply(seq_len(nc), function(j) {
    max(.cg_em(tb$header[j], FALSE),
        if (nrow(tb$rows)) max(.cg_em(tb$rows[[j]], tb$mono[j])) else 0)
  }, 0)
  left <- cumsum(c(0, w + .CG_GUTTER))[seq_len(nc)]
  list(w = w, left = left, right = left + w, total = sum(w) + .CG_GUTTER * (nc - 1))
}

#' Draw a cg_tbl as a ggplot, in publication style.
#' @param pt body text size in points.
#' @param lines thin rules between the rows.
cg_table_figure <- function(tb, pt = 9, lines = FALSE) {
  if (cg_tbl_empty(tb)) stop("Nothing to draw.")
  g <- .cg_tbl_geom(tb); nc <- length(tb$header)
  anchor <- ifelse(tb$align == "r", g$right, ifelse(tb$align == "c", (g$left + g$right) / 2, g$left))
  hj <- ifelse(tb$align == "r", 1, ifelse(tb$align == "c", 0.5, 0))

  TX <- list(); SG <- list()
  txt <- function(x, y, label, hjust, size, face = "plain", fam = "sans", col = "black") {
    k <- nzchar(label)
    if (any(k)) TX[[length(TX) + 1L]] <<- data.frame(x = x[k], y = y, label = label[k], hjust = hjust[k],
      size = size, face = face, fam = fam, col = col, stringsAsFactors = FALSE)
  }
  seg <- function(y, lw, col) SG[[length(SG) + 1L]] <<- data.frame(y = y, lw = lw, col = col, stringsAsFactors = FALSE)

  y <- 0
  if (nzchar(tb$title)) { txt(0, y, tb$title, 0, pt + 1.5, "bold"); y <- y - 1.95 }
  seg(y + 0.52, 0.85, "black")                                    # top rule
  y <- y - 0.30
  txt(anchor, y, tb$header, hj, pt, "plain", "sans", "grey20")    # headings
  y <- y - 0.92
  seg(y + 0.30, 0.35, "grey45")                                   # rule under the headings
  y <- y - 0.52

  last <- NULL
  for (i in seq_len(nrow(tb$rows))) {
    if (!is.null(tb$group) && !identical(tb$group[i], last)) {
      last <- tb$group[i]
      if (nzchar(last)) { txt(0, y, last, 0, pt, "bold", "sans", "black"); y <- y - 1.02 }
    }
    cells <- unlist(tb$rows[i, ], use.names = FALSE)
    for (j in seq_len(nc)) {
      txt(anchor[j], y, cells[j], hj[j], pt, if (tb$bold[j]) "bold" else "plain",
          if (tb$mono[j]) "mono" else "sans")
    }
    if (isTRUE(lines) && i < nrow(tb$rows)) seg(y - 0.5, 0.2, "grey85")
    y <- y - 1.0
  }
  y <- y + 1.0
  seg(y - 0.52, 0.85, "black")                                    # bottom rule

  TX <- do.call(rbind, TX); SG <- do.call(rbind, SG)
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = SG, ggplot2::aes(x = -0.2, xend = g$total + 0.2, y = y, yend = y),
                          linewidth = SG$lw, colour = SG$col) +
    ggplot2::geom_text(data = TX, ggplot2::aes(x = x, y = y, label = label, hjust = hjust),
                       size = TX$size / ggplot2::.pt, fontface = TX$face, family = TX$fam,
                       colour = TX$col, vjust = 0.5, lineheight = 0.95) +
    ggplot2::scale_x_continuous(limits = c(-0.6, g$total + 0.6), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(y - 0.8, 0.9), expand = c(0, 0)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.margin = ggplot2::margin(0, 0, 0, 0))
}

#' The size the table wants, in mm, at a given text size.
cg_table_size <- function(tb, pt = 9, lines = FALSE) {
  g <- .cg_tbl_geom(tb)
  nl <- 1.22 +                                                      # the two rules and the gaps
    (if (nzchar(tb$title)) 1.95 else 0) + 0.92 + nrow(tb$rows) +
    (if (is.null(tb$group)) 0 else 1.02 * length(unique(tb$group[nzchar(tb$group)])))
  mm <- 25.4 / 72
  c(w = (g$total + 1.2) * pt * mm + 4, h = nl * pt * 1.52 * mm + 4)
}

# ---- The dialog ----------------------------------------------------------------

CG_TABLE_STYLES <- c("Essential" = "ess", "Full detail" = "full")

#' The dock-bar button that opens the dialog.
cg_table_button <- function(ns, label = "Table image…") {
  shiny::actionButton(ns("tbl_open"), label, class = "cg-btn",
    title = "Export this table as a publication figure")
}

cg_table_modal <- function(ns, title = "Export the table as a figure",
                           styles = CG_TABLE_STYLES, selected = "ess", extra = NULL,
                           hint = "Just the table: a rule above and below, no vertical lines, nothing written underneath. Essential keeps the headline results; Full detail keeps every column.") {
  shiny::modalDialog(title = title, easyClose = TRUE, size = "m",
    shiny::div(class = "pp",
      pp_fld("Detail", shiny::selectInput(ns("tb_style"), NULL, styles, selected = selected, width = "220px", selectize = FALSE)),
      pp_fld("Format", shiny::selectInput(ns("tb_fmt"), NULL,
        c("PNG" = "png", "TIFF (LZW)" = "tiff", "PDF (vector)" = "pdf", "SVG (vector)" = "svg"),
        selected = "png", width = "220px", selectize = FALSE)),
      pp_fld("Resolution", shiny::selectInput(ns("tb_dpi"), NULL, c("300 dpi" = 300, "600 dpi" = 600),
        selected = 600, width = "220px", selectize = FALSE)),
      pp_fld("Text size (pt)", shiny::numericInput(ns("tb_pt"), NULL, 9, min = 5, max = 20, step = 0.5)),
      pp_fld("Title", shiny::textInput(ns("tb_title"), NULL, "", placeholder = "none", width = "220px")),
      extra,
      shiny::div(class = "tb-chk", shiny::checkboxInput(ns("tb_lines"), "Lines between the rows", FALSE)),
      shiny::div(class = "hint", style = "margin-top:.4rem", hint)),
    footer = shiny::tagList(shiny::modalButton("Cancel"),
      shiny::downloadButton(ns("tbl_go"), "Export", class = "cg-btn primary")))
}

#' Write a cg_tbl to `file`, sized to its contents, using the dialog's settings.
cg_table_save <- function(file, tb, input) {
  pt <- max(4, as.numeric(input$tb_pt %||% 9))
  lines <- isTRUE(input$tb_lines)
  tb$title <- trimws(input$tb_title %||% "")            # a title only if one was typed
  s <- cg_table_size(tb, pt, lines)
  g <- cg_table_figure(tb, pt, lines)
  dpi <- as.numeric(input$tb_dpi %||% 600)
  fmt <- input$tb_fmt %||% "png"
  w <- min(900, unname(s[["w"]])); h <- min(900, unname(s[["h"]]))
  switch(fmt,
    tiff = ggplot2::ggsave(file, g, width = w, height = h, units = "mm", dpi = dpi, device = "tiff", compression = "lzw", bg = "white"),
    png  = ggplot2::ggsave(file, g, width = w, height = h, units = "mm", dpi = dpi, device = "png", bg = "white"),
    pdf  = ggplot2::ggsave(file, g, width = w, height = h, units = "mm", device = grDevices::cairo_pdf, bg = "white"),
    svg  = ggplot2::ggsave(file, g, width = w, height = h, units = "mm", device = svglite::svglite, bg = "white"))
  invisible(file)
}

#' Wire the button, the dialog and the download into a workspace.
#'
#' @param spec function(style) returning a cg_tbl, or NULL when there is nothing
#'   to show. `style` is "ess" or "full".
#' @param stem file-name stem, e.g. "FIDA_binding_fit".
#' @param extra more dialog fields; a function is called each time the dialog opens, so a
#'   field can start from what the workspace is set to.
cg_table_wire <- function(input, output, session, spec, stem,
                          modal_title = "Export the table as a figure",
                          styles = CG_TABLE_STYLES, extra = NULL, hint = NULL) {
  ns <- session$ns
  shiny::observeEvent(input$tbl_open, {
    # Nothing in the table yet: say so, rather than opening a dialog that can only fail.
    # The spec reads reactives the dock has already worked out, so this costs nothing.
    if (cg_tbl_empty(tryCatch(spec("ess"), error = function(e) NULL))) {
      shiny::showNotification("There is nothing in this table to export yet.", type = "message", duration = 4)
      return(invisible(NULL))
    }
    args <- list(ns, title = modal_title, styles = styles, extra = if (is.function(extra)) extra() else extra)
    if (!is.null(hint)) args$hint <- hint
    shiny::showModal(do.call(cg_table_modal, args))
  })
  output$tbl_go <- shiny::downloadHandler(
    filename = function() ts_filename(paste0(stem, "_table"), input$tb_fmt %||% "png"),
    content = function(file) {
      tb <- spec(input$tb_style %||% "ess")
      if (cg_tbl_empty(tb)) stop("Nothing to export.")
      cg_table_save(file, tb, input)
      shiny::removeModal()
    })
  invisible(NULL)
}
