################################################################################
#  shell.R  --  The redesigned app shell (Dec 2026 redesign, phase 1)
################################################################################
#
#  Shared pieces every workspace uses:
#    cg_theme()          bslib theme (light default; dark via input_dark_mode)
#    cg_tokens(dark)     colours for plots, matching www/suite.css
#    ws_layout()         navigator | plot + docked table | properties + status
#    legacy_panel()      wrapper for tools not yet migrated (keeps old look)
#    export dialog       one figure-export dialog for every workspace
#
################################################################################

# Colours for plots. Must match the --cg-* tokens in www/suite.css. Data series
# are based on Okabe-Ito (colour-vision-safe), lightened for the dark mode.
CG_TOKENS <- list(
  light = list(ink = "#17202B", ink2 = "#4E5A68", ink3 = "#6D7988", line = "#D8DEE6",
               line_strong = "#B8C2CE", surface = "#FFFFFF", accent = "#0A5DA8",
               cond = "#A8502A", concb = "#007F5F", uv260 = "#7D5BB0",
               peak = "rgba(10,93,168,0.13)", peak_sel = "rgba(10,93,168,0.30)",
               data = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#C98700",
                        "#3E9BD0", "#7D5BB0", "#8A8F98")),
  dark  = list(ink = "#E5EAF0", ink2 = "#A9B3C0", ink3 = "#8994A3", line = "#2A323D",
               line_strong = "#3B4552", surface = "#161B22", accent = "#5BA8EA",
               cond = "#E08A5C", concb = "#2BC29A", uv260 = "#B59BE0",
               peak = "rgba(91,168,234,0.16)", peak_sel = "rgba(91,168,234,0.36)",
               data = c("#56B4E9", "#F08A4B", "#2BC29A", "#E39AC6", "#F2B33D",
                        "#9AD2F2", "#B59BE0", "#9AA1AB"))
)
cg_tokens <- function(dark = FALSE) CG_TOKENS[[if (isTRUE(dark)) "dark" else "light"]]

cg_theme <- function() {
  bslib::bs_theme(
    version = 5, bg = "#FFFFFF", fg = "#17202B",
    primary = "#0A5DA8", secondary = "#4E5A68", success = "#1D7A4A",
    warning = "#915400", danger = "#B3261E", info = "#0A5DA8",
    # Linked, not downloaded at start-up: if the fonts can't load (offline,
    # firewall) the system UI font is used and the app still starts.
    base_font    = bslib::font_google("IBM Plex Sans", local = FALSE, wght = c(400, 500, 600)),
    code_font    = bslib::font_google("IBM Plex Mono", local = FALSE, wght = c(400, 500)),
    heading_font = bslib::font_google("IBM Plex Sans Condensed", local = FALSE, wght = c(500, 600)),
    font_scale = 0.875, "border-radius" = "4px", "border-radius-sm" = "3px"
  )
}

# The chromatogram mark used in the navbar brand.
cg_brand <- function() {
  shiny::tags$span(
    shiny::HTML('<svg viewBox="0 0 18 18" aria-hidden="true"><rect x="0.5" y="0.5" width="17" height="17" rx="3" fill="none" stroke="currentColor" opacity=".35"/><path d="M2.5 14.5 L6 14.2 C7.3 14 7.5 4 9 4 C10.5 4 10.7 14 12 14.2 L15.5 14.5" fill="none" stroke="#5BA8EA" stroke-width="1.6" stroke-linecap="round"/></svg>'),
    "Crichton Group Analysis Suite")
}

# Address of a file in www/ with a stamp of its contents, e.g.
# "suite.css?v=1a2b3c4d". Browsers keep stylesheets and scripts for hours; the
# stamp changes when the file does, so an update never runs with an old copy.
cg_asset <- function(file) {
  base <- if (exists("app_dir", envir = globalenv())) get("app_dir", envir = globalenv()) else getwd()
  p <- file.path(c(base, getwd()), "www", file); p <- p[file.exists(p)][1]
  if (is.na(p)) file else paste0(file, "?v=", substr(unname(tools::md5sum(p)), 1, 8))
}

# Tools not yet moved to the new layout keep their old look inside this box.
legacy_panel <- function(...) shiny::div(class = "legacy-tool", `data-bs-theme` = "dark", ...)

# The workspace grid. `nav`, `props`: tag lists for the side panels.
# `toolbar`: content for the bar above the plot. `plot`: the plot output.
# `dock_title`, `dock_sub`, `dock_actions`, `dock`: the docked results table.
# `status`: an output for the status bar.
ws_layout <- function(nav, toolbar, plot, dock_title, dock_sub = NULL, dock_actions = NULL,
                      dock, props, status) {
  shiny::div(class = "ws html-fill-item",
    shiny::div(class = "ws-nav", role = "navigation", `aria-label` = "Navigator", nav),
    shiny::div(class = "ws-main",
      shiny::div(class = "ws-toolbar", toolbar),
      shiny::div(class = "ws-plot", plot),
      shiny::div(class = "ws-dock",
        shiny::div(class = "ws-dockbar",
          shiny::span(class = "t", dock_title), shiny::span(class = "sub", dock_sub),
          shiny::div(class = "r", dock_actions)),
        shiny::div(class = "ws-dockbody", dock))),
    shiny::div(class = "ws-props pp", role = "complementary", `aria-label` = "Properties", props),
    shiny::div(class = "ws-status", status)
  )
}

# A collapsible properties group.
pp_group <- function(title, ..., open = TRUE) {
  shiny::tags$details(open = if (isTRUE(open)) NA else NULL,
    shiny::tags$summary(title), shiny::div(class = "pp-body", ...))
}
pp_fld <- function(label, control, wide = FALSE) {
  shiny::div(class = paste("pp-fld", if (wide) "wide"), shiny::span(label), control)
}

# Copy-to-clipboard button: the text travels with the button, so the copy
# happens inside the click (browsers refuse clipboard writes otherwise).
cg_copy_button <- function(text, label = "Copy") {
  shiny::tags$button(type = "button", class = "cg-btn", `data-copy` = text,
    onclick = "cgCopy(this)", label)
}

# ---- Figure export dialog ----------------------------------------------------
# Presets in mm: journal single column, double column, 16:9 slide.
CG_EXPORT_PRESETS <- list(
  col1  = list(label = "Journal, 1 column (85 mm)",  w = 85,  h = 62),
  col2  = list(label = "Journal, 2 columns (180 mm)", w = 180, h = 100),
  slide = list(label = "Slide 16:9 (254 × 143 mm)", w = 254, h = 143),
  custom = list(label = "Custom size", w = 160, h = 90)
)

# `show_size = FALSE`: the tool sets the figure's size and text itself.
# `extra`: more fields, after the resolution. `size`: c(width, height) in mm to
# start from, instead of the two-column preset.
export_modal <- function(ns, title = "Export figure", show_range = TRUE, show_size = TRUE, extra = NULL, size = NULL,
                         range_choices = c("Current zoom" = "view", "Whole run" = "full"),
                         hint = "Figures are drawn white with black axes, the same layout as on screen.") {
  ch <- stats::setNames(names(CG_EXPORT_PRESETS), vapply(CG_EXPORT_PRESETS, `[[`, "", "label"))
  shiny::modalDialog(title = title, easyClose = TRUE, size = "m",
    shiny::div(class = "pp",
      if (isTRUE(show_size)) shiny::tagList(
        pp_fld("Size", shiny::selectInput(ns("exp_preset"), NULL, ch, selected = if (is.null(size)) "col2" else "custom", width = "220px", selectize = FALSE)),
        pp_fld("Width (mm)", shiny::numericInput(ns("exp_w"), NULL, if (is.null(size)) 180 else size[1], min = 40, max = 600, step = 5)),
        pp_fld("Height (mm)", shiny::numericInput(ns("exp_h"), NULL, if (is.null(size)) 100 else size[2], min = 30, max = 600, step = 5))),
      pp_fld("Format", shiny::selectInput(ns("exp_fmt"), NULL,
        c("TIFF (LZW)" = "tiff", "PNG" = "png", "PDF (vector)" = "pdf", "SVG (vector)" = "svg"),
        selected = "tiff", width = "220px", selectize = FALSE)),
      pp_fld("Resolution", shiny::selectInput(ns("exp_dpi"), NULL, c("300 dpi" = 300, "600 dpi" = 600),
        selected = 600, width = "220px", selectize = FALSE)),
      extra,
      if (isTRUE(show_size)) pp_fld("Text size (pt)", shiny::numericInput(ns("exp_pt"), NULL, 8, min = 6, max = 24, step = 1)),
      if (isTRUE(show_range)) pp_fld("Range", shiny::selectInput(ns("exp_range"), NULL,
        range_choices, width = "220px", selectize = FALSE)),
      shiny::div(class = "hint", style = "margin-top:.4rem", hint)),
    footer = shiny::tagList(shiny::modalButton("Cancel"),
      shiny::downloadButton(ns("exp_go"), "Export", class = "cg-btn primary")))
}

# Keep width/height in step with the chosen preset.
export_preset_observer <- function(input, session) {
  shiny::observeEvent(input$exp_preset, {
    p <- CG_EXPORT_PRESETS[[input$exp_preset]]
    if (!is.null(p) && input$exp_preset != "custom") {
      shiny::updateNumericInput(session, "exp_w", value = p$w)
      shiny::updateNumericInput(session, "exp_h", value = p$h)
    }
  }, ignoreInit = TRUE)
}

# Write a ggplot to `file` using the dialog's settings.
export_save <- function(file, plot, input) {
  w <- max(20, as.numeric(input$exp_w %||% 180)); h <- max(20, as.numeric(input$exp_h %||% 100))
  dpi <- as.numeric(input$exp_dpi %||% 600); fmt <- input$exp_fmt %||% "tiff"
  switch(fmt,
    tiff = ggplot2::ggsave(file, plot, width = w, height = h, units = "mm", dpi = dpi,
                           device = "tiff", compression = "lzw", bg = "white"),
    png  = ggplot2::ggsave(file, plot, width = w, height = h, units = "mm", dpi = dpi,
                           device = "png", bg = "white"),
    pdf  = ggplot2::ggsave(file, plot, width = w, height = h, units = "mm",
                           device = grDevices::cairo_pdf, bg = "white"),
    svg  = ggplot2::ggsave(file, plot, width = w, height = h, units = "mm",
                           device = svglite::svglite, bg = "white"))
  invisible(file)
}

# Publication theme for exported figures, sized by the dialog's text size.
theme_cg_figure <- function(pt = 8) {
  ggplot2::theme_classic(base_size = pt) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = "black"),
      axis.text = ggplot2::element_text(colour = "black", size = pt),
      axis.title = ggplot2::element_text(colour = "black", size = pt + 1),
      axis.line = ggplot2::element_line(colour = "black", linewidth = 0.35),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.35),
      legend.position = "top", legend.justification = "left", legend.title = ggplot2::element_blank(),
      legend.key.height = ggplot2::unit(pt * 0.9, "pt"), legend.text = ggplot2::element_text(size = pt),
      legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.margin = ggplot2::margin(0, 0, -4, 0),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(4, 6, 4, 4))
}

# Format a number for tables; NA as an em dash.
cg_fmt <- function(x, d) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "—")
