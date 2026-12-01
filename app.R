################################################################################
#              CRICHTON GROUP ANALYSIS SUITE  --  app.R
################################################################################
#
#  Navbar of workspaces grouped by technique (Dec 2026 redesign). Each tool
#  lives in its own R/ file; global.R loads packages and sources them.
#
#  Workspaces in the new layout: Chromatography (R/ws_akta.R).
#  Everything else is wrapped in legacy_panel() and keeps its previous look
#  until it is migrated.
#
#  Run locally:  shiny::runApp(".")
#
################################################################################

ui <- bslib::page_navbar(
  title = cg_brand(),
  window_title = "Crichton Group Analysis Suite",
  id = "nav",
  theme = cg_theme(),
  bg = "#1E2834", inverse = TRUE,
  fillable = c("AKTA"),
  collapsible = TRUE,
  header = shiny::tags$head(
    shiny::tags$link(rel = "stylesheet", type = "text/css", href = "suite.css"),
    shiny::tags$link(rel = "stylesheet", type = "text/css", href = "legacy.css"),
    shiny::tags$script(src = "custom.js"),
    shinyjs::useShinyjs()
  ),

  bslib::nav_panel("Start", value = "Home", icon = shiny::icon("house"), home_ui("home")),

  bslib::nav_panel("Chromatography", value = "AKTA", akta_ws_ui("akta")),

  bslib::nav_menu("Thermal stability",
    bslib::nav_panel("QC compare",          value = "CPMQC",      legacy_panel(cpm_qc_ui("cpm_qc"))),
    bslib::nav_panel("Tm (CPM Peak)",       value = "CPM",        legacy_panel(cpm_ui("cpm"))),
    bslib::nav_panel("Peak deconvolution",  value = "CPMDECONV",  legacy_panel(cpm_deconv_ui("cpm_deconv"))),
    bslib::nav_panel("Titration contour",   value = "CPMCONTOUR", legacy_panel(cpm_contour_ui("cpm_contour")))),

  bslib::nav_menu("Protein quantification",
    bslib::nav_panel("BCA standard curve",  value = "BCA",   legacy_panel(bca_ui("bca"))),
    bslib::nav_panel("UV-Vis A280",         value = "UVVIS", legacy_panel(uvvis_ui("uvvis")))),

  bslib::nav_menu("Gels & blots",
    bslib::nav_panel("Annotate",            value = "GEL",         legacy_panel(gel_ui("gel"))),
    bslib::nav_panel("MW & densitometry",   value = "GELANALYSIS", legacy_panel(gel_analysis_ui("gel_analysis")))),

  bslib::nav_panel("Membrane transport", value = "UCP1", legacy_panel(ucp1_ui("ucp1"))),

  bslib::nav_spacer(),
  bslib::nav_item(
    shiny::tags$button(id = "global_clear", class = "btn-clear-nav", type = "button",
      title = "Reset the current tool to its example data",
      onclick = "Shiny.setInputValue('nav_clear_click', Math.random(), {priority:'event'});",
      "Reset tool")),
  bslib::nav_item(bslib::input_dark_mode(id = "theme_mode", mode = "light"))
)


server <- function(input, output, session) {
  options(shiny.maxRequestSize = 20 * 1024^2)

  # Start-page rows switch tab (bslib's nav input is read-only from JS).
  shiny::observeEvent(input$tool_select, {
    bslib::nav_select(id = "nav", selected = input$tool_select)
  }, ignoreInit = TRUE)

  # "Reset tool" clicks the active tool's hidden Clear button.
  shiny::observeEvent(input$nav_clear_click, {
    target <- switch(input$nav %||% "",
      AKTA = "akta-clear", BCA = "bca-clear", CPM = "cpm-clear", CPMDECONV = "cpm_deconv-clear",
      CPMCONTOUR = "cpm_contour-clear", CPMQC = "cpm_qc-clear", GEL = "gel-clear",
      GELANALYSIS = "gel_analysis-clear", UCP1 = "ucp1-clear", UVVIS = "uvvis-clear", NULL)
    if (!is.null(target))
      shinyjs::runjs(sprintf("var el = document.getElementById('%s'); if (el) el.click();", target))
  }, ignoreInit = TRUE)

  dark <- shiny::reactive(identical(input$theme_mode, "dark"))

  akta_ws_server("akta", dark = dark)
  bca_server("bca")
  cpm_server("cpm")
  cpm_deconv_server("cpm_deconv")
  gel_server("gel")
  gel_analysis_server("gel_analysis")
  cpm_qc_server("cpm_qc")
  cpm_contour_server("cpm_contour")
  ucp1_server("ucp1")
  uvvis_server("uvvis")
}

shiny::shinyApp(ui = ui, server = server)
