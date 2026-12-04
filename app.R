################################################################################
#              CRICHTON GROUP ANALYSIS SUITE  --  app.R
################################################################################
#
#  Navbar of workspaces grouped by technique (Dec 2026 redesign). Each tool
#  lives in its own R/ file; global.R loads packages and sources them.
#
#  Workspaces in the new layout: Chromatography (R/ws_akta.R), Protein
#  quantification (R/ws_quant.R: BCA in R/ws_bca.R, A280 in R/ws_a280.R), gel
#  annotation (R/ws_gel.R, with the figure itself in R/gel_figure.R), gel
#  measuring (R/ws_measure.R: MW in R/ws_mw.R, densitometry in R/ws_dens.R), CPM QC
#  (R/ws_qc.R), titration contour (R/ws_contour.R) and peak deconvolution (R/ws_deconv.R, with the fitting in
#  R/melt_fit.R). The CPM workspaces share R/cpm_runs.R.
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
  fillable = c("AKTA", "QUANT", "GEL", "CPMQC", "CPMDECONV", "CPMCONTOUR", "GELANALYSIS"),
  collapsible = TRUE,
  header = shiny::tags$head(
    shiny::tags$link(rel = "stylesheet", type = "text/css", href = cg_asset("suite.css")),
    shiny::tags$link(rel = "stylesheet", type = "text/css", href = cg_asset("legacy.css")),
    shiny::tags$script(src = cg_asset("custom.js")),
    shiny::tags$script(src = cg_asset("gel.js")),
    shinyjs::useShinyjs()
  ),

  bslib::nav_panel("Start", value = "Home", icon = shiny::icon("house"), home_ui("home")),

  bslib::nav_panel("Chromatography", value = "AKTA", akta_ws_ui("akta")),

  bslib::nav_menu("Thermal stability",
    bslib::nav_panel("QC compare",          value = "CPMQC",      qc_ws_ui("cpm_qc")),
    bslib::nav_panel("Tm (CPM Peak)",       value = "CPM",        legacy_panel(cpm_ui("cpm"))),
    bslib::nav_panel("Peak deconvolution",  value = "CPMDECONV",  deconv_ws_ui("cpm_deconv")),
    bslib::nav_panel("Titration contour",   value = "CPMCONTOUR", contour_ws_ui("cpm_contour"))),

  bslib::nav_panel("Protein quantification", value = "QUANT", quant_ws_ui("quant")),

  bslib::nav_menu("Gels & blots",
    bslib::nav_panel("Annotate",            value = "GEL",         gel_ws_ui("gel")),
    bslib::nav_panel("MW & densitometry",   value = "GELANALYSIS", measure_ws_ui("measure"))),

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
  options(shiny.maxRequestSize = 60 * 1024^2)               # two-channel Image Lab files are 24 MB

  # Start-page rows switch tab (bslib's nav input is read-only from JS).
  # "QUANT:a280" also picks the method inside the workspace.
  shiny::observeEvent(input$tool_select, {
    parts <- strsplit(input$tool_select, ":", fixed = TRUE)[[1]]
    bslib::nav_select(id = "nav", selected = parts[1])
    if (length(parts) > 1)
      shinyjs::runjs(sprintf("Shiny.setInputValue('%s-method', '%s')", if (parts[1] == "GELANALYSIS") "measure" else "quant", parts[2]))
  }, ignoreInit = TRUE)

  # "Reset tool" clicks the active tool's hidden Clear button.
  shiny::observeEvent(input$nav_clear_click, {
    target <- switch(input$nav %||% "",
      AKTA = "akta-clear", CPM = "cpm-clear", CPMDECONV = "cpm_deconv-clear",
      CPMCONTOUR = "cpm_contour-clear", CPMQC = "cpm_qc-clear", GEL = "gel-clear",
      GELANALYSIS = "measure-clear", UCP1 = "ucp1-clear",
      QUANT = if (identical(input[["quant-method"]], "a280")) "quant-a280-clear" else "quant-bca-clear", NULL)
    if (!is.null(target))
      shinyjs::runjs(sprintf("var el = document.getElementById('%s'); if (el) el.click();", target))
  }, ignoreInit = TRUE)

  dark <- shiny::reactive(identical(input$theme_mode, "dark"))

  akta_ws_server("akta", dark = dark)
  quant_ws_server("quant", dark = dark)
  cpm_server("cpm")
  cpm_share <- shiny::reactiveValues()      # the runs open in each CPM workspace, so one can use another's
  qc_ws_server("cpm_qc", dark = dark, share = cpm_share)
  deconv_ws_server("cpm_deconv", dark = dark, share = cpm_share)
  contour_ws_server("cpm_contour", dark = dark, share = cpm_share)
  gel_share <- shiny::reactiveValues()                     # a gel passes between Annotate and Measure
  gel_ws_server("gel", dark = dark, share = gel_share)
  measure_ws_server("measure", dark = dark, share = gel_share)
  ucp1_server("ucp1")
}

shiny::shinyApp(ui = ui, server = server)
