################################################################################
#              CRICHTON GROUP ANALYSIS SUITE  --  app.R
################################################################################
#
#  Navbar of workspaces grouped by technique (Dec 2026 redesign). Each tool
#  lives in its own R/ file; global.R loads packages and sources them.
#
#  The list of tools, and so the toolbar and the start page, is in R/tools.R.
#
#  Workspaces in the new layout: Chromatography (R/ws_akta.R), Protein
#  quantification (R/ws_quant.R: BCA in R/ws_bca.R, A280 in R/ws_a280.R), gel
#  annotation (R/ws_gel.R, with the figure itself in R/gel_figure.R), gel
#  measuring (R/ws_measure.R: MW in R/ws_mw.R, densitometry in R/ws_dens.R), CPM QC
#  (R/ws_qc.R), peak averaging (R/ws_avg.R, with the method in R/peak_avg.R),
#  peak deconvolution (R/ws_deconv.R, with the fitting in R/melt_fit.R),
#  titration contour (R/ws_contour.R), proton conductance (R/ws_flux.R, with
#  its workbook in R/flux_xlsx.R) and FIDA (R/ws_fida.R holds the runs the three FIDA
#  tools share: peak fitting in R/ws_fida_fit.R, plotting in R/ws_fida_plot.R and
#  binding curves in R/ws_fida_bind.R, all on R/fida.R).
#  The CPM workspaces share R/cpm_runs.R.
#
#  Run locally:  shiny::runApp(".")
#
################################################################################

# The toolbar's menus and the start page both come from cg_tools() in R/tools.R.
ui <- do.call(bslib::page_navbar, c(
  list(
    title = cg_brand(),
    window_title = "Crichton Group Analysis Suite",
    id = "nav",
    theme = cg_theme(),
    bg = "#1E2834", inverse = TRUE,
    fillable = vapply(cg_tool_list(), `[[`, "", "value"),
    collapsible = TRUE,
    header = shiny::tags$head(
      shiny::tags$link(rel = "stylesheet", type = "text/css", href = cg_asset("suite.css")),
      shiny::tags$script(src = cg_asset("custom.js")),
      shiny::tags$script(src = cg_asset("gel.js")),
      shinyjs::useShinyjs()
    ),
    bslib::nav_panel("Start", value = "Home", icon = shiny::icon("house"), home_ui("home"))),
  cg_nav(),
  list(
    bslib::nav_spacer(),
    bslib::nav_item(
      shiny::tags$button(id = "global_clear", class = "btn-clear-nav", type = "button",
        title = "Reset the current tool to its example data",
        onclick = "Shiny.setInputValue('nav_clear_click', Math.random(), {priority:'event'});",
        "Reset tool")),
    bslib::nav_item(bslib::input_dark_mode(id = "theme_mode", mode = "light")))
))


server <- function(input, output, session) {
  options(shiny.maxRequestSize = 60 * 1024^2)               # two-channel Image Lab files are 24 MB

  # The start page's rows and the switches inside a page (cg_go) choose a tab here:
  # bslib's nav input is read-only from JS.
  shiny::observeEvent(input$tool_select, bslib::nav_select(id = "nav", selected = input$tool_select), ignoreInit = TRUE)

  # "Reset tool" clicks the active tool's hidden Clear button.
  clear_ids <- unlist(lapply(cg_tool_list(), function(t) stats::setNames(t$clear, t$value)))
  shiny::observeEvent(input$nav_clear_click, {
    id <- clear_ids[input$nav %||% ""]
    if (!is.na(id)) shinyjs::runjs(sprintf("var el = document.getElementById('%s'); if (el) el.click();", id))
  }, ignoreInit = TRUE)

  dark <- shiny::reactive(identical(input$theme_mode, "dark"))

  akta_ws_server("akta", dark = dark)
  quant_ws_server("quant", dark = dark)
  cpm_share <- shiny::reactiveValues()      # the runs open in each CPM workspace, so one can use another's
  qc_ws_server("cpm_qc", dark = dark, share = cpm_share)
  avg_ws_server("cpm_avg", dark = dark, share = cpm_share)
  deconv_ws_server("cpm_deconv", dark = dark, share = cpm_share)
  contour_ws_server("cpm_contour", dark = dark, share = cpm_share)
  gel_share <- shiny::reactiveValues()                     # a gel passes between Annotate and Measure
  gel_ws_server("gel", dark = dark, share = gel_share)
  measure_ws_server("measure", dark = dark, share = gel_share)
  flux_ws_server("ucp1", dark = dark)
  fida_ws_server("fida", dark = dark)
}

shiny::shinyApp(ui = ui, server = server)
