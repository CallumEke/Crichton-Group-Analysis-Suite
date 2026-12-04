################################################################################
#  ws_quant.R  --  Protein quantification workspace (Dec 2026 redesign)
################################################################################
#
#  One workspace, two methods, switched from the toolbar:
#    BCA assay       R/ws_bca.R   SoftMax Pro plate, standard curve, yield
#    A280 (UV-Vis)   R/ws_a280.R  DS-11 / NanoDrop spectra and concentration
#  Each method keeps its own file, settings and results. The switch sets
#  input `method` ("bca" or "a280"); the start page can open either directly.
#
################################################################################

# The BCA | A280 switch shown at the left of each method's toolbar.
quant_switch <- function(ns, active) {
  btn <- function(v, label) shiny::tags$button(type = "button", `aria-pressed` = if (v == active) "true" else "false",
    onclick = sprintf("Shiny.setInputValue('%s', '%s')", ns("method"), v), label)
  shiny::div(class = "method-sw", role = "group", `aria-label` = "Method", btn("bca", "BCA assay"), btn("a280", "A280 (UV-Vis)"))
}

quant_ws_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::div(class = "quant html-fill-item html-fill-container",
    shiny::conditionalPanel("input.method != 'a280'", ns = ns, class = "html-fill-item html-fill-container",
      bca_ws_ui(ns("bca"), quant_switch(ns, "bca"))),
    shiny::conditionalPanel("input.method == 'a280'", ns = ns, class = "html-fill-item html-fill-container",
      style = "display:none", a280_ws_ui(ns("a280"), quant_switch(ns, "a280"))))
}

quant_ws_server <- function(id, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    bca <- bca_ws_server("bca", dark = dark)
    a280 <- a280_ws_server("a280", dark = dark)
    shiny::reactive(list(method = input$method %||% "bca", bca = bca(), a280 = a280()))
  })
}
