################################################################################
#  ws_quant.R  --  Protein quantification workspace (Dec 2026 redesign)
################################################################################
#
#  Two tools with a tab each, and a switch between them at the left of both pages:
#    BCA assay       R/ws_bca.R   SoftMax Pro plate, standard curve, yield
#    A280 (UV-Vis)   R/ws_a280.R  DS-11 / NanoDrop spectra and concentration
#  Each keeps its own file, settings and results. Their tabs are in R/tools.R.
#
################################################################################

# The page of one tool. which: "bca" or "a280".
quant_page <- function(id, which) {
  ns <- shiny::NS(id); sw <- cg_tool_switch(c("BCA", "A280"), toupper(which), "Method")
  if (which == "bca") bca_ws_ui(ns("bca"), sw) else a280_ws_ui(ns("a280"), sw)
}

quant_ws_server <- function(id, dark = shiny::reactive(FALSE)) {
  shiny::moduleServer(id, function(input, output, session) {
    bca <- bca_ws_server("bca", dark = dark)
    a280 <- a280_ws_server("a280", dark = dark)
    shiny::reactive(list(bca = bca(), a280 = a280()))
  })
}
