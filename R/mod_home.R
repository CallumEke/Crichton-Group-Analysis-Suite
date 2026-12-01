################################################################################
#  mod_home.R  --  Start page (redesign, Dec 2026)
################################################################################
#
#  Workspaces grouped by technique. Each tool row writes its tab value to the
#  top-level `tool_select` input; app.R's server switches tab with nav_select().
#  Tools still in the previous layout are tagged "classic" until migrated.
#
################################################################################

home_ui <- function(id) {
  tool <- function(value, title, desc, tag = NULL, tag_class = NULL) {
    shiny::tags$button(type = "button", class = "ws-tool",
      onclick = sprintf("Shiny.setInputValue('tool_select', '%s', {priority: 'event'})", value),
      shiny::tags$b(title), shiny::span(desc),
      if (!is.null(tag)) shiny::tags$em(class = tag_class, tag))
  }
  card <- function(icon, title, desc, ...) {
    shiny::div(class = "ws-card",
      shiny::h2(shiny::span(class = "ic", shiny::icon(icon)), title),
      shiny::p(desc), shiny::div(class = "ws-tools", ...))
  }
  shiny::div(class = "start",
    shiny::div(
      shiny::h1("Crichton Group Analysis Suite"),
      shiny::p(class = "lede", paste(
        "Analysis for the group's routine assays. Each workspace opens with an example run",
        "so you can see what it does; open your own exports to replace it."))),
    shiny::div(class = "start-grid",
      card("chart-line", "Chromatography", "ÄKTA SEC and IEX runs from UNICORN 7.",
        tool("AKTA", "ÄKTA chromatogram", "Overlay runs, integrate peaks, estimate MW, pool fractions", "new layout", "new")),
      card("temperature-half", "Thermal stability", "CPM melts from the RotorGene Q.",
        tool("CPMQC", "QC compare", "Routine apo / +GDP check: Tm at the peak maximum, like the instrument", "classic"),
        tool("CPM", "Tm (CPM Peak)", "Centroid Tm for split or shouldered peaks", "classic"),
        tool("CPMDECONV", "Peak deconvolution", "Tm and % population for each component", "classic"),
        tool("CPMCONTOUR", "Titration contour", "Replicate-averaged heatmap and Tm vs log[concentration]", "classic")),
      card("flask", "Protein quantification", "Concentration and yield.",
        tool("BCA", "BCA standard curve", "SoftMax Pro exports: curve, concentration and yield", "classic"),
        tool("UVVIS", "UV-Vis A280", "DS-11 / NanoDrop spectra and A280 concentration", "classic")),
      card("image", "Gels & blots", "SDS-PAGE and Western images.",
        tool("GEL", "Annotate", "Ladder and lane labels, Gel + Western figures", "classic"),
        tool("GELANALYSIS", "MW & densitometry", "Ladder calibration, MW estimates, band quantification", "classic")),
      card("vial", "Membrane transport", "Fluorimetric proton-flux assays.",
        tool("UCP1", "Proton conductance", "SPQ calibrations, [H⁺] traces and the Rates workbook", "classic"))),
    shiny::p(class = "start-foot",
      "“Classic” tools still use the previous layout and move to the new one in later updates.")
  )
}
