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
        tool("CPMQC", "QC compare", "Routine apo / +GDP check: the same peaks and Tm as the RotorGene software", "new layout", "new"),
        tool("CPM", "Tm (CPM Peak)", "Centroid Tm for split or shouldered peaks", "classic"),
        tool("CPMDECONV", "Peak deconvolution", "How many melts a trace holds, the Tm of each and its share of the signal", "new layout", "new"),
        tool("CPMCONTOUR", "Titration contour", "Heatmap and Tm against concentration, straight from the RotorGene files", "new layout", "new")),
      card("flask", "Protein quantification", "Concentration and yield.",
        tool("QUANT:bca", "BCA assay", "SoftMax Pro plates: standard curve, concentration and yield per sample", "new layout", "new"),
        tool("QUANT:a280", "A280 (UV-Vis)", "DS-11 / NanoDrop spectra and A280 concentration", "new layout", "new")),
      card("image", "Gels & blots", "SDS-PAGE and Western images.",
        tool("GEL", "Annotate", "Ladder and lane labels, gel and Western in one figure", "new layout", "new"),
        tool("GELANALYSIS:mw", "MW estimation", "Finds the ladder and gives the apparent size of any band", "new layout", "new"),
        tool("GELANALYSIS:dens", "Densitometry", "How much is in a band, lane by lane, with standards or purification steps", "new layout", "new")),
      card("vial", "Membrane transport", "Fluorimetric proton-flux assays.",
        tool("UCP1", "Proton conductance", "SPQ calibrations, [H⁺] traces and the Rates workbook", "classic"))),
    shiny::p(class = "start-foot",
      "“Classic” tools still use the previous layout and move to the new one in later updates.")
  )
}
