################################################################################
#  tools.R  --  The list of tools: the toolbar and the start page both use it
################################################################################
#
#  Every tool is listed once, here. The toolbar's menus (cg_nav), the cards on the
#  start page (R/mod_home.R) and what "Reset tool" resets all come from this list, so a
#  tool that is added, split or renamed changes in all of them at once.
#
#    value    its tab, as used by input$nav and input$tool_select
#    name     its name in the toolbar's menu and on the start page
#    ui       a function that builds its page
#    clear    the hidden button that "Reset tool" presses
#
#  A group with one tool is a plain button in the toolbar, named after the group. A group
#  with more is a menu.
#
################################################################################

cg_tools <- function() {
  tool <- function(value, name, desc, ui, clear) list(value = value, name = name, desc = desc, ui = ui, clear = clear)
  list(
    list(name = "Chromatography", icon = "chart-line", desc = "ÄKTA SEC and IEX runs from UNICORN 7.", tools = list(
      tool("AKTA", "ÄKTA chromatogram", "Overlay runs, integrate peaks, estimate MW, pool fractions", function() akta_ws_ui("akta"), "akta-clear"))),
    list(name = "Thermal stability", icon = "temperature-half", desc = "CPM melts from the RotorGene Q.", tools = list(
      tool("CPMQC", "QC compare", "Routine apo / +GDP check: the same peaks and Tm as the RotorGene software", function() qc_ws_ui("cpm_qc"), "cpm_qc-clear"),
      tool("CPM", "Peak averaging", "One Tm for a split or shouldered peak: the centre of its area", function() avg_ws_ui("cpm_avg"), "cpm_avg-clear"),
      tool("CPMDECONV", "Peak deconvolution", "How many melts a trace holds, the Tm of each and its share of the signal", function() deconv_ws_ui("cpm_deconv"), "cpm_deconv-clear"),
      tool("CPMCONTOUR", "Titration contour", "Heatmap and Tm against concentration, or across mutants and ligands", function() contour_ws_ui("cpm_contour"), "cpm_contour-clear"))),
    list(name = "Protein quantification", icon = "flask", desc = "Concentration and yield.", tools = list(
      tool("BCA", "BCA assay", "SoftMax Pro plates: standard curve, concentration and yield per sample", function() quant_page("quant", "bca"), "quant-bca-clear"),
      tool("A280", "A280 (UV-Vis)", "DS-11 / NanoDrop spectra and A280 concentration", function() quant_page("quant", "a280"), "quant-a280-clear"))),
    list(name = "Gels & blots", icon = "image", desc = "SDS-PAGE and Western images.", tools = list(
      tool("GEL", "Annotate", "Ladder and lane labels, gel and Western in one figure", function() gel_ws_ui("gel"), "gel-clear"),
      tool("MW", "MW estimation", "Finds the ladder and gives the apparent size of any band", function() measure_page("measure", "mw"), "measure-clear"),
      tool("DENS", "Densitometry", "How much is in a band, lane by lane, with standards or purification steps", function() measure_page("measure", "dens"), "measure-clear"))),
    list(name = "Membrane transport", icon = "vial", desc = "Fluorimetric proton-flux assays.", tools = list(
      tool("UCP1", "Proton conductance", "Calibrates SPQ liposome traces, ready for Prism, and sets up the Rates workbook", function() flux_ws_ui("ucp1"), "ucp1-clear"))),
    list(name = "FIDA", icon = "droplet", desc = "Flow-induced dispersion analysis runs.", tools = list(
      tool("FIDAFIT", "Peak fitting", "Fits each run's Taylorgram peak and gives its Rh, as the instrument does", function() fida_page("fida", "fit"), "fida-clear"),
      tool("FIDAPLOT", "Peak plotting", "Taylorgrams with repeats averaged, the error shaded and the fit over them", function() fida_page("fida", "plot"), "fida-clear"),
      tool("FIDABIND", "Binding curve", "Rh against concentration, fitted for Kd and the size of the complex", function() fida_page("fida", "bind"), "fida-clear")))
  )
}
cg_tool_list <- function() do.call(c, lapply(cg_tools(), `[[`, "tools"))

# The toolbar's entries.
cg_nav <- function() lapply(cg_tools(), function(g) {
  tab <- function(t, label) bslib::nav_panel(label, value = t$value, t$ui())
  if (length(g$tools) == 1) tab(g$tools[[1]], g$name) else do.call(bslib::nav_menu, c(list(g$name), lapply(g$tools, function(t) tab(t, t$name))))
})

# Goes to a tool: the start page's rows and the switches inside a page use it.
cg_go <- function(value) sprintf("Shiny.setInputValue('tool_select', '%s', {priority: 'event'})", value)

# The switch at the left of a page whose tools belong together, such as BCA | A280.
cg_tool_switch <- function(values, active, label) {
  n <- vapply(cg_tool_list(), `[[`, "", "value"); names <- vapply(cg_tool_list(), `[[`, "", "name")[match(values, n)]
  shiny::div(class = "method-sw", role = "group", `aria-label` = label, lapply(seq_along(values), function(i)
    shiny::tags$button(type = "button", `aria-pressed` = if (values[i] == active) "true" else "false", onclick = if (values[i] != active) cg_go(values[i]), names[i])))
}
