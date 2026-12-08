################################################################################
#  mod_home.R  --  Start page (redesign, Dec 2026)
################################################################################
#
#  One card per group of tools, one row per tool, from the same list as the toolbar:
#  cg_tools() in R/tools.R.
#
################################################################################

home_ui <- function(id) {
  row <- function(t) shiny::tags$button(type = "button", class = "ws-tool", onclick = cg_go(t$value),
    shiny::tags$b(t$name), shiny::span(t$desc))
  card <- function(g) shiny::div(class = "ws-card",
    shiny::h2(shiny::span(class = "ic", shiny::icon(g$icon)), g$name),
    shiny::p(g$desc), shiny::div(class = "ws-tools", lapply(g$tools, row)))
  shiny::div(class = "start",
    shiny::div(
      shiny::h1("Crichton Group Analysis Suite"),
      shiny::p(class = "lede", paste(
        "Analysis for the group's routine assays. Each workspace opens with an example run",
        "so you can see what it does; open your own exports to replace it."))),
    shiny::div(class = "start-grid", lapply(cg_tools(), card))
  )
}
