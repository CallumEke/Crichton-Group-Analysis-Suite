################################################################################
#  mod_cpm_qc.R  --  CPM Quality Control (Shiny module)
################################################################################
#
#  Migrated from app_v10l.R:
#    UI:     lines 1218 - 1406
#    Server: lines 5226 - 5610  (simple mode)
#            lines 5614 - 5923  (multi-sample mode)
#
#  Two sub-modes selected by a JS-driven toggle:
#    - Simple: two samples (e.g. -GDP vs +GDP), custom labels & colours,
#              manual or auto Tm override, optional dTm bracket annotation
#    - Multi:  3-10 samples, automatic palette, automatic Tm
#
#  Three plots per mode: raw fluorescence, dF/dT, Tm bar chart.
#  Plot ggplots are built with a Prism-style white theme so they look right
#  when exported, then a `dark_overlay()` theme is layered on top for the
#  on-screen rendering.
#
################################################################################

# Palette for multi-sample mode (ColorBrewer Set1 + extras), up to 10
.MQC_PALETTE <- c("#E41A1C","#377EB8","#4DAF4A","#FF7F00","#984EA3",
                  "#A65628","#F781BF","#00CED1","#FFDB58","#555555")


# -- UI -----------------------------------------------------------------------
cpm_qc_ui <- function(id) {
  ns <- shiny::NS(id)

  .cpm_expected <- c("read_rotorgene_csv_full")
  if (!ensure_helper_loaded("tm_analysis_functions.R", .cpm_expected)) {
    return(missing_helper_warning("tm_analysis_functions.R", .cpm_expected))
  }

  # Build mode-toggle JS by hand. The two buttons each set the value and
  # swap the 'active' CSS class, mirroring the original. Note the namespaced
  # input name passed to Shiny.setInputValue.
  mode_input <- ns("mode")
  btn_simple <- ns("btn_simple")
  btn_multi  <- ns("btn_multi")

  js_simple <- sprintf(
    "Shiny.setInputValue('%s', 'simple', {priority: 'event'});
     document.getElementById('%s').classList.add('active');
     document.getElementById('%s').classList.remove('active');",
    mode_input, btn_simple, btn_multi)

  js_multi <- sprintf(
    "Shiny.setInputValue('%s', 'multi', {priority: 'event'});
     document.getElementById('%s').classList.add('active');
     document.getElementById('%s').classList.remove('active');",
    mode_input, btn_multi, btn_simple)

  cond_simple <- sprintf("input['%s'] == 'simple' || input['%s'] == null || input['%s'] == undefined",
                         mode_input, mode_input, mode_input)
  cond_multi  <- sprintf("input['%s'] == 'multi'", mode_input)

  shiny::tagList(
    shiny::div(style = "display: none;",
      shiny::actionButton(ns("clear"), "\U0001f504  Clear All Data", class = "btn-clear")
    ),

    # ---- Mode toggle ----------------------------------------------------
    shiny::div(style = "padding: 0 1rem 0.5rem;",
      shiny::div(class = "qc-mode-toggle",
        shiny::tags$button("Simple (2 samples)",
          id = btn_simple, class = "qc-mode-btn active", onclick = js_simple),
        shiny::tags$button("Multi-Sample (3\u201310)",
          id = btn_multi, class = "qc-mode-btn", onclick = js_multi)
      )
    ),

    # ---- SIMPLE MODE ----------------------------------------------------
    shiny::conditionalPanel(condition = cond_simple,
      shiny::div(class = "sticky-tool",
        shiny::fluidRow(
          shiny::column(4,
            shiny::div(class = "workflow-col",
              lab_card(
                step_title(1, "Upload Data File"),
                shiny::fileInput(ns("file"), NULL, accept = ".csv",
                                 buttonLabel = "Browse\u2026",
                                 placeholder = "RotorGene Q CSV export"),
                shiny::uiOutput(ns("file_status")),
                cpm_window_ui(ns)
              ),
              lab_card(
                step_title(2, "Select Samples"),
                info_box("Select two samples to compare (e.g. -GDP and +GDP)."),
                shiny::uiOutput(ns("sample_a_ui")),
                shiny::uiOutput(ns("sample_b_ui"))
              ),
              lab_card(
                step_title(3, "Sample Labels & Colours"),
                shiny::fluidRow(
                  shiny::column(8, shiny::textInput(ns("label_a"), "Label A", value = "-GDP")),
                  shiny::column(4, shiny::div(class = "lbl", "Colour A"),
                    .qc_colour_picker(ns("col_a"), "#E41A1C"))
                ),
                shiny::fluidRow(
                  shiny::column(8, shiny::textInput(ns("label_b"), "Label B", value = "+GDP")),
                  shiny::column(4, shiny::div(class = "lbl", "Colour B"),
                    .qc_colour_picker(ns("col_b"), "#377EB8"))
                )
              ),
              lab_card(
                step_title(4, "Tm Values"),
                info_box("Auto-detected at the dF/dT peak, interpolated between temperature readings to 0.1 °C. Override manually if needed."),
                shiny::fluidRow(
                  shiny::column(6, shiny::numericInput(ns("tm_a"), "Tm A (\u00b0C)",
                                                       value = NULL, step = 0.1)),
                  shiny::column(6, shiny::numericInput(ns("tm_b"), "Tm B (\u00b0C)",
                                                       value = NULL, step = 0.1))
                ),
                shiny::uiOutput(ns("tm_auto_status")),
                shiny::br(),
                shiny::checkboxInput(ns("show_tm_labels"),
                                     "Show Tm values above bars", value = FALSE),
                shiny::checkboxInput(ns("show_dtm"),
                                     "Show \u0394T\u2098 annotation", value = FALSE)
              ),
              lab_card(
                step_title(5, "Plot Title"),
                shiny::textInput(ns("title"), NULL, placeholder = "e.g. NaOaUCP1 CPM QC"),
                shiny::div(class = "lab-card-title", "Plot Style"),
                shiny::numericInput(ns("linewidth"), "Line width",
                                    value = 1.5, min = 0.5, max = 4, step = 0.25),
                shiny::br(),
                shiny::tags$button("\u2699  Advanced Plot Settings", class = "adv-toggle",
                  onclick = sprintf("$('#%s').slideToggle(200)", ns("adv_panel"))),
                shiny::div(id = ns("adv_panel"), style = "display:none;",
                  shiny::div(class = "settings-group",
                    shiny::div(class = "settings-group-title", "Legend Position"),
                    shiny::selectInput(ns("legend_pos"), NULL,
                      choices = c("Top right"="topright","Top left"="topleft",
                                  "Bottom right"="bottomright","Bottom left"="bottomleft"),
                      selected = "topright", width = "100%")))
              ),
              lab_card(
                step_title(6, "Generate"),
                shiny::actionButton(ns("run"), "\u25b6  Generate QC Plots", class = "btn-run"),
                shiny::br(), shiny::br(),
                shiny::uiOutput(ns("download_buttons"))
              )
            )  # close workflow-col
          ),
          shiny::column(8,
            shiny::div(class = "preview-col",
              shiny::uiOutput(ns("badges")),
              lab_card(
                shiny::div(class = "lab-card-title", "\U0001f321\ufe0f  Raw Fluorescence"),
                shiny::uiOutput(ns("raw_placeholder")),
                shiny::plotOutput(ns("raw_plot"), height = "300px")
              ),
              lab_card(
                shiny::div(class = "lab-card-title", "\U0001f4c8  dF/dT (unnormalised)"),
                shiny::plotOutput(ns("dfdt_plot"), height = "300px")
              ),
              lab_card(
                shiny::div(class = "lab-card-title", "\U0001f4ca  Tm Comparison"),
                shiny::plotOutput(ns("tm_plot"), height = "320px")
              )
            )  # close preview-col
          )
        )
      )
    ),

    # ---- MULTI MODE ----------------------------------------------------
    shiny::conditionalPanel(condition = cond_multi,
      shiny::div(class = "sticky-tool",
        shiny::fluidRow(
          shiny::column(4,
            shiny::div(class = "workflow-col",
              lab_card(
                step_title(1, "Upload Data File"),
                info_box("Same file format as Simple mode. Re-use an already uploaded file by switching modes without re-uploading."),
                shiny::fileInput(ns("mqc_file"), NULL, accept = ".csv",
                                 buttonLabel = "Browse\u2026",
                                 placeholder = "RotorGene Q CSV export"),
                shiny::uiOutput(ns("mqc_file_status")),
                cpm_window_ui(ns, prefix = "mqc_")
              ),
              lab_card(
                step_title(2, "Select Samples"),
                info_box("Select 3\u201310 samples. Colours are assigned automatically from a qualitative palette."),
                shiny::uiOutput(ns("mqc_sample_select_ui"))
              ),
              lab_card(
                step_title(3, "Sample Labels"),
                info_box("Optionally override the default sample names for cleaner plots."),
                shiny::uiOutput(ns("mqc_labels_ui"))
              ),
              lab_card(
                step_title(4, "Plot Settings"),
                shiny::textInput(ns("mqc_title"), "Plot title",
                                 placeholder = "e.g. HsUCP1 Multi-Ligand QC"),
                shiny::numericInput(ns("mqc_linewidth"), "Line width",
                                    value = 1.5, min = 0.5, max = 4, step = 0.25),
                shiny::checkboxInput(ns("mqc_show_tm_labels"),
                                     "Show Tm values above bars", value = FALSE),
                shiny::tags$hr(style = "border-color:#2A3B52;margin:0.6rem 0;"),
                shiny::tags$label("\u0394Tm reference sample",
                                  style = "color:var(--muted);font-size:0.78rem;"),
                info_box(paste("The \u0394Tm plot shows each sample's Tm minus",
                               "the reference sample's Tm. Pick which sample",
                               "acts as the reference (\u0394Tm = 0).")),
                shiny::uiOutput(ns("mqc_reference_ui"))
              ),
              lab_card(
                step_title(5, "Generate"),
                shiny::actionButton(ns("mqc_run"), "\u25b6  Generate QC Plots", class = "btn-run"),
                shiny::br(), shiny::br(),
                shiny::uiOutput(ns("mqc_download_buttons"))
              )
            )  # close workflow-col
          ),
          shiny::column(8,
            shiny::div(class = "preview-col",
              shiny::uiOutput(ns("mqc_badges")),
              lab_card(
                shiny::div(class = "lab-card-title", "\U0001f321\ufe0f  Raw Fluorescence"),
                shiny::uiOutput(ns("mqc_raw_placeholder")),
                shiny::plotOutput(ns("mqc_raw_plot"), height = "300px")
              ),
              lab_card(
                shiny::div(class = "lab-card-title", "\U0001f4c8  dF/dT (unnormalised)"),
                shiny::plotOutput(ns("mqc_dfdt_plot"), height = "300px")
              ),
              lab_card(
                shiny::div(class = "lab-card-title", "\U0001f4ca  Tm Comparison"),
                shiny::plotOutput(ns("mqc_tm_plot"), height = "320px")
              ),
              lab_card(
                shiny::div(class = "lab-card-title", "\U0001f4c9  \u0394Tm vs Reference"),
                shiny::plotOutput(ns("mqc_dtm_plot"), height = "320px")
              )
            )  # close preview-col
          )
        )
      )
    )
  )
}


# -- Server -------------------------------------------------------------------
cpm_qc_server <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # State for both modes
    qc_data     <- shiny::reactiveVal(NULL)
    qc_results  <- shiny::reactiveVal(NULL)
    mqc_data    <- shiny::reactiveVal(NULL)
    mqc_results <- shiny::reactiveVal(NULL)

    # current_file_simple / current_file_multi mirror AKTA/BCA's pattern:
    # a single source of truth for "which file is loaded?" with the shape
    # data.frame(name, datapath). Both modes have their OWN current_file
    # so switching modes doesn't wipe the other mode's loaded data.
    current_file_simple <- shiny::reactiveVal(NULL)
    current_file_multi  <- shiny::reactiveVal(NULL)

    # Internal helpers to wipe per-mode state. Called on new uploads and
    # by the navbar Clear button.
    .clear_simple_state <- function(reset_inputs = TRUE) {
      qc_data(NULL); qc_results(NULL)
      if (reset_inputs) {
        for (i in c("label_a", "label_b", "title"))
          shinyjs::reset(i)
        shiny::updateNumericInput(session, "tm_a", value = NA)
        shiny::updateNumericInput(session, "tm_b", value = NA)
      }
    }
    .clear_multi_state <- function(reset_inputs = TRUE) {
      mqc_data(NULL); mqc_results(NULL)
      if (reset_inputs) shinyjs::reset("mqc_title")
    }

    # ---- Clear button (still in DOM, fired by global navbar Clear) -----
    # Wipes both modes' state and reloads the bundled example files so
    # the previews are never empty after clearing. Same pattern as
    # AKTA and BCA.
    shiny::observeEvent(input$clear, {
      current_file_simple(NULL); current_file_multi(NULL)
      .clear_simple_state(); .clear_multi_state()
      for (id in c("win_on", "win_lo", "win_hi",
                   "mqc_win_on", "mqc_win_lo", "mqc_win_hi")) shinyjs::reset(id)
      tryCatch(.load_example_simple(), error = function(e) NULL)
      tryCatch(.load_example_multi(),  error = function(e) NULL)
      shiny::showNotification("CPM QC data cleared", type = "message", duration = 2)
    })


    # =====================================================================
    # SIMPLE MODE
    # =====================================================================

    # Upload routes through current_file_simple, which then triggers the
    # parse + auto-run cascade below. Wiping state on new upload prevents
    # stale tm_a/tm_b/labels from carrying over to a different dataset.
    shiny::observeEvent(input$file, {
      .clear_simple_state()
      current_file_simple(input$file)
    }, ignoreInit = TRUE)

    # Parse whatever's in current_file_simple. Single observer means
    # both upload and example-load paths share identical parse logic.
    shiny::observeEvent(current_file_simple(), {
      cf <- current_file_simple()
      shiny::req(cf)
      tryCatch({
        qc_data(read_rotorgene_csv_full(cf$datapath))
      }, error = function(e) qc_data(list(error = conditionMessage(e))))
    }, ignoreInit = TRUE, ignoreNULL = TRUE)

    output$file_status <- shiny::renderUI({
      shiny::req(qc_data())
      d <- qc_data()
      if (!is.null(d$error)) {
        status_pill("error", "Error loading file")
      } else {
        n <- length(d$sample_ids)
        status_pill("ready",
                    sprintf("%d sample%s loaded", n, if (n != 1) "s" else ""))
      }
    })

    # ---- Load window (simple) --------------------------------------------
    # qc_data() is the full file; qc_view() is cropped to the user's window
    # (R/utils_cpm.R). Sample pickers read qc_data() so they never reset
    # when the window changes; everything temperature-dependent reads the
    # view - in particular the which.max() auto-Tm, which an edge artefact
    # would otherwise hijack.
    win_req_s <- cpm_window_input(input)
    win_res_s <- shiny::reactive({
      d <- qc_data()
      shiny::req(d, is.null(d$error))
      cpm_window_resolve(d$temperature, win_req_s())
    })
    qc_view <- shiny::reactive({
      d <- qc_data()
      shiny::req(d)
      if (!is.null(d$error)) return(d)
      cpm_crop_rotorgene(d, win_res_s())
    })
    output$win_status <- shiny::renderUI(cpm_window_status_ui(win_res_s()))

    sample_choices <- shiny::reactive({
      shiny::req(qc_data())
      d <- qc_data()
      if (!is.null(d$error)) return(NULL)
      stats::setNames(d$sample_ids,
                      paste0("[", d$sample_ids, "] ", d$sample_names))
    })

    output$sample_a_ui <- shiny::renderUI({
      shiny::req(sample_choices())
      shiny::selectInput(ns("sample_a"), "Sample A", choices = sample_choices())
    })

    output$sample_b_ui <- shiny::renderUI({
      shiny::req(sample_choices())
      ch  <- sample_choices()
      sel <- if (length(ch) >= 2) ch[2] else ch[1]
      shiny::selectInput(ns("sample_b"), "Sample B",
                         choices = ch, selected = sel)
    })

    # Auto-detect Tm from dF/dT max - updates the numeric inputs.
    output$tm_auto_status <- shiny::renderUI({
      shiny::req(qc_view(), input$sample_a, input$sample_b)
      d <- qc_view()
      get_auto_tm <- function(sid) {
        idx <- which(d$sample_ids == sid)
        if (!length(idx)) return(NA)
        dfdt  <- d$data[, idx[1]]
        if (!any(!is.na(dfdt))) return(NA)
        round(cpm_peak_tm(d$temperature, dfdt), 1)
      }
      tm_a <- get_auto_tm(input$sample_a)
      tm_b <- get_auto_tm(input$sample_b)

      if (!is.na(tm_a)) shiny::updateNumericInput(session, "tm_a", value = tm_a)
      if (!is.na(tm_b)) shiny::updateNumericInput(session, "tm_b", value = tm_b)

      shiny::div(class = "status-pill ready", style = "margin-top:0.3rem;",
        shiny::div(class = "dot"),
        sprintf("Auto: A = %.1f\u00b0C  |  B = %.1f\u00b0C",
                if (is.na(tm_a)) 0 else tm_a,
                if (is.na(tm_b)) 0 else tm_b))
    })

    # ---- Simple-mode plot generation -------------------------------------
    # Extracted into a helper so we can fire it from:
    #   - user clicks "Generate QC Plots" (input$run)
    #   - auto-run after a successful parse, once sample_a/sample_b are bound
    # force_auto = TRUE ignores the Tm boxes and recomputes Tm from the data.
    # Used when the load window changes: the boxes are refreshed by
    # tm_auto_status, an output that flushes after observers, so a rerun
    # reading them directly would pick up the old pre-window Tm.
    .run_simple <- function(force_auto = FALSE)
      .qc_safely(.run_simple_impl(force_auto))
    .run_simple_impl <- function(force_auto = FALSE) {
      d <- qc_view()
      if (is.null(d) || !is.null(d$error)) return(invisible())
      sa <- input$sample_a; sb <- input$sample_b
      if (is.null(sa) || is.null(sb)) return(invisible())
      idx_a <- which(d$sample_ids == sa)[1]
      idx_b <- which(d$sample_ids == sb)[1]
      if (is.na(idx_a) || is.na(idx_b)) {
        shiny::showNotification("Could not find selected samples in file.",
                                type = "error"); return()
      }
      if (is.null(d$data) || ncol(d$data) < max(idx_a, idx_b)) {
        shiny::showNotification("dF/dT data matrix is missing or too narrow. Check file format.",
                                type = "error"); return()
      }
      if (is.null(d$raw_data) || nrow(d$raw_data) == 0 ||
          ncol(d$raw_data) < max(idx_a, idx_b)) {
        shiny::showNotification(paste0(
          "Raw fluorescence block could not be parsed. ",
          "Ensure this is a full RotorGene Q export containing both the raw ",
          "fluorescence section (~row 23) and the Melt analysis dF/dT section (~row 97)."),
          type = "error", duration = 15)
        return()
      }

      lbl_a <- if (nchar(trimws(input$label_a %||% "")) > 0) trimws(input$label_a)
               else d$sample_names[idx_a]
      lbl_b <- if (nchar(trimws(input$label_b %||% "")) > 0) trimws(input$label_b)
               else d$sample_names[idx_b]
      labs  <- .qc_dedupe_labels(c(lbl_a, lbl_b), notify = TRUE)
      lbl_a <- labs[1]; lbl_b <- labs[2]
      col_a <- if (!is.null(input$col_a) && nchar(input$col_a) > 0) input$col_a
               else "#E41A1C"
      col_b <- if (!is.null(input$col_b) && nchar(input$col_b) > 0) input$col_b
               else "#377EB8"
      lw    <- input$linewidth %||% 1.5
      title <- trimws(input$title %||% "")

      auto_tm <- function(idx) round(cpm_peak_tm(d$temperature, d$data[, idx]), 1)
      tm_a <- if (!force_auto && !is.null(input$tm_a) && !is.na(input$tm_a) &&
                  input$tm_a > 0) input$tm_a else auto_tm(idx_a)
      tm_b <- if (!force_auto && !is.null(input$tm_b) && !is.na(input$tm_b) &&
                  input$tm_b > 0) input$tm_b else auto_tm(idx_b)

      raw_df  <- rbind(
        stats::na.omit(data.frame(Temperature = d$raw_temperature,
                                  Value       = d$raw_data[, idx_a],
                                  Sample      = lbl_a)),
        stats::na.omit(data.frame(Temperature = d$raw_temperature,
                                  Value       = d$raw_data[, idx_b],
                                  Sample      = lbl_b))
      )
      dfdt_df <- rbind(
        stats::na.omit(data.frame(Temperature = d$temperature,
                                  Value       = d$data[, idx_a],
                                  Sample      = lbl_a)),
        stats::na.omit(data.frame(Temperature = d$temperature,
                                  Value       = d$data[, idx_b],
                                  Sample      = lbl_b))
      )
      pal <- stats::setNames(c(col_a, col_b), c(lbl_a, lbl_b))

      leg_choice <- input$legend_pos %||% "topright"
      leg_pos  <- switch(leg_choice,
        topright = c(0.98, 0.98), topleft = c(0.02, 0.98),
        bottomright = c(0.98, 0.02), bottomleft = c(0.02, 0.02),
        c(0.98, 0.98))
      leg_just <- switch(leg_choice,
        topright = c(1, 1), topleft = c(0, 1),
        bottomright = c(1, 0), bottomleft = c(0, 0), c(1, 1))

      p_raw  <- .qc_raw_plot(raw_df, pal, lw, title)  + .qc_prism_theme(leg_pos, leg_just)
      p_dfdt <- .qc_dfdt_plot(dfdt_df, pal, lw, title) + .qc_prism_theme(leg_pos, leg_just)

      # ---- Tm bar plot --------------------------------------------------
      show_tm_labels <- isTRUE(input$show_tm_labels)
      show_dtm       <- isTRUE(input$show_dtm)

      tm_df <- data.frame(
        Sample = factor(c(lbl_a, lbl_b), levels = c(lbl_a, lbl_b)),
        Tm     = c(tm_a, tm_b),
        x_num  = c(1, 2),
        label  = c(lbl_a, lbl_b),
        stringsAsFactors = FALSE
      )
      bar_width <- 0.4
      x_hi      <- if (show_dtm) 3.4 else 2.6
      ax        <- .qc_tm_axis(c(tm_a, tm_b))

      p_tm <- ggplot2::ggplot(tm_df) +
        ggplot2::geom_rect(ggplot2::aes(xmin = x_num - bar_width/2,
                                        xmax = x_num + bar_width/2,
                                        ymin = ax$lo, ymax = Tm, fill = label),
                           colour = "black", linewidth = 0.6, show.legend = FALSE) +
        ggplot2::geom_point(ggplot2::aes(x = x_num, y = Tm),
                            size = 2.5, colour = "black", shape = 16) +
        ggplot2::scale_fill_manual(values = pal) +
        ggplot2::scale_x_continuous(breaks = c(1, 2),
                                    labels = c(lbl_a, lbl_b),
                                    limits = c(0.4, x_hi), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(ax$lo, ax$hi),
                                    breaks = ax$breaks,
                                    expand = ggplot2::expansion(mult = c(0, 0.02))) +
        ggplot2::labs(title = if (nchar(title) > 0) paste(title, "Tm") else NULL,
                      x = NULL, y = "T\u2098 (\u00b0C)") +
        .qc_prism_theme(legend_pos = "none", legend_just = c(0.5, 0.5))

      if (show_tm_labels) {
        p_tm <- p_tm +
          ggplot2::geom_text(data = tm_df,
            ggplot2::aes(x = x_num, y = Tm + 0.8,
                         label = sprintf("%.1f\u00b0C", Tm),
                         colour = label),
            vjust = 0, size = 3.5, fontface = "bold",
            inherit.aes = FALSE) +
          ggplot2::scale_colour_manual(values = pal, guide = "none")
      }
      if (show_dtm) {
        dtm     <- tm_b - tm_a
        mid_y   <- (tm_a + tm_b) / 2
        x_line  <- 2.38
        x_label <- 2.46
        p_tm <- p_tm +
          ggplot2::annotate("segment", x = x_line, xend = x_line,
                            y = tm_a, yend = tm_b,
                            colour = "black", linewidth = 0.6) +
          ggplot2::annotate("segment", x = x_line - 0.05, xend = x_line,
                            y = tm_a, yend = tm_a,
                            colour = "black", linewidth = 0.6) +
          ggplot2::annotate("segment", x = x_line - 0.05, xend = x_line,
                            y = tm_b, yend = tm_b,
                            colour = "black", linewidth = 0.6) +
          ggplot2::annotate("text", x = x_label, y = mid_y,
                            label = sprintf("\u0394T\u2098 = %.1f\u00b0C", dtm),
                            hjust = 0, vjust = 0.5,
                            size = 3.5, fontface = "bold", colour = "black")
      }

      cpm_warn_edge_tm(c(tm_a, tm_b), c(lbl_a, lbl_b), d)
      qc_results(list(p_raw  = p_raw,  p_dfdt = p_dfdt,  p_tm = p_tm,
                      tm_a   = tm_a,   tm_b   = tm_b,
                      lbl_a  = lbl_a,  lbl_b  = lbl_b,   title = title))
    }

    # Trigger 1: user clicked "Generate QC Plots"
    shiny::observeEvent(input$run, .run_simple())

    # Re-run when the user changes the window, once results exist. Watches
    # the inputs (not win_res_s, which also changes on every upload).
    shiny::observeEvent(win_req_s(), {
      if (!is.null(qc_results())) .run_simple(force_auto = TRUE)
    }, ignoreInit = TRUE)

    # Trigger 2: auto-run when both data and sample selections are ready.
    # The sample dropdowns are rendered AFTER qc_data() is set (via the
    # renderUI for sample_a_ui/sample_b_ui), so we can't auto-run from
    # observeEvent(qc_data()) directly - input$sample_a wouldn't be bound
    # yet. Instead use an observe() that depends on both qc_data() and
    # the sample inputs, plus a "pending" flag we set when data changes
    # to ensure we only auto-run once per upload.
    .simple_pending_run <- shiny::reactiveVal(FALSE)
    shiny::observeEvent(qc_data(), {
      d <- qc_data()
      if (!is.null(d) && is.null(d$error)) .simple_pending_run(TRUE)
    }, ignoreInit = TRUE)
    shiny::observe({
      if (!isTRUE(.simple_pending_run())) return()
      shiny::req(qc_data(), input$sample_a, input$sample_b)
      .simple_pending_run(FALSE)
      .run_simple()
    })

    # ---- Simple mode outputs --------------------------------------------
    output$badges <- shiny::renderUI({
      shiny::req(qc_results()); r <- qc_results()
      shiny::fluidRow(
        shiny::column(6, result_badge(paste0(r$lbl_a, " Tm"),
                                      sprintf("%.1f \u00b0C", r$tm_a))),
        shiny::column(6, result_badge(paste0(r$lbl_b, " Tm"),
                                      sprintf("%.1f \u00b0C", r$tm_b), tone = "green"))
      )
    })

    output$raw_placeholder <- shiny::renderUI({
      if (is.null(qc_results()))
        plot_placeholder("\U0001f321\ufe0f",
          "Upload a file, select two samples and click Generate QC Plots")
    })

    output$raw_plot  <- shiny::renderPlot({ shiny::req(qc_results())
      .qc_dark_overlay(qc_results()$p_raw) },  bg = CG_PALETTE$bg_card)
    output$dfdt_plot <- shiny::renderPlot({ shiny::req(qc_results())
      .qc_dark_overlay(qc_results()$p_dfdt) }, bg = CG_PALETTE$bg_card)
    output$tm_plot   <- shiny::renderPlot({ shiny::req(qc_results())
      .qc_dark_overlay(qc_results()$p_tm) },   bg = CG_PALETTE$bg_card)

    output$download_buttons <- shiny::renderUI({
      shiny::req(qc_results())
      shiny::tagList(
        shiny::downloadButton(ns("dl_raw"),  "\u2193 PNG Fluorescence", class = "btn-download"), " ",
        shiny::downloadButton(ns("dl_dfdt"), "\u2193 PNG dF/dT",        class = "btn-download"), " ",
        shiny::downloadButton(ns("dl_tm"),   "\u2193 PNG Tm Chart",     class = "btn-download"), " ",
        shiny::downloadButton(ns("dl_csv"),  "\u2193 CSV Summary",      class = "btn-download")
      )
    })

    .save_qc <- function(p, f, w = 5.5, h = 4.5)
      ggplot2::ggsave(f, p, width = w, height = h, dpi = 300, bg = "white")

    output$dl_raw  <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_QC_fluorescence", "png"),
      content  = function(f) .save_qc(qc_results()$p_raw,  f))
    output$dl_dfdt <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_QC_dFdT",      "png"),
      content  = function(f) .save_qc(qc_results()$p_dfdt, f))
    output$dl_tm   <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_QC_Tm",        "png"),
      content  = function(f) {
        w <- if (isTRUE(shiny::isolate(input$show_dtm))) 6 else 4
        .save_qc(qc_results()$p_tm, f, w = w, h = 5)
      })
    output$dl_csv  <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_QC", "csv"),
      content  = function(file) {
        r <- qc_results()
        utils::write.csv(data.frame(
          Label   = c(r$lbl_a, r$lbl_b),
          Tm_degC = c(r$tm_a, r$tm_b),
          dTm_degC = c(NA, r$tm_b - r$tm_a),
          Date    = Sys.time()
        ), file, row.names = FALSE)
      })


    # =====================================================================
    # MULTI-SAMPLE MODE
    # =====================================================================

    shiny::observeEvent(input$mqc_file, {
      .clear_multi_state()
      current_file_multi(input$mqc_file)
    }, ignoreInit = TRUE)

    shiny::observeEvent(current_file_multi(), {
      cf <- current_file_multi()
      shiny::req(cf)
      tryCatch({
        mqc_data(read_rotorgene_csv_full(cf$datapath))
      }, error = function(e) mqc_data(list(error = conditionMessage(e))))
    }, ignoreInit = TRUE, ignoreNULL = TRUE)

    output$mqc_file_status <- shiny::renderUI({
      shiny::req(mqc_data())
      d <- mqc_data()
      if (!is.null(d$error)) {
        status_pill("error", "Error loading file")
      } else {
        n <- length(d$sample_ids)
        status_pill("ready",
                    sprintf("%d sample%s loaded", n, if (n != 1) "s" else ""))
      }
    })

    # ---- Load window (multi) ---------------------------------------------
    win_req_m <- cpm_window_input(input, prefix = "mqc_")
    win_res_m <- shiny::reactive({
      d <- mqc_data()
      shiny::req(d, is.null(d$error))
      cpm_window_resolve(d$temperature, win_req_m())
    })
    mqc_view <- shiny::reactive({
      d <- mqc_data()
      shiny::req(d)
      if (!is.null(d$error)) return(d)
      cpm_crop_rotorgene(d, win_res_m())
    })
    output$mqc_win_status <- shiny::renderUI(cpm_window_status_ui(win_res_m()))

    mqc_sample_choices <- shiny::reactive({
      shiny::req(mqc_data())
      d <- mqc_data()
      if (!is.null(d$error)) return(NULL)
      stats::setNames(d$sample_ids,
                      paste0("[", d$sample_ids, "] ", d$sample_names))
    })

    output$mqc_sample_select_ui <- shiny::renderUI({
      shiny::req(mqc_sample_choices())
      ch    <- mqc_sample_choices()
      sel   <- as.character(ch[seq_len(min(length(ch), 10))])
      n_vis <- min(length(ch), 8)
      shiny::tagList(
        # Force the multi-select to autosize so users can see all options at once
        shiny::tags$style(shiny::HTML(sprintf(
          "#%s { height: auto !important; }", ns("samples")))),
        shiny::selectInput(ns("samples"), NULL, choices = ch, selected = sel,
                           multiple = TRUE, width = "100%",
                           selectize = FALSE, size = n_vis)
      )
    })

    output$mqc_labels_ui <- shiny::renderUI({
      shiny::req(mqc_data())
      d <- mqc_data()
      if (!is.null(d$error)) return(NULL)
      sids <- if (!is.null(input$samples) && length(input$samples) > 0)
                input$samples
              else
                as.character(d$sample_ids[seq_len(min(length(d$sample_ids), 10))])
      n    <- length(sids)
      cols <- .MQC_PALETTE[seq_len(n)]

      rows <- lapply(seq_len(n), function(i) {
        sid   <- sids[i]
        idx   <- which(d$sample_ids == sid)[1]
        dname <- if (!is.na(idx)) d$sample_names[idx] else sid
        shiny::fluidRow(style = "margin-bottom:4px;",
          shiny::column(2, shiny::div(style = sprintf(
            "width:1.1rem;height:1.1rem;border-radius:50%%;background:%s;margin-top:0.5rem;",
            cols[i]))),
          shiny::column(10,
            shiny::textInput(ns(paste0("mqc_lbl_", i)), NULL,
                             placeholder = dname, width = "100%"))
        )
      })
      shiny::tagList(rows)
    })

    # Reference-sample selector for the delta-Tm plot. Choices are the
    # currently-selected samples, shown by their display label (override
    # or default name). Values are the sample IDs so the selection stays
    # stable even when the user renames a sample. Defaults to the first
    # selected sample.
    output$mqc_reference_ui <- shiny::renderUI({
      d <- mqc_data()
      if (is.null(d) || !is.null(d$error)) return(NULL)
      sids <- if (!is.null(input$samples) && length(input$samples) > 0)
                input$samples
              else
                as.character(d$sample_ids[seq_len(min(length(d$sample_ids), 10))])
      if (length(sids) == 0) return(NULL)
      # Build display labels the same way .run_multi does
      labels <- sapply(seq_along(sids), function(i) {
        ov  <- trimws(input[[paste0("mqc_lbl_", i)]] %||% "")
        idx <- which(d$sample_ids == sids[i])[1]
        if (nchar(ov) > 0) ov
        else if (!is.na(idx)) d$sample_names[idx] else sids[i]
      })
      choice_vec <- stats::setNames(sids, .qc_dedupe_labels(labels))
      # This re-renders on every keystroke in a label box (so the menu shows
      # the new names). Keep the user's current choice - defaulting to the
      # first sample here used to reset the reference whenever a label was
      # typed.
      cur <- shiny::isolate(input$mqc_reference)
      shiny::selectInput(ns("mqc_reference"), NULL,
                         choices = choice_vec,
                         selected = if (!is.null(cur) && cur %in% sids) cur else sids[1],
                         width = "100%")
    })
    .run_multi <- function() .qc_safely(.run_multi_impl())
    .run_multi_impl <- function() {
      d <- mqc_view()
      if (is.null(d) || !is.null(d$error)) return(invisible())
      sids <- input$samples
      if (is.null(sids) || length(sids) == 0) return(invisible())
      n <- length(sids)

      if (n < 2)  { shiny::showNotification("Select at least 2 samples.", type = "warning"); return() }
      if (n > 10) { shiny::showNotification("Maximum 10 samples.",        type = "warning"); return() }

      cols  <- .MQC_PALETTE[seq_len(n)]
      title <- trimws(input$mqc_title %||% "")
      lw    <- input$mqc_linewidth %||% 1.5

      labels <- sapply(seq_len(n), function(i) {
        ov  <- trimws(input[[paste0("mqc_lbl_", i)]] %||% "")
        idx <- which(d$sample_ids == sids[i])[1]
        if (nchar(ov) > 0) ov else d$sample_names[idx]
      })
      # Replicate wells often share a name. Duplicate labels used to crash
      # the session ("factor level [2] is duplicated").
      labels <- .qc_dedupe_labels(labels, notify = TRUE)

      idxs <- sapply(sids, function(s) which(d$sample_ids == s)[1])
      if (any(is.na(idxs))) {
        shiny::showNotification("Could not locate all selected samples.",
                                type = "error"); return()
      }
      if (is.null(d$data) || ncol(d$data) < max(idxs)) {
        shiny::showNotification("dF/dT data matrix too narrow. Check file format.",
                                type = "error"); return()
      }
      if (is.null(d$raw_data) || ncol(d$raw_data) < max(idxs)) {
        shiny::showNotification("Raw fluorescence block missing. Ensure this is a full RotorGene Q export.",
                                type = "error", duration = 10); return()
      }

      pal <- stats::setNames(cols, labels)

      raw_df <- do.call(rbind, lapply(seq_len(n), function(i)
        stats::na.omit(data.frame(Temperature = d$raw_temperature,
                                  Value       = d$raw_data[, idxs[i]],
                                  Sample      = labels[i]))))
      raw_df$Sample <- factor(raw_df$Sample, levels = labels)

      dfdt_df <- do.call(rbind, lapply(seq_len(n), function(i)
        stats::na.omit(data.frame(Temperature = d$temperature,
                                  Value       = d$data[, idxs[i]],
                                  Sample      = labels[i]))))
      dfdt_df$Sample <- factor(dfdt_df$Sample, levels = labels)

      tms <- sapply(idxs, function(idx)
        round(cpm_peak_tm(d$temperature, d$data[, idx]), 1))
      names(tms) <- labels

      p_raw  <- .qc_raw_plot(raw_df, pal, lw, title)   + .qc_prism_theme()
      p_dfdt <- .qc_dfdt_plot(dfdt_df, pal, lw, title) + .qc_prism_theme()

      bar_width <- max(0.25, min(0.5, 2.5 / n))
      tm_df <- data.frame(Sample = factor(labels, levels = labels),
                          Tm = tms, x_num = seq_len(n),
                          stringsAsFactors = FALSE)
      ax <- .qc_tm_axis(tms)

      p_tm <- ggplot2::ggplot(tm_df) +
        ggplot2::geom_rect(ggplot2::aes(xmin = x_num - bar_width/2,
                                        xmax = x_num + bar_width/2,
                                        ymin = ax$lo, ymax = Tm, fill = Sample),
                           colour = "black", linewidth = 0.5, show.legend = FALSE) +
        ggplot2::geom_point(ggplot2::aes(x = x_num, y = Tm),
                            size = 2, colour = "black", shape = 16) +
        ggplot2::scale_fill_manual(values = pal) +
        ggplot2::scale_x_continuous(breaks = seq_len(n), labels = labels,
                                    limits = c(0.4, n + 0.6), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(ax$lo, ax$hi), breaks = ax$breaks,
                                    expand = ggplot2::expansion(mult = c(0, 0.02))) +
        ggplot2::labs(title = if (nchar(title) > 0) paste(title, "Tm") else NULL,
                      x = NULL, y = "T\u2098 (\u00b0C)") +
        .qc_prism_theme(legend_pos = "none") +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
          angle = if (n > 4) 35 else 0,
          hjust = if (n > 4) 1 else 0.5))

      # Tm value labels above each bar (optional, mirrors simple mode)
      if (isTRUE(input$mqc_show_tm_labels)) {
        p_tm <- p_tm +
          ggplot2::geom_text(data = tm_df,
            ggplot2::aes(x = x_num, y = Tm + 0.8,
                         label = sprintf("%.1f\u00b0C", Tm),
                         colour = Sample),
            vjust = 0, size = 3.2, fontface = "bold",
            inherit.aes = FALSE) +
          ggplot2::scale_colour_manual(values = pal, guide = "none")
      }

      # ---- Delta-Tm plot -------------------------------------------------
      # Each sample's Tm minus the reference sample's Tm. The reference
      # is selected in the UI (defaults to the first selected sample) and
      # appears at delta = 0. Points with value labels, sample name on x.
      ref_sid <- input$mqc_reference
      # Map the chosen reference sample-id to its position among the
      # selected samples; fall back to the first sample if unset/stale.
      ref_pos <- if (!is.null(ref_sid)) match(ref_sid, sids) else NA_integer_
      if (is.na(ref_pos)) ref_pos <- 1
      ref_tm    <- tms[ref_pos]
      ref_label <- labels[ref_pos]
      dtms      <- tms - ref_tm

      dtm_df <- data.frame(Sample = factor(labels, levels = labels),
                           dTm = dtms, x_num = seq_len(n),
                           stringsAsFactors = FALSE)

      # Symmetric-ish y-range with headroom for the labels; always include 0
      dtm_rng  <- range(c(0, dtms), na.rm = TRUE)
      dtm_pad  <- max(1, diff(dtm_rng) * 0.15)
      dtm_lo   <- floor(dtm_rng[1] - dtm_pad)
      dtm_hi   <- ceiling(dtm_rng[2] + dtm_pad)

      p_dtm <- ggplot2::ggplot(dtm_df) +
        ggplot2::geom_hline(yintercept = 0, linewidth = 0.5,
                            colour = "grey60", linetype = "dashed") +
        ggplot2::geom_point(ggplot2::aes(x = x_num, y = dTm, fill = Sample),
                            size = 4, shape = 21, colour = "black",
                            stroke = 0.7, show.legend = FALSE) +
        ggplot2::geom_text(ggplot2::aes(x = x_num,
                                        y = dTm + (dtm_hi - dtm_lo) * 0.04,
                                        label = ifelse(abs(dTm) < 0.05, "0.0",
                                                       sprintf("%+.1f", dTm))),
                           vjust = 0, size = 3.2, fontface = "bold",
                           colour = "black") +
        ggplot2::scale_fill_manual(values = pal) +
        ggplot2::scale_x_continuous(breaks = seq_len(n), labels = labels,
                                    limits = c(0.4, n + 0.6), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(dtm_lo, dtm_hi),
                                    expand = ggplot2::expansion(mult = c(0.04, 0.04))) +
        ggplot2::labs(
          title = {
            base <- sprintf("\u0394T\u2098 vs %s", ref_label)
            if (nchar(title) > 0) paste(title, "\u2014", base) else base
          },
          x = NULL, y = "\u0394T\u2098 (\u00b0C)") +
        .qc_prism_theme(legend_pos = "none") +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
          angle = if (n > 4) 35 else 0,
          hjust = if (n > 4) 1 else 0.5))

      cpm_warn_edge_tm(tms, labels, d)
      mqc_results(list(p_raw = p_raw, p_dfdt = p_dfdt, p_tm = p_tm,
                       p_dtm = p_dtm, tms = tms, dtms = dtms,
                       ref_label = ref_label, labels = labels,
                       title = title, n = n))
    }

    # Trigger 1: user clicked "Generate QC Plots" (multi)
    shiny::observeEvent(input$mqc_run, .run_multi())

    # Re-run when the user changes the window, once results exist.
    shiny::observeEvent(win_req_m(), {
      if (!is.null(mqc_results())) .run_multi()
    }, ignoreInit = TRUE)

    # Trigger 2: auto-run when both data and sample selections are ready.
    # Same flag pattern as simple mode - the multi-select dropdown is
    # rendered AFTER mqc_data() is set, so we can't auto-fire directly
    # from observeEvent(mqc_data()).
    .multi_pending_run <- shiny::reactiveVal(FALSE)
    shiny::observeEvent(mqc_data(), {
      d <- mqc_data()
      if (!is.null(d) && is.null(d$error)) .multi_pending_run(TRUE)
    }, ignoreInit = TRUE)
    shiny::observe({
      if (!isTRUE(.multi_pending_run())) return()
      shiny::req(mqc_data(), input$samples)
      if (length(input$samples) < 2) return()
      .multi_pending_run(FALSE)
      .run_multi()
    })

    # Changing the delta-Tm reference sample rebuilds the plots so the
    # dTm chart updates without a manual re-generate. Only fires once
    # results already exist (i.e. after the first generate), so it
    # doesn't race the initial auto-run.
    shiny::observeEvent(input$mqc_reference, {
      if (!is.null(mqc_results())) .run_multi()
    }, ignoreInit = TRUE)

    output$mqc_badges <- shiny::renderUI({
      shiny::req(mqc_results())
      r    <- mqc_results()
      cols <- .MQC_PALETTE[seq_len(r$n)]
      badge_cols <- lapply(seq_len(r$n), function(i) {
        shiny::column(max(2, floor(12 / r$n)),
          shiny::div(class = "result-badge",
            shiny::div(class = "result-label",
              shiny::div(style = sprintf(
                "display:inline-block;width:0.6rem;height:0.6rem;border-radius:50%%;background:%s;margin-right:0.3rem;vertical-align:middle;",
                cols[i])),
              r$labels[i]),
            shiny::div(class = "result-value", style = "font-size:1.1rem;",
              sprintf("%.1f\u00b0C", r$tms[i]))))
      })
      do.call(shiny::fluidRow, badge_cols)
    })

    output$mqc_raw_placeholder <- shiny::renderUI({
      if (is.null(mqc_results()))
        plot_placeholder("\U0001f321\ufe0f",
          "Upload a file, select samples and click Generate QC Plots")
    })

    output$mqc_raw_plot  <- shiny::renderPlot({ shiny::req(mqc_results())
      .qc_dark_overlay(mqc_results()$p_raw) },  bg = CG_PALETTE$bg_card)
    output$mqc_dfdt_plot <- shiny::renderPlot({ shiny::req(mqc_results())
      .qc_dark_overlay(mqc_results()$p_dfdt) }, bg = CG_PALETTE$bg_card)
    output$mqc_tm_plot   <- shiny::renderPlot({ shiny::req(mqc_results())
      .qc_dark_overlay(mqc_results()$p_tm) },   bg = CG_PALETTE$bg_card)
    output$mqc_dtm_plot  <- shiny::renderPlot({ shiny::req(mqc_results())
      .qc_dark_overlay(mqc_results()$p_dtm) },  bg = CG_PALETTE$bg_card)

    output$mqc_download_buttons <- shiny::renderUI({
      shiny::req(mqc_results())
      shiny::tagList(
        shiny::downloadButton(ns("mqc_dl_raw"),  "\u2193 PNG Fluorescence", class = "btn-download"), " ",
        shiny::downloadButton(ns("mqc_dl_dfdt"), "\u2193 PNG dF/dT",        class = "btn-download"), " ",
        shiny::downloadButton(ns("mqc_dl_tm"),   "\u2193 PNG Tm Chart",     class = "btn-download"), " ",
        shiny::downloadButton(ns("mqc_dl_dtm"),  "\u2193 PNG \u0394Tm Plot",  class = "btn-download"), " ",
        shiny::downloadButton(ns("mqc_dl_csv"),  "\u2193 CSV Summary",      class = "btn-download")
      )
    })

    .save_mqc <- function(p, f, w = 6.5, h = 4.5)
      ggplot2::ggsave(f, p, width = w, height = h, dpi = 300, bg = "white")

    output$mqc_dl_raw  <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_multiQC_fluorescence", "png"),
      content  = function(f) .save_mqc(mqc_results()$p_raw,  f))
    output$mqc_dl_dfdt <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_multiQC_dFdT", "png"),
      content  = function(f) .save_mqc(mqc_results()$p_dfdt, f))
    output$mqc_dl_tm   <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_multiQC_Tm", "png"),
      content  = function(f) {
        r <- mqc_results()
        .save_mqc(r$p_tm, f, w = max(4, 1.2 * r$n), h = 5)
      })
    output$mqc_dl_dtm  <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_multiQC_dTm", "png"),
      content  = function(f) {
        r <- mqc_results()
        .save_mqc(r$p_dtm, f, w = max(4, 1.2 * r$n), h = 5)
      })
    output$mqc_dl_csv  <- shiny::downloadHandler(
      filename = function() ts_filename("CPM_multiQC", "csv"),
      content  = function(file) {
        r   <- mqc_results()
        tms <- r$tms
        # dTm relative to the chosen reference sample (r$dtms), not just
        # the first sample - keeps the CSV consistent with the plot.
        utils::write.csv(data.frame(
          Label        = r$labels,
          Tm_degC      = as.numeric(tms),
          dTm_degC     = as.numeric(r$dtms),
          Reference    = r$ref_label,
          Date         = Sys.time()
        ), file, row.names = FALSE)
      })

    # ---- Trigger 3: session start with bundled examples ----------------
    # One observer per mode. Same one-shot self-destruct pattern used in
    # AKTA and BCA. Each loader sets its mode's current_file, which
    # cascades through parse -> renderUI(sample selectors) -> auto-run.
    .load_example_simple <- function() {
      cf <- .cpm_qc_simple_example_file()
      if (!is.null(cf)) current_file_simple(cf)
    }
    .load_example_multi <- function() {
      cf <- .cpm_qc_multi_example_file()
      if (!is.null(cf)) current_file_multi(cf)
    }
    .example_simple_obs <- shiny::observe({
      .example_simple_obs$destroy()
      tryCatch(.load_example_simple(), error = function(e)
        message("[CPM QC simple] example load failed: ", conditionMessage(e)))
    })
    .example_multi_obs <- shiny::observe({
      .example_multi_obs$destroy()
      tryCatch(.load_example_multi(), error = function(e)
        message("[CPM QC multi] example load failed: ", conditionMessage(e)))
    })

    # ---- Public reactive ------------------------------------------------
    shiny::reactive({
      simple <- qc_results()
      multi  <- mqc_results()
      if (is.null(simple) && is.null(multi)) return(NULL)
      list(simple = simple, multi = multi)
    })
  })
}


# -- Internal helpers --------------------------------------------------------

# Inline colour picker (HTML5 <input type="color"> wired up via JS to a
# normal text input that R can read).
.qc_colour_picker <- function(text_id, default_hex) {
  picker_id <- paste0(text_id, "_picker")
  shiny::div(style = "display:flex;align-items:center;gap:0.4rem;",
    shiny::tags$input(
      id      = picker_id,
      type    = "color",
      value   = default_hex,
      style   = paste("width:2.2rem;height:2.2rem;border:1px solid #1E2D45;",
                      "border-radius:6px;background:transparent;cursor:pointer;",
                      "padding:0.1rem;flex-shrink:0;"),
      onchange = sprintf("Shiny.setInputValue('%s', this.value);", text_id),
      oninput  = sprintf("Shiny.setInputValue('%s', this.value);", text_id)),
    shiny::textInput(text_id, NULL, value = default_hex, width = "90px")
  )
}

# Shared white/Prism theme used for plots before they're dark-overlay'd
# for on-screen rendering. Centralising this avoids redefining it in both
# modes.
.qc_prism_theme <- function(legend_pos  = c(0.98, 0.98),
                            legend_just = c(1, 1),
                            base = 12) {
  ggplot2::theme_classic(base_size = base) +
    ggplot2::theme(
      plot.title           = ggplot2::element_text(face = "bold",
                                                   size = base + 2, hjust = 0),
      axis.title           = ggplot2::element_text(face = "bold", size = base),
      axis.text            = ggplot2::element_text(size = base - 1, colour = "black"),
      axis.line            = ggplot2::element_line(colour = "black", linewidth = 0.7),
      axis.ticks           = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.ticks.length    = ggplot2::unit(0.18, "cm"),
      legend.position      = legend_pos,
      legend.justification = legend_just,
      legend.background    = ggplot2::element_rect(fill = NA, colour = NA),
      legend.key           = ggplot2::element_rect(fill = NA, colour = NA),
      legend.key.size      = ggplot2::unit(0.9, "lines"),
      legend.text          = ggplot2::element_text(size = base - 1),
      legend.title         = ggplot2::element_blank(),
      panel.grid           = ggplot2::element_blank(),
      plot.background      = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background     = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin          = ggplot2::margin(12, 16, 10, 10)
    )
}

# Dark theme overlay - applied for on-screen rendering only. Exported plots
# keep the white prism theme.
.qc_dark_overlay <- function(p) {
  p + ggplot2::theme(
    plot.background  = ggplot2::element_rect(fill = CG_PALETTE$bg_card, colour = NA),
    panel.background = ggplot2::element_rect(fill = CG_PALETTE$bg_card, colour = NA),
    axis.line        = ggplot2::element_line(colour = CG_PALETTE$muted),
    axis.ticks       = ggplot2::element_line(colour = CG_PALETTE$muted),
    axis.text        = ggplot2::element_text(colour = CG_PALETTE$muted),
    axis.title       = ggplot2::element_text(colour = CG_PALETTE$txt),
    plot.title       = ggplot2::element_text(colour = CG_PALETTE$txt),
    legend.text      = ggplot2::element_text(colour = CG_PALETTE$txt),
    panel.grid       = ggplot2::element_blank()
  )
}

# Run a plot-generation function without letting an error end the session.
# These run inside observers, where an uncaught error disconnects the user;
# show it as a notification instead. req()'s silent stop is passed over.
.qc_safely <- function(expr) {
  tryCatch(expr, error = function(e) {
    if (!inherits(e, "shiny.silent.error"))
      shiny::showNotification(paste("CPM QC error:", conditionMessage(e)),
                              type = "error", duration = 10)
    invisible(NULL)
  })
}

# Make sample labels unique. Replicate wells commonly share a name, and a
# duplicated label is a hard error in factor() and scrambles the colour map.
# Repeats become "Name (2)", "Name (3)" ...
.qc_dedupe_labels <- function(x, notify = FALSE) {
  x <- as.character(x)
  if (!anyDuplicated(x)) return(x)
  dups <- unique(x[duplicated(x)])
  for (v in dups) {
    idx <- which(x == v)
    x[idx[-1]] <- sprintf("%s (%d)", v, seq_along(idx)[-1])
  }
  if (isTRUE(notify))
    shiny::showNotification(sprintf(paste(
      "More than one sample is labelled %s - repeats are shown as \"(2)\",",
      "\"(3)\"... Give them distinct labels if they are different conditions."),
      paste0("\"", dups, "\"", collapse = ", ")), type = "warning", duration = 8)
  make.unique(x, sep = " ")
}

# Tm bar-chart axis. Was fixed at 25-75 C, which silently dropped any bar
# outside it (the multi example's Blank, Tm 87.5 C, simply vanished). Keeps
# 25-75 as the minimum span and widens in 5 C steps to fit the data.
.qc_tm_axis <- function(tms) {
  tms <- tms[is.finite(tms)]
  lo <- if (length(tms)) min(25, 5 * floor((min(tms) - 5) / 5)) else 25
  hi <- if (length(tms)) max(75, 5 * ceiling((max(tms) + 5) / 5)) else 75
  list(lo = lo, hi = hi, breaks = seq(lo, hi, by = 10))
}

# Shared raw fluorescence plot builder. Axis limits default to the usual
# 25-90 C / 0-100 a.u. frame but widen to fit the data - ggplot drops
# anything outside fixed limits, so high-gain runs used to lose their tops.
.qc_raw_plot <- function(raw_df, pal, lw, title) {
  xr <- range(raw_df$Temperature, na.rm = TRUE)
  yr <- range(raw_df$Value,       na.rm = TRUE)
  xl <- c(min(25, floor(xr[1])),            max(90, ceiling(xr[2])))
  yl <- c(min(0, 20 * floor(yr[1] / 20)),   max(100, 20 * ceiling(yr[2] / 20)))
  ggplot2::ggplot(raw_df, ggplot2::aes(x = Temperature, y = Value, colour = Sample)) +
    ggplot2::geom_line(linewidth = lw) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_x_continuous(limits = xl,
                                breaks = seq(5 * ceiling(xl[1] / 5), xl[2], 5),
                                expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = yl, breaks = seq(yl[1], yl[2], 20),
                                expand = c(0, 0)) +
    ggplot2::labs(title = if (nchar(title) > 0) paste(title, "FU") else NULL,
                  x = "Temperature (\u00b0C)", y = "Fluorescence (a.u.)")
}

# Shared dF/dT plot builder
.qc_dfdt_plot <- function(dfdt_df, pal, lw, title) {
  xr <- range(dfdt_df$Temperature, na.rm = TRUE)
  xl <- c(min(25.5, xr[1]), max(89.5, xr[2]))
  ggplot2::ggplot(dfdt_df, ggplot2::aes(x = Temperature, y = Value, colour = Sample)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = lw) +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_x_continuous(limits = xl,
                                breaks = seq(10 * ceiling(xl[1] / 10), xl[2], 10),
                                expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.12))) +
    ggplot2::labs(title = if (nchar(title) > 0) paste(title, "dF/dT") else NULL,
                  x = "Temperature (\u00b0C)", y = "dF/dT")
}

# ---- Example data loaders --------------------------------------------------
# Two RotorGene Q exports bundled with the app, one per mode:
#   - simple: 7 samples, defaults to comparing samples [1] and [2]
#   - multi:  8 samples, all selected by default
# Each is a small (<25 KB) plain-text CSV so we just copy to tempdir
# rather than bothering with compression. Caches are per-loader so
# revisits don't redo the copy.
.cpm_qc_simple_example_cache <- new.env(parent = emptyenv())
.cpm_qc_multi_example_cache  <- new.env(parent = emptyenv())

.cpm_qc_example_file_loader <- function(cache_env, basename_file, display_name) {
  if (!is.null(cache_env$path) && file.exists(cache_env$path)) {
    return(data.frame(name = display_name, datapath = cache_env$path,
                      stringsAsFactors = FALSE))
  }
  app_dir_local <- if (exists("app_dir", envir = globalenv())) {
    get("app_dir", envir = globalenv())
  } else getwd()
  candidates <- unique(c(
    file.path(app_dir_local, "inst", "examples", basename_file),
    file.path(getwd(),       "inst", "examples", basename_file),
    file.path("inst", "examples", basename_file)
  ))
  src <- candidates[file.exists(candidates)][1]
  if (is.na(src)) return(NULL)
  tryCatch({
    out <- file.path(tempdir(), display_name)
    file.copy(src, out, overwrite = TRUE)
    cache_env$path <- out
    data.frame(name = display_name, datapath = out, stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

.cpm_qc_simple_example_file <- function() {
  .cpm_qc_example_file_loader(
    .cpm_qc_simple_example_cache,
    "cpm_qc_simple_example.csv",
    "251210_HsUCP1_QC_ug_Screen_Transpose.csv"
  )
}

.cpm_qc_multi_example_file <- function() {
  .cpm_qc_example_file_loader(
    .cpm_qc_multi_example_cache,
    "cpm_qc_multi_example.csv",
    "251203_HsUCP1_NB65_GDP_Binding_Minus2_Gain_Low_Salt_rep2_Transpose.csv"
  )
}
