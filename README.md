# Crichton Group Analysis Suite

Shiny app providing analysis tools for the Crichton Group:
ÄKTA chromatography, BCA protein quantification, CPM thermostability (peak
picker, peak deconvolution, QC, contour plotting), gel/Western annotation, gel ladder
calibration and MW estimation, UV-Vis absorbance, and UCP1 proton
conductance.

## Quick start

1. Open `app.R` in RStudio.
2. Click **Run App** (top right of the editor).

On first launch, any missing R packages are installed automatically. This
can take a few minutes the first time and is silent thereafter.

You should see lines like the following in the R console as the app starts:

```
[helper] OK: .../inst/analytics/softmax_bca_improved.R
[helper] OK: .../inst/analytics/tm_analysis_functions.R
[helper] OK: .../inst/analytics/plot_akta_improved.R
```

Tested on R 4.3.2. Base R only has `%||%` from 4.4, so `global.R` defines
its own before anything uses it - keep that definition at the top.

If any line says `FAILED` or `NOT FOUND`, follow the message — it names the
exact file or package that's the problem.

## Project layout

```
.
├── app.R                  navbar + module wiring
├── global.R               packages, helper sourcing, module loading
├── R/
│   ├── utils_theme.R      shared ggplot themes + UI primitives
│   ├── utils_cpm.R        CPM load-window (temperature range) helpers
│   ├── mod_home.R         landing page
│   ├── mod_akta.R         ÄKTA chromatography
│   ├── mod_bca.R          BCA protein quantification
│   ├── mod_cpm.R          CPM peak picker
│   ├── mod_cpm_deconv.R   CPM peak deconvolution
│   ├── mod_cpm_qc.R       CPM QC (simple + multi-sample)
│   ├── mod_cpm_contour.R  CPM contour plotting
│   ├── mod_gel.R          gel & Western annotator
│   ├── mod_gel_analysis.R gel MW estimation + densitometry
│   ├── mod_ucp1.R         UCP1 proton conductance
│   └── mod_uvvis.R        UV-Vis absorbance
├── inst/analytics/        analytic helper functions (from the original scripts)
│   ├── softmax_bca_improved.R
│   ├── tm_analysis_functions.R
│   └── plot_akta_improved.R
├── inst/examples/         example data each tool loads on start-up
├── www/
│   ├── custom.css         app stylesheet
│   └── custom.js          drag-and-drop visual feedback
├── MIGRATION_GUIDE.md     history of the split from the single-file app
└── README.md              this file
```

All tools are migrated to modules. Each tool exports its own results; the
cross-tool "Export Report" zip described in MIGRATION_GUIDE.md was removed.

## Adding a tool

1. Create `R/mod_yourtool.R` following the pattern in `mod_bca.R`.
2. Add the `source(...)` line to the loop in `global.R`.
3. Add a `nav_panel("Your Tool", value = "YOURTOOL", yourtool_ui("yourtool"))`
   entry to `app.R`.
4. Call `yourtool_server("yourtool")` in the server function in `app.R`.

See `MIGRATION_GUIDE.md` for full detail.

## Deployment

`rsconnect::deployApp(".")` works as before. The deployment scanner picks up
all `library()` calls automatically; you don't need to maintain a separate
dependency list.
