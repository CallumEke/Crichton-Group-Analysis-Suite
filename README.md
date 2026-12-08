# Crichton Group Analysis Suite

Shiny app providing analysis tools for the Crichton Group:
ÄKTA chromatography, BCA protein quantification, CPM thermostability (QC,
peak averaging, peak deconvolution, titration contour), gel/Western annotation, MW
estimation and densitometry, UV-Vis absorbance, and UCP1 proton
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
├── app.R                  navigation and wiring
├── global.R               packages, helper sourcing, module loading
├── R/
│   ├── tools.R            the list of tools: the toolbar and the start page use it
│   ├── shell.R            the workspace layout, theme and export dialog
│   ├── utils_theme.R      shared ggplot themes and UI parts
│   ├── mod_home.R         start page
│   │
│   ├── ws_akta.R          ÄKTA chromatography
│   ├── ws_quant.R         protein quantification: ws_bca.R and ws_a280.R
│   ├── ws_gel.R           gel and Western figures (drawn by gel_figure.R)
│   ├── ws_measure.R       what MW estimation and densitometry share: ws_mw.R and ws_dens.R
│   ├── gel_image.R        opens gel images: .scn, .mscn, .raw16.tif, TIFF, JPEG, PNG
│   ├── gel_find.R         finds the ladder and the lanes
│   ├── gel_measure.R      lane profiles, bands, backgrounds, MW and standard curves
│   │
│   ├── cpm_runs.R         shared by the CPM tools: opening RotorGene files,
│   │                      sample names, peaks, the list of runs
│   ├── ws_qc.R            CPM QC
│   ├── ws_avg.R           CPM peak averaging (method in peak_avg.R)
│   ├── ws_contour.R       CPM titration contour
│   ├── ws_deconv.R        CPM peak deconvolution (fitting in melt_fit.R)
│   │
│   ├── ws_flux.R          proton conductance
│   ├── flux.R             reads its traces, finds the calibration steps and the [H⁺]
│   ├── flux_xlsx.R        its Excel workbook
│   └── xl_charts.R        draws real Excel charts in a workbook
├── inst/analytics/        analytic helper functions (from the original scripts)
├── inst/examples/         example data each tool loads on start-up
├── www/
│   ├── suite.css          app stylesheet
│   ├── custom.js          drag and drop, copy buttons, shared behaviour
│   └── gel.js             draws gels on screen, with the marks you can drag
├── MIGRATION_GUIDE.md     history of the split from the single-file app
└── README.md              this file
```

### How the CPM tools find a Tm

They differ on purpose. QC takes the top of each peak, found the way the
RotorGene software finds it. The titration contour uses the same peaks and
averages the repeats, for a titration or a panel of proteins and conditions. Peak averaging takes the centre of the
area above a straight baseline, over a range shared by a condition's repeats: one
Tm for a split or shouldered melt, weighted by each part's share of the signal
(`peak_avg.R` says what it was checked on). Peak deconvolution fits the separate
melts inside a peak.

### How gels are measured

Densitometry needs the camera's own numbers. From the ChemiDoc, export as
**Image Lab** (`.scn`) or **Analysis** (`.raw16.tif`). A **Publication** picture
has its contrast stretched until the strongest bands are cut off, so the app
measures it but says so. For a blot, open the two-channel `.mscn`, or the blot
with the photo of its membrane, and the ladder is read from the photo.

The ladder is recognised by the spacing of its bands, worked out from 13 of the
lab's Precision Plus gels (`.GEL_SPACING` in `gel_find.R`). Molecular weights use
a cubic fit of log10(MW) against distance, and the error shown comes from hiding
each ladder band in turn and predicting it from the others.

### How proton conductance is calculated

As in the lab's Excel template. 1/fluorescence falls in a straight line with [H⁺],
so each batch's own proton calibration turns its traces into [H⁺]. Once the
buffer is used up more acid changes nothing, and those steps are left out
(`flux_use()` in `flux.R`, checked against 66 workbooks done by hand).

The app does not fit the rates. That stays in Prism, where the start, the range
and the points to leave out are chosen trace by trace. The workbook is set up for
the answers: paste Plateau, Top and K, and its charts fill in.

The usual setting is 4 mM per step: 2 µL of 1 M H₂SO₄ added to 500 µL, the lab's
protocol and the figure in all its workbooks. The rates are in proportion to it.

All tools are migrated to modules. Each tool exports its own results; the
cross-tool "Export Report" zip described in MIGRATION_GUIDE.md was removed.

## Adding a tool

1. Create `R/ws_yourtool.R` with a `yourtool_ws_ui()` built on `ws_layout()`
   (`R/shell.R`) and a `yourtool_ws_server()`. `R/ws_qc.R` is a good one to copy.
2. Add its name to the loop in `global.R`.
3. Add it to `cg_tools()` in `R/tools.R`. That puts it in the toolbar and on the
   start page, and tells "Reset tool" what to reset.
4. Call `yourtool_ws_server("yourtool", dark = dark)` in the server function in `app.R`.

See `MIGRATION_GUIDE.md` for full detail.

## Deployment

`rsconnect::deployApp(".")` works as before. The deployment scanner picks up
all `library()` calls automatically; you don't need to maintain a separate
dependency list.
