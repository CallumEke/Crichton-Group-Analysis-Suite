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
│   ├── table_figure.R     results tables drawn as publication figures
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
│   ├── xl_charts.R        draws real Excel charts in a workbook
│   │
│   ├── ws_fida.R          FIDA: the runs its three tools share, and the store
│   ├── ws_fida_fit.R      FIDA Peak fitting: each run's peak, checked
│   ├── ws_fida_plot.R     FIDA Peak plotting: Taylorgrams, repeats averaged
│   ├── ws_fida_bind.R     FIDA Binding curve: Rh vs concentration, and Kd
│   └── fida.R             reads its runs, averages repeats, fits the peaks and binding curves
├── inst/analytics/        analytic helper functions (from the original scripts)
├── inst/examples/         example data each tool loads on start-up
├── www/
│   ├── suite.css          app stylesheet
│   ├── custom.js          drag and drop, copy buttons, shared behaviour
│   └── gel.js             draws gels on screen, with the marks you can drag
├── MIGRATION_GUIDE.md     history of the split from the single-file app
└── README.md              this file
```

### Exporting a results table as a figure

Every workspace's docked table has a **Table image…** button beside its CSV and Excel
buttons, and every one of them behaves the same way. The dialog asks for the level of
detail, the format (PNG, TIFF, PDF or SVG), the resolution and the text size, and writes
the table as a figure sized to its own contents — a wide table comes out wide rather than
squashed.

The image is the table and nothing else. There are no notes, no method and no export
stamp underneath it, and no title unless one is typed in the dialog: how the numbers were
made is written up in the methods or results, not printed under every table. Run-wide
settings (a standard curve, a column calibration, the capillary and temperature) stay in
the CSV and Excel exports.

The two levels are the same everywhere:

* **Essential** — the headline results only. A binding curve gives Kd, the two sizes and
  R²; a gel gives the lane and its apparent mass; a BCA plate gives the concentration, the
  volume and the yield. These fit a single journal column.
* **Full detail** — every column the CSV holds that is a result. A binding curve gives a row
  per parameter with its ±, its 95% interval and its unit, marks what was held, and gives
  the R² with how many points and fitted parameters went into it.

Tables are set booktabs style: a heavy rule above and below, a light one under the
headings, no vertical lines, numbers in a mono face so the decimal points line up, nothing
coloured. A column is set to the number of decimals its *least* round value needs, so
5.812 beside an R² of 0.9981 is padded to 5.8120 rather than the R² being cut to 0.998 — a
table pads, it does not drop a digit. An uncertainty is given to two significant figures,
keeping a significant trailing zero (± 0.080, not ± 0.08), and a very large or small value
is written 4.25e7. A column with nothing in it, an SD that is missing throughout or a Note
nobody wrote, is left out. With nothing in the table yet, the button says so rather than
opening the dialog.

`R/table_figure.R` holds all of it: `cg_tbl()` and `cg_tbl_from_df()` build a spec,
`cg_table_figure()` draws it, `cg_table_size()` measures it, and `cg_table_wire()` puts the
button, the dialog and the download into a workspace in one line. A tool only says which
columns belong in each level; nothing else is per-tool. The FIDA binding curve adds one
field of its own — the 95% interval for Kd is slow to work out, so full detail offers to
compute it rather than doing so every time.

The only table without the button is the gel annotation tool's, which holds the lane
labels being typed rather than a result.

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

### The three FIDA tools

FIDA is three tools — **Peak fitting**, **Peak plotting** and **Binding curve** — over
one set of runs, built the way Measure and Quant are: `fida_page()` makes the page for
each, and one `fida_ws_server()` holds a shared store (`fida_store()` in `ws_fida.R`)
with the open runs, the samples they group into, the fit settings and the fits. So a
peak fitted in the first tool is already there to plot in the second and to build a
curve from in the third, with nothing to transfer, and switching tool keeps all of it.
Each tool can also stand alone: all three open runs and auto reports, and the binding
curve will take a table typed or pasted in.

Peak fitting is a working view, laid out like the instrument's: the whole of each run on
the left with the two markers (Data start, Data end), which you drag or click to move, and
the stretch between them on the right with the fit thick over the readings and the
residuals underneath, refitted as the markers move. A row per run gives Rh, R², area,
residence time, viscosity, spikes and signal to noise, and flags a fit below the R² limit
(red in the table, ! in the sample list). It is not a figure; the figure is Peak plotting.

The markers move through plotly's shape editing (`edits = list(shapePosition = TRUE)`) and
its `plotly_relayout` event; the page snaps them upright with `plotlyProxyInvoke` rather
than redrawing, and ignores the echo of its own snap and the click plotly reports where a
drag began. `fida_store()$put()` reads the settings isolated, so the observer that writes
them doesn't re-run when a drag changes them.

What the fitting was checked against, all in the lab's 234 auto-report rows: fitted between
each report's own markers, the 149 runs fitted without baseline-drift correction come back
to 0.013 nm (median 0.003), fit end to 0.01 min, area to 0.02%. The instrument's drift
correction isn't reproduced (six straight-line forms tried; none beat a flat baseline, which
is within a median 0.009 nm of those runs, up to 0.6 nm on wide peaks). Spikes use the
instrument's rule (a reading 0.5% above a 4 s running median), which gives back its spike
count on 159 of 234 runs exactly and 222 within one; its count includes the peak top on most
runs, so the app counts only spikes away from the peak, and leaves them out of the fit.

### How FIDA repeats are averaged

Runs whose file names differ only in the date and time at the end are repeats
(`fida_name()` in `fida.R`). They are put on the first run's time points, as far
as the shortest run goes, and averaged point by point: the line is the mean, the
band the SD (n − 1) or the SEM.

The baseline drifts between repeats, sometimes by more than the peak's own spread,
so "Baseline at 0" takes each run's own baseline off first (its median over a
window before the peak, 10–60% of the way to it unless set by hand). "Normalised"
then divides each run by its own peak height. The peak time and height in the table
are read from the traces, not the instrument's fit.

The instrument's fits are read from its auto report (the UTF-16 table it writes after
fitting, one row per run). The report has each run's fitted values, not the curve, so
`fida_fit_curve()` rebuilds it: a Gaussian centred on the residence time, with the
reported area above the reported baseline, and an SD set by Taylor dispersion,
σ² = a² t<sub>R</sub> / 24D with D = kT / 6πηR<sub>h</sub> (a, T and η from the report's settings).
Against 30 raw runs this gives the report's R² to 4–5 decimal places. Each fit goes
through the same baseline and normalising steps as its run.

The same fit can be made here instead, so the instrument's software isn't needed:
`fida_fit_peak()` fits the Gaussian straight to the raw readings over the stretch the
instrument uses — from its markers to where the signal has fallen back to half the
peak's height on the way down (`fida_fit_range()`) — and reads Rh back off the fitted
width. Against 28 runs the instrument had fitted this returned its Rh to about 0.02 nm
when started at the same place, and 0.14 nm at worst when started at the beginning of
the run instead, the markers not being recorded in the run file. "Two species" fits two
Gaussians sharing a residence time. Fits are drawn thick over the thinned raw trace, as
the instrument's own plots do.

`fida_vc()` is the instrument's viscosity compensation, Rh × t<sub>R,ref</sub> / t<sub>R</sub>,
which reproduces its compensated column exactly; the auto report's Rh column is the
uncompensated value, but its binding curves use the compensated one.

### Binding curves

Rh vs concentration plots each sample's mean fitted Rh with the SD or SEM of its
repeats, and `fida_bind_fit()` fits a binding curve to it. The apparent size is the
reciprocal average of the free indicator and the complex,

    1/R_app = f / R_complex + (1 − f) / R_indicator

with f the fraction of indicator bound. "1:1" takes the analyte to be in excess,
f = C/(K<sub>d</sub> + C); "Excess indicator" allows for the analyte being used up,
giving the quadratic in `fida_fb()`, and needs the indicator's concentration, which is
held at the value typed in unless it is asked to be fitted. "1:2" adds a second site.
Fitting is unweighted least squares and the ± comes from the Jacobian scaled by
RSS/(n − p), as the instrument does. Checked against the instrument's own binding-curve
reports for a titration, both 1:1 and excess indicator returned every fitted value and
every ± identical to four figures. A parameter that ends against a bound is reported as
not pinned down by the points. The 1:2 model has not been checked against the
instrument, there being no export of one.

Two things the instrument does not report sit beside that fit. `fida_bind_ci()` gives a
95% interval for K<sub>d</sub> by error-surface projection: it walks K<sub>d</sub> away
from the best fit, letting the other parameters follow, and keeps every value whose
refitted RSS stays within `RSS × (1 + p/(n − p) × F(p, n − p, 0.95))`. This is the method
PALMIST uses for microscale thermophoresis (Scheuermann et al., *Anal Biochem* 496:79,
2016). On simulated titrations it held the true K<sub>d</sub> 98–99.8% of the time
against a nominal 95%, where the Jacobian ± 1.96 SD held it only 90–92%: the ± is too
narrow, and worst where the points pin K<sub>d</sub> down least. It is off by default
because it refits the curve some tens of times.

`fida_bind_checks()` raises what R² cannot see, following the controls in Jarmoskaite et
al. (*eLife* 2020;9:e57264): too few points between a tenth and nine tenths bound,
nothing below K<sub>d</sub>, a top that never reaches the plateau so the complex's size
is an extrapolation, a K<sub>d</sub> below the indicator's own concentration (the
titration regime, where the curve measures how much indicator there is rather than how
tightly it binds), and a fitted free-indicator size that disagrees with the samples at 0.
On the lab's own nucleotide titrations that last one moves K<sub>d</sub> twofold.

The example is anonymised: one protein at five concentrations, three repeats each,
with placeholder dates and no capillary serials. Any FIDA data added to the repo
must be anonymised the same way.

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
