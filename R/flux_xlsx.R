################################################################################
#  flux_xlsx.R  --  Proton conductance: the batch's Excel workbook (no Shiny)
################################################################################
#
#  The lab's IL_template.xlsx, already filled in, with the same cells where people look
#  for them: the proton calibration's slope and intercept in N25 and O25, the inside
#  volume in O29 of the capacity calibration, and Plateau, Top and K in rows 7 to 9 of
#  Rates. Everything is a formula, so a step can still be left out (Use: no) in Excel.
#
#  On Rates, the yellow cells are pasted from Prism. Two charts wait there, empty, and
#  fill in as the cells do: mM [H+]/s, and % of the OA rate put in the yellow box. The
#  formulas of row 12 use fixed cells ($B$9), so copying one into the box pastes the same
#  rate.
#
################################################################################

# name, date: the batch. raw: flux_table(). pt, ct: the calibrations' traces (t, y).
# pc, cc: flux_proton() and flux_capacity(); ct and cc can be NULL. set: the settings.
flux_workbook <- function(file, name, date, raw, pt, pc, ct, cc, set) {
  wb <- openxlsx::createWorkbook(); bk <- new.env(); S <- c("Raw data", "Processed data", "Proton calibration", "Capacity calibration", "Rates"); for (s in S) openxlsx::addWorksheet(wb, s, zoom = 90)
  W <- function(s, x, r, c, ...) openxlsx::writeData(wb, s, x, startRow = r, startCol = c, colNames = FALSE, ...); Fx <- function(s, f, v, r, c) xl_formula(wb, bk, s, f, v, r, c); st <- openxlsx::createStyle; sty <- function(s, style, r, c) openxlsx::addStyle(wb, s, style, rows = r, cols = c, gridExpand = TRUE, stack = TRUE)
  bold <- st(textDecoration = "bold"); grey <- st(fontColour = "#8A8F98"); fill <- st(fgFill = "#FFF2CC", border = "TopBottomLeftRight", borderColour = "#BF9000"); L <- openxlsx::int2col; n <- ncol(raw) - 1L; N <- nrow(raw); nm <- names(raw)[-1]; pal <- rep_len(CG_TOKENS$light$data, n); q <- function(s) sprintf("'%s'", s)
  # ---- traces
  W(S[1], "Time (s)", 1, 1); W(S[1], t(nm), 1, 2); openxlsx::writeData(wb, S[1], round(raw[[1]], 1), startRow = 2, startCol = 1); for (j in seq_len(n)) openxlsx::writeData(wb, S[1], raw[[j + 1]], startRow = 2, startCol = j + 1)
  W(S[2], "Time (s)", 1, 1); openxlsx::writeData(wb, S[2], round(raw[[1]], 1), startRow = 2, startCol = 1); H <- lapply(raw[-1], flux_H, cal = pc)
  for (j in seq_len(n)) { r <- seq_len(N) + 1L; Fx(S[2], sprintf("'Raw data'!%s1", L(j + 1)), nm[j], 1, j + 1); Fx(S[2], sprintf("IF('Raw data'!%s%d=\"\",\"\",((1/'Raw data'!%s%d)-'Proton calibration'!$O$25)/'Proton calibration'!$N$25)", L(j + 1), r, L(j + 1), r), ifelse(is.finite(raw[[j + 1]]), as.list(H[[j]]), list("")), 2, j + 1) }
  for (s in S[1:2]) { sty(s, bold, 1, seq_len(n + 1)); openxlsx::freezePane(wb, s, firstActiveRow = 2, firstActiveCol = 2); openxlsx::setColWidths(wb, s, seq_len(n + 1), 12); sty(s, st(numFmt = "0.000"), 1 + seq_len(N), 1 + seq_len(n))
    y <- if (s == S[1]) unlist(raw[-1]) else unlist(H); yl <- stats::quantile(y, c(.004, .998), na.rm = TRUE); d <- diff(yl); by <- if (s == S[1]) 10 else 5; yl <- c(by * floor((yl[1] - .05 * d) / by), by * ceiling((yl[2] + .05 * d) / by))
    xl_chart(wb, bk, s, xl_xy(lapply(seq_len(n), function(j) list(x = sprintf("%s!$A$2:$A$%d", q(s), N + 1), y = sprintf("%s!$%s$2:$%s$%d", q(s), L(j + 1), L(j + 1), N + 1), name = sprintf("%s!$%s$1", q(s), L(j + 1)), colour = pal[j], line = 1, dash = j > length(CG_TOKENS$light$data))), name, "Time (s)", if (s == S[1]) "Intensity (a.u.)" else "[H+] (mM)", c(0, 20 * ceiling((max(raw[[1]]) - 1) / 20)), yl, legend = TRUE), 2, n + 3, 24, 12) }
  # ---- a calibration: its trace, its steps, and which are used
  steps <- function(s, tr, x, y, use, heads, title) {
    W(s, t(c("Time (s)", "Intensity (a.u.)")), 1, 1); openxlsx::writeData(wb, s, round(tr$t, 1), startRow = 2, startCol = 1); openxlsx::writeData(wb, s, tr$y, startRow = 2, startCol = 2); sty(s, bold, 1, 1:2); openxlsx::setColWidths(wb, s, 1:2, 13); openxlsx::setColWidths(wb, s, 12:17, 13)
    xl_chart(wb, bk, s, xl_xy(list(list(x = sprintf("%s!$A$2:$A$%d", q(s), length(tr$t) + 1), y = sprintf("%s!$B$2:$B$%d", q(s), length(tr$t) + 1), colour = "#0072B2", line = 1.25)), title, "Time (s)", "Intensity (a.u.)", ylim = 0, legend = FALSE), 2, 4, 14.5, 7.5); W(s, heads, 2, 12); sty(s, bold, 2, 12); sty(s, bold, 5:6, 12:17)
  }
  curve <- function(s, xc, yc, uc, k, xt, yt, fmt, v, digits, shift) {          # shift: how far down the equation goes, out of the points' way
      yl <- range(pretty(v)); ref <- function(c) sprintf("%s!$%s$8:$%s$%d", q(s), c, c, 7L + k)
    xl_chart(wb, bk, s, xl_xy(list(list(x = ref(xc), y = ref("V"), label = "Used", colour = "#0072B2", marker = 7, trend = TRUE, digits = digits, shift = shift), list(x = ref(xc), y = ref("W"), label = "Left out", colour = "#8A8F98", marker = 7, hollow = TRUE)), "", xt, yt, ylim = yl, legend = FALSE, yfmt = fmt), 19, 4, 14.5, 8.5)
    W(s, t(c("x used", "y used", "Chart: used", "Chart: left out")), 6, 20); sty(s, grey, 5:(7 + k), 20:23); W(s, "For the sums and the chart", 5, 20); openxlsx::dataValidation(wb, s, cols = openxlsx::col2int(uc), rows = 8:(7 + k), type = "list", value = '"yes,no"') }
  help <- function(s, i, x, y, xc, yc, uc, use) { r <- 7L + i; Fx(s, sprintf('IF($%s%d="yes",%s%d,"")', uc, r, xc, r), if (use) x else "", r, 20); Fx(s, sprintf('IF($%s%d="yes",%s%d,"")', uc, r, yc, r), if (use) y else "", r, 21); Fx(s, sprintf('IF($%s%d="yes",%s%d,NA())', uc, r, yc, r), if (use) y else NA_real_, r, 22); Fx(s, sprintf('IF($%s%d="yes",NA(),%s%d)', uc, r, yc, r), if (use) NA_real_ else y, r, 23) }
  # ---- proton calibration
  s <- S[3]; k <- min(12L, length(pc$F)); steps(s, pt, pc$h, 1 / pc$F, pc$use, "FU/proton", "Proton calibration"); W(s, "Relative change in conc (mM)", 3, 14); W(s, t(c("Addition", "Acid stock", "[H+]", "FU", "1/FU", "Use")), 5, 12); W(s, t(c("(µL)", "(mM)", "(mM)")), 6, 12)
  for (i in seq_len(k)) { r <- 7L + i; if (i == 1) W(s, 0, r, 14) else { W(s, set$acid_ul, r, 12); W(s, set$acid_mM, r, 13); Fx(s, sprintf("(M%d/($M$23/L%d))+N%d", r, r, r - 1L), pc$h[i], r, 14) }; W(s, pc$F[i], r, 15); Fx(s, sprintf("1/O%d", r), 1 / pc$F[i], r, 16); W(s, if (pc$use[i]) "yes" else "no", r, 17); help(s, i, pc$h[i], 1 / pc$F[i], "N", "P", "Q", pc$use[i]) }
  e <- 7L + k; W(s, t(c("Addition:", "nigericin, then H2SO4 in steps")), 21, 12); W(s, t(c("Acid stock:", sprintf("%g M H2SO4, %g µL per step", set$acid_mM / 1000, set$acid_ul))), 22, 12); W(s, "Reaction (µL):", 23, 12); W(s, set$vol_ul, 23, 13); W(s, t(c("a", "b", "y=ax+b")), 24, 14); Fx(s, sprintf("SLOPE(U8:U%d,T8:T%d)", e, e), pc$a, 25, 14); Fx(s, sprintf("INTERCEPT(U8:U%d,T8:T%d)", e, e), pc$b, 25, 15); W(s, "x=(y-b)/a", 25, 16); W(s, "R²", 26, 14); Fx(s, sprintf("RSQ(U8:U%d,T8:T%d)", e, e), pc$r2, 26, 15); sty(s, bold, 24, 14:16)
  sty(s, fill, 8:e, 17); sty(s, st(numFmt = "0.00"), 8:e, 15); sty(s, st(numFmt = "0.0000000"), 8:e, 16); curve(s, "N", "P", "Q", k, "[H+] (mM)", "1/FU", "0.0000", 1 / pc$F[seq_len(k)], "0.000000", -0.6)
  # ---- capacity calibration
  s <- S[4]; vol <- NA_real_
  if (is.null(cc)) W(s, "No capacity calibration was open, so there is no inside volume and no rate per mg.", 2, 1) else {
    k <- min(12L, length(cc$F)); e <- 7L + k; steps(s, ct, cc$q, cc$F, cc$use, "Internal volume", "Capacity calibration"); W(s, t(c("Addition", "SPQ", "Total", "FU", "Use")), 5, 12); W(s, t(c("(µL)", "(µM)", "(µM)")), 6, 12)
    for (i in seq_len(k)) { r <- 7L + i; if (i == 1) W(s, t(c(0, 0, 0)), r, 12) else { W(s, t(c(1, set$spq_step)), r, 12); Fx(s, sprintf("M%d+N%d", r, r - 1L), cc$q[i], r, 14) }; W(s, cc$F[i], r, 15); W(s, if (cc$use[i]) "yes" else "no", r, 16); help(s, i, cc$q[i], cc$F[i], "N", "O", "P", cc$use[i]) }
    W(s, t(c("SPQ inside (µM):", set$spq_in)), 22, 12); W(s, set$spq_in, 22, 13); W(s, "Reaction (µL):", 23, 12); W(s, set$vol_ul, 23, 13); W(s, t(c("a", "b", "y=ax+b")), 24, 13); Fx(s, sprintf("SLOPE(U8:U%d,T8:T%d)", e, e), cc$a, 25, 13); Fx(s, sprintf("INTERCEPT(U8:U%d,T8:T%d)", e, e), cc$b, 25, 14); W(s, t(c("FU/µM", "Initial FU", "µM", sprintf("µL/%g µL sample", set$lipo_ul))), 27, 12); W(s, "internal vol", 26, 15)
    Fx(s, "M25", cc$a, 29, 12); Fx(s, "O8", cc$F[1], 29, 13); Fx(s, "M29/L29", cc$um, 29, 14); Fx(s, "$M$23/($M$22/N29)", cc$vol, 29, 15); W(s, sprintf("(reaction vol %g µL)", set$vol_ul), 30, 15); sty(s, bold, c(24, 27), 12:15); sty(s, st(textDecoration = "bold", border = "TopBottomLeftRight", numFmt = "0.000"), 29, 15); sty(s, fill, 8:e, 16); sty(s, st(numFmt = "0.00"), 8:e, 15); curve(s, "N", "O", "P", k, "Total SPQ (µM)", "FU", "General", c(0, cc$F[seq_len(k)]), "0.000", 0.4); vol <- cc$vol
  }
  # ---- rates
  s <- S[5]; cols <- 1L + seq_len(n); A <- L(cols); W(s, t(c("Sample", name)), 1, 1); W(s, "Date", 2, 1); if (!is.na(date)) { W(s, date, 2, 2); sty(s, st(numFmt = "dd/mm/yyyy", halign = "left"), 2, 2) }; W(s, "Internal volume", 3, 1); if (is.finite(vol)) Fx(s, "'Capacity calibration'!O29", vol, 3, 2); W(s, "Assumed protein (µg)", 4, 1); Fx(s, sprintf("%g/(%g/%g)", set$prot_ug, set$prot_ul, set$lipo_ul), set$prot_ug / (set$prot_ul / set$lipo_ul), 4, 2)
  W(s, c("Liposome additions", "Plateau", "Top", "K", "Span"), 6, 1); W(s, c("mM [H+]/s", "µmol H+/s", "µmol H+/min", "µmol H+/min/mg"), 12, 1); W(s, "OA rate to use (mM [H+]/s)", 17, 1); W(s, "% of OA", 18, 1)
  for (j in seq_len(n)) { a <- A[j]; b <- paste0("$", a, "$"); Fx(s, sprintf("'Raw data'!%s1", a), nm[j], 6, cols[j]); Fx(s, sprintf('IF(COUNT(%s7:%s8)<2,"",%s8-%s7)', b, b, b, b), "", 10, cols[j]); Fx(s, sprintf('IF(COUNT(%s7:%s9)<3,"",%s9*%s10)', b, b, b, b), "", 12, cols[j])
    Fx(s, sprintf('IF(OR(%s12="",NOT(ISNUMBER($B$3))),"",%s12*1000*($B$3/1000000))', b, b), "", 13, cols[j]); Fx(s, sprintf('IF(%s13="","",%s13*60)', b, b), "", 14, cols[j]); Fx(s, sprintf('IF(%s14="","",%s14/($B$4/1000))', b, b), "", 15, cols[j]); Fx(s, sprintf('IF(OR(%s12="",COUNT($B$17)<1),"",%s12/$B$17*100)', b, b), "", 18, cols[j]) }
  e <- A[n]; Fx(s, sprintf('IF(COUNT($B$17)<1,"Paste the OA rate you want to use here, from row 12",IFERROR("This is "&INDEX($B$6:$%s$6,MATCH(TRUE,INDEX(ABS($B$12:$%s$12-$B$17)<0.0005*ABS($B$17),0),0)),"Not one of the rates in row 12"))', e, e), "Paste the OA rate you want to use here, from row 12", 17, 3)
  W(s, c("1. In Prism, copy Plateau, Top and K for all the samples and paste them into the yellow rows.", "2. Copy the OA rate you want to use from row 12 and paste it into the yellow box.", "To leave a sample out of both charts, hide its column."), 20, 1); sty(s, grey, 20:22, 1); sty(s, fill, 7:9, cols); sty(s, fill, 17, 2); sty(s, bold, c(1, 6), seq_len(n + 1)); sty(s, bold, c(12, 18), 1); sty(s, grey, 17, 3); sty(s, st(numFmt = "0.0000"), 7:15, cols); sty(s, st(numFmt = "0.0"), 18, cols); sty(s, st(numFmt = "0.000"), 3:4, 2); sty(s, st(numFmt = "0.0000"), 17, 2)
  openxlsx::setColWidths(wb, s, 1, 27); openxlsx::setColWidths(wb, s, cols, pmax(11, pmin(24, nchar(nm) + 2))); openxlsx::freezePane(wb, s, firstActiveCol = 2); w <- max(13, min(30, 5 + 1.6 * n)); cm <- c(27, pmax(11, pmin(24, nchar(nm) + 2)), rep(9, 80)) * 0.2 + 0.13; at <- which(cumsum(cm) >= w + 0.8)[1] + 1L
  xl_chart(wb, bk, s, xl_bars(sprintf("Rates!$B$6:$%s$6", e), sprintf("Rates!$B$12:$%s$12", e), name, "mM [H+]/s"), 24, 1, w, 9.5); xl_chart(wb, bk, s, xl_bars(sprintf("Rates!$B$6:$%s$6", e), sprintf("Rates!$B$18:$%s$18", e), paste(name, "· % of OA"), "% of OA", "#D55E00"), 24, at, w, 9.5)
  openxlsx::activeSheet(wb) <- S[5]; xl_save(wb, bk, file)
}
