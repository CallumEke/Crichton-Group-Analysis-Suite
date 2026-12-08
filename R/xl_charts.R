################################################################################
#  xl_charts.R  --  Real Excel charts in a workbook made with openxlsx (no Shiny)
################################################################################
#
#  openxlsx can only put pictures in a workbook. These are charts Excel draws itself, so
#  they follow the cells: paste new numbers and the chart changes.
#
#  How: xl_chart() puts a small picture where the chart should go, and xl_save() swaps
#  each one for a chart in the saved file. xl_save() also stores the results of formulas,
#  which openxlsx leaves out. Without them a formula looks empty until Excel has worked it
#  out, for example in Protected View or when another program reads the file.
#
################################################################################

.xl_esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", enc2utf8(s), fixed = TRUE), fixed = TRUE), fixed = TRUE)
.xl_text <- function(s, size, bold = FALSE, turn = FALSE) sprintf('<c:title><c:tx><c:rich><a:bodyPr%s/><a:p><a:pPr><a:defRPr sz="%d" b="%d"/></a:pPr><a:r><a:rPr lang="en-GB" sz="%d" b="%d"/><a:t>%s</a:t></a:r></a:p></c:rich></c:tx><c:overlay val="0"/></c:title>',
  if (turn) ' rot="-5400000" vert="horz"' else "", as.integer(size * 100), bold, as.integer(size * 100), bold, .xl_esc(s))
.xl_fill <- function(col) if (is.null(col) || is.na(col)) "<a:noFill/>" else sprintf('<a:solidFill><a:srgbClr val="%s"/></a:solidFill>', sub("#", "", col))
.xl_ax <- function(kind, id, cross, pos, title, lim = NULL, size = 10, fmt = "General", extra = "") sprintf(
  '<c:%s><c:axId val="%d"/><c:scaling><c:orientation val="minMax"/>%s%s</c:scaling><c:delete val="0"/><c:axPos val="%s"/>%s<c:numFmt formatCode="%s" sourceLinked="0"/><c:majorTickMark val="%s"/><c:minorTickMark val="none"/><c:tickLblPos val="low"/><c:spPr><a:ln w="9525">%s</a:ln></c:spPr><c:txPr><a:bodyPr/><a:p><a:pPr><a:defRPr sz="%d"/></a:pPr><a:endParaRPr lang="en-GB"/></a:p></c:txPr><c:crossAx val="%d"/><c:crosses val="%s"/>%s</c:%s>',
  kind, id, if (length(lim) > 1 && is.finite(lim[2])) sprintf('<c:max val="%.10g"/>', lim[2]) else "", if (length(lim) && is.finite(lim[1])) sprintf('<c:min val="%.10g"/>', lim[1]) else "", pos, if (nzchar(title)) .xl_text(title, size, FALSE, pos == "l") else "", fmt, if (kind == "catAx") "none" else "out", .xl_fill("#595959"), as.integer(size * 90), cross, if (kind == "catAx") "autoZero" else "min", extra, kind)
.xl_space <- function(title, plot, legend) sprintf('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><c:chartSpace xmlns:c="http://schemas.openxmlformats.org/drawingml/2006/chart" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><c:roundedCorners val="0"/><c:chart>%s<c:autoTitleDeleted val="%d"/><c:plotArea><c:layout/>%s</c:plotArea>%s<c:plotVisOnly val="1"/><c:dispBlanksAs val="gap"/></c:chart><c:spPr><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill><a:ln w="9525">%s</a:ln></c:spPr></c:chartSpace>',
  if (nzchar(title)) .xl_text(title, 12, TRUE) else "", !nzchar(title), plot, if (legend) '<c:legend><c:legendPos val="r"/><c:overlay val="0"/><c:txPr><a:bodyPr/><a:p><a:pPr><a:defRPr sz="900"/></a:pPr><a:endParaRPr lang="en-GB"/></a:p></c:txPr></c:legend>' else "", .xl_fill("#D9D9D9"))

# Bars: names and values are ranges such as "Rates!$B$6:$H$6".
xl_bars <- function(names, values, title, ytitle, colour = "#0072B2") .xl_space(title, paste0(
  '<c:barChart><c:barDir val="col"/><c:grouping val="clustered"/><c:varyColors val="0"/><c:ser><c:idx val="0"/><c:order val="0"/><c:spPr>', .xl_fill(colour), "</c:spPr><c:invertIfNegative val=\"0\"/><c:cat><c:strRef><c:f>", .xl_esc(names), "</c:f></c:strRef></c:cat><c:val><c:numRef><c:f>", .xl_esc(values), '</c:f></c:numRef></c:val></c:ser><c:gapWidth val="60"/><c:axId val="111"/><c:axId val="222"/></c:barChart>',
  .xl_ax("catAx", 111, 222, "b", "", extra = '<c:auto val="1"/><c:lblAlgn val="ctr"/><c:lblOffset val="100"/><c:noMultiLvlLbl val="0"/>'), .xl_ax("valAx", 222, 111, "l", ytitle, 0, extra = '<c:crossBetween val="between"/>')), FALSE)
# Lines or points. series: a list of list(x, y, name (a cell), colour, line = points wide (or
# NA), marker = size (or NA), hollow, trend = TRUE for a straight line with its equation).
xl_xy <- function(series, title, xtitle, ytitle, xlim = NULL, ylim = NULL, legend = length(series) > 1, yfmt = "General") .xl_space(title, paste0('<c:scatterChart><c:scatterStyle val="lineMarker"/><c:varyColors val="0"/>',
  paste(vapply(seq_along(series), function(i) { s <- series[[i]]; ln <- s$line %||% NA; mk <- s$marker %||% NA
    paste0(sprintf('<c:ser><c:idx val="%d"/><c:order val="%d"/>', i - 1L, i - 1L), if (!is.null(s$name)) sprintf("<c:tx><c:strRef><c:f>%s</c:f></c:strRef></c:tx>", .xl_esc(s$name)) else if (!is.null(s$label)) sprintf("<c:tx><c:v>%s</c:v></c:tx>", .xl_esc(s$label)),
      "<c:spPr><a:ln", if (is.na(ln)) "><a:noFill/>" else sprintf(' w="%d" cap="rnd">%s%s', as.integer(ln * 12700), .xl_fill(s$colour), if (isTRUE(s$dash)) '<a:prstDash val="sysDash"/>' else ""), "</a:ln></c:spPr>",
      if (is.na(mk)) '<c:marker><c:symbol val="none"/></c:marker>' else sprintf('<c:marker><c:symbol val="circle"/><c:size val="%d"/><c:spPr>%s<a:ln w="12700">%s</a:ln></c:spPr></c:marker>', as.integer(mk), .xl_fill(if (isTRUE(s$hollow)) "#FFFFFF" else s$colour), .xl_fill(s$colour)),
      if (isTRUE(s$trend)) sprintf('<c:trendline><c:spPr><a:ln w="15875">%s</a:ln></c:spPr><c:trendlineType val="linear"/><c:dispRSqr val="1"/><c:dispEq val="1"/><c:trendlineLbl><c:layout><c:manualLayout><c:x val="0"/><c:y val="%s"/></c:manualLayout></c:layout><c:numFmt formatCode="%s" sourceLinked="0"/></c:trendlineLbl></c:trendline>', .xl_fill(s$colour), format(s$shift %||% 0), s$digits %||% "General"),
      "<c:xVal><c:numRef><c:f>", .xl_esc(s$x), "</c:f></c:numRef></c:xVal><c:yVal><c:numRef><c:f>", .xl_esc(s$y), '</c:f></c:numRef></c:yVal><c:smooth val="0"/></c:ser>') }, ""), collapse = ""),
  '<c:axId val="111"/><c:axId val="222"/></c:scatterChart>', .xl_ax("valAx", 111, 222, "b", xtitle, xlim, extra = '<c:crossBetween val="midCat"/>'), .xl_ax("valAx", 222, 111, "l", ytitle, ylim, fmt = yfmt, extra = '<c:crossBetween val="midCat"/>')), legend)

# Puts a chart on a sheet, its top left corner at (row, col), w by h cm. `xml`: xl_bars() or
# xl_xy(). Charts are kept in `book`, an environment, until xl_save().
xl_chart <- function(wb, book, sheet, xml, row, col, w = 16, h = 8.5) {
  if (is.null(book$dot)) { book$dot <- tempfile(fileext = ".png"); writeBin(as.raw(c(0x89,0x50,0x4e,0x47,0x0d,0x0a,0x1a,0x0a,0,0,0,0x0d,0x49,0x48,0x44,0x52,0,0,0,1,0,0,0,1,8,6,0,0,0,0x1f,0x15,0xc4,0x89,0,0,0,0x0d,0x49,0x44,0x41,0x54,0x78,0x9c,0x63,0xf8,0xff,0xff,0x3f,0,5,0xfe,2,0xfe,0xa7,0x35,0x81,0x84,0,0,0,0,0x49,0x45,0x4e,0x44,0xae,0x42,0x60,0x82)), book$dot) }
  openxlsx::insertImage(wb, sheet, book$dot, width = w, height = h, units = "cm", startRow = row, startCol = col); k <- match(sheet, names(wb)); book$charts[[as.character(k)]] <- c(book$charts[[as.character(k)]], list(xml))
}
# A formula and what it comes to. Text results, "" included, are stored as text; NA as #N/A.
xl_formula <- function(wb, book, sheet, f, value, row, col) {
  openxlsx::writeFormula(wb, sheet, f, startRow = row, startCol = col); k <- as.character(match(sheet, names(wb))); book$values[[k]] <- c(book$values[[k]], stats::setNames(as.list(value), paste0(openxlsx::int2col(col), row + seq_along(f) - 1L)))
}
xl_save <- function(wb, book, file) {
  tmp <- tempfile(fileext = ".xlsx"); openxlsx::saveWorkbook(wb, tmp, overwrite = TRUE); d <- tempfile("xl"); dir.create(d); on.exit(unlink(c(tmp, d, book$dot), recursive = TRUE)); utils::unzip(tmp, exdir = d)
  rd <- function(p) { f <- file.path(d, p); s <- readChar(f, file.size(f), useBytes = TRUE); Encoding(s) <- "UTF-8"; s }
  wr <- function(p, s) { f <- file.path(d, p); dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE); con <- file(f, "wb"); on.exit(close(con)); writeBin(charToRaw(enc2utf8(s)), con) }
  n <- 0L; parts <- character(0); rel <- "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
  for (k in names(book$charts)) {
    p <- sprintf("xl/drawings/drawing%s.xml", k); r <- sprintf("xl/drawings/_rels/drawing%s.xml.rels", k); x <- rd(p); y <- rd(r); L <- book$charts[[k]]; pic <- gregexpr("(?s)<xdr:pic[ >].*?</xdr:pic>", x, perl = TRUE); old <- regmatches(x, pic)[[1]]; stopifnot(length(old) == length(L)); new <- character(length(L))
    for (i in seq_along(L)) { n <- n + 1L; id <- sub('.*r:embed="([^"]+)".*', "\\1", gsub("[\r\n]", " ", old[i])); wr(sprintf("xl/charts/chart%d.xml", n), L[[i]]); parts <- c(parts, sprintf('<Override PartName="/xl/charts/chart%d.xml" ContentType="application/vnd.openxmlformats-officedocument.drawingml.chart+xml"/>', n))
      y <- sub(sprintf('<Relationship Id="%s"[^>]*/>', id), sprintf('<Relationship Id="%s" Type="%s/chart" Target="../charts/chart%d.xml"/>', id, rel, n), y)
      new[i] <- sprintf('<xdr:graphicFrame macro=""><xdr:nvGraphicFramePr><xdr:cNvPr id="%d" name="Chart %d"/><xdr:cNvGraphicFramePr/></xdr:nvGraphicFramePr><xdr:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/></xdr:xfrm><a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/chart"><c:chart xmlns:c="http://schemas.openxmlformats.org/drawingml/2006/chart" xmlns:r="%s" r:id="%s"/></a:graphicData></a:graphic></xdr:graphicFrame>', i + 1L, i, rel, id) }
    regmatches(x, pic) <- list(new); wr(p, x); wr(r, y)
  }
  if (n) { ct <- rd("[Content_Types].xml"); wr("[Content_Types].xml", sub("</Types>", paste0(paste(parts, collapse = ""), "</Types>"), ct, fixed = TRUE)); unlink(file.path(d, "xl/media"), recursive = TRUE) }
  for (k in names(book$values)) {
    p <- sprintf("xl/worksheets/sheet%s.xml", k); x <- rd(p); g <- gregexpr('<c r="[A-Z]+[0-9]+"[^>]*><f>[^<]*</f></c>', x, perl = TRUE); cells <- regmatches(x, g)[[1]]; v <- book$values[[k]][sub('^<c r="([A-Z]+[0-9]+)".*', "\\1", cells)]; num <- vapply(v, is.numeric, TRUE); val <- character(length(v)); val[num] <- vapply(v[num], function(z) if (is.finite(z)) sprintf("%.15g", z) else "#N/A", ""); val[!num] <- .xl_esc(vapply(v[!num], function(z) as.character(z %||% ""), ""))
    type <- ifelse(num & val != "#N/A", "n", ifelse(num, "e", "str")); regmatches(x, g) <- list(paste0(sub("</c>$", "", sub(' t="[a-z]+"', sprintf("\u0001"), cells)), "<v>", val, "</v></c>")); y <- strsplit(x, "\u0001", fixed = TRUE)[[1]]; wr(p, paste0(y, c(sprintf(' t="%s"', type), ""), collapse = ""))
  }
  out <- tempfile(fileext = ".xlsx"); zip::zip(out, list.files(d, recursive = TRUE, all.files = TRUE), root = d, mode = "mirror"); file.copy(out, file, overwrite = TRUE); unlink(out); invisible(file)
}
