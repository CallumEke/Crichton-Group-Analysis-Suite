################################################################################
#  cpm_runs.R  --  What every CPM workspace shares: files, names, peaks, the list
################################################################################
#
#  Files     RotorGene Q CSV exports (raw fluorescence and dF/dT), and plain
#            tables of dF/dT. cpm_read_file()
#  Names     which wells are standards, which protein and what was added.
#            cpm_roles(), cpm_additives()
#  Peaks     cpm_peaks() reads a dF/dT trace the way the RotorGene software does.
#  Store     cpm_store(): the runs and samples a workspace has open, with the
#            buttons that open, close, tick and edit them. Runs you open in one
#            CPM workspace can be passed to another.
#  List      cpm_nav_ui(), cpm_nav_list(): the sample list on the left.
#
#  Used by R/ws_qc.R, R/ws_avg.R, R/ws_deconv.R and R/ws_contour.R.
#
################################################################################

# ---- Small helpers -------------------------------------------------------------------
cpm_squash <- function(s) { s <- trimws(gsub("[[:space:]]+", " ", s)); s[is.na(s)] <- ""; s }
# A long name with its middle left out: the end often says which repeat it is.
cpm_short <- function(s, n) ifelse(nchar(s) <= n, s, paste0(substr(s, 1, ceiling((n - 1) / 2)), "…", substring(s, nchar(s) - floor((n - 1) / 2) + 1)))

# ---- One thing, several spellings --------------------------------------------------------
# "Ligand1_HsUCP1", "Ligand1 HsUCP1" and "ligand-1 hsucp1" are the same sample. Capitals, spaces,
# underscores and hyphens don't count when names are compared; amounts, and the plus and
# minus of "+TOCL" and "-TOCL", do. When a run is opened its names take the spelling
# already in use (cpm_unify), so everything after that can compare them as they are.
cpm_clean <- function(s) cpm_squash(gsub("_", " ", s))
.cpm_signs <- function(s) gsub("(^| )[-–−] ?(?=[^ ])", "\\1\u0002", gsub(" ?\\+ ?", "\u0001", cpm_clean(s)), perl = TRUE)
cpm_key <- function(s) gsub("[ –−-]+", "", gsub("[µμ]", "u", tolower(.cpm_signs(s))))
# A condition's key also ignores the order of what was added and how the amount is written
# (0.1 µM or 100 nM).
cpm_cond_key <- function(cond) vapply(cond, function(x) { a <- cpm_additives(x); if (!nrow(a)) return(cpm_key(x)); paste(sort(paste0(cpm_key(a$name), "@", ifelse(is.finite(a$um), signif(a$um, 4), ""))), collapse = "+") }, "", USE.NAMES = FALSE)
# Finds a name in a cleaned label, however it is spelled. Short names only as whole words:
# not the M of "uM".
.cpm_rx <- function(name, whole = nchar(name) <= 3) {
  ch <- strsplit(gsub("[ –−-]+", "", .cpm_signs(name)), "")[[1]]; if (!length(ch)) return("(?!)")
  rx <- ifelse(ch == "\u0001", " ?\\+ ?", ifelse(ch == "\u0002", "(?:^| )[-–−] ?", ifelse(grepl("[[:punct:]]", ch), paste0("\\", ch), ch))); al <- !ch %in% c("\u0001", "\u0002"); gap <- c(al[-1] & al[-length(al)], FALSE)
  b <- if (whole) c("(?<![A-Za-z0-9])", "(?![A-Za-z0-9])") else c(if (grepl("[0-9]", ch[1])) "(?<![0-9])" else "", if (grepl("[0-9]", ch[length(ch)])) "(?![0-9])" else "")
  if (!al[1]) b[1] <- ""; paste0(b[1], paste0(rx, ifelse(gap, "[ -]?", ""), collapse = ""), b[2])
}
cpm_has <- function(name, labels) grepl(.cpm_rx(name), cpm_clean(labels), ignore.case = TRUE, perl = TRUE)
# Gives a run's names the spelling in use. r: cpm_roles(); S: the samples open already.
cpm_unify <- function(r, S = list()) {
  first <- function(v, known, key) { u <- unique(c(known, v)); u <- u[nzchar(u)]; if (!length(u)) return(v); k <- match(key(v), key(u)); ifelse(is.na(k) | !nzchar(v), v, u[k]) }
  r$prot <- first(r$prot, vapply(S, `[[`, "", "prot"), cpm_key); w <- which(r$role == "sample" & !r$blank); if (!length(w)) return(r)
  old <- unique(vapply(Filter(function(s) s$role == "sample", S), `[[`, "", "cond")); lig <- unique(unlist(lapply(c(old, r$cond[w]), function(x) cpm_additives(x)$name)))
  r$cond[w] <- vapply(r$cond[w], function(x) { for (n in cpm_additives(x)$name) { to <- lig[match(cpm_key(n), cpm_key(lig))]; if (!is.na(to) && to != n) x <- sub(n, to, x, fixed = TRUE) }; x }, "")
  r$cond[w] <- first(r$cond[w], old, cpm_cond_key); r
}

# ---- Reading files -----------------------------------------------------------------
# -> list of runs: list(name, T, Y (dF/dT, readings x samples), Tr, raw (or NULL),
#    th (the run's peak threshold, or NA), labels)
cpm_read_file <- function(path, name) {
  base <- sub("[ _-]*transpose$", "", tools::file_path_sans_ext(name), ignore.case = TRUE)
  top <- gsub("\r", "", readLines(path, n = 400, warn = FALSE))
  if (any(grepl("Melt analysis", top, ignore.case = TRUE)) || any(grepl('^"?ID"?\\s*,', top))) {
    if (!ensure_helper_loaded("tm_analysis_functions.R", "read_rotorgene_csv_full")) stop("The RotorGene reader is missing from inst/analytics.")
    d <- NULL; utils::capture.output(d <- suppressWarnings(read_rotorgene_csv_full(path)))
    raw <- if (length(d$raw_temperature) && ncol(d$raw_data) == ncol(d$data)) unname(d$raw_data) else NULL
    Y <- unname(d$data)
    # Some exports hold -dF/dT. The raw fluorescence says which way up it is.
    if (!is.null(raw) && nrow(raw) == nrow(Y) + 1) {
      up <- sum(diff(raw) * Y, na.rm = TRUE); if (is.finite(up) && up < 0) Y <- -Y
    }
    h <- grep('"?Threshold"?\\s*$', top)[1]
    th <- if (is.na(h)) NA_real_ else suppressWarnings(as.numeric(gsub('"', "", sub(".*,", "", top[h + 1]))))
    return(list(list(name = base, T = as.numeric(d$temperature), Y = Y, Tr = as.numeric(d$raw_temperature), raw = raw, th = th, labels = cpm_squash(d$sample_names))))
  }
  x <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  if (ncol(x) < 2 || nrow(x) < 12) stop("Not a RotorGene export or a table of dF/dT.")
  T <- suppressWarnings(as.numeric(x[[1]])); ok <- is.finite(T)
  Y <- suppressWarnings(vapply(x[-1], as.numeric, numeric(nrow(x))))
  if (sum(ok) < 12 || !any(is.finite(Y))) stop("The first column isn't temperature, or there are no dF/dT values.")
  lab <- cpm_squash(names(x)[-1]); rep <- stats::ave(seq_along(lab), lab, FUN = seq_along)
  lapply(sort(unique(rep)), function(r) list(name = if (max(rep) > 1) sprintf("%s · repeat %d", base, r) else base,
    T = T[ok], Y = unname(Y[ok, rep == r, drop = FALSE]), Tr = NULL, raw = NULL, th = NA_real_, labels = lab[rep == r]))
}

# ---- What each sample is, from its name ----------------------------------------------
.CPM_STD <- "(standard|\\bstd\\b|\\bapo\\b|\\bcontrol\\b|\\bctrl\\b|protein only|no ligand|[-–−] ?(GDP|GTP|GMP|ADP|ATP|AMP|ligand|nucleotide)\\b)"
# Additions that belong to the protein itself, not a ligand.
.CPM_PREP <- "^([0-9.]+ ?[%a-zµ]* ?)?(TOCL|CL|cardiolipin|L?MNG|DDM|GDN|lipid)"
cpm_is_std <- function(n) {
  vapply(cpm_clean(n), function(s) {
    if (!grepl(.CPM_STD, s, ignore.case = TRUE, perl = TRUE)) return(FALSE)
    add <- trimws(strsplit(s, "+", fixed = TRUE)[[1]][-1])
    all(grepl(.CPM_PREP, add, ignore.case = TRUE))
  }, TRUE, USE.NAMES = FALSE)
}
cpm_protein <- function(std) {
  p <- cpm_squash(gsub(.CPM_STD, " ", std, ignore.case = TRUE, perl = TRUE)); p <- gsub("^[+_ -]+|[+_ -]+$", "", p)
  ifelse(nzchar(p), p, "Protein")
}
# The condition, always written one way: "HsUCP1 + 1mM GDP" -> "+ 1 mM GDP",
# "+OA 50uM" -> "+ 50 µM OA".
cpm_condition <- function(n, protein) {
  s <- cpm_clean(n); if (nchar(protein) > 3) s <- gsub(.cpm_rx(protein), " ", s, ignore.case = TRUE, perl = TRUE)
  for (w in strsplit(protein, " ")[[1]]) if (nzchar(w)) s <- gsub(.cpm_rx(w, TRUE), " ", s, ignore.case = TRUE, perl = TRUE)
  p <- vapply(strsplit(cpm_squash(s), "+", fixed = TRUE)[[1]], function(x) {
    x <- gsub("([0-9.]+) ?([munpµμ])[Mm]\\b", "\\1 \\2M", x, perl = TRUE); x <- gsub(" [uμ]M", " µM", x)
    cpm_squash(sub("^([^0-9]+) ([0-9.]+ [mnµp]M)$", "\\2 \\1", cpm_squash(x)))
  }, "", USE.NAMES = FALSE)
  p <- p[nzchar(p) & !grepl("^[-_. ]+$", p)]
  if (length(p)) paste("+", paste(p, collapse = " + ")) else n
}
cpm_is_blank <- function(labels) !nzchar(labels) | grepl("^(blank|buffer|water|empty|ntc|no protein)\\b", labels, ignore.case = TRUE)
# Roles for one run: role, protein and condition for every sample.
cpm_roles <- function(labels) {
  labels <- cpm_clean(labels); low <- tolower(labels); n <- length(labels); blank <- cpm_is_blank(labels)
  std <- cpm_is_std(labels) & !blank
  if (!any(std) && any(!blank)) {      # no name says "standard": the one other names build on, else the first
    i <- which(!blank); k <- vapply(i, function(j) sum(startsWith(low[setdiff(i, j)], low[j])), 0L)
    std[i[if (max(k) > 0) which.max(k) else 1L]] <- TRUE
  }
  w <- which(std); prot <- rep("", n); if (length(w)) { p <- cpm_protein(labels[w]); prot[w] <- p[match(cpm_key(p), cpm_key(p))] }
  for (j in which(!std)) if (length(w)) {
    named <- w[vapply(w, function(k) prot[k] != "Protein" && cpm_has(prot[k], labels[j]), TRUE)]
    if (length(named)) { b <- named[nchar(prot[named]) == max(nchar(prot[named]))]; prot[j] <- prot[b[which.min(abs(b - j))]] }
    else { before <- w[w < j]; prot[j] <- prot[if (length(before)) max(before) else min(w)] }
  }
  cond <- vapply(seq_len(n), function(j) if (std[j]) "Standard" else cpm_condition(labels[j], prot[j]), "")
  # A sample that leaves out the protein when the others name it is ligand on its own. Not
  # "AT +WRK" beside "WT +GDP": that is a protein's name mistyped.
  smp <- which(!std & !blank); has <- vapply(smp, function(j) cpm_has(prot[j], labels[j]), TRUE)
  lig <- rep(FALSE, n); if (length(smp) > 2 && mean(has) >= 0.5) lig[smp[!has & (!grepl("+", labels[smp], fixed = TRUE) | grepl("^[^+]*[0-9.] ?[munpµμ]?[Mm]\\b", labels[smp], perl = TRUE))]] <- TRUE
  data.frame(role = ifelse(std, "std", ifelse(lig, "lig", "sample")), prot = prot, cond = ifelse(lig, labels, cond),
             blank = blank, stringsAsFactors = FALSE)
}
# ---- Runs of the ligand on its own ---------------------------------------------------
# A nanobody is often melted in a run of its own, where no well has the protein.
.CPM_PROT <- "(UCP|\\b(ANT|AAC|SLC)[0-9]|protein|carrier)"
.cpm_names_protein <- function(labels, prots = character(0)) grepl(.CPM_PROT, cpm_clean(labels), ignore.case = TRUE, perl = TRUE) |
  vapply(labels, function(s) any(vapply(prots[nchar(prots) > 1], cpm_has, TRUE, labels = s)), TRUE, USE.NAMES = FALSE)
# Is a name only a ligand and its amount: "10uM Ligand", "0.1 uM Ligand2 + 12MNG"?
cpm_is_lig <- function(labels, prots = character(0)) !.cpm_names_protein(labels, prots) & vapply(cpm_clean(labels), function(s) {
  p <- cpm_squash(strsplit(s, "+", fixed = TRUE)[[1]]); p <- p[nzchar(p)]
  length(p) > 0 && !grepl(.CPM_STD, s, ignore.case = TRUE, perl = TRUE) && grepl("[0-9.]+ ?[munpµμ]?[Mm]\\b", p[1], perl = TRUE) && all(grepl(.CPM_PREP, p[-1], ignore.case = TRUE))
}, TRUE, USE.NAMES = FALSE)
cpm_only_lig <- function(labels, prots = character(0)) { b <- cpm_is_blank(labels); any(!b) && all(cpm_is_lig(labels[!b], prots)) }
# Roles for a file opened as the ligand alone. `use` is FALSE for wells that have the
# protein as well. NULL if all of them do.
cpm_lig_roles <- function(labels, prots = character(0)) {
  b <- cpm_is_blank(labels); lig <- cpm_is_lig(labels, prots) & !b
  if (!any(lig)) lig <- !b & !.cpm_names_protein(labels, prots) & !grepl("\\b(standard|std|apo)\\b", cpm_clean(labels), ignore.case = TRUE)     # "Ligand", with no amount
  if (!any(lig)) return(NULL)
  r <- cpm_roles(ifelse(lig, "", labels)); r$role[lig] <- "lig"; r$prot[lig] <- ""; r$cond[lig] <- labels[lig]; r$blank <- b; r$use <- lig; r
}

# The ligand's name without its concentration: "+ 10 µM Ligand" -> "Ligand".
cpm_ligand <- function(s) cpm_squash(gsub("[0-9.]+ ?[munpµμ][Mm]\\b|\\+", " ", s, perl = TRUE))

# What was added, piece by piece: "+ 0.1 µM Ligand + 1 mM GDP" -> name and
# concentration in µM (NA when the name gives none).
cpm_additives <- function(cond) {
  cond <- cpm_clean(cond); p <- cpm_squash(strsplit(sub("^\\+", "", cond), "+", fixed = TRUE)[[1]]); p <- p[nzchar(p)]; none <- data.frame(name = character(0), um = numeric(0))
  if (!length(p) || identical(cond, "Standard")) return(none)
  rx <- "([0-9.]+) ?([munpµμ]?)[Mm]\\b"
  q <- do.call(rbind, lapply(p, function(x) {
    m <- regmatches(x, regexec(rx, x, perl = TRUE))[[1]]
    um <- if (length(m)) suppressWarnings(as.numeric(m[2])) * switch(sub("[µμ]", "u", m[3]), m = 1e3, u = 1, n = 1e-3, p = 1e-6, 1e6) else NA_real_
    data.frame(name = cpm_squash(sub(rx, " ", x, perl = TRUE)), um = um, stringsAsFactors = FALSE)
  }))
  # "OA + 150 µM": the amount was typed as a piece of its own.
  i <- which(!nzchar(q$name) & is.finite(q$um)); for (j in i) if (j > 1 && !is.finite(q$um[j - 1])) q$um[j - 1] <- q$um[j]
  q[nzchar(q$name), , drop = FALSE]
}

# ---- Peaks, as the RotorGene software finds them -------------------------------------------
# The software draws a natural cubic spline through the dF/dT readings, looks at it
# every 0.25 °C, and reports every top that is above the run's threshold. Checked on
# 3 Dec 2026 against the software's own results tables: all peaks the same in 1,230
# of 1,233 wells (the other three were saturated or blank). It shows one decimal, so
# 64.75 may read 64.7 or 64.8 there.
#
# The software doesn't say which of several peaks matters. `out` is how far each one
# stands out: its height above the higher of the two valleys beside it. The main peak
# is the one that stands out most. That is the tallest one in a normal trace, but not
# a small bump on a signal that climbs at the hot end.
cpm_peaks <- function(T, y, th = -Inf, lo = -Inf, hi = Inf) {
  ok <- is.finite(T) & is.finite(y); T <- T[ok]; y <- y[ok]
  if (length(T) < 4) return(data.frame(T = numeric(0), h = numeric(0), out = numeric(0), above = logical(0)))
  g <- seq(T[1], T[length(T)], by = 0.25); s <- stats::splinefun(T, y, method = "natural")(g); i <- which(diff(sign(diff(s))) < 0) + 1L
  n <- length(s)
  out <- vapply(i, function(k) {
    l <- which(s[seq_len(k - 1L)] > s[k]); l <- if (length(l)) max(l) else 1L; e <- which(s[(k + 1L):n] > s[k]); e <- if (length(e)) k + min(e) else n
    s[k] - max(min(s[l:k]), min(s[k:e]))
  }, 0)
  p <- data.frame(T = g[i], h = s[i], out = out, above = s[i] > th); p[p$T >= lo & p$T <= hi, , drop = FALSE]
}
# The main peak of cpm_peaks(): its Tm, and whether it is below the threshold.
cpm_main_peak <- function(p) {
  a <- p[p$above, , drop = FALSE]; b <- if (nrow(a)) a else p
  list(tm = if (nrow(b)) b$T[which.max(b$out)] else NA_real_, below = !nrow(a) && nrow(p) > 0)
}
# A run's threshold: the one in the file, or a fifth of its tallest dF/dT (where the
# lab's runs usually have it) for tables that don't give one.
cpm_threshold <- function(run, cols = seq_len(ncol(run$Y))) {
  if (isTRUE(is.finite(run$th))) return(run$th)
  k <- run$T >= 40 & run$T <= 80; if (!any(k) || !length(cols)) return(0)
  0.2 * max(run$Y[k, cols], na.rm = TRUE)
}


# ==== The runs a workspace has open ===============================================
# label     the workspace's name, shown to the others
# example   function() -> list(path, name) pairs to open as the example
# extra     further fields for every sample, e.g. list(n = "auto")
# check     function(run) -> a message if this workspace can't use the run
# opened    function(replaced_example) called after your own files are opened
# share     the app's registry of open runs (reactiveValues), or NULL
# ligands   TRUE if it can also open runs of the ligand on its own (input$lig_file)
cpm_store <- function(input, session, key, label, example, extra = list(), check = function(run) NULL, opened = function(replaced) NULL, share = NULL, ligands = FALSE) {
  runs <- shiny::reactiveVal(list())     # id -> list(id, name, file, example, lig (the ligand on its own), g, T, Y, Tr, raw, th)
  smp  <- shiny::reactiveVal(list())     # id -> list(id, run, col, name, role, prot, cond, on, flag, ...extra)
  sel  <- shiny::reactiveVal(NULL)
  lig_new <- shiny::reactiveVal(NULL)    # the ids of the ligand-only runs opened last
  made <- 0L                             # runs opened so far; ids are never reused
  is_example <- function() any(vapply(runs(), function(r) isTRUE(r$example), TRUE))

  flag_of <- function(y, raw, label, blank) {
    if (any(!is.finite(y))) "Readings missing"
    else if (!is.null(raw) && sum(raw > 99.9, na.rm = TRUE) > 1) "Detector at its ceiling"
    else if (nzchar(label) && blank) "Blank"
    else if ((!is.null(raw) && diff(range(raw, na.rm = TRUE)) < 1.5) || max(y) - stats::median(y) < 0.05) "No signal" else ""
  }
  proteins <- function() unique(vapply(Filter(function(s) s$role == "std", smp()), `[[`, "", "prot"))
  # Add runs (as cpm_read_file gives them). Returns the sample to show, or NULL.
  put <- function(rs, file, is_ex = FALSE, as_lig = FALSE) {
    R <- runs(); S <- smp(); first <- any_on <- NULL; known <- proteins()
    for (r in rs) {
      msg <- check(r); if (!is.null(msg)) { shiny::showNotification(paste0(r$name, ": ", msg), type = "error", duration = 10); next }
      lg <- as_lig || (ligands && cpm_only_lig(r$labels, known)); roles <- if (lg) cpm_lig_roles(r$labels, known) else cpm_roles(r$labels)
      if (is.null(roles)) { shiny::showNotification(paste0(r$name, ": every sample in it has the protein, so none is the ligand on its own. Use Open… for it."), type = "error", duration = 10); next }
      roles <- cpm_unify(roles, S); made <<- made + 1L; id <- paste0("r", made)
      R[[id]] <- c(list(id = id, file = file, example = is_ex, lig = lg, g = tryCatch(melt_grid(r$T), error = function(e) NULL)), r[c("name", "T", "Y", "Tr", "raw", "th")])
      for (j in seq_along(r$labels)) {
        flag <- flag_of(r$Y[, j], if (!is.null(r$raw)) r$raw[, j], r$labels[j], roles$blank[j])
        if (!nzchar(r$labels[j]) && nzchar(flag)) next                         # an unused position
        sid <- sprintf("%ss%d", id, j)
        S[[sid]] <- c(list(id = sid, run = id, col = j, name = if (nzchar(r$labels[j])) r$labels[j] else sprintf("Sample %d", j),
                           role = roles$role[j], prot = roles$prot[j], cond = roles$cond[j], on = !nzchar(flag) && (!lg || roles$use[j]), flag = flag), extra)
        if (S[[sid]]$on) { if (is.null(any_on)) any_on <- sid; if (is.null(first) && roles$role[j] == "sample") first <- sid }
      }
    }
    runs(R); smp(S); first %||% any_on
  }
  read_file <- function(path, name) {
    rs <- tryCatch(cpm_read_file(path, name), error = function(e) e)
    if (inherits(rs, "error")) {
      shiny::showNotification(paste0("Couldn't open ", name, ": ", conditionMessage(rs)), type = "error", duration = 10); return(NULL)
    }
    rs
  }
  add_file <- function(path, name, is_ex = FALSE) { rs <- read_file(path, name); if (!is.null(rs)) put(rs, name, is_ex) }
  reset <- function() { runs(list()); smp(list()); sel(NULL) }
  drop_example <- function() { R <- Filter(function(r) !isTRUE(r$example), runs()); runs(R); smp(Filter(function(s) s$run %in% names(R), smp())); sel(NULL) }
  load_example <- function() {
    ex <- example()
    if (!length(ex)) { shiny::showNotification("The example file is missing from inst/examples.", type = "error"); return(invisible()) }
    reset(); first <- NULL; for (e in ex) { f <- add_file(e$path, e$name, TRUE); if (is.null(first)) first <- f }
    if (!is.null(first)) sel(first)
    invisible()
  }

  shiny::observeEvent(input$file, {
    q <- input$file; rs <- lapply(seq_len(nrow(q)), function(i) read_file(q$datapath[i], q$name[i])); all_r <- do.call(c, rs); had <- names(runs())
    only <- ligands && length(all_r) > 0 && all(vapply(all_r, function(r) cpm_only_lig(r$labels, proteins()), TRUE))     # nothing but ligand: it joins the titration that is open
    was <- is_example() && !only; if (was) drop_example()                       # your own runs replace the example
    first <- NULL; for (i in seq_along(rs)) if (!is.null(rs[[i]])) { f <- put(rs[[i]], q$name[i]); if (is.null(first)) first <- f }
    if (!is.null(first) && (!only || is.null(sel()))) sel(first)
    if (!only) opened(was)
    new_ligands(had)
  }, ignoreInit = TRUE)
  new_ligands <- function(had) { l <- names(Filter(function(r) isTRUE(r$lig), runs()[setdiff(names(runs()), had)])); if (length(l)) lig_new(l) }
  if (ligands) shiny::observeEvent(input$lig_file, {
    q <- input$lig_file; had <- names(runs()); first <- NULL
    for (i in seq_len(nrow(q))) { rs <- read_file(q$datapath[i], q$name[i]); if (!is.null(rs)) { f <- put(rs, q$name[i], as_lig = TRUE); if (is.null(first)) first <- f } }
    if (!is.null(first) && is.null(sel())) sel(first)
    new_ligands(had)
  }, ignoreInit = TRUE)
  shiny::observeEvent(input$load_example, load_example(), ignoreInit = TRUE)
  shiny::observeEvent(input$close_all, reset(), ignoreInit = TRUE)
  shiny::observeEvent(input$close_run, {
    r <- runs(); r[[input$close_run]] <- NULL; s <- Filter(function(x) x$run != input$close_run, smp()); runs(r); smp(s)
    if (!(sel() %||% "") %in% names(s)) { n <- names(Filter(function(x) x$on, s)); sel(if (length(n)) n[1]) }
  }, ignoreInit = TRUE)
  shiny::observeEvent(input$pick, if (input$pick %in% names(smp())) sel(input$pick))
  shiny::observeEvent(input$tick, {
    s <- smp(); e <- input$tick
    if (!is.null(s[[e$id]])) { s[[e$id]]$on <- isTRUE(e$on); smp(s) }
  })

  # Runs opened here are offered to the other CPM workspaces, and theirs here.
  if (!is.null(share)) {
    shiny::observe({ share[[key]] <- if (length(runs()) && !is_example()) list(label = label, runs = runs(), smp = smp()) })
    shiny::observeEvent(input$take, {
      o <- share[[input$take]]; if (is.null(o)) return(); was <- is_example(); reset(); R <- list(); S <- list(); first <- NULL
      for (r in o$runs) {
        msg <- check(r); if (!is.null(msg)) { shiny::showNotification(paste0(r$name, ": ", msg), type = "error", duration = 10); next }
        made <<- made + 1L; id <- paste0("r", made); old <- r$id; r$id <- id; R[[id]] <- r
        for (s in Filter(function(x) x$run == old, o$smp)) {
          s <- c(s[c("id", "run", "col", "name", "role", "prot", "cond", "on", "flag")], extra); s$id <- sprintf("%ss%d", id, s$col); s$run <- id; S[[s$id]] <- s
          if (is.null(first) && s$on && s$role == "sample") first <- s$id
        }
      }
      runs(R); smp(S); if (is.null(first)) first <- names(Filter(function(x) x$on, S))[1]
      if (length(first) && !is.na(first)) sel(first)
      opened(was)
    }, ignoreInit = TRUE)
  }

  # Edits every workspace has. `more(x, field, value)` handles a workspace's own
  # fields: it returns the sample, or NULL to ignore the edit.
  edits <- function(more = function(x, field, v) NULL) shiny::observeEvent(input$edit, {
    e <- input$edit; s <- smp(); x <- s[[e$id]]; if (is.null(x)) return()
    v <- trimws(as.character(e$v %||% ""))
    if (e$field %in% c("name", "role", "prot", "cond")) {
      if (!nzchar(v)) return()
      if (e$field == "prot" && x$role == "std") for (i in names(s)) if (s[[i]]$run == x$run && s[[i]]$prot == x$prot) s[[i]]$prot <- v    # its samples keep their standard
      x[[e$field]] <- v
      if (e$field == "cond") { if ("lig" %in% names(x)) x$lig <- NA_character_; if ("um" %in% names(x)) x$um <- NA_real_ }       # a ligand or amount typed before no longer counts
      if (e$field == "role") x$cond <- if (v == "std") "Standard" else if (v == "lig") x$name
        else if (x$cond %in% c("Standard", x$name)) cpm_condition(x$name, x$prot) else x$cond
      if (e$field %in% c("prot", "cond")) { key <- if (e$field == "prot") cpm_key else cpm_cond_key; for (i in names(s)) if (s[[i]]$role != "lig" && (e$field == "prot" || s[[i]]$role == "sample") && key(s[[i]][[e$field]]) == key(v)) s[[i]][[e$field]] <- v }     # one spelling of it everywhere
    } else { x <- more(x, e$field, v); if (is.null(x)) return() }
    s[[e$id]] <- x; smp(s)
  })

  list(runs = runs, smp = smp, sel = sel, reset = reset, load_example = load_example, edits = edits, is_example = is_example, lig_new = lig_new,
       active = shiny::reactive(Filter(function(s) isTRUE(s$on), smp())),
       others = shiny::reactive(if (is.null(share)) list() else { o <- shiny::reactiveValuesToList(share); Filter(Negate(is.null), o[setdiff(names(o), key)]) }))
}

# ---- The sample list -------------------------------------------------------------------
# add: a further button under Open…
cpm_nav_ui <- function(ns, note, add = NULL) shiny::tagList(
  shiny::div(style = "display:none", shiny::actionButton(ns("clear"), "Reset")),
  shiny::div(class = "nv-head", shiny::span("Runs"), shiny::span(shiny::textOutput(ns("n_runs"), inline = TRUE))),
  shiny::uiOutput(ns("sample_list")),
  shiny::div(class = "nv-open",
    shiny::fileInput(ns("file"), NULL, accept = ".csv", multiple = TRUE, buttonLabel = "Open…", placeholder = "RotorGene CSV")), add,
  shiny::div(class = "nv-links",
    shiny::tags$a(onclick = .js_event(ns("load_example"), "Math.random()"), "Load example"),
    shiny::tags$a(onclick = .js_event(ns("close_all"), "Math.random()"), "Close all")),
  shiny::uiOutput(ns("other_runs")),
  shiny::div(class = "nv-note", note))

# tag(sample) -> the grey text on the right; colour(sample) -> a colour, or NULL.
cpm_nav_list <- function(ns, runs, smp, sel, tag, colour = NULL) {
  if (!length(runs)) return(shiny::div(class = "nv-note", "No runs open."))
  shiny::tagList(lapply(unname(runs), function(r) shiny::tagList(
    shiny::div(class = "nv-run", title = r$name, shiny::span(class = "nm", cpm_short(r$name, if (isTRUE(r$example)) 16 else if (isTRUE(r$lig)) 19 else 27)),
      if (isTRUE(r$example)) shiny::span(class = "tag-example", "EXAMPLE") else if (isTRUE(r$lig)) shiny::span(class = "tag-example lig", title = "The ligand on its own", "LIGAND"),
      shiny::tags$button(type = "button", class = "nv-x", `aria-label` = paste("Close", r$name),
                         onclick = .js_event(ns("close_run"), sprintf("'%s'", r$id)), "×")),
    lapply(unname(Filter(function(s) s$run == r$id, smp)), function(s) shiny::div(
      class = paste("nv-row member", if (identical(s$id, sel)) "sel", if (!s$on) "na"), title = s$name, style = "cursor:pointer",
      onclick = .js_event(ns("pick"), sprintf("'%s'", s$id)),
      shiny::tags$input(type = "checkbox", checked = if (s$on) NA else NULL, `aria-label` = paste("Use", s$name),
                        onclick = "event.stopPropagation()", onchange = .js_event(ns("tick"), sprintf("{id:'%s', on:this.checked}", s$id))),
      if (!is.null(colour)) shiny::span(class = "sw", style = sprintf("background:%s", if (s$on) colour(s) else "transparent")),
      shiny::span(class = "nm", s$name), shiny::span(class = "mt", if (!s$on) cpm_flag_word(s) else tag(s))))
  )))
}
cpm_flag_word <- function(s) if (s$flag == "Detector at its ceiling") "ceiling" else if (nzchar(s$flag)) tolower(s$flag) else "off"

# "Use the runs from QC compare (3)", for each other CPM workspace with runs open.
cpm_other_runs <- function(ns, others) if (length(others)) shiny::div(class = "nv-links other", lapply(names(others), function(k)
  shiny::tags$a(onclick = .js_event(ns("take"), sprintf("'%s'", k)), sprintf("Use the %d run%s open in %s", length(others[[k]]$runs), if (length(others[[k]]$runs) == 1) "" else "s", others[[k]]$label))))

# ---- Property fields for one sample ---------------------------------------------------------
cpm_send <- function(ns, id, field) .js_event(ns("edit"), sprintf("{id:'%s', field:'%s', v:this.value}", id, field))
cpm_box <- function(ns, s, field, label, v = s[[field]], ...) shiny::tags$input(type = "text", value = v, `aria-label` = label, style = "width:150px", onchange = cpm_send(ns, s$id, field), ...)
# ch: labels -> values
cpm_pick <- function(ns, s, field, label, ch, v = s[[field]]) shiny::tags$select(class = "form-select", `aria-label` = label, style = "width:150px", onchange = cpm_send(ns, s$id, field),
  lapply(names(ch), function(k) shiny::tags$option(value = ch[[k]], selected = if (identical(as.character(ch[[k]]), as.character(v))) NA else NULL, k)))
CPM_ROLES <- list("Protein + ligand" = "sample", "Standard" = "std", "Ligand only" = "lig")
# A shift with its sign: "+8.2", and "0.0" rather than "+0.0".
cpm_sign <- function(v) ifelse(is.finite(v), ifelse(abs(v) < 0.05, "0.0", sprintf("%+.1f", v)), "—")
cpm_protein_field <- function(ns, s) shiny::tagList(pp_fld("Protein", cpm_box(ns, s, "prot", "Protein")),
  if (s$role == "std") shiny::div(class = "hint", "Renaming it here renames it for the whole run."))
cpm_flag_note <- function(s) if (nzchar(s$flag)) shiny::div(class = "hint note-w", if (s$flag == "Detector at its ceiling")
  "The signal reached the detector's ceiling, which cuts the melt off. You can tick it anyway, but don't rely on the result." else paste0(s$flag, "."))

# Which peak a sample's Tm comes from: the automatic one, another one, or a typed Tm.
# p: cpm_peaks(); auto: the automatic Tm; pick: NA or the chosen Tm.
cpm_peak_field <- function(ns, s, p, auto, pick, auto_label) {
  p <- p[order(-p$h), , drop = FALSE]; p <- p[p$above | p$T == auto, , drop = FALSE]; tm <- p$T[is.na(auto) | abs(p$T - auto) > 0.01]
  typed <- is.finite(pick) && !any(abs(p$T - pick) < 0.01)
  ch <- c(stats::setNames(list(""), if (is.finite(auto)) sprintf("%s (%.1f)", auto_label, auto) else "None found"), stats::setNames(as.list(sprintf("%.2f", tm)), sprintf("%.1f °C", tm)),
          if (typed) stats::setNames(list(sprintf("%.2f", pick)), sprintf("%.1f °C, typed", pick)))
  shiny::tagList(
    pp_fld("Peak used", cpm_pick(ns, s, "tm", "Peak used for the Tm", ch, if (is.finite(pick)) sprintf("%.2f", pick) else "")),
    pp_fld("Or type a Tm (°C)", shiny::tags$input(type = "number", step = "0.1", class = "num", value = if (typed) pick else NULL, placeholder = "auto",
      `aria-label` = "Typed Tm", onchange = cpm_send(ns, s$id, "tm"))))
}

cpm_example_path <- function(file) {
  base <- if (exists("app_dir", envir = globalenv())) get("app_dir", envir = globalenv()) else getwd()
  p <- file.path(unique(c(base, getwd())), "inst", "examples", file); p <- p[file.exists(p)][1]; if (is.na(p)) NULL else p
}
# A row of buttons, one pressed; sets input `id` (the other workspaces' switches look the same).
cpm_switch <- function(ns, id, choices, label) shiny::div(class = "method-sw", id = ns(paste0(id, "_sw")), role = "group", `aria-label` = label,
  lapply(seq_along(choices), function(i) shiny::tags$button(type = "button", `aria-pressed` = if (i == 1) "true" else "false",
    onclick = sprintf(paste0("var b=this;b.parentNode.querySelectorAll('button').forEach(function(x){x.setAttribute('aria-pressed',x===b)});",
                             "Shiny.setInputValue('%s','%s')"), ns(id), choices[[i]]), names(choices)[i])))
cpm_num <- function(v) { v <- suppressWarnings(as.numeric(v)); if (length(v) == 1 && is.finite(v)) v else NA_real_ }
# How the CPM tables look.
cpm_table_theme <- function() reactable::reactableTheme(color = "var(--cg-ink)", backgroundColor = "var(--cg-surface)", borderColor = "var(--cg-line)", highlightColor = "var(--cg-sel)",
  cellPadding = "5px 8px", headerStyle = list(background = "var(--cg-surface)", color = "var(--cg-ink-3)", fontWeight = 500, fontSize = "11px"))
cpm_tsv <- function(d) { d[] <- lapply(d, function(v) { v <- as.character(v); v[is.na(v)] <- ""; v }); paste(c(paste(gsub("_", " ", names(d)), collapse = "\t"), do.call(paste, c(unname(as.list(d)), sep = "\t"))), collapse = "\n") }
