#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 03_d1_check.R -- E2, part two, step three: MEASURE C1b on the D1 null and
#                  decide gate D1.
#
#   Rscript 03_d1_check.R [--runs runs] [--domain communication]
#
# ⚠️ DATA-PROTECTION CONTRACT (RULE 1). Aggregates only. The imputed-data
# comparison below reads participant-level files but reports COUNTS of
# differing cells, never a value. Do not make it print one.
#
# WHAT IS BEING DECIDED. Gate D1 (S1 `s1:dnq`, as re-based by `s1:degenerate`)
# requires C1b = B - B0 to be EXACTLY 0 where there is no detected-not-
# quantified information. 02_d1_data.R established that the two arms' input
# datasets are identical in every column, so C1b is 0 by construction at the
# data level. This script asks the only remaining question: does the PIPELINE
# manufacture a C1b that the data do not contain?
#
# THE GATE IS CHECKED AT THREE DEPTHS, because a failure at each means a
# different thing and a single end-to-end number would not say which:
#
#   1. IMPUTATION  -- the m imputed datasets, compared cell by cell. A
#                     difference here means the imputation consumed something
#                     other than the exposure bounds, or its seeding is not
#                     reproducible.
#   2. MODEL DATA  -- the post-MID analysis frames. A difference here with
#                     identical imputations means MID itself is not a function
#                     of the data alone.
#   3. DRAWS       -- the per-imputation posterior draws, as exact doubles.
#                     This is C1b. A difference here with identical model data
#                     means the sampler is not reproducible at a fixed seed,
#                     which is a DIFFERENT finding from an arm leak and must
#                     not be reported as one.
#
# ⚠️ WHAT A FAILURE AT DEPTH 3 WOULD AND WOULD NOT MEAN. Because the two arms
# see byte-identical data, this run cannot distinguish "the arms leak into each
# other" from "the pipeline is not bitwise reproducible". It does not need to:
# either one invalidates a C1b measured by differencing independent runs, which
# is exactly what F3 intends to do, and either one must be understood before
# F3's numbers mean anything. Depths 1 and 2 localise it.
#
# Exits non-zero if the gate fails (S1 rule 7: D1 is a halting gate).
#
# Written 2026-12-18 (to-do E2, part two).
# ---------------------------------------------------------------------------

args   <- commandArgs(trailingOnly = TRUE)
opt    <- function(f, d) { i <- which(args == f); if (length(i)) args[[i[[1]] + 1L]] else d }
runs   <- opt("--runs", "runs")
domain <- opt("--domain", "communication")

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
rd   <- if (startsWith(runs, "/")) runs else file.path(here, runs)

ARMS <- c("B0", "B")
fmt  <- function(x) formatC(x, big.mark = ",", format = "d")
rule <- function(ch = "-") cat(strrep(ch, 78), "\n")

# Most recent real run per arm (pilots are excluded by the "run_" prefix).
latest <- function(arm) {
  hits <- sort(list.files(rd, pattern = paste0("^run_", arm, "_", domain, "_"),
                          full.names = TRUE), decreasing = TRUE)
  if (!length(hits)) stop("no run found for arm ", arm, " x ", domain, " under ", rd)
  file.path(hits[[1]], "project")
}
proj <- vapply(ARMS, latest, "")

cat("\nE2 part two -- GATE D1. Measuring C1b where it must be exactly zero.\n")
rule("=")
for (a in ARMS) cat(sprintf("  arm %-3s %s\n", a, basename(dirname(proj[[a]]))))
rule()

fails <- 0L
chk <- function(ok, msg) {
  if (!ok) { fails <<- fails + 1L; cat("  FAIL  ", msg, "\n") } else cat("  ok    ", msg, "\n")
  invisible(ok)
}

# Count differing cells between two data frames without ever showing one.
cell_diffs <- function(x, y) {
  if (!identical(names(x), names(y)) || nrow(x) != nrow(y)) return(NA_integer_)
  sum(vapply(names(x), function(n) {
    a <- x[[n]]; b <- y[[n]]
    if (is.factor(a) || is.factor(b)) { a <- as.character(a); b <- as.character(b) }
    sum(is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b))
  }, integer(1)))
}

## --- depth 1: the imputed datasets ------------------------------------------
cat("\nDEPTH 1 -- the imputed datasets, cell by cell\n")
rule()
imp_dirs <- file.path(proj, "objects", "imputed_data")
if (all(dir.exists(imp_dirs))) {
  f0 <- sort(list.files(imp_dirs[[1]], pattern = "\\.rds$", full.names = TRUE))
  f1 <- sort(list.files(imp_dirs[[2]], pattern = "\\.rds$", full.names = TRUE))
  chk(length(f0) == length(f1) && length(f0) > 0L,
      sprintf("same number of imputations (%d v %d)", length(f0), length(f1)))
  n <- min(length(f0), length(f1))
  tot <- 0L; bad <- integer(0)
  for (i in seq_len(n)) {
    d <- cell_diffs(as.data.frame(readRDS(f0[[i]])), as.data.frame(readRDS(f1[[i]])))
    if (is.na(d) || d > 0L) bad <- c(bad, i)
    tot <- tot + (if (is.na(d)) 0L else d)
  }
  chk(length(bad) == 0L,
      sprintf("all %d imputed datasets identical (%s differing cells in %d dataset(s))",
              n, fmt(tot), length(bad)))
} else {
  chk(FALSE, "imputed_data/ present in both runs")
}

## --- depth 2: the post-MID model data ---------------------------------------
cat("\nDEPTH 2 -- the post-MID analysis frames\n")
rule()
md_dirs <- file.path(proj, "objects", "model_data")
if (all(dir.exists(md_dirs))) {
  g0 <- sort(list.files(md_dirs[[1]], pattern = "\\.rds$", full.names = TRUE))
  g1 <- sort(list.files(md_dirs[[2]], pattern = "\\.rds$", full.names = TRUE))
  chk(length(g0) == length(g1) && length(g0) > 0L,
      sprintf("same number of analysis frames (%d v %d)", length(g0), length(g1)))
  n <- min(length(g0), length(g1)); tot <- 0L; bad <- integer(0); nrows <- integer(0)
  for (i in seq_len(n)) {
    a <- as.data.frame(readRDS(g0[[i]])); b <- as.data.frame(readRDS(g1[[i]]))
    nrows <- c(nrows, nrow(a), nrow(b))
    d <- cell_diffs(a, b)
    if (is.na(d) || d > 0L) bad <- c(bad, i)
    tot <- tot + (if (is.na(d)) 0L else d)
  }
  chk(length(bad) == 0L,
      sprintf("all %d analysis frames identical (%s differing cells)", n, fmt(tot)))
  # model_data/ holds two families: analysis_imp_* are the frames actually
  # fitted, pred_imp_* are step 7's posterior-prediction frames and are EMPTY
  # here because no prediction grid is configured. Reported apart so the zero
  # does not read as a lost analysis frame.
  for (pre in c("analysis_imp", "pred_imp")) {
    sel <- grepl(paste0("^", pre, "_"), basename(g0))
    if (!any(sel)) next
    nr <- unique(vapply(g0[sel], function(f) nrow(as.data.frame(readRDS(f))), integer(1)))
    cat(sprintf("        %-13s %2d frame(s), rows: %s%s\n", pre, sum(sel),
                paste(fmt(nr), collapse = ", "),
                if (pre == "pred_imp" && identical(nr, 0L))
                  "  (no prediction grid configured -- expected)"
                else if (pre == "analysis_imp") "  (MID applied)" else ""))
  }
} else {
  chk(FALSE, "model_data/ present in both runs")
}

## --- depth 3: the draws, i.e. C1b itself ------------------------------------
cat("\nDEPTH 3 -- the posterior draws. This is C1b.\n")
rule()
dp <- file.path(proj, "results", "export", "cohort_draws.rds")
if (!all(file.exists(dp))) {
  chk(FALSE, "both runs exported per-imputation draws")
} else {
  d0 <- readRDS(dp[[1]]); d1 <- readRDS(dp[[2]])
  key <- function(x) paste(x$parameter, x$imputation, x$draw_index, sep = "|")
  chk(nrow(d0) == nrow(d1), sprintf("same number of draws (%s v %s)",
                                    fmt(nrow(d0)), fmt(nrow(d1))))
  k0 <- key(d0); k1 <- key(d1)
  chk(identical(k0, k1), "same parameter x imputation x draw grid, same order")
  if (identical(k0, k1)) {
    c1b <- d1$value - d0$value                 # C1b = B - B0, draw by draw
    nz  <- sum(c1b != 0)
    cat(sprintf("        draws compared:   %s\n", fmt(length(c1b))))
    cat(sprintf("        non-zero C1b:     %s\n", fmt(nz)))
    cat(sprintf("        max |C1b|:        %.17g\n", max(abs(c1b))))
    chk(nz == 0L, "C1b is EXACTLY 0 on every draw of every parameter")
    if (nz > 0L) {
      cat("\n        Where it is non-zero, by parameter:\n")
      agg <- tapply(abs(c1b), d0$parameter, function(v)
        c(n = sum(v != 0), max = max(v)))
      for (p in names(agg))
        cat(sprintf("          %-14s %8s non-zero   max |C1b| %.3g\n",
                    p, fmt(agg[[p]]["n"]), agg[[p]]["max"]))
    }
  }
}

## --- verdict ----------------------------------------------------------------
cat("\n"); rule("=")
if (fails == 0L) {
  cat("GATE D1 PASSES.\n")
  cat("  The two arms were given byte-identical data and returned byte-identical\n")
  cat("  imputations, analysis frames and posterior draws. C1b is exactly 0 --\n")
  cat("  not small, not within tolerance, 0 -- so the pipeline manufactures no\n")
  cat("  information effect where the data carry none, and it is reproducible at\n")
  cat("  a fixed seed. F3 may proceed (S1 rule 7).\n")
  cat("\n  ⚠️ What this does NOT establish: that C1b measured BETWEEN the real arms\n")
  cat("  is noise-free. There the two arms see genuinely different data and their\n")
  cat("  imputations diverge legitimately; the Monte Carlo error of that contrast\n")
  cat("  is a separate quantity and F3 must report it.\n")
} else {
  cat("GATE D1 FAILS --", fails, "check(s).\n")
  cat("  D1 is a halting gate (S1 rule 7). Do not run F3's contrasts until the\n")
  cat("  depth at which this first failed is understood: depth 1 or 2 is an arm\n")
  cat("  leak, depth 3 alone is a reproducibility failure in the sampler.\n")
}
rule("=")
cat("\n")
quit(save = "no", status = if (fails == 0L) 0L else 1L)
