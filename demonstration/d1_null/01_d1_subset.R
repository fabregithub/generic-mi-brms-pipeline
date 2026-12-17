#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 01_d1_subset.R -- E2, part one: build gate D1's REAL-DATA null and prove that
#                   it is a null before anything is fitted.
#
#   Rscript 01_d1_subset.R <path-to-dataset.rds>
#
# ⚠️ DATA-PROTECTION CONTRACT (the manuscript folder's CLAUDE.md, RULE 1).
# Prints AGGREGATE COUNTS ONLY. No record, identifier or participant-level
# value leaves this script. Nothing is written to disk.
#
# WHAT D1 IS. Gate D1 (S1 `s1:dnq`) requires C1b -- the B minus B0 contrast,
# which is the detected-not-quantified band's information effect -- to come out
# EXACTLY ZERO where there is no DNQ information to find. Any departure is an
# implementation fault and halts the analysis.
#
# WHERE THE NULL COMES FROM. `s1:degenerate` (2026-12-16) supplies it without
# any synthetic construction. On a row whose MDL equals its LCMRL the DNQ band
# is EMPTY, so (0, MDL) and (0, LCMRL) are the same interval: arm B and arm B0
# must assign that row identical bounds. The same holds for a row quantified at
# or above the LCMRL, which neither arm censors. On the subset of such rows the
# two arms see BIT-IDENTICAL exposure data, so C1b must be exactly 0 -- on the
# real data, through the real code path, which is why this is registered as the
# preferred route to D1 over a synthetic null.
#
# ⚠️ ONE SUBTLETY THIS SCRIPT EXISTS TO CATCH. "Quantified" is NOT sufficient:
# a point value BELOW the LCMRL is passed through unchanged by `three_tier` but
# re-censored to (0, LCMRL) by `lcmrl`, so the two arms would NOT agree on it.
# Such rows are excluded from the subset and counted separately. Do not widen
# the subset to "all quantified rows" without re-reading this paragraph.
#
# WHAT THIS SCRIPT DOES NOT DO. It does not fit anything. It establishes the
# subset, proves the identity, and measures whether the subset is large enough
# to fit -- `s1:degenerate` allows falling back to a synthetic null "if the
# subset proves too small". The two-arm fit and the C1b == 0 check are part two,
# and they need arm B / B0's pipeline configs, which are to-do F2.
#
# Written 2026-12-17 (to-do E2). Base R + 00_censoring_policy.R, seconds to run.
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript 01_d1_subset.R <dataset.rds>")

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "00_censoring_policy.R"))

mdir <- Sys.getenv("DEMO_MANUSCRIPT_DIR", unset = file.path(
  "/Users/fabre/Library/CloudStorage/Dropbox-NIES-JECS/00-NIES/00-Publication",
  "FY2026/04-Working/Nakayama-pipeline/manuscript"))
source(file.path(mdir, "derive_extraction.R"))

# The three analytes scoped to carry the censoring contrast (S1 `s1:scope`).
# D1 is reported for these; the others are printed for context only.
D1_ANALYTES <- c("pfhxs", "pftrda", "pfdoa")

d <- derive_extraction(as.data.frame(readRDS(args[[1]])))
all_analytes <- sub("_lo$", "", grep("_lo$", names(d), value = TRUE))

tol  <- 1e-8
near <- function(a, b) abs(a - b) <= tol + 1e-6 * pmax(abs(a), abs(b))
fmt  <- function(x) formatC(x, big.mark = ",", format = "d")
rule <- function(ch = "-") cat(strrep(ch, 78), "\n")

cat("\nE2 -- gate D1's real-data null. Subset construction and identity proof.\n")
cat("Dataset: ", basename(args[[1]]), "\n", sep = "")
rule("=")
cat("D1 subset = rows quantified AT OR ABOVE the LCMRL, or with MDL == LCMRL.\n")
cat("On those rows arm B (three_tier) and arm B0 (lcmrl) must assign identical bounds.\n")
rule()
cat(sprintf("  %-8s %9s %9s %9s %9s %9s\n",
            "analyte", "assayed", "quant>=LC", "degenerate", "D1 subset", "quant<LC"))

res <- data.frame()
for (a in all_analytes) {
  cn <- paste0(a, c("_lo", "_hi", "_mdl", "_lcmrl"))
  if (!all(cn %in% names(d))) next
  L <- d[[cn[1]]]; H <- d[[cn[2]]]; M <- d[[cn[3]]]; C <- d[[cn[4]]]
  use <- !(is.na(L) | is.na(H) | is.na(M) | is.na(C))
  Lu <- L[use]; Hu <- H[use]; Mu <- M[use]; Cu <- C[use]

  point <- near(Lu, Hu)
  deg   <- near(Mu, Cu)
  q_hi  <- point & (Lu >= Cu - tol)        # quantified at or above the LCMRL
  q_lo  <- point & !q_hi                   # quantified BELOW it: excluded, see header
  d1    <- q_hi | deg

  res <- rbind(res, data.frame(analyte = a, assayed = sum(use), q_hi = sum(q_hi),
                               deg = sum(deg), d1 = sum(d1), q_lo = sum(q_lo),
                               stringsAsFactors = FALSE))
  cat(sprintf("  %-8s %9s %9s %9s %9s %9s %s\n", toupper(a), fmt(sum(use)), fmt(sum(q_hi)),
              fmt(sum(deg)), fmt(sum(d1)), fmt(sum(q_lo)),
              if (a %in% D1_ANALYTES) "<- scoped" else ""))
}

## --- the identity proof -----------------------------------------------------
# Run the REAL policy functions, not a re-implementation of them. If these two
# ever diverge on this subset, D1 is not a null and the gate is unusable as
# registered -- which is exactly what this check is for.
rule("=")
cat("Identity proof: ce_apply_policy('three_tier') v ce_apply_policy('lcmrl')\n")
cat("on the D1 subset, per analyte. Compared as exact doubles.\n")
rule()

ok_all <- TRUE
for (a in all_analytes) {
  cn <- paste0(a, c("_lo", "_hi", "_mdl", "_lcmrl"))
  if (!all(cn %in% names(d))) next
  L <- d[[cn[1]]]; H <- d[[cn[2]]]; M <- d[[cn[3]]]; C <- d[[cn[4]]]
  use <- !(is.na(L) | is.na(H) | is.na(M) | is.na(C))
  point <- near(L, H); deg <- near(M, C)
  sel <- use & ((point & (L >= C - tol)) | deg)
  if (!any(sel)) { cat(sprintf("  %-8s %s\n", toupper(a), "EMPTY SUBSET -- no null available")); ok_all <- FALSE; next }

  sub <- d[sel, cn, drop = FALSE]
  b   <- ce_apply_policy(sub, a, policy = "three_tier")
  b0  <- ce_apply_policy(sub, a, policy = "lcmrl", limit = "lcmrl")
  dl  <- sum(b[[cn[1]]] != b0[[cn[1]]])
  dh  <- sum(b[[cn[2]]] != b0[[cn[2]]])
  ok  <- dl == 0 && dh == 0
  ok_all <- ok_all && ok
  cat(sprintf("  %-8s n = %9s   lo differs %5d   hi differs %5d   %s\n",
              toupper(a), fmt(nrow(sub)), dl, dh, if (ok) "IDENTICAL" else "*** DIVERGES ***"))
}

rule("=")
scoped <- res[res$analyte %in% D1_ANALYTES, ]
cat("VERDICT\n")
if (!ok_all) {
  cat("  *** The two policies do NOT agree on the subset. D1's real-data null does\n")
  cat("      not hold as registered. STOP and read `s1:degenerate` before going on.\n")
} else {
  cat("  The two arms assign bit-identical bounds on every analyte's D1 subset.\n")
  cat("  C1b is therefore identically 0 there by construction, and any departure\n")
  cat("  measured after fitting is an implementation fault, which is what D1 is for.\n")
}
cat("\n  Scoped analytes (`s1:scope`), D1 subset size:\n")
for (i in seq_len(nrow(scoped)))
  cat(sprintf("    %-8s %9s of %s assayed (%.1f%%)\n", toupper(scoped$analyte[i]),
              fmt(scoped$d1[i]), fmt(scoped$assayed[i]),
              100 * scoped$d1[i] / scoped$assayed[i]))
cat("\n  `s1:degenerate` permits a synthetic null instead if the subset is too small\n")
cat("  to fit. Judge that against these counts, not against the degenerate count alone.\n\n")
