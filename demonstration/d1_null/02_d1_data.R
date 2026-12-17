#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 02_d1_data.R -- E2, part two, step one: build the D1-subset dataset for arm B
#                 and arm B0, and prove at the data level that they coincide.
#
#   Rscript 02_d1_data.R [--outdir arms_d1]
#
# ⚠️ DATA-PROTECTION CONTRACT (the manuscript folder's CLAUDE.md, RULE 1).
# This script WRITES participant-level analysis files, which is ordinary
# pipeline work and is why it lives in this repo. It PRINTS aggregates only.
# Do not add a head(), a print(df) or a row-level diagnostic.
#
# WHAT THIS IS. Part one (01_d1_subset.R) proved, per analyte, that arms B and
# B0 assign identical bounds on the rows that are quantified at or above the
# LCMRL or degenerate. That is necessary but not sufficient to FIT the null:
# the model carries all eight analytes at once, so a row only qualifies if it
# is in the D1 subset for EVERY analyte in the model. This script takes that
# intersection and writes the two arms' datasets.
#
# ⚠️ THE INTERSECTION IS THE WHOLE POINT, AND IT IS NOT FREE. Per analyte the
# subsets run from 12,183 (PFDoA) to 25,049 (PFOS) of the 25,050 shared sample;
# the intersection over all eight is 11,644, because PFDoA, PFTrDA and PFHxS --
# exactly the three analytes scoped to carry the censoring contrast
# (`s1:scope`) -- are the ones with DNQ rows to drop. That is the correct
# subset, not a conservative one: on a row where any analyte is DNQ the two
# arms see different data, so C1b there is not required to be 0.
#
# ⚠️ HOW MUCH CENSORING SURVIVES -- MEASURED, AND IT IS VERY LITTLE. A censored
# row can only stay in the subset if it is degenerate (MDL == LCMRL), since
# otherwise the two arms disagree about its lower bound. Degeneracy is common
# in PFNA and PFUnA but ABSENT in PFDoA and PFHxS, and those two do most of the
# intersecting -- so the surviving subset is almost entirely point values. The
# script prints the censored count; on the 2026-12-18 extraction it is 2
# analyte-rows out of 93,152. Say so when reporting the gate: this null tests
# that the two arms' machinery agrees end to end, but it exercises the
# censored-exposure branch on two rows, not on a representative load.
#
# WHAT IT PROVES HERE. `cs_apply_arm()` is the real arm-construction function
# the contrast series uses; this calls it for B and for B0 on the same rows and
# asserts the results are `identical()` as R objects, censoring-type columns
# included. Part one proved the bounds agree by calling `ce_apply_policy()`
# directly; this proves the agreement survives the actual arm machinery, which
# is the thing F2 runs.
#
# Exits non-zero if the two arms' datasets are not identical -- that is gate D1
# failing at the data level, before a single model is fitted.
#
# Written 2026-12-18 (to-do E2, part two).
# ---------------------------------------------------------------------------

args   <- commandArgs(trailingOnly = TRUE)
outdir <- if ("--outdir" %in% args) args[[which(args == "--outdir") + 1L]] else "arms_d1"

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
root <- normalizePath(file.path(here, "..", ".."))
cs   <- normalizePath(file.path(here, "..", "contrast_series"))
source(file.path(root, "00_censoring_policy.R"))
source(file.path(cs, "00_contrast_spec.R"))

mdir <- Sys.getenv("DEMO_MANUSCRIPT_DIR", unset = file.path(
  "/Users/fabre/Library/CloudStorage/Dropbox-NIES-JECS/00-NIES/00-Publication",
  "FY2026/04-Working/Nakayama-pipeline/manuscript"))
source(file.path(mdir, "derive_extraction.R"))

EXTRACTION <- Sys.getenv("DEMO_EXTRACTION", unset = file.path(
  dirname(mdir), "analysis/data/20261124_n104043.rds"))
if (!file.exists(EXTRACTION)) stop("extraction not found: ", EXTRACTION)

# The two arms whose difference IS C1b. Arm S is not involved: C1b is B - B0.
D1_ARMS <- c("B0", "B")

tol  <- 1e-8
near <- function(a, b) abs(a - b) <= tol + 1e-6 * pmax(abs(a), abs(b))
fmt  <- function(x) formatC(x, big.mark = ",", format = "d")
rule <- function(ch = "-") cat(strrep(ch, 78), "\n")

d <- derive_extraction(as.data.frame(readRDS(EXTRACTION)))

## --- the same shared sample 03_prepare_arm_data.R builds --------------------
# Built the same way on purpose: the D1 fit must differ from the real arms in
# the SUBSET only, so that a departure can be attributed to the subset.
assayed <- rowSums(!is.na(d[, paste0(CS_ANALYTES, "_lo"), drop = FALSE])) > 0
samp    <- assayed & !is.na(d$live_birth) & d$live_birth == 1

cat("\nE2 part two -- building gate D1's fittable null.\n")
rule("=")
cat("Extraction:        ", basename(EXTRACTION), "\n", sep = "")
cat("Shared sample:     ", fmt(sum(samp)), "  (assayed live births, as F2)\n", sep = "")
rule()

## --- the intersection -------------------------------------------------------
cat("D1 subset per analyte, then the running intersection. A row qualifies only\n")
cat("if EVERY analyte in the model is quantified at/above its LCMRL or degenerate.\n\n")
cat(sprintf("  %-8s %10s %10s %12s %12s\n",
            "analyte", "D1", "not D1", "degenerate", "cum. keep"))

base <- d[samp, , drop = FALSE]
keep <- rep(TRUE, nrow(base))
for (a in CS_ANALYTES) {
  cn <- paste0(a, c("_lo", "_hi", "_mdl", "_lcmrl"))
  if (!all(cn %in% names(base))) stop("extraction is missing columns for ", a)
  L <- base[[cn[1]]]; H <- base[[cn[2]]]; M <- base[[cn[3]]]; C <- base[[cn[4]]]
  have  <- !(is.na(L) | is.na(H) | is.na(M) | is.na(C))
  point <- near(L, H)
  deg   <- near(M, C)
  d1    <- have & ((point & (L >= C - tol)) | deg)   # see 01_d1_subset.R's header
  d1[is.na(d1)] <- FALSE
  keep  <- keep & d1
  cat(sprintf("  %-8s %10s %10s %12s %12s %s\n", toupper(a),
              fmt(sum(d1)), fmt(sum(have & !d1, na.rm = TRUE)), fmt(sum(have & deg, na.rm = TRUE)),
              fmt(sum(keep)), if (a %in% c("pfhxs", "pftrda", "pfdoa")) "<- scoped" else ""))
}
rule()
n_keep <- sum(keep)
cat(sprintf("  D1 intersection: %s of %s (%.1f%%)\n",
            fmt(n_keep), fmt(nrow(base)), 100 * n_keep / nrow(base)))
if (n_keep < 2000L)
  stop("D1 intersection is only ", n_keep, " rows. `s1:degenerate` permits the ",
       "synthetic null instead -- re-read it before going on.")

keep_cols <- unique(c(
  vapply(CS_DOMAINS, CS_OUTCOME, ""), CS_COVARIATES,
  as.vector(outer(CS_ANALYTES, c("_lo", "_hi", "_mdl", "_lcmrl"), paste0)),
  intersect("dyad_id", names(base))))
missing_cols <- setdiff(keep_cols, names(base))
if (length(missing_cols))
  stop("extraction is missing: ", paste(missing_cols, collapse = ", "))

sub <- base[keep, keep_cols, drop = FALSE]
rownames(sub) <- NULL

for (dom in CS_DOMAINS)
  cat(sprintf("    observed %-16s %s\n", dom, fmt(sum(!is.na(sub[[CS_OUTCOME(dom)]])))))

## --- apply the two arms, through the real arm machinery ---------------------
rule("=")
cat("Applying cs_apply_arm() for each arm, then comparing the two datasets.\n")
rule()

od <- file.path(here, outdir)
dir.create(od, showWarnings = FALSE, recursive = TRUE)

out <- list()
cat(sprintf("  %-4s %-28s %10s %10s %12s\n",
            "arm", "policy", "quantified", "censored", "lower-bounded"))
for (arm in D1_ARMS) {
  a <- CS_ARMS[[arm]]
  o <- cs_apply_arm(sub, arm)
  out[[arm]] <- o
  saveRDS(o, file.path(od, paste0("data_", arm, ".rds")))
  ct <- unlist(o[paste0(CS_ANALYTES, "_censtype")])
  lo <- unlist(o[paste0(CS_ANALYTES, "_lo")])
  cens <- ct %in% c("nondetect", "dnq")
  cat(sprintf("  %-4s %-28s %10s %10s %12s\n", arm, a$label,
              fmt(sum(ct == "quantified")), fmt(sum(cens)), fmt(sum(cens & lo > tol))))
}

## --- the data-level gate ----------------------------------------------------
# `lower-bounded` is the column that tells B from B0 on the FULL sample: arm B
# gives a DNQ row the interval (MDL, LCMRL), arm B0 gives it (0, LCMRL). Here
# it must read 0 for both, because the subset contains no DNQ row at all.
rule("=")
cat("How much censoring the subset still carries, per analyte:\n")
cat("  (a censored row survives the intersection only if it is degenerate)\n\n")
b0 <- out[["B0"]]; b <- out[["B"]]
n_cens_tot <- 0L
for (a in CS_ANALYTES) {
  ct <- b[[paste0(a, "_censtype")]]
  nc <- sum(ct %in% c("nondetect", "dnq"))
  n_cens_tot <- n_cens_tot + nc
  cat(sprintf("  %-8s %8s censored of %s\n", toupper(a), fmt(nc), fmt(nrow(b))))
}
cat(sprintf("\n  TOTAL %s censored analyte-rows of %s.\n",
            fmt(n_cens_tot), fmt(length(CS_ANALYTES) * nrow(b))))
if (n_cens_tot < 100L) {
  cat("  ⚠️ That is a near-complete-data fit. The gate still tests that the two\n")
  cat("     arms' machinery agrees end to end, but it does NOT put a meaningful\n")
  cat("     load on the censored-exposure branch. Report it that way.\n")
}

## --- the data-level gate ----------------------------------------------------
rule("=")
cat("GATE D1, data level\n")

# ⚠️ identical() on the whole object is the WRONG test, and failing it is not a
# gate failure. ce_apply_policy() stamps the result with a `censoring_policy`
# attribute naming the policy and the time it ran. Those MUST differ -- if they
# did not, the two datasets would not be distinguishable as arms at all. The
# gate is about the DATA: every column, the row order, and the class.
prov0 <- attr(b0, "censoring_policy"); prov1 <- attr(b, "censoring_policy")
strip <- function(x) { attr(x, "censoring_policy") <- NULL; x }
diffs <- names(b0)[!vapply(names(b0), function(n) identical(b0[[n]], b[[n]]), logical(1))]
ok <- identical(names(b0), names(b)) && length(diffs) == 0L &&
      identical(strip(b0), strip(b))

if (!ok) {
  cat("  *** THE TWO ARMS' DATASETS DIFFER. Gate D1 fails before any fit. ***\n\n")
  if (!identical(names(b0), names(b))) {
    cat("  Column sets differ:\n")
    cat("    only in B0: ", paste(setdiff(names(b0), names(b)), collapse = ", "), "\n")
    cat("    only in B : ", paste(setdiff(names(b), names(b0)), collapse = ", "), "\n")
  }
  for (nm in diffs) {
    x <- b0[[nm]]; y <- b[[nm]]
    nd <- sum(is.na(x) != is.na(y) | (!is.na(x) & !is.na(y) & x != y))
    cat(sprintf("    %-24s %s row(s) differ\n", nm, fmt(nd)))
  }
  if (!length(diffs))
    cat("    no column differs -- the difference is structural ",
        "(row order, class or an attribute other than the policy stamp).\n")
  cat("\n  This is an implementation fault, not a result. STOP (S1 rule 7).\n\n")
  quit(save = "no", status = 1)
}
cat("  All ", length(names(b0)), " columns are IDENTICAL as R objects --\n", sep = "")
cat("  every bound, every censoring type, every covariate, same row order.\n")
cat("  The ONLY difference between the two arms' datasets is the provenance\n")
cat("  stamp that records which policy produced them:\n")
cat(sprintf("    B0  policy = %-12s limit = %s\n", prov0$policy, prov0$limit))
cat(sprintf("    B   policy = %-12s limit = %s\n", prov1$policy, prov1$limit))
cat("  C1b is therefore exactly 0 on this subset BY CONSTRUCTION. What remains\n")
cat("  for the fit to show is that the pipeline does not manufacture one.\n\n")
cat("  Written: ", od, "/data_{B0,B}.rds\n", sep = "")
cat("\n  Next: generate the two configs and run them.\n")
cat("    Rscript ../contrast_series/01_make_arm_configs.R \\\n")
cat("      --outdir ", od, " --datadir ", od, " \\\n", sep = "")
cat("      --arms B0,B --domains communication --idprefix jecs_d1\n\n")
