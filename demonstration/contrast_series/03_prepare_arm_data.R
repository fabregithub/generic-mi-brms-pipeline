#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 03_prepare_arm_data.R -- build the ONE sample, then write it once per arm
#                          with that arm's censoring policy applied.
#
#   Rscript 03_prepare_arm_data.R [--outdir arms]
#
# ⚠️ DATA-PROTECTION CONTRACT (the manuscript folder's CLAUDE.md, RULE 1).
# This script WRITES participant-level analysis files, which is ordinary
# pipeline work and is why it lives in this repo rather than the manuscript
# folder. It PRINTS aggregates only: no record, identifier or single
# participant's value is displayed. Do not add a head(), a print(df) or a
# row-level diagnostic to it.
#
# WHY A PREP STEP EXISTS AT ALL. 00_censoring_policy.R is a standalone module:
# nothing in 02_prepare_data.R, 00_common_functions.R or run_all.R consumes
# `analysis_spec$censoring`, so setting it in a config changes nothing by
# itself. (Checked 2026-12-17 -- grep finds no reader.) The policy is therefore
# applied HERE, ahead of the pipeline, and each arm's config points at the
# dataset this produced.
#
# THE SAMPLE IS BUILT ONCE AND SHARED. Every assayed live birth is in it,
# children without an age-4 JASQ-3 included: they are imputed for the predictor
# step and deleted before fitting (MID), which the config sets, so their
# presence is not an exclusion decision made here. Selection by retention is
# common to the three arms and cannot contribute to any contrast between them.
#
# ONE DATASET PER ARM, NOT PER ARM x DOMAIN. The censoring policy does not
# depend on the outcome, so the five domain configs of an arm share one file.
#
# Written 2026-12-17 (to-do F2).
# ---------------------------------------------------------------------------

args   <- commandArgs(trailingOnly = TRUE)
outdir <- if ("--outdir" %in% args) args[[which(args == "--outdir") + 1L]] else "arms"

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(root, "00_censoring_policy.R"))
source(file.path(here, "00_contrast_spec.R"))

mdir <- Sys.getenv("DEMO_MANUSCRIPT_DIR", unset = file.path(
  "/Users/fabre/Library/CloudStorage/Dropbox-NIES-JECS/00-NIES/00-Publication",
  "FY2026/04-Working/Nakayama-pipeline/manuscript"))
source(file.path(mdir, "derive_extraction.R"))

EXTRACTION <- Sys.getenv("DEMO_EXTRACTION", unset = file.path(
  dirname(mdir), "analysis/data/20261124_n104043.rds"))
if (!file.exists(EXTRACTION)) stop("extraction not found: ", EXTRACTION)

fmt <- function(x) formatC(x, big.mark = ",", format = "d")

d <- derive_extraction(as.data.frame(readRDS(EXTRACTION)))

## --- the one sample ---------------------------------------------------------
assayed <- rowSums(!is.na(d[, paste0(CS_ANALYTES, "_lo"), drop = FALSE])) > 0
samp    <- assayed & !is.na(d$live_birth) & d$live_birth == 1
cat("\nF2 -- preparing the contrast series' arms.\n")
cat(strrep("=", 78), "\n")
cat("Extraction:        ", basename(EXTRACTION), "\n", sep = "")
cat("Assayed:           ", fmt(sum(assayed)), "\n", sep = "")
cat("Imputation sample: ", fmt(sum(samp)), "  (assayed live births; shared by all arms)\n", sep = "")

keep_cols <- unique(c(
  vapply(CS_DOMAINS, CS_OUTCOME, ""), CS_COVARIATES,
  as.vector(outer(CS_ANALYTES, c("_lo", "_hi", "_mdl", "_lcmrl"), paste0)),
  intersect("dyad_id", names(d))))
missing_cols <- setdiff(keep_cols, names(d))
if (length(missing_cols))
  stop("extraction is missing: ", paste(missing_cols, collapse = ", "))

base <- d[samp, keep_cols, drop = FALSE]

## --- one file per arm -------------------------------------------------------
od <- file.path(here, outdir)
dir.create(od, showWarnings = FALSE, recursive = TRUE)

cat("\n", strrep("-", 78), "\n", sep = "")
# NOTE the last column. "censored" alone CANNOT tell B from B0 -- the same rows
# are censored under both; what differs is whether the interval has a lower
# bound. A receipt that did not show that would look like proof the two arms
# are the same, which is the opposite of the truth.
cat(sprintf("  %-4s %-28s %10s %10s %10s %12s\n", "arm", "policy", "quantified",
            "censored", "points", "lower-bounded"))
for (arm in cs_arm_names()) {
  a   <- CS_ARMS[[arm]]
  out <- cs_apply_arm(base, arm)
  f   <- file.path(od, paste0("data_", arm, ".rds"))
  saveRDS(out, f)

  # Aggregate shape only, as a receipt that the policy did what it says.
  ct  <- unlist(out[paste0(CS_ANALYTES, "_censtype")])
  lo  <- unlist(out[paste0(CS_ANALYTES, "_lo")])
  hi  <- unlist(out[paste0(CS_ANALYTES, "_hi")])
  cens <- ct %in% c("nondetect", "dnq")
  pts  <- sum(ct %in% c("quantified", "substituted"))
  cat(sprintf("  %-4s %-28s %10s %10s %10s %12s\n", arm, a$label,
              fmt(sum(ct == "quantified")), fmt(sum(cens)), fmt(pts),
              fmt(sum(cens & lo > 1e-8))))
}
cat(strrep("-", 78), "\n")
cat("  (counts are analyte-rows: ", length(CS_ANALYTES), " analytes x ", fmt(nrow(base)),
    " participants)\n", sep = "")

cat("\nWritten to ", od, "/data_<arm>.rds. Point each arm's config at its own file;\n", sep = "")
cat("01_make_arm_configs.R already does.\n\n")
