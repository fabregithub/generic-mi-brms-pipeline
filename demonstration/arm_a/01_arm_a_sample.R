#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 01_arm_a_sample.R -- build arm A's sample and report its size. NO MODEL.
#
#   Rscript 01_arm_a_sample.R <path-to-dataset.rds>
#
# ⚠️ DATA-PROTECTION CONTRACT (the manuscript folder's CLAUDE.md, RULE 1).
# Prints AGGREGATE COUNTS AND PERCENTAGES ONLY. No record, identifier or
# single participant's value leaves this script. Any non-zero count below
# MIN_CELL prints as "<10", never as its value. Nothing is written to disk.
#
# What it answers, and why it runs before any model is fitted: arm A is
# COMPLETE-CASE on Itoh et al.'s covariate set, and the complete-case drop is
# the one thing that can make the bridge too small to carry. Measure it first.
#
# It also reproduces the exclusion counts that manuscript/figures/flow_counts.R
# already publishes (a_abn / a_lbw / a_after). Those are in the manuscript's
# flow figure, so if this script disagrees with them, THIS script is wrong.
#
# Written 2026-12-16 as the F1 setup. Base R, seconds to run.
# ---------------------------------------------------------------------------

MIN_CELL <- 10L

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript 01_arm_a_sample.R <dataset.rds>")

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "00_arm_a_spec.R"))

# The derivation lives with the manuscript, not here: it is the single place
# that turns delivered columns into analysis columns, and it carries the two
# declared in-memory edits (bound snapping, and the `s1:cleaning` rule).
# Pass its folder explicitly rather than guessing at a relative path.
mdir <- Sys.getenv("DEMO_MANUSCRIPT_DIR", unset = file.path(
  "/Users/fabre/Library/CloudStorage/Dropbox-NIES-JECS/00-NIES/00-Publication",
  "FY2026/04-Working/Nakayama-pipeline/manuscript"))
if (!file.exists(file.path(mdir, "derive_extraction.R")))
  stop("derive_extraction.R not found under ", mdir,
       " -- set DEMO_MANUSCRIPT_DIR to the manuscript folder.")
source(file.path(mdir, "derive_extraction.R"))

d <- derive_extraction(as.data.frame(readRDS(args[[1]])))

fmt <- function(x) if (x > 0 && x < MIN_CELL) "<10" else formatC(x, big.mark = ",", format = "d")
pct <- function(a, b) if (b == 0) "--" else sprintf("%.1f%%", 100 * a / b)
rule <- function() cat(strrep("-", 72), "\n")
row  <- function(lab, n, of = NA) cat(sprintf("  %-46s %9s %7s\n", lab, fmt(n),
                                              if (is.na(of)) "" else pct(n, of)))

cat("\nARM A -- the bridging arm. Sample construction only; no model is fitted.\n")
cat("Dataset: ", basename(args[[1]]), "\n", sep = "")
rule()

## --- the analysis sample, as the flow figure defines it ---------------------
assayed  <- rowSums(!is.na(d[, grep("_lo$", names(d)), drop = FALSE])) > 0
lb       <- d$live_birth
asq_any  <- rowSums(!is.na(d[, vapply(ARM_A_DOMAINS, ARM_A_SCORE, ""), drop = FALSE])) > 0
base     <- assayed & !is.na(lb) & lb == 1
analysis <- base & asq_any

row("Assayed", sum(assayed))
row("  ... live births (the imputation sample)", sum(base), sum(assayed))
row("  ... with an age-4 JASQ-3 (the analysis sample)", sum(analysis), sum(base))

## --- their exclusions, in their order ---------------------------------------
pa   <- !is.na(d$physical_abnormality) & d$physical_abnormality == ARM_A_ABNORMALITY_CODE
lbw  <- !is.na(d$birth_weight) & d$birth_weight < ARM_A_LBW_GRAMS
a_abn   <- analysis & pa
a_lbw   <- analysis & !pa & lbw
arm_a   <- analysis & !pa & !lbw

rule()
cat("Itoh et al.'s exclusions, in their order (abnormality first):\n")
row("  excluded: physical abnormality", sum(a_abn), sum(analysis))
row("  excluded: low birth weight (< 2500 g), among the rest", sum(a_lbw), sum(analysis))
row("ARM A before the complete-case drop", sum(arm_a), sum(analysis))
stopifnot(sum(analysis) == sum(a_abn) + sum(a_lbw) + sum(arm_a))

## --- the complete-case drop, which is the thing to measure ------------------
# Itoh et al. adjusted complete-case. Report each covariate's own contribution
# first (how often it alone is missing), then the joint loss, because the joint
# loss is always smaller than the sum and the difference is the overlap.
rule()
cat("Covariate completeness within arm A (their covariate set, complete-case):\n")
present <- rep(TRUE, sum(arm_a))
sub <- d[arm_a, , drop = FALSE]
for (v in ARM_A_COVARIATES) {
  if (!(v %in% names(sub))) { cat(sprintf("  %-46s %9s\n", v, "ABSENT")); next }
  miss <- is.na(sub[[v]])
  row(paste0("  missing: ", v), sum(miss), nrow(sub))
  present <- present & !miss
}
rule()
row("ARM A, complete covariates", sum(present), sum(arm_a))
row("  lost to the complete-case drop", sum(arm_a) - sum(present), sum(arm_a))

## --- and the exposure, per bridge analyte -----------------------------------
# A substituted value is never missing, so the only exposure loss here is a
# participant who was not assayed for that analyte at all.
rule()
cat("Exposure availability in the complete-covariate set:\n")
final <- which(arm_a)[present]
for (a in ARM_A_ANALYTES) {
  lo <- paste0(a, "_lo")
  if (!(lo %in% names(d))) { cat(sprintf("  %-46s %9s\n", a, "ABSENT")); next }
  ok <- !is.na(d[[lo]][final])
  row(paste0("  ", a, ": assayed"), sum(ok), length(final))
}

## --- included v excluded, by SMD --------------------------------------------
# The author's instruction, 2026-12-17: SMD, not significance tests. At this n
# every test is significant and says nothing; the SMD does not move with n.
# Covariates are compared in ITOH ET AL.'S OWN FORM (see ARM_A_ITOH_FORM), so
# that what is reported here is what the models will actually condition on.
#
# Birth weight is included deliberately even though one exclusion IS a birth
# weight cut: a large SMD there is arithmetic, not news, and seeing it confirms
# the groups are built as intended. Treat it as a control, not a finding.
rule()
cat("Included v excluded, standardised mean differences (|SMD| > ",
    sprintf("%.2f", ARM_A_SMD_FLAG), " flagged *):\n", sep = "")
cat("  Included = arm A with complete covariates, n = ", fmt(sum(present)), ".\n", sep = "")

itoh <- ARM_A_ITOH_FORM(d)
itoh$birth_weight_g <- as.numeric(d$birth_weight)

incl <- rep(FALSE, nrow(d)); incl[which(arm_a)[present]] <- TRUE
groups <- list(
  "excluded: physical abnormality"   = a_abn,
  "excluded: low birth weight"       = a_lbw,
  "dropped: incomplete covariates"   = arm_a & !incl,
  "ALL excluded from analysis sample" = analysis & !incl)

for (g in names(groups)) {
  sel <- groups[[g]]
  cat("\n  v ", g, "  (n = ", fmt(sum(sel)), ")\n", sep = "")
  if (sum(sel) < MIN_CELL) { cat("     group below MIN_CELL; SMDs suppressed\n"); next }
  keep <- incl | sel
  for (v in names(itoh)) {
    val <- ARM_A_SMD(itoh[[v]][keep], incl[keep])
    uns <- is.factor(itoh[[v]])
    cat(sprintf("     %-22s %s%7s %s\n", v,
                if (uns) "|" else " ",
                if (is.na(val)) "--" else sprintf("%.3f", val),
                if (!is.na(val) && abs(val) > ARM_A_SMD_FLAG) "*" else ""))
  }
}
cat("\n  (bmi_cat is a 3-level multinomial SMD: a distance, so unsigned, shown |.|)\n")

rule()
cat("Bridge scope (resolved 2026-12-16, before any model was fitted):\n")
cat("  PFOS, PFOA, PFNA and PFUnA are tied at 100.0% detected, so `s1:bridge`'s\n")
cat("  \"highest of the eight\" is read as THE SET ATTAINING THE MAXIMUM and all\n")
cat("  four enter, alongside PFDoA at 69.9%. The tie is resolved, not broken.\n")
cat(sprintf("  %d analytes x %d domains = %d models, at alpha = %g.\n\n",
            length(ARM_A_ANALYTES), length(ARM_A_DOMAINS),
            length(ARM_A_ANALYTES) * length(ARM_A_DOMAINS), ARM_A_ALPHA))
