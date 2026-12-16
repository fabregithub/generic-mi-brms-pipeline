# ---------------------------------------------------------------------------
# 00_arm_a_spec.R -- the FROZEN specification of arm A, as code.
#
# Arm A is the SUPPLEMENTARY BRIDGING ARM of the manuscript (Supplement S3.1,
# to-do F1). It reproduces Itoh et al. (2025)'s published procedure on OUR
# sample, to establish that the two samples are comparable.
#
#   *** ARM A IS THE ENDPOINT OF NO CONTRAST. ***
#
# That is the whole point of S1 amendment `s1:bridge` (2026-11-12): one arm was
# doing two incompatible jobs. The bridge must be the published procedure AS
# PUBLISHED -- their exclusions, their complete-case drop, their covariate set.
# The contrast series (S, B0, B) must differ in NOTHING BUT the censoring
# policy. Arm A therefore never appears in C1, C1a, C1b or C2. If you find
# yourself subtracting arm A from anything, stop: that is the defect the
# amendment removed.
#
# Every value below is transcribed from the manuscript, which is the source of
# truth:
#   manuscript/ver1/censored-mixture-nakayamasf.tex
# in the Dropbox folder named by DEMO_MANUSCRIPT_DIR (see 01_arm_a_sample.R).
# Nothing here may be changed without changing the registration there FIRST.
# ---------------------------------------------------------------------------

## --- the five outcomes ------------------------------------------------------
# Continuous, undichotomised domain scores. Itoh et al. analysed a binary delay
# indicator; it is derivable from the raw scores, and the delivered extraction
# carries both, so the bridge runs on THEIR outcome definition and pays no
# instrument penalty for the difference (Table `tab:frozen`, "Outcome").
ARM_A_DOMAINS <- c("communication", "gross_motor", "fine_motor",
                   "problem_solving", "personal_social")
ARM_A_SCORE   <- function(d) paste0("jasq3_c4y_", d)
ARM_A_DELAY   <- function(d) paste0("jasq3_c4y_delay_", d)

## --- the bridge's analytes --------------------------------------------------
# `s1:bridge` fixes the scope as "the analytes spanning the detection range
# (highest and lowest of the eight), across all five domains" -- chosen on
# DETECTION RATE, which is unrelated to the outcome and is the axis under study.
#
# Lowest is unambiguous: PFDoA, 69.9% detected (Table `tab:limits`).
#
# HIGHEST IS A FOUR-WAY TIE: PFOS, PFOA, PFNA and PFUnA are all 100.0% detected,
# and the registration as written does not say which of them is "the highest".
#
# RESOLVED 2026-12-16 by the author, before any model was fitted and before any
# coefficient was seen, and registered in the manuscript as a dated resolution
# of `s1:bridge`: THE TIE IS NOT BROKEN. "Highest" is read as THE SET ATTAINING
# THE MAXIMUM, so all four enter the bridge alongside PFDoA -- five analytes
# across five domains, twenty-five models.
#
# This resolves the ambiguity instead of choosing within it, which is the whole
# point: picking one of four indistinguishable values would be discretion
# exercised inside the registration rather than fixed by it. It costs nothing.
# The selection axis is unchanged and still unrelated to the outcome. Arm A is
# complete-case linear regression, so 25 models is not a material expense. And
# Itoh et al.'s alpha is fixed by THEIR forty tests (see ARM_A_ALPHA), so
# widening our side of the bridge does not move the threshold it is judged at.
# A wider bridge is also strictly more evidence of comparability, which is the
# arm's only job.
ARM_A_ANALYTE_LOW   <- "pfdoa"                              # 69.9% detected
ARM_A_ANALYTES_HIGH <- c("pfos", "pfoa", "pfna", "pfuna")   # all 100.0%
ARM_A_ANALYTES      <- c(ARM_A_ANALYTES_HIGH, ARM_A_ANALYTE_LOW)

## --- their covariate set ----------------------------------------------------
# Confirmed from Itoh et al.'s full text (section 2.1-2.5 and Fig. 1) on
# 2026-10-20; transcribed in manuscript/DAG-proposal.md section 2, "In Itoh?".
#
# ⚠️ READ THIS BEFORE "FIXING" THE LIST. Three of these are variables the
# adopted DAG says MUST NOT be adjusted for -- epds_6mo and breastfeeding_6mo
# are post-exposure, and egfr is the measurement node. They are here BECAUSE
# the published analysis adjusted for them. Arm A reproduces the published
# procedure, mistakes included; that is what makes it a bridge. Removing them
# would turn arm A into a fourth arm of our own and destroy its only job.
ARM_A_COVARIATES <- c(
  "mat_age",            # maternal age at delivery
  "mat_education",
  "parity",
  "prepreg_bmi",
  "smoking_pregnancy",
  "alcohol_pregnancy",
  "child_sex",          # precision only, harmless
  "epds_6mo",           # post-exposure in our DAG; THEIRS adjusts for it
  "breastfeeding_6mo",  # mediator + postnatal exposure route; THEIRS adjusts
  "egfr",               # they dichotomised at 90 -- see ARM_A_EGFR_CUT
  "jasq3_age_months_c4y" # child age at assessment
)
# Itoh et al. entered eGFR as a binomial variable split at 90. The delivered
# column is continuous, which is strictly better and can be dichotomised here;
# the bridge uses THEIR form.
ARM_A_EGFR_CUT <- 90

# NOT in their model, and deliberately absent: household income, fish intake,
# recurrent pregnancy loss (all Mezawa's, all "should be" in our DAG), and
# gestational age at blood draw (our measurement covariate). Adding any of them
# makes this not-the-bridge.

## --- their exclusions, in their order ---------------------------------------
# Applied to the analysis sample. ORDER CONFIRMED BY THE AUTHOR 2026-12-02:
# physical abnormality FIRST, then low birth weight among the rest. The counts
# are already computed and checked by manuscript/figures/flow_counts.R as
# a_abn / a_lbw / a_after -- this script must reproduce them exactly.
ARM_A_LBW_GRAMS         <- 2500   # < 2500 g excluded
ARM_A_ABNORMALITY_CODE  <- 1      # 1 = abnormal (confirmed 2026-12-02)

## --- their censoring policy -------------------------------------------------
# Substitution at half the reporting limit. Contingency (2) of `s1:dnq` was
# resolved from the source before this arm runs (`s1:limits`): Itoh et al.'s
# Table 2 MRL ranges match our LCMRL column exactly on all eight analytes and
# our MDL column on none, so THEIR MRL IS THE LCMRL. Substitution is therefore
# at LCMRL/2, and it applies to EVERY value below the LCMRL -- a
# detected-but-not-quantified result has no magnitude by definition, so no
# laboratory number was lost and nothing is missing from the extraction.
#
# This coincides with arm S's declared policy. Arm A and arm S nevertheless
# differ, in sample, covariates and exclusions -- never in censoring handling.
ARM_A_SUBSTITUTE <- function(lcmrl) lcmrl / 2

## --- their missing-data handling --------------------------------------------
# Complete case. Not our multiple-imputation-then-deletion: that is arm B's.
ARM_A_MISSING <- "complete_case"

## --- their multiplicity -----------------------------------------------------
# Retained so the bridge is comparable to their published DECISION.
ARM_A_ALPHA <- 0.00125

## --- the success criterion --------------------------------------------------
# The bridge passes if arm A reproduces the published QUALITATIVE conclusion --
# null at their Bonferroni alpha -- on the bridge subset.
#
# POINT ESTIMATES ARE NOT A CRITERION. They are reported beside theirs for
# inspection only. n will differ from their 15,175 because the extraction is
# newer and excluded cases are re-included, and attrition only has to be small
# enough for the bridge to carry -- a far weaker requirement than reproduction.
ARM_A_PASSES <- function(p_values) all(p_values >= ARM_A_ALPHA)
