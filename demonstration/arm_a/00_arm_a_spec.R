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
  "egfr"                # they dichotomised at 90 -- see ARM_A_EGFR_CUT
)
# REMOVED 2026-12-17: jasq3_age_months_c4y. It was never one of Itoh et al.'s
# ten, and it is not a covariate at all -- EXTRACTION-DICTIONARY.csv files it
# under block `outcome`, as administration metadata for identifying the
# age-band questionnaire, and no adjustment set in this project contains it.
# It was my error in writing this list (author's correction, 2026-12-17).
# As it happens jasq3_version_c4y is the constant "48mo" across all 104,043
# rows, so there is exactly one age band and nothing for it to adjust.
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

## --- their covariate FORMS --------------------------------------------------
# Added 2026-12-17, when Itoh et al.'s full text was found to be in the folder
# all along (ref/1-s2.0-S0160412025001850-main.pdf -- it is filed under its
# Elsevier PII, which is why a search for the name missed it).
#
# Their section 2.4 categorises almost everything. Our extraction delivers the
# finer form in every case, by design ("we can cut later but cannot un-cut",
# EXTRACTION-DICTIONARY.csv), so the cutting happens HERE and only here. Arm A
# uses THEIR form; no other arm does.
#
# Every mapping below was pinned against Itoh et al.'s Table 1, which prints a
# whole-JECS-cohort column (n = 100,778) beside their analysis sample. Compared
# cohort-to-cohort against our 104,043, ours reproduces theirs: age < 35 72.8%
# v 72.9%; BMI 16.2/73.1/10.7 v 16.2/73.0/10.8; primipara 41.2% v 41.5%; sex
# 51.3/48.7 v 51.2/48.8; education 36.3/63.7 v 36.3/63.7 (exact -- and the only
# split of our seven codes that reproduces it).
ARM_A_AGE_CUT    <- 35                  # < 35 v >= 35
ARM_A_BMI_BREAKS <- c(-Inf, 18.5, 25, Inf)   # < 18.5 | 18.5-24.9 | >= 25
ARM_A_EPDS_CUT   <- 9                   # >= 9 positive
ARM_A_EDU_LOW    <- c(1L, 2L)           # <= 12 years; codes 3..7 are > 12
ARM_A_SEX_CODES  <- c(1L, 2L)           # 1 = male, 2 = female
# Smoking and alcohol are coded 1 = never, 2 = quit before the current
# pregnancy, 3 = quit after recognising the current pregnancy, 4 = current
# (confirmed by the author 2026-12-17). Itoh et al. put 1-2 in "no" and 3-4 in
# "yes". Alcohol carries a fifth code on 3 rows of 104,043, which their
# four-category scheme has no slot for; it is treated as NA, not as "yes".
ARM_A_SMOKE_NO   <- c(1L, 2L)
ARM_A_ALCOHOL_NO <- c(1L, 2L)
ARM_A_ALCOHOL_YES <- c(3L, 4L)

# Returns Itoh et al.'s covariate set in Itoh et al.'s form: one column each,
# binary 0/1 as numeric except pre-pregnancy BMI, which is their 3-level
# factor. NA stays NA -- the complete-case drop is applied by the caller, not
# hidden in here.
ARM_A_ITOH_FORM <- function(d) {
  bin  <- function(x) ifelse(is.na(x), NA_real_, as.numeric(x))
  inset <- function(x, yes, no) ifelse(is.na(x), NA_real_,
             ifelse(x %in% yes, 1, ifelse(x %in% no, 0, NA_real_)))
  data.frame(
    age_ge35      = bin(d$mat_age           >= ARM_A_AGE_CUT),
    multipara     = bin(d$parity            >= 1),
    bmi_cat       = cut(d$prepreg_bmi, ARM_A_BMI_BREAKS, right = FALSE,
                        labels = c("<18.5", "18.5-24.9", ">=25")),
    education_gt12 = inset(d$mat_education, setdiff(1:7, ARM_A_EDU_LOW), ARM_A_EDU_LOW),
    smoking_yes   = inset(d$smoking_pregnancy, c(3L, 4L), ARM_A_SMOKE_NO),
    alcohol_yes   = inset(d$alcohol_pregnancy, ARM_A_ALCOHOL_YES, ARM_A_ALCOHOL_NO),
    female        = inset(d$child_sex, 2L, 1L),
    epds_ge9      = bin(d$epds_6mo          >= ARM_A_EPDS_CUT),
    breastfed_6mo = bin(d$breastfeeding_6mo == 1),
    egfr_ge90     = bin(d$egfr              >= ARM_A_EGFR_CUT),
    stringsAsFactors = FALSE)
}

## --- included v excluded: STANDARDISED MEAN DIFFERENCES ---------------------
# The author's instruction, 2026-12-17: compare the included and excluded by
# SMD, not by significance tests. At n ~ 10^5 a p-value is a statement about
# the sample size rather than about the difference; the SMD does not move with
# n. The usual |SMD| > 0.10 flag is a convention, not a test, and is printed
# as such.
#
# Continuous / binary: (mean1 - mean2) / sqrt((var1 + var2)/2), signed.
# Multi-category: Yang & Dalton (2012), sqrt((T1-T2)' S^-1 (T1-T2)) over the
# first k-1 level proportions, S the mean of the two multinomial covariances.
# That form is a distance, so it is UNSIGNED; printed without a sign.
ARM_A_SMD_FLAG <- 0.10
ARM_A_SMD <- function(x, incl) {
  a <- x[incl]; b <- x[!incl]
  if (is.factor(x)) {
    lv <- levels(x); if (length(lv) < 2) return(NA_real_)
    pr <- function(z) { z <- z[!is.na(z)]
      if (!length(z)) return(NULL); as.numeric(prop.table(table(factor(z, lv))))[-length(lv)] }
    pa <- pr(a); pb <- pr(b); if (is.null(pa) || is.null(pb)) return(NA_real_)
    cv <- function(p) { S <- -outer(p, p); diag(S) <- p * (1 - p); S }
    S  <- (cv(pa) + cv(pb)) / 2; dv <- pa - pb
    s  <- svd(S); keep <- s$d > max(dim(S)) * max(s$d) * .Machine$double.eps
    if (!any(keep)) return(NA_real_)
    Si <- s$v[, keep, drop = FALSE] %*% diag(1 / s$d[keep], sum(keep)) %*%
          t(s$u[, keep, drop = FALSE])
    return(sqrt(max(drop(t(dv) %*% Si %*% dv), 0)))
  }
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (length(a) < 2L || length(b) < 2L) return(NA_real_)
  den <- sqrt((var(a) + var(b)) / 2)
  if (!is.finite(den) || den == 0) return(0)
  (mean(a) - mean(b)) / den
}
