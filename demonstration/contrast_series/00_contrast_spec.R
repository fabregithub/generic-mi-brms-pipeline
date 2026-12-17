# ---------------------------------------------------------------------------
# 00_contrast_spec.R -- the FROZEN specification of the CONTRAST SERIES, as code.
#
# Arms S, B0 and B. Everything the three share lives here, ONCE, and the per-arm
# configs are generated from it (01_make_arm_configs.R). That is not a
# convenience: it is the registered requirement.
#
#   *** THE THREE ARMS DIFFER IN NOTHING BUT THE CENSORING POLICY. ***
#
# C1a = B0 - S is the estimator effect, C1b = B - B0 the information effect,
# and C1 = C1a + C1b holds BY CONSTRUCTION because the arms are nested. That
# identity is the whole decomposition, and it is destroyed the moment the arms
# differ in sample, covariates, outcome handling, seed or model. Three
# hand-maintained configs would drift; one spec with a policy slot cannot.
#
# ⚠️ ARM A IS NOT PART OF THIS SERIES and is not configured here. It has its own
# sample, its own covariates and its own exclusions, because it reproduces a
# published procedure (S1 `s1:bridge`, demonstration/arm_a/). If you find
# yourself subtracting arm A from anything, stop.
#
# Every value below is transcribed from the manuscript, which is the source of
# truth:  manuscript/ver1/censored-mixture-nakayamasf.tex
# Nothing here may be changed without changing the registration there FIRST.
#
# Written 2026-12-17 (to-do F2).
# ---------------------------------------------------------------------------

## --- the three arms ---------------------------------------------------------
# The policy names are 00_censoring_policy.R's, not prose: S is substitution at
# LCMRL/2 (`s1:limits` established that Itoh et al.'s "MRL" is our LCMRL, and
# that the substitution applies to EVERY value below it); B0 is the interval
# (0, LCMRL), bounded above only; B is the three-tier form, bounded above and
# below. Coarsening is one-way, so B is the finest and S the coarsest.
CS_ARMS <- list(
  S  = list(policy = "substitute",  limit = "lcmrl", divisor = 2,
            label = "S: substitute at LCMRL/2"),
  B0 = list(policy = "lcmrl",       limit = "lcmrl", divisor = NA,
            label = "B0: interval (0, LCMRL)"),
  B  = list(policy = "three_tier",  limit = "lcmrl", divisor = NA,
            label = "B: interval (MDL, LCMRL)")
)
CS_CONTRASTS <- list(
  C1a = c("B0", "S"),      # estimator effect
  C1b = c("B",  "B0"),     # information effect
  C1  = c("B",  "S")       # total; must equal C1a + C1b exactly
)

## --- the outcomes -----------------------------------------------------------
# Five domain scores, CONTINUOUS AND UNDICHOTOMISED (Table `tab:frozen`).
# The binary delay indicator belongs to arm A alone: dichotomising here would
# throw away information the contrast series exists to measure.
CS_DOMAINS  <- c("communication", "gross_motor", "fine_motor",
                 "problem_solving", "personal_social")
CS_OUTCOME  <- function(d) paste0("jasq3_c4y_", d)
CS_FAMILY   <- "gaussian"
CS_LINK     <- "identity"

## --- the exposures ----------------------------------------------------------
# All eight analytes with >= 60% DETECTION (at or above the MDL -- Section
# `s1:limits`; detection governs inclusion, quantification governs f).
CS_ANALYTES <- c("pfoa", "pfna", "pfda", "pfuna", "pfdoa", "pftrda", "pfhxs", "pfos")

# ⚠️ The CENSORING CONTRAST is scoped more narrowly than the analyte list.
# `s1:scope` restricts C1 to the analytes that actually carry censoring; the
# others have nothing for the policy to act on, so including them would dilute
# the contrast with rows where all three arms are identical by construction.
CS_CONTRAST_ANALYTES <- c("pfhxs", "pftrda", "pfdoa")

## --- the adjustment sets ----------------------------------------------------
# PRIMARY. Verified in dagitty by exhaustive derivation under the generalized
# adjustment criterion as the UNIQUE minimal sufficient set, every member
# necessary (Table `tab:frozen`). Do not add to it for "safety": a member added
# here is a member that was not derived, and the uniqueness claim goes with it.
CS_ADJUST_PRIMARY <- c(
  "mat_age", "mat_education", "household_income", "parity", "prepreg_bmi",
  "smoking_pregnancy", "fish_intake", "recurrent_pregnancy_loss")
# Precision only, not required for identification.
CS_ADJUST_PRECISION <- c("child_sex", "jasq3_age_months_c4y")
# The measurement covariate, which is OUR one extension to Mezawa et al.'s DAG.
CS_ADJUST_MEASUREMENT <- c("ga_blood_draw")

CS_COVARIATES <- c(CS_ADJUST_PRIMARY, CS_ADJUST_PRECISION, CS_ADJUST_MEASUREMENT)

# ⚠️ MUST NOT BE ADJUSTED FOR, under the adopted DAG -- all mediators. Listed
# so that the prohibition is machine-checkable, not just prose: 02_check_arms.R
# fails if any of these reaches a model formula.
CS_FORBIDDEN <- c("ga_birth", "birth_weight", "breastfeeding_6mo",
                  "delivery_method", "thyroid", "egfr")
# egfr is forbidden HERE though arm A adjusts for it: it is the measurement
# node, and arm A includes it only because the published analysis did.

# ALTERNATIVE adjustment set (the `fig:dagalt` sensitivity arm).
#
# ⚠️ IT IS NOT A LONGER COLUMN LIST, AND THAT IS THE POINT. Under the
# alternative DAG the primary set plus PRIOR BREASTFEEDING would be sufficient
# -- but JECS does not measure prior breastfeeding, and parity is a PARENT of
# it rather than a node on the open path, so conditioning on parity does not
# close PFAS <- prior breastfeeding -> outcome. Under that reading the effect
# has NO sufficient adjustment set and is not identified by adjustment at all.
#
# So the alternative arm fits the SAME columns as the primary and differs only
# in what may be claimed from the result: it is a sensitivity analysis under a
# stated, untestable persistence assumption, NEVER a second estimate of the
# same estimand. Encoding it as a phantom `prior_breastfeeding` column would
# misrepresent exactly the thing that makes it a sensitivity analysis.
CS_ADJUST_ALTERNATIVE      <- CS_COVARIATES      # identical columns, by necessity
CS_ALTERNATIVE_IDENTIFIED  <- FALSE              # and this is why it is reported apart
CS_ALTERNATIVE_SURROGATE   <- "parity"           # a parent of the unmeasured node, not a substitute for it

## --- the sample -------------------------------------------------------------
# ONE sample for all three arms. Every assayed live birth is imputed; children
# without an age-4 JASQ-3 are imputed for the predictor step and DELETED BEFORE
# FITTING (von Hippel's MID), which is why their box in the flow figure is not
# an exclusion from imputation. Selection by retention is therefore common to
# the three arms and cannot contribute to any contrast between them.
CS_SAMPLE_RULE <- "assayed & live_birth == 1"     # the imputation sample
CS_MID_DELETE_IMPUTED_Y <- TRUE                   # delete imputed-Y rows before fitting

## --- imputation -------------------------------------------------------------
# Table `tab:frozen`: the shipped engine at the version current on the run date,
# m = 30, skew-aware margin, subject-specific reporting limits as
# interval-censored bounds. The engine commit hash is recorded in the run log.
CS_M            <- 30L
CS_MARGIN       <- "shash"        # skew-aware
CS_LOG_SCALE    <- TRUE
CS_OUTER_SWEEPS <- 3L
CS_MAXITER      <- 5L
CS_STRATEGY     <- "censored_exposure_block_fcs"

## --- parallelism ------------------------------------------------------------
# This machine has 24 cores. Both phases are sized to fill them without
# oversubscribing, which would make every timing in the log meaningless:
#   imputation  impute_workers * threads_per_worker = 4 * 4 = 16
#   fitting     fit_workers    * cores_per_fit      = 6 * 4 = 24
# cores_per_fit = 4 matches the root config's chains = 4, so a fit's chains run
# concurrently rather than queueing.
#
# ⚠️ A FULL WAVE IS fit_workers IMPUTATIONS. This repo's rule is that a runtime
# is quoted only from a timed FULL-WAVE pilot -- reps = worker count -- because
# extrapolations from smaller pilots have been wrong by 3x, 8x and 13x here.
CS_IMPUTE_WORKERS <- 4L
CS_IMPUTE_THREADS <- 4L
CS_FIT_WORKERS    <- 6L
CS_CORES_PER_FIT  <- 4L

## --- the seed ---------------------------------------------------------------
# Fixed and recorded BEFORE the first run (Table `tab:frozen`). The same seed is
# used for all three arms: the arms must see the same imputation randomness, or
# the contrast carries Monte Carlo noise that has nothing to do with censoring.
CS_SEED <- 20261217L

## --- multiplicity -----------------------------------------------------------
# ⚠️ There is NO alpha here. Itoh et al.'s Bonferroni 0.00125 is retained for
# the BRIDGING ARM so that it is comparable to their published decision; the
# across-arm SHIFT is not a hypothesis test and carries no alpha
# (Table `tab:frozen`). Do not import ARM_A_ALPHA into this series.

## --- helpers ----------------------------------------------------------------
cs_arm_names <- function() names(CS_ARMS)

# The one place an arm's identity becomes a policy call. Everything else about
# the three arms is identical by construction.
cs_apply_arm <- function(df, arm, analytes = CS_ANALYTES) {
  stopifnot(arm %in% names(CS_ARMS))
  a <- CS_ARMS[[arm]]
  ce_apply_policy(df, analytes, policy = a$policy, limit = a$limit,
                  divisor = if (is.na(a$divisor)) 2 else a$divisor)
}

# Guard: a model formula must contain no forbidden variable. Used by the arm
# check, and cheap enough to call anywhere.
cs_assert_no_forbidden <- function(x) {
  txt <- paste(deparse(x), collapse = " ")
  hit <- CS_FORBIDDEN[vapply(CS_FORBIDDEN,
           function(v) grepl(paste0("\\b", v, "\\b"), txt), logical(1))]
  if (length(hit))
    stop("forbidden (mediator / measurement) variable in the model: ",
         paste(hit, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}
