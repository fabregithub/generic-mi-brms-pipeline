#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 01_make_arm_configs.R -- generate every arm x domain config from ONE spec.
#
#   Rscript 01_make_arm_configs.R [--outdir arms] [--datadir arms]
#                                 [--arms B0,B] [--domains communication]
#                                 [--idprefix jecs]
#
# With no flags it generates the full contrast series -- 3 arms x 5 domains --
# which is what F2 ran. The flags exist so E2 part two (gate D1) can generate
# its two configs FROM THIS SAME GENERATOR rather than from a copy: a gate that
# tested a parallel implementation would not be testing the thing that runs.
#
# WHY GENERATED AND NOT WRITTEN BY HAND. C1 = C1a + C1b holds by construction
# only while the arms differ in nothing but the censoring policy. Three
# hand-maintained 700-line configs drift -- someone fixes a prior in one and
# not the others, and the decomposition quietly stops being an identity. Here
# the arms cannot drift: they are the same bytes except for the policy block,
# and 02_check_arms.R proves it by diffing them.
#
# WHAT IS GENERATED. One config per ARM x DOMAIN, because the pipeline fits one
# outcome per run: 3 arms x 5 domains = 15 configs. Each is
#   <repo root>/00_config.R   (the documented starting point, unedited)
# + a generated override block
# and is written with its own variable dictionary.
#
# ⚠️ These are BUILD ARTEFACTS. The generator and the spec are the source; the
# configs under arms/ are not edited by hand and are gitignored. If you need a
# config to say something different, change 00_contrast_spec.R -- and change
# the manuscript's registration before that.
#
# Nothing is fitted here and no participant data is read. Seconds to run.
#
# Written 2026-12-17 (to-do F2).
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(flag, default) {
  i <- which(args == flag)
  if (length(i)) args[[i[[1]] + 1L]] else default
}
outdir   <- opt("--outdir",  "arms")
datadir  <- opt("--datadir", "arms")   # where data_<arm>.rds lives
idprefix <- opt("--idprefix", "jecs")  # export$cohort_id prefix

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
root <- normalizePath(file.path(here, "..", ".."))
source(file.path(here, "00_contrast_spec.R"))

# A subset of the arms / domains may be generated -- E2 part two needs B0 and B
# on one domain only. The DEFAULT is the full contrast series, so an unflagged
# call is exactly what F2 ran.
gen_arms    <- if (any(args == "--arms"))
  strsplit(opt("--arms", ""), ",", fixed = TRUE)[[1]] else cs_arm_names()
gen_domains <- if (any(args == "--domains"))
  strsplit(opt("--domains", ""), ",", fixed = TRUE)[[1]] else CS_DOMAINS
bad <- setdiff(gen_arms, cs_arm_names())
if (length(bad)) stop("unknown arm(s): ", paste(bad, collapse = ", "))
bad <- setdiff(gen_domains, CS_DOMAINS)
if (length(bad)) stop("unknown domain(s): ", paste(bad, collapse = ", "))

# Flags may be given relative to this directory or absolutely.
resolve <- function(p) if (startsWith(p, "/")) p else file.path(here, p)

BASE_CONFIG <- file.path(root, "00_config.R")
if (!file.exists(BASE_CONFIG)) stop("base config not found: ", BASE_CONFIG)
base_lines <- readLines(BASE_CONFIG, warn = FALSE)

EXTRACTION <- Sys.getenv("DEMO_EXTRACTION", unset = file.path(
  "/Users/fabre/Library/CloudStorage/Dropbox-NIES-JECS/00-NIES/00-Publication",
  "FY2026/04-Working/Nakayama-pipeline/analysis/data/20261124_n104043.rds"))

## --- the variable dictionary, one definition --------------------------------
# Identical for every arm and domain except the outcome row, which names the
# domain being fitted. Exposures are never imputation targets in the ordinary
# sense: the censored-exposure block imputes them from their interval bounds.
dict_for <- function(domain) {
  rows <- list()
  add <- function(var, label, role, type, scale = "none", reference = "",
                  impute_target = "true", use_in_model = "true",
                  use_as_auxiliary = "false")
    rows[[length(rows) + 1L]] <<- data.frame(var = var, label = label, role = role,
      type = type, timing = "single", scale = scale, reference = reference,
      impute_target = impute_target, use_in_model = use_in_model,
      use_as_auxiliary = use_as_auxiliary, stringsAsFactors = FALSE)

  add(CS_OUTCOME(domain), paste0("JASQ-3 ", domain, " domain score (raw)"),
      "outcome", "continuous", scale = "none", impute_target = "true")
  for (a in CS_ANALYTES)
    add(a, paste0(toupper(a), " plasma concentration (censored)"),
        "exposure", "continuous", scale = "none", impute_target = "false")
  add("mat_age",                  "Maternal age at delivery",       "covariate", "continuous", scale = "z")
  add("mat_education",            "Maternal education",             "covariate", "ordinal")
  add("household_income",         "Household income",               "covariate", "ordinal")
  add("parity",                   "Parity",                         "covariate", "count")
  add("prepreg_bmi",              "Pre-pregnancy BMI",              "covariate", "continuous", scale = "z")
  add("smoking_pregnancy",        "Smoking during pregnancy",       "covariate", "categorical", reference = "1")
  add("fish_intake",              "Fish / seafood intake",          "covariate", "continuous", scale = "z")
  add("recurrent_pregnancy_loss", "Recurrent pregnancy loss",       "covariate", "binary",     reference = "0")
  add("child_sex",                "Child sex",                      "covariate", "binary",     reference = "1")
  add("jasq3_age_months_c4y",     "Child age at assessment (months)", "covariate", "continuous", scale = "z")
  add("ga_blood_draw",            "Gestational age at blood draw",  "covariate", "continuous", scale = "z")
  add("dyad_id",                  "Dyad ID",                        "id", "integer",
      impute_target = "false", use_in_model = "false")
  do.call(rbind, rows)
}

## --- the per-arm override block ---------------------------------------------
# Everything that is NOT the censoring policy is written identically for every
# arm. The policy lines are fenced by the two markers below so 02_check_arms.R
# can prove that they are the only difference.
POLICY_OPEN  <- "## >>> CENSORING POLICY -- THE ONLY PER-ARM DIFFERENCE >>>"
POLICY_CLOSE <- "## <<< CENSORING POLICY <<<"

# deparse() breaks long vectors across several strings, and sprintf() then
# vectorises over them -- which emitted `exposure_vars = c("pfoa", ...` as eight
# separate lines, each with its own trailing comma. Always collapse first.
dp <- function(x) paste(deparse(x, width.cutoff = 500L), collapse = "")

override_for <- function(arm, domain) {
  a  <- CS_ARMS[[arm]]
  y  <- CS_OUTCOME(domain)
  rhs <- paste(c(sprintf("log(%s)", CS_ANALYTES), CS_COVARIATES), collapse = " + ")
  c(
  "",
  "# ===========================================================================",
  sprintf("# GENERATED by demonstration/contrast_series/01_make_arm_configs.R on %s.",
          format(Sys.Date())),
  "# DO NOT EDIT. Edit 00_contrast_spec.R -- and the manuscript's registration",
  "# before that. This file is a build artefact.",
  "#",
  sprintf("#   domain %s", domain),
  "#",
  "# The three arms differ in NOTHING but the fenced policy block below -- the",
  "# arm's own name included, which is why it is named inside the fence and not",
  "# here. 02_check_arms.R diffs these files and that comment would defeat it.",
  "# ===========================================================================",
  sprintf("analysis_spec$outcome$y_var  <- %s", dp(y)),
  sprintf("analysis_spec$outcome$family <- %s", dp(CS_FAMILY)),
  sprintf("analysis_spec$outcome$link   <- %s", dp(CS_LINK)),
  "",
  "# Imputation. m, margin and sweeps are Table `tab:frozen`'s, and the seed is",
  "# shared across arms so the contrast carries no Monte Carlo difference.",
  sprintf("analysis_spec$imputation$strategy <- %s", dp(CS_STRATEGY)),
  sprintf("analysis_spec$imputation$m        <- %dL", CS_M),
  sprintf("analysis_spec$imputation$maxiter  <- %dL", CS_MAXITER),
  "analysis_spec$imputation$impute_y <- TRUE   # MID: imputed for the predictor step,",
  "                                            # deleted before fitting (von Hippel)",
  sprintf("analysis_spec$imputation$seed     <- %dL", CS_SEED),
  "",
  "# ⚠️ FIXED m, NOT the m-increment stability loop. The loop is ON by default:",
  "# it fits in batches of fit_workers and STOPS EARLY once pooled summaries",
  "# stabilise, which would land at m < 30. Table `tab:frozen` registers m = 30,",
  "# so the loop is disabled and all 30 are fitted. (Caught 2026-12-17, two",
  "# minutes into the first real run, which announced \"5 remaining\" instead of",
  "# 29.) Step 11 still runs and still reports stability -- as a diagnostic now,",
  "# not as a stopping rule.",
  "analysis_spec$mi_stability$auto_increment <- FALSE",
  "analysis_spec$imputation$censored_exposure <- list(",
  sprintf("  exposure_vars = %s,", dp(CS_ANALYTES)),
  sprintf("  predictors    = %s,", dp(c(y, CS_COVARIATES))),
  sprintf("  outer_sweeps  = %dL,", CS_OUTER_SWEEPS),
  sprintf("  margin        = %s,", dp(CS_MARGIN)),
  sprintf("  log_scale     = %s,", dp(CS_LOG_SCALE)),
  "  lo_suffix     = \"_lo\",",
  "  hi_suffix     = \"_hi\",",
  sprintf("  mid_delete_imputed_y = %s", dp(CS_MID_DELETE_IMPUTED_Y)),
  ")",
  "",
  "# Parallelism. Sized for 24 cores; see 00_contrast_spec.R for the arithmetic.",
  sprintf("analysis_spec$parallel$impute_workers <- %dL", CS_IMPUTE_WORKERS),
  sprintf("analysis_spec$parallel$num_impute_threads_per_worker <- %dL", CS_IMPUTE_THREADS),
  sprintf("analysis_spec$parallel$fit_workers    <- %dL", CS_FIT_WORKERS),
  sprintf("analysis_spec$parallel$cores_per_fit  <- %dL", CS_CORES_PER_FIT),
  "",
  "# The analysis model. Identical across arms and across the policy axis.",
  sprintf("analysis_spec$model$custom_formula <- brms::bf(%s ~ %s)", y, rhs),
  "",
  POLICY_OPEN,
  sprintf("#   arm %s", a$label),
  "#",
  "# The dataset is inside the fence because it IS the policy: 03_prepare_arm_data.R",
  "# applies ce_apply_policy() to the one shared sample and writes a file per arm.",
  "# Nothing in the pipeline reads analysis_spec$censoring (checked 2026-12-17), so",
  "# the record below is documentation and a cross-check, not the mechanism.",
  sprintf("analysis_spec$censoring <- list(arm = %s, policy = %s, limit = %s, divisor = %s)",
          dp(arm), dp(a$policy), dp(a$limit),
          if (is.na(a$divisor)) "NA_real_" else dp(a$divisor)),
  sprintf("analysis_spec$data$raw_data_file <- %s",
          dp(file.path(normalizePath(resolve(datadir)), paste0("data_", arm, ".rds")))),
  "paths$raw_data <- analysis_spec$data$raw_data_file",
  "#",
  "# Step 12 exports the PER-IMPUTATION posterior draws and is SKIPPED unless",
  "# cohort_id is set -- it was not in the 2026-12-17 pilot, so that run exported",
  "# none. F3 forms C1a = B0 - S and C1b = B - B0 ACROSS arms, so it needs each",
  "# arm's draws side by side; pooled summaries cannot give a contrast's",
  "# uncertainty. The id names the arm, so it lives inside the fence.",
  sprintf("analysis_spec$export$cohort_id <- %s",
          dp(paste0(idprefix, "_", arm, "_", domain))),
  POLICY_CLOSE)
}

## --- write ------------------------------------------------------------------
od <- resolve(outdir)
dir.create(od, showWarnings = FALSE, recursive = TRUE)
n <- 0L
for (arm in gen_arms) for (domain in gen_domains) {
  tag <- paste0(arm, "_", domain)
  dd  <- file.path(od, tag)
  dir.create(dd, showWarnings = FALSE, recursive = TRUE)
  writeLines(c(base_lines, override_for(arm, domain)), file.path(dd, "00_config.R"))
  utils::write.csv(dict_for(domain), file.path(dd, "00_variable_dictionary.csv"),
                   row.names = FALSE, quote = TRUE)
  n <- n + 1L
}
cat(sprintf("wrote %d arm x domain configs under %s\n", n, od))
cat("  arms:    ", paste(gen_arms, collapse = ", "), "\n")
cat("  domains: ", paste(gen_domains, collapse = ", "), "\n")
cat("  data:    ", normalizePath(resolve(datadir), mustWork = FALSE), "/data_<arm>.rds\n", sep = "")
cat("\nNow prove they differ only in the policy block:\n")
cat("  Rscript 02_check_arms.R\n\n")
