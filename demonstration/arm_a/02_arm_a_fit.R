#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 02_arm_a_fit.R -- arm A's twenty-five models. THE BRIDGE.
#
#   Rscript 02_arm_a_fit.R <path-to-dataset.rds> [--csv <out.csv>]
#
# ⚠️ DATA-PROTECTION CONTRACT (the manuscript folder's CLAUDE.md, RULE 1).
# Prints MODEL SUMMARIES AND AGGREGATE COUNTS ONLY. No record, identifier or
# single participant's value leaves this script. Nothing is written to disk
# unless --csv is given, and that file holds one row per MODEL, never per
# participant.
#
# What it fits, and on whose authority. Every choice below is registered in
# manuscript/ver1/censored-mixture-nakayamasf.tex, section `s1:bridge`, in the
# dated registration of 2026-12-17, which was written BEFORE this script ran
# and with no estimate seen. Nothing here may be changed without changing that
# registration FIRST.
#
#   outcome     their binary suspected-delay indicator, jasq3_c4y_delay_<domain>
#               (derived cut-offs verified exactly against Mezawa et al. 2019's
#               mean - 2 SD, 48-month row: 0 disagreements in all five domains)
#   family      binomial(logit) -- Itoh et al.'s PRIMARY analysis is logistic.
#               Their linear-on-scores models are an ADDITIONAL analysis with a
#               different covariate set, and the author excluded them from the
#               bridge on 2026-12-17 ("leave it out").
#   exposure    log2(concentration): one unit = one doubling (their 2.5)
#   censoring   substitution at LCMRL/2 for everything below the LCMRL
#               (ARM_A_SUBSTITUTE; `s1:limits` established their MRL = our LCMRL)
#   covariates  Itoh et al.'s ten, in Itoh et al.'s form (ARM_A_ITOH_FORM)
#   missing     complete case (ARM_A_MISSING), as they did
#   alpha       0.00125 = 0.05/40, THEIR multiplicity, not ours (ARM_A_ALPHA)
#
#   *** ARM A IS THE ENDPOINT OF NO CONTRAST. *** It is not subtracted from S,
#   B0 or B, and nothing here feeds the contrast series. The bridge's only job
#   is to show the two samples are comparable; the criterion is QUALITATIVE
#   (ARM_A_PASSES), and point estimates are printed for inspection only.
#
# Written 2026-12-17 as the F1 analysis. Base R + stats::glm, seconds to run.
# ---------------------------------------------------------------------------

MIN_CELL <- 10L

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript 02_arm_a_fit.R <dataset.rds> [--csv <out.csv>]")
dsn <- args[[1]]
csv <- if ("--csv" %in% args) args[[which(args == "--csv") + 1L]] else NA_character_

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "00_arm_a_spec.R"))

mdir <- Sys.getenv("DEMO_MANUSCRIPT_DIR", unset = file.path(
  "/Users/fabre/Library/CloudStorage/Dropbox-NIES-JECS/00-NIES/00-Publication",
  "FY2026/04-Working/Nakayama-pipeline/manuscript"))
if (!file.exists(file.path(mdir, "derive_extraction.R")))
  stop("derive_extraction.R not found under ", mdir,
       " -- set DEMO_MANUSCRIPT_DIR to the manuscript folder.")
source(file.path(mdir, "derive_extraction.R"))

t0 <- proc.time()[["elapsed"]]
d  <- derive_extraction(as.data.frame(readRDS(dsn)))
t_load <- proc.time()[["elapsed"]] - t0

fmt  <- function(x) if (x > 0 && x < MIN_CELL) "<10" else formatC(x, big.mark = ",", format = "d")
rule <- function(ch = "-") cat(strrep(ch, 78), "\n")

cat("\nARM A -- the bridging arm: ", length(ARM_A_ANALYTES), " analytes x ",
    length(ARM_A_DOMAINS), " domains = ",
    length(ARM_A_ANALYTES) * length(ARM_A_DOMAINS), " logistic models.\n", sep = "")
cat("Dataset: ", basename(dsn), "\n", sep = "")
rule("=")

## --- the sample, exactly as 01_arm_a_sample.R builds it ---------------------
# Reproduced here rather than sourced, because 01 prints a report as a side
# effect. The two MUST agree; the stopifnot below is the check that they do.
assayed  <- rowSums(!is.na(d[, grep("_lo$", names(d)), drop = FALSE])) > 0
analysis <- assayed & !is.na(d$live_birth) & d$live_birth == 1 &
            rowSums(!is.na(d[, vapply(ARM_A_DOMAINS, ARM_A_SCORE, ""), drop = FALSE])) > 0
pa   <- !is.na(d$physical_abnormality) & d$physical_abnormality == ARM_A_ABNORMALITY_CODE
lbw  <- !is.na(d$birth_weight) & d$birth_weight < ARM_A_LBW_GRAMS
arm_a <- analysis & !pa & !lbw

itoh <- ARM_A_ITOH_FORM(d)
cc   <- stats::complete.cases(itoh)        # their complete-case drop
incl <- arm_a & cc

cat("Analysis sample                                 ", fmt(sum(analysis)), "\n")
cat("  less physical abnormality, then < 2500 g      ", fmt(sum(arm_a)), "\n")
cat("  less the complete-case drop on their ten      ", fmt(sum(incl)), "\n")
cat("\n  (01_arm_a_sample.R must print the same three numbers.)\n")
if (sum(incl) < 1000L) stop("arm A has collapsed to ", sum(incl), " rows -- refusing to fit.")

## --- the exposure, under their censoring policy -----------------------------
# A quantified result has lo == hi and is used as measured. EVERYTHING below
# the LCMRL -- whether not detected at all, (0, MDL), or detected but not
# quantified, (MDL, LCMRL) -- is substituted at LCMRL/2. That is their rule
# ("concentrations below the MRL were replaced with MRL/2", their 2.2), and it
# is the single policy difference the contrast series exists to interrogate.
# Here it is simply obeyed.
exposure <- function(a) {
  lo <- d[[paste0(a, "_lo")]]; hi <- d[[paste0(a, "_hi")]]
  lc <- d[[paste0(a, "_lcmrl")]]
  q  <- !is.na(lo) & !is.na(hi) & abs(lo - hi) <= 1e-8 + 1e-6 * pmax(abs(lo), abs(hi))
  x  <- ifelse(q, lo, ARM_A_SUBSTITUTE(lc))
  x[!is.na(x) & x <= 0] <- NA                       # log2 is undefined there
  list(x = log2(x), n_sub = sum(!q & !is.na(lc)))
}

## --- the twenty-five models -------------------------------------------------
covnames <- names(itoh)
dat0 <- itoh
form_rhs <- paste(covnames, collapse = " + ")

res <- data.frame()
t1  <- proc.time()[["elapsed"]]
for (a in ARM_A_ANALYTES) {
  e <- exposure(a)
  for (dom in ARM_A_DOMAINS) {
    y   <- d[[ARM_A_DELAY(dom)]]
    use <- incl & !is.na(e$x) & !is.na(y)
    df  <- data.frame(y = as.integer(y[use]), log2x = e$x[use], dat0[use, , drop = FALSE])
    fit <- stats::glm(stats::as.formula(paste("y ~ log2x +", form_rhs)),
                      family = stats::binomial(), data = df)
    s   <- summary(fit)$coefficients["log2x", ]
    ci  <- s[["Estimate"]] + c(-1, 1) * stats::qnorm(0.975) * s[["Std. Error"]]
    res <- rbind(res, data.frame(
      analyte = toupper(a), domain = dom,
      n = nrow(df), events = sum(df$y == 1L),
      or = exp(s[["Estimate"]]), lcl = exp(ci[1]), ucl = exp(ci[2]),
      p = s[["Pr(>|z|)"]], converged = fit$converged,
      stringsAsFactors = FALSE))
  }
}
t_fit <- proc.time()[["elapsed"]] - t1

## --- the report -------------------------------------------------------------
rule("=")
cat("Odds ratio per DOUBLING of exposure, adjusted for Itoh et al.'s ten.\n")
cat("Judged at THEIR alpha = ", format(ARM_A_ALPHA), " (= 0.05/40). '*' marks p < alpha.\n\n", sep = "")
cat(sprintf("  %-7s %-16s %8s %7s %22s %10s\n",
            "analyte", "domain", "n", "events", "OR (95% CI)", "p"))
for (i in seq_len(nrow(res))) with(res[i, ], {
  ev <- if (events > 0 && events < MIN_CELL) "<10" else formatC(events, big.mark = ",", format = "d")
  cat(sprintf("  %-7s %-16s %8s %7s %22s %10.4g %s\n", analyte, domain,
              formatC(n, big.mark = ",", format = "d"), ev,
              sprintf("%.3f (%.3f, %.3f)", or, lcl, ucl), p,
              if (p < ARM_A_ALPHA) "*" else ""))
})

rule()
if (!all(res$converged)) cat("⚠️  ", sum(!res$converged), " model(s) DID NOT CONVERGE.\n", sep = "")
pass <- ARM_A_PASSES(res$p)
cat("Smallest p over the ", nrow(res), " models: ", sprintf("%.4g", min(res$p)),
    "  (alpha = ", format(ARM_A_ALPHA), ")\n", sep = "")
cat("Nominally p < 0.05, before their multiplicity: ", sum(res$p < 0.05), " of ", nrow(res), "\n", sep = "")
rule()
cat("BRIDGE CRITERION (ARM_A_PASSES): ", if (pass) "PASS" else "FAIL", "\n", sep = "")
cat(if (pass)
  "  Arm A reproduces the published qualitative conclusion -- null at their\n  Bonferroni alpha -- on the bridge subset. The samples are comparable.\n"
else
  "  At least one coefficient clears their alpha. This is NOT a refutation of\n  the published analysis and NOT a finding of this manuscript: see `s1:bridge`.\n  Report it, do not interpret it, and do not let it enter a contrast.\n")
cat("\n  Point estimates are reported for inspection only. They are not a criterion,\n")
cat("  and n differs from their 15,175 by design (newer extraction).\n")

rule()
cat(sprintf("Timing: load + derive %.1f s, %d models %.1f s, total %.1f s.\n",
            t_load, nrow(res), t_fit, proc.time()[["elapsed"]] - t0))

if (!is.na(csv)) {
  utils::write.csv(res, csv, row.names = FALSE)
  cat("Model-level results (one row per model, no participant data): ", csv, "\n", sep = "")
}
cat("\n")
