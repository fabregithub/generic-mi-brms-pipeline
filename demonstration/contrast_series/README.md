# F2 — the contrast series: arms S, B₀ and B

**The three arms differ in nothing but the censoring policy.** `C1a = B₀ − S`
(estimator effect), `C1b = B − B₀` (information effect) and `C1 = C1a + C1b`
hold *by construction* only while that is true — share one sample, one covariate
set, one outcome handling, one seed, one model. The moment the arms differ in
anything else the decomposition stops being an identity.

So the arms are **generated from one spec, not maintained as three configs**,
and the property is **asserted mechanically before any fit**.

Arm A is not part of this series and is not configured here — it has its own
sample, covariates and exclusions (`demonstration/arm_a/`, S1 `s1:bridge`).

## Files

| | |
|---|---|
| `00_contrast_spec.R` | the frozen specification as code: arms, outcomes, analytes, adjustment sets, sample rule, imputation settings, seed. Transcribed from the manuscript; **do not change without amending the registration first** |
| `01_make_arm_configs.R` | writes 3 arms × 5 domains = **15 configs** + dictionaries into `arms/` (build artefacts, gitignored) |
| `02_check_arms.R` | **proves** the arms differ only inside the policy fence. 35 checks. Exits non-zero on failure |
| `03_prepare_arm_data.R` | builds the one shared sample and writes it once per arm with that arm's policy applied |

```bash
Rscript 01_make_arm_configs.R     # ~1 s
Rscript 02_check_arms.R           # ~1 s, must PASS before fitting
Rscript 03_prepare_arm_data.R     # ~2 s
```

## State, 2026-12-17

Configs generate, **all 35 arm-equality checks pass**, and the three arm
datasets are written from a shared imputation sample of **25,050** assayed live
births.

| arm | quantified | censored | point values | lower-bounded |
|---|---:|---:|---:|---:|
| S | 180,813 | 0 | 200,400 | 0 |
| B₀ | 180,813 | 19,587 | 180,813 | 0 |
| B | 180,813 | 19,587 | 180,813 | **10,641** |

Analyte-rows (8 × 25,050). ⚠️ Note the last column. "Censored" alone **cannot**
tell B from B₀ — the same rows are censored under both, and what differs is
whether the interval has a lower bound. Those 10,641 DNQ rows are the entire
information content of `C1b`.

## Two things found while building this

**Nothing in the pipeline reads `analysis_spec$censoring`.** `00_censoring_policy.R`
is a standalone module — `grep` over `02_prepare_data.R`, `00_common_functions.R`
and `run_all.R` finds no reader. Setting a policy in a config therefore changes
nothing by itself. That is why `03_prepare_arm_data.R` exists: the policy is
applied ahead of the pipeline and each arm's config points at the resulting
file. The `analysis_spec$censoring` record is kept as documentation and a
cross-check, not as the mechanism.

**The alternative adjustment set is not a longer column list.** Under the
alternative DAG the primary set plus *prior breastfeeding* would be sufficient,
but JECS does not measure it and parity is a *parent* of it rather than a node
on the open path. The effect has **no** sufficient adjustment set under that
reading, so the sensitivity arm fits the same columns and differs only in what
may be claimed. Encoding a phantom `prior_breastfeeding` column would
misrepresent exactly the thing that makes it a sensitivity analysis.

## Measured cost — full-wave pilot, 2026-12-17

Arm **B × communication**, `m = 6` (one full wave = `fit_workers`), everything
else at the real configuration: n = 25,050, 8 exposures, 11 covariates,
4 chains × 2000 iterations, 24 cores. **rc = 0.**

| phase | |
|---|---:|
| validate + prepare | 3 s |
| imputation (m = 6) | 42 s |
| fitting (6 models) | 115 s |
| diagnostics + reports | 35 s |
| **total** | **198 s** |

The fitting figure is the one to read carefully: a lone smoke fit took **27 s**,
but the parallel wave of 5 took **74 s**. At `fit_workers × cores_per_fit = 24`
the chains contend, so a wave costs about 2.7× a single fit rather than 1×.

**Extrapolated to the real m = 30: ~12 min per arm × domain, ~3 h for all 15**,
run one at a time — imputation ~210 s (linear in m), fitting ~430 s (5 waves
plus the smoke fit), reporting ~60 s. **Arm B is the worst case** (most
interval-valued rows; arm S has none), so 3 h is conservative.

⚠️ **Do not run arms concurrently.** One run alone saturates the 24 cores.

⚠️ **Budget the disk.** The pilot's isolated project came to **125 MB** at m = 6, almost
all of it checkpointed `fits/fit_imp_NNN.rds`. At m = 30 that is roughly **600 MB a run**
and **~9 GB for all 15**. `runs/` is gitignored; delete finished runs you no longer need,
but keep the per-model CSV and the log.

```bash
PILOT=1 bash 04_run_arm.sh B communication   # the pilot, ~3.5 min
bash 04_run_arm.sh B communication           # a real run, ~12 min
bash 04_run_arm.sh --status
```

Two things the pilot confirmed beyond timing. **MID works as registered**:
5,705 imputed-Y rows were dropped from every dataset before fitting, leaving
19,345 — exactly the communication domain's observed count. And the
censored-exposure block sees what `s1:scope` says it should: under arm B,
PFDoA is interval-valued on **12,867** of 25,050 rows, PFTrDA on 4,784 and
PFHxS on 1,791, while the other five analytes have between 1 and 129. That is
the scope decision, visible in the run.

⚠️ **The imputation cannot be shared across domains.** The X-block conditions
on Y — that is the congeniality property this paper is about — so each domain
needs its own imputation. The five-fold repetition per arm is not waste to
optimise away.

⚠️ **The pilot exported no per-imputation draws.** Step 12 is skipped unless
`analysis_spec$export$cohort_id` is set, and it was not. F3 forms `C1a = B0 − S`
and `C1b = B − B0` *across* arms, so it needs each arm's draws side by side —
pooled summaries alone cannot give a contrast's uncertainty. The generator now
sets `cohort_id` per arm × domain (inside the policy fence, since the id names
the arm), so the real runs will export them. **The timing above is unaffected**:
Step 12 ran in under a second to decide it had nothing to do, and writing the
draws will add a little to it.

## Not done

**The 15 real runs.**

**E2 part two** (gate D1's `C1b == 0` check) runs on these configs restricted to
the D1 subset — see `demonstration/d1_null/`.
