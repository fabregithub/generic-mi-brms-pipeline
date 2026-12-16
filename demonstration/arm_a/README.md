# Arm A — the bridging arm (manuscript Supplement S3.1, to-do F1)

**Arm A is the endpoint of no contrast.** That is S1 amendment `s1:bridge`, and it is the first
thing to know about this directory. Before 2026-11-12 one arm was doing two incompatible jobs:
the bridge must be Itoh et al.'s published procedure *as published*, while the contrast series
needs an arm differing from B₀ in nothing but the censoring policy. It cannot be both, and while
it was, C₁ silently carried the covariate-handling axis as well as the censoring axis.

So arm A never enters C₁, C₁ₐ, C₁ᵦ or C₂. **If you find yourself subtracting arm A from
something, stop.**

## What it is for

A difference from the published numbers has two candidate causes: our method, or our sample.
Arm A runs *their* method on *our* data, so that a departure in arm B is attributable to the
**method**. This is why the bridge makes reproduction unnecessary — attrition only has to be
small enough for A to carry, which is far weaker than reproducing their coefficients.

## Files

| | |
|---|---|
| `00_arm_a_spec.R` | the frozen specification as code: their outcomes, covariates, exclusions, censoring policy, α, and the pass rule. Transcribed from the manuscript; **do not change without amending the registration first** |
| `01_arm_a_sample.R` | builds the sample and reports its size. Aggregates only, no model, seconds to run |

```bash
Rscript 01_arm_a_sample.R \
  "$DEMO_MANUSCRIPT_DIR/../analysis/data/20261124_n104043.rds"
```

## What the sample step found — 2026-12-16

| | n | |
|---|---:|---|
| Analysis sample | 19,546 | |
| − physical abnormality (first, as they ordered it) | 1,779 | 9.1% |
| − low birth weight < 2500 g, among the rest | 1,562 | 8.0% |
| **Arm A, before the complete-case drop** | **16,205** | 82.9% |
| − lost to the complete-case drop | 827 | 5.1% |
| **Arm A, analysable** | **15,378** | |

The three exclusion counts reproduce `manuscript/figures/flow_counts.R`'s published
`a_abn` / `a_lbw` / `a_after` **exactly**, from an independent implementation.

**The bridge is in good shape.** 15,378 against Itoh et al.'s published 15,175 is 1.3% more, not
less — the extraction is newer and excluded cases are re-included, and the two effects very
nearly cancel. The complete-case drop costs 5.1%, and no single covariate drives it (the worst
is `epds_6mo` at 2.4%). All four candidate high analytes and PFDoA are assayed on 100% of the
remaining rows, so the exposure costs nothing further.

## ⚠️ Blocked on one registration decision

`s1:bridge` fixes the scope as **"the analytes spanning the detection range (highest and lowest
of the eight)"**, chosen on detection rate because that is unrelated to the outcome and is the
axis under study.

- **Lowest is unambiguous:** PFDoA, 69.9% detected.
- **Highest is a four-way tie:** PFOS, PFOA, PFNA and PFUnA are *all* 100.0% detected.

The registration does not break it. The tie must be broken by a declared, outcome-independent
rule, registered as an amendment, **before any estimate is seen** — otherwise the choice is made
after the fact and the bridge's independence from the result is gone.

`ARM_A_ANALYTE_HIGH` is therefore `NA` and `ARM_A_ANALYTES()` stops rather than pick one.

## Covariates — read before "fixing" the list

Three of their covariates are variables the adopted DAG says must **not** be adjusted for:
`epds_6mo` and `breastfeeding_6mo` are post-exposure, and `egfr` is the measurement node. They
are in the list **because the published analysis adjusted for them**, and arm A reproduces the
published procedure, mistakes included. Removing them turns arm A into a fourth arm of our own
and destroys its only job.

Equally, four variables are deliberately **absent** because Itoh et al. did not adjust for them:
household income, fish intake, recurrent pregnancy loss, and gestational age at blood draw.

## Next

1. **Break the high-analyte tie** and register it. Blocking.
2. Fit: 2 analytes × 5 domains, complete-case linear models on their covariate set, substitution
   at LCMRL/2.
3. Report estimates beside theirs for inspection, and the bridge verdict at α = 0.00125.
   **Point estimates are not a criterion**; the bridge passes on reproducing their qualitative
   null.
