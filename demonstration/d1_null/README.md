# E2 — gate D1's real-data null (manuscript to-do E2, S1 `s1:degenerate`)

Gate **D1** requires **C1b** — the arm B minus arm B₀ contrast, which is the
detected-not-quantified band's information effect — to come out **exactly zero**
where there is no DNQ information to find. A departure is an implementation
fault and halts the analysis.

`s1:degenerate` (2026-12-16) supplies that null **without any synthetic
construction**: where the laboratory reports `MDL == LCMRL` the DNQ band is
empty, so `(0, MDL)` and `(0, LCMRL)` are the same interval and both arms must
assign the row identical bounds. The same holds for a row quantified at or above
the LCMRL, which neither arm censors.

## Part one — done 2026-12-17

```bash
Rscript 01_d1_subset.R "$DEMO_EXTRACTION"      # ~1 s, aggregates only
```

Builds the subset, proves the identity **through the real policy functions**
rather than a re-implementation, and measures whether the subset is big enough
to fit. Result: **bit-identical bounds on all eight analytes**, and the three
scoped analytes have subsets of 12,278 / 20,564 / 23,441 rows — so the synthetic
fallback `s1:degenerate` allows is **not needed**.

⚠️ **"Quantified" alone is not the subset.** A point value *below* the LCMRL is
passed through by `three_tier` but re-censored to `(0, LCMRL)` by `lcmrl`, so the
two arms would not agree on it. Such rows are excluded and counted separately
(there are none in this extraction, but the exclusion is load-bearing if the
extraction changes). Do not widen the subset to "all quantified rows".

## What part one found in the pipeline itself

`ce_describe_bounds()` in `00_censoring_policy.R` classified a **degenerate row
as `collapsed`**, which made `overall_finest` read `"lcmrl"`, which made
`ce_apply_policy()`'s strict guard **refuse `policy = "three_tier"`**.

That is not a D1 problem. It would have blocked **arm B itself** on PFNA, PFUnA
and **PFTrDA** — and PFTrDA is one of the three analytes scoped to carry the
censoring contrast (`s1:scope`), so the contrast series could not have run at
all. The degeneracy fix had been made to `manuscript/check_extraction.R`'s
`classify_bounds()` on 2026-12-16 and this copy was missed; the two are two
implementations of one definition and must stay in step.

Fixed here, with five new self-test cases (`Rscript 00_censoring_policy.R`,
21 checks, 0 failures).

## Part two — done 2026-12-18. **Gate D1 passes.**

```bash
Rscript 02_d1_data.R                     # build the subset, prove it at the data level
Rscript ../contrast_series/01_make_arm_configs.R \
  --outdir "$PWD/arms_d1" --datadir "$PWD/arms_d1" \
  --arms B0,B --domains communication --idprefix jecs_d1
Rscript ../contrast_series/02_check_arms.R \
  --outdir "$PWD/arms_d1" --arms B0,B --domains communication
CS_ARMS_DIR="$PWD/arms_d1" CS_WORK_DIR="$PWD" \
  bash ../contrast_series/04_run_arm.sh B0 communication    # ~230 s
CS_ARMS_DIR="$PWD/arms_d1" CS_WORK_DIR="$PWD" \
  bash ../contrast_series/04_run_arm.sh B  communication    # ~230 s, AFTER B₀
Rscript 03_d1_check.R                    # the gate
```

**It runs through F2's own generator, checker and runner, not through copies**
of them. Those three were given `--arms` / `--domains` / `--datadir` /
`CS_ARMS_DIR` / `CS_WORK_DIR` flags for this, all defaulting to the full
contrast series, so an unflagged call is byte-for-byte what F2 ran — verified
by regenerating the 15 configs and diffing them against the ones actually used:
only the generation date moved. A gate that tested a parallel implementation
would not be testing the thing that runs.

### The subset that can actually be fitted

Part one worked per analyte. The model carries **all eight at once**, so a row
qualifies only if *every* analyte is quantified at/above its LCMRL or
degenerate. That intersection is **11,644 of the 25,050 shared sample (46.5%)**,
9,372 of them with an observed communication score — well above the point where
`s1:degenerate` would allow the synthetic fallback.

### ⚠️ How much censoring survives: almost none, and that is a real limitation

A censored row can only stay in the subset if it is **degenerate**, since
otherwise the arms disagree about its lower bound. Degeneracy is common in PFNA
and PFUnA but **absent in PFDoA and PFHxS** — and those two do most of the
intersecting. The surviving subset carries **2 censored analyte-rows out of
93,152**. So this null tests that the two arms' machinery agrees end to end; it
does **not** put a representative load on the censored-exposure branch. Report
it that way. `02_d1_data.R` prints the count and says so itself.

### The result, at four depths

| depth | what is compared | result |
|---|---|---|
| data | `cs_apply_arm()` output for B and B₀ | all **65 columns identical**; only the `censoring_policy` provenance stamp differs |
| 1 | the 30 imputed datasets, cell by cell | **0 differing cells** |
| 2 | the 30 post-MID analysis frames (9,372 rows each) | **0 differing cells** |
| 3 | the 960,000 per-imputation posterior draws | **max \|C1b\| = 0 exactly** |

Not "small". Not "within tolerance". Zero.

⚠️ `identical()` on the whole dataset object is the **wrong** data-level test,
and failing it is not a gate failure: `ce_apply_policy()` stamps its output
with a `censoring_policy` attribute naming the policy and the time it ran, and
those *must* differ or the two datasets would not be distinguishable as arms at
all. `02_d1_data.R` compares the columns and treats the stamp as expected.

### What the gate does and does not establish

It establishes that the pipeline **manufactures no information effect where the
data carry none**, and — because the two arms were handed byte-identical data —
that the whole chain is **bitwise reproducible at a fixed seed**. The three
fitted depths exist so a failure could be localised: depth 1 or 2 would be an
arm leak, depth 3 alone would be a non-reproducible sampler, and those are
different findings needing different fixes.

It does **not** establish that C1b measured between the *real* arms is
noise-free. There the arms see genuinely different data, their imputations
diverge legitimately, and the Monte Carlo error of that contrast is a separate
quantity **F3 must report** — see the F2 run notes, where raw C1b on PFOA
(3 censored rows of 25,050, so no information effect is possible) came out the
same order of magnitude as PFHxS's, where one is.
