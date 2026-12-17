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

## Part two — blocked on F2, not on anything here

The actual two-arm fit and the `C1b == 0` measurement need arm B and arm B₀'s
pipeline configs, which are **to-do F2**. Part one establishes that the null is
real and large enough; part two runs it. Ordering is therefore **F2 → E2 part
two → F3**, which is consistent with D1 gating F3.
