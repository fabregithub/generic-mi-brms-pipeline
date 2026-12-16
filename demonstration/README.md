# `demonstration/` — the real-data arms of the censored-mixture manuscript

Created 2026-12-16. This is **not** part of the pipeline template and **not** part of
`validation/`. It holds the code for the manuscript's Section 5 demonstration on JECS cohort
data: the bridging arm A, the contrast arms S / B₀ / B, and the probes registered in Supplement
S1.

## Where the pieces live

| | |
|---|---|
| **The manuscript** (source of truth, the registration, the data, the derivation) | `~/Library/CloudStorage/Dropbox-NIES-JECS/.../Nakayama-pipeline/` |
| **This code** (anything that reads the extraction for analysis, anything long-running) | here |

That split is the manuscript folder's separation rule, and it is drawn at *what a thing does*.
A script that reads the extraction and prints aggregates may live in the manuscript folder;
anything that fits a model, runs for more than about a minute, or writes to `results/`,
`fits/` or `objects/` lives here.

Scripts here read the manuscript folder through **`DEMO_MANUSCRIPT_DIR`**, which defaults to the
Dropbox path above. Set it if the folder moves. They source
`manuscript/derive_extraction.R` rather than re-deriving anything: that function is the single
place where delivered columns become analysis columns, and it carries the two declared in-memory
edits (bound snapping, and the `s1:cleaning` rule). It returns its own `derivation_log`.

## ⚠️ Data protection

The manuscript folder's `CLAUDE.md` RULE 1 applies in full to everything here, including the
individual-level extraction these scripts read:

> **Never upload or read raw individual-level data. Summary statistics only.**

Write scripts that **summarise**, run them, read the summary. Any non-zero cell below 10 prints
as `<10`. No participant-level value is printed, written, pasted or committed — and the
extraction is never `git add`ed anywhere.

## Status

| arm | to-do | state |
|---|---|---|
| **A** — the bridge | F1 | ⏳ sample built and checked; **blocked on one registration decision**, see `arm_a/README.md` |
| **B₀, B, S** | F2 | not started |
| contrasts C1a/C1b/C1, C2 | F3 | not started; D1 needs the null (E2) first |
| H1, H2, H3 | F4 | not started |
| sensitivity | F5 | not started |
| exploratory | F6 | ⚠️ cannot run — the 20 exploratory analytes were never delivered |
| live-birth collider probe | F8 | not started; registered as S1 `s1:livebirth` |
