# `5-analysis/` — runs that produced no structures

Analysis-only runs: CSV in, numbers and prose out. **No Rosetta, nothing built, nothing
relaxed, no PDB written** — the one exception is `2026-12-29_native-reference/`, which calls
PyRosetta to score the excised native motifs and is the only directory here that is expensive
to lose. Everything else is re-runnable in minutes from the tables it reads.

**These directories carry no `.FINAL`/`.SUPERSEDED` suffix**, unlike `4-results/`. State is
recorded here and in each directory's own `PROVENANCE`, deliberately: analysis dirs are cited
by path from other `PROVENANCE` files, which are records of what was run and are not rewritten,
so renaming one to mark it stale would orphan those citations.

| directory | question | state |
| --- | --- | --- |
| `2026-12-18_cohort-comparison/` | is the i+1 sweep better than the 431 cohort, on one unit? | **SUPERSEDED** by `2026-12-30_cohort-comparison-ringheld/`. Answer stands: **1.7x end-to-end, not the 7-10x the build-stage gate suggested**; its real payoff is 53 distinct clean conformations against 13 at equal interface quality |
| `2026-12-21_self-contact-calibration/` | is `validate`'s self-contact gate calibrated? | **OPEN DECISION.** No — it rejects 15% of windows of experimental protein, and a three-way atom-class split would take design rejection 44% → 18% and false rejection 15% → 3%. **Measured, proposed, NOT applied**, because changing `validate.py`'s constants reshuffles every selection in the project |
| `2026-12-29_native-reference/` | what does the excised native CDR3 fragment score, in the same receptor and arm? | closed, and **the reference every later claim is made against**. `natives.csv`; each run carries a `dg_vs_native.csv` sidecar built from it. The only directory here that costs real CPU to rebuild |
| `2026-12-30_cohort-comparison/` | the same comparison, against the then-current runs | **SUPERSEDED** by `-ringheld` below — it read the unrestrained 431 amide half, so its section 6 compared two relax protocols under a cohort-comparison header. Kept as the last read of that relax |
| `2026-12-30_cohort-comparison-ringheld/` | the same, with **all four cohorts ring-held** | closed, **current**. Section 6 is now a genuine cohort comparison and its protocol footnote is derived from each run's `PROVENANCE` rather than restated |
| `2026-12-30_cohort-winners/` | who wins each cohort, on one rule? | closed, **current**. Top 5 per cohort, gate = the cohort's own `selected.csv` (never re-gated here), rank = `analyze_relax`'s `(ddg, torsion)`. Writes **both** orderings — raw `ddg` and referenced `dG_vs_native` — because they disagree, and the deck reads the file rather than hardcoding either |

Each re-runs with its script's defaults; `compare_cohorts.py --out` points back into this
directory. None of them reads anything from `archive/`.
