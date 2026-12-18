# `runs/` — every output tree, one directory per run

Code lives in `scripts/`, `cyclize/`, `bin/`, `tests/`. **Data lives here and nowhere else.**

Naming: `<YYYYMMDD>_<stage>_<jobid-or-tag>[.STATUS]`. Date first so `ls` sorts in the order you
reason about runs. `.STATUS` is a suffix so superseded runs stay beside their siblings:

| suffix | meaning |
| --- | --- |
| `.FINAL` | complete and deliverable. Do not regenerate. |
| *(none)* | one of three: currently running; a deliberately kept baseline; or a closed one-off diagnostic. The `PROVENANCE` says which. |
| `.SUPERSEDED` | **produced correctly; a later run answers the same question better.** Its numbers are still true, just not the best available. |
| `.VOID` | **a defect makes its conclusions wrong.** Citing it misleads. |
| `.CRASHED` | produced nothing usable; kept for the logs |

**The test between `.SUPERSEDED` and `.VOID` is: would you get a different answer, and is the old
answer *wrong*, or merely *incomplete*?** Wrong → `.VOID`. Incomplete → `.SUPERSEDED`. Two worked
examples, because the line is not always obvious:

* `20261110_relax_validation.SUPERSEDED/` is **ssapp**, so the constraint-weight defect could not
  touch it. Its numbers are correct; there are just 2 of them against the full run's 630.
* `20261106_rescore_wholemotif.VOID/` was `.SUPERSEDED` until 2026-11-13 and that was wrong. It
  gated motif drift over the whole motif, penalising residues GenKIC is *designed* to resample,
  and switching to the pinned fit changed which structure passes. Its verdicts are wrong, so it is
  void — even though its placement-independent geometry columns are still perfectly good.

A run can be void in its *selection* while its structures are fine: `20261101_inspect.SUPERSEDED/`
holds valid post-fix builds chosen by a gate later corrected in five places. That is the wrong 20
structures, not 20 wrong structures — so it is superseded, not void.

Every directory carries a `PROVENANCE` file: stage, job id, inputs, status. Void ones also carry a
`VOID.md` explaining the defect. **Nothing is ever deleted** — `$SCRATCH` purges at 90 days of no
modification, and that is the intended lifecycle.

**Write a new run to a new directory.** Re-running a stage into an existing one overwrites its
tables and structures in place. `inspect_set.py` additionally copies in *without pruning*, which is
how `20261030_inspect.VOID/` ended up with a 24-row manifest describing 76 PDBs; its `--out` is now
required rather than defaulted, for exactly that reason.

---

## → Where are the final relaxed and scored structures?

**Short answer: the two directories ending in the route name below. Both are now `.FINAL`; there
is still no single combined table on disk** — see the note after the table.

| route | directory | structures | state |
| --- | --- | --- | --- |
| **ssapp** (disulfide) | `20261110_relaxscore_ssapp_51808648.FINAL/` | **630** PDBs, `relaxed.csv` 630 rows | **FINAL** |
| **amide** | `20261113_relaxscore_amide_rerun.FINAL/` | **232** rows = 116 structures x 2 arms | **FINAL** 2026-12-16 |
| ~~amide~~ | `20261110_relaxscore_amide_51808648.VOID/` | 232 | **VOID** — see its `VOID.md` |

The **431 cohort (apj, uor) is complete**: 862 structure-scorings, all landed. What is *not* done
is the i1 cohort below, which is a separate selection against the same receptors.

`.FINAL` means complete and deliverable — do not regenerate. One directory now holds exactly one
status: the mixed 51808648 tree was split by route, so no directory is part-good any more.

Both halves come from the same 431-structure selection and a byte-identical `chunks.json`, so chunk
indices mean the same thing in both and the two tables concatenate directly once the re-run lands.

**Why the split.** The relax scorefunction scored only `coordinate_constraint`, while
`PeptideCyclizeMover` holds the amide ring with atom_pair/angle/dihedral constraints that
`ref2015.wts` leaves at weight 0. FastRelax therefore ignored them and pulled 89 of 116 amide
closures out of the gate (worst 7.69 Å — an open ring). The disulfides were untouched, because
`ForceDisulfides` declares real CYD connectivity and `dslf_fa13` already carries weight 1.25. So
only the amide half needed redoing. Fixed in `interface.xml()`, pinned by
`tests/test_cyclize.py::test_interface_declares_the_ring`.

**Collected 2026-12-16.** `relax_rescore.py --collect` wrote the amide half's `relaxed.csv`
(232 rows, apj 110 + uOR 6 per arm, exactly the planned scope). Concatenating it with the 630
ssapp rows gives the complete 862-row table; nothing on disk does that concatenation yet, so do it
in the analysis rather than assuming a combined file exists. Read the `post_*` columns before any
dG.

One wrinkle worth knowing: 15 of the 16 amide chunks came from array 52280090 and chunk 10 came
from the 2026-11-13 smoke, which ran into this same directory. That is legitimate — `chunks.json`
gives chunk 10 four items and the smoke ran all four with the fixed code — but it is why `sacct`
shows 15 tasks for a 16-chunk run.

---

## The live chain, in order

```
20261030_relaxinputs_50326999/   CA-restrained relax of both input complexes (array 50326999)
          ↓  {apj,uor}_complex_relaxed.pdb + *_scaffolds_relaxed/  (written to the repo root)
20261030_geomtest_50395153/      the build — 3750 structures (array 50395153)
          ↓
20261106_rescore_pinned/         production gate, pinned-residue fit → rescore.csv, 3750 rows
          ↓  431 pass the placement-independent gates
20261110_relaxscore_ssapp_51808648.FINAL/   ssapp: relax + score, 2 arms  ← DELIVERABLE
20261113_relaxscore_amide_rerun.FINAL/      amide: same, ring constraints scored  ← DELIVERABLE
```

The **i+1 cohort (`apj_i1`, `uor_i1`) runs the same chain on its own branch**, sharing the relaxed
inputs and therefore starting at the build:

```
20261113_geomtest_i1/            the build — 8400 structures, amide only (array 52281659)
          ↓
20261216_rescore_i1_55973355/    production gate → rescore.csv, 8400 rows
          ↓  placement-independent gates
          ↓  THEN one structure per conformational cluster (representatives_rescore.py)
20261216_relaxscore_i1/          relax + score, 2 arms (array 56134609)  ← DELIVERABLE
          ↓  relaxed.csv, 672 rows = 336 representatives x 2 arms
          ↓  torsion.csv       peptide-only omega + rama_prepro (peptide_torsion.py)
          ↓  selected.csv      clean in BOTH arms, ranked (analyze_relax.py)
          ↓  sequences.csv     peptide sequences of the 64 (selected_sequences.py)
          ↓  recommended.csv + fig_sequences.png + i1_relax_results.pptx (make_deck.py)
```

**`structure` is not a unique key.** Both targets use the `short` scaffold and the same variant
naming, so e.g. `short__amide__DVAL-GLY__short_0045` exists in *both* the `apj_i1` and `uor_i1`
trees and appears twice in `selected.csv`. Always key on `(target, scaffold, build_arm, structure)`.
Globbing a relaxed PDB by structure name alone silently picks whichever label dir sorts first — it
mislabelled 7 of 64 sequences before `selected_sequences.py` was made target-aware.

**The i1 relax is FINAL (2026-12-17).** 38/38 chunks exit 0, 672/672 rows, no `post_error`, 1344
PDBs. It was submitted `--partition=possu --qos=high_p` because the possu *account* was over the
`normal` QOS `MaxSubmitJobsPerAccount` ceiling of 3000 — one user's ~2950-task array on `owners`.
That is a submit-count cap, not contention: the possu partition itself was nearly idle. `high_p`
has no per-account cap but is valid only on `possu`, so this run had no preemptible fallback.

**The i1 branch is deduplicated and the 431 branch is not.** On `apj_i1/short/omega` that is 683
selected structures standing behind 37 representatives, an 18.5x cut. A row in the i1 table is a
basin, not a design: weight by `representatives.csv.clusters.csv` before comparing any count or
rate across the two branches.

Two things about this branch were broken until 2026-12-16 and are worth not rediscovering:
`rescore_geom_test.variant_index()` enumerated the `TURN_SEEDS` grid for every target, so the i1
cells matched nothing and the rescore would have written 0 rows; and `relax_rescore.sbatch` never
passed `--geom-test`, so every array read `20261030_geomtest_50395153` whatever `WORK` said. The
in-tree `result.csv` files are **not** a rescore — they are the build's intrinsic gates, with no
motif drift, no receptor clash and no `reasons`, so they cannot drive `--plan`.

Anything not on that path is a baseline, a diagnostic or a smoke test. Check its `PROVENANCE`.

## Everything else

| directory | what it is |
| --- | --- |
| `20261113_geomtest_i1/` | the i+1 build, 8 cells x 1050. On the live i1 chain above |
| `20261218_cohort_compare/` | the 431 cohort against the i+1 cohort on one unit. Analysis only: the 431 selection re-reduced to 222 basins at the same 1.0 A cutoff, plus `report.txt` and `summary.csv`. Read it before quoting any count across the two branches |
| `20261216_rescore_i1_55973355/` | the i+1 production gate. Ran inside an interactive allocation, not a job: `sbatch` was refusing everything with `MaxSubmitJobsPerAccount` that day |
| `20261029_designs_*_i1.VOID/` | the archived 2026-10-29 i1 designs. Predate the anchor-junction fix and `omega_trans`; rebuilt, not rescored |
| `20261030_geomtest_50344068_prefix/` | **keep** — deliberate pre-fix geometry baseline |
| `20261030_geomtest_50321818.CRASHED/` | first geometry test; exited 0 having built nothing |
| `20261029_designs_*.VOID/` | the 2026-10-29 production design sets, all four targets. 0 of 311 chemically valid. `cyclize.json` in each is still the reference config. |
| `20261029_relaxiface_clashtest/` | first as-is vs relaxed pairing (the 0.77 → 2.88 Å claim) |
| `20261030_repro_apjmed/`, `20261030_relax_uortest/` | diagnostics, both resolved |
| `20261030_inspect.VOID/` | the big Oct-30 inspection set (84 PDBs). Void source set, and its manifest describes 24 of the 76 PDBs on disk. Kept for the 0.38 Å closure structure. |
| `20261101_inspect.SUPERSEDED/` | valid builds, but selected by the pre-11-06 gate |
| `20261106_inspect/` | built with the pinned fit, i.e. the current definition — still usable |
| `20261106_rescore_wholemotif.VOID/` | whole-motif drift gate; its pass/fail verdicts are wrong (see above) |
| `20261106_relax_smoke*.VOID/`, `20261110_inspect_relax.VOID/` | amide smoke tests predating the constraint fix |
| `20261110_relax_validation.SUPERSEDED/` | pre-submit validation chunk (ssapp, so not weight-affected) |
