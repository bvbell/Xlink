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

**Short answer: the two directories ending in the route name below. There is no single combined
table yet** — the amide re-run has to finish first.

| route | directory | structures | state |
| --- | --- | --- | --- |
| **ssapp** (disulfide) | `20261110_relaxscore_ssapp_51808648.FINAL/` | **630** PDBs, `relaxed.csv` 630 rows | **FINAL** |
| **amide** | `20261113_relaxscore_amide_rerun/` | 232 when complete | **IN PROGRESS**, job 52280090 |
| ~~amide~~ | `20261110_relaxscore_amide_51808648.VOID/` | 232 | **VOID** — see its `VOID.md` |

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

**When 52280090 finishes:** `relax_rescore.py --collect --out runs/20261113_relaxscore_amide_rerun` writes
that half's `relaxed.csv`; concatenating it with the 630 ssapp rows gives the complete 862-row
table. Read the `post_*` columns before any dG.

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
20261113_relaxscore_amide_rerun/            amide: same, ring constraints scored
```

Anything not on that path is a baseline, a diagnostic or a smoke test. Check its `PROVENANCE`.

## Everything else

| directory | what it is |
| --- | --- |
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
