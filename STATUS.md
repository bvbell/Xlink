# Project status

Last updated 2026-12-16. Hand-maintained; `cyclize status <target>` and `flexddg status <target>`
are the live sources of truth for job state.

## Read this first

**Where output lives.** `cyclize/runs/<YYYYMMDD>_<stage>_<jobid>[.STATUS]`, one directory per run,
each with a `PROVENANCE` file; `scripts/` is code only. Start at **`cyclize/runs/README.md`** — it
names which directory holds the final structures. Status suffixes: `.FINAL` deliverable, `.VOID`
conclusions wrong, `.SUPERSEDED` correct but bettered, `.CRASHED`.

**Every cyclize design built before 2026-10-30 is chemically invalid and archived** (0 of 311
scored complexes valid; `cyclize/ARCHIVE.md`). No pre-10-30 cyclize number should be quoted. The
flex ddG scans are unaffected except `uor_nb`, which is permanently caveated rather than re-run.

### State as of 2026-12-17

| piece | state |
| --- | --- |
| **431 cohort (apj, uor)** | **COMPLETE** — 862 structure-scorings, both routes, both arms. Array 51808648 ran 52/52 |
| ssapp half | `runs/20261110_relaxscore_ssapp_51808648.FINAL/`, 630 rows |
| amide half | `runs/20261113_relaxscore_amide_rerun.FINAL/`, 232 rows (116 structures x 2 arms: apj 110 + uOR 6). 16/16 chunks, `--collect` run 2026-12-16 |
| combined 862-row table | **does not exist on disk** — concatenate the two `relaxed.csv` files in the analysis |
| **i+1 cohort (apj_i1, uor_i1)** | **COMPLETE** — build, gate, relax and first analysis all landed |
| i1 build | `runs/20261113_geomtest_i1/` — array 52281659, 8 cells x 1050, amide only |
| i1 gate | `runs/20261216_rescore_i1_55973355/rescore.csv`, 8400 rows |
| i1 relax | `runs/20261216_relaxscore_i1/` — array 56134609, 38/38 chunks, 672 rows. **deduplicated**, see below |
| i1 analysis | `relaxed.csv` → `torsion.csv` → `selected.csv`. **64 of 336 basins clean in both arms** |
| `validate.py` geometry gates | done — 5 gates, reject 314/314 archived, 21 tests |
| `omega_trans` + anchor-junction fix | done and measured — amide cis 0/600 |
| `flexddg/uor_nb` | will not be re-run (decision 2026-10-30); hotspots stay unverified |
| uOR as a target | parked behind apj, and **uninterpretable** until D-PHE106 is repaired |
| `ssmut` | validates its disulfide now (`Disulfidize`); expect honest rejections, not designs |
| `design_i2`, APJ CDR1/CDR3 surface question | open, unstarted |

**The two cohorts are not count-comparable.** The i1 branch relaxes **one structure per
conformational cluster** (`scripts/representatives_rescore.py`, 1.0 Å backbone RMSD); the 431
cohort relaxed every passer. A row in the i1 table stands for a whole basin, whose size and spread
are in `representatives.csv.clusters.csv`. Weight by cluster size, or reduce the 431 the same way,
before comparing any count or rate across the two.

### Standing decisions (do not re-litigate without reason)

1. **Design against the relaxed structures.** The relax performs the L conversion Rosetta was
   already doing silently and puts the motif source and the alignment target in one pose. Accepted
   cost: the uOR motif conformation is Rosetta's, not experimental.
   **Amended 2026-11-01 — for uOR this does not deliver what it promised.** The relax converted 5
   of 6 D residues and left **PHE106**, still D in `uOR_scaffolds_relaxed/{short,medium}.pdb` and
   `uor_complex_relaxed.pdb`, reaching 98% of uOR designs. The decision stands for apj, whose
   relaxed scaffolds are clean. For uOR, "design against the relaxed structure" is **not** a
   chirality repair and must stop being treated as one.
2. **No cis peptide bonds at all** — not merely no non-proline cis. Both input nanobodies are 100%
   trans, so nothing native is forbidden. Enforced by `validate.py` and by `omega_trans`.
3. **Never rank on `dG_separated` alone.** It cancels intra-peptide energy, so it rewards
   self-intersection — that is how the worst structures topped the old ranking. Gate on
   `validate`'s geometry, then `motif_rmsd_relaxed`, and read `dG_vs_native` rather than raw dG.
4. **`cldn6_9v32fab` is a recommended no-go** for scaffolding: one-residue pharmacophore on an
   11%-conserved epitope.
5. **Do not re-run the `uor_nb` alanine scan.** uOR is parked behind apj, so re-establishing its
   motivation is work for something unscheduled (23 positions x ~19 CPU-hours = **~440 CPU-hours**).
   Accepted cost: the uOR motif definition rests permanently on a scan of inverted stereocentres,
   Y102's hotspot status is unverified, and uOR hotspot numbers are **not comparable to apj's**.
   Revisit only if uOR becomes a lead target.
6. **Score the interface with the relax on.** Relaxed and as-is numbers are not comparable, so the
   whole set is rescored at once or not at all.
7. **A residue GenKIC sampled must not be penalised as motif drift** (user, 2026-11-06). `check()`
   takes `released` and gates on the pinned subset, reporting `motif_rmsd_all` separately.
8. **Rigidly superimposed structures are not a basis for judging designs** (user, 2026-11-06) —
   everything is relaxed and rescored. Note this invalidates only the **receptor-contact** gates;
   motif drift is a receptor-free shape comparison and stays valid pre-relax.

### The live chain

```
20261030_relaxinputs_50326999/   CA-restrained relax of both input complexes (array 50326999)
          ↓  {apj,uor}_complex_relaxed.pdb + *_scaffolds_relaxed/   (repo root)
20261030_geomtest_50395153/      the build — 3750 structures (array 50395153)
          ↓
20261106_rescore_pinned/         production gate, pinned fit → rescore.csv, 3750 rows
          ↓  431 pass the placement-independent gates
20261110_relaxscore_ssapp_51808648.FINAL/   ssapp: relax + score, 2 arms   ← DELIVERABLE
20261113_relaxscore_amide_rerun.FINAL/      amide: same, ring constraints scored   ← DELIVERABLE

i+1 branch, sharing the same relaxed inputs so it starts at the build:
20261113_geomtest_i1/            8400 structures, amide only (array 52281659)
          ↓
20261216_rescore_i1_55973355/    production gate → rescore.csv, 8400 rows
          ↓  placement-independent gates, THEN one structure per cluster
20261216_relaxscore_i1/          relax + score, 2 arms
```

Collect either relax run with `python3 cyclize/scripts/relax_rescore.py --collect --out <dir>`.

**Slurm**: both sbatch scripts request `--partition=normal,possu,owners --requeue`, 1 CPU, 8 G.
`owners` is preemptible; `--requeue` is safe because a chunk is idempotent — `run_chunk` keys its
work dir and its CSV on the chunk index, so a requeued task overwrites its own partial output and
nothing else. It restarts from zero, which is the argument against raising `--per-chunk` above 20.
Note the possu **account** (not partition) hits `MaxSubmitJobsPerAccount` when the lab is busy;
listing three partitions widens where a task can start but does not raise that ceiling.

## What the 431 cohort established

### The amide half had to be re-run: the relax never restrained the amide ring (2026-11-13)

`interface.xml()` built the relax scorefunction as `ref2015` with **only** `coordinate_constraint`
reweighted. `PeptideCyclizeMover` holds the amide closure with **atom_pair, angle and dihedral**
constraints, and `ref2015.wts` lists **no constraint scoretype at all** (checked in the 3.14
database), so all three sat at weight **0**. FastRelax ignored every constraint the cyclize mover
added; the ring was held only by a CA leash, which constrains neither the closure C–N distance,
nor the carbonyl oxygen, nor omega.

All 116 amide structures passed the 2.05–2.45 Å closure gate *before* the relax. After it, 27 did
— failing in **both** directions (44 collapsed below 2.05, 45 drifted above 2.45, worst **7.69 Å**,
an open ring rather than a strained bond) with the median at an ideal 2.32. Two-sided scatter is an
unrestrained degree of freedom, not a design defect. **The disulfides were untouched**, because
`ForceDisulfides` declares real CYD connectivity and **`dslf_fa13` already carries weight 1.25 in
ref2015**; post-relax S-S median **2.04 Å**, 287/315 in gate.

So **every amide-vs-ssapp route comparison from array 51808648 is confounded** — ssapp's ring was
restrained and amide's was not. "ssapp is the better route" is NOT established by that run. Fixed
in `interface.xml()` (all three terms at 1.0; `InterfaceAnalyzer` and `Ddg` still use plain
`ref2015`), pinned by `test_interface_declares_the_ring`. Paired smoke, chunk 10, same 4
structures, same arm, only the weights changed: closure 2.179/2.883/2.908/2.005 →
**2.243/2.250/2.213/2.247** (ideal 2.25), omega 54.8/27.7/23.7/38.7 → **17.5/11.1/21.6/12.2**, and
dG moves only ±3 REU with no consistent direction. The fix repairs the chemistry without inflating
the score. The void amide output is kept as `runs/20261110_relaxscore_amide_51808648.VOID/` — it is
the paired before-side and must not be deleted.

### Four `post_*` columns were silently empty, and the gate counts changed

`--collect` writes the current `FIELDS` list with `r.get(k, '')`, so **columns added after a run
appear as headers that are empty in every row**. `post_min_motif_receptor_dist`,
`post_min_added_receptor_dist`, `post_ss_chi3` and `post_n_bad_chirality` were in that state for
all 630 ssapp rows. Without the first two the production receptor gate cannot be applied at all —
`post_min_receptor_dist` is a single all-atom minimum, while production uses **2.2 Å for motif
residues and 3.0 Å for added residues**. Backfilled from the relaxed PDBs on disk
(`scripts/backfill_post_columns.py`, no Rosetta re-run, same `validate` functions).

**Full production gate on the 630 ssapp rows, passing in BOTH restraint arms: 51** (apj 46,
uOR 5). Per gate, out of 315 per arm:

| gate | loose | tight |
| --- | --- | --- |
| cis == 0 | 315 | 315 |
| omega ≤ 30° | 300 | 294 |
| S-S 1.90–2.20 Å | 287 | 287 |
| **S-S chi3 60–120°** | **257** | **270** |
| chirality clean | 315 | 315 |
| self-contact | 220 | 222 |
| motif–receptor ≥ 2.2 Å | 315 | 312 |
| **added–receptor ≥ 3.0 Å** | **114** | **109** |

**The added-residue clash gate is the binding constraint**, and the chi3 gauche window rejects
15–18%; neither was checked post-relax before 2026-11-13. Any earlier count using a single 2.2 Å
all-atom threshold and no chi3 is too generous.

**What the run was for, and the answer: the receptor clash IS largely a rigid-placement artifact.**
Motif–receptor clearance reaches 2.2 Å in 315/315 and 312/315 — including in the `tight` arm, where
the motif is pinned at 0.1 Å and moves a median 0.03 Å. The clash clears without abandoning the
pharmacophore.

**Expect ring damage, and read `post_*` before any dG.** On the amide/`loop7` smoke pair the relax
drove `omega_max_dev` from the input's 15.03° to **38.43 and 77.43** and pulled a closure carbonyl
from 2.240 Å to **1.593**, *introducing* the 2026-10-30 misplaced-O defect, because the restraint
is CA-only. It is **not universal** — the ssapp/`omega` pre-submit validation chunk
(`runs/20261110_relax_validation.SUPERSEDED/chunk_0007.csv`) came back at 16.48 and 19.72 with S-S
2.034/2.21, essentially undamaged. **Restraining omega through the relax is the open fix**, and it
should be chosen from the 862 structures rather than from 2. That same chunk gave `dG_separated`
**−43.5 and −42.8** over ~2030 Å² against the as-is best of −25.2 — two structures, unconfirmed,
not a result, but the first numbers from a relaxed, chemically-gated, pinned-fit pose.

### Three bugs fixed on the way to submitting it

Two were caught by the user looking at structures rather than numbers, after I reported that the
relax had walked the motif 5–7 Å and failed to clear the clash. Both reports were wrong.

1. **`motif_rmsd_relaxed` was never a drift measurement.** The CSV paired a pinned-only, re-fitted
   `motif_rmsd` against a whole-motif, in-place `motif_rmsd_relaxed`, reading 0.004 → 5.524.
   Running the same function on the **as-is** complex — nothing moved at all — returns **6.313**,
   so the relax made it *better*. Over the pinned residues the pair is **0.004 → 0.511**, the 0.5 Å
   CA restraint doing what it says. `in_place_motif_rmsd` now takes `released=`; the whole-motif
   figure survives as `motif_rmsd_relaxed_all` and is **not** to be gated on. Production
   `interface.py` had the same bug one line up (`build_complex` called with no `fit=`). Pinned by
   `test_in_place_motif_rmsd_excludes_released`.
2. **The clash finding was backwards.** With the as-is control: **0.36 → 2.54 Å** and
   **0.46 → 2.45 Å**, reproducing 50216944's 0.77 → 2.88. The clash cleared.
3. **52 chunks share only 20 labels**, so up to 4 concurrent array tasks would have shared one work
   dir — `score.list`, `score.xml`, `score.sc` — and since `score_group` deletes a leftover
   scorefile before Rosetta appends to it, they would drop each other's rows, surfacing only as
   `no score row for <tag>`. The work dir now carries the chunk index.

**The general lesson from 1 and 2: recompute the "before" with the same function before believing
a before/after difference.** Three wrong conclusions in this project came from pairing mismatched
columns.

**Cost, measured on the array.** `amide` ~2.4 min/structure and `ssapp` ~4.4 under the old
unconstrained weights; with the cyclize constraints actually scored, amide is **~7 min/structure**.
A 20-structure amide chunk lands in ~2.3 h against the 4 h limit. ~21.5 CPU-hours per arm for the
431; raising `--per-chunk` above 20 means raising `--time` with it.

### Joining the tables

**`structure` is not a primary key** in `relaxed.csv`: 630 rows hold 215 distinct values, because
the variant id carries scaffold and route but not target or build_arm. Join on
`(relax_arm, target, scaffold, route, build_arm, structure)`.

## Gate parity: the test restated the gate instead of calling it (2026-11-06)

`run_geometry_test.py` had drifted from `validate.py` in **five** places. All five are fixed — it
imports every threshold and every measurement, and `test_geometry_test_gate_parity` fails if a
number is inlined back in.

| # | divergence | effect |
| --- | --- | --- |
| 1 | `intra_min` computed, never gated (defect A) | self-contact never rejected |
| 2 | polar intra never computed at all | `INTRA_MIN_POLAR` never applied |
| 3 | closure window `2.15-2.35` vs production `2.05-2.45` | stricter than production |
| 4 | S-S window `1.95-2.15` vs production `1.90-2.20` | stricter than production |
| 5 | **ring walked cyclically on the disulfide routes** | see below |

**Number 5 is the one that mattered.** A disulfide-closed ring has NO peptide bond between last
and first residue; the test measured that phantom dihedral anyway and folded it into
`omega_max_dev` and the cis count. Recomputed over all 1950 ss structures:

| | measured as cyclic (the bug) | chemically correct |
| --- | --- | --- |
| `omega_max_dev` median | 43.0° | **15.1** |
| cis == 0 | 339/1950 | **1355/1950** |
| all bonds planar <30° | 685/1950 | **1581/1950** |

**So "the disulfide routes are still broken" was a measurement artifact, and so was "`omega_trans`
barely moves `ssapp`".** The real S-S bond is near-ideal: median **2.05–2.06 Å** against ideal
2.05, not the 2.28 Å recorded. Do not cite the old `ssapp` 5% / `ssmut` 0% arm table; the only
true row in it was `ssmut`, which really is 0/50 at S-S 1.56 Å because of `ForceDisulfides`.

**The same bug was live in production analysis.** `analysis.py:32` called `validate.check()`
without `route` or `expect_d`, so **every disulfide structure was scored as an amide** — phantom
bond walked, `closure_ON` measured between the two Cys instead of the S-S, so the real bond went
ungated and a meaningless O···N was gated in its place. Without `expect_d` every deliberate D
residue (the D-Cys of a DCYD pair, the D turn seed of DPRO-GLY) counted as a chirality error.
Fixed, with `test_analysis_passes_route`.

**The general lesson, and it has now cost four wrong conclusions: a test or an analysis that
restates the gate instead of calling it will drift from it, and the drift is silent.** The same
class of defect as the constraint-weight bug and as `ForceDisulfides` — a mover or a metric
asserting chemistry that nothing downstream verifies.

### The corrected verdict: 1 of 3750

| target/route/arm | n | PASS, full gate | PASS, artifact excluded |
| --- | --- | --- | --- |
| **apj/amide/`omega`** | 300 | **1** | **13** |
| apj/ssapp/`omega` | 300 | 0 | 10 |
| apj/amide/`loop7` | 300 | 0 | 2 |
| apj/ssapp/`loop7` | 300 | 0 | 2 |
| apj/\*/`base` | 600 | 0 | 0 |
| **uor/\* (every arm, both routes, ssmut included)** | 1950 | **0** | **0** |

The **motif-receptor clash gate rejects 568–598 of every 600** and is the relax-recoverable
artifact 50216944 diagnosed, so the right-hand column is the honest candidate count. `omega` beats
`loop7` decisively again (13 vs 2 amide, 10 vs 2 ssapp); `loop7` stays dropped. With drift gone
(below) the gates that actually bite are the motif-receptor one, which needs a relax to interpret,
and **self-contact, which does not** — apj/amide/`omega` 324/600, apj/ssapp/`omega` 252/600.

**uOR is zero everywhere because of defect B.** Unexpected D residues: **apj 0/1800, uOR
1499/1950 (77%)**. apj being chirality-clean also confirms the `expect_d` fix — its DPRO/DALA seeds
are no longer miscounted. **uOR cannot produce a passing structure until D-PHE106 is repaired**,
and relaxing does not repair it.

### There is no motif-drift problem, and the selection is 431

Two claims died here, both of which had been reported as findings: "motif drift is the binding
constraint (apj/amide 380/600, apj/ssapp 486/600, so ssapp holds the motif worse)" and a corrected
selection of "68, all apj". Both came from gating drift over the **whole** motif, which penalises
the residues `pick_release` deliberately hands to the GenKIC loop. The user's objection was the
right one: GenKIC preserves the motif, so where was drift coming from? Measured over 2300
structures:

| target/route/arm | n | **PINNED** med/max | whole-motif med/max |
| --- | --- | --- | --- |
| apj/amide/`omega` | 300 | **0.00 / 0.00** | 1.34 / 2.31 |
| apj/ssapp/`omega` | 300 | **0.00 / 0.00** | 1.41 / 2.65 |
| apj/amide/`loop7` | 300 | **0.00 / 0.00** | 2.09 / 4.05 |
| apj/ssapp/`loop7` | 300 | **0.00 / 0.00** | 2.39 / 4.71 |
| uOR, all arms | 1150 | **0.00 / 0.00** | 1.39 – 2.15 |

**Exactly 0.00, max 0.00, everywhere** — not 0.02, literally zero, because the build pins those
residues with `bb="0"` plus coordinate constraints. The whole-motif figure scales with how many
residues are released: 3 of 8 in `omega`, 5 of 8 in `loop7`. So **`loop7` was judged on fidelity it
was never trying to preserve**; its case now rests on the intrinsic gates alone (157/600 against
`omega`'s 202/600) — still behind, but not by the recorded margin.

`motif_rmsd` is a Kabsch fit of the design's motif CAs onto the native's (`validate.py:184-186`):
no receptor, no relax, no energy. It is as placement-independent as the cis and omega gates, and a
different quantity from `motif_rmsd_relaxed`, which asks whether the *scored pose* kept the motif
where the native put it. With drift gone, the selection is:

| | apj | uOR | total |
| --- | --- | --- | --- |
| sound irrespective of placement | **357** | 74 | **431** |

by route: apj amide 110 / apj ssapp 247 / uOR amide 6 / uOR ssapp 68. `ssmut` contributes nothing.

**The superposition change moved which structure passes.** Fitting on pinned residues
(coordinate-identical to the input scaffold) recovers the input frame exactly, where the old
whole-motif fit was pulled by the sampled residues, so every receptor distance shifted. The sole
full passer became `apj short__ssapp__DCYD-CYD/short_0019` at 2.23 Å, while
`apj short__amide__GLY-GLY/short_0027` — reported as the sole passer earlier the same day — moved
2.35 → **1.76 Å** and fails. The count is still 1 of 3750. **Treat that instability as the
result**: a change in how the fit is defined, with no coordinate altered, reshuffled which
structure passes. It is independent support for standing decision 8.

### Settled: the `omega_max_dev ~ 15.07` constant

Logged as "too tight to be sampling and unexplained". It is the **frozen motif-interior
pre-proline bond**, inherited from the relaxed input and unreachable by the build because the
MoveMap holds motif backbone at `bb=0`: apj **15.08°** at PHE106-PRO107 and uOR **12.68°** at
PHE105-PHE106 on every relaxed scaffold, matching the observed modes exactly. So in the fixed arms
`omega_max_dev` reports the INPUT, not the build, and barely discriminates. `run_geometry_test.py`
also emits **`omega_max_dev_added`** over sampled bonds only — 3.13° (amide) and 7.39° (ssapp) on a
sample apj structure against the headline 15.07. Compare arms on that column. *(uOR's worst bond is
at PHE105-**PHE106**, the same residue as defect B.)*

### Why appending idealised beta-strand residues will not reach disulfide distance

Considered and rejected on existing data. Terminal CB-CB on the relaxed scaffolds: apj short 5.66 /
medium 6.20 / long 5.58; uOR short **4.25** / medium 5.87 / long 5.57 (register 209 on all six).
Symmetric extension preserves `i + j = 209` exactly — which is the problem: staying on the ladder
keeps the ladder's strand separation. **medium IS short extended by one each side and long by two
more, so the triple is already an empirical test, and it oscillates (5.66 → 6.20 → 5.58) rather
than converging.** A disulfide needs CB-CB ~3.8–4.1 Å, hence `Disulfidize`'s `max_cb_dist=5`
screen. uOR/short at 4.25 Å is the one narrow-pleat case and the only scaffold where `ssmut` was
ever available — not a coincidence. Reaching S-S range requires curling the termini OFF the
ladder, which is what GenKIC already does.

## The geometry fixes that produced the first valid macrocycles (2026-10-30 → 11-01)

**Array 50395153, 24/24 COMPLETED, 3750 structures.** Two questions got answered and they have
opposite answers; do not quote one as the other.

**1. Did the anchor-junction fix and `omega_trans` work? Yes, cleanly.** Production gate over all
600 `omega`/`amide` structures: **zero cis bonds**, against cis-at-the-junction in 270 of 270
before. Omega planarity fails 15 (5%) on each target; closure `O···N` 45 (15%) apj, 53 (18%) uor.

| arm, amide route | apj/short | apj/medium | uor/short | uor/medium |
| --- | --- | --- | --- | --- |
| `base` (control) | 1/150 | 1/150 | 0/150 | 0/150 |
| **`omega`** | **106 (71%)** | **99 (66%)** | **117 (78%)** | **81 (54%)** |
| `loop7` | 109 (73%) | 95 (63%) | 63 (42%) | 75 (50%) |

**`base` stayed broken at 1–2 of 600 even with the junction fix applied, and that is what makes
this a result.** The `SetTorsion` went into *every* arm; if it had been sufficient alone, `base`
would have recovered. It did not. The junction fix *unblocked* `omega_trans`; **`omega_trans` is
the active ingredient.** `loop7` buys nothing — ties `omega` on apj, much worse on uor/short
(42% vs 78%) — and is dropped, saving 8 of 24 tasks of future compute. (These per-arm yields come
from the geometry test's own loose `valid` column; see the gate-parity section for the corrected
production numbers.)

**apj/medium builds again**, 150/150 in every arm against 0 before, fixed as a *side effect* of the
junction fix. Diagnosed by jobs 50391482 / 50394065: GenKIC's `loop_bump_check` rejecting on
**external** clash, 162 of 162 attempts, while a `nobump` run succeeded in 7 s — the cis junction
was folding the loop into the receptor. The `fix_balanced` / `fix_cside` candidates in
`scripts/repro_apjmed/` were never needed and never applied.

**2. Do the designs pass production validation? Almost none.** The geometry gates are no longer
what rejects them — see the corrected verdict above (1 of 3750, 13 with the receptor artifact
excluded). The gate-failure profile that made this look worse than it was, same 600 structures:
motif-receptor clash 94% apj / 100% uor, "motif drift" 68% / 59% (**retracted** — whole-motif
artifact), seed handedness 56% / 57%, self-contact 48% / 60%, unexpected D residue 98% on uor.

**The anchor junction itself.** `PeptideStubMover` builds every appended peptide bond at
**omega = 0** (cis) and never sets it — across the 270 geometry-test structures that append
anything it measures **0.000 ± 0.04°**, a constant rather than a distribution. `omega_trans` cannot
reach it: the bond joining the motif to the first appended residue is the loop's **anchor
junction**, one residue outside the chain GenKIC closes, and trying to perturb it is fatal rather
than a no-op (`apply_set_dihedral` searches the atom list *"excluding the anchors"* and
hard-asserts). `FastRelax` cannot repair it either (`bb=0` on motif backbone). The fix is a
`SetTorsion` pinning that one omega to 180, emitted after `PeptideStubMover` and before GenKIC,
deliberately independent of `protocol.omega_trans` because it is a build defect, not a sampling
choice. Full diagnosis and the controlled ssapp experiment: `cyclize/README.md`, "The anchor
junction". **The general lesson: when a geometry metric comes back as a *constant* rather than a
distribution, suspect a builder default, not the sampler.**

### Torsion energy, from the build scorefiles

Medians, amide route, from the 75 variant `score.sc` files:

| target/scaffold/arm | omega | rama_prepro | fa_rep | total |
| --- | --- | --- | --- | --- |
| apj/short/`base` | 10.4 | 22.0 | 18.5 | 59.5 |
| apj/short/`omega` | **2.4** | 17.2 | **9.1** | **34.7** |
| uor/short/`base` | 15.4 | 33.2 | 21.6 | 99.0 |
| uor/short/`omega` | **4.5** | 26.4 | **10.7** | 69.8 |

Three readings: the **omega term confirms the fix on a different instrument** (10.4 → 2.4 apj,
15.4 → 4.5 uor); **`fa_rep` is 9–11 against the archived set's ~3300**, so the self-intersection
that swamped `total_score` is gone; and **uOR's `rama_prepro` stays high** (26–33 vs apj's 16–22)
where the relax was expected to close the gap — exactly what the surviving D-PHE106 predicts.
These are build-time `score.sc` values and are **not** comparable to rescored numbers; use them to
compare arms within this run and nothing else.

### Two defects this readout exposed

**A. The `valid` column omitted the clash gate its own sbatch header documented.**
`run_geometry_test.py` computed `intra_min` and never read it, while production `validate.py`
enforces `INTRA_MIN = 3.0`. Applying it drops the amide `omega`+`loop7` total from **745/1200 to
357/1200**. Fixed 2026-11-06 as one of the five gate-parity divergences.

**B. The relaxed uOR scaffolds still contain a D residue — PHE106.** The relax fixed 5 of the
original 6; 106 survived, in `uOR_scaffolds_relaxed/{short,medium}.pdb` and in
`uor_complex_relaxed.pdb`, propagating into 98% of uOR designs. **uOR is still building on an
inverted stereocentre at a motif position.** Standing decision 1 is amended for it.

### Earlier attempts, kept for the traps they document

* **Array 50321818 exited 0 having built nothing.** All 13 tasks that ran report `no structures
  produced`, in every arm including `base`, and every task exited **0** — `sacct` says COMPLETED
  and only the logs say otherwise. **Do not read a COMPLETED geom_test as a result; read the
  `structures produced` line.** Cause: the test passed **`-s <target>_complex_relaxed.pdb`**, the
  two-chain complex, while `build.xml` numbers residues from 1 within the *excised peptide*, so
  `PeptideStubMover` appended the turn onto residue 8 of the **receptor** and GenKIC walked off the
  chemical graph (segfault in `addloopgeometry` → `append_residue_by_bond` →
  `get_chemical_root_and_anchor_atomnos`). Production was never affected — `build.py:297` puts the
  *scaffold* in the manifest. It also dropped three flags `runner.command` sets deliberately, and
  with `-in:detect_disulf` left at default the ssapp/ssmut tasks aborted differently
  (`std::out_of_range: map::at`). **Fixed by sharing the list**: `runner.BUILD_FLAGS` holds the
  pose-chemistry flags and both production and the test use it, so a test can no longer build a
  different pose from the thing it is testing. Pinned by `test_geometry_test_input`.
* **Array 50344068 (24/24, 285 structures, 0 valid)** is the run whose arms separated exactly as
  the junction diagnosis predicted — apj/short amide `base`/`omega`/`loop7`: omega_max_dev median
  48.9 / **17.9** / 21.4, closure median 1.66 / **2.19** / 2.17, closure gate 10/45 / **25/45** /
  17/45, total cis 212 / **119** / 114. Excluding the junction bond took `cis == 0` from 0/15 to
  **15/15**. `loop7` gave the best planarity of any arm (omega < 30° in 42/45 against `base`'s
  9/45): terminal flexibility helps sampling quality but cannot reach the anchor bond.
  The same run also caught **the intra-peptide clash gate rejecting the native motif** — it read
  2.76–2.81 Å on the relaxed inputs against a 3.0 Å threshold because it scored hydrogen bonds as
  collisions, the same type-blindness flagged once before at 3.4 Å. Fixed by skipping N/O-with-N/O
  pairs; see `cyclize/README.md`, "Clash threshold". `pick_release` drains the N side first (`variants.py:131-133`), so `loop7` extended
  `[9,10,1,2,3]` to `[9,10,1,2,3,4,5]` — every added residue on the far side from the junction.
  Extending *toward* it would put the anchor in the loop, but on apj/short that anchor is **E108,
  a 2.8–3.3 REU hotspot**, and `releasable()` correctly refuses it.
* **The input relax was resubmitted as a fan-out.** The first attempt (50318433) ran `nstruct 10`
  serially in two tasks against a 3 h wall; measured ~18 min/decoy on uor and **~32 min on apj**,
  so apj needed ~5 h 20 m and would have been killed at ~6 decoys. It is now **one decoy per array
  task** (array **50326999**, 20/20 COMPLETED), followed by re-excision (job **50319161**). The 3 decoys already written were kept and merged — `reexcise_motifs.py` globs
  `relax*.sc` rather than reading a single scorefile, and skips any PDB with no scorefile row,
  since that is a partial write from a killed job and **a NaN score silently wins a `min()`**.

## The i+1 cohort (2026-11-13 rebuild, 2026-12-16 gate and relax)

The archived i1 designs (`runs/20261029_designs_*_i1.VOID/`) predate the anchor-junction fix and
`omega_trans` and **cannot be rescored into validity — rebuild, not rescore.** `apj_i1/cyclize.json`
is byte-identical to `apj`'s apart from title, `routes` and `redesign_i1` — same complex, same
scaffolds — so the rebuild needed **no input relax and no motif re-excision**, only the
`sweep_seeds()` enumeration. Both are targets in `run_geometry_test.RELAXED`, with `sweep_seeds()`
threaded through the build, `relax_rescore.context()` and (since 2026-12-16)
`rescore_geom_test.variant_index()`.

Array **52281659**, 8 cells (2 targets x 2 scaffolds x {`omega`, `loop7`}), amide only, 1050
structures per cell (21 swept identities x nstruct 50), from the same relaxed inputs as the main
cohort. One task per cell rather than per seed group, so a cell lands in ~10–17 min and the array
respects the aggregate-to-10-minutes rule. `base` omitted as the already-established control. Smoke at nstruct 2 gave 29/42 valid, in line
with the parent run's ~71%.

**It is cleaner than the parent cohort, which is the result the sweep was for.** On
`apj_i1/short/omega`: intrinsic validity **71.5%**, seed-handedness failures **73/1050** against the
parent's 339/600, **0** cis bonds against 562, and **683 of 1050 (65%)** pass the
placement-independent gates against ~6–9% for the parent amide cohort. Those 683 cluster to **37**
conformations at 1.0 Å with all 21 identities still represented and a median basin of 19 — an
**18.5x** cut in relax cost, and an independent reproduction of the inertness finding on structures
built through the fixed pipeline.

**`uor_i1` is uninterpretable** — defect B again, and both its `omega` cells produced **0** valid
structures (its loop7 cells gave 183 and 138). It was built for symmetry with `apj_i1`.

Two bugs would have made this cohort silently vanish, both fixed 2026-12-16:

* `rescore_geom_test.variant_index()` enumerated the `TURN_SEEDS` grid for every target. The i1
  cells sweep i+1 instead, so every variant dir missed the index and was skipped as "not in the
  enumeration" — the rescore would have written **0 rows and looked like a clean no-op**.
* `relax_rescore.sbatch` never passed `--geom-test`, so every array read
  `20261030_geomtest_50395153` whatever `WORK` said. Silent for a same-tree re-run, fatal here.

Two argument defaults were made required after near-misses in this cohort: **`--seeds` is
required for an i1 target** (the old default shares `ASN-GLY` with the sweep, so forgetting it
would have built 1 variant of 21 and exited 0), and **`inspect_set.py --out` is required** (the
old default was reused across runs and the script copies in without pruning, which is why
`runs/20261030_inspect.VOID/` has a 24-row manifest describing 76 PDBs).

**The in-tree `result.csv` files are not a rescore.** They carry the build's intrinsic gates only —
no motif drift, no receptor clash, no `reasons` — so they cannot drive `--plan`. Rescoring one
1050-structure cell costs **8m59s** on one core, so the 8-cell tree is ~72 min single-threaded.

**Do not re-run the i+1 sweep with more nstruct**: sampling is saturated and i+1 is
conformationally inert, so more of either buys nothing. The point of the sweep is that i+1 can be
chosen on chemistry and interface score without costing closure.

### The relax landed, and the clash gate was over-rejecting (2026-12-17)

Array **56134609**, 38/38 chunks exit 0, **672 rows** (336 representatives x 2 arms), no
`post_error`, 1344 PDBs. Submitted `--partition=possu --qos=high_p`: the possu *account* sat above
the `normal` QOS `MaxSubmitJobsPerAccount` ceiling of 3000 for a full day on one user's ~2950-task
`owners` array. That is a submit-count cap, not contention — the possu partition itself was idle.

**The headline.** A third of what the rigid gate rejected clears the receptor after a restrained
relax *without* moving the pharmacophore:

| | basins | designs |
| --- | ---: | ---: |
| both arms clear | **116** (34.5%) | **478** (32.5%) |
| `loose` only | 17 (5.1%) | 75 (5.1%) |
| `tight` only | 10 (3.0%) | 21 (1.4%) |
| neither | 193 (57.4%) | 898 (61.0%) |

`tight` holds the motif to **0.041 Å** median (0.266 worst) against `loose`'s 0.290, yet the two
clear the receptor to the same degree (median closest motif approach 2.57 vs 2.55 Å). Only 5.1%
cleared by sliding the motif. **This supersedes the n=2 smoke evidence; it is n=336.**

**`medium` is dead.** `apj_i1/short/loop7` clears both arms in 66 of 121 basins;
`apj_i1/medium/loop7` manages **2 of 117**. Drop `medium` from any further i1 work.

**The real cost is ring damage: about half of every relaxed structure comes out chemically broken**
— geometry still OK in 48.2% (`loose`) and 47.9% (`tight`), with closure out of range in 70/66 and
omega > 30° in 36/42. Every input passed these gates, so all of it is relax damage, and the rate
being identical across arms means it is not a restraint-tightness problem. **Restraining omega
through the relax is the obvious fix and is not yet done.**

**Amended 2026-12-18 by the paired control: "about half comes out broken" is two different
things, and only one of them is damage.** Pairing every relaxed row against its own pre-relax row
in `rescore.csv` (the same metric, the same structure -- see the standing rule on as-is controls)
the medians barely move: `intra_min` 3.14 -> 3.05, `intra_min_polar` 2.88 -> 2.82, `closure_ON`
2.22 -> 2.23, `omega_max_dev` 15.08 -> 16.40 (tight arm, n=336). Two separate readings follow.
(1) The **largest** failure bucket is not the ring at all but **self-contact, 181 of 336 tight-arm
rows**, and it is a knife-edge gate: inputs sit at a median 3.14 A against a 3.0 A threshold, so a
0.07 A median shift flips a third of the cohort. That is the gate sitting inside the distribution,
not the relax breaking molecules. (2) The ring damage is real but lives in the **tail** -- closure
p10 2.11 -> 1.63 -- and it is **concentrated in `medium`**: of the tight-arm rows failing closure
or omega, **82 are apj_i1/medium/loop7 (of 117) against 4 of 121 in apj_i1/short/loop7**. Since
`medium` is already dropped, restraining the ring buys the cells that matter very little.

**The actual cluster reduction is 4.4x, not 18.5x.** 1472 selected → 336 representatives, 188 of
them singletons. `apj_i1/short/omega`'s 18.5x is the outlier; `loop7` releases more of the motif to
GenKIC, samples wider and collapses far less (`apj_i1/medium/loop7` only 1.4x). The sentence above
sizing the cohort from that one cell underestimates it by 4x — **do not size a run from one cell.**

### Selection, and a torsion-energy readout that is not the build one

`scripts/analyze_relax.py` pairs the arms, applies `validate.py`'s thresholds to the `post_*`
columns, weights by cluster size and writes `selected.csv`. **64 of 336 basins (328 designs) are
clean in both arms on both gate families.** Ranking uses the **`tight`** arm — the conservative
measurement, the one that did not buy its interface by moving the motif.

`scripts/peptide_torsion.py` computes torsion energy **peptide-only**, and this is a different
instrument from the build-scorefile readout above. `score.sc` carries `omega` and `rama_prepro` as
**whole-complex** terms over 237 receptor residues plus a ~12-residue macrocycle, so the receptor
dominates and the column compares only within one cell. `p_aa_pp` is excluded from the sum on
purpose: it is sequence propensity, so including it ranks identities rather than geometry.

**All 64 survivors are `short`** — `apj_i1/short/loop7` 39, `apj_i1/short/omega` 14,
`uor_i1/short/loop7` 11, `medium` zero in both targets. Best by `ddg` (tight arm):
`DLEU-GLY__short_0044` −42.9, `DGLN-GLY__short_0026` −42.3, `DMET-GLY__short_0037` −41.1. The
**Pareto front on (ddg, torsion) is two designs**, `DLEU-GLY__short_0044` (−42.9, torsion 3.7) and
`DALA-GLY__short_0025` (−40.8, torsion 3.4) — the best binder is also nearly the least strained, so
the criteria do not conflict. A front is reported rather than a weighted sum because there is no
principled exchange rate between REU of binding and REU of strain.

**Weight by basin before picking.** `DMET-GLY__short_0037` (−41.1) stands for **31** designs and
`SER-GLY__short_0024` (−38.3) for **26**, while the −42.9 leader stands for 2. For synthesis, a
deep reproducible basin at slightly worse score beats a singleton.

These are ~−33 to −43 `ddg` against the as-is cohort best of −25.2, through the full post-relax
geometry gate in both arms. Still Rosetta `ddg` on one relaxed pose, not a binding prediction.
**11 of the 64 are `uor_i1` and remain uninterpretable** — defect B.

**Extracting a macrocycle from a complex is a trap, hit once in this work.** A severed-but-still-
declared connection drops the bonded pair out of countpair exclusion, so Rosetta scores a *bonded*
1.3–1.8 Å contact as a clash — **+168 REU of spurious `fa_rep`** on a thioether test case, which
read as a strained peptide (+160 REU) until the connection was checked. `split_by_chain` preserves
the connection; `grafting.return_region` does not. Always verify the ring survived extraction.

## The two cohorts, side by side (2026-12-18)

`scripts/compare_cohorts.py`, run dir `runs/20261218_cohort_compare/` (report.txt, summary.csv).
Analysis only -- nothing was re-relaxed. The two tables were never count-comparable, so the 431
selection was reduced by **the same script at the same 1.0 A cutoff** the i1 branch used
(`representatives_rescore.py`): **431 -> 222 basins, 162 singletons, 1.9x**, against i1's 1472 ->
336 (4.4x). The 431 relaxed every member, so a basin's number is its representative's own relax
result, not a re-run. Every rate below is reported in both units; gates are imported from
`analyze_relax.py` rather than restated.

**Clean in both arms, both gate families:**

| | designs | basins |
| --- | --- | --- |
| 431 cohort, all | 102 / 431 (23.7%) | 51 / 222 (23.0%) |
| i+1 cohort, all | 328 / 1472 (22.3%) | 64 / 336 (19.0%) |
| 431 amide/apj | 38 / 110 (34.5%) | 13 / 27 (48.1%) |
| i+1 amide/apj | 307 / 1365 (22.5%) | 53 / 275 (19.3%) |

**Per relaxed structure the i+1 cohort is not better -- it is slightly worse.** The comparison that
matters is per structure BUILT, because that is where the sweep was supposed to pay:

| amide/apj | built | selected | clean | per built |
| --- | ---: | ---: | ---: | ---: |
| 431 | 900 | 110 (12.2%) | 38 | **4.2%** |
| i+1 | 4200 | 1365 (32.5%) | 307 | **7.3%** |

**So the i+1 sweep is worth 1.7x end-to-end, not the 7-10x the build-stage gate suggested.** It
wins 2.7x at the build gate (32.5% vs 12.2% selected) and gives half of it back after the relax
(22.5% vs 34.5% clean). The honest statement of its value is not yield at all: it is **53 distinct
clean conformations against 13**, at the same interface quality -- ddG (tight arm, clean set)
best/median **-42.9 / -29.9 over 53** for i+1 against **-40.5 / -31.3 over 38** for the 431. A 4x
wider pick at equal score, with i+1 identity chosen on chemistry, is the result; "a better design"
is not.

Confounds are shown in the report rather than averaged away: the 431 cohort is 73% `ssapp`
(ssapp 19.4% clean vs amide 35.3%, designs), uOR is uninterpretable in both, and the 431
amide/apj basin row is n=27. Do not quote its basin percentages without that n.

## uOR: residues 102-107 are D-amino acids (2026-10-30)

**This is the single cause of every uOR anomaly recorded in this project.** Three earlier
diagnoses are superseded and must not be acted on: "the uOR model is globally strained" (that was
D residues scored against L Ramachandran tables), "the native pair scores as a non-binder" (same
six residues, not a bad receptor), and "the designs' sidechains were never optimised against the
receptor" (the designs are right; the target is wrong). **No uOR number is trustworthy, and uOR
work cannot be rescored into validity.**

**The evidence.** The improper dihedral N-CA-C-CB gives the backbone's chirality:

```
uor_complex.pdb chain A        controls (0 inverted in each)
  100 VAL  +57.7                uOR receptor chain B    0 / 277
  101 SER  +58.1                apj nanobody chain A    0 / 107
  102 TYR  -50.3  <-- D         9v32 H / L / A          0 / 545
  103 ASN  -53.5  <-- D
  104 PHE  -53.7  <-- D        L-residues in this chain: +57.6 +- 1.3 deg
  105 PHE  -64.2  <-- D        (sign convention fixed against experimental 9v32,
  106 PHE  -91.7  <-- D         where every residue is L by definition)
  107 ARG  -53.7  <-- D
  108 SER  +57.8
```

Six consecutive residues, **exactly the CDR3 tip, exactly the transplanted motif**, with sharp
boundaries at 101/102 and 107/108. Bond lengths through the region are normal (N-CA 1.48–1.51,
CA-C 1.49–1.55, CA-CB 1.52–1.53 Å), so this is a mirror-imaged backbone, almost certainly a local
Coot refit artifact — the source filename contains "flip" twice
(`Rosetta_9_real_trunc_model_1_flip_fit_J126map-coot-0_flip.pdb`). `prep/nanobody_gpcr_prep.md`
checked occupancies, altlocs, missing atoms and bond lengths, but **never chirality**. Two
details in `validate.py` then let the consequence through unnoticed, and they were **two blind
spots in the same function**: `superimpose_on_motif` fits on **CA only**
(`cyclize/cyclize/validate.py:170`, still true — nothing constrains the sidechains of a transplant
whose whole purpose is reproducing sidechain contacts, which is why `interface.py` reports
`motif_rmsd_relaxed` separately), and `min_receptor_distance` was called with
`skip_nums={motif residues}` (`cyclize/cyclize/validate.py:189`), so the 2.2 Å clash filter was
measured **only on residues the design added** — a motif Tyr at 1.08 Å was invisible by
construction, which is how 68 of 68 passed. **Fixed in `c369694`**: motif residues now get a
slacker `motif_clash` threshold (2.2 Å) instead of being skipped. It
propagated into all three uOR scaffolds (short is 8 residues of which **6 are D**), into the
`uor_nb` alanine scan that selected the motif, and into every uOR design. apj scaffolds: 0.

**The mechanism: Rosetta silently re-imposes L.** The PDB labels these residues with standard L
three-letter codes, so Rosetta assigns L residue types on read and rebuilds CB and the sidechain
from ideal L internal coordinates. A CA-restrained `FastRelax` on chain A alone makes that visible:

| | `total_score` | `rama_prepro` | `omega` | D-residues |
| --- | --- | --- | --- | --- |
| input | +45.3 | **31.96** | 3.01 | **6** |
| relaxed | −339.1 | **9.50** | 9.29 | **1** |

**That is not a repair.** Energy minimization cannot invert a stereocentre; the apparent fix is the
L rebuild, and its price is sidechain tips moving up to **6.70 Å** (Arg107) and **6.65 Å**
(Phe104) while the backbone holds within 0.72 Å.

**How it produces the clash.** The designs are built correctly as L and then CA-superimposed onto
**D** target coordinates. Backbone matches; CB lands on the opposite side:

| native | dCA | dCB | |
| ------ | --- | --- | --- |
| 100, 101 | 0.52, 0.49 | 0.88, 0.46 | L in native — normal |
| 102 TYR | 0.42 | **2.02** | D in native, rebuilt L |
| 103 ASN | 0.25 | **2.33** | D in native, rebuilt L |
| 104 PHE | 0.28 | **2.22** | D in native, rebuilt L |
| 105 PHE | 0.34 | **2.59** | D in native, rebuilt L |
| 106 PHE | 0.14 | **0.24** | **D in native, and the design kept it D (−91.6 vs −91.7)** |
| 107 ARG | 0.28 | **2.68** | D in native, rebuilt L |
| 108-111 | 0.18-0.57 | 0.07-0.61 | L in native — normal |

**Residue 106 is the control that settles it** — the one motif residue the build left as D is the
one whose CB does not move. The per-atom gradient on `long__amide__DALA-GLY__c00` vs native Y102
rules out the rotamer explanation outright: `N 0.23  CA 0.17  C 0.09  O 0.09 | CB 2.21  CG 2.56
CZ 3.26  OH 3.64`. **CB is not a rotamer degree of freedom** — its position is fixed by the
backbone, so a 2.21 Å CB displacement behind a 0.17 Å CA is the signature of inverted chirality and
of nothing else. The consequence at the interface: the design's Tyr reaches **1.01–1.08 Å** of
LYS238, where native Y102's closest receptor contact is an ordinary 2.48 Å (CD1–CD 3.39 Å). That
is why **68 of 68** built uOR complexes carry a sub-2.0 Å interchain pair (mean closest approach
**1.19 Å**, worst 0.77) against apj's 26 of 55 at a mean 1.80 Å, while the native
`uor_complex.pdb` is clean — nothing under 2.0 Å, closest 2.27 Å. The transplant creates the
clash; the input pose does not have it.

**Practical consequences.**

1. **A relax cannot decide the hand and will always silently choose L**, because of the residue
   naming. Do not use it as the repair, and do not read the `rama_prepro` drop as evidence of one.
2. **The hand must be settled against the original J126 density.** If the Coot backbone is
   mis-built and the protein is really L, Rosetta's L-ification points the right way but the
   sidechain positions it invents sit 2–7 Å from the deposited ones and must be re-refined. If the
   density supports the deposited sidechains, the backbone has to be rebuilt to match. Worthwhile
   for the structural record; **off the critical path** for design.
3. **If a D residue is ever intended, it must carry a D residue type** (`DTY`, `DPH`, `DAR`, …).
   Under standard L names Rosetta converts it without warning — which is exactly how this survived
   an alanine scan and two full design sweeps. **Add a chirality check to the prep pipeline.**
4. **Repair D-PHE106 before any uOR rebuild.** It is the residue the automatic L rebuild could not
   resolve (improper −88.3, neither clean L nor clean D), so it will not fix itself on the next
   read. uOR is parked behind apj anyway, but this must be done before, not after, and "we relaxed
   it" does not count as having done it.

**Not a fix: re-aligning designs onto a relaxed input pose while keeping the ORIGINAL scaffolds.**
The clash is on the design side; relaxing the input moves K238 and native Y102 by tenths of an Å,
which cannot absorb a 2.6–3.9 Å sidechain displacement. The 2026-10-30 rebuild does something
different and is *not* contradicted: it re-excises the motif **from the relaxed pose itself**, so
scaffold and alignment target are the same object and the mismatch disappears by construction.
**One consistency requirement follows:** the alignment target and the receptor must come from the
same pose. They currently do — `uOR_scaffolds/{short,medium,long}.pdb` are excised verbatim from
`uor_complex.pdb` chain A at 0.000 Å CA deviation. **If the uOR receptor is ever replaced, the
scaffolds must be regenerated from that same replacement pose** or every design inherits a
systematic offset.

## The archived design set: 0 of 311 complexes are geometrically clean (2026-10-30)

Archived to `$OAK/bvbell_archive/xlink_cyclize_invalid_geometry_20261030.tar.gz` (72 MB, 10274
files; one tarball because OAK was at 93% of its inode quota and `$GROUP_HOME` at 99% of volume).
Full diagnosis in `cyclize/ARCHIVE.md`. Three independent defects, all in the build, none visible
to any metric then in use:

**1. The closure carbonyl oxygen is misplaced in 57% of amide designs.** At the ring-closure bond
of `apj medium__amide__DPRO-GLY__c00`, `O···N` is **0.38 Å** against an ideal **2.25**, with
`O=C–N` at **16.3°** against 123 — the oxygen sits on top of the next residue's nitrogen. Purely a
closure defect: all **2627** internal peptide bonds measure 2.23–2.29 Å. It affects **136/239**
amide complexes (median 1.85 Å, min 0.14), in raw build output as well as scored complexes.
*(Attribution: that structure was the geometry-ranked inspection set's top pick, not the dG-best
design. The dG-best, `apj short__amide__DPRO-GLY`, has a correct 2.23 Å closure and fails on
flanking omega instead, at −75° and +45°.)*

**The closure is paid for by wrecking its neighbours**, by ring-distance from the closure bond:

| distance | n | non-planar >30° | cis (non-Pro) |
| --- | --- | --- | --- |
| 0 (the closure bond) | 239 | 0% | 0% |
| **1 (flanking)** | 478 | **47%** | **50%** |
| 2 | 478 | 24% | 43% |
| 3 | 478 | 1% | 0% |
| 4+ | 1193 | 0% | 0% |

`PeptideCyclizeMover` constrains the closure `C–N` and nothing else — hence the pristine row 0 —
so GenKIC buys the ring by flipping the neighbours cis and twisting them out of plane.

**2. Omega is not planar.** Across all **314** built complexes (311 carry a scored `interface.csv`
row, the denominator for validity): **281/314 (89%)** have at least one bond >30° from planar;
**476/3716 bonds (13%)** are non-planar, worst deviation median 65°, **max 90°** — a 90° amide has
no partial double-bond character, i.e. it is not a peptide bond; **618 non-proline cis bonds**
against 25 legitimate cis-Pro, i.e. **17%** where real proteins run ~0.03%. **Introduced by the
build, not inherited**: no bond in any input chain exceeds 30° (apj nanobody tops out at 25.2°,
uOR at 10.3°, experimental 9v32 at 21.1°), and the ≥30° population lands specifically at the turn
and the ring-closure seam — in `apj_i1 long__amide__DALA-GLY__c01` the two broken bonds are
`1 ALA→2 LYS` at **90.0°** (adjacent to the seam) and `13 DAL→14 GLY` at **70.8°** (in the turn),
while every motif-interior bond between them matches the input exactly.

**3. The rings self-intersect**, which is the *symptom* of 2. `CA8–CA10` **1.87 Å**, `CA7–CA10`
2.40, `CA1–CA9` 2.84, worst non-adjacent heavy-atom pair `7:C–10:N` **0.64 Å**. GenKIC found a
valid *closure* that is not a valid *structure*. Across 143 apj structures the worst non-adjacent
intra-peptide contact has median **2.43 Å**, p25 1.39, min 0.38, max 2.99. **Count genuine
self-intersection as 80 of 143 (~56%)**, not all of them: the original ≥3.4 Å cutoff ignored atom
type, and of the rest 56 are polar contacts at 2.5–3.0 Å (hydrogen bonds) and 10 nonpolar.
Disulfides are better but not clean — `short__ssapp__DCYD-DCYD` runs 1.72–1.93 Å; note the Cys
pair is non-adjacent so the S-S can masquerade as a clash, and it does not here (SG-SG a
legitimate 2.37–2.52 Å; the offenders are backbone overlaps such as `2:O–10:CB` at 1.93 Å).

**The bottom line:**

| amide (239) | surviving | | disulfide (72) | surviving |
| --- | --- | --- | --- | --- |
| closure `O···N` 2.15–2.35 Å | 75 | | no non-proline cis near the closure | 1 |
| + no non-proline cis near the closure | **1** | | + flanking planar | 1 |
| + flanking bonds planar (<30°) | **0** | | + no self-intersection (≥3.0 Å) | **0** |

**Why nothing caught any of it.** `O` and `N` are a **1-3 pair through `C`**, which `fa_rep`
excludes, so a 0.14 Å overlap costs literally nothing in score (`corr(closure O···N, total_score)
= +0.10`); the intra-peptide clash scan skipped the closure pair by construction; `validate.py`
tested motif RMSD, seed phi and receptor distance, none of which involve the oxygen. GenKIC runs
`loop_bump_check` and `rama_prepro_check` but **has no omega filter**. `FastRelax` cannot repair
any of it because the MoveMap freezes motif backbone at `bb=0`. The scorefunction *did* flag it —
build-time `score.sc` reads `omega` 34.7 and `rama_prepro` 40.9 — but `fa_rep` **3278.8** swamps
them in `total_score` (3358.7) and nothing downstream filtered on any of these. Decomposed on one
complex: receptor alone −270.5 (`fa_rep` 350.8), **peptide alone +3415.8 (`fa_rep` +3337.1)**.

**And `dG_separated` is structurally blind to it**: intra-peptide energy appears in both the
complex and the separated-chains term and cancels exactly, so a self-intersecting peptide pays no
penalty while its collapsed mass buries extra surface and gains `fa_atr`. The ranking was
selecting *for* the defect — `corr(intra, total_score) = −0.61`, and all seven top designs by dG
sat at 0.38–0.69 Å. That is standing decision 3.

| worst intra contact | n | median `total_score` | median dG |
| --- | --- | --- | --- |
| < 1.5 Å (severe) | 39 | 2016 | **−8.3** |
| 1.5 – 2.5 Å | 40 | 1191 | +9.1 |
| 2.5 – 3.0 Å | 64 | 1017 | +9.4 |

**`validate.py` now gates all of it** (`c369694`): no cis bonds at all, omega planarity,
route-aware closure geometry, intra-peptide clash (3.0 Å, 2.6 Å for N/O pairs), and chirality.
**The gates reject 314 of 314 archived complexes with zero false passes** — cis 311, intra 288,
omega 270, closure_O 143, ss_dist 48, ss_chi3 14 — with 21 test assertions. The protocol fix is
`omega_trans` (default on). Both landed *before* the rebuild, which is the point.

**Three counts in the archived analysis do not reconcile. Flagged, not silently fixed.** None
changes the conclusion — every path leads to 0 of 311 — but do not quote the individual figures as
exact: "80 clashing / 56 polar / 10 nonpolar" sums to **146** against a stated denominator of
**143** (the binned table sums correctly to 143 but gives 79 and 64); "**281/314** non-planar"
against the gate regression's **omega 270**, same quantity and threshold; and the closure-O defect
"affects **136/239**" while the *slacker* 2.05–2.45 Å gate rejects **143**.

## Scoring a closed design

The mechanics are in `cyclize/README.md`, "Scoring a closed design", and the headline is that
**reading a cyclic pose naively gives the wrong `rama_prepro`, silently, and wrong at exactly the
turn residues** — on `short__amide__ASN-GLY` the naive total is 22.8 against a true 29.4.
`<PeptideCyclizeMover/>` fixes it for amide designs; for the disulfide routes the naive read is
already correct and applying that mover instead *creates* a bogus number. Per-residue sums need
`residue_energy_breakdown`, not `PerResidueEnergyMetric`.

`scripts/rescore.py` implements it (route-aware, `<target>/rescore/rescore.csv`, ~25 s/target over
the representatives) and reproduces the reference measurement exactly. Comparing each
representative's run-time `score.sc` against its clean rescore separates the routes the way the
`ssapp` phantom-terminus bug predicts: **`ssapp` +10.61 REU mean** over a tight +9.4 to +12.2 band
(the phantom), **`amide` +4.06** over a loose +0.8 to +7.7 (unexplained, probably PDB coordinate
rounding through a steep potential, and harmless to ranking since every structure takes the
identical path). **A rescored number is therefore not comparable to a number lifted from
`score.sc`.**

## Interface scoring

`scripts/interface.py` builds the two-chain complex (designs are peptide-only; chain B is never in
the pose) via `validate.superimpose_on_motif` and scores it through RosettaScripts. Rewritten
2026-10-30; three fixes, all default-on, which together change every number the script had ever
produced, so **pre-10-30 `interface.csv` files are superseded and must not be compared across the
change**:

| fix | what it does | why |
| --- | --- | --- |
| restrained relax | CA-restrained `FastRelax` (sd 0.5 Å, 1 repeat) before `InterfaceAnalyzer`, the validated 50216944 protocol | the old script repacked sidechains and never relieved backbone, so a superposition clash no rotamer could escape read as a huge positive dG |
| `--native` | scores the excised motif in the receptor through the same protocol, one per scaffold, reporting **`dG_vs_native` = design − native** | `dG_separated` has no reference state, so an absolute REU figure means nothing. This is the column to read |
| `-ex1 -ex2` | extended rotamers on every repack | the emitted XML carried no TaskOperations, so the repack ran on the default library |

**`motif_rmsd_relaxed` is measured in place, with no re-fitting**, deliberately differing from
`validate`'s measurement. Re-fitting answers "is the shape still similar"; the question here is
whether the pharmacophore is still *where the native put it*. Re-fitting a drifted motif back onto
the native and calling it faithful is exactly the error the column exists to prevent. `pep_shift`
records how far the whole peptide travelled.

Verified end to end 2026-10-30 on one archived apj design plus three native references. The design
is invalid and the numbers are not a result; the machinery is what was being tested:

| structure | motif_rmsd | → relaxed | pep_shift | dG_sep | dG_vs_native |
| --- | --- | --- | --- | --- | --- |
| `long__amide__ASN-GLY__c00` | 0.361 | **0.594** | 0.607 | −54.1 | **−1.03** |
| `native__long` | 0 | 0.224 | 0.224 | −53.1 | 0 |
| `native__medium` | 0 | 0.282 | 0.282 | −46.4 | 0 |
| `native__short` | 0 | 0.263 | 0.263 | −42.8 | 0 |

Three things to take from it. **The natives are a built-in consistency check and they pass** — for
a native, `motif_rmsd_relaxed` and `pep_shift` measure the same thing and come out identical to
three decimals, which they must. **The relax moves the design visibly** (0.361 → 0.594). And **the
native reference resets the scale**: the excised apj motif alone scores −42.8 to −53.1 REU, so a
design at −54.1 is roughly *native-equivalent*, not the "−25 REU binder" the as-is pipeline
implied. Expect `dG_vs_native` near zero to be the honest baseline a macrocycle has to beat; the
native's own `total_score` is **−947** against the ~+3300 of strain the archived designs carried.
Cost ~3 min/structure (12.5 min for four) against ~3.6 s before, so it is an sbatch job.

Two caveats survive: **`dG_cross` is void whenever the relax runs** (VirtualRoot changes the fold
tree; it reads 0.000 and is no longer written) — use `dG_separated` and `ddg`, which are consistent
across both arms; and the native reference is a **linear** peptide so it alone never gets
`PeptideCyclizeMover`, correct since the native is not a macrocycle but the one respect in which it
is not treated identically. `--no-relax`, `--no-native` and `--no-ex` reproduce the old numbers for
regression only, and all three have affirmative spellings so a submission script can state its
protocol rather than imply it by omission.

### Job 50216944: the uOR clash is fully recoverable

Nine complexes scored as-is and after a CA-restrained FastRelax through the identical protocol
(`scripts/relax_interface.sbatch`, results in `scripts/relax_iface/`, logs
`logs/relax_iface_50216944_*.out`). The as-is arm is validated: it reproduces
`long__amide__DPRO-GLY__c00` at `dG_separated` 367.635, matching the committed CSV exactly.

| structure | as-is `dG_separated` | relaxed | closest approach |
| --- | --- | --- | --- |
| uor `long__amide__GLY-GLY` | +369.2 | **−33.0** | 0.77 → 2.88 Å |
| uor `long__ssapp__DCYD-DCYD` | +401.1 | **−29.9** | 1.45 → 2.85 Å |
| uor `medium__amide__ASN-GLY` | +526.0 | **−31.2** | 1.14 → 2.45 Å |
| uor `long__amide__ASN-GLY` | +367.3 | **−24.1** | 1.29 → 2.73 Å |
| uor `short__ssmut__CYS-CYS` | +913.0 | **−20.8** | 1.09 → 2.64 Å |
| uor `long__amide__DPRO-GLY` | +367.6 | **−14.2** | 1.15 → 2.76 Å |
| apj `short__ssapp__DCYD-DCYD` | −19.4 | −44.5 | 2.49 → 2.52 Å |
| apj `short__amide__DPRO-GLY` | −20.7 | −37.4 | 2.44 → 2.57 Å |
| apj `short__ssapp__CYD-CYD` | −22.4 | −36.8 | 2.36 → 2.51 Å |

**So the ~400 REU was this protocol's refusal to relieve backbone, not the input model** — one
sidechain overlap no rotamer could escape dominated the entire number. (uOR's committed range is
**+368 to +1208 REU** over all 68 rows; earlier versions of this file said "+370 to +413" and
"+370 to +913", both understating the top.)

Three bounds on that conclusion:

- **The relax arm is not a neutral control.** apj improves 15–25 REU too, so relaxed and as-is
  numbers are not comparable and the whole set must be rescored before anything is ranked. The
  relaxed ordering already differs: `short__ssapp__DCYD-DCYD` (−44.5) overtakes
  `short__amide__DPRO-GLY` (−37.4).
- **The relief comes from moving the design.** The receptor barely moves (CA RMSD 0.13–0.17 Å) but
  the peptide does: 0.43–0.72 Å on uOR, up to **1.26 Å (max 2.88)** on apj `short__amide__DPRO-GLY`
  — comparable to the whole motif-fidelity budget against original motif RMSDs of 0.09–0.65 Å.
  That is now measured (`motif_rmsd_relaxed`, `pep_shift`) rather than silent.
- **The native-pair "floor" did not survive.** The control reported uOR `dG_separated` +34.4 /
  +41.7 / +45.2 and `total_score` +180 to +209 by scaffold against apj's −5.7 / −12.9 / −19.1 and
  ~−240, and was read as a floor under every uOR number. Relaxed uOR designs score *below* it, so
  the control was itself an as-is measurement dominated by clash. **Do not quote +34 / +41 / +45
  again** — re-measure it under the relax (`--native` makes that reproducible; no committed script
  reproduced the original). A residual uOR-vs-apj gap of roughly 10–25 REU survives under relax and
  is plausibly the real model-strain penalty.

### `read_scorefile` was silently returning stale data

Found by the first test run of the rewrite, and the trap generalises. Rosetta **appends** to an
existing scorefile and writes its header only once — **`-overwrite` does not cover scorefiles**.
The relax arm emits one more column than the as-is arm, so against a leftover `linear.sc` the
header had 62 data columns and every new row had 63; `zip(header, fields)` truncates to the
shorter, so `description` picked up the second-to-last value, every new row landed under a garbage
key, and **the rows answering the lookup were the stale as-is rows from the previous run**. The
designs came back carrying their old numbers and the three native rows vanished with only a "no
score row" warning. Fixed twice over: the scorefile is deleted before each run, and the parser
re-reads the header whenever one appears and drops any row whose width disagrees with it.
`reexcise_motifs.py` was given the same treatment; `rescore.py`'s `parse_breakdown` identifies its
header by content and would crash rather than mislead. **Any parser that reads a scorefile across
a protocol change is exposed.**

## Results — the original 55-variant grid (archived; read the invalidation above first)

"Closed" and "passed validation" both turned out to mean less than they appear, so every pass rate
here is against filters now known to be incomplete. Every variant closed 50/50. **2750 structures,
1205 passed validation**, regenerated 2026-10-29 after the disulfide reruns.

| target | route | variants | closed | passed | rate |
| ------ | ------- | -------- | ------ | ------ | ---- |
| apj | `amide` | 15 | 750 | 403 | 54% |
| apj | `ssapp` | 12 | 600 | 240 | 40% |
| uor | `amide` | 15 | 750 | 318 | 42% |
| uor | `ssapp` | 12 | 600 | 194 | 32% |
| uor | `ssmut` | 1 | 50 | 50 | 100% |

**Closure is not the discriminator — the scaffold is**: apj short **91%** / medium 22% / long 30%;
uOR short **71%** / medium 27% / long 19%. The shortest motif wins on both targets by ~3x, the
**opposite** of what hotspot coverage predicts (short keeps only 60–67% of the alanine-scan
signal). Best by pass count: apj `short__amide__{ASN,DALA,DPRO}-GLY` all 50/50, best motif RMSD
**0.09 Å**; uOR `short__ssmut__CYS-CYS` 50/50 at **0.00 Å** (it reproduces the native backbone by
construction), then `short__amide__DALA-GLY` 46/50 and `short__ssapp__DCYD-DCYD` 44/50.

**But pass rate largely measures how collapsed a variant's ensemble is.** Clustering every passing
structure on N/CA/C backbone RMSD (`scripts/degeneracy.py`, plotted in `degeneracy.png`; regenerated by job **50173650**, which
also writes `<target>/representatives/` via `scripts/representatives.py`) gives
**120 distinct conformations at 1.0 Å** — apj 52 of 643, uOR 68 of 562. (Earlier 112 / 51 / 61 came
from the pre-rerun set of 1200.) apj `short__amide__DALA-GLY` and `DPRO-PRO` are 50/50 and still a
single cluster at **0.25 Å**: fifty trajectories, one backbone. Pooling across turn seeds is worse
— apj's 402 short structures from nine seed/route combinations are **5** backbones, uOR's 122
medium are **2**. **The pinned motif, not the turn seed, dictates the closure.** More nstruct buys
nothing, and anything downstream should run on cluster representatives rather than all 50 members.
*(Reinterpretation 2026-10-30: given that every apj structure self-intersects, "one accessible
basin" may not be a property of the target — it may be that the only closures GenKIC can find are
self-intersecting ones and they all live in one basin. The cluster counts stand either way.)*

`ASN-GLY` looked like the sharpest scaffold split on apj (50/50 short, 4/50 long, 2/50 medium).
Treat with caution: the medium and long arms rest on 2–4 structures that cluster to 1–2 backbones,
and the i+1 sweep found six identities tying it on short. The five-seed grid was too small to
support the conclusion drawn from it.

**The i+1 sweep (2026-10-29, arrays 50164053 apj / 50164055 uor).** 21 legal identities x 3
scaffolds x 2 targets = 126 variants, all 63/63 done, **2483 passing structures** (apj 1403, uOR
1080), within-variant clusters 91 (28 singletons) and 100 (22 singletons). Across variants of the
same scaffold, apj/short is **20 identities, 850 of 1050 passing, 2 backbones** at 1.0 Å with 656 in one
cluster; apj/long 21 identities and 340 structures in **3**; uOR/medium 20 and 299 in **1**;
uOR/long 21 and 232 in **2**; only uOR/short retains spread, 8 clusters over 549. Scaffold
ordering is unchanged by identity: apj short 850 passing against long 340 and medium 213; uOR
short 549, medium 299, long 232. So "six
identities pass 50/50" and "D-Ala is not special" are both true and both trivial — **i+1 is
conformationally inert**, one backbone wearing many side chains, and pass counts across identities
carry no structural information. Part of the collapse against the grid's 5–6 clusters per scaffold
is route homogeneity: the sweep is amide-only and `ssapp` supplied most of the grid's diversity.

**Interface scores from that era are as-is numbers and are superseded**, but the orderings are
worth keeping as the reason buildability and score disagree. On the grid, apj best was
`short__amide__DPRO-GLY` at **−25.2 REU** over 1429 Å², with the post-fix disulfides 2nd and 3rd
(`short__ssapp__DCYD-DCYD` −21.1 at motif RMSD 0.21, `short__ssapp__CYD-CYD` −19.1 at 0.11, both
better than the amide winner's 0.65); `short__amide__ASN-GLY` −17.9 and the 50/50 pass-rate winner
`short__amide__DALA-GLY` only **−13.7**. Across the i+1 sweep the best was `apj_i1
short__amide__DGLU-GLY` at −27.0, then `DASN-GLY` −25.7, `DASP-GLY` −25.1, `DGLN-GLY` −24.3 —
the *same backbone* with four side chains — the raw dG top-6 sit at **identical gap 2.44 Å and
motif RMSD 0.64–0.66**, which is exactly what "i+1 is conformationally inert" predicts. Read it as
a side-chain ranking on one pose, not six results.

**apj triage (2026-10-30): filter on geometry, not energy.** Of 142 scored apj structures
(excluding the known-bad `long__amide__DALA-GLY__c01`), only **65 score `dG_separated` < 0** and
**77 carry a sub-2.0 Å interchain pair**:

| closest approach | n | mean dG | dG < 0 |
| ---------------- | -- | ------- | --------- |
| 0 – 1.5 Å | 54 | +72.2 | 21/54 |
| **1.5 – 2.0 Å** | 23 | +135.2 | **0/23** |
| 2.0 – 2.5 Å | 65 | +14.0 | 44/65 |

**Nothing in the 1.5–2.0 Å band scores as a binder — not one of 23.** Filtering on gap ≥ 2.0 Å and
`motif_rmsd` ≤ 0.3 leaves 36 structures and removes both failure modes at once, ranking:

| design | dG | total_score | motif RMSD | gap |
| --- | --- | --- | --- | --- |
| apj `short__ssapp__DCYD-DCYD` | −21.1 | 780 | **0.21** | 2.49 Å |
| apj `short__ssapp__CYD-CYD` | −19.1 | 1098 | **0.11** | 2.36 Å |
| apj_i1 `medium__amide__DTYR-GLY` | −18.6 | 140 | **0.08** | 2.33 Å |
| apj `short__amide__GLY-GLY` | −17.7 | 197 | 0.10 | 2.42 Å |
| apj_i1 `medium__amide__DGLN-GLY` | −15.0 | **−152** | 0.05 | 2.42 Å |
 **The recommendation that followed —
"`short__ssapp__DCYD-DCYD` is the most defensible design in the project" — was withdrawn hours
later**: every one of these self-intersects. No design in the archived apj set is defensible.

## Recommendations and target triage (2026-10-30, still current)

**APJ is the lead target.** One defect rather than two, a structurally sound input (AlphaFold3
model, 0 inverted residues, clean scaffolds), and roughly twice uOR's hotspot signal (**10
hotspots / 26.2 REU** against 8 / 13.6). Fix the pipeline where a clean result is interpretable,
then apply it to uOR. Standing caveats that do not block this: the apj input carries the 5VBL
construct's five mutations including **W261K at the W6.48 toggle**, has no ligand modelled, and
the CDR1 contribution (R27 + Y33, 5.6 REU) is unrecoverable by any CDR3-only macrocycle. apj is
the better target, not a clean one.

**uOR is parked**, behind both defects, on the least reliable input in the project, with
everything that selected it as a target downstream of the chirality error. If it is resumed the
order is: **re-decide whether the target is worth it** → repair D-PHE106 → re-excise scaffolds →
rebuild. The decision point is first and it is a real one, because it has to be made on hotspots
known to be measured wrong. Do not let a uOR rebuild drift past that fork unnoticed.

**"Replace the closure protocol with `simple_cycpep_predict`" is no longer the recommendation.**
It was written when 0-of-311 had no mechanical explanation; it now has one (the anchor junction
plus free omega), and the fix was two edits rather than a port. What remains open from that list,
and is still worth doing: **constrain the closure carbonyl oxygen**, not just `C–N` — it is the
defect no score term can see; and **let `FastRelax` minimize omega near the closure**, since the
MoveMap currently freezes motif backbone so even a correct constraint cannot act there. Both are
the same open item as "restrain omega through the relax" above.

## flex ddG alanine scans

| target | scan | notes |
| ----------------- | ---- | ------------------------------------------------------------ |
| `trop2_9pi9/` | done | original TROP2 run, outputs keep their original names |
| `cldn18_9v32/` | done | committed in `655f87b` |
| `apj_nb/` | done | 10 hotspots > 1 REU, 26.2 REU total |
| `uor_nb/` | **permanently caveated** | 8 hotspots > 1 REU, 13.6 REU total — run on a model whose residues 102-107 are D-amino acids, Y102 among them. Decided 2026-10-30 **not** to re-run it, so these stay unverified rather than becoming correct. Not comparable to `apj_nb`'s 10 / 26.2 |
| `cldn6_9v32fab/` | done | 17 positions x 35 traj = **595 trajectories**; smoke job 50208459, then array 50209855 + analysis 50209859 chained `afterok`, finished 2026-10-30. **1 hotspot > 1 REU, 5.3 REU total** |

`cldn6_9v32fab/` had been blocked: the 20-decoy constrained relax (array 49878193) finished 10-27
and nothing consumed it — `target.json` still pointed at the **unrelaxed** chimera. It now reads
`cldn6_9v32fab_relaxed_complex.pdb` (= `relax/decoys/sd10/15`, lowest-scoring of 20 decoys that
all cleared every sub-2.0 Å pair; 56 → 0 clashes under 2.0 Å, worst contact 2.47 Å). Note the
position list is **not** the prep note's "17 shared with CLDN18.2" set — relaxation drops
`L_S99`/`L_Y100`/`L_F102` and adds five chimera-only light-chain contacts; do the matched
comparison by filtering at analysis time.

**The chimera interface is much weaker and much more concentrated than CLDN18.2's.**

- **One hotspot above 1 REU: `L_Y38A` at 2.94 REU GAM** (3.34 talaris), `frac_pos` 1.0, then a long
  tail — `L_W56A` 0.88, `L_L29A` 0.86, `L_Q27A` 0.57, nothing else above 0.32. Total over all 17
  positions is **5.3 REU** against **9.7** for `cldn18_9v32/` over its 16.
- **The matched comparison is the real result.** On the 12 shared positions CLDN6 sums **3.9 REU**
  against CLDN18's **7.4**, and the loss is specific: `L_Y38A` 2.94 vs 1.90 (**+1.04**), `L_W56A`
  0.88 vs 0.41 (+0.47), `H_N103A` 0.31 vs 1.62 (**−1.31**), `L_K36A` 0.00 vs 1.30 (**−1.30**),
  `H_W100A` −0.10 vs 1.06 (**−1.16**), `L_Y98A` −0.35 vs 0.33, `L_N34A` 0.09 vs 0.48, `H_S99A`
  −0.01 vs 0.37. CLDN18's four other >1 REU hotspots all collapse while `L_Y38` alone gets
  stronger. The five chimera-only contacts recover only ~1.4 REU between them.
- **The epitope is the least conserved part of the protein, and that is the whole explanation.**
  The Fab coordinates are *identical* between the two complexes (1588 H + 1661 L atoms; relax
  moved the Fab 0.32 Å CA RMSD), so every ddG difference is the antigen's doing. Structural
  alignment gives 34% identity globally but **1 of 9 aligned epitope residues conserved — 11%**
  (only V54 → V55); four more CLDN18.2 epitope residues have no partner within 2.5 Å at all. Each
  lost hotspot loses its partner twice, by chemistry and by distance: `L_K36` 1.30 → 0.00 (E62
  salt bridge, E → **Q**63, 3.70 → **7.41 Å**); `H_N103` 1.62 → 0.31 (E56 H-bond, E → **Q**57,
  3.45 → **6.44 Å**); `H_W100` 1.06 → −0.10 (F60 aromatic, F → **Q**61, 4.12 → **6.22 Å**);
  `L_Y100` 1.51 → dropped (S57/V40/A42/T41, unalignable). Three acidic/aromatic → Gln swaps wipe
  out three of five hotspots. `L_Y38` survives and *gains* because it picks up four contacts in
  CLDN6 against two in CLDN18.2.
- **The dead heavy chain is an artifact, not a finding.** Contacts under 4.5 Å go heavy 58 → 48 but
  light **72 → 172**: the chimera levers the heavy chain off the antigen and jams the light chain
  into it, and the light chain's new contacts buy almost nothing — nonspecific packing, not
  recognition.
- **Interpretive limit.** The chimera holds the Fab in its CLDN18.2 pose, so this measures what
  9V32 would get *if it approached CLDN6 exactly as it approaches CLDN18.2*; a real complex would
  re-dock. Strong evidence for **why** the Fab is CLDN18.2-specific and a sound lower bound on
  cross-reactivity, but **not** a prediction of a CLDN6 binding mode — 5.3 REU is not "CLDN6
  affinity". A binder built from this interface is **a one-residue pharmacophore**, a far worse
  starting point than APJ or even uOR. Hence standing decision 4.

**Flex ddG on the closed macrocycles is deliberately dropped as a gate** — the motifs come from
real binders, so designs are ranked on torsion quality plus a fast interface score instead. At
~19 CPU-hours per point (1944 s x 35 trajectories, measured in `flexddg/apj_nb/`) it is a
validation tool for a final shortlist, never a ranking tool.

## Open questions and known problems

- **Hotspot coverage is 60–78%.** No CDR3-only macrocycle recovers the CDR1/CDR2 contribution —
  APJ loses R27 + Y33 (5.6 REU), uOR loses E54 + L32 (3.0 REU). APJ is the worse case. Expect the
  macrocycles to be substantially weaker binders than the parent nanobodies however faithfully the
  motif is transplanted.
- **Whether APJ's R27 + Y33 contact the same receptor surface as the CDR3 tip.** This decides how
  much affinity a CDR3-only macrocycle can retain. Open, unstarted.
- **The RNG seed is the variant's position in the task file, so resubmitting can silently rerun the
  identical trajectory.** `slurm.run_task` computes `seed = first + i + 1` and `runner.command`
  passes `-constant_seed -jran $((1000 + seed))`, making Rosetta fully deterministic. The intent is
  that each variant keeps a distinct stream however the file is chunked; the side effect is that
  **the same variant at the same position in a later submission reproduces its output
  bit-for-bit**. This bit once, 2026-10-29: uOR's retry and `rm_lower`-rerun task files
  (`20261029-113412.txt`, `20261029-131905.txt`) open with the identical eight entries, so those
  eight came out 50/50 byte-identical and looked like a failed rerun. They were not — distinct
  inodes, genuinely recomputed, identical because seed and sampling were both unchanged. apj
  escaped only because its retry file omits `long__ssapp__CYD-CYD` and shifts everything after it.
  **Useful accident: those eight are the project's one properly paired pre/post comparison**, and
  with the seed held constant and only the protocol differing the output was bit-identical, which
  independently confirms that the `ssapp` terminus bug changed scores and not sampling.
  Conversely apj's pre/post comparison is the confounded one — every apj variant was reseeded.
  **If you want a controlled comparison, pin the seed deliberately; if you want an independent
  sample, change the ordering. Recording the seed per variant in `tasks/submissions.tsv` would
  make this paired on purpose rather than by accident.**
- **The `ssapp` phantom terminus, fixed 2026-10-29.** `build.xml` emitted `rm_upper`/`rm_lower`
  unconditionally, so an `ssapp` protocol removed `LOWER_TERMINUS_VARIANT` from residue 1 and then
  closed the ring through S-S instead, leaving residue 1 with nothing bonded to its N; Rosetta
  scored its rama at phi = 0 and invented ~**+10 REU** of unreal geometry (9.993 measured on
  `long__ssapp__CYD-CYD`). The movers are now guarded on closure chemistry (`build.py`,
  `strip_termini`) and all 25 disulfide variants were resubmitted the same day (arrays **50171634**
  apj / **50171636** uor). **Measured: the bug moved scores, not geometry** — psi(1) shifted +3.18° on apj
  (−8.64 → −5.47) and −3.48° on uOR, against a within-variant spread of ~100°, and S-S distance by ≤0.01 Å. Yields
  barely moved (apj ssapp 232 → 240, uOR 197 → 194, ssmut 50 → 50), so the validation filters are
  insensitive to it. Pre-fix structures kept under `<target>/output_prebug/`.
- **`total_score` varies by ~5000 REU across the archived interface set** (−175 to +4904 in
  `apj_i1/interface/interface.csv`, with several of the dG top-6 above +3200 — the headline
  `short__amide__DGLU-GLY` at +3364), which looked like it must corrupt the dG ranking. **Checked:
  `corr(dG_separated, total_score) = −0.04`** across all 142 apj structures, so a `total_score`
  filter is not the right guard — filter on geometry instead. (It is also not scaffold-specific: median `total_score` by
  scaffold/route runs 997–1533 across all six combinations while individual structures span −175 to
  +5375, and `ssapp` is consistently lower-strain than `amide` at every length.) The strain itself
  was later sourced:
  it is intra-peptide `fa_rep` from self-intersection. Question closed.
- **One interface row is certainly junk: `apj_i1 long__amide__DALA-GLY__c01`** — `dG_separated`
  **−100.4** with `ddg` **+69.8** (inconsistent signs) at `total_score` +4489 and `dG_dSASA_norm`
  −5.2 against −1.8 or shallower for everything else, while its sibling `__c00` scores a normal
  −2.8. Exclude it; do not treat it as the best binder in the project.
- **`ssmut` produces a strained disulfide** (1.70 Å S-S against 2.05 ideal, chi3 164°) because the
  motif is pinned and the backbone cannot move to accommodate the bond. Only uOR/short qualifies
  for the route at all (terminal Cb-Cb 4.4 Å; the other five scaffolds are 5.6–6.0). `ssapp` is
  **not** the clean comparator this was once compared against — across the archived set its S-S
  runs a median **2.28 Å** and as high as **5.82** with |chi3| outside the gauche window in 43 of
  74 — so pinning is not established as the cause. Since 2026-11-13 `ssmut` emits **`Disulfidize`**
  (`protocol.ssmut_disulfidize`, default on, ssmut only) which validates against native disulfide
  6D geometry (`match_rt_limit`) instead of forcing, with `min_loop` emitted as the real separation (its default of 8
  would silently reject the 1↔8 ring that is the only case ssmut is offered for) and `set1`/`set2`
  confining the search to the route's own pair. Pinned by `test_ssmut_validates_its_disulfide`.
  **Temper the expectation: this turns 50 false positives into 50 honest rejections, not into
  working designs**, because that route appends nothing, samples nothing and relaxes with `bb="0"`.
  Giving the termini freedom is a separate change and is not made. Also still true: **`ssmut`
  appends nothing, so its three geometry-test arms are the same run three times** (omega_max_dev
  21.92 in all three), wasting 100 of its 150 structures.
- **Seed handedness costs real yield.** D-Pro cannot be a GenKIC pivot and keep its chirality, and
  moving the pivot off it stops closure entirely, so wrong-handed solutions are filtered after the
  fact rather than prevented. Amide passes 42–54% of closed structures.
- **Input provenance.** uOR is a Coot-built model; APJ is an AlphaFold3 model carrying the 5VBL
  construct's five mutations including W261K at the W6.48 toggle. Neither receptor has a ligand
  modelled. Details in `prep/nanobody_gpcr_prep.md`.

## Resuming from a fresh session

**Read in this order: "Read this first" at the top of this file, then `cyclize/runs/README.md`,
then `cyclize/ARCHIVE.md`.** `inputs/` and `output/` are gitignored; `inputs/` is regenerable with
`cyclize setup <target>` (deterministic).

```bash
cd cyclize && python3 tests/test_cyclize.py        # ~2 s, no Rosetta; includes the geometry gates
sacct -j 50326999,50319161,50395153,51808648,52280090,52281659 \
      --format=JobID,JobName%14,State,Elapsed      # the chain, all done
```

**Two readout traps.** `State=COMPLETED` on a `geom_test` task does not mean it built anything —
50321818 exited 0 from 24 crashed tasks, so always confirm with
`grep -h "structures produced\|valid" cyclize/logs/geom_test_*.out`. And a `valid` count from
those logs or from a `result.csv` is **not** the production verdict: it checks no motif RMSD, no
receptor clash, no handedness and no chirality. For the real verdict run `rescore_geom_test.py`
over the tree, which is what produces `rescore.csv`.

### Priority list

1. **Submit and collect the i1 relax** (`runs/20261216_relaxscore_i1/`), then
   `relax_rescore.py --collect`. Read `post_*` before any dG, and remember the rows are basin
   representatives, not designs.
2. **Compare the two cohorts properly** — the 862-row 431 table against the i1 table, weighting i1
   by cluster size. This is the first comparison the project can actually make.
3. **Restrain omega and the closure through the relax.** CA-only restraints demonstrably let ring
   damage through (15.03° → 38.43/77.43 on the amide smoke pair, a closure carbonyl 2.240 →
   1.593), and the fix is a restraint, not a filter. Choose it from the 862 structures, not from 2.
   The ssapp/`omega` validation chunk was essentially undamaged, so the damage is route- and
   arm-dependent.
4. **Decide whether sidechain restraints are needed.** The `tight` arm restrains motif **CA** at
   0.1 Å, not sidechains. If the readout shows designs buying dG through sidechain motion with the
   backbone pinned, sidechain restraints are the next step.
5. **Add a chirality check to the prep pipeline** (`prep/nanobody_gpcr_prep.md`) — the gap that let
   the uOR D residues reach an alanine scan and two full design sweeps.
6. **Repair D-PHE106** before any uOR rebuild (standing decision 1's amendment). Not urgent, since
   uOR is parked, but it must come before.
7. **Make `run_task` seed explicitly** instead of by task-file position
   (`cyclize/cyclize/slurm.py:143`), and record the seed in `tasks/submissions.tsv`.
8. `design_i2` and the APJ CDR1/CDR3 surface question, both unstarted.

**Closed, so that they are not reopened by accident:** motif drift (there was none — pinned RMSD
is 0.00 everywhere); whether GenKIC can physically close these rings (**yes** — 54–78% of amide
builds close to valid geometry with the junction pinned and `omega_trans` on, so **the `i+j=209`
register is not the problem and does not need revisiting**); whether the disulfide routes are
broken (they are not, the gate was — `ssapp` was 315 of the 431 selected); replacing the uOR input
model (superseded by designing against the relaxed structures); re-running the `uor_nb` scan
(standing decision 5); and `run_geometry_test.py`'s loose `valid` column (fixed with gate parity).

## Repo hygiene

> *Not ours, noted so it is not mistaken for part of this chain: array **50337408**
> `reloop_turns` (10-30, task 3 TIMEOUT at a 3 h wall) belongs to
> `/scratch/users/bvbell/thioether_new_dataset/relooping`, not to xlink.*

Everything is in `$SCRATCH`, purged at 90 days of no modification, so the git remote
(`git@github.com:bvbell/Xlink.git`) is the durable copy. **Branch `fix/gate-parity` is ahead of `origin/main` and nothing is pushed** (16 commits as of
2026-12-16 -- recount with `git rev-list --count origin/main..HEAD` rather than trusting this
number, and read `git log` for what each one did). Until `git push` runs, the work that retracted five
wrong conclusions exists in exactly one place.

Committed: the `cyclize` package and both target configs, the scaffolds, both complex PDBs, the
`apj_nb`/`uor_nb` alascan summaries and plots, `prep/`, `scripts/`, `flexddg/cldn6_9v32fab/`, and
the raw Coot / AF3 input models that `prep/nanobody_gpcr_prep.md` references as provenance. Job
50216944's outputs in `cyclize/scripts/relax_iface/` are tracked despite `.gitignore:54`, because
`.gitignore` does not apply to paths already in the index — which is the right outcome, since
those `score.sc` files are the only record of the as-is/relax comparison.

Trajectories under `*/output/` (~6 GB) and the per-variant geometry-test artifacts are gitignored
and regenerable; the `result.csv`, `score.sc` and `PROVENANCE` files in each run dir are **not**
regenerable cheaply and are the record of the readout.

**Purge exposure, measured 2026-12-16.** `cyclize/runs/` is 2.0 GB and the whole project 19 GB,
against a SCRATCH quota of 100 TB at 2% use — there is no space pressure and **nothing here should
be deleted** (see `runs/README.md`: nothing is ever deleted; purge is the intended lifecycle).
What matters is the other direction: the deliverables sit on a purged filesystem. Oldest files by
run — `20261030_relaxinputs_50326999/` 2026-10-30 (purges from **~2027-01-28**, and it is the root
of the entire chain), `20261110_relaxscore_ssapp_51808648.FINAL/` 2026-11-10 (~2027-02-08),
`20261113_geomtest_i1/` 2026-11-13 (~2027-02-11). `motif_scaffold/runs_prod/` was last written
2026-10-22/23 (~2027-01-20), is untracked, and is not regenerable without re-running RFdiffusion.
(Checked 2026-10-29: the 512 rows of `scores_prod.csv` correspond 1:1 to 512 PDBs in `runs_prod/`,
plus 1024 trajectory frames under `runs_prod/traj/`, so that scored set is intact and nothing was
lost. `outputs/` holds only a hydra log directory, which is why it looks empty.)
**Copy the `.FINAL` runs, the relaxed inputs and `motif_scaffold/runs_prod/` to `$GROUP_HOME` or
Oak** — note `$OAK` reports unavailable from some nodes and `$GROUP_HOME` is at 97%.

Rosetta: use `ml rosetta/3.14` for anything you run; `/home/groups/possu/Rosetta` is an older
checkout kept for reading source, offline docs and integration tests.
