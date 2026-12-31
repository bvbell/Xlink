# Project status — archive

Everything here is **dated before 2026-12-01** and was moved out of `STATUS.md` on 2026-12-31
so the live file holds the current chain and the last month. Nothing was edited or summarised
on the way in: each section below is verbatim, and `STATUS.md` keeps a one-line pointer where
it used to sit.

This is not a record of things that stopped being true. The geometry fixes, the scoring
protocol and the interface rewrite all still govern every number in `STATUS.md` — they are here
because the *story* of establishing them is finished, not because the result lapsed. Read
`STATUS.md` first; come here when it points you here.

## What the 431 cohort established

### The amide half had to be re-run: the relax never restrained the amide ring (2026-11-13)

`interface.xml()` built the relax scorefunction as `ref2015` with **only**
`coordinate_constraint` reweighted. `PeptideCyclizeMover` holds the amide closure with
**atom_pair, angle and dihedral** constraints, and `ref2015.wts` lists **no constraint
scoretype at all** (checked in the 3.14 database), so all three sat at weight **0**: FastRelax
ignored every constraint the cyclize mover added, and the ring was held only by a CA leash,
which constrains neither the closure C–N distance, nor the carbonyl oxygen, nor omega.

All 116 amide structures passed the 2.05–2.45 Å closure gate *before* the relax; after it, 27
did, failing in **both** directions (44 collapsed below 2.05, 45 drifted above 2.45, worst
**7.69 Å**, an open ring rather than a strained bond) with the median at an ideal 2.32. Two-
sided scatter is an unrestrained degree of freedom, not a design defect. **The disulfides were
untouched**, because `ForceDisulfides` declares real CYD connectivity and **`dslf_fa13` already
carries weight 1.25 in ref2015**; post-relax S-S median **2.04 Å**, 287/315 in gate.

So **every amide-vs-ssapp route comparison from array 51808648 is confounded** — ssapp's ring
was restrained and amide's was not, so "ssapp is the better route" is NOT established by that
run. Fixed in `interface.xml()` (all three terms at 1.0; `InterfaceAnalyzer` and `Ddg` still
use plain `ref2015`), pinned by `test_interface_declares_the_ring`. Paired smoke, chunk 10,
same 4 structures, same arm, only the weights changed: closure 2.179/2.883/2.908/2.005 →
**2.243/2.250/2.213/2.247** (ideal 2.25), omega 54.8/27.7/23.7/38.7 → **17.5/11.1/21.6/12.2**,
and dG moves only ±3 REU with no consistent direction — the fix repairs the chemistry without
inflating the score. The void amide output is kept as `runs/archive/2026-11-10_431-amide-
unrestrained.VOID/`: it is the paired before-side and must not be deleted.

### Four `post_*` columns were silently empty, and the gate counts changed

`--collect` writes the current `FIELDS` list with `r.get(k, '')`, so **columns added after a
run appear as headers that are empty in every row**. `post_min_motif_receptor_dist`,
`post_min_added_receptor_dist`, `post_ss_chi3` and `post_n_bad_chirality` were in that state
for all 630 ssapp rows. Without the first two the production receptor gate cannot be applied at
all — `post_min_receptor_dist` is a single all-atom minimum, while production uses **2.2 Å for
motif residues and 3.0 Å for added residues**. Backfilled from the relaxed PDBs on disk
(`scripts/backfill_post_columns.py`, no Rosetta re-run, same `validate` functions).

**Full production gate on the 630 ssapp rows, passing in BOTH restraint arms: 51** (apj 46, uOR
5). Per gate, out of 315 per arm:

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
15–18%; neither was checked post-relax before 2026-11-13. Any earlier count using a single 2.2
Å all-atom threshold and no chi3 is too generous.

**What the run was for, and the answer: the receptor clash IS largely a rigid-placement
artifact.** Motif–receptor clearance reaches 2.2 Å in 315/315 and 312/315 — including in the
`tight` arm, where the motif is pinned at 0.1 Å and moves a median 0.03 Å. The clash clears
without abandoning the pharmacophore.

**Expect ring damage, and read `post_*` before any dG.** On the amide/`loop7` smoke pair the
relax drove `omega_max_dev` from the input's 15.03° to **38.43 and 77.43** and pulled a closure
carbonyl from 2.240 Å to **1.593**, *introducing* the 2026-10-30 misplaced-O defect, because
the restraint is CA-only. It is **not universal** — the ssapp/`omega` pre-submit validation
chunk (`runs/smoke-tests/2026-11-10_pre-submit-validation.SUPERSEDED/chunk_0007.csv`) came back
at 16.48 and 19.72 with S-S 2.034/2.21, essentially undamaged. **Restraining omega through the
relax was the open fix**; it was built and validated 2026-12-18 (`--ring-cst`, see `STATUS.md`, "All four cohorts on one relax protocol") on 40
paired structures rather than 2. That same chunk gave `dG_separated` **−43.5 and −42.8** over
~2030 Å² against the as-is best of −25.2 — two structures, unconfirmed, not a result, but the
first numbers from a relaxed, chemically-gated, pinned-fit pose.

### Three bugs fixed on the way to submitting it

Two were caught by the user looking at structures rather than numbers, after I reported that
the relax had walked the motif 5–7 Å and failed to clear the clash. Both reports were wrong.

1. **`motif_rmsd_relaxed` was never a drift measurement.** The CSV paired a pinned-only, re-
   fitted `motif_rmsd` against a whole-motif, in-place `motif_rmsd_relaxed`, reading 0.004 →
   5.524. Running the same function on the **as-is** complex — nothing moved at all — returns
   **6.313**, so the relax made it *better*; over the pinned residues the pair is **0.004 →
   0.511**, the 0.5 Å CA restraint doing what it says. `in_place_motif_rmsd` now takes
   `released=`; the whole-motif figure survives as `motif_rmsd_relaxed_all` and is **not** to
   be gated on. Production `interface.py` had the same bug one line up (`build_complex` called
   with no `fit=`). Pinned by `test_in_place_motif_rmsd_excludes_released`.
2. **The clash finding was backwards.** With the as-is control: **0.36 → 2.54 Å** and **0.46 →
   2.45 Å**, reproducing 50216944's 0.77 → 2.88. The clash cleared.
3. **52 chunks share only 20 labels**, so up to 4 concurrent array tasks would have shared one
   work dir — `score.list`, `score.xml`, `score.sc` — and since `score_group` deletes a
   leftover scorefile before Rosetta appends to it, they would drop each other's rows,
   surfacing only as `no score row for <tag>`. The work dir now carries the chunk index.

**The general lesson from 1 and 2: recompute the "before" with the same function before
believing a before/after difference.** Three wrong conclusions in this project came from
pairing mismatched columns.

**Cost, measured on the array.** `amide` ~2.4 min/structure and `ssapp` ~4.4 under the old
unconstrained weights; with the cyclize constraints actually scored, amide is **~7
min/structure**. A 20-structure amide chunk lands in ~2.3 h against the 4 h limit. ~21.5 CPU-
hours per arm for the 431; raising `--per-chunk` above 20 means raising `--time` with it.

### Joining the tables

**`structure` is not a primary key** in `relaxed.csv`: 630 rows hold 215 distinct values,
because the variant id carries scaffold and route but not target or build_arm. Join on
`(relax_arm, target, scaffold, route, build_arm, structure)`.

## Gate parity: the test restated the gate instead of calling it (2026-11-06)

`run_geometry_test.py` had drifted from `validate.py` in **five** places. All five are fixed —
it imports every threshold and every measurement, and `test_geometry_test_gate_parity` fails if
a number is inlined back in.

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

**So "the disulfide routes are still broken" was a measurement artifact, and so was
"`omega_trans` barely moves `ssapp`".** The real S-S bond is near-ideal: median **2.05–2.06 Å**
against ideal 2.05, not the 2.28 Å recorded. Do not cite the old `ssapp` 5% / `ssmut` 0% arm
table; the only true row in it was `ssmut`, which really is 0/50 at S-S 1.56 Å because of
`ForceDisulfides`.

**The same bug was live in production analysis.** `analysis.py:32` called `validate.check()`
without `route` or `expect_d`, so **every disulfide structure was scored as an amide** —
phantom bond walked, `closure_ON` measured between the two Cys instead of the S-S, so the real
bond went ungated and a meaningless O···N was gated in its place; and without `expect_d` every
deliberate D residue (the D-Cys of a DCYD pair, the D turn seed of DPRO-GLY) counted as a
chirality error. Fixed, with `test_analysis_passes_route`.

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
artifact 50216944 diagnosed, so the right-hand column is the honest candidate count. `omega`
beats `loop7` decisively again (13 vs 2 amide, 10 vs 2 ssapp); `loop7` stays dropped. With
drift gone (below) the gates that actually bite are the motif-receptor one, which needs a relax
to interpret, and **self-contact, which does not** — apj/amide/`omega` 324/600,
apj/ssapp/`omega` 252/600.

**uOR is zero everywhere because of defect B.** Unexpected D residues: **apj 0/1800, uOR
1499/1950 (77%)**. apj being chirality-clean also confirms the `expect_d` fix — its DPRO/DALA
seeds are no longer miscounted. **uOR cannot produce a passing structure until D-PHE106 is
repaired**, and relaxing does not repair it.

### There is no motif-drift problem, and the selection is 431

Two claims died here, both of which had been reported as findings: "motif drift is the binding
constraint (apj/amide 380/600, apj/ssapp 486/600, so ssapp holds the motif worse)" and a
corrected selection of "68, all apj". Both came from gating drift over the **whole** motif,
which penalises the residues `pick_release` deliberately hands to the GenKIC loop. The user's
objection was the right one: GenKIC preserves the motif, so where was drift coming from?
Measured over 2300 structures:

| target/route/arm | n | **PINNED** med/max | whole-motif med/max |
| --- | --- | --- | --- |
| apj/amide/`omega` | 300 | **0.00 / 0.00** | 1.34 / 2.31 |
| apj/ssapp/`omega` | 300 | **0.00 / 0.00** | 1.41 / 2.65 |
| apj/amide/`loop7` | 300 | **0.00 / 0.00** | 2.09 / 4.05 |
| apj/ssapp/`loop7` | 300 | **0.00 / 0.00** | 2.39 / 4.71 |
| uOR, all arms | 1150 | **0.00 / 0.00** | 1.39 – 2.15 |

**Exactly 0.00, max 0.00, everywhere** — not 0.02, literally zero, because the build pins those
residues with `bb="0"` plus coordinate constraints. The whole-motif figure scales with how many
residues are released: 3 of 8 in `omega`, 5 of 8 in `loop7`. So **`loop7` was judged on
fidelity it was never trying to preserve**; its case now rests on the intrinsic gates alone
(157/600 against `omega`'s 202/600) — still behind, but not by the recorded margin.

`motif_rmsd` is a Kabsch fit of the design's motif CAs onto the native's
(`validate.py:184-186`): no receptor, no relax, no energy. It is as placement-independent as
the cis and omega gates, and a different quantity from `motif_rmsd_relaxed`, which asks whether
the *scored pose* kept the motif where the native put it. With drift gone, the selection is:

| | apj | uOR | total |
| --- | --- | --- | --- |
| sound irrespective of placement | **357** | 74 | **431** |

by route: apj amide 110 / apj ssapp 247 / uOR amide 6 / uOR ssapp 68. `ssmut` contributes nothing.

**The superposition change moved which structure passes.** Fitting on pinned residues
(coordinate-identical to the input scaffold) recovers the input frame exactly, where the old
whole-motif fit was pulled by the sampled residues, so every receptor distance shifted. The
sole full passer became `apj short__ssapp__DCYD-CYD/short_0019` at 2.23 Å, while `apj
short__amide__GLY-GLY/short_0027` — reported as the sole passer earlier the same day — moved
2.35 → **1.76 Å** and fails. The count is still 1 of 3750. **Treat that instability as the
result**: a change in how the fit is defined, with no coordinate altered, reshuffled which
structure passes. It is independent support for standing decision 8.

### Settled: the `omega_max_dev ~ 15.07` constant

Logged as "too tight to be sampling and unexplained". It is the **frozen motif-interior pre-
proline bond**, inherited from the relaxed input and unreachable by the build because the
MoveMap holds motif backbone at `bb=0`: apj **15.08°** at PHE106-PRO107 and uOR **12.68°** at
PHE105-PHE106 on every relaxed scaffold, matching the observed modes exactly. So in the fixed
arms `omega_max_dev` reports the INPUT, not the build, and barely discriminates.
`run_geometry_test.py` also emits **`omega_max_dev_added`** over sampled bonds only — 3.13°
(amide) and 7.39° (ssapp) on a sample apj structure against the headline 15.07. Compare arms on
that column. *(uOR's worst bond is at PHE105-**PHE106**, the same residue as defect B.)*

### Why appending idealised beta-strand residues will not reach disulfide distance

Considered and rejected on existing data. Terminal CB-CB on the relaxed scaffolds: apj short
5.66 / medium 6.20 / long 5.58; uOR short **4.25** / medium 5.87 / long 5.57 (register 209 on
all six). Symmetric extension preserves `i + j = 209` exactly — which is the problem: staying
on the ladder keeps the ladder's strand separation. **medium IS short extended by one each side
and long by two more, so the triple is already an empirical test, and it oscillates (5.66 →
6.20 → 5.58) rather than converging.** A disulfide needs CB-CB ~3.8–4.1 Å, hence
`Disulfidize`'s `max_cb_dist=5` screen. uOR/short at 4.25 Å is the one narrow-pleat case and
the only scaffold where `ssmut` was ever available — not a coincidence. Reaching S-S range
requires curling the termini OFF the ladder, which is what GenKIC already does.

## The geometry fixes that produced the first valid macrocycles (2026-10-30 → 11-01)

**Array 50395153, 24/24 COMPLETED, 3750 structures.** Two questions got answered and they have
opposite answers; do not quote one as the other.

**1. Did the anchor-junction fix and `omega_trans` work? Yes, cleanly.** Production gate over
all 600 `omega`/`amide` structures: **zero cis bonds**, against cis-at-the-junction in 270 of
270 before. Omega planarity fails 15 (5%) on each target; closure `O···N` 45 (15%) apj, 53
(18%) uor.

| arm, amide route | apj/short | apj/medium | uor/short | uor/medium |
| --- | --- | --- | --- | --- |
| `base` (control) | 1/150 | 1/150 | 0/150 | 0/150 |
| **`omega`** | **106 (71%)** | **99 (66%)** | **117 (78%)** | **81 (54%)** |
| `loop7` | 109 (73%) | 95 (63%) | 63 (42%) | 75 (50%) |

**`base` stayed broken at 1–2 of 600 even with the junction fix in every arm, and that is what
makes this a result**: the `SetTorsion` went into *every* arm, so had it been sufficient alone,
`base` would have recovered. It did not. The junction fix *unblocked* `omega_trans`;
**`omega_trans` is the active ingredient.** `loop7` buys nothing — ties `omega` on apj, much
worse on uor/short (42% vs 78%) — and is dropped, saving 8 of 24 tasks of future compute.
(These per-arm yields come from the geometry test's own loose `valid` column; see the gate-
parity section for the corrected production numbers.)

**apj/medium builds again**, 150/150 in every arm against 0 before, fixed as a *side effect* of
the junction fix. Diagnosed by jobs 50391482 / 50394065: GenKIC's `loop_bump_check` rejecting
on **external** clash, 162 of 162 attempts, while a `nobump` run succeeded in 7 s — the cis
junction was folding the loop into the receptor. The `fix_balanced` / `fix_cside` candidates in
a since-deleted `scripts/repro_apjmed/` were never needed and never applied.

**2. Do the designs pass production validation? Almost none.** The geometry gates are no longer
what rejects them — see the corrected verdict above (1 of 3750, 13 with the receptor artifact
excluded). The gate-failure profile that made this look worse than it was, same 600 structures:
motif-receptor clash 94% apj / 100% uor, "motif drift" 68% / 59% (**retracted** — whole-motif
artifact), seed handedness 56% / 57%, self-contact 48% / 60%, unexpected D residue 98% on uor.

**The anchor junction itself.** `PeptideStubMover` builds every appended peptide bond at
**omega = 0** (cis) and never sets it — across the 270 geometry-test structures that append
anything it measures **0.000 ± 0.04°**, a constant rather than a distribution. `omega_trans`
cannot reach it: the bond joining the motif to the first appended residue is the loop's
**anchor junction**, one residue outside the chain GenKIC closes, and trying to perturb it is
fatal rather than a no-op (`apply_set_dihedral` searches the atom list *"excluding the
anchors"* and hard-asserts). `FastRelax` cannot repair it either (`bb=0` on motif backbone).
The fix is a `SetTorsion` pinning that one omega to 180, emitted after `PeptideStubMover` and
before GenKIC, deliberately independent of `protocol.omega_trans` because it is a build defect,
not a sampling choice. Full diagnosis and the controlled ssapp experiment: `cyclize/README.md`,
"The anchor junction". **The general lesson: when a geometry metric comes back as a *constant*
rather than a distribution, suspect a builder default, not the sampler.**

### Torsion energy, from the build scorefiles

Medians, amide route, from the 75 variant `score.sc` files:

| target/scaffold/arm | omega | rama_prepro | fa_rep | total |
| --- | --- | --- | --- | --- |
| apj/short/`base` | 10.4 | 22.0 | 18.5 | 59.5 |
| apj/short/`omega` | **2.4** | 17.2 | **9.1** | **34.7** |
| uor/short/`base` | 15.4 | 33.2 | 21.6 | 99.0 |
| uor/short/`omega` | **4.5** | 26.4 | **10.7** | 69.8 |

Three readings: the **omega term confirms the fix on a different instrument** (10.4 → 2.4 apj,
15.4 → 4.5 uor); **`fa_rep` is 9–11 against the archived set's ~3300**, so the self-
intersection that swamped `total_score` is gone; and **uOR's `rama_prepro` stays high** (26–33
vs apj's 16–22) where the relax was expected to close the gap — exactly what the surviving
D-PHE106 predicts. These are build-time `score.sc` values and are **not** comparable to
rescored numbers; use them to compare arms within this run and nothing else.

### Two defects this readout exposed

**A. The `valid` column omitted the clash gate its own sbatch header documented.**
`run_geometry_test.py` computed `intra_min` and never read it, while production `validate.py`
enforces `INTRA_MIN = 3.0`. Applying it drops the amide `omega`+`loop7` total from **745/1200
to 357/1200**. Fixed 2026-11-06 as one of the five gate-parity divergences.

**B. The relaxed uOR scaffolds still contain a D residue — PHE106.** The relax fixed 5 of the
original 6; 106 survived, in `uOR_scaffolds_relaxed/{short,medium}.pdb` and in
`uor_complex_relaxed.pdb`, propagating into 98% of uOR designs. **uOR is still building on an
inverted stereocentre at a motif position.** Standing decision 1 is amended for it.

### Earlier attempts, kept for the traps they document

* **Array 50321818 exited 0 having built nothing.** All 13 tasks that ran report `no structures
  produced`, in every arm including `base`, and every task exited **0** — `sacct` says
  COMPLETED and only the logs say otherwise. **Do not read a COMPLETED geom_test as a result;
  read the `structures produced` line.** Cause: the test passed **`-s
  <target>_complex_relaxed.pdb`**, the two-chain complex, while `build.xml` numbers residues
  from 1 within the *excised peptide*, so `PeptideStubMover` appended the turn onto residue 8
  of the **receptor** and GenKIC walked off the chemical graph (segfault in `addloopgeometry` →
  `append_residue_by_bond` → `get_chemical_root_and_anchor_atomnos`). Production was never
  affected — `build.py:297` puts the *scaffold* in the manifest. It also dropped three flags
  `runner.command` sets deliberately, and with `-in:detect_disulf` left at default the
  ssapp/ssmut tasks aborted differently (`std::out_of_range: map::at`). **Fixed by sharing the
  list**: `runner.BUILD_FLAGS` holds the pose-chemistry flags and both production and the test
  use it, so a test can no longer build a different pose from the thing it is testing. Pinned
  by `test_geometry_test_input`.
* **Array 50344068 (24/24, 285 structures, 0 valid)** is the run whose arms separated exactly
  as the junction diagnosis predicted — apj/short amide `base`/`omega`/`loop7`: omega_max_dev
  median 48.9 / **17.9** / 21.4, closure median 1.66 / **2.19** / 2.17, closure gate 10/45 /
  **25/45** / 17/45, total cis 212 / **119** / 114. Excluding the junction bond took `cis == 0`
  from 0/15 to **15/15**. `loop7` gave the best planarity of any arm (omega < 30° in 42/45
  against `base`'s 9/45): terminal flexibility helps sampling quality but cannot reach the
  anchor bond. The same run also caught **the intra-peptide clash gate rejecting the native
  motif** — it read 2.76–2.81 Å on the relaxed inputs against a 3.0 Å threshold because it
  scored hydrogen bonds as collisions, the same type-blindness flagged once before at 3.4 Å.
  Fixed by skipping N/O-with-N/O pairs; see `cyclize/README.md`, "Clash threshold".
  `pick_release` drains the N side first (`variants.py:131-133`), so `loop7` extended
  `[9,10,1,2,3]` to `[9,10,1,2,3,4,5]` — every added residue on the far side from the junction.
  Extending *toward* it would put the anchor in the loop, but on apj/short that anchor is
  **E108, a 2.8–3.3 REU hotspot**, and `releasable()` correctly refuses it.
* **The input relax was resubmitted as a fan-out.** The first attempt (50318433) ran `nstruct
  10` serially in two tasks against a 3 h wall; measured ~18 min/decoy on uor and **~32 min on
  apj**, so apj needed ~5 h 20 m and would have been killed at ~6 decoys. It is now **one decoy
  per array task** (array **50326999**, 20/20 COMPLETED), followed by re-excision (job
  **50319161**). The 3 decoys already written were kept and merged — `reexcise_motifs.py` globs
  `relax*.sc` rather than reading a single scorefile, and skips any PDB with no scorefile row,
  since that is a partial write from a killed job and **a NaN score silently wins a `min()`**.

## The archived design set: 0 of 311 complexes are geometrically clean (2026-10-30)

Archived to `$OAK/bvbell_archive/xlink_cyclize_invalid_geometry_20261030.tar.gz` (72 MB, 10274
files; one tarball because OAK was at 93% of its inode quota and `$GROUP_HOME` at 99% of
volume). **The full per-defect diagnosis lives in `cyclize/ARCHIVE.md` and is not repeated
here** — misplaced closure carbonyl (136/239 amide, `O···N` down to 0.14 Å), non-planar and cis
omega bought at the closure's neighbours (47% non-planar and 50% cis at ring-distance 1, 0% at
the closure bond itself, because `PeptideCyclizeMover` constrains only that bond), and the uOR
D-amino-acid motif. What is kept below is what that file does not carry: the third symptom, the
funnel, and above all **why every metric in use at the time read clean**.

**The rings self-intersect**, which is the symptom of the omega damage. `CA8–CA10` **1.87 Å**,
worst non-adjacent heavy-atom pair `7:C–10:N` **0.64 Å**: GenKIC found a valid *closure* that is
not a valid *structure*. Across 143 apj structures the worst non-adjacent intra-peptide contact
has median **2.43 Å**, p25 1.39, min 0.38. **Count genuine self-intersection as 80 of 143
(~56%)**, not all of them — the original ≥3.4 Å cutoff ignored atom type, and of the rest 56 are
polar contacts at 2.5–3.0 Å (hydrogen bonds) and 10 nonpolar. Disulfides are better but not
clean: `short__ssapp__DCYD-DCYD` runs 1.72–1.93 Å. Note the Cys pair is non-adjacent so an S-S
can masquerade as a clash — it does not here (SG-SG a legitimate 2.37–2.52 Å; the offenders are
backbone overlaps such as `2:O–10:CB` at 1.93 Å).

**The funnel, and it ends at zero either way:**

| amide (239) | surviving | | disulfide (72) | surviving |
| --- | --- | --- | --- | --- |
| closure `O···N` 2.15–2.35 Å | 75 | | no non-proline cis near the closure | 1 |
| + no non-proline cis near the closure | **1** | | + flanking planar | 1 |
| + flanking bonds planar (<30°) | **0** | | + no self-intersection (≥3.0 Å) | **0** |

**Why nothing caught any of it — the part worth re-reading before adding a filter.** `O` and `N`
are a **1-3 pair through `C`**, which `fa_rep` excludes, so a 0.14 Å overlap costs literally
nothing (`corr(closure O···N, total_score) = +0.10`); the intra-peptide clash scan skipped the
closure pair by construction; `validate.py` then tested motif RMSD, seed phi and receptor
distance, none of which involve the oxygen. GenKIC runs `loop_bump_check` and
`rama_prepro_check` but **has no omega filter**. `FastRelax` cannot repair any of it because the
MoveMap freezes motif backbone at `bb=0`. The scorefunction *did* flag it — build-time `score.sc`
reads `omega` 34.7 and `rama_prepro` 40.9 — but `fa_rep` **3278.8** swamps them in `total_score`
(3358.7) and nothing downstream filtered on any of these. Decomposed on one complex: receptor
alone −270.5 (`fa_rep` 350.8), **peptide alone +3415.8 (`fa_rep` +3337.1)**.

**And `dG_separated` is structurally blind to it**: intra-peptide energy appears in both the
complex and the separated-chains term and cancels exactly, so a self-intersecting peptide pays
no penalty while its collapsed mass buries extra surface and gains `fa_atr`. The ranking was
selecting *for* the defect — `corr(intra, total_score) = −0.61`, and all seven top designs by dG
sat at 0.38–0.69 Å. That is standing decision 3.

| worst intra contact | n | median `total_score` | median dG |
| --- | --- | --- | --- |
| < 1.5 Å (severe) | 39 | 2016 | **−8.3** |
| 1.5 – 2.5 Å | 40 | 1191 | +9.1 |
| 2.5 – 3.0 Å | 64 | 1017 | +9.4 |

**`validate.py` now gates all of it** (`c369694`) and **rejects 314 of 314 archived complexes
with zero false passes**; the per-gate counts are in `ARCHIVE.md`. The protocol fix is
`omega_trans` (default on). Both landed *before* the rebuild, which is the point.

**Three counts in the archived analysis do not reconcile. Flagged, not silently fixed.** None
changes the conclusion — every path leads to 0 of 311 — but do not quote the individual figures
as exact: "80 clashing / 56 polar / 10 nonpolar" sums to **146** against a stated denominator of
**143** (the binned table sums correctly to 143 but gives 79 and 64); "**281/314** non-planar"
against the gate regression's **omega 270**, same quantity and threshold; and the closure-O
defect "affects **136/239**" while the *slacker* 2.05–2.45 Å gate rejects **143**.

## Scoring a closed design

The mechanics are in `cyclize/README.md`, "Scoring a closed design", and the headline is that
**reading a cyclic pose naively gives the wrong `rama_prepro`, silently, and wrong at exactly
the turn residues** — on `short__amide__ASN-GLY` the naive total is 22.8 against a true 29.4.
`<PeptideCyclizeMover/>` fixes it for amide designs; for the disulfide routes the naive read is
already correct and applying that mover instead *creates* a bogus number. Per-residue sums need
`residue_energy_breakdown`, not `PerResidueEnergyMetric`.

`scripts/rescore.py` implements it (route-aware, `<target>/rescore/rescore.csv`, ~25 s/target
over the representatives) and reproduces the reference measurement exactly. Comparing each
representative's run-time `score.sc` against its clean rescore separates the routes the way the
`ssapp` phantom-terminus bug predicts: **`ssapp` +10.61 REU mean** over a tight +9.4 to +12.2
band (the phantom), **`amide` +4.06** over a loose +0.8 to +7.7 (unexplained, probably PDB
coordinate rounding through a steep potential, and harmless to ranking since every structure
takes the identical path). **A rescored number is therefore not comparable to a number lifted
from `score.sc`.**

## Interface scoring

`scripts/interface.py` builds the two-chain complex (designs are peptide-only; chain B is never
in the pose) via `validate.superimpose_on_motif` and scores it through RosettaScripts.
Rewritten 2026-10-30; three fixes, all default-on, which together change every number the
script had ever produced, so **pre-10-30 `interface.csv` files are superseded and must not be
compared across the change**:

| fix | what it does | why |
| --- | --- | --- |
| restrained relax | CA-restrained `FastRelax` (sd 0.5 Å, 1 repeat) before `InterfaceAnalyzer`, the validated 50216944 protocol | the old script repacked sidechains and never relieved backbone, so a superposition clash no rotamer could escape read as a huge positive dG |
| `--native` | scores the excised motif in the receptor through the same protocol, one per scaffold, reporting **`dG_vs_native` = design − native** | `dG_separated` has no reference state, so an absolute REU figure means nothing. This is the column to read |
| `-ex1 -ex2` | extended rotamers on every repack | the emitted XML carried no TaskOperations, so the repack ran on the default library |

**`motif_rmsd_relaxed` is measured in place, with no re-fitting**, deliberately differing from
`validate`'s measurement: re-fitting answers "is the shape still similar", while the question
here is whether the pharmacophore is still *where the native put it*, and re-fitting a drifted
motif back onto the native and calling it faithful is exactly the error the column exists to
prevent. `pep_shift` records how far the whole peptide travelled.

Verified end to end 2026-10-30 on one archived apj design plus three native references. The
design is invalid and the numbers are not a result; the machinery is what was being tested:

| structure | motif_rmsd | → relaxed | pep_shift | dG_sep | dG_vs_native |
| --- | --- | --- | --- | --- | --- |
| `long__amide__ASN-GLY__c00` | 0.361 | **0.594** | 0.607 | −54.1 | **−1.03** |
| `native__long` | 0 | 0.224 | 0.224 | −53.1 | 0 |
| `native__medium` | 0 | 0.282 | 0.282 | −46.4 | 0 |
| `native__short` | 0 | 0.263 | 0.263 | −42.8 | 0 |

Three things to take from it. **The natives are a built-in consistency check and they pass** —
for a native, `motif_rmsd_relaxed` and `pep_shift` measure the same thing and come out
identical to three decimals, which they must. **The relax moves the design visibly** (0.361 →
0.594). And **the native reference resets the scale**: the excised apj motif alone scores −42.8
to −53.1 REU, so a design at −54.1 is roughly *native-equivalent*, not the "−25 REU binder" the
as-is pipeline implied. Expect `dG_vs_native` near zero to be the honest baseline a macrocycle
has to beat; the native's own `total_score` is **−947** against the ~+3300 of strain the
archived designs carried. Cost ~3 min/structure (12.5 min for four) against ~3.6 s before, so
it is an sbatch job.

Two caveats survive: **`dG_cross` is void whenever the relax runs** (VirtualRoot changes the
fold tree; it reads 0.000 and is no longer written) — use `dG_separated` and `ddg`, which are
consistent across both arms; and the native reference is a **linear** peptide so it alone never
gets `PeptideCyclizeMover`, correct since the native is not a macrocycle but the one respect in
which it is not treated identically. `--no-relax`, `--no-native` and `--no-ex` reproduce the
old numbers for regression only, and all three have affirmative spellings so a submission
script can state its protocol rather than imply it by omission.

### Job 50216944: the uOR clash is fully recoverable

Nine complexes scored as-is and after a CA-restrained FastRelax through the identical protocol
(`scripts/relax_interface.sbatch`; results were in `scripts/relax_iface/`, deleted in
`b431d16` and recoverable only from git — see "Repo hygiene"; logs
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
sidechain overlap no rotamer could escape dominated the entire number. (uOR's committed range
is **+368 to +1208 REU** over all 68 rows; earlier versions of this file said "+370 to +413"
and "+370 to +913", both understating the top.) Three bounds on that conclusion:

- **The relax arm is not a neutral control.** apj improves 15–25 REU too, so relaxed and as-is
  numbers are not comparable and the whole set must be rescored before anything is ranked. The
  relaxed ordering already differs: `short__ssapp__DCYD-DCYD` (−44.5) overtakes
  `short__amide__DPRO-GLY` (−37.4).
- **The relief comes from moving the design.** The receptor barely moves (CA RMSD 0.13–0.17 Å)
  but the peptide does: 0.43–0.72 Å on uOR, up to **1.26 Å (max 2.88)** on apj
  `short__amide__DPRO-GLY` — comparable to the whole motif-fidelity budget against original
  motif RMSDs of 0.09–0.65 Å. That is now measured (`motif_rmsd_relaxed`, `pep_shift`) rather
  than silent.
- **The native-pair "floor" did not survive.** The control reported uOR `dG_separated` +34.4 /
  +41.7 / +45.2 and `total_score` +180 to +209 by scaffold against apj's −5.7 / −12.9 / −19.1
  and ~−240, and was read as a floor under every uOR number. Relaxed uOR designs score *below*
  it, so the control was itself an as-is measurement dominated by clash. **Do not quote +34 /
  +41 / +45 again** — re-measure it under the relax (`--native` makes that reproducible; no
  committed script reproduced the original). A residual uOR-vs-apj gap of roughly 10–25 REU
  survives under relax and is plausibly the real model-strain penalty.

### `read_scorefile` was silently returning stale data

Found by the first test run of the rewrite, and the trap generalises. Rosetta **appends** to an
existing scorefile and writes its header only once — **`-overwrite` does not cover
scorefiles**. The relax arm emits one more column than the as-is arm, so against a leftover
`linear.sc` the header had 62 data columns and every new row had 63; `zip(header, fields)`
truncates to the shorter, so `description` picked up the second-to-last value, every new row
landed under a garbage key, and **the rows answering the lookup were the stale as-is rows from
the previous run**. The designs came back carrying their old numbers and the three native rows
vanished with only a "no score row" warning. Fixed twice over: the scorefile is deleted before
each run, and the parser re-reads the header whenever one appears and drops any row whose width
disagrees with it. `reexcise_motifs.py` was given the same treatment; `rescore.py`'s
`parse_breakdown` identifies its header by content and would crash rather than mislead. **Any
parser that reads a scorefile across a protocol change is exposed.**

## Results — the original 55-variant grid (archived; read the invalidation above first)

**Every number in this section is an as-is number against filters now known to be incomplete,
and the structures are archived** (`cyclize/ARCHIVE.md`). Kept for the four conclusions that
outlived the data, not as results. The full tables were removed 2026-12-30; they are
reconstructible from the archived run dirs, and nothing downstream cites them.

**1. Closure is not the discriminator — the scaffold is.** 2750 structures, 1205 passing; apj
short **91%** / medium 22% / long 30%, uOR short **71%** / 27% / 19%. The shortest motif wins
on both targets by ~3x, the **opposite** of what hotspot coverage predicts (short keeps only
60–67% of the scan signal). Still holds; still why we design `short`.

**2. Pass rate largely measures how collapsed a variant's ensemble is.** 1205 passing
structures are **120 conformations at 1.0 Å** (`scripts/degeneracy.py`); apj's 402 short
structures from nine seed/route combinations are **5** backbones. **The pinned motif, not the
turn seed, dictates the closure** — more `nstruct` buys nothing, and everything downstream
runs on cluster representatives.

**3. i+1 is conformationally inert** (arrays 50164053/50164055). apj/short: 20 identities, 850
structures, **2 backbones**. So "six identities pass 50/50" and "D-Ala is not special" are
both true and both trivial — one backbone wearing many side chains, and **pass counts across
identities carry no structural information**. The i+1 interface ranking of that era sits at
identical gap and motif RMSD across its top six: a side-chain ranking on one pose.

**4. Filter on geometry, not energy.** Of 142 scored apj structures, **nothing in the
1.5–2.0 Å contact band scored as a binder — not one of 23** (mean dG +135.2, against +14.0
above 2.0 Å). Gap ≥ 2.0 Å and `motif_rmsd` ≤ 0.3 removed both failure modes at once.

**The recommendation that followed — "`short__ssapp__DCYD-DCYD` is the most defensible design
in the project" — was withdrawn hours later**: every one of those structures self-intersects.
That retraction is why self-intersection became a gate rather than a diagnostic.

## flex ddG alanine scans

| target | scan | notes |
| ----------------- | ---- | ------------------------------------------------------------ |
| `trop2_9pi9/` | done | original TROP2 run, outputs keep their original names |
| `cldn18_9v32/` | done | committed in `655f87b` |
| `apj_nb/` | done | 10 hotspots > 1 REU, 26.2 REU total |
| `uor_nb/` | **permanently caveated** | 8 hotspots > 1 REU, 13.6 REU total — run on a model whose residues 102-107 are D-amino acids, Y102 among them. Decided 2026-10-30 **not** to re-run it, so these stay unverified rather than becoming correct. Not comparable to `apj_nb`'s 10 / 26.2 |
| `cldn6_9v32fab/` | done | 17 positions x 35 traj = **595 trajectories**; smoke job 50208459, then array 50209855 + analysis 50209859 chained `afterok`, finished 2026-10-30. **1 hotspot > 1 REU, 5.3 REU total** |

`cldn6_9v32fab/` had been blocked: the 20-decoy constrained relax (array 49878193) finished
10-27 and nothing consumed it — `target.json` still pointed at the **unrelaxed** chimera. It
now reads `cldn6_9v32fab_relaxed_complex.pdb` (= `relax/decoys/sd10/15`, lowest-scoring of 20
decoys that all cleared every sub-2.0 Å pair; 56 → 0 clashes under 2.0 Å, worst contact 2.47
Å). The position list is **not** the prep note's "17 shared with CLDN18.2" set — relaxation
drops `L_S99`/`L_Y100`/`L_F102` and adds five chimera-only light-chain contacts; do the matched
comparison by filtering at analysis time.

**The chimera interface is much weaker and much more concentrated than CLDN18.2's.**

- **One hotspot above 1 REU: `L_Y38A` at 2.94 REU GAM** (3.34 talaris), `frac_pos` 1.0, then a
  long tail — `L_W56A` 0.88, `L_L29A` 0.86, `L_Q27A` 0.57, nothing else above 0.32. Total over
  all 17 positions is **5.3 REU** against **9.7** for `cldn18_9v32/` over its 16.
- **The matched comparison is the real result.** On the 12 shared positions CLDN6 sums **3.9
  REU** against CLDN18's **7.4**, and the loss is specific: `L_Y38A` 2.94 vs 1.90 (**+1.04**),
  `L_W56A` 0.88 vs 0.41 (+0.47), `H_N103A` 0.31 vs 1.62 (**−1.31**), `L_K36A` 0.00 vs 1.30
  (**−1.30**), `H_W100A` −0.10 vs 1.06 (**−1.16**), `L_Y98A` −0.35 vs 0.33, `L_N34A` 0.09 vs
  0.48, `H_S99A` −0.01 vs 0.37. CLDN18's four other >1 REU hotspots all collapse while `L_Y38`
  alone gets stronger; the five chimera-only contacts recover only ~1.4 REU between them.
- **The epitope is the least conserved part of the protein, and that is the whole
  explanation.** The Fab coordinates are *identical* between the two complexes (1588 H + 1661 L
  atoms; relax moved the Fab 0.32 Å CA RMSD), so every ddG difference is the antigen's doing.
  Structural alignment gives 34% identity globally but **1 of 9 aligned epitope residues
  conserved — 11%** (only V54 → V55); four more CLDN18.2 epitope residues have no partner
  within 2.5 Å at all. Each lost hotspot loses its partner twice, by chemistry and by distance:
  `L_K36` 1.30 → 0.00 (E62 salt bridge, E → **Q**63, 3.70 → **7.41 Å**); `H_N103` 1.62 → 0.31
  (E56 H-bond, E → **Q**57, 3.45 → **6.44 Å**); `H_W100` 1.06 → −0.10 (F60 aromatic, F →
  **Q**61, 4.12 → **6.22 Å**); `L_Y100` 1.51 → dropped (S57/V40/A42/T41, unalignable). Three
  acidic/aromatic → Gln swaps wipe out three of five hotspots. `L_Y38` survives and *gains*
  because it picks up four contacts in CLDN6 against two in CLDN18.2.
- **The dead heavy chain is an artifact, not a finding.** Contacts under 4.5 Å go heavy 58 → 48
  but light **72 → 172**: the chimera levers the heavy chain off the antigen and jams the light
  chain into it, and the light chain's new contacts buy almost nothing — nonspecific packing,
  not recognition.
- **Interpretive limit.** The chimera holds the Fab in its CLDN18.2 pose, so this measures what
  9V32 would get *if it approached CLDN6 exactly as it approaches CLDN18.2*; a real complex
  would re-dock. Strong evidence for **why** the Fab is CLDN18.2-specific and a sound lower
  bound on cross-reactivity, but **not** a prediction of a CLDN6 binding mode — 5.3 REU is not
  "CLDN6 affinity". A binder built from this interface is **a one-residue pharmacophore**, a
  far worse starting point than APJ or even uOR. Hence standing decision 4.

**Flex ddG on the closed macrocycles is deliberately dropped as a gate** — the motifs come from
real binders, so designs are ranked on torsion quality plus a fast interface score instead. At
~19 CPU-hours per point (1944 s x 35 trajectories, measured in `flexddg/apj_nb/`) it is a
validation tool for a final shortlist, never a ranking tool.


---

*Moved out of `STATUS.md` on 2026-12-31 in a second pass. These are later than
the 2026-12-01 cutoff above: they are here because the question each one settles is
closed, not because it predates the cutoff. Verbatim, as before.*

### The disulfide ring was never restrained, and 26% of the cohort is relax damage (2026-12-29)

`--ring-cst` shipped 2026-12-18 and was measured on the amide route only. On the disulfide
routes it emitted the internal omega terms and **nothing holding the ring closed** — correct as
far as it went (a disulfide ring has no last-to-first peptide bond, and restraining a phantom
one is the retracted 2026-11-06 bug), but it left the S-S bond itself free: the amide route's
original defect one bond over. **Measured on the finished ssapp cohort, paired against the gate
table — 630 rows, every input passing all three ring gates:**

| | before | after unrestrained relax |
| --- | --- | --- |
| S-S distance | med 2.04, **0** fail | med 2.04, **56** fail (9%) |
| \|chi3\| | med 90.9, **0** fail | med 88.1, **103** fail (16%) |
| `omega_max_dev` | med 15.07, **0** fail | med 15.00, **36** fail (6%) |
| any ring gate | **0** | **166 of 630 (26%)** |

Medians barely move, so this is **tail damage and 100% of it is introduced by the relax** — the
same signature as the amide case. **chi3 is the largest bucket and was completely
unrestrained.** By cell it concentrates the way `medium` did for amide:
`apj/medium/ssapp/loop7` 67 of 120 (56%) against `apj/short/ssapp/omega` 19 of 130 (15%).

**The fix: `interface.ss_cst_lines`**, added to `ring_cst_lines` behind the same `--ring-cst` flag.

```
AtomPair SG a SG b HARMONIC 2.05 0.05                     # gate bound at 3 sigma
Dihedral CB a SG a SG b CB b AMBERPERIODIC 0.0 2 16.0   # RING_SS_CHI3_K, env-overridable
```

**chi3 uses `AMBERPERIODIC`, not `CIRCULARHARMONIC`, and that is the whole trick.** chi3 is
gauche at **either** sign — `validate.SS_CHI3` gates `|chi3|` for exactly that reason — and the
builds split **+1023 / -927** over 1950 structures, with **12 of 15 chunk groups containing
both signs**. One cst file is shared by a whole chunk, so a `CIRCULARHARMONIC` at +90 would
order half of every group to invert its disulfide. `AmberPeriodicFunc` is `k*(1 + cos(n*x -
x0))`, so `x0=0, n=2` has minima at **both** +90 and -90 and leaves the handedness the build
chose alone. Two traps, both pinned by `tests/test_cyclize.py::test_disulfide_ring_restraints`:
Rosetta reads the arguments as **`x0 n k`**, not `k n x0`
(`core/scoring/func/AmberPeriodicFunc.cc:69`); and **`CHARMM_PERIODIC` is not usable** — the
class exists but `FuncFactory` never registers the name, so emitting it fails at constraint-
read time inside the job.

**Smoke, array 57442557** (`runs/smoke-tests/2026-12-29_disulfide-ring-restraint.FINAL/`, 20
structures from the most-damaged cell x 2 arms, already relaxed unrestrained so protocol is the
only difference, 12 damaged + 8 already clean as the control): the `AtomPair` worked, the chi3
term did not. S-S 13 → **0**, but |chi3| only 7 → 5 with 3 of 40 driven out of range — minima
right, term too soft at k=4. That is what set k; see "Why `RING_SS_CHI3_K` is 16.0" below, and
the production result two sections on. **All four cohorts are ring-held as of 2026-12-30**, so
the 26% here describes the superseded unrestrained relax, not anything current.

### Why `RING_SS_CHI3_K` is 16.0, and how it was picked (2026-12-29)

Round one shipped at 4.0 — **never derived from anything, a first guess** — and the smoke
measured it: S-S repaired outright, chi3 barely moved, three passing structures driven out of
range into a 132-146 deg band, i.e. minima right, term too soft. The scale to match is
`ring_cst_lines`' omega restraints (`CIRCULARHARMONIC`, `RING_OMEGA_SD` = 15 deg): about their
minima a harmonic with sd *s* costs `(d/s)^2` and `AmberPeriodic` costs `~2k*d^2`, so **k =
1/(2 s^2) = 7.3 REU is exact stiffness parity with omega** — 4.0 was little over half of it,
which is why the relax won. Default is now **16.0**, ~2x parity: `0.5*k` = 8 REU at the 60/120
gate bounds, the full 16 at 135 deg. **k=8 (parity) and k=16 (2x) are measured at once** on the
same 40 structures, because k fails two ways — too soft repairs nothing, too stiff buys ring
geometry with ddG or motif placement — and one round of 8 tasks beats two rounds of 4.
`RING_SS_CHI3_K` reads from the environment (`scripts/interface.py`) and `relax_rescore.sbatch`
echoes it, so a sweep is a submission parameter, not a source edit. **Nothing in the output CSV
records it** — the value in force lives only in the run's `PROVENANCE` and its job log.

### The relax reader never gated the disulfide ring (2026-12-30)

**Second instance of the 2026-11-06 defect, same shape, different file.**
`scripts/analyze_relax.py` carried seven thresholds copied as literals out of `validate.py`, and
`geometry_fail()` checked **neither `post_ss_dist` nor `post_ss_chi3`** although `validate.check`
gates both. So the file that reads every relax run was blind to the geometry of the bond that
closes a disulfide ring — including, with some irony, the k sweep launched specifically to repair
chi3, whose `compare_relax_protocols.py` "failures by cause" line could only ever print omega and
self-contact.

Fixed by importing from `validate` **by reference** rather than by value, adding the two gates
beside the amide closure gate, and adding `test_analyze_relax_gate_parity` (24 assertions: the
constants are the same objects, no threshold literal survives above `geometry_fail`, the three
reader-owned constants match `validate.check`'s defaults, |chi3| is gated on the absolute value,
and an amide row is not gated on its empty S-S columns exactly as a disulfide row is not gated on
its empty closure column).

**What it changes, and what it does not.** On the unrestrained ssapp half the new gate moves the
geometry-clean count **419 → 346** of 630 rows and clean-in-both-arms **172 → 137**; chi3 is the
second-largest failure cause in that cohort, 103 of 630, behind self-contact's 215 and ahead of
S-S's 56. It does **not** retract the published headline: full gate, both arms, is **51 (apj 46,
uOR 5) with** the S-S gates and 61 (apj 54, uOR 7) without, and 51 is the number this file has
always carried. So the deliverable selection was computed down a path that did gate the ring
(`validate.check`) and it was `analyze_relax` that stood apart from it — re-running the analysis
on that cohort any day before 2026-12-30 would have printed 61 and quietly contradicted the
deliverable. The fix removes a contradiction rather than a result.

**The lesson is the one already on the books and it did not take.** A threshold copied between
files is a threshold that will drift, and the only durable fix is a reference plus a test that
fails when the two part company. Two files are now held that way; anything else that restates a
`validate` constant is the next instance waiting to happen.

### Retracted: "uOR's ddG does not overlap APJ's" (2026-12-29)

The 2026-12-18 deck argued — in its module docstring and in a slide **title** — that uOR's ddG
does not overlap apj's, and offered that as *the evidence for the defect rather than a
restatement of it*. **False: it was an artifact of the chirality gate.** Re-selected with the
gate exempt, same protocol:

| | basins | best | median | worst |
| --- | ---: | ---: | ---: | ---: |
| apj | 59 | −43.0 | −29.6 | −11.5 |
| uOR, gated (what the deck showed) | 12 | −10.7 | −5.1 | +3.5 |
| **uOR, gate exempt** | **28** | **−31.5** | −12.1 | +6.9 |

**15 of 28 uOR basins fall inside apj's range and uOR's best beats 35 of apj's 59** — the
figure was showing the gate, not the target. What survives is weaker and checkable: medians
17.5 REU apart, only **1** uOR basin beats apj's median, so apj is still the stronger target.
The defect case now rests solely on the improper-dihedral measurement, which none of this
touches. The figure draws each target's native reference instead of a divider, and every count
in `make_deck_both.py` is now **derived from the data** — eight were hand-typed, which is how a
figure kept asserting a claim its own inputs no longer supported.

### Two silent bugs in `selected_sequences.py` (2026-12-30)

Both found by running it on a disulfide run for the first time.

1. **The structure glob hardcoded `route='amide'`**, so every row of the ssapp run missed and fell
   into a warning-only `missing` list: it wrote an **empty** `sequences.csv` and exited 0. A total
   glob miss looks like "no structures", not an error.
2. **Rosetta spells the D half of a disulfide `DCS`**, not the `DCY` its own truncation rule
   predicts (`DLEU → DLE`), so **44 ring cysteines read as `X`**.

Fixed; route is a wildcard guarded by the existing ambiguity check. Regression test
`test_sequences_reads_every_route` pins both, and pins the wildcard *by reading the source*,
because the failure is invisible at runtime.

### A paired "before" needs the WHOLE key (2026-12-30)

Recorded because it cost a wrong answer inside one session. Reading the k sweep, a first pass
paired the smoke runs against the 431 cohort on `(relax_arm, structure)` and reported the
unrestrained baseline as 3/40 S-S and 9/40 chi3 failures — contradicting the k=4.0 round's own
PROVENANCE, which said 13/40 and 7/40. **The PROVENANCE was right.** `structure` is not unique
across cells: that key matched 80 rows of the 431 file for 40 smoke rows, and the dict built from
it silently kept the last row per key, mixing in structures from other build cells. The correct
key is the five fields `compare_relax_protocols.py` has always used —
`(relax_arm, target, scaffold, build_arm, structure)` — which is exactly why that script exists
and why reading a run by hand is the risk it was written to remove. Use the script.

## uOR: residues 102-107 are D-amino acids (2026-10-30, re-verified 2026-12-29)

Residues 102–107 of `uor_complex.pdb` chain A — **exactly the CDR3 tip, exactly the
transplanted motif** — have inverted backbone chirality. This is the single cause of every uOR
anomaly in the project, and it is upstream of the motif definition itself.

**What it does NOT mean, settled 2026-12-29.** Two readings that stood here for a month are
withdrawn. (a) **"uOR is uninterpretable" is too strong.** Dropping the chirality gate gives
uOR **28 clean basins, not 12**, and the native reference shows its epitope scores 14 REU worse
than apj's, so *referenced* the two targets are nearly identical (+16.5 vs +15.0). **uOR's
interface scores ARE comparable with apj's; its motif definition is not**, because flex ddG ran
on the D model. (b) **Chirality is a measurement, not a gate** (user) —
`relax_rescore.selected(..., exempt_chirality=True)`, CLI `--no-chirality-gate`, off by
default. Not because the gate was broken: apj flags **0 of 4200** despite 3400 carrying a
designed D at i+1, and uOR flags exactly **one** residue per structure, the same physical
**D-PHE106** at two pose offsets. It had to go because **PHE106 is a property of the input
scaffold that no design choice can affect**, and it fires **unevenly across build arms** —
`uor_i1/short/omega` 995 of 1050 against `short/loop7` 466 of 1050, purely because `loop7`
releases more of the motif to GenKIC and rebuilds PHE106 as L more often. Gating on it measures
the target and biases the arm comparison. Cost: uOR **107 selected against 715**, with
`uor_i1/short/omega` zeroed outright (**0 → 521**); **apj unchanged at 1365 either way** — so
the earlier "both uOR omega cells produced 0 valid structures" was 100% this gate, not closure.
*Surviving caveat:* these designs were built by superimposing L-designed peptides onto a target
whose 106 is inverted, so local geometry there is still suspect. The scores say how uOR designs
compare **with each other** under one protocol; they are not a repair of the model.

**The measurement, re-verified by two independent implementations.** The improper dihedral
N-CA-C-CB gives the backbone's chirality. Every L residue in every control sits at **+122.2 ±
0.3°** (9v32 H/L/A, apj chain A, uOR receptor chain B — **n = 921, zero exceptions**), while
uOR chain A 102–107 sit at **−116 to −130°**, with sharp boundaries at 101/102 and 107/108.
The function the gate uses is `validate.py:144`; its `_dihedral` computes
`atan2(cross(b1,w)·v, v·w)`, the negative of the conventional form, which is why its "9v32
reads positive" convention is self-consistent.

> An earlier version of this section tabulated ±57.7 / −50.3 per residue. **Those magnitudes
> are wrong** — ~180° off, from an ad-hoc diagnostic with a different atom ordering. The signs
> and the conclusion were right. The table was removed 2026-12-30 rather than left with a
> warning on it; do not re-derive anything from a copy of it.

**Positive phi is NOT the explanation**, which the original write-up never ruled out: four of
the six have ordinary L-region phi (102 −59.4°, 105 −52.5°, 104 −86.3°, 103 extended +163.7°);
only 106 and 107 are in positive-phi territory. Conversely **0 of the 28 positive-phi residues
in the all-L controls (3.0% of 921) read as inverted.** Phi and the CB improper dissociate
completely; the call rests only on the improper.

**Three earlier diagnoses are superseded and must not be acted on:** "the uOR model is
globally strained" (that was D residues scored against L Ramachandran tables), "the native pair
scores as a non-binder" (same six residues, not a bad receptor), and "the designs' sidechains
were never optimised against the receptor" (the designs are right; the target is wrong).

**It is a mirror-imaged backbone, not a modelling slip in the sidechains.** Bond lengths
through the region are normal (N-CA 1.48–1.51, CA-C 1.49–1.55, CA-CB 1.52–1.53 Å), so it is
almost certainly a local Coot refit artifact — the source filename contains "flip" twice
(`Rosetta_9_real_trunc_model_1_flip_fit_J126map-coot-0_flip.pdb`). `prep/nanobody_gpcr_prep.md`
checked occupancies, altlocs, missing atoms and bond lengths, but **never chirality**. Two
details in `validate.py` then let the consequence through unnoticed, and they were **two blind
spots in the same function**: `superimpose_on_motif` fits on **CA only**
(`cyclize/cyclize/validate.py:170`, still true — nothing constrains the sidechains of a
transplant whose whole purpose is reproducing sidechain contacts, which is why `interface.py`
reports `motif_rmsd_relaxed` separately), and `min_receptor_distance` was called with
`skip_nums={motif residues}` (`cyclize/cyclize/validate.py:189`), so the 2.2 Å clash filter was
measured **only on residues the design added** — a motif Tyr at 1.08 Å was invisible by
construction, which is how 68 of 68 passed. **Fixed in `c369694`**: motif residues now get a
slacker `motif_clash` threshold (2.2 Å) instead of being skipped. It propagated into all three
uOR scaffolds (short is 8 residues of which **6 are D**), into the `uor_nb` alanine scan that
selected the motif, and into every uOR design. apj scaffolds: 0.

**The mechanism: Rosetta silently re-imposes L.** The PDB labels these residues with standard L
three-letter codes, so Rosetta assigns L residue types on read and rebuilds CB and the
sidechain from ideal L internal coordinates. A CA-restrained `FastRelax` on chain A alone makes
that visible:

| | `total_score` | `rama_prepro` | `omega` | D-residues |
| --- | --- | --- | --- | --- |
| input | +45.3 | **31.96** | 3.01 | **6** |
| relaxed | −339.1 | **9.50** | 9.29 | **1** |

**That is not a repair.** Energy minimization cannot invert a stereocentre; the apparent fix is
the L rebuild, and its price is sidechain tips moving up to **6.70 Å** (Arg107) and **6.65 Å**
(Phe104) while the backbone holds within 0.72 Å.

**How it produces the clash.** The designs are built correctly as L and then CA-superimposed
onto **D** target coordinates. Backbone matches; CB lands on the opposite side:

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

**Residue 106 is the control that settles it** — the one motif residue the build left as D is
the one whose CB does not move. The per-atom gradient on `long__amide__DALA-GLY__c00` vs native
Y102 rules out the rotamer explanation outright: `N 0.23  CA 0.17  C 0.09  O 0.09 | CB 2.21  CG
2.56  CZ 3.26  OH 3.64`. **CB is not a rotamer degree of freedom** — its position is fixed by
the backbone, so a 2.21 Å CB displacement behind a 0.17 Å CA is the signature of inverted
chirality and of nothing else. The consequence at the interface: the design's Tyr reaches
**1.01–1.08 Å** of LYS238, where native Y102's closest receptor contact is an ordinary 2.48 Å
(CD1–CD 3.39 Å). That is why **68 of 68** built uOR complexes carry a sub-2.0 Å interchain pair
(mean closest approach **1.19 Å**, worst 0.77) against apj's 26 of 55 at a mean 1.80 Å, while
the native `uor_complex.pdb` is clean — nothing under 2.0 Å, closest 2.27 Å. The transplant
creates the clash; the input pose does not have it.

**Practical consequences.**

1. **A relax cannot decide the hand and will always silently choose L**, because of the residue
   naming. Do not use it as the repair, and do not read the `rama_prepro` drop as evidence of
   one.
2. **The hand must be settled against the original J126 density.** If the Coot backbone is mis-
   built and the protein is really L, Rosetta's L-ification points the right way but the
   sidechain positions it invents sit 2–7 Å from the deposited ones and must be re-refined. If
   the density supports the deposited sidechains, the backbone has to be rebuilt to match.
   Worthwhile for the structural record; **off the critical path** for design.
3. **If a D residue is ever intended, it must carry a D residue type** (`DTY`, `DPH`, `DAR`,
   …). Under standard L names Rosetta converts it without warning — which is exactly how this
   survived an alanine scan and two full design sweeps. **Add a chirality check to the prep
   pipeline.**
4. **Repair D-PHE106 before any uOR rebuild.** It is the residue the automatic L rebuild could
   not resolve (improper −88.3, neither clean L nor clean D), so it will not fix itself on the
   next read. No uOR rebuild is scheduled, but this must be done before one, not after, and "we
   relaxed it" does not count as having done it.

**Not a fix: re-aligning designs onto a relaxed input pose while keeping the ORIGINAL
scaffolds.** The clash is on the design side; relaxing the input moves K238 and native Y102 by
tenths of an Å, which cannot absorb a 2.6–3.9 Å sidechain displacement. The 2026-10-30 rebuild
does something different and is *not* contradicted: it re-excises the motif **from the relaxed
pose itself**, so scaffold and alignment target are the same object and the mismatch disappears
by construction. **One consistency requirement follows:** the alignment target and the receptor
must come from the same pose. They currently do — `uOR_scaffolds/{short,medium,long}.pdb` are
excised verbatim from `uor_complex.pdb` chain A at 0.000 Å CA deviation. **If the uOR receptor
is ever replaced, the scaffolds must be regenerated from that same replacement pose** or every
design inherits a systematic offset.
