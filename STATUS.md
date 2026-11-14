# Project status

Last updated 2026-11-13. Hand-maintained; `cyclize status <target>` and `flexddg status <target>` are
the live sources of truth for job state.

> ### Read this first: 51808648 finished, its amide half is VOID, and the tree moved (2026-11-13)
>
> **Every output path in this file changed today.** Run outputs now live in `cyclize/runs/` as
> `<YYYYMMDD>_<stage>_<jobid>[.STATUS]`, one directory per run, each with a `PROVENANCE` file;
> `scripts/` is code only. Start at **`cyclize/runs/README.md`** — it names which directory holds
> the final structures, which is the question this file used to answer badly. Status suffixes:
> `.FINAL` deliverable, `.VOID` conclusions wrong, `.SUPERSEDED` correct but bettered, `.CRASHED`.
>
> **Array 51808648 completed 2026-11-10 18:13, 52/52, all 862 structure-scorings.** The banner
> below describing it as RUNNING is stale. Its results split in two:
>
> | | where | state |
> | --- | --- | --- |
> | **ssapp, 630 rows** | `runs/20261110_relaxscore_ssapp_51808648.FINAL/` | **FINAL** |
> | amide, 232 rows | `runs/20261110_relaxscore_amide_51808648.VOID/` | **VOID** |
> | amide re-run | `runs/20261113_relaxscore_amide_rerun/` | running, job **52280090** |
>
> #### The amide half is void because the relax never restrained the amide ring
>
> `interface.xml()` built the relax scorefunction as `ref2015` with **only**
> `coordinate_constraint` reweighted. `PeptideCyclizeMover` holds the amide closure with
> **atom_pair, angle and dihedral** constraints, and `ref2015.wts` lists **no constraint scoretype
> at all** (checked in the 3.14 database), so all three sat at weight **0**. FastRelax ignored every
> constraint the cyclize mover added; the ring was held only by a CA leash, which constrains
> neither the closure C–N distance, nor the carbonyl oxygen, nor omega.
>
> All 116 amide structures passed the 2.05–2.45 Å closure gate *before* the relax. After it, 27 did
> — failing in **both** directions (44 collapsed below 2.05, 45 drifted above 2.45, worst **7.69 Å**,
> which is an open ring, not a strained bond) with the median sitting at an ideal 2.32. That
> two-sided scatter is an unrestrained degree of freedom, not a design defect.
>
> **The disulfides were untouched**, because `ForceDisulfides` declares real CYD connectivity and
> **`dslf_fa13` already carries weight 1.25 in ref2015** — an active scored term. Post-relax S-S
> median **2.04 Å** against an ideal 2.05, 287/315 in gate.
>
> **So every amide-vs-ssapp route comparison from this array is confounded**: ssapp's ring was
> restrained and amide's was not. "ssapp is the better route" is NOT established. Fixed in
> `interface.xml()` (all three terms at 1.0; `InterfaceAnalyzer` and `Ddg` still use plain
> `ref2015`), pinned by `test_interface_declares_the_ring`.
>
> **Paired smoke, chunk 10, same 4 structures, same arm, only the weights changed:**
> closure 2.179/2.883/2.908/2.005 → **2.243/2.250/2.213/2.247** (ideal 2.25), omega
> 54.8/27.7/23.7/38.7 → **17.5/11.1/21.6/12.2**, and dG moves only ±3 REU with no consistent
> direction. The fix repairs the chemistry without inflating the score.
>
> #### Corrected gate counts — four post_* columns were missing and are now backfilled
>
> `--collect` writes the current `FIELDS` list with `r.get(k, '')`, so columns added after a run
> appear **as headers that are empty in every row**. `post_min_motif_receptor_dist`,
> `post_min_added_receptor_dist`, `post_ss_chi3` and `post_n_bad_chirality` were in that state for
> all 630 ssapp rows. Without the first two the production receptor gate cannot be applied at all —
> `post_min_receptor_dist` is a single all-atom minimum, while production uses **2.2 Å for motif
> residues and 3.0 Å for added residues**. Backfilled from the relaxed PDBs on disk
> (`scripts/backfill_post_columns.py`, no Rosetta re-run, same `validate` functions).
>
> **Full production gate on the 630 ssapp rows, passing in BOTH restraint arms: 51** (apj 46,
> uOR 5). Per gate, out of 315 per arm:
>
> | gate | loose | tight |
> | --- | --- | --- |
> | cis == 0 | 315 | 315 |
> | omega ≤ 30° | 300 | 294 |
> | S-S 1.90–2.20 Å | 287 | 287 |
> | **S-S chi3 60–120°** | **257** | **270** |
> | chirality clean | 315 | 315 |
> | self-contact | 220 | 222 |
> | motif–receptor ≥ 2.2 Å | 315 | 312 |
> | **added–receptor ≥ 3.0 Å** | **114** | **109** |
>
> **The added-residue clash gate is now the binding constraint**, and the chi3 gauche window
> rejects 15–18% — neither was being checked post-relax before today. Any earlier count that used a
> single 2.2 Å all-atom threshold and no chi3 is too generous.
>
> **What still stands from the 11-10 run:** the receptor clash IS largely a rigid-placement
> artifact. Motif–receptor clearance reaches 2.2 Å in 315/315 and 312/315 — including in the
> `tight` arm, where the motif is pinned at 0.1 Å and moves a median 0.03 Å. The clash clears
> without abandoning the pharmacophore, which is the question the whole run existed to answer.
>
> #### Also today
>
> * **The i+1 sweep will be rebuilt** (user decision, 2026-11-13, both `apj_i1` and `uor_i1`).
>   `apj_i1/cyclize.json` is byte-identical to `apj`'s apart from `routes`, `redesign_i1` and the
>   title — same complex, same scaffolds — so it needs **no input relax and no motif re-excision**,
>   only the `sweep_seeds()` enumeration. Both are now targets in `run_geometry_test.RELAXED`, with
>   `sweep_seeds()` threaded through the build *and* `relax_rescore.context()`. The sbatch is not
>   written yet. The archived i1 designs cannot be rescored into validity — **rebuild, not rescore**.
> * `--seeds` is now **required** for an i1 target: the old default shares `ASN-GLY` with the sweep,
>   so forgetting it would have built 1 variant of 21 and exited 0.
> * `relax_rescore.py` gained `--geom-test`; that input path was hardcoded with no override.
> * `inspect_set.py --out` is now required — the old default was reused across runs and the script
>   copies in without pruning, which is why `runs/20261030_inspect.VOID/` has a 24-row manifest
>   describing 76 PDBs.
> * **`structure` is not a primary key** in `relaxed.csv`: 630 rows hold 215 distinct values,
>   because the variant id carries scaffold and route but not target or build_arm. Join on
>   `(relax_arm, target, scaffold, route, build_arm, structure)`.
> * **`ssmut` now validates its disulfide instead of forcing it** — `protocol.ssmut_disulfidize`,
>   default on, ssmut only. See the corrected recommendation further down; expect honest
>   rejections rather than working designs, because that route's backbone is frozen.
>
> #### Jobs in flight as of 2026-11-13 evening
>
> | job | what | state |
> | --- | --- | --- |
> | **52280090** | amide re-run, 15 chunks → `runs/20261113_relaxscore_amide_rerun/` | RUNNING |
> | **52281659** | i+1 sweep rebuild, 8 tasks → `runs/20261113_geomtest_i1/` | PENDING |
>
> 52281659 builds `apj_i1` and `uor_i1` at 1050 structures per cell (21 swept identities x
> nstruct 50), amide only, arms `omega` + `loop7`, from the same relaxed inputs as the main cohort.
> One task per cell rather than per seed group: the parent run built these 8-mers at ~1 s/structure
> (150-structure tasks ran 1.5-3 min), so a cell lands in ~20 min and the array respects the
> aggregate-to-10-minutes rule. Smoke at nstruct 2 gave 29/42 valid, in line with the parent's
> ~71%. `base` is omitted as the already-established control.
>
> ### Superseded 2026-11-13 — kept for the reasoning trail
>
> ### Read this first: the relax run is finally submitted (2026-11-10, array 51808648)
>
> **`relax_rescore` array 51808648, tasks 0-51, submitted 2026-11-10, RUNNING since 12:23.** 431
> placement-independent passers x 2 restraint arms = 862 structure-scorings. This is the run every
> "the relax has never run" note below was waiting for, and it is the **baseline**, not a comparison
> against one: every interface number elsewhere in this file is an as-is, no-relax number on archived
> structures. Collect with `python3 cyclize/runs/20261110_relaxscore_ssapp_51808648.FINAL.py --collect`. Full description in
> `cyclize/README.md`, "The relax run".
>
> **Live state, 2026-11-10 ~12:50:** tasks 0 and 1 running (27 min in, both on `sh03-01n08`), 2-51
> pending on queue depth alone, 0 of 52 chunk CSVs written -- each chunk writes its CSV only at the
> end, so progress is read from `relax_rescore/*/relaxed/*.pdb`, not from the CSV count. **Cost,
> measured rather than estimated:** `amide` ~2.4 min/structure, `ssapp` ~4.4, and since `ssapp` is
> **315 of the 431** it governs the wall clock -- ~55 CPU-hours total, longest chunk ~1.5 h against
> the 4 h limit. At 2 concurrent tasks that is a long tail; Slurm will widen as cores free.
> Task 1 is one of the four chunks sharing the label `loose__apj__medium__ssapp__loop7`, so the
> chunk-index fix below is confirmed under real concurrency and not just in the validation run.
>
> **Three bugs were fixed to get there, and two of them retract things I reported earlier the same
> day.** Both were caught by the user looking at the structures instead of the numbers, after I
> reported that the relax had walked the motif 5-7 A and failed to clear the clash:
>
> 1. **`motif_rmsd_relaxed` was never a drift measurement.** The CSV paired a pinned-only, re-fitted
>    `motif_rmsd` against a whole-motif, in-place `motif_rmsd_relaxed` and invited exactly one false
>    reading. Running the same function on the **as-is** complex -- nothing moved at all -- returns
>    **6.313**, against the 5.524 I called drift. Over the pinned residues the pair is
>    **0.004 -> 0.511**, i.e. the 0.5 A CA restraint doing what it says. This is `4904e47`'s mistake
>    one layer down, and **production `interface.py` had it one line up too** (`build_complex` called
>    with no `fit=`). Both fixed; whole-motif value kept as `motif_rmsd_relaxed_all`, not gated on.
> 2. **The clash finding was backwards.** With the as-is control: **0.36 -> 2.54 A** and
>    **0.46 -> 2.45 A**. The relax cleared it, reproducing 50216944's 0.77 -> 2.88.
> 3. **52 chunks share only 20 labels**, so up to 4 concurrent array tasks would have shared one work
>    dir and dropped each other's score rows. The work dir now carries the chunk index.
>
> **What survives, and what to expect.** The ring damage is real: on the amide/`loop7` smoke pair the
> relax drove `omega_max_dev` 15.03 -> 38.43 and 77.43 and pulled a closure carbonyl from 2.240 to
> 1.593, *introducing* the 2026-10-30 misplaced-O defect, because the restraint is on CA only. But it
> is **not universal** -- the pre-submit validation chunk (ssapp/`omega`) came back at 16.48 and 19.72
> with S-S 2.034/2.21, essentially undamaged. Route- and arm-dependent, which is what 862 structures
> are for. **Read the `post_*` columns before any dG.**
>
> That validation chunk also produced `dG_separated` **-43.5 and -42.8** over ~2030 A^2 against the
> as-is best of -25.2. Two structures, unconfirmed, **not a result** -- but the first numbers here
> from a relaxed, chemically-gated, pinned-fit pose.
>
> Still not done: **restraining omega/closure through the relax.** The fix is a restraint, not a
> filter, and it should be chosen from this run's 862 structures rather than from 2.

> ### Read this first: the gate was wrong, and the corrected answer is 1 of 3750 (2026-11-06)
>
> **Nothing had run since 2026-10-30** (true as of 2026-11-06; superseded by array 51808648 above).
> No compute was used for any number below — array 50395153's
> structures were already built with `omega_trans`, so re-scoring them is a valid measurement of the
> current protocol. `scripts/rescore_geom_test.py` wrote `runs/20261106_rescore_wholemotif.VOID/rescore.csv`
> (3750 rows).
>
> **Beware `cyclize status apj` / `status uor`.** Both still report every variant `done`, 50/50
> closed. That is the ARCHIVED pre-10-30 set, which `cyclize/ARCHIVE.md` voids; the command reads
> output trees `$SCRATCH` has not purged. Newest file under `apj/` is 10-30 11:43, under `uor/`
> 10-29 13:45. It is not a current run.
> *(Resolved 2026-11-13: those directories are now `runs/20261029_designs_{apj,uor}.VOID/`, so
> `cyclize status apj` fails to find a target rather than reporting the archived set as done. The
> trap this paragraph warns about can no longer fire.)*
>
> #### Five ways the geometry test scored something other than what production scores
>
> `run_geometry_test.py` restated the production gate instead of calling it, and had drifted from
> `validate.py` in five places. All five are fixed — it now imports every threshold and every
> measurement, and `test_geometry_test_gate_parity` fails if a number is inlined back in.
>
> | # | divergence | effect |
> | --- | --- | --- |
> | 1 | `intra_min` computed, never gated (the documented defect A) | self-contact never rejected |
> | 2 | polar intra never computed at all | `INTRA_MIN_POLAR` never applied |
> | 3 | closure window `2.15-2.35` vs production `2.05-2.45` | stricter than production |
> | 4 | S-S window `1.95-2.15` vs production `1.90-2.20` | stricter than production |
> | 5 | **ring walked cyclically on the disulfide routes** | see below |
>
> **Number 5 is the one that mattered.** A disulfide-closed ring has NO peptide bond between the
> last and first residue; the test measured that phantom dihedral anyway and folded it into
> `omega_max_dev` and the cis count. Recomputed over all 1950 ss structures:
>
> | | measured as cyclic (the bug) | chemically correct |
> | --- | --- | --- |
> | `omega_max_dev` median | 43.0 deg | **15.1** |
> | cis == 0 | 339/1950 | **1355/1950** |
> | all bonds planar <30 deg | 685/1950 | **1581/1950** |
>
> **So "the disulfide routes are still broken" was a measurement artifact, and so was "`omega_trans`
> barely moves `ssapp`".** The real S-S bond is near-ideal: median **2.05-2.06 A** against ideal
> 2.05, not the 2.28 A recorded. The superseded section further down is corrected in place.
>
> #### And the same bug is in production analysis
>
> `analysis.py:32` called `validate.check()` without `route` or `expect_d`, so **every disulfide
> structure was scored as an amide** — phantom bond walked, and `closure_ON` measured between the
> two Cys instead of the S-S, so the real bond went ungated and a meaningless O...N was gated in its
> place. Without `expect_d` every deliberate D residue (the D-Cys of a DCYD pair, the D turn seed of
> DPRO-GLY) counted as a chirality error. **Fixed**, with `test_analysis_passes_route`. This was
> live: the next `cyclize analyse` run on any disulfide variant would have reproduced it.
>
> #### The corrected verdict, full production gate, 3750 structures
>
> **1 passes.** Per-arm, and with the known-artifact motif-receptor gate excluded (see below):
>
> | target/route/arm | n | PASS, full gate | PASS, artifact excluded |
> | --- | --- | --- | --- |
> | **apj/amide/`omega`** | 300 | **1** | **13** |
> | apj/ssapp/`omega` | 300 | 0 | 10 |
> | apj/amide/`loop7` | 300 | 0 | 2 |
> | apj/ssapp/`loop7` | 300 | 0 | 2 |
> | apj/\*/`base` | 600 | 0 | 0 |
> | **uor/\* (every arm, both routes, ssmut included)** | 1950 | **0** | **0** |
>
> **The motif-receptor clash gate rejects 568-598 of every 600** and is the artifact job 50216944
> already diagnosed: `validate.py` measures the raw superimposed pose, a CA-restrained relax moves
> closest approach 0.77 -> 2.88 A, and `interface.py` relaxes anyway. The right-hand column is
> therefore the honest candidate count. Nothing else here is an artifact.
>
> ~~**Motif drift is real and it is now the binding constraint** — apj/amide/`omega` 380/600,
> apj/ssapp/`omega` 486/600, so ssapp holds the transplanted motif WORSE.~~ **Both claims retracted
> the same day — pinned motif RMSD is 0.00 in every arm of both routes.** Those counts came from a
> gate that measured the residues `pick_release` deliberately samples. See "the answer is 431" below.
> **There is no motif-drift problem.** With drift gone the binding constraint is the
> motif-receptor gate, which needs a relax to interpret, and self-contact
> (apj/amide/`omega` 324/600, apj/ssapp/`omega` 252/600) which does not.
>
> **`omega` beats `loop7` again, decisively** (13 vs 2 amide, 10 vs 2 ssapp). It stays dropped.
>
> #### uOR is zero everywhere, and defect B is why
>
> Unexpected D residues, split by target: **apj 0 / 1800, uOR 1499 / 1950 (77%)**. apj is
> chirality-clean, which also confirms the `expect_d` fix is correct — apj's DPRO/DALA seeds are no
> longer miscounted. **uOR cannot produce a passing structure until D-PHE106 is repaired**, and
> relaxing does not repair it. This vindicates parking uOR; see the standing decision below.
>
> #### `ssmut` is two fixes from being the best route, which was not visible before
>
> It is the only route with **zero motif drift** — it appends nothing and reproduces the native
> backbone by construction, which is the entire problem every other route has. Its only blockers are
> (a) S-S distance **1.56 A** and chi3 out of gauche in 50/50, because `ForceDisulfides` forces a
> bond across a gap that cannot hold one, and (b) defect B, since ssmut exists only on uOR/short.
> ~~**Recommended: replace `ForceDisulfides` with `Disulfidize`** on this route — it searches and
> validates against native disulfide 6D geometry (`match_rt_limit`) instead of forcing. Set
> `min_loop` explicitly; its default of 8 silently rejects an 8-mer closing 1<->8. Not yet done.~~
> **DONE 2026-11-13**, behind `protocol.ssmut_disulfidize` (default on), ssmut only — `ssapp` keeps
> `ForceDisulfides`, where GenKIC closes the ring around the appended cysteines and the bond is
> real (median 2.05-2.06 A). `min_loop` is emitted as the actual separation (7 for a 1<->8 ring),
> and `set1`/`set2` confine the search to the pair the route already chose. Pinned by
> `test_ssmut_validates_its_disulfide`.
>
> **Temper the expectation: this will probably turn 50 false positives into 50 honest rejections,
> not into working designs.** ssmut appends nothing, samples nothing, and relaxes with `bb="0"`
> (`build.py`, the `if not p['loop']` branch), so the backbone has **no freedom to form the bond** —
> `Disulfidize` will simply decline a pair whose 6D geometry does not support a disulfide instead
> of fabricating one at 1.56 A. Giving the termini that freedom is a separate change and is not
> made. Blocker (b) is also untouched, so nothing from this route is interpretable until D-PHE106
> is repaired; that is why no job was submitted for it.
>
> Worth noting it is the same *class* of defect as the 2026-11-13 constraint-weight bug at the top
> of this file: a mover asserting chemistry that nothing downstream verifies. `ForceDisulfides`
> declared a bond the geometry could not hold; the relax scorefunction ignored the constraints that
> were supposed to hold one. Both were invisible until someone measured the resulting geometry.
>
> #### Why appending idealised beta-strand residues will not reach disulfide distance
>
> Considered and rejected on the existing data. Terminal CB-CB on the relaxed scaffolds:
> apj short 5.66 / medium 6.20 / long 5.58; uOR short **4.25** / medium 5.87 / long 5.57 (register
> 209 on all six). Symmetric extension preserves `i + j = 209` exactly — which is the problem:
> staying on the ladder keeps the ladder's strand separation. **medium IS short extended by one each
> side and long by two more, so the triple is already an empirical test, and it oscillates
> (5.66 -> 6.20 -> 5.58) rather than converging.** A disulfide needs CB-CB ~3.8-4.1 A, hence
> `Disulfidize`'s `max_cb_dist=5` screen. uOR/short at 4.25 A is the one narrow-pleat case, and it
> is the only scaffold where ssmut was ever available — not a coincidence. Reaching S-S range
> requires curling the termini OFF the ladder, which is what GenKIC already does.
>
> #### Settled: the `omega_max_dev ~ 15.07` constant
>
> `inspect_20261101/NOTES.md` logged this as "too tight to be sampling and unexplained." It is the
> **frozen motif-interior pre-proline bond**, inherited from the relaxed input and unreachable by the
> build because the MoveMap holds motif backbone at `bb=0`: apj measures **15.08 deg** at
> PHE106-PRO107 and uOR **12.68 deg** at PHE105-PHE106 on every relaxed scaffold, matching the
> observed modes exactly. So in the fixed arms `omega_max_dev` reports the INPUT, not the build, and
> has almost no discriminating power. `run_geometry_test.py` now also emits
> **`omega_max_dev_added`** over sampled bonds only; on a sample apj structure that reads 3.13 deg
> (amide) and 7.39 deg (ssapp) against the headline 15.07. Compare arms on that column.
> *(uOR's worst bond is at PHE105-**PHE106** — the same residue as defect B.)*
>
> #### The relax has never run either — and this file was wrong about that
>
> **Two claims in the sections below are false, checked against disk.** (1) "Verified end to end on
> 2026-10-30" describes `interface.py` relax output — `motif_rmsd_relaxed`, `pep_shift`,
> `dG_vs_native`, three native rows. **No CSV in the repo contains those columns and none contains a
> native row.** `apj/interface/{cyclic,linear}.xml`, both dated 10-30 11:43, contain **zero** relax
> movers, and `apj/interface/interface.csv` has 16 columns of as-is output on archived structures.
> (2) "`uor/interface/` has no `interface.csv` at all" — **it does**, 9667 bytes, dated 10-29.
>
> So **no relaxed interface scoring has ever been performed.** The first run will be the baseline,
> not a comparison against one. Two gaps were fixed before it, both found by reading the emitted XML:
>
> | gap | what it was | fix |
> | --- | --- | --- |
> | **the disulfide ring was never declared** | `PeptideCyclizeMover` for amide, **nothing** for ssapp/ssmut, and no `-in:detect_disulf` either, so the S-S survived `FastRelax` only if Rosetta autodetected it. The build never relied on that (`ForceDisulfides`, `build.py:282`, plus `-in:detect_disulf false`). | `xml(disulfide="a:b")` emits `ForceDisulfides` ahead of the relax |
> | **the relax treated the motif like everything else** | one `CoordinateConstraintGenerator` with **no `residue_selector`**: every CA at `sd=0.5`, motif and all ~350 receptor residues alike. The cheapest way to clear a clash is then to slide the pharmacophore, with `motif_rmsd_relaxed` reporting it only afterwards. | `xml(motif_resnums=, motif_sd=)` splits it — tight on motif, `RELAX_SD` on the complement |
>
> The second removes a real asymmetry: **the build freezes motif backbone at `bb="0"`, while the
> scoring relax had been letting it move as freely as anything else** — rigid where the motif is
> constructed, loose where it is judged. Nothing had recorded that.
>
> Neither gap has yet corrupted a result, because no relaxed run exists. Pinned by
> `test_interface_declares_the_ring`.
>
> #### What to run next, and on what
>
> **Standing decision (user, 2026-11-06): rigidly superimposed structures are not a basis for
> judging designs — everything must be relaxed and rescored.** Only the **receptor-contact** gates
> are invalidated by that, though. **Motif drift is NOT**, and an earlier version of this banner
> wrongly dropped it, giving a selection of 431:
>
> `motif_rmsd` is a **Kabsch fit of the design's motif CAs onto the native motif's CAs**
> (`validate.py:184-186`) — a shape comparison between two peptides, with no receptor, no relax and
> no energy in it. It asks whether the *build* preserved the motif's conformation, and it is as
> placement-independent as the cis and omega gates. It is a different quantity from
> `motif_rmsd_relaxed`, which asks whether the *scored pose* kept the motif where the native put it
> and does require the relax. A relax changing motif RMSD does not make the pre-relax value
> placement-dependent.
>
> **~~Corrected selection: 68, all apj.~~ Wrong too — retracted the same day. The answer is 431.**
> That revision applied the whole-motif drift gate, and the user's objection was the right one:
> **GenKIC preserves the motif, so where was drift coming from?** It was coming from the residues
> `pick_release` deliberately hands to the GenKIC loop. Measured over 2300 structures:
>
> | target/route/arm | n | **PINNED** med/max | whole-motif med/max |
> | --- | --- | --- | --- |
> | apj/amide/`omega` | 300 | **0.00 / 0.00** | 1.34 / 2.31 |
> | apj/ssapp/`omega` | 300 | **0.00 / 0.00** | 1.41 / 2.65 |
> | apj/amide/`loop7` | 300 | **0.00 / 0.00** | 2.09 / 4.05 |
> | apj/ssapp/`loop7` | 300 | **0.00 / 0.00** | 2.39 / 4.71 |
> | uOR, all arms | 1150 | **0.00 / 0.00** | 1.39 – 2.15 |
>
> **Exactly 0.00, max 0.00, everywhere** — not 0.02, literally zero, because the build pins those
> residues with `bb="0"` plus coordinate constraints so their coordinates are untouched. The whole-
> motif figure scales with how many residues are released: 3 of 8 in `omega`, 5 of 8 in `loop7`.
>
> **Standing decision (user, 2026-11-06): a residue GenKIC sampled must not be penalised as motif
> drift.** `check()` now takes `released` and gates on the pinned subset, reporting
> `motif_rmsd_all` separately. Re-run confirms **motif drift now rejects 0 of 3750**, and the
> selection returns to:
>
> | | apj | uOR | total |
> | --- | --- | --- | --- |
> | sound irrespective of placement | **357** | 74 | **431** |
>
> ~21.5 CPU-hours per arm. Reading order is `interface.py`'s own: **geometry, then
> `motif_rmsd_relaxed`, then dG** — and the geometry gates must be re-run on the *relaxed* pose,
> which nothing currently does.
>
> **Two earlier claims die with this.** "Motif drift is the binding constraint" — no, pinned drift is
> zero. "ssapp holds the motif worse than amide, 486/600 vs 380/600" — no, both are zero on pinned
> residues; that comparison was whole-motif content plus an indexing error. And **`loop7` was judged
> on fidelity it was never trying to preserve** — it releases 5 of 8 against `omega`'s 3, so the
> drift gate penalised it in proportion to how much it sampled. Its case now rests on the intrinsic
> gates alone (157/600 against `omega`'s 202/600): still behind, but not by the recorded margin.
>
> #### The superposition changed too, and it moved which structure passes
>
> Fitting on pinned residues (coordinate-identical to the input scaffold) recovers the input frame
> exactly, where the old whole-motif fit was pulled by the sampled residues. Every receptor distance
> shifted as a result. **The sole full passer is now
> `apj short__ssapp__DCYD-CYD/short_0019` at 2.23 A**, and
> `apj short__amide__GLY-GLY/short_0027` — reported as the sole passer earlier the same day — moved
> 2.35 -> **1.76 A** and fails. The count is still 1 of 3750.
>
> **Treat that instability as the result.** A change in how the fit is defined, with no coordinate
> altered, reshuffled which structure passes. It is independent support for the standing decision
> that rigidly superimposed structures are not a basis for judging designs.

**Nothing is running as of 2026-11-06.** (Previously recorded 2026-11-01; still true, nothing has
run since 2026-10-30 18:23.) The geometry test re-run, array **50395153**, finished
2026-10-30 18:23 — 24/24 COMPLETED, 3750 structures, and every task produced its full 150 (or 200),
including the six apj/medium tasks that built nothing last time. Its readout is the banner
immediately below. The pre-fix baseline is preserved at
`cyclize/runs/20261030_geomtest_50344068_prefix/`; this run wrote to `runs/20261030_geomtest_50395153/`.

The rest of the rebuild chain has run: relax inputs (array
**50326999**, 20/20 COMPLETED), re-excise motifs (**50319161**, COMPLETED), and the geometry test
(array **50344068**, 24/24 COMPLETED, 285 structures). `{apj,uor}_complex_relaxed.pdb` and
`{apj_scaffolds,uOR_scaffolds}_relaxed/` are on disk. The geometry test's verdict and its diagnosis
are the next banner down. The two jobs outstanding on 10-29 both finished and are read out below:
job 50216944 (uOR clash relief) and the `cldn6_9v32fab` scan (array 50209855 + analysis 50209859).

> *(Unrelated to this project: array **50337408** `reloop_turns` also finished on 10-30, task 3
> TIMEOUT at the 3 h wall. It belongs to `/scratch/users/bvbell/thioether_new_dataset/relooping`,
> not to xlink, and is noted here only so it is not mistaken for part of the rebuild chain.)*

> ### Read this first: the geometry fixes worked, and the designs still do not pass (2026-11-01)
>
> **Array 50395153, 24/24 COMPLETED, 3750 structures.** Two separate questions got answered, and
> they have opposite answers. Do not quote one as the other.
>
> **1. Did the anchor-junction fix and `omega_trans` do what they claimed? Yes, cleanly.** Scored
> with the *production* gate (`validate.py:check`) over all 600 `omega`/`amide` structures:
>
> | gate | apj (n=300) | uor (n=300) |
> | --- | --- | --- |
> | **cis peptide bonds** | **0 fail** | **0 fail** |
> | omega planarity (30 deg) | 15 (5%) | 15 (5%) |
> | closure `O···N` | 45 (15%) | 53 (18%) |
>
> Zero cis bonds in 600 structures, against cis-at-the-junction in 270 of 270 before the fix. This
> is confirmed by a code path independent of the test that produced it, and corroborated a third
> way by Rosetta's own torsion energy in the build `score.sc` files (below).
>
> **The `base` arm stayed broken (1-2 of 600), and that is what makes this a result.** The
> `SetTorsion` junction fix was applied in *every* arm including `base`; if it had been the whole
> story `base` would have recovered too. It did not. **`omega_trans` is the active ingredient.**
>
> Per-arm yield on the geometry test's own `valid` column, amide route:
>
> | arm | apj/short | apj/medium | uor/short | uor/medium |
> | --- | --- | --- | --- | --- |
> | `base` (control) | 1/150 | 1/150 | 0/150 | 0/150 |
> | **`omega`** | **106 (71%)** | **99 (66%)** | **117 (78%)** | **81 (54%)** |
> | `loop7` | 109 (73%) | 95 (63%) | 63 (42%) | 75 (50%) |
>
> **`loop7` buys nothing** — it ties `omega` on apj and is much worse on uor/short (42% vs 78%). By
> the plan's own rule it is now dropped; that is 8 of 24 tasks of future compute saved.
>
> **apj/medium builds again**, 150/150 in every arm against 0 before, and it was fixed as a *side
> effect* of the junction fix. Diagnosed by jobs 50391482 / 50394065: GenKIC's `loop_bump_check`
> rejecting on **external** clash, 162 of 162 attempts, while a `nobump` run succeeded in 7 s. The
> cis junction was folding the loop into the receptor. The `fix_balanced` / `fix_cside` candidate
> fixes in `scripts/repro_apjmed/` were never needed and were not applied.
>
> **2. Do the designs pass production validation? Almost none — 4 of 600.** The geometry gates are
> no longer what rejects them. Independent gate-failure counts, same 600 structures:
>
> | gate | apj | uor |
> | --- | --- | --- |
> | motif residue clashes receptor (<2.2 A) | 94% | 100% |
> | motif drifted >1.0 A | 68% | 59% |
> | turn seed wrong handedness | 56% | 57% |
> | design contacts itself | 48% | 60% |
> | **unexpected D residue** | — | **98%** |
>
> Two of these need separating. **The motif-receptor clash is probably not real**: it is the same
> artifact job 50216944 already diagnosed — `validate.py` measures the raw superimposed pose, and a
> CA-restrained relax moved closest approach from 0.77 A to 2.88 A. `interface.py` relaxes anyway,
> so this gate rejects a problem the scoring protocol already handles. **Motif drift, seed
> handedness and self-contact are real and are new information**: 68% drifting past 1.0 A means the
> build is not holding the transplanted motif where it was put, which is the entire point of the
> transplant, and nothing in the geometry test measures it.
>
> ### Two defects this readout exposed
>
> **A. `run_geometry_test.py` does not apply the clash gate its own header documents.**
> `geometry_test.sbatch:37-38` states validity includes "no nonpolar intra-peptide contact under
> 3.0 A", and `run_geometry_test.py` computes `intra_min` and writes it to the CSV — but
> `run_geometry_test.py:247-252` builds `valid` from `n_cis`, `omega_max_dev` and closure only.
> `intra_min` is never read. Production `validate.py:53` *does* enforce `INTRA_MIN = 3.0`. Applying
> it to the existing CSVs drops the amide `omega`+`loop7` total from **745/1200 to 357/1200**. The
> per-arm numbers in the yield table above are therefore the loose ones. ~~**Not yet fixed in
> code.**~~ **Fixed 2026-11-06** — and it was one of five divergences, not one; see the banner at
> the top of this file. Both `omega_max_dev` tables in this section measure the input's frozen
> pre-proline bond as much as the build, which the banner also settles.
>
> **B. The relaxed uOR scaffolds still contain a D residue — PHE106.** The relax fixed 5 of the
> original 6; 106 survived, in `uOR_scaffolds_relaxed/{short,medium}.pdb` and in
> `uor_complex_relaxed.pdb`. It propagates into 98% of uOR designs. This is consistent with this
> file's own earlier note that the relax "leaves only 1 of 6 D residues" — but the rebuild plan
> then treated relaxing as *the repair*, and it is not one. **uOR is still building on an inverted
> stereocentre at a motif position.** Standing decision 1 is amended accordingly.
>
> ### Torsion energy, from the build scorefiles (already on disk, previously unread)
>
> The geometry test wrote `score.sc` for all 75 variant dirs. Medians, amide route:
>
> | target/scaffold/arm | omega | rama_prepro | fa_rep | total |
> | --- | --- | --- | --- | --- |
> | apj/short/`base` | 10.4 | 22.0 | 18.5 | 59.5 |
> | apj/short/`omega` | **2.4** | 17.2 | **9.1** | **34.7** |
> | uor/short/`base` | 15.4 | 33.2 | 21.6 | 99.0 |
> | uor/short/`omega` | **4.5** | 26.4 | **10.7** | 69.8 |
>
> Three readings. The **omega term confirms the fix on a different instrument** (10.4 -> 2.4 apj,
> 15.4 -> 4.5 uor). **`fa_rep` is 9-11 against the archived set's ~3300** — the self-intersection
> that swamped `total_score` is gone. And **uOR's `rama_prepro` stays high** (26-33 vs apj's 16-22)
> where the relax was expected to close that gap; that is exactly what the surviving D-PHE106
> predicts, so it corroborates defect B from a second direction. These are build-time `score.sc`
> values — per "Scoring a closed design", they are **not** comparable to rescored numbers, so use
> them to compare arms within this run and nothing else.
>
> ### ~~The disulfide routes are still broken~~ — RETRACTED 2026-11-06, this was a measurement bug
>
> **Do not cite this section.** The counts below come from walking the disulfide ring through a
> last->first peptide bond that does not exist, which inflated `omega_max_dev` from a median of 15.1
> to 43.0 deg and cut cis==0 from 1355/1950 to 339/1950. The real S-S bond is near-ideal (median
> 2.05-2.06 A, not 2.28). The disulfide routes close fine; they fail on **motif drift**, worse than
> amide does. See the 2026-11-06 banner at the top of this file. The one true claim here is the
> `ssmut` row: that route really is 0/50, at S-S 1.56 A, and the cause is `ForceDisulfides`.
>
> | route | base | omega | loop7 |
> | --- | --- | --- | --- |
> | `ssapp` | 0/600 | 28/600 (5%) | 25/600 (4%) |
> | `ssmut` (uor only) | 0/50 | 0/50 | 0/50 |
>
> `omega_trans` barely moves `ssapp` — omega_max_dev median only 55 -> 36 deg, and `cis == 0`
> reaches 34/150 against the amide arms' 150/150. The S-S gate itself passes ~50%; **cis and
> non-planarity are what kill it**, i.e. precisely what `omega_trans` fixed for amide and did not
> fix here. Not diagnosed. `ssmut` additionally scores **identically in all three arms**
> (omega_max_dev 21.92 every time) because it appends nothing, so the arms are the same run three
> times and 100 of its 150 structures are redundant compute; it also fails the S-S gate on all 50
> despite reproducing the native backbone by construction, which does not obviously make sense.
>
> ### What has NOT been scored
>
> **ddG has not been run on anything from 50395153.** ~~`cyclize/runs/20261029_designs_apj.VOID/interface/interface.csv` is 52
> rows dated 10-30 11:43 — the archived design plus three natives from the `interface.py`
> verification run. `cyclize/runs/20261029_designs_uor.VOID/interface/` has no `interface.csv` at all.~~ **Both halves of that
> are wrong — corrected 2026-11-06, see the banner at the top.** The 52 rows are as-is, no-relax
> output on archived structures, with **no native rows** and none of the rewrite's columns; the
> emitted XML contains zero relax movers. And `uor/interface/interface.csv` **does** exist. The
> conclusion stands and is stronger than written: `dG_vs_native` has never been computed for
> anything, and **no relaxed interface run has ever been performed at all.**
>
> ### Inspection set
>
> `cyclize/runs/20261101_inspect.SUPERSEDED/` — the 4 full passers and 16 that fail only the suspect
> motif-receptor gate, each as a peptide PDB and as a two-chain complex (peptide chain P, receptor
> chain B). apj only; uOR excluded for defect B. `NOTES.md` there records two things to be
> suspicious of: two of the four passers clear the closure only on `validate`'s slacker 2.05-2.45 A
> window and would fail the geometry test's 2.15-2.35, and `omega_max_dev` reads ~15.07 on every
> structure varying only in the third decimal, which is too tight to be sampling and is unexplained.

> ### Superseded 2026-11-01 by the banner above, kept for the reasoning trail
>
> ### The geometry test ran clean and returned 0 valid of 285 — and the cause is one bond
>
> **Read this before concluding that `omega_trans` failed, because it did not.** Array 50344068,
> 24/24 tasks COMPLETED, 285 structures built. Zero passed the full gate list. But the arms separate
> exactly as the fix predicted, on apj/short amide:
>
> | metric | `base` | `omega` | `loop7` |
> | --- | --- | --- | --- |
> | omega_max_dev, median | 48.9 deg | **17.9** | 21.4 |
> | closure `O···N`, median | 1.66 A | **2.19** (ideal 2.15-2.35) | 2.17 |
> | closure gate pass | 10/45 | **25/45** | 17/45 |
> | total cis bonds | 212 | **119** | 114 |
>
> `omega_trans` works on every bond it can reach. Two things hid that, and **neither is a reason to
> abandon the GenKIC route**:
>
> 1. **One bond that nothing could reach was cis in 270 of 270 structures that append anything** --
>    the anchor junction, measuring a constant **0.000 +/- 0.04 deg**, because `PeptideStubMover`
>    builds appended bonds at omega 0 and never sets it. It was the only cis bond in the `omega` and
>    `loop7` arms on the short scaffolds, and the i/i+2 compression across it was also the worst
>    intra-peptide contact. **It affects amide and disulfide alike** (only `ssmut` escapes, by
>    appending nothing). Full diagnosis, the controlled ssapp experiment that proves it, and the
>    `SetTorsion` fix: `cyclize/README.md`, "The anchor junction".
> 2. **The intra-peptide clash gate rejected the native motif**, reading 2.76-2.81 A on the relaxed
>    inputs against a 3.0 A threshold, because it scored hydrogen bonds as collisions. Same
>    type-blindness as the 3.4 A version flagged earlier. Fixed; see `cyclize/README.md`,
>    "Clash threshold".
>
> With the junction bond excluded, `cis == 0` goes from 0/15 to **15/15** on apj/short and uor/short
> in both the `omega` and `loop7` arms. **That is a projection from rescoring the existing output,
> not a rebuild** — pinning the junction changes what GenKIC finds, so the real yield has to be
> measured by re-running, and the arms must be re-run before any production build.
>
> **This supersedes the "Replace the closure protocol" recommendation below.** That recommendation
> was written when 0-of-311 had no mechanical explanation. It now has one, it is specific, and the
> fix is two edits rather than a port to `simple_cycpep_predict`. Re-run the geometry test first.
>
> **Still open:** all six **apj/medium** tasks (6,7,8,18,19,20) produced no structures at all, in
> both routes, while apj/short, uor/short and uor/medium all built. That is a separate failure from
> the junction defect and is not yet diagnosed. `-mute all` suppressed the Rosetta error, so the
> logs say only "5 jobs failed".
>
> **Does more terminal flexibility help?** No, and `loop7` already tested it. `pick_release` drains
> the N side first (`variants.py:131-133`) and the N side never runs out, so `loop7` extended
> `[9,10,1,2,3]` to `[9,10,1,2,3,4,5]` — every added residue on the far side from the junction.
> Extending *toward* it would put the anchor in the loop and `omega_trans` would then pin it for
> free, but on apj/short that anchor is **E108, a 2.8-3.3 REU hotspot**, the 5th strongest in the
> scan; `releasable()` correctly refuses it and sampling a hotspot's backbone defeats the transplant.
> `loop7` was not wasted — it gave the best planarity of any arm (omega < 30 deg in 42/45 against
> `base`'s 9/45). Terminal flexibility helps sampling quality; it cannot reach the anchor bond.

> **The first geometry test exited 0 and built nothing — array 50321818 is void.** All 13 tasks
> that ran before it was cancelled report `no structures produced`, in every arm including `base`,
> and every task exited **0**, so `sacct` says COMPLETED and only the logs say otherwise. **Do not
> read a COMPLETED geom_test as a result; read the `structures produced` line.** Every variant
> segfaulted in `GeneralizedKIC::addloopgeometry` ->
> `Conformation::append_residue_by_bond` -> `get_chemical_root_and_anchor_atomnos`.
>
> Cause: `run_geometry_test.py` passed **`-s <target>_complex_relaxed.pdb`**, the two-chain
> complex, while `build.xml` numbers residues from 1 within the *excised peptide* (`motif
> resnums="1-8"`, `<Append anchor_rsd="8"/>`, pivots 9/10/1/2/3). So `PeptideStubMover` appended
> the turn onto residue 8 of the **receptor** and GenKIC walked off the chemical graph. Production
> was never affected — `build.py:297` puts the *scaffold* in the manifest and `runner.command`
> feeds that to `-s`. The test alone was wrong, which is why it failed in the control arm too.
>
> It also dropped three flags `runner.command` sets deliberately, and the missing one bites: with
> `-in:detect_disulf` left at its default, the `ssapp`/`ssmut` tasks aborted differently
> (`std::out_of_range: map::at`, SIGABRT) because the SG pair is far apart until GenKIC closes the
> ring. **Fixed by sharing the list**: `runner.BUILD_FLAGS` now holds the pose-chemistry flags and
> both the production runner and the geometry test use it, so a test can no longer build a
> different pose from the thing it is testing. Regression test `test_geometry_test_input` pins
> `-s` to the scaffold and the flag list to production's. The crashed output tree is kept at
> `cyclize/runs/20261030_geomtest_50321818.CRASHED/` for the crash logs.

> **The relax was resubmitted.** The first attempt (50318433) ran `nstruct 10` serially in two
> tasks against a 3 h wall. Measured rate was ~18 min/decoy on uor and **~32 min on apj**, so apj
> needed ~5 h 20 m and would have been killed at ~6 decoys. It is now **one decoy per array task**
> (20 tasks), which finishes in one decoy's wall time instead of ten. The 3 decoys the first
> attempt had already written are kept and merged — `reexcise_motifs.py` now globs `relax*.sc`
> rather than reading a single scorefile, and skips any PDB with no scorefile row, since that is a
> partial write from a killed job and a NaN score silently wins a `min()`. `50319161` was
> re-pointed at the new array with `scontrol update`, so the chain is intact.

> ### Read this first: uOR residues 102-107 are D-amino acids
>
> Found 2026-10-30. Six consecutive residues at the CDR3 tip of `uor_complex.pdb` chain A have
> inverted backbone chirality — **exactly the transplanted motif**, Y102 included. It is a local
> Coot artifact (bond lengths are normal; the source filename contains "flip" twice), and it
> propagated into all three uOR scaffolds, the `uor_nb` alanine scan that selected the motif, and
> every uOR design.
>
> **It is the single cause of every uOR anomaly recorded in this file** — the `rama_prepro` of
> 33-37, the native-pair control scoring as a non-binder, and the 68-of-68 interface clash. Earlier
> explanations of those three ("global strain", "a strained input model", "a sidechain rotamer
> problem in the designs") are **all superseded**; they are left in place below with corrections
> attached, because the reasoning trail matters, but do not act on them.
>
> **No uOR number anywhere in this file is currently trustworthy, and uOR work cannot be rescored
> into validity — it has to be rebuilt from a repaired model.** Evidence and the repair plan:
> `cyclize/README.md`, "Actual root cause: uOR residues 102-107 are D-amino acids".
>
> ### And read this second: the macrocycles have broken amide bonds
>
> Also found 2026-10-30, independent of the above, and it affects **both** GPCR targets. The rings
> close with correct bond *lengths* (1.31-1.34 Å) but **omega is not planar**. Across all 314
> built complexes in all four targets (314 PDBs on disk; 311 of them carry a scored
> `interface.csv` row, which is the denominator used for validity below):
>
> - **281 / 314 (89%)** have at least one peptide bond more than 30° from planar
> - **476 / 3716 bonds (13%)** are non-planar; worst deviation median 65°, **max 90°** — a 90°
>   amide has no partial double-bond character at all, i.e. it is not a peptide bond
> - **618 cis bonds that are not before proline**, against 25 legitimate cis-Pro. Non-proline cis
>   is ~0.03% of bonds in real proteins; here it is **17%**
>
> With omega free, the chain folds back in ways real peptides cannot — which is what produces the
> self-intersection (`CA8–CA10` at **1.87 Å**, worst heavy-atom pair **0.64 Å**) and the ~3300 REU
> of intra-peptide `fa_rep`. Self-intersection is the *symptom*; non-planar omega is the cause.
>
> **The non-planarity is introduced by the build, not inherited** (checked 2026-10-30). No bond in
> any input chain exceeds 30° from planar: apj nanobody tops out at 25.2°, uOR at 10.3°,
> experimental 9v32 at 21.1°. Those input maxima are mildly non-ideal pre-proline bonds and are
> normal. The ≥30° population is entirely the pipeline's doing, and it lands specifically **at the
> turn and the ring-closure seam** — in `apj_i1 long__amide__DALA-GLY__c01` the two broken bonds
> are `1 ALA→2 LYS` at 90.0° (adjacent to the seam) and `13 DAL→14 GLY` at 70.8° (in the turn),
> while every motif-interior bond between them matches the input exactly.
>
> **~~Correspondingly, the good news: some structures introduce none at all.~~ Retracted the same
> day — see below. That claim rested on `apj medium__amide__DPRO-GLY__c00`, whose closure carbonyl
> oxygen turns out to sit 0.38 Å from the next nitrogen. There is no existence proof of a clean
> closure.**
>
> ### And read this third: the amide closure itself is wrong
>
> Found by visual inspection 2026-10-30, after every automated check above had passed it. **The
> closure carbonyl oxygen is misplaced.** At the ring-closure bond of
> `apj medium__amide__DPRO-GLY__c00` the `O···N` distance is **0.38 Å** against an ideal
> **2.25 Å**, with an `O=C–N` angle of **16.3°** against 123°. The oxygen is sitting essentially
> on top of the next residue's nitrogen.
>
> *(Attribution corrected by audit: that structure was the geometry-ranked **inspection set's**
> top pick, not this file's dG-best design. The dG-best, `apj short__amide__DPRO-GLY`, has a
> correct closure at 2.23 Å — it fails on flanking omega instead, at −75° and +45°. 75 of 239
> amides do have a sound closure oxygen, which is why 0-of-311 rests on the combination of
> criteria rather than on this one.)*
>
> It is exclusively a closure defect — **every one of 2627 internal peptide bonds measures
> 2.23–2.29 Å** — and it affects **136 / 239 amide complexes (57%)**, median 1.85 Å, minimum
> 0.14 Å. It is present in the raw build output, not introduced by scoring.
>
> **And the closure is paid for by wrecking its neighbours.** Bucketing every bond by ring-distance
> from the closure:
>
> | distance | n | non-planar >30° | cis (non-Pro) |
> | --- | --- | --- | --- |
> | 0 (the closure bond) | 239 | 0% | 0% |
> | **1 (flanking)** | 478 | **47%** | **50%** |
> | 2 | 478 | 24% | 43% |
> | 3 | 478 | 1% | 0% |
> | 4+ | 1193 | 0% | 0% |
>
> `PeptideCyclizeMover` constrains the closure bond itself — hence the pristine row 0 — but nothing
> constrains the flanking bonds or the carbonyl oxygen, so GenKIC buys the closure by flipping the
> neighbours cis and twisting them out of plane.
>
> **Why no filter caught it:** `O` and `N` are a **1-3 (geminal) pair through `C`**, and Rosetta
> excludes 1-3 pairs from `fa_rep` — so a 0.14 Å oxygen–nitrogen overlap costs *literally nothing*
> in score (`corr(closure O···N, total_score) = +0.10`). The intra-peptide clash scan skipped the
> closure pair by construction. `validate.py` checks motif RMSD, seed phi and receptor distance,
> none of which involve the oxygen. The defect was invisible to every metric and visible by eye.
>
> ### The bottom line: 0 of 311 complexes are geometrically clean
>
> | amide (239) | surviving |
> | --- | --- |
> | closure `O···N` 2.15–2.35 Å | 75 |
> | + no non-proline cis near the closure | **1** |
> | + flanking bonds planar (<30°) | **0** |
>
> | disulfide (72) | surviving |
> | --- | --- |
> | no non-proline cis near the closure | 1 |
> | + flanking planar | 1 |
> | + no self-intersection (≥3.0 Å) | **0** |
>
> Every amide design has a broken closure oxygen, or a cis bond beside the closure, or a
> non-planar flanking bond — usually more than one. **The GenKIC closure protocol as configured
> does not produce chemically valid macrocycles**, and this could not be fixed by filtering,
> because there was nothing to filter down to.
>
> **`validate.py` now has gates for all of this** (2026-10-30, `c369694`): no cis bonds at all,
> omega planarity, route-aware closure geometry, intra-peptide clash, and chirality. They reject
> **314 of 314** archived complexes with zero false passes. The protocol fix is `omega_trans`
> (default on). Both are in place *before* the rebuild, which is the point.
>
> ### Three counts in this file do not reconcile. Flagged, not silently fixed (audit 2026-10-30)
>
> None of them changes any conclusion — every path leads to "0 of 311 valid" — but do not quote
> the individual figures as exact until someone recomputes them. The archived PDBs are still
> under `cyclize/<target>/` until `$SCRATCH` purges them, so this is recoverable work, not lost.
>
> | claim | conflicting claim | note |
> | --- | --- | --- |
> | "80 clashing below 2.5 Å, 56 polar 2.5–3.0, 10 nonpolar 2.5–3.0" | sums to **146**, against a stated denominator of **143** apj structures | the binned table further down sums correctly to 143 but gives **79** below 2.5 Å and **64** in 2.5–3.0 |
> | "**281 / 314** have a bond >30° from planar" | the gate regression reports **omega 270** | same quantity, same 314 complexes, same threshold |
> | closure-O defect "affects **136 / 239** amide complexes" | the *slacker* 2.05–2.45 Å gate rejects **143** | a looser gate rejecting more than the stated affected population needs explaining |
>
> The "~56% self-intersect" figure rests on the 80, so it inherits the first row's uncertainty.
>
> **One correction to the self-intersection claim above, in the designs' favour.** The `intra_min`
> criterion of ≥3.4 Å did not distinguish atom types, and a 2.8–3.0 Å N···O contact is a hydrogen
> bond, not a clash. Of 143 apj structures the closest intra-peptide contact is: **80 genuinely
> clashing** below 2.5 Å (e.g. 1.72 Å O···C), 56 polar at 2.5–3.0 Å (hydrogen bonds, fine), and 10
> nonpolar at 2.5–3.0 Å. So roughly **56%** self-intersect, not 100% — "the best in the set is
> 2.99 Å against a ≥3.4 Å norm" overstated it.
>
> **The 0-of-311 conclusion does not depend on that threshold.** Re-checked on criteria that are
> unambiguous — correct closure oxygen, no non-proline cis beside the closure, planar flanking
> bonds, and (for the disulfides) no sub-2.5 Å contact — the counts are still **0 / 239 amide** and
> **0 / 72 disulfide**.
>
> **The scorefunction flagged it and nothing was listening**: build-time `score.sc` reads `omega`
> 34.7 and `rama_prepro` 40.9, but `fa_rep` 3278.8 swamps them in `total_score` and no filter ever
> looked. GenKIC runs `loop_bump_check` and `rama_prepro_check` but **has no omega filter**, and
> `FastRelax` cannot repair it because the MoveMap sets `bb=0` on motif residues, freezing their
> omega at whatever the closure produced.
>
> `dG_separated` then **cancels** intra-peptide energy entirely, so the defect carries no score
> penalty while the collapsed mass buries extra surface — the ranking was actively selecting for
> it. All seven top apj designs by dG are among the worst offenders.
>
> **So both targets need rebuilding. uOR carries two independent defects (D-residues *and* broken
> closure); apj carries one.** The CLDN flex ddG targets are unaffected by both and are the only
> results currently standing unqualified. See "Recommendations" immediately below.

## The 2026-10-30 rebuild

**The entire pre-2026-10-30 design set is archived and superseded.** 0 of 311 scored complexes
were chemically valid; the full diagnosis is in `cyclize/ARCHIVE.md`.

```
$OAK/bvbell_archive/xlink_cyclize_invalid_geometry_20261030.tar.gz   72 MB, 10274 files
```

One tarball, not loose files — OAK was at 93% of its inode quota and `$GROUP_HOME` at 99% of
volume. The originals stay under `cyclize/<target>/` until `$SCRATCH` purges them.

### The plan

1. **Relax both input complexes** (`cyclize/runs/20261030_relaxinputs_50326999.sbatch`, array **50326999**).
   CA-restrained FastRelax, sd 0.5 Å, 3 repeats, 10 decoys per target — **one decoy per array
   task**, so the step costs one decoy's wall time rather than ten. See the banner for why the
   serial first attempt (50318433) was cancelled.
2. **Re-excise the motifs from the relaxed poses** (`cyclize/scripts/reexcise_motifs.py`, job
   **50319161**, chained `afterok`). Residue ranges are read from the existing scaffolds rather
   than hard-coded, so the new scaffolds cover exactly the same positions and the `i + j = 209`
   register check applies unchanged — apj short 101-108 / medium 100-109 / long 99-110, uOR short
   101-108 / medium 100-109 / long 98-111. Writes `*_complex_relaxed.pdb` and
   `{apj_scaffolds,uOR_scaffolds}_relaxed/`.
3. **Realign designs to those same relaxed models.** This is the point of the exercise: taking the
   motif source *and* the alignment target from one pose removes the D-vs-L mismatch by
   construction, because Rosetta's L rebuild is then baked into both sides.
4. **Geometry test before any production run** (`cyclize/scripts/geometry_test.sbatch`, array
   **50344068**; 50321818 was the chained first attempt and is void — see the banner). 2 targets x
   2 scaffolds x 3 arms x **2 route groups** = 24 tasks,
   nstruct 5. **Both closure chemistries are tested**, because both are independently broken:
   `ssapp` S-S distance runs a median 2.28 Å against an ideal 2.05 and as high as **5.82 Å**
   (not a bond at all), with |chi3| outside the 60-120° gauche window in 43 of 74; the one `ssmut`
   structure is 1.70 Å at chi3 164°. `omega_trans` pins peptide bonds and skips the S-S by design,
   so for the disulfide routes it fixes the *flanking* bonds while `ForceDisulfides` + `FastRelax`
   govern the bond itself.

### The three test arms

| arm | what it changes |
| --- | --- |
| `base` | relaxed input only, omega unconstrained — control, should reproduce the failure |
| `omega` | `protocol.omega_trans=True` — pin every sampled peptide bond trans |
| `loop7` | `omega_trans` + `target_loop=7` — release two more cold terminal motif residues |

Validity is **route-aware**: amide needs closure `O···N` 2.15-2.35 Å; disulfide needs S-S
1.95-2.15 Å with |CB-SG-SG-CB| in 60-120°. Both additionally need **zero cis peptide bonds at all**
— not merely no non-proline cis — and every bond within 30° of planar. Both input nanobodies are
100% trans, so the stricter rule forbids nothing that was native; it does mean a cis-Pro turn,
which `base` sometimes produced, is now a rejection.

**The `omega` arm is the actual fix.** GenKIC with CA pivots solves phi/psi at the pivots and
leaves omega free — `variants.TARGET_LOOP`'s own comment says so — and `PeptideCyclizeMover`
constrains only the closure bond. Because omega is *not* a solved DOF, a `set_dihedral` perturber
setting it to 180° holds through the closure solve. Implemented in `build.py` behind
`protocol.omega_trans` (default on), with test coverage in `tests/test_cyclize.py`.

**`loop7` is the fallback and only runs because it is cheap to test alongside.** It extends the
sampled loop by releasing two further *cold* terminal motif residues — `pick_release` never
releases a hotspot. Note what this does and does not do: released residues **keep their identity**
(nothing is designed at those positions, only their backbone is sampled), and the motif still gains
**only 2 residues**. Use it only if `omega` alone cannot close.

### Decision: the relaxed structures are the design basis (2026-10-30)

**Standing decision — the relaxed models are what this application designs against, and the
chirality repair is not a prerequisite.** Rationale: designing L-peptide macrocycles requires a
self-consistent L target, and relaxing the input produces exactly that. Rosetta was already
L-ifying the motif silently on every read; relaxing makes that explicit and puts the motif source
and the alignment target in the same pose, which is what removes the D-vs-L mismatch.

What this accepts, stated plainly so it is not rediscovered later: the relaxed uOR motif is
**Rosetta's conformation, not the experimental one**. The L rebuild moves motif sidechain tips up
to **6.70 Å** (Arg107) and **6.65 Å** (Phe104) while the backbone holds within 0.72 Å. So uOR
designs are internally comparable and chemically sound, but the uOR motif conformation is a model
prediction rather than a density-derived observation. **apj is unaffected** — it is clean on
chirality and its relaxed model is a regularised version of the same conformation.

**What this does *not* resolve:** the `flexddg/uor_nb/` alanine scan that *selected* the uOR motif
ran on the D-residue model. Choosing to design against relaxed structures does not make that
scan's hotspots correct — they were measured on inverted stereocentres.

### Decision: do not re-run the `uor_nb` alanine scan (2026-10-30)

**Standing decision — `uor_nb` is not being re-run, and uOR is not blocked on it.** The rescan was
previously listed as required before any uOR result could be read as hotspot-driven. It is being
dropped because the dependency runs the other way: uOR is parked behind the apj pipeline anyway
(see "uOR — recommend deprioritising"), so the scan would be re-establishing the motivation for
work that is not scheduled. It is not a cheap scan either: `flexddg/uor_nb/mutations.txt` has
**23 positions** at ~19 CPU-hours each, so **~440 CPU-hours**. If uOR is ever resumed as a lead target, revisit this
first — it is a decision about sequencing, not a finding that the old scan is sound.

**What this costs, stated plainly so it is not rediscovered later: the uOR motif definition rests
on a scan of inverted stereocentres, and that is now a permanent caveat rather than a to-do.**
Specifically, uOR's 8 hotspots / 13.6 REU are not independent evidence, Y102's hotspot status is
unverified, and the choice of which residues the motif contains may be wrong. Any uOR result must
be reported as "designed against a motif selected on a defective model", and uOR must never be
compared to apj on hotspot counts or total REU — apj's 10 / 26.2 came from a clean model and the
two numbers are not commensurable.

Settling the hand against the original J126 density remains worthwhile for the structural record,
but it is **no longer on the critical path** for design.

## The `interface.py` rewrite (2026-10-30)

**Done. Three fixes, all default-on, and together they change every number the script has ever
produced — the committed pre-10-30 `interface.csv` files are superseded and must not be compared
across the change.** Nothing has been rescored yet: that waits on the geometry test producing
valid builds, because rescoring bad builds more carefully is still scoring bad builds.

| fix | what it does | why |
| --- | --- | --- |
| restrained relax | CA-restrained `FastRelax` (sd 0.5 Å, 1 repeat) before `InterfaceAnalyzer`, exactly the validated 50216944 protocol | the old script repacked sidechains and never relieved backbone, so a superposition clash no rotamer could escape read as a huge positive dG. That is the whole of uOR's +368 to +1208 |
| `--native` | scores the excised motif itself in the receptor through the same protocol, one per scaffold, and reports **`dG_vs_native` = design − native** | `dG_separated` has no reference state, so an absolute REU figure means nothing. This is the column to read |
| `-ex1 -ex2` | extended rotamers on every repack | the emitted XML carries no TaskOperations, so the repack ran on the default library |

**And the measurement that was missing: `motif_rmsd_relaxed`.** The relax buys its clash relief by
*moving the peptide* — up to 1.26 Å CA RMSD in the 50216944 test set, against original motif RMSDs
of 0.09–0.65 Å. A pose that scores −33 by abandoning the transplanted motif is not a win, and
until now nothing measured that. The CSV now carries `motif_rmsd` (pre-relax), `motif_rmsd_relaxed`
(post-relax) and `pep_shift` (how far the whole peptide travelled), and the summary print ranks
only structures holding the motif within 1.0 Å.

`motif_rmsd_relaxed` is measured **in place, with no re-fitting**, which is deliberate and differs
from `validate`'s measurement. Re-fitting answers "is the shape still similar"; the question here
is whether the pharmacophore is still *where the native put it*. Re-fitting a drifted motif back
onto the native and calling it faithful is exactly the error the column exists to prevent.

Two caveats survive: `dG_cross` is void whenever the relax runs (VirtualRoot changes the fold
tree; it reads 0.000 and is no longer written to the CSV), and the native reference is a **linear**
peptide so it alone never gets `PeptideCyclizeMover` — correct, since the native is not a
macrocycle, but it is the one respect in which it is not treated identically.

`--no-relax` reproduces the old as-is numbers for regression; `--no-native` and `--no-ex`
likewise. All three also have affirmative spellings (`--relax`, `--native`, `--ex`) which are
no-ops, so a submission script can state its protocol rather than imply it by omission.

**Verified end to end on 2026-10-30, on one archived apj design plus the three native references.**
The archived design is invalid and the numbers are not a result; what was being tested is the
machinery, and it works:

| structure | motif_rmsd | → relaxed | pep_shift | dG_sep | dG_vs_native |
| --- | --- | --- | --- | --- | --- |
| `long__amide__ASN-GLY__c00` | 0.361 | **0.594** | 0.607 | −54.1 | **−1.03** |
| `native__long` | 0 | 0.224 | 0.224 | −53.1 | 0 |
| `native__medium` | 0 | 0.282 | 0.282 | −46.4 | 0 |
| `native__short` | 0 | 0.263 | 0.263 | −42.8 | 0 |

Three things to take from it. **The natives are a built-in consistency check and they pass** —
for a native, `motif_rmsd_relaxed` and `pep_shift` measure the same thing and come out identical
to three decimals, which they must, since the native *is* the motif. **The relax moves the
design visibly** (0.361 → 0.594 motif RMSD), which is exactly the drift that used to be
invisible. And **the native reference resets the scale**: the excised apj motif alone scores
−42.8 to −53.1 REU, so a design at −54.1 is roughly *native-equivalent*, not the "−25 REU binder"
the old as-is pipeline implied. Expect `dG_vs_native` near zero to be the honest baseline a
macrocycle has to beat, and note the native's own `total_score` is **−947**, against the ~+3300
of strain the archived designs carried.

Cost measured at the same time: **~3 min/structure** (12.5 min for four), against ~3.6 s before.

**A fourth fix, found by the first test run of the above and worth knowing about generally:
`read_scorefile` was silently returning stale data.** Rosetta **appends** to an existing scorefile
and writes its header only once — `-overwrite` does not cover scorefiles. The relax arm emits one
more column than the as-is arm did, so against a leftover `linear.sc` the header had 62 data
columns and every new row had 63. `zip(header, fields)` truncates to the shorter, so `description`
picked up the second-to-last value, every new row landed under a garbage key, and **the rows that
answered the lookup were the stale as-is rows from the previous run**. The designs came back
carrying their old numbers and the three native rows vanished with only a "no score row" warning
to show for it. Fixed twice over: the scorefile is deleted before each run, and the parser now
re-reads the header whenever one appears and drops any row whose width disagrees with it, so the
failure is loud if the first guard is ever bypassed.

The other two scorefile parsers were checked the same day. `reexcise_motifs.py` already dropped
width-mismatched rows but took line 0 as the only header; it now re-reads headers the same way,
which it needs since the relax fan-out gives it one scorefile per array task to merge.
`rescore.py`'s `parse_breakdown` identifies its header by content (`'resi1' in f`) and would
crash rather than mislead on an appended file, so it is safe as written. **The general lesson:
`-overwrite` does not apply to scorefiles, so any parser that reads one across a protocol change
is exposed.**

## Recommendations (2026-10-30)

**Headline: do not rebuild either target yet. Both rebuilds depend on an unanswered geometry
question, and running them first would reproduce the same defects at the same scale.**

### Replace the closure protocol. Filtering cannot save this one.

> **Largely superseded 2026-10-30 by the geometry test — read the banner at the top of this file
> first.** The premise here is that the protocol's failure had no identified mechanism. It now has
> one: a single anchor-junction bond that `PeptideStubMover` builds cis and that nothing downstream
> could reach, cis in 270 of 270 structures. The paragraph below correctly identifies that the
> carbonyl oxygen and the flanking bonds are unconstrained, and items 1-4 are still worth doing —
> but **"move to `simple_cycpep_predict`" is no longer the recommended next step.** Re-run the
> geometry test with the junction fix and measure the yield before porting anything.

**0 of 311 complexes are geometrically clean** (table in the banner above), so there is no
surviving subset to filter down to and no existence proof that the current protocol can produce a
valid macrocycle. An earlier version of this section said the opposite, on the strength of one
structure whose closure oxygen had not been measured; that has been retracted.

The defect is specific and consistent: `PeptideCyclizeMover` constrains the closure `C–N` bond and
nothing else, so the carbonyl oxygen and the two flanking peptide bonds are unconstrained, and
GenKIC satisfies the ring by distorting exactly those. Three things are therefore unconstrained
that must not be — O placement, flanking omega, and flanking cis/trans.

**Recommended: move to `simple_cycpep_predict`.** It is Rosetta's supported application for
cyclic peptides, it handles omega, cis-proline and ring closure natively rather than leaving them
to a generic KIC call, and `rosetta/3.14` on Sherlock has it (`ml rosetta/3.14`). The existing
`build.py` machinery — motif pinning, route selection, seed enumeration — is still useful; what
should be replaced is the GenKIC block and the cyclisation, not the surrounding pipeline.

If the GenKIC route is kept instead, all of the following are required, not optional:

1. **Constrain the closure carbonyl oxygen**, not just `C–N`. This is the defect no score term can
   see (O and N are a 1-3 pair, excluded from `fa_rep`).
2. **Constrain omega on the flanking bonds** and filter any non-proline cis. GenKIC has no native
   omega filter — that is the hole all of this came through.
3. **Let `FastRelax` minimize omega near the closure** — the MoveMap currently freezes motif
   backbone (`bb="0"`), so even a correct constraint cannot act there.
4. **Re-measure yield honestly afterwards**, against the full criteria list, before any production
   run. Expect it to be low; the current protocol's effective yield of valid structures is zero.

### APJ — the better target, and where to spend effort

Recommended: **make apj the lead target.** It carries one defect rather than two, its input is
structurally sound (AlphaFold3 model, 0 inverted residues, clean scaffolds), and its hotspot signal
is roughly twice uOR's (10 hotspots / 26.2 REU against 8 / 13.6). Fix the closure pipeline here,
where a clean result is interpretable, and only then apply the validated pipeline to uOR.

Order: gate test above -> ~~fix `validate.py` (omega gate, intra-peptide clash gate, stop skipping
motif residues in the receptor-clash test)~~ **done `c369694`** -> re-run validation over existing
output to size the damage (**done — the gates reject 314/314**) -> rebuild -> rescore with a
native reference (`interface.py --native`, **the script is done, the run is not**).

Standing caveats that do not block this: the apj input carries the 5VBL construct's five mutations
including **W261K at the W6.48 toggle**, has no ligand modelled, and the CDR1 contribution
(R27 + Y33, 5.6 REU) is unrecoverable by any CDR3-only macrocycle. apj is the better target, not a
clean one.

### uOR — recommend deprioritising

Recommended: **park uOR until the apj pipeline is proven.** The case against spending on it now:

- it carries **both** defects — the D-residue motif *and* the same broken closure;
- its input is the least reliable object in the project: a Coot-built model, no ligand, and an
  undetected chirality error in precisely the six residues the whole design depends on;
- the chirality repair is not a quick fix, and **a relax will not do it**. Tested 2026-10-30: a
  CA-restrained `FastRelax` on chain A drops `rama_prepro` 31.96 → 9.50 and leaves only 1 of 6
  D residues — but that is not minimization inverting stereocentres (impossible); it is **Rosetta
  assigning L residue types from the standard three-letter codes and rebuilding CB from ideal L
  geometry on read**. The price is sidechain tips moving up to **6.70 Å** (Arg107) and **6.65 Å**
  (Phe104) while the backbone holds within 0.72 Å. A relax silently picks L and cannot adjudicate
  the hand; **only the original J126 density can**, and whether it is available and resolves the
  question is itself unverified;
- **everything that selected uOR as a target is downstream of the error.** The `uor_nb` alanine
  scan ran on the D-residue model, so the 8 hotspots and the 13.6 REU that justified the work are
  not independent evidence — and, per the standing decision above, **that is not being fixed.**
  The scan is not being re-run, so this stays a permanent caveat on every uOR result.

If uOR is resumed, the order is: **re-decide whether the target is worth it** -> re-excise
scaffolds from the relaxed model -> rebuild. The decision point is first, and it is a real one:
it now has to be made on hotspots that are known to be measured wrong, so the honest options are
to re-run `uor_nb` after all (reversing the standing decision) or to proceed accepting that the
motif definition is unverified. Do not let a uOR rebuild drift past that fork unnoticed.

### CLDN6 — recommend no-go on scaffolding

Separately settled: the epitope is 11% conserved, the interface is a one-residue pharmacophore, and
the apparent light-chain contacts are an artifact of holding the Fab in its CLDN18.2 pose. Good
evidence for *why* 9V32 is CLDN18.2-specific; a poor foundation for a binder. Details below.

## Results — the original 55-variant grid

> **Read the banner above before this section.** "Closed" and "passed validation" both turned out
> to mean less than they appear: the apj rings close with correct bond geometry while passing
> *through themselves*, and validation never checked for it. Every pass rate below is a pass rate
> against filters now known to be incomplete.

Every variant closed 50/50. **2750 structures, 1205 passed validation.** Numbers from
`cyclize/<target>/analysis_output/summary.csv`, regenerated 2026-10-29 after the disulfide routes
were rerun under the `rm_lower` fix — so the `ssapp`/`ssmut` rows differ slightly from earlier
versions of this file (apj `ssapp` was 232, uOR `ssapp` was 197; see Open questions).

A separate 126-variant i+1 sweep lives in `runs/20261029_designs_apj_i1.VOID/` and `runs/20261029_designs_uor_i1.VOID/` and is reported below.

| target | route   | variants | closed | passed | rate |
| ------ | ------- | -------- | ------ | ------ | ---- |
| apj    | `amide` | 15       | 750    | 403    | 54%  |
| apj    | `ssapp` | 12       | 600    | 240    | 40%  |
| uor    | `amide` | 15       | 750    | 318    | 42%  |
| uor    | `ssapp` | 12       | 600    | 194    | 32%  |
| uor    | `ssmut` | 1        | 50     | 50     | 100% |

**Closure is not the discriminator — every variant closed 50/50.** The scaffold is:

| scaffold | apj      | uor      |
| -------- | -------- | -------- |
| short    | **91%**  | **71%**  |
| medium   | 22%      | 27%      |
| long     | 30%      | 19%      |

The shortest motif wins on both targets by a factor of 3, the **opposite** of what hotspot coverage
predicts: short keeps only 60-67% of the alanine-scan signal but is far and away the most buildable.

**Two later results cut against reading much into this table, and both are below.** Pass rate
largely measures how collapsed a variant's conformational ensemble is, not how good it is — the 1205
passers are only **120** distinct backbones. And on apj the interface score reorders the winners
outright: `short__amide__DALA-GLY` tops this table at 50/50 but scores only **-13.7** REU, against
**-25.2** for `short__amide__DPRO-GLY`.

Best per target **by pass count**, which is the weakest of the three rankings now available:

- **apj**: `short__amide__ASN-GLY`, `short__amide__DALA-GLY`, `short__amide__DPRO-GLY` -- all 50/50,
  best motif RMSD **0.09 A**. Four of the five turn seeds pass at 100% on short.
- **uor**: `short__ssmut__CYS-CYS` 50/50 at **0.00 A** (it reproduces the native backbone exactly, by
  construction), then `short__amide__DALA-GLY` 46/50 and `short__ssapp__DCYD-DCYD` 44/50.

`ASN-GLY` looked like the sharpest scaffold split on apj -- 50/50 on short, 4/50 on long, 2/50 on
medium. Treat that with caution: the medium and long arms rest on 2-4 structures, which clustering
showed collapse to 1-2 distinct backbones, and the i+1 sweep has since found six identities tying
`ASN-GLY` on short. The five-seed grid was too small to support the conclusion drawn from it.

### The passers are far fewer distinct conformations

Clustering every passing structure on N/CA/C backbone RMSD (`cyclize/scripts/degeneracy.py`,
plotted in `cyclize/scripts/degeneracy.png`) gives **120 distinct conformations at 1.0 A** -- apj 52
of 643 passing, uOR 68 of 562. Representatives are extracted to `cyclize/<target>/representatives/`
by `scripts/representatives.py`. (Final numbers, regenerated by job 50173650 against the post-rerun
set of 1205; the earlier 112 / apj 51 / uOR 61 came from the pre-rerun 1200.)

**The best-passing variants are the most collapsed, not the most productive.** apj
`short__amide__DALA-GLY` and `short__amide__DPRO-PRO` are 50/50 and still a single cluster at 0.25 A:
fifty trajectories, one backbone. Pooling across turn seeds is worse -- apj's 402 short structures
from nine seed/route combinations are **5** backbones, uOR's 122 medium are **2**. The pinned motif,
not the turn seed, is dictating the closure.

This reframes the "short wins 3x" result above: part of that margin is that short has essentially one
accessible basin, so every trajectory finds it and it scores 100%. More nstruct buys nothing, and the
effective sample size behind the medium/long numbers is far smaller than 50 -- `ASN-GLY`'s "sharpest
scaffold split" rests on 2-4 structures.

> **Reinterpreted 2026-10-30, and it is a sharper reading than the one above.** Given that every
> apj structure is self-intersecting, "one accessible basin" may not be a property of the target at
> all -- it may be that **the only closures GenKIC can find are self-intersecting ones, and they
> all live in one basin.** The clustering measured real degeneracy, but the explanation on offer
> here (the pinned motif dictates the closure) assumed the closures were valid structures. If the
> ring geometry is infeasible for a 2-residue turn, the collapse is a symptom of that, not of
> conformational rigidity. Settle the feasibility question before citing this section's
> interpretation again; the cluster *counts* stand either way.

### What to do next

1. **The i+1 turn sweep is complete** (2026-10-29; arrays 50164053 apj / 50164055 uor, in
   `cyclize/runs/20261029_designs_apj_i1.VOID/` and `cyclize/runs/20261029_designs_uor_i1.VOID/`). Sequence was the only axis left once sampling saturated,
   and the one position the closure chemistry frees is i+1 of the amide turn. 21 legal identities x 3
   scaffolds x 2 targets = 126 variants, all 63/63 done on both targets, **2483 passing structures**
   (apj 1403, uOR 1080). See `cyclize/README.md` for why this is enumeration rather than Rosetta
   design, and why `PHI_POS` now admits every D residue.

   **D-Ala is not special.** On apj/short, `ASN`, `ASP`, `DALA`, `DASN`, `DASP` and `DGLN` all close
   50/50 and all pass 50/50 — D-Ala's apparent win in the original five-seed sweep was an artifact of
   only five seeds being tried, not a property of D-Ala. That is the result the sweep was run to get,
   and it reopens i+1 as a position that can be chosen on chemistry rather than on buildability.
   Scaffold ordering is unchanged: apj short 850/1050 passing against long 340 and medium 213; uOR
   short 549 against medium 299 and long 232.

   **The de-duplication has now landed, and it was worse than the 5:1 the grid showed: i+1 identity
   does not change the backbone at all.** Clustering across variants of the same scaffold (job
   50173650 for `representatives`, then `degeneracy.py` over all four targets on 2026-10-29),
   apj/short is **20 i+1 identities, 850 passing structures, 2 backbones** at 1.0 A with 656 of them
   in one cluster. apj/long is 21 identities and 340 structures in **3** clusters (330 in one);
   uOR/medium is 20 identities and 299 structures in **1**; uOR/long 21 identities and 232 in **2**
   (229 in one). Only uOR/short retains any spread, at 8 clusters over 549 structures.

   So the "six identities pass 50/50" result **is** one backbone wearing six side chains, exactly as
   feared. The stronger and cleaner statement that replaces "D-Ala is not special" is that **i+1 is
   conformationally inert**: pass counts across i+1 identities carry no structural information, and
   the position should be chosen on chemistry and interface score alone. Note the i+1 sweep is
   amide-only, so part of the collapse against the grid's 6 clusters per scaffold is route
   homogeneity -- the `ssapp` route is what supplied most of the grid's diversity.

   Per-target within-variant clusters: apj_i1 1403 passing -> **91** distinct (28 singletons),
   uOR_i1 1080 -> **100** (22 singletons). Read `cyclize/logs/distill_50173650.out` and
   `cyclize/logs/degeneracy_all4.out`; `scripts/degeneracy_{variants,cross}.csv` now cover all four
   targets rather than just the grid.
2. **Score the sweep** on total `rama_prepro`, loop-only `rama_prepro`, and InterfaceAnalyzer
   `dG_separated`. The mechanics are now verified against rosetta/3.14 and written up under "Scoring
   a closed design" in `cyclize/README.md`. The headline: **reading a cyclic pose naively gives the
   wrong `rama_prepro`, silently**, and wrong at exactly the turn residues -- on
   `short__amide__ASN-GLY` the naive total is 22.8 against a true 29.4, with the error landing on two
   of the three GenKIC loop residues. `<PeptideCyclizeMover/>` fixes it for amide designs; for the
   disulfide routes the naive read is already correct and applying that mover instead *creates* a
   bogus number. Per-residue sums need `residue_energy_breakdown`, not `PerResidueEnergyMetric`
   (which splits each pair 50/50 across its two residues). Interface scoring needs a two-chain
   complex built via `validate.superimpose_on_motif`, and must repack identically across all designs
   or it ranks clash severity rather than binding.

   **The `rama_prepro` half is done** -- `cyclize/scripts/rescore.py`, route-aware, writes
   `<target>/rescore/rescore.csv` (~25 s/target over the representatives). It reproduces the reference
   measurement exactly, and the run-time-versus-clean comparison separates the routes the way the
   `ssapp` bug predicts: `ssapp` +10.61 REU mean over a tight +9.4 to +12.2 band (the phantom),
   `amide` +4.06 over a loose +0.8 to +7.7 (unexplained, probably PDB coordinate rounding through a
   steep potential, and harmless to ranking since every structure takes the identical path).
   Rescored numbers are therefore **not** comparable to `score.sc` numbers.

   **The interface half is done too** -- `cyclize/scripts/interface.py` builds the two-chain complex
   (the designs are peptide-only; chain B is never in the pose) and scores `dG_separated` and `ddg`
   with an identical sidechain repack on every design, ~3.6 s/structure. Two results:

   All four targets were regenerated by job 50173650 on 2026-10-29, so the `ssapp`/`ssmut` rows are
   no longer stale. Numbers below supersede every earlier version of this file.

   - **apj looks sane and reorders the ranking.** On the grid, best is `short__amide__DPRO-GLY` at
     **-25.2 REU** over 1429 A^2 buried, and the post-fix disulfides now take 2nd and 3rd --
     `short__ssapp__DCYD-DCYD` **-21.1** and `short__ssapp__CYD-CYD` **-19.1**, both at much better
     motif RMSD (0.21 and 0.11 A) than the amide winner's 0.65. `short__amide__ASN-GLY` is -17.9
     (was reported -21.7 pre-rerun) and `short__amide__DALA-GLY` -- the 50/50 pass-rate winner with
     the 0.09 A motif RMSD -- comes in at only **-13.7** (was -15.4). **Buildability and interface
     score disagree**, which is the first evidence that the pass-rate ranking in the table above was
     measuring the wrong thing.
   - **Across the i+1 sweep, the best interface score in the project is `apj_i1`
     `short__amide__DGLU-GLY` at -27.0 REU**, then `DASN-GLY` -25.7, `DASP-GLY` -25.1, `DGLN-GLY`
     -24.3. Since i+1 is conformationally inert (item 1), these four are the *same backbone* scored
     with four side chains -- which is exactly the regime where an interface score, rather than a
     pass count, is the right discriminator. Read them as a side-chain ranking on one scaffold.
   - **uOR numbers are unusable**, at **+368 to +1208 REU** (measured over all 68 rows of
     `uor/interface/interface.csv`; earlier versions of this line said "+370 to +413" and the
     rewrite table above said "+370 to +913" -- both understated the top of the range).
     **The clash explanation is back, and the
     retraction in `083402e` was measured against the wrong object** (corrected 2026-10-29). Both
     things are true at once:
     - the **native** `uor_complex.pdb` is clean -- 0 interchain pairs under 2.0 A, closest approach
       2.27 A, and Y102 CD1 - K238 CD really is 3.39 A apart, which is what `083402e` measured;
     - but the **built design complexes** are not. **All 68 of 68** carry a sub-2.0 A interchain
       pair, mean closest approach **1.19 A**, worst **0.77 A**, and the recurring offender is the
       transplanted motif Tyr at 1.08 A from LYS238 CD. apj, for contrast, is 26 of 55 (47%) with a
       mean of 1.80 A.

     So the **transplant creates the clash** -- it is not in the input pose and it is not global.
     `interface.py` repacks sidechains but never relieves backbone, so a clash no rotamer can escape
     lands as a large positive `dG_separated`. Measure it with the snippet under Open questions.

     **Resolved 2026-10-30 by job 50216944: the clash is fully recoverable, and the uOR designs are
     not non-binders.** A CA-restrained FastRelax (sd 0.5 A) before the identical InterfaceAnalyzer
     flips every uOR structure from strongly positive to normally negative, and clears the clash
     outright:

     | structure                        | as-is dG | relaxed dG | closest approach |
     | -------------------------------- | -------- | ---------- | ---------------- |
     | uor `long__amide__GLY-GLY`       | +369.2   | **-33.0**  | 0.77 -> 2.88 A   |
     | uor `long__ssapp__DCYD-DCYD`     | +401.1   | **-29.9**  | 1.45 -> 2.85 A   |
     | uor `medium__amide__ASN-GLY`     | +526.0   | **-31.2**  | 1.14 -> 2.45 A   |
     | uor `long__amide__ASN-GLY`       | +367.3   | **-24.1**  | 1.29 -> 2.73 A   |
     | uor `short__ssmut__CYS-CYS`      | +913.0   | **-20.8**  | 1.09 -> 2.64 A   |
     | uor `long__amide__DPRO-GLY`      | +367.6   | **-14.2**  | 1.15 -> 2.76 A   |
     | apj `short__ssapp__DCYD-DCYD`    | -19.4    | -44.5      | 2.49 -> 2.52 A   |
     | apj `short__amide__DPRO-GLY`     | -20.7    | -37.4      | 2.44 -> 2.57 A   |
     | apj `short__ssapp__CYD-CYD`      | -22.4    | -36.8      | 2.36 -> 2.51 A   |

     The as-is arm is validated: it reproduces `long__amide__DPRO-GLY__c00` at 367.635 exactly. **So
     the ~400 REU was a scoring-pipeline artifact, not the model** -- `interface.py` never relieved
     backbone, and one un-escapable clash dominated the whole number.

     Three caveats, none of which undo that conclusion but all of which bound it:

     - **The relax arm is not a neutral control.** The apj structures improve by 15-25 REU too, so
       relaxed and as-is numbers are not comparable and the whole set has to be rescored before
       anything is ranked. The relaxed ordering already differs: `short__ssapp__DCYD-DCYD` (-44.5)
       now beats `short__amide__DPRO-GLY` (-37.4), reversing the as-is result.
     - **The relief is bought by moving the peptide, and motif fidelity was not re-measured.** The
       receptor barely moves (CA RMSD 0.13-0.17 A) but the design does: 0.43-0.72 A on uOR and up to
       **1.26 A (max 2.88 A) on apj `short__amide__DPRO-GLY`**. Against original motif RMSDs of
       0.09-0.65 A, that is a shift comparable to or larger than the entire motif-fidelity budget.
       **Post-relax motif RMSD against the parent nanobody is the missing measurement** -- until it
       exists, we cannot say the relaxed poses still present the pharmacophore they were built for.
     - `dG_cross` reads 0.000 in every relax arm (the VirtualRoot changes the fold tree). Use
       `dG_separated` and `ddg`, which are consistent across both arms.

     **This also undercuts the native-pair "floor".** Relaxed uOR designs (-14 to -33) score *better*
     than the +34 to +45 floor the native-pair control reported -- so that control, run as-is, was
     itself measuring clash rather than strain. A residual uOR-vs-apj gap of roughly 10-25 REU
     survives under relax and is plausibly the real model-strain penalty, but **the floor is now
     unquantified and has to be re-measured under the relax protocol.** ~~The independent strain
     evidence is untouched: uOR `rama_prepro` still runs 33-37 against apj's 10-14.~~
     **Superseded later the same day:** that `rama_prepro` gap is the D residues being scored
     against L Ramachandran tables, not model strain — relaxing chain A takes it from 31.96 to
     9.50 without any refitting. It is not independent evidence of anything.

     *Superseded 2026-10-30, kept for the reasoning trail:* **The two findings compose rather than
     compete.** The native-pair control (uOR +34.4 / +41.7 / +45.2 by scaffold against apj's -5.7 /
     -12.9 / -19.1) stands and still says the Coot model is strained -- it sets a **floor**. What it
     explicitly did not explain was the designs landing ~330 REU below that floor, and the universal
     transplant clash is the leading candidate for exactly that residual. If it holds, uOR is
     **two** problems: a strained model setting the floor, and a transplant artifact adding the rest
     -- and only the first needs a new input structure.

     *What actually happened:* the clash half was confirmed, the floor half was not. The "two
     problems" framing survives only in weakened form -- the transplant clash is real and accounts
     for the ~330, but the floor it was supposedly stacked on top of was an artifact of the same
     as-is protocol, so its size is unknown. Re-measure before quoting +34 / +41 / +45 again.

     Caveat on the control: it was a real per-scaffold measurement but **no committed script
     reproduced it**, so it could not be re-run after an input change. ~~Rebuilding it as a
     `--native` flag on `interface.py` would make it usable as the regression check it was meant
     to be.~~ **Done 2026-10-30 — `interface.py --native` is implemented and on by default; see
     "The `interface.py` rewrite" below.** The control is now reproducible and runs under the same
     relax as everything else, so the +34 / +41 / +45 floor can finally be re-measured rather than
     quoted.
3. **~~Replace the uOR input model~~ — deprioritised 2026-10-30; fix `interface.py` instead.**
   50216944 answered the sizing question and the answer was "most of it is the pipeline": the
   ~330 REU residual clears entirely under a restrained relax, so the model buys back only the
   residual 10-25 REU gap, not the 400. **The cheap fix comes first** — ~~add a restrained-relax
   step to `interface.py`~~ **done 2026-10-30, default on** — and rescore all four targets, which
   is still outstanding and is blocked on there being valid builds to score. Replacing the model
   stays on the list (the
   `rama_prepro` strain was then believed real and independent) but is no longer blocking any
   number. **That `rama_prepro` premise did not survive either** — see item 8: the 33-37 is the
   D residues scored against L tables, which the relax resolves (31.96 -> 9.50).

   The paragraph below is the pre-50216944 reasoning, kept because the parts about *interpretability*
   still hold: uOR absolute numbers from the committed `interface.csv` remain unusable, and the
   `flexddg/uor_nb/` alanine scan that chose the uOR motifs was run on this same model.

   The native uOR
   complex scores as a non-binder and uOR's `rama_prepro` runs 33-37 against apj's 10-14, so the
   Coot-built model is genuinely strained throughout and a local repair will not fix *that* part.
   Until it is replaced, **no uOR number is interpretable in absolute terms and only within-target
   ranking has any meaning** — and that includes the `flexddg/uor_nb/` alanine scan that selected the
   uOR motifs in the first place, which was run on this same model.

   What changed on 2026-10-29 is the **size** of what a new model would buy. The strained model sets
   a floor at +34 to +45 REU; the designs sit ~330 REU below it because of a transplant clash that is
   present in 68 of 68 built complexes and absent from the input pose (see item 2 and Open questions).
   A new input structure fixes the floor, not the residual. If 50216944 shows the residual clears
   under a restrained relax, then **most of the uOR gap is a scoring-pipeline bug in `interface.py`,
   not the model**, and the cheaper fix comes first.

   *(That conditional resolved on 2026-10-30: the residual did clear, so the "most of the uOR gap is
   a scoring-pipeline bug" branch is the one that happened. Note the "+34 to +45 floor" in this
   paragraph did not survive — it was itself an as-is measurement, i.e. clash, and the relaxed
   designs score below it. See item 2.)*
4. Flex ddG remains undone and is no longer treated as a prerequisite -- the motifs come from real
   binders, so the sweep is ranked on torsion quality plus a fast interface score instead.

## Where each piece stands

**Done — flex ddG alanine scans** (`flexddg/`, see its README):

| target            | scan | notes                                                        |
| ----------------- | ---- | ------------------------------------------------------------ |
| `trop2_9pi9/`     | done | original TROP2 run, outputs keep their original names          |
| `cldn18_9v32/`    | done | committed in `655f87b`                                         |
| `apj_nb/`         | done | 10 hotspots > 1 REU, 26.2 REU total                            |
| `uor_nb/`         | **permanently caveated** | 8 hotspots > 1 REU, 13.6 REU total — **run on a model whose residues 102-107 are D-amino acids, Y102 among them. Decided 2026-10-30 NOT to re-run it** (uOR is parked behind apj), so these numbers stay unverified rather than becoming correct. Not comparable to `apj_nb`'s 10 / 26.2 |
| `cldn6_9v32fab/`  | done | 17 positions x 35 traj; finished 2026-10-30, **1 hotspot > 1 REU, 5.3 REU total** |

**`cldn6_9v32fab/` was unblocked on 2026-10-29.** The 20-decoy constrained relax (array 49878193) had
finished on 10-27 and the winning decoy had been picked on 10-28, but nothing consumed it: no scan was
ever submitted and `target.json` still pointed at the **unrelaxed** chimera. The target now reads
`../../cldn6_9v32fab_relaxed_complex.pdb` (= `relax/decoys/sd10/15`, the lowest-scoring of 20 decoys
that all cleared every sub-2.0 A pair; 56 -> 0 clashes under 2.0 A, worst contact now 2.47 A). `setup`
on the relaxed model gives **17 Fab positions** over 33 interface residues. The smoke test passed on
the relaxed input (job 50208459, `H_S99A`, one 100-trial trajectory, parsed clean), and the scan
ran as **array 50209855, 595 trajectories, 100 at a time, with analysis job 50209859 chained
behind it** (`--dependency=afterok`) — both completed 2026-10-30. Full provenance and the
shifted interface list are in `flexddg/README.md`. Note the position list is *not* the prep note's
"17 shared with CLDN18.2" set -- relaxation drops `L_S99`/`L_Y100`/`L_F102` and adds five
chimera-only light-chain contacts; do the matched comparison by filtering at analysis time.

**It finished 2026-10-30, and the chimera interface is much weaker and much more concentrated than
CLDN18.2's.** `analysis_output/alascan_summary.csv`, plots in `plots/`:

- **One hotspot above 1 REU: `L_Y38A` at 2.94 REU GAM** (3.34 talaris), `frac_pos` 1.0. Then a long
  tail -- `L_W56A` 0.88, `L_L29A` 0.86, `L_Q27A` 0.57 -- and nothing else above 0.32. Total GAM over
  all 17 positions is **5.3 REU**, against **9.7** for `cldn18_9v32/` over its 16.
- **The matched comparison is the real result.** On the 12 positions the two scans share, CLDN6 sums
  **3.9 REU** against CLDN18's **7.4**, and the loss is specific rather than uniform:

  | position  | cldn6 | cldn18 | delta     |
  | --------- | ----- | ------ | --------- |
  | `L_Y38A`  | 2.94  | 1.90   | **+1.04** |
  | `L_W56A`  | 0.88  | 0.41   | +0.47     |
  | `H_N103A` | 0.31  | 1.62   | **-1.31** |
  | `L_K36A`  | 0.00  | 1.30   | **-1.30** |
  | `H_W100A` | -0.10 | 1.06   | **-1.16** |
  | `L_Y98A`  | -0.35 | 0.33   | -0.68     |
  | `L_N34A`  | 0.09  | 0.48   | -0.39     |
  | `H_S99A`  | -0.01 | 0.37   | -0.38     |

  CLDN18's four other >1 REU hotspots all collapse on CLDN6 while `L_Y38` alone gets stronger. The
  five chimera-only contacts that relaxation added (`L_Q27`, `L_S28`, `L_L29`, `L_L30`, `L_N37`)
  recover only ~1.4 REU between them, so they do not make up the difference.
- **The epitope is the least conserved part of the protein, and that is the whole explanation**
  (worked out 2026-10-30). The Fab coordinates are *identical* between the two complexes (1588 H +
  1661 L atoms; relax moved the Fab 0.32 A CA RMSD), so every ddG difference is the antigen's doing.
  Structurally aligning the antigens gives 34% identity globally but **1 of 9 aligned epitope
  residues conserved -- 11%** (only V54 -> V55); four more CLDN18.2 epitope residues have no partner
  within 2.5 A at all. Each lost hotspot maps to a specific substitution and loses its partner
  twice, by chemistry and by distance:

  | Fab position | ddG 18.2 -> 6   | partner in CLDN18.2 | in CLDN6     | min distance       |
  | ------------ | --------------- | ------------------- | ------------ | ------------------ |
  | `L_K36`      | 1.30 -> **0.00**  | E62 salt bridge     | E -> **Q**63 | 3.70 -> **7.41 A** |
  | `H_N103`     | 1.62 -> **0.31**  | E56 H-bond          | E -> **Q**57 | 3.45 -> **6.44 A** |
  | `H_W100`     | 1.06 -> **-0.10** | F60 aromatic        | F -> **Q**61 | 4.12 -> **6.22 A** |
  | `L_Y100`     | 1.51 -> *dropped* | S57/V40/A42/T41     | unalignable  | --                 |

  Three acidic/aromatic -> Gln swaps wipe out three of five hotspots. `L_Y38` survives and *gains*
  because it picks up four contacts in CLDN6 against two in CLDN18.2.
- **The dead heavy chain is an artifact, not a finding** -- resolved, no further check needed.
  Contacts under 4.5 A go heavy 58 -> 48 but light **72 -> 172**: the chimera levers the heavy chain
  off the antigen and jams the light chain into it. The light chain's new contacts buy almost
  nothing (`L_L29` 0.86, `L_Q27` 0.57, rest ~0) -- nonspecific packing, not recognition.
- **Interpretive limit.** The chimera holds the Fab in its CLDN18.2 pose, so this measures what 9V32
  would get *if it approached CLDN6 exactly as it approaches CLDN18.2*; a real complex would re-dock.
  Strong evidence for **why** the Fab is CLDN18.2-specific and a sound lower bound on
  cross-reactivity, but **not** a prediction of a CLDN6 binding mode -- 5.3 REU is not "CLDN6
  affinity".
- Consequence for motif design: a CLDN6 binder built from this interface is **a one-residue
  pharmacophore** -- one tyrosine's worth of real signal plus a light chain pressed into a surface it
  does not read. That is a far worse starting point than APJ (10 hotspots, 26.2 REU) or even uOR
  (8, 13.6), and it should be weighed before any scaffolding effort is spent on it.

**Done — CDR3 macrocyclisation** (`cyclize/`, see its README). Six motifs, three closure routes,
55 variants, all complete; results above. The design constraint that drives everything is the hairpin
register **i + j = 209**; all six scaffolds are on-register and therefore even-length.

**Not started:**
- Flex ddG on the closed macrocycles. **Deliberately dropped as a gate** -- the motifs come from real
  binders, so the designs are ranked on torsion quality plus a fast interface score instead
  (`scripts/rescore.py`, `scripts/interface.py`). Flex ddG at ~19 CPU-hours per point remains the
  validation tool for a final shortlist, not a ranking tool.
- Whether APJ's R27 + Y33 (5.6 REU of CDR1) contact the same receptor surface as the CDR3 tip. This
  decides how much affinity a CDR3-only macrocycle can possibly retain, and is still an open question.
- `design_i2`: designing i+2 of the turn instead of taking it from the seed pair.

## Open questions and known problems

- **Hotspot coverage is 60-78%.** No CDR3-only macrocycle recovers the CDR1/CDR2 contribution --
  APJ loses R27 + Y33 (5.6 REU), uOR loses E54 + L32 (3.0 REU). APJ is the worse case. Expect the
  macrocycles to be substantially weaker binders than the parent nanobodies regardless of how
  faithfully the motif is transplanted.
- **Every built uOR design complex clashes with the receptor; the input pose does not.** All 68 of 68
  uOR complexes in `uor/interface/complexes/` have an interchain heavy-atom pair under 2.0 A (mean
  closest approach 1.19 A, worst 0.77 A) against 26 of 55 and 1.80 A for apj, while native
  `uor_complex.pdb` is clean at 2.27 A. The transplant, not the model, puts the motif Tyr 1.08 A into
  LYS238 CD. **Answered 2026-10-30 by job 50216944: recoverable.** A CA-restrained FastRelax clears
  the clash on all 6 uOR test structures (0.77-1.45 A -> 2.45-2.88 A) and flips `dG_separated` from
  +367/+913 to -14/-33, while the 3 apj controls barely move on geometry (2.36-2.49 -> 2.51-2.57 A).
  Full table and the three caveats -- the relax arm is not neutral, the peptide moves up to 1.26 A
  CA RMSD so motif fidelity needs re-measuring, and `dG_cross` is void in the relax arm -- are under
  item 2 of "What to do next". Results in `scripts/relax_iface/`, logs
  `logs/relax_iface_50216944_*.out`, protocol `scripts/relax_interface.sbatch`.

  **What remains open is not whether it is recoverable but what the relaxed poses are worth**: the
  clash relief comes from moving the design, and no post-relax motif RMSD has been computed. A pose
  that scores -33 by abandoning the transplanted motif is not a win.

  **ROOT CAUSE FOUND 2026-10-30: residues 102-107 of the uOR nanobody are D-amino acids.** Six
  consecutive residues, exactly the CDR3 tip, exactly the transplanted motif. Verified by the
  improper dihedral N-CA-C-CB: 102-107 run -50 to -92 deg against +57.6 +- 1.3 for every other
  residue in the chain, with controls at 0 inverted for the uOR receptor (277), the apj nanobody
  (107) and experimental 9v32 (545, which fixes the sign convention). Bond lengths are normal, so
  it is a mirror-imaged backbone -- a local Coot artifact; the source filename contains "flip"
  twice and `prep/nanobody_gpcr_prep.md` never checked chirality. All three uOR scaffolds inherit
  all six; apj scaffolds have none.

  Rosetta builds the designs correctly as **L** and CA-superimposes them onto **D** targets, so the
  backbone matches (dCA 0.14-0.57 A) while CB lands on the opposite side (**dCB 2.02-2.68 A**),
  driving the Tyr to 1.01 A of LYS238:NZ. The clincher is residue 106 -- the one motif residue the
  build left as D -- whose CB moves **0.24 A** where the five rebuilt as L move 2.0-2.7. Nothing but
  a chirality mismatch produces that pattern.

  **This supersedes two earlier diagnoses on this page, both now struck:** the "global strain"
  reading of `rama_prepro` 33-37 (it is D residues scored against L tables) and the "sidechain
  rotamer / never optimised against the receptor" reading (the designs are right; the target is
  wrong). No packer setting and no relax can fix mirror-imaged target coordinates. Full evidence in
  `cyclize/README.md` under "Actual root cause: uOR residues 102-107 are D-amino acids".

- **~~`validate`'s 2.2 A clash filter cannot see motif clashes, by construction.~~ FIXED
  2026-10-30 in `c369694`** — kept because it explains how 68 of 68 uOR complexes passed. The
  receptor-clash test no longer exempts the motif; motif residues get a slacker `motif_clash`
  threshold (2.2 A) instead of being skipped. What follows is the original diagnosis.

  `min_receptor_distance` was called with `skip_nums={motif residues}`
  (`cyclize/cyclize/validate.py:189`, now also called over the motif at 232/236), so the filter
  only ever measured residues the design *added*. The skip was deliberate and its stated
  rationale was sound -- without it, native contacts like Y102 are flagged as clashes and all 50
  structures fail -- but it assumed the motif keeps its native sidechain geometry, which is exactly
  what breaks above. **That is why all 68 uOR complexes passed validation carrying a 1.08 A motif
  clash.** Compounding it, `superimpose_on_motif` fits on **CA only**
  (`cyclize/cyclize/validate.py:170`), so nothing constrains the sidechains of a transplant whose
  whole purpose is reproducing sidechain contacts. **That half is still true** — the CA-only fit
  was not changed, and it is why `interface.py` now reports `motif_rmsd_relaxed` separately.

  ```bash
  cd /scratch/users/bvbell/xlink/cyclize   # count complexes with a sub-2.0 A interchain pair
  python3 - <<'PY'
  import glob; import numpy as np
  for t in ('uor','apj'):
      bad=tot=0
      for f in glob.glob(t+'/interface/complexes/*.pdb'):
          P=[];R=[]
          for l in open(f):
              if l.startswith(('ATOM','HETATM')) and l[76:78].strip()!='H':
                  (P if l[21]=='P' else R).append([float(l[30+8*i:38+8*i]) for i in range(3)])
          if not P or not R: continue
          d=np.linalg.norm(np.array(P)[:,None]-np.array(R)[None],axis=-1); tot+=1; bad+=d.min()<2.0
      print(t, bad, '/', tot)
  PY
  ```

- **`total_score` varies by ~5000 REU across the interface set, which undermines the ranking.** In
  `apj_i1/interface/interface.csv` the scored complexes run from -175 REU (`medium__amide__DTHR-GLY`)
  to +4904 (`short__amide__HIS-GLY`), and several designs in the dG top-6 sit above +3200 --
  including the headline `short__amide__DGLU-GLY` at +3364. This is exactly the failure mode
  `interface.py` was written to avoid ("must repack identically across all designs or it ranks clash
  severity rather than binding"), so the condition needs checking before the dG ordering is trusted
  as more than a coarse sort. A sanity filter on `total_score` before ranking is the obvious guard.

  **Checked 2026-10-30, and the worry is half wrong: `corr(dG_separated, total_score) = -0.04`
  across all 142 apj structures.** The strain is *not* driving the dG ordering, so the ranking is
  not corrupted in the way this entry assumed and a `total_score` filter is not the right guard.
  But a 16-residue peptide carrying +3300 REU is still not a physical pose, and **the strain is
  unsourced**: it is not interchain clash (the top designs sit at a 2.44 A gap) and it is not
  scaffold-specific (median `total_score` by scaffold/route runs 997-1533 across all six
  combinations while individual structures span -175 to +5375). The one systematic signal is that
  `ssapp` is consistently lower-strain than `amide` at every scaffold length. **This needs its own
  diagnosis before any amide design is preferred over a disulfide one.**

  The guard that *does* work is filtering on geometry rather than energy -- see the apj triage
  entry below.

- **apj triage (2026-10-30): filter on geometry, and the winner changes.** apj is free of the uOR
  chirality problem (0 inverted in the complex, in all three scaffolds, and in the built designs),
  so these numbers measure something real -- but half the set is junk. Of 142 scored structures
  (excluding the known-bad `long__amide__DALA-GLY__c01`), only **65 score `dG_separated` < 0** and
  **77 carry a sub-2.0 A interchain pair**. Binned by closest approach:

  | closest approach | n  | mean dG | dG < 0    |
  | ---------------- | -- | ------- | --------- |
  | 0 - 1.5 A        | 54 | +72.2   | 21/54     |
  | **1.5 - 2.0 A**  | 23 | +135.2  | **0/23**  |
  | 2.0 - 2.5 A      | 65 | +14.0   | 44/65     |

  **Nothing in the 1.5-2.0 A band scores as a binder -- not one of 23.**

  The raw dG top-6 is one backbone wearing six side chains: `short__amide__` DGLU/DASN/DPRO/DASP/
  DGLN/HIS-GLY at dG -27.0 to -24.0, all at **identical gap 2.44 A and motif RMSD 0.64-0.66**, each
  carrying ~3300 REU of unsourced strain. That is exactly what "i+1 is conformationally inert"
  predicts; read it as a side-chain ranking on one pose, not six results.

  Filtering on **gap >= 2.0 A and motif_rmsd <= 0.3** leaves 36 structures and removes both failure
  modes at once. Within that set the ranking is:

  | design                            | dG    | total_score | motif RMSD | gap    |
  | --------------------------------- | ----- | ----------- | ---------- | ------ |
  | apj `short__ssapp__DCYD-DCYD`     | -21.1 | 780         | **0.21**   | 2.49 A |
  | apj `short__ssapp__CYD-CYD`       | -19.1 | 1098        | **0.11**   | 2.36 A |
  | apj_i1 `medium__amide__DTYR-GLY`  | -18.6 | 140         | **0.08**   | 2.33 A |
  | apj `short__amide__GLY-GLY`       | -17.7 | 197         | 0.10       | 2.42 A |
  | apj_i1 `medium__amide__DGLN-GLY`  | -15.0 | **-152**    | 0.05       | 2.42 A |

  ~~`short__ssapp__DCYD-DCYD` is the most defensible design in the project.~~ **Withdrawn hours
  later the same day — see the next entry. No design in the apj set is defensible.**

- **The apj macrocycles self-intersect — ~56% of them.** Found and verified 2026-10-30; this
  supersedes the triage entry above and withdraws its recommendation. *(Originally written as
  "all 143 of them" on a >=3.4 A cutoff that ignored atom type. Corrected: 80 of 143 genuinely
  clash below 2.5 A; 56 more have their closest contact at 2.5-3.0 A between N/O, which is a
  hydrogen bond. The closure defects below are what make it 0 of 311, not this.)*

  The ring *closes* correctly -- every peptide bond in `short__amide__DPRO-GLY` is 1.31-1.34 A --
  but the chain passes through itself:

  ```
  CA8  - CA10         1.87 A     (two non-adjacent alpha carbons)
  CA7  - CA10         2.40 A
  CA1  - CA9          2.84 A
  7:C  - 10:N         0.64 A     worst non-adjacent heavy-atom pair
  ```

  **GenKIC found a valid closure that is not a valid structure.** Across all 143 apj structures the
  worst non-adjacent intra-peptide contact has median **2.43 A**, p25 **1.39 A**, minimum
  **0.38 A**, and the largest is **2.99 A**. Read that last figure with the atom-type caveat
  above: a 2.5-3.0 A N...O pair is a hydrogen bond, so the honest count of genuine
  self-intersection is **80 of 143** below 2.5 A, not all of them.

  **It is in the builds, not the scoring.** The original
  `apj/output/short__amide__DPRO-GLY/short_0001.pdb` carries the identical defect (0.64 A, CA8-CA10
  1.87 A) and its build-time `score.sc` reads `total_score` 3358.7 with **`fa_rep` 3278.8**.
  `FastRelax` never relieved it because the motif is pinned and the ring cannot open.

  **This also sources the ~3300 REU strain flagged as unexplained in the entry above: it is
  intra-peptide `fa_rep`.** That question is now closed.

  **Why it inverted the ranking.** `dG_separated` is complex minus separated chains, so
  intra-peptide energy appears in both terms and **cancels exactly**. A self-intersecting peptide
  therefore pays *no* dG penalty, while its collapsed mass buries more surface and gains `fa_atr`.
  The metric actively rewards the defect:

  | worst intra contact | n  | median `total_score` | median dG |
  | ------------------- | -- | -------------------- | --------- |
  | < 1.5 A (severe)    | 39 | 2016                 | **-8.3**  |
  | 1.5 - 2.5 A         | 40 | 1191                 | +9.1      |
  | 2.5 - 3.0 A         | 64 | 1017                 | +9.4      |

  `corr(intra, total_score) = -0.61`. Every one of the top 7 by dG is among the worst offenders --
  `long__amide__DALA-GLY` at 0.38 A, then the six `short__amide__*-GLY` at 0.60-0.69 A.

  **The disulfides are better but not clean, and the earlier recommendation is withdrawn.**
  `short__ssapp__DCYD-DCYD` runs 1.72-1.93 A across its three copies. One check worth recording,
  since a naive scan would get this wrong: for `ssapp` the Cys pair is non-adjacent in sequence, so
  the S-S bond itself can look like a clash -- it does not here. SG-SG is a legitimate 2.37-2.52 A,
  and the offending contacts are backbone overlaps (`2:O - 10:CB` 1.93 A, `2:O - 10:C` 1.72 A,
  `8:O - 10:O` 1.98 A). Severely strained rather than topologically threaded like the amide
  winners, but not acceptable either.

  **Root cause: ~~`validate.py` never checks the peptide against itself.~~ FIXED 2026-10-30 in
  `c369694`** — the `intra` gate now does exactly that (3.0 A, 2.6 A for N/O pairs). As it stood,
  it gated on motif RMSD, seed phi, and design-versus-*receptor* distance
  (`min_receptor_distance`) only, so self-intersecting closures passed validation, entered the
  representatives, and won the ranking. Together with the motif-skipping clash filter noted
  above — also fixed — that was **two** blind spots in the same function, and neither failure was
  visible to any existing filter.

- **One interface row is certainly junk: `apj_i1 long__amide__DALA-GLY__c01`.** It reports
  `dG_separated` **-100.4** with `ddg` **+69.8** -- inconsistent signs -- at `total_score` +4489 and
  `dG_dSASA_norm` -5.2, against -1.8 or shallower for every other design. Its sibling `__c00` scores
  a normal -2.8. It is the only design in the set below -30 REU and should be excluded, not treated
  as the best binder in the project.

- **Every `ssapp` run carries a ~10 REU phantom energy on residue 1.** `build.xml` strips
  `LOWER_TERMINUS_VARIANT` from residue 1 for all routes, but `ssapp` closes through S-S and never
  bonds anything to that N, so Rosetta scores its rama at phi = 0 -- a forbidden region. The artifact
  was present during `FastRelax` in all 600 apj + 600 uOR `ssapp` structures. **Fixed 2026-10-29** --
  the two movers are now guarded on the closure chemistry (`build.py`, emitted only when the ring
  closes through a peptide bond), and all 25 disulfide variants were **resubmitted** the same day
  (arrays 50171634 apj / 50171636 uor). The pre-fix runs are kept in `<target>/output_prebug/` so
  the effect can be measured rather than assumed: `scripts/compare_prebug.py` compares psi(1), the
  S-S distance and the yields across the fix. `scripts/rescore.py` reads PDBs as-is and never
  reproduced the artifact, so the rescored numbers were already clean.

  **The reruns barely moved the yields**: apj `ssapp` 232 -> **240** passed of 600 closed, uOR
  `ssapp` 197 -> **194**, uOR `ssmut` 50 -> **50**. So the validation filters (motif RMSD, seed phi,
  clash) are insensitive to the artifact. That does not settle the geometry question -- those
  filters are coarse, and a turn can shift well within them. Seeding makes this **partly** paired and
  partly not (`run_task` seeds from position in the task file): the eight uOR `long`/`medium` ssapp
  variants happen to reuse their seeds and so are an exact paired comparison, while the five
  remaining uOR variants and all twelve apj variants were reseeded and are two independent samples,
  where a +-8/600 difference is within sampling noise. Which is which, and why, is the seed-collision
  entry below. Distribution-level comparison via `compare_prebug.py` is valid throughout.

  **Measured 2026-10-29 (job 50173650, `compare_prebug.py`): the bug moved scores, not geometry.**
  psi(1) shifts by **+3.18 deg** on apj (-8.64 -> -5.47, against a within-variant spread of ~100 deg)
  and **-3.48 deg** on uOR; the S-S distance shifts by **+0.01 A** on apj and **-0.00 A** on uOR.
  Both are far inside the sampling noise, so the earlier inference that relax had optimised psi(1)
  against a bogus phi is **not supported**. The rescored numbers were already clean and the
  structures are usable as built.

- **The pre-versus-post disulfide comparison is seed-confounded, and it is confounded the *opposite*
  way from what was first recorded.** Explained in full 2026-10-29. Eight uOR variants (all four
  `long__ssapp__*`, all four `medium__ssapp__*`) are **50/50 byte-identical** to their pre-fix
  structures; `short__ssmut__CYS-CYS` is 28/50; the four `short__ssapp__*` and all twelve apj
  variants are fully new.

  They are **not** copies -- the files have distinct inodes, `links=1`, and fresh 13:23-13:26 mtimes,
  so Rosetta re-ran and wrote them. The cause is the seeding rule in `cyclize/cyclize/slurm.py:143`
  (`run_task`): the seed is the variant's **position in the task file**
  (`seed = first + i + 1` -> `-constant_seed -jran $((1000 + seed))` in `runner.py`), deliberately so
  that each variant keeps a distinct RNG stream however the file is chunked. The consequence not
  anticipated is that **the same position in a later submission reuses the same seed.**

  - uOR's retry file `tasks/20261029-113412.txt` and its fix-rerun file `tasks/20261029-131905.txt`
    open with the identical eight entries (`long__ssapp__*` x4 then `medium__ssapp__*` x4), so those
    eight drew identical seeds. From position 9 the files diverge (`short__ssapp__CYD-DCYD` vs
    `short__ssapp__CYD-CYD`), so every `short` variant was reseeded.
  - apj never collided: its retry file `tasks/20261029-113409.txt` **omits `long__ssapp__CYD-CYD`**,
    which shifts every later variant by one position against `tasks/20261029-131902.txt`.

  **So the eight identical variants are the only clean test of the fix, not the broken ones.** With
  the seed held constant and only the protocol differing, output was bit-identical --
  `ModifyVariantType` is deterministic and consumes no RNG, so the phantom rama on residue 1
  demonstrably never changed the sampling. That independently confirms `compare_prebug`'s "scores,
  not geometry" result, on a controlled comparison rather than two independent samples.

  Conversely, **apj's pre/post comparison is the confounded one**: every apj variant was reseeded, so
  its differences are reseeding noise and carry no information about the fix. The earlier note that
  "apj's comparison stands" had it backwards. `short__ssmut__CYS-CYS` at 28/50 was also reseeded, but
  `ssmut` is near-deterministic (psi(1) 136.79 +/- 0.00), so most structures converge regardless.

  Practical consequence: **nothing here invalidates the structures or the yields.** The only wrong
  claim was calling "uOR ssapp 197 -> 194" an independent post-fix validation; it is 8 bit-identical
  variants plus 5 reseeded ones. If a genuine paired comparison is ever wanted, pin the seed
  explicitly instead of relying on task-file position.

  ```bash
  cd /scratch/users/bvbell/xlink/cyclize   # the collision, in one line
  diff <(tr ' ' '\n' < uor/tasks/20261029-113412.txt | head -8) \
       <(tr ' ' '\n' < uor/tasks/20261029-131905.txt | head -8) && echo "same 8 positions -> same seeds"
  ```
- **`ssmut` gives a strained disulfide** (1.70 A measured vs 2.05 ideal) because the motif is pinned.
  Only uOR/short qualifies for that route at all. ~~`ssapp`, which builds its Cys on free backbone,
  reaches 2.04-2.43 A instead -- so the strain really is the pinning, not the chemistry.~~

  **Superseded 2026-10-30: `ssapp` is not the clean comparator this made it out to be.** Measured
  across the archived set its S-S runs a **median 2.28 A** against the 2.05 ideal and as high as
  **5.82 A**, which is not a bond at all, with |chi3| outside the 60-120 deg gauche window in
  **43 of 74**. The "2.04-2.43 A" range came from a handful of structures. So pinning is not
  established as the cause, because the unpinned route is independently broken -- which is why
  the geometry test runs **both** closure chemistries rather than treating disulfide as the
  working control.
- **Seed handedness costs real yield.** D-Pro cannot be a GenKIC pivot and keep its chirality, and
  moving the pivot off it stops closure entirely, so wrong-handed solutions are filtered after the fact
  rather than prevented. Measured across both targets, amide passes 42-54% of closed structures.
- **uOR inputs are a Coot-built model**, APJ is an AlphaFold3 model carrying the 5VBL construct's five
  mutations including W261K at the W6.48 toggle. Neither receptor has a ligand modelled. Details in
  `prep/nanobody_gpcr_prep.md`.

## Resuming from a fresh session

**Read in this order: the banner at the top of this file, then `cyclize/ARCHIVE.md`, then "The
2026-10-30 rebuild" above.** The short version: every cyclize design built before 2026-10-30 is
chemically invalid and archived, both GPCR targets are being rebuilt, and no pre-10-30 cyclize
number should be quoted. The flex ddG scans are unaffected except `uor_nb`, which is caveated
permanently rather than re-run.

`inputs/` and `output/` are gitignored but `inputs/` is regenerable with `cyclize setup <target>`
(deterministic).

```bash
cd cyclize && python3 tests/test_cyclize.py        # ~2 s, no Rosetta; includes the geometry gates
sacct -j 50326999,50319161,50395153 \
      --format=JobID,JobName%14,State,Elapsed      # the rebuild chain, all done
```

**`State=COMPLETED` on a `geom_test` task does not mean it built anything** — 50321818 exited 0 from
24 crashed tasks. Always confirm with the logs:

```bash
grep -h "structures produced\|valid" cyclize/logs/geom_test_50395153_*.out
```

**And a `valid` count from those logs is not the production verdict** — it omits the clash gate
and checks no motif RMSD, receptor clash, handedness or chirality. 4 of 600 pass production.
See the top banner before quoting any yield number from this project.

### State as of 2026-11-01

| piece | state |
| --- | --- |
| pre-10-30 design set | **invalid**, archived to OAK, see `cyclize/ARCHIVE.md` |
| `validate.py` geometry gates | **done** — 5 gates, reject 314/314 archived, 21 tests |
| `omega_trans` GenKIC fix | **done and now measured** — amide cis 0/600, omega 95% clean |
| anchor-junction `SetTorsion` fix | **done and measured**; also fixed apj/medium building nothing |
| rebuild chain | relax `50326999` **done** -> re-excise `50319161` **done** -> geometry test `50395153` **done, read out** (`50321818` and `50344068` superseded) |
| relaxed inputs | **written but uOR is not repaired** — `uOR_scaffolds_relaxed/*` still carry D-PHE106 |
| `loop7` arm | **dropped** — ties `omega` on apj, much worse on uor |
| disulfide routes | **still broken** — `ssapp` 5%, `ssmut` 0%, undiagnosed |
| `flexddg/uor_nb` | **will not be re-run** (decision 2026-10-30); its hotspots stay unverified |
| `interface.py` scoring fixes | **done** — relax, `--native`, `-ex1 -ex2`, `motif_rmsd_relaxed`. **Still nothing rescored** |
| ddG on valid builds | **not started** — the gap that matters |
| production rebuild | **unblocked on geometry, blocked on motif fidelity** — 68% of builds drift past 1.0 A |

### Standing decisions (do not re-litigate without reason)

1. **Design against the relaxed structures.** The relax performs the L conversion Rosetta was
   already doing silently and puts the motif source and alignment target in one pose. Accepted
   cost: the uOR motif conformation is Rosetta's, not experimental.

   **Amended 2026-11-01: for uOR this decision does not deliver what it promised.** The relax
   converted 5 of the 6 D residues and left **PHE106**, which is still D in
   `uOR_scaffolds_relaxed/{short,medium}.pdb` and `uor_complex_relaxed.pdb` and reaches 98% of uOR
   designs. The decision stands for apj, whose relaxed scaffolds are clean. For uOR, "design
   against the relaxed structure" is **not** a chirality repair and must stop being treated as
   one — a uOR rebuild needs PHE106 fixed explicitly first.
2. **No cis peptide bonds at all** — not merely no non-proline cis. Both input nanobodies are 100%
   trans, so nothing native is forbidden. Enforced by `validate.py` and by `omega_trans`.
3. **Never rank on `dG_separated` alone.** It cancels intra-peptide energy, so it rewards
   self-intersection — that is how the worst structures came to top the old ranking. Gate on
   `validate`'s geometry, then `motif_rmsd_relaxed`, and read `dG_vs_native` rather than raw dG.
4. **`cldn6_9v32fab` is a recommended no-go** for scaffolding: one-residue pharmacophore on an
   11%-conserved epitope.
5. **Do not re-run the `uor_nb` alanine scan.** uOR is parked behind apj, so re-establishing its
   motivation is work for something unscheduled. Accepted cost: the uOR motif definition rests on
   a scan of inverted stereocentres, permanently, and uOR hotspot numbers are not comparable to
   apj's. Revisit only if uOR becomes a lead target.
6. **Score the interface with the relax on.** Relaxed and as-is numbers are not comparable, so
   the whole set is rescored at once or not at all.

### How to read out the geometry test

```bash
cd /scratch/users/bvbell/xlink/cyclize
column -s, -t runs/20261030_geomtest_50395153/*/result.csv | less -S     # per-structure
# or, the number that decides everything:
python3 - <<'EOF'
import csv, glob, collections
c = collections.Counter()
for f in glob.glob('runs/20261030_geomtest_50395153/*/result.csv'):
    for r in csv.DictReader(open(f)):
        c[(r['arm'], r['route'], r['valid'])] += 1
for (arm, route, v), n in sorted(c.items()):
    print(arm, route, 'valid' if v == '1' else 'invalid', n)
EOF
```

**This read out on 2026-11-01 — see the top banner. `base` came in at ~0, `omega` at 54-78%, so
`omega` is the fix and `loop7` is dropped.** Two cautions if you re-run this snippet: the `valid`
column it counts **omits the intra-peptide clash gate** (defect A in the top banner), so it reads
loose by roughly a factor of two; and `valid` is *not* the production gate — it checks neither
motif RMSD, receptor clash, seed handedness nor chirality. For the real verdict run
`validate.check` against the relaxed scaffold and the relaxed complex's chain B, which is what
produced the 4-of-600 figure.

The caution this section always carried turned out to be the live one: **motif RMSD did not hold.**
68% of apj builds drift past 1.0 A. Closure yield per attempt was fine — every task produced its
full nstruct — so `closure_attempts` does not need raising.

**Picking up where 2026-11-01 left off**, in priority order. Nothing is running. The whole rebuild
chain is done and read out; the geometry question is settled and the open problems moved.

0. **~~Decide what to do about motif drift.~~ CLOSED 2026-11-06 by `4904e47`: there was no drift.**
   The 68%/59% figures were `pick_release` handing cold terminal motif residues to the GenKIC loop
   on purpose, measured against a whole-motif fit. Over the **pinned** residues drift is RMSD 0.00,
   max 0.00, in every target, route and arm. Nothing to diagnose; the gate was penalising the
   protocol for working as designed. *(Re-closed 2026-11-10: the same mistake had been reintroduced
   in `interface.in_place_motif_rmsd` and in production `build_complex`, where it made an unmoved
   structure read 0.004 -> 6.313. Both now take the pinned subset. If a drift number ever looks
   large again, recompute the as-is value with the same function before believing it.)*
1. **~~Read out the geometry test.~~ DONE 2026-11-01 — see the top banner.** Array 50395153,
   24/24, 3750 structures. `base` ~0, `omega` 54-78%, `loop7` dropped. Cis bonds eliminated
   entirely; the amide closure protocol works. Two defects fell out of the readout and are **not
   fixed in code**: `run_geometry_test.py`'s `valid` column omits the documented intra-peptide
   clash gate, and `uOR_scaffolds_relaxed/*` still carry D-PHE106.
2. **~~Score ddG on the structures that pass the geometry gates.~~ SUBMITTED 2026-11-10, array
   51808648** — `cyclize/runs/20261110_relaxscore_ssapp_51808648.FINAL.py` + `relax_rescore.sbatch`, 431 structures x 2
   restraint arms, 52 chunks. Selection is by placement-independent gates only and deliberately
   ignores the motif-receptor clash gate, since that gate is the relax-recoverable artifact from
   50216944 and judging it is the point of the run; gating on it first leaves a sample of 1. Two
   things still true of the readout: relaxed and as-is numbers are not comparable, so this rescores
   everything at once; and it runs minutes per structure, hence the array. **Outstanding: nothing
   until it lands.** Collect with `--collect`, then read `post_*` before any dG — see the top banner.

   *(Two items formerly in this slot are closed. "Repair uOR 102-107 to L chirality" is superseded
   by the decision to design against the relaxed structures — the relax performs the L conversion
   and makes the motif source and alignment target consistent. "Re-run the `flexddg/uor_nb/`
   alanine scan" is dropped by the 2026-10-30 decision not to re-run it; uOR's motif definition
   stays permanently caveated. Settling the hand against the J126 density is still worthwhile for
   the structural record but is off the critical path.)*
3. **~~Fix the blind spots in `cyclize/validate.py`~~ — DONE 2026-10-30 (`c369694`).** Five gates
   added: no cis peptide bonds **at all**, omega within 30 deg of planar, route-aware closure
   (amide `O...N` 2.05-2.45 A; disulfide S-S 1.90-2.20 A with |chi3| 60-120 deg), intra-peptide
   clash (3.0 A, 2.6 A for N/O pairs), and chirality. The receptor-clash test no longer exempts
   the motif — it gets a slacker 2.2 A threshold instead. **Regression: the gates reject 314 of
   314 archived complexes with zero false passes** (cis 311, intra 288, omega 270, closure_O 143,
   ss_dist 48, ss_chi3 14), and 21 test assertions cover them. Full table in `cyclize/README.md`
   under `validate`.

   Still outstanding from this item: **add the chirality check to the prep pipeline too**
   (`prep/nanobody_gpcr_prep.md` verified occupancies, altlocs, missing atoms and bond lengths but
   never chirality — which is how the uOR D residues reached an alanine scan and two sweeps).
4. **~~Find out whether GenKIC can close these rings physically.~~ ANSWERED 2026-11-01: yes, it
   can.** The worry was that a 2-residue turn is too short to span the hairpin gap, which would
   have forced a revisit of the `i+j=209` register itself. It does not: with the junction pinned
   and `omega_trans` on, 54-78% of amide builds close to chemically valid geometry, with zero cis
   bonds and `fa_rep` down from ~3300 to ~10. **The register is not the problem and does not need
   revisiting.** The 2-residue closure is feasible; what fails now is motif fidelity (item 0),
   which is a different question entirely.
5. **~~The `interface.py` scoring fixes~~ — DONE 2026-10-30.** Restrained relax, `--native`
   (reporting `dG_vs_native` = design − native), `-ex1 -ex2`, and the post-relax motif
   measurement that was missing. Full description under "The `interface.py` rewrite"; *running*
   it is item 2, and it is pointless against bad builds, which is why it sits behind item 1.

   ~~Still outstanding from this item: **a motif-sidechain-restrained relax arm.**~~ Partly done:
   the `tight` arm (motif CA at 0.1 Å, everything else at `RELAX_SD`) is one of the two arms running
   in array 51808648, which is the experiment this paragraph asked for. It restrains motif **CA**,
   not sidechains; if the readout shows designs buying dG through sidechain motion with the backbone
   pinned, sidechain restraints are still the next step.

   **What CA-only restraints demonstrably do let through is ring damage**, which this paragraph did
   not anticipate: omega and the closure geometry are unrestrained, and on the amide/`loop7` smoke
   pair the relax drove `omega_max_dev` 15.03 → 38.43/77.43 and a closure carbonyl 2.240 → 1.593.
   The `post_*` columns now report it. Restraining omega through the relax is the open fix, and the
   choice of how should come from 51808648's 862 structures rather than from 2 — the ssapp/`omega`
   validation chunk was essentially undamaged (16.48/19.72), so this is not uniform.
6. **`cldn6_9v32fab` needs a go/no-go decision, and the evidence now points at no-go.** Resolved
   2026-10-30: the interface is a one-residue pharmacophore because the epitope is only 11% conserved
   (see the scan section above), and the dead heavy chain is an artifact of the chimera holding the
   Fab in its CLDN18.2 pose. Nothing further to check -- the question is whether to spend scaffolding
   effort on one tyrosine, and the honest answer is that APJ and uOR are far better starting points.
7. **Make `run_task` seed explicitly instead of by task-file position** (`cyclize/cyclize/slurm.py:143`).
   The 8 bit-identical uOR variants are explained -- a seed collision between two submissions whose
   task files share their first eight entries, see Open questions -- so this is no longer a mystery,
   just a latent trap: any future resubmission that happens to preserve ordering silently reruns the
   identical trajectory and looks like a confirmation. Recording the seed per variant in
   `tasks/submissions.tsv` would make pre/post comparisons paired on purpose rather than by accident.
8. **~~Replace the uOR input model.~~ Closed 2026-10-30 by the decision to design against the
   relaxed structures.** The relaxed model *is* the working input now. For the record, the two
   earlier reasons for replacing it have both dissolved: 50216944 showed the transplant clash, not
   the model, accounted for ~330 of the ~400 REU; and the `rama_prepro` strain of 33-37 was the
   D residues scored against L tables, which the relax resolves (31.96 -> 9.50 on chain A).
   ~~What remains is not a modelling task but a measurement one — re-run the `uor_nb` scan.~~
   **Also closed, by the decision not to re-run that scan** (standing decision 5). So nothing
   remains under this item at all: the uOR motif definition is simply accepted as unverified.
   The optional density work noted below is the only thing still open here, and it is off the
   critical path.
9. `design_i2`, and the APJ CDR1/CDR3 surface question, both still open and both unstarted.
10. **Fix `run_geometry_test.py`'s `valid` column to apply the intra-peptide clash gate** it
    already computes and its sbatch header already documents (`run_geometry_test.py:247-252`).
    Small change, but until it lands every yield figure the script prints reads loose by roughly
    a factor of two, and the two files disagree with each other in writing.
11. **Repair D-PHE106 in the uOR relaxed inputs before any uOR rebuild.** The relax fixed 5 of 6
    and this one survived; it is in `uOR_scaffolds_relaxed/{short,medium}.pdb` and
    `uor_complex_relaxed.pdb`, and it reaches 98% of uOR designs. uOR is parked behind apj anyway
    (standing decision), so this is not urgent — but it must be done before, not after, and
    "we relaxed it" does not count as having done it.
12. **~~Diagnose or drop the disulfide routes.~~ Mostly closed 2026-11-06 (`520dbef`): `ssapp` is
    not broken, the gate was.** The 5% figure came from walking a last-to-first peptide bond that a
    disulfide-closed ring does not have. Scored as disulfides, S-S median is 2.05-2.06 Å, and
    **`ssapp` is now the largest contributor to the relax run — 315 of the 431 selected structures.**
    The pre-submit validation chunk (apj/medium/ssapp/`omega`) relaxed to S-S 2.034/2.21 Å with
    `dG_separated` −43.5/−42.8, the best numbers this project has produced. Do not drop this route.

    **`ssmut` is still 0 and is the one real casualty**, blocked by `ForceDisulfides` compressing
    S-S to 1.56 Å; it contributes nothing to 51808648. Swapping in `Disulfidize` is the recommended
    next change and is **not done**. Still true and still worth fixing: `ssmut` appends nothing, so
    its three geometry-test arms are the same run three times, wasting 100 of its 150 structures.

Do **not** re-run the i+1 sweep or add nstruct to it: item 1 under "What to do next" shows the
sampling is saturated and i+1 is conformationally inert, so more of either buys nothing.

## Repo hygiene

Everything is in `$SCRATCH`, purged at 90 days of no modification, so the git remote
(`git@github.com:bvbell/Xlink.git`) is the durable copy.

Committed: the `cyclize` package and both target configs, the scaffolds, both complex PDBs, and the
`apj_nb`/`uor_nb` alascan summaries and plots. The ~6 GB of trajectories under `*/output/` is
gitignored and regenerable.

All of that is now committed (2026-10-29): `prep/`, `scripts/`, `flexddg/cldn6_9v32fab/`, the chimera
and relaxed-chimera PDBs, and the raw Coot `Rosetta_9_real_trunc_*` and `d006_lmpnn_fkd2_*.cif`
models, which `prep/nanobody_gpcr_prep.md` and `scripts/prep_structures.py` reference as the input
provenance for `uor_complex.pdb` and `apj_complex.pdb`. The 17 MB of relax decoys under
`flexddg/cldn6_9v32fab/relax/decoys/` stays gitignored and is regenerable from `relax.sbatch`.

**Pushed through `5849197` (verified against the remote with `git ls-remote`).** All of
2026-10-30 up to that commit is on the remote: the invalidation findings, `cyclize/ARCHIVE.md`, the
`omega_trans` fix, the rebuild scripts, the inspection set, `flexddg/cldn6_9v32fab/`'s
`analysis_output/` + `plots/`, and the raw Coot / AF3 input models. The earlier note here — "22
uncommitted paths, committing today's work is the outstanding housekeeping step" — is done.

**Branch `fix/gate-parity` is 8 commits ahead of `origin/main` and NOTHING is pushed**
(updated 2026-11-10). Four from 2026-10-30/11-01 (`2e198e0` relax fan-out, `8fabada` the
`interface.py` rewrite, `d2ab2eb` the `uor_nb` decision + docs audit, `3824ba1` hygiene note) and
four from 2026-11-06 (`520dbef` gate parity + disulfides scored as disulfides, `b1392d5` ring
declared before the scoring relax, `d1aeaa4` and `4904e47` the released-residue fit). **Push them** —
`$SCRATCH` purges at 90 days and the remote is the only durable copy, so until `git push` runs, the
work that retracted four wrong conclusions exists in exactly one place.

**Uncommitted on top of that, as of 2026-11-10** — this is the relax run and its fixes, and array
51808648 is running against it:
- Modified: `cyclize/scripts/interface.py` (the pinned subset in `in_place_motif_rmsd` *and* in
  production `build_complex`, plus `released_of` and the `motif_rmsd_relaxed_all` column),
  `cyclize/tests/test_cyclize.py` (`test_in_place_motif_rmsd_excludes_released`),
  `cyclize/README.md`, this file.
- Untracked and worth tracking: `cyclize/runs/20261110_relaxscore_ssapp_51808648.FINAL.py`,
  `cyclize/runs/20261110_relaxscore_ssapp_51808648.FINAL.sbatch`, `cyclize/runs/20261110_inspect_relax.VOID/` (the
  before/after pair whose NOTES.md carries the corrected measurements).
- Untracked outputs, regenerable, do not track: `relax_rescore/` (the array's output, 52 chunk CSVs
  when it lands), `relax_rescore_pre/` (the single-chunk pre-submit validation), `relax_smoke/` and
  `relax_smoke2/` (the 2026-11-06 smoke test; `relax_smoke2/chunk_0000.csv` is the record of the
  pre-fix `motif_rmsd_relaxed` column and is **not** a current measurement).

**Uncommitted on top of that, and this is the part that matters: the anchor-junction fix itself
has never been committed.** Modified: `cyclize/cyclize/build.py` (the `SetTorsion`),
`cyclize/cyclize/runner.py` (`BUILD_FLAGS`), `cyclize/scripts/run_geometry_test.py`,
`cyclize/scripts/geometry_test.sbatch`, `cyclize/tests/test_cyclize.py`, plus this file and
`cyclize/README.md`. The fix that produced the first valid macrocycles in this project exists
only in one working tree on `$SCRATCH`.

Untracked and worth a decision: `{apj,uor}_complex_relaxed.pdb` and
`{apj_scaffolds,uOR_scaffolds}_relaxed/` (the rebuild inputs — small, should be tracked, though
note uOR's carry D-PHE106), `cyclize/runs/20261101_inspect.SUPERSEDED/` (the manual inspection set),
`cyclize/scripts/repro_apjmed/` (the apj/medium diagnosis), and the two preserved geometry-test
trees `geom_test_50321818_crashed/` and `geom_test_50344068_prefix/`.
`cyclize/runs/20261030_geomtest_50395153/` — the 3750 structures from 50395153 — is gitignored
(`.gitignore:53`) and regenerable, but its 75 `result.csv` and `score.sc` files are the only
record of the readout and are not.

Job 50216944's outputs in `cyclize/scripts/relax_iface/` are **tracked** — 54 files — even though
`.gitignore:54` lists the directory, because `.gitignore` does not apply to paths already in the
index. (An earlier version of this note claimed the opposite on both counts; it was wrong twice.)
That is the right outcome: the `score.sc` files are the only record of the as-is/relax comparison.
The protocol **has** now been folded into `interface.py` (default on), so `relax_iface/` is the
historical record of the experiment rather than a live tool.

`motif_scaffold/` checked 2026-10-29: the 512 rows of `scores_prod.csv` correspond 1:1 to 512 PDBs in
`motif_scaffold/runs_prod/` (plus 1024 trajectory frames under `runs_prod/traj/`), so that scored set
is intact and nothing was lost. `outputs/` holds only a hydra log directory, which is why it looks
empty -- the designs are in `runs_prod/`, not `outputs/`. Those files were last written 2026-10-22/23,
which puts them in the purge window around **2027-01-20**; they are untracked and not regenerable
without re-running RFdiffusion, so they are the clearest candidate for a copy to Oak.

Copy final designs and summaries to `$GROUP_HOME` or Oak.

Rosetta: use `ml rosetta/3.14` for anything you run; `/home/groups/possu/Rosetta` is an older checkout
kept for reading source, offline docs and integration tests.
