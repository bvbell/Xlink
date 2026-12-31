# Project status

Last updated 2026-12-31. Hand-maintained; `cyclize status <target>` and `flexddg status
<target>` are the live sources of truth for job state.

This file holds the live chain, the standing decisions and the open questions. **Settled work is
in `STATUS-archive.md`**, moved there verbatim with a pointer left where each section used to
sit: everything dated before 2026-12-01, plus a second pass on 2026-12-31 covering seven
December sections whose question is now closed. A pointer is not a retraction — most of what
moved still governs the numbers here. If you are looking for *why* something is the way it is
and this file only states that it is, the answer is there.

## Read this first

**Where output lives.** `cyclize/runs/<YYYYMMDD>_<stage>_<jobid>[.STATUS]`, one directory per
run, each with a `PROVENANCE` file; `scripts/` is code only. Start at
**`cyclize/runs/README.md`** — it names which directory holds the final structures. Status
suffixes: `.FINAL` deliverable, `.VOID` conclusions wrong, `.SUPERSEDED` correct but bettered,
`.CRASHED`.

**Every cyclize design built before 2026-10-30 is chemically invalid and archived** (0 of 311
scored complexes valid; `cyclize/ARCHIVE.md`). No pre-10-30 cyclize number should be quoted.
The flex ddG scans are unaffected except `uor_nb`, which is permanently caveated rather than
re-run.

### State as of 2026-12-31

| piece | state |
| --- | --- |
| **431 cohort (apj, uor)** | **COMPLETE** — 862 structure-scorings, both routes, both arms. Array 51808648 ran 52/52 |
| ssapp half | `runs/4-results/2026-11-10_431-disulfide.FINAL/`, 630 rows. Referenced 2026-12-29 (`dg_vs_native.csv`, 630/630): clean tight best **+1.0**, median +14.9, **0 of 84 beat native** |
| amide half | **SUPERSEDED 2026-12-30** by the ring-held re-relax (row below); this is the unrestrained relax. `runs/4-results/2026-11-13_431-amide.FINAL/`, 232 rows (116 structures x 2 arms: apj 110 + uOR 6). 16/16 chunks. Referenced 2026-12-29 (232/232): clean tight best **+2.5**, median +13.6, **0 of 54 beat native** |
| combined 862-row table | **does not exist on disk** — concatenate the two `relaxed.csv` files in the analysis |
| **i+1 cohort (apj_i1, uor_i1)** | **COMPLETE** — build, gate, relax and first analysis all landed |
| i1 build | `runs/2-builds/2026-11-13_i1-sweep/` — array 52281659, 8 cells x 1050, amide only |
| i1 gate | `runs/3-gates/2026-12-16_i1-sweep/rescore.csv`, 8400 rows |
| i1 relax | `runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED/` — array 56134609, 38/38 chunks, 672 rows. **deduplicated**, see below |
| i1 analysis | `relaxed.csv` → `torsion.csv` → `selected.csv`. **64 of 336 basins clean in both arms** |
| i1 selection | **9** macrocycles for synthesis, `recommended.csv` + deck; all re-verified clean under the ring-restrained relax. Deck rebuilt 2026-12-30: **17 slides, 5 figures**, all four cohorts. Picks sit **+0.8 to +11.6 REU vs native**. The standing 9th candidate `DGLN-GLY__short_0034` was **promoted 2026-12-30** — deepest basin (39) and #1 of all 59 by the referenced score. `PICKS` is hand-entered (tier and rationale only; every count on a slide is derived) |
| **ring-restrained relax (amide)** | **COMPLETE** — array 56631321, 392/392 rows, `runs/4-results/2026-12-18_i1-short-ring-restrained.FINAL/`. **BOTH targets, `short` only** (apj_i1 158 reps + uor_i1 38). Closure and omega damage **eliminated**; selection 64 → 71 basins (apj 59, uOR 12); every pick survives |
| **ring-restrained relax (disulfide)** | **k SETTLED AT 16, COHORT LAUNCHED 2026-12-30.** The sweep closed: chi3 failures 7 (unrestrained) → 5 (k=4) → 2 (k=8) → **0** (k=16), S-S 13 → **0** at every k, over the same 40 paired structures. Parity (k=8) is not enough, 2x is; cost **+0.89 REU** median ddG on the controls. `runs/smoke-tests/2026-12-29_disulfide-chi3-k{8,16}.FINAL/`. **Reservation: omega is unimproved at every k and `tight/medium_0035` regresses 23.4 → 46.9° at k=16 alone** — if production omega failures rise against 2026-11-10, k=16 is buying chi3 with omega and k=8 is the fallback |
| **431 ssapp ring-restrained** | **COMPLETE 2026-12-30** — array 57499139, 36/36, 630 rows, 0 errors, `runs/4-results/2026-12-30_431-ssapp-ring-restrained.FINAL/`. **The restraint worked and the route still fails.** Paired 630/630 vs the unrestrained half: S-S failures **56 → 0**, chi3 **103 → 0**, and omega **36 → 14** (so the k=16 omega reservation is RESOLVED in k=16's favour — the smoke regression was n=1 jitter, k=8 is not needed). Cost on the 318 structures clean before and after: ddg median **+0.60 REU** (smoke predicted +0.89). Selection **51 → 62** clean in both arms (apj 54, uOR 8). **But vs native, both runs re-read through the same `analyze_relax`: best +0.95 → +1.45, median +13.1 → +14.6, 0 of 51 → 0 of 62 beat native.** The ~1.5 median shift *is* the protocol offset. Chemically valid, still not binding. **AMENDED 2026-12-31: the uOR 8 in that 62 were gated and are superseded** — re-relaxed with the chirality gate exempt, uOR ssapp is **15 clean, best +1.31**, so "0 of 62" is an apj-54 statement now. Still 0 beat native in either half |
| **self-contact gate** | **miscalibrated** — rejects 15% of experimental protein. Measured, `runs/5-analysis/2026-12-21_self-contact-calibration/`. Threshold change proposed, **not applied** |
| `validate.py` geometry gates | done — 5 gates, reject 314/314 archived. Suite is **20 tests / 237 assertions**, run as `/home/groups/possu/miniconda/bin/python3 tests/test_cyclize.py` from `cyclize/` (bare `python3` has no numpy) |
| `omega_trans` + anchor-junction fix | done and measured — amide cis 0/600 |
| `flexddg/uor_nb` | will not be re-run (decision 2026-10-30); hotspots stay unverified |
| uOR as a target | **chirality dropped as a GATE 2026-12-29** (user); cohort **COMPLETE** — 57440287/8, 184/184 rows, `runs/4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL/`. **28 of 92 basins clean in both arms (30%)** vs 12 gated; ring geometry fine (0 closure, 1 omega), so the rest is contact gates. Needs `analyze_relax.py --no-chirality-gate` or all 92 are rejected on inherited D-PHE106. **Scores now comparable to apj's; motif definition is not** |
| `ssmut` | **DEAD ROUTE, measured 2026-12-29.** `Disulfidize` declares rather than rejects: SG-SG **2.584 Å** (gate 1.90–2.20), chi3 **21.4°** (gate 60–120), 0/10 valid. And the whole route is **one variant** — uOR `short` is the only `staple_ok` scaffold. Do not build it into a cohort |
| **disulfide, current generation** | `ssmut` dead (2026-12-29), so ssapp is the whole route, and as of 2026-12-30 it is **ring-restrained, chemically sound, and 0 for 62 against native** (row above). The chemistry is no longer what holds it back — the binding is. **DECISION TAKEN 2026-12-31: KEEP.** My recommendation had been to drop it. The user kept it, and it is now in the synthesis set — `short__ssapp__CYD-CYD__short_0043` (`CVLGFIFPEC`, +1.45), tier 2, the chemical-diversity axis. The reasoning the decision rests on: *"the amide branch scores better"* is a Rosetta claim about two chemistries that have never been compared in a tube, and the route's real costs (an oxidation step, reduction in serum) appear in no score here. One compound settles it; no amount of rescoring does. Caveat: self-contact is unmoved (150/72) and that gate is miscalibrated, so 62 is a floor. Chirality is **not** a confound here — `--no-chirality-gate` finds **0 of 630** unexpected D residues and returns the same 62 |
| **`dG_vs_native`** | **DONE 2026-12-29** — `short`+`medium`, both targets and arms (`runs/5-analysis/2026-12-29_native-reference/`), and **all four cohorts referenced**. Native tight ddG: apj −43.8/−52.9, uOR −29.5/−32.5 (short/medium). Best clean per cohort: **+0.8 / −2.0 / +1.4 / +0.55** (i1-apj / i1-uOR / 431-ssapp / 431-amide) — **only the uOR one is below native**, and see the added-clearance row for 10 more that are below it but gated out. Sidecar `dg_vs_native.csv` per run. `long` unscored, unused |
| **431 amide ring-restrained** | **DONE 2026-12-30** — array **57516297**, 16/16 COMPLETED, 232 rows, 0 errors. `runs/4-results/2026-12-30_431-amide-ring-restrained.FINAL/`. This was **the last cohort still relaxed without the ring held**, so all four now share one protocol. **Selection 41 → 51.** The 41 was recomputed with today's `analyze_relax` and reproduced exactly, so the pair is one function on two structure sets. Damage: closure **28 → 2**, omega **16 → 8** — a repair, but **not** the clean sweep the i+1 amide run got (18 → 0, 4 → 0); do not restate that result as general. Self-contact unmoved (49 → 52), as expected. Cost median **+0.64** ddG, control +0.453 over the 141 already-clean rows, motif drift and clearance unmoved. **Binding verdict unmoved: best +0.55, 0 of 51 beat native.** **AMENDED 2026-12-31: 3 of those 51 were gated uOR rows and are superseded** — the uOR amide half re-ran exempt as **19 clean, best −0.66**. This run is read apj-only (48) now |
| **431 uOR, chirality exempt** | **DONE 2026-12-31** — array **57582182**, 130/130, 500 scorings, 0 errors. `runs/4-results/2026-12-31_431-uor-no-chirality-gate.FINAL/`. Standing decision 9 was an opt-in flag until this day, so it reached one run and never the 431 cohort: **176 uOR structures unrelaxed, both uOR omega cells zeroed** (amide 0 of 42, ssapp 0 of 112). Same ring-held protocol; only eligibility differed. **uOR selection 11 → 34** (amide 3 → 19, ssapp 8 → 15) and in both sets the best design is an **omega** one: uor-disulfide **+16.48 → +1.31** (level with apj-disulfide's +1.45). Supersedes the uOR rows of both 431 runs. **Quote the within-run arm gap, not the before/after** — unseeded relax, see the row below: disulfide loop7 +10.03 vs omega +1.31, amide +8.97 vs −0.66 |
| **relax determinism** | **OPEN, surfaced 2026-12-31.** FastRelax is unseeded and the paired control above shows a **±10 REU p05/p95 draw-to-draw spread** on identical structures under an identical protocol. That is wide against the gaps these cohorts are ranked on (the whole uor-disulfide result is an 8.7 REU arm gap). **Seed FastRelax or score replicates before any of these numbers go in front of people.** Nothing on disk is wrong; the error bars are simply unmeasured |
| **added-residue clearance gate** | **OPEN, surfaced 2026-12-30.** `CLASH_ADDED`, a flat **3.0 Å** heavy-atom cutoff in `analyze_relax.py`, is the single gate excluding **all 10** rows of the ring-held amide run that **beat native** (best **−2.14**; four structures below native in *both* arms, so not noise). Their clearances are 2.32–2.98 Å — just inside. The mechanism is not a bug: those designs beat native **because** the added segment contacts the receptor. The question is the line. `CLASH_ADDED` has **no polar carve-out**, while the intra-peptide gate beside it does (`INTRA_MIN` 3.0 / `INTRA_MIN_POLAR` 2.6, *because those may hydrogen bond*) — so a 2.8 Å N–O contact to the receptor is a hydrogen bond everywhere else in this project and a clash only here. **Scope: 56 structure-scorings are rejected by this gate alone and clean on every other** — more than the 51 selected. Same class of decision as the self-contact calibration. **Not settled; nothing downstream re-gated.** Also: `CLASH_ADDED`/`CLASH_MOTIF` are literals, not imports from `validate.py` like `INTRA_MIN` — the shape of the 2026-11-06 defect, though no copy has drifted yet |
| **cohort winners** | **DONE 2026-12-30** — `runs/5-analysis/2026-12-30_cohort-winners/`, top 5 of each of the four cohorts on one rule (`scripts/choose_winners.py`). Winners: i1-apj `DGLN-GLY__short_0026` (−43.0, +2.7); i1-uOR `DLEU-GLY__short_0008` (−31.5, **−2.0**); 431-amide `GLY-GLY__short_0009` (−41.7, +0.6, **repointed to the ring-held run 2026-12-30**); 431-ssapp `medium_0045` (−43.3, +9.5, referenced winner is `short_0043` at +1.4). **uOR `short_0008` is the only design in the CLEAN SET (200 across four cohorts) that beats its native**, basin 24 — a flag, not a recommendation. Not "in the project": 10 gate-excluded rows of the ring-held amide run also beat it (row below) |
| **ranking column** | **CORRECTED 2026-12-30.** `analyze_relax.py` claimed the native reference "cannot reorder rows within a cell". The constant part is true (`dG_separated − dG_vs_native` = −42.698 on all 59 apj_i1 rows) but the conclusion is false: the selection ranks on **`ddg`**, the Ddg filter at `repeats=1` that `interface.py` itself calls *single-shot and noisy* — a different estimator from `dG_separated`. The two disagree on the same row (−43.04 vs −39.99), so **`dG_vs_native` does reorder the selection**. On the ssapp half it swaps the entire top 5 from `medium` to `short`. Prefer the referenced list for any cross-scaffold or cross-cohort claim |
| **synthesis picks** | **13 structures = 12 distinct peptides, all FIVE cohorts, as of 2026-12-31** (was 9 structures apj_i1-only, then 12/4 cohorts; the 13th is `cSYNFFFRSC`, the uOR disulfide, addable only after the chirality re-relax gave that set an omega arm). The registry moved out of the deck into `scripts/collect_picks.py`, which is also what copies the PDBs, so shown-set and handed-over-set cannot drift. `DGLN-GLY__short_0034` promoted to tier 1 on 2026-12-30 (deepest basin, 39, **and** #1 of 59 by the referenced score, +0.8). Added 2026-12-31: **431-amide `GLY-GLY__short_0009` (`VLGFIFPEGG`) as a tier-1 CONTROL** — see the row below. Two picks share one sequence (`VLGFIFPEqG`, omega and loop7): **one tube, two predicted conformations**. Added later the same day on the keep-both decision: the best disulfide (tier 2) and the best uOR design (tier 4), so **`NOT_PICKED` is now empty and all four cohorts are represented** |
| **the i+1 sweep has no control, and now has one** | **FOUND 2026-12-31.** The i+1 sweep varies the i+1 residue over 20 identities and **GLY is not among them** — `grep GLY-GLY` returns **0 rows** in the i+1 run. The unsubstituted parent `VLGFIFPEGG` exists only in the 431-amide cohort, so *"the i+1 insertion buys something"* has never had a comparator and is not currently a testable claim. It is now a tier-1 pick for that reason. **Its +0.55 vs native is ahead of the best insertion's +0.75 and that is NOT a result**: best-of-31 against best-of-3, across cohorts that sampled different units (every passer vs one representative per 1.0 Å cluster) at different depths. The medians run the other way (**+11.77** vs **+2.71**) and are equally incomparable. Nothing here says GLY is better; it says the comparison has never been made |
| **what is actually being ordered** | **51 distinct peptides** (from 200 clean rows when counted; **223** since the 2026-12-31 uOR re-relax), counted 2026-12-31 (`runs/6-deliverables/2026-12-31_synthesis-set/sequences_all_cohorts.csv`). Per cohort: 431-amide 51 rows → **4** sequences (31 of them one peptide), 431-ssapp 62 → 11, i1-apj 59 → 21, i1-uor 28 → 15. Every count of "designs" in this file is a count of **structures**; divide before quoting it as compounds |
| **PDBs collected** | **DONE 2026-12-31** — `runs/6-deliverables/2026-12-31_synthesis-set/pdb/`, 26 files (13 structures × 2 relax arms), md5s in `manifest.csv`; re-collected 2026-12-31 after the uOR re-relax, 0 missing and 0 md5 mismatches, closure record verified per route (LINK for the 11 amides, SSBOND for the 2 disulfides). Before this, no PDB had ever been collected for any pick. **Ships `relaxed/`, not `complexes/`**: both are the full complex with identical atom counts, but `complexes/` is the relax *input* and **lacks the `LINK` record**, so reading it gives an open chain — the failure `scripts/peptide_torsion.py` exists to catch. The closure check is **per route**: an amide with no `LINK`, or a disulfide with no **chain-P** `SSBOND`, aborts the copy. Chain P matters — the receptor contributes two `SSBOND` lines of its own, so a bare count is never zero and would pass a check the design never has to satisfy |
| **deck** | `runs/6-deliverables/2026-12-31_synthesis-deck/cyclize_synthesis_deck.pptx`, **14 slides**, built by `scripts/make_deck_sets.py`. **Reorganised 2026-12-31 by the four TARGET × CHEMISTRY SETS** — `apj-amide` / `apj-disulfide` / `uor-amide` / `uor-disulfide` — which is how the question is asked; the cohorts are how the work happened. Carries the three scores (**ddG vs native, buried contact `dSASA_int`, torsion strain**), explains the build and relax protocols and what `i+1` means, and states the recommendation **per set**. Every count derived, never typed. **Supersedes `cyclize_cohorts.pptx` (18 slides, `make_deck_both.py`), whose output dir was DELETED 2026-12-31** — that script is kept and still regenerates it, and is now the only record of the retraction history and gate arguments this deck omits. Slide 6 *What compares with what* is the one caveat slide: the i+1 APJ/uOR pair is clean, amide-set row counts mix units, and the unseeded-relax noise floor is ±10 REU. **Legibility pass 2026-12-31 (user):** slide 1 had three count columns for one quantity and called 223 and 710 both "designs"; it now has one `scored` column plus a plain-language footnote. The words **"basin" and the build-`arm` column are gone from every slide** — `arm` was omega/loop7, but every clean row is one or the other and both set `omega_trans=True`, so the fact that mattered is now one sentence on slide 2 (*omega was constrained during GenKIC sampling*), guarded by an assert that fails the build if a `base` row ever reaches those tables. `cluster_size` stays in `scores_by_set.csv`. **Derivation keeps numbers true, not legible** |
| **variant coverage** | **GAP FOUND 2026-12-31, nothing re-run.** The cohort built **3 of the 4 Cys pairs and 3 of the 5 turn seeds**, by truncation rather than judgment: `run_geometry_test.py` takes the first `--max-variants` (default 3) of each route and `DCYD-DCYD` is 4th in enumeration order, while the default `--seeds` keeps `DPRO-GLY,ASN-GLY,GLY-GLY` and drops **`DPRO-PRO`** and **`DALA-GLY`**. So the all-D disulfide has **never been built** in a valid generation and nothing is known about it either way. Closing the grid is `--max-variants 4` plus all five seeds |
| **disulfide label order** | **DEFECT, cosmetic but synthesis-facing, found 2026-12-31.** The variant id is the reverse of the residues it appends — `id = '%s-%s' % (a_label, b_label)` against `added = [b_res, a_res]`, and `added[0]` is position 1. `CYD-DCYD` therefore means **D-Cys at position 1**, confirmed in the shipped PDB (`DCS P 1`, `CYS P 10`). Sequences are right everywhere because they are read off the structure; the **label** reads backwards, next to the sequence it appears to contradict. Not fixed — renaming would break every path and PROVENANCE. **Read the sequence, not the id** |
| **D-Pro** | **TRIED FIRST, DEAD ON RING GEOMETRY, measured 2026-12-31.** `DPRO-GLY` is `TURN_SEEDS[0]`, the gold-standard nucleator; 600 structures built. Through `selected()` it gives **3 placement-independent passers of 600** (apj 2, uOR 1) vs `GLY-GLY` 106 and `CYD-CYD` 149, and **0 clean relaxed designs** — no `DPRO` and no lowercase `p` in any of the 223 final rows. Intrinsic cause: closure O···N out of range **223/600** vs 166, `omega_max_dev` median **20.2** vs 15.1. The +63° phi lock that makes it a good nucleator strains this closure. Its loudest gate complaint (added-residue clearance, 324/600) is **not** the cause — `selected()` exempts the rigid-placement gates |
| `design_i2`, APJ CDR1/CDR3 surface question | open, unstarted |

**The two cohorts are not count-comparable.** The i1 branch relaxes **one structure per
conformational cluster** (`scripts/representatives_rescore.py`, 1.0 Å backbone RMSD); the 431
cohort relaxed every passer, and was never clustered, so its `cluster_size` of 1 is a default and
not a measurement. An i1 row stands for its whole cluster, whose size and spread are in
`representatives.csv.clusters.csv`. Weight by `cluster_size`, or reduce the 431 the same way,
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
   **Followable since 2026-12-29** — the natives are scored and **all four cohorts** carry a
   `dg_vs_native.csv` sidecar. Read it. Tight-arm native ddG is **−43.8 (apj short), −52.9 (apj
   medium), −29.5 / −32.5 (uOR)**. **One clean design of 200 beats its native** (uOR
   `DLEU-GLY__short_0008`, −2.0), plus 10 gate-excluded rows of the 431 amide cohort. See below.
4. **`cldn6_9v32fab` is a recommended no-go** for scaffolding: one-residue pharmacophore on an
   11%-conserved epitope.
5. **Do not re-run the `uor_nb` alanine scan.** uOR is behind apj in priority (it is KEPT, not parked — user, 2026-12-31 — and has one design in the synthesis set), so re-establishing its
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
9. **Chirality is a MEASUREMENT, not a gate** (user, 2026-12-29; **made the default
   2026-12-31**). An unexpected D residue is reported and never rejects a design.
   `relax_rescore.selected()`, `plan_chunks()`, `representatives_rescore` and `analyze_relax`
   all default to exempt; the gate is opt-IN behind `--chirality-gate`. `--no-chirality-gate`
   survives as an accepted no-op so the PROVENANCE files that carry it still run.
   **Why it is a numbered decision and not a flag.** From 2026-12-29 to 2026-12-31 it WAS a
   flag, defaulting to gate-on, and it reached exactly one run. The 431 cohort was re-relaxed
   ring-held on 2026-12-30 without it, costing **176 uOR structures that were never relaxed**
   with **both uOR omega cells zeroed outright** (amide 0 of 42, ssapp 0 of 112) — which is the
   whole reason `uor-disulfide` is loop7-only and looked like a dead route. apj is unaffected
   either way, in both routes. Selection over the 431 build gate goes **431 → 607**.
   *Surviving caveat unchanged:* D-PHE106 is still inverted and the local geometry there is
   still suspect; the uOR motif DEFINITION still rests on a scan of the D model.

### The live chain

```
1-inputs/2026-10-30_relaxed-complexes-and-scaffolds/   CA-restrained relax of both input complexes (array 50326999)
          ↓  {apj,uor}_complex_relaxed.pdb + *_scaffolds_relaxed/   (repo root)
2-builds/2026-10-30_main-cohort/      the build — 3750 structures (array 50395153)
          ↓
3-gates/2026-11-06_main-cohort/         production gate, pinned fit → rescore.csv, 3750 rows
          ↓  431 pass the placement-independent gates
4-results/2026-11-10_431-disulfide.FINAL/   ssapp: relax + score, 2 arms   ← SUPERSEDED by the ring-held re-relax
          ↓  re-relaxed with the ring held (RING_CST=1, k=16), PAIRED 630/630 against it
4-results/2026-12-30_431-ssapp-ring-restrained.FINAL/  array 57499139, 630 scorings  ← DELIVERABLE (disulfide)
4-results/2026-11-13_431-amide.FINAL/      amide: same, ring constraints scored   ← SUPERSEDED 2026-12-30
          ↓  re-relaxed with the ring held, PAIRED 232/232 against it
4-results/2026-12-30_431-amide-ring-restrained.FINAL/    array 57516297, 232 scorings, 51 clean
          ↓  both of the above are apj-ONLY readers as of 2026-12-31; their uOR halves were
             selected with the chirality gate on and are superseded by:
4-results/2026-12-31_431-uor-no-chirality-gate.FINAL/  array 57582182, 500 scorings, 34 clean
                                                      ← DELIVERABLE (431 uOR, both routes)

i+1 branch, sharing the same relaxed inputs so it starts at the build:
2-builds/2026-11-13_i1-sweep/            8400 structures, amide only (array 52281659)
          ↓
3-gates/2026-12-16_i1-sweep/    production gate → rescore.csv, 8400 rows
          ↓  placement-independent gates, THEN one structure per cluster
4-results/2026-12-16_i1-unrestrained.SUPERSEDED/          relax + score, 2 arms
          ↓  re-relaxed with the ring restrained, `short` only, PAIRED against the above
4-results/2026-12-18_i1-short-ring-restrained.FINAL/      array 56631321, 392 scorings   ← DELIVERABLE for `short`
4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL/     uOR half, chirality gate exempt ← DELIVERABLE for uOR

across all four, analysis only:
5-analysis/2026-12-30_cohort-comparison/   the cohorts on one unit (supersedes 2026-12-18)
5-analysis/2026-12-30_cohort-comparison-ringheld/  the same, all four ring-held
5-analysis/2026-12-30_cohort-winners/      top 5 of each cohort, one rule → winners.csv
          ↓  judgement: which of those actually get made
6-deliverables/2026-12-31_synthesis-set/   10 structures = 9 peptides, + their PDBs  ← HANDOVER
```

Collect either relax run with `python3 cyclize/scripts/relax_rescore.py --collect --out <dir>`.

**Slurm**: both sbatch scripts request `--partition=normal,possu,owners --requeue`, 1 CPU, 8 G.
`owners` is preemptible; `--requeue` is safe because a chunk is idempotent — `run_chunk` keys its
work dir and its CSV on the chunk index, so a requeued task overwrites its own partial output and
nothing else. It restarts from zero, which is the argument against raising `--per-chunk` above 20.
Note the possu **account** (not partition) hits `MaxSubmitJobsPerAccount` when the lab is busy;
listing three partitions widens where a task can start but does not raise that ceiling.

## What the 431 cohort established

The 431 cohort's build history — the unrestrained-relax bug that forced the amide re-run,
the ring-restraint fix, and the per-cell gate numbers — is in **`STATUS-archive.md`,
"What the 431 cohort established"** (2026-11-13). Its conclusions are already folded into the
state table above and into "All four cohorts on one relax protocol" below.

## Gate parity: the test restated the gate instead of calling it (2026-11-06)

The gate-parity episode — a test that restated the gate instead of calling it, so a gate that
had silently changed still passed — is in **`STATUS-archive.md`, "Gate parity"** (2026-11-06).
Standing decision: a gate test calls the gate, never a copy of its arithmetic.

## The geometry fixes that produced the first valid macrocycles (2026-10-30 → 11-01)

How the first chemically valid macrocycles were produced — the `PeptideCyclizeMover` /
`ForceDisulfides` / countpair / `AmberPeriodicFunc` fixes, with before-and-after numbers — is in
**`STATUS-archive.md`, "The geometry fixes"** (2026-10-30 → 11-01). This is the fix that makes
everything after 2026-10-30 valid and everything before it archived.

## The i+1 cohort (2026-11-13 rebuild, 2026-12-16 gate and relax)

The archived i1 designs (`runs/archive/2026-10-29_designs-{apj,uor}-i1.VOID/`) predate the
anchor-junction fix and `omega_trans` and **cannot be rescored into validity — rebuild, not
rescore.** `apj_i1/cyclize.json` is byte-identical to `apj`'s apart from title, `routes` and
`redesign_i1` — same complex, same scaffolds — so the rebuild needed **no input relax and no
motif re-excision**, only the `sweep_seeds()` enumeration. Both are targets in
`run_geometry_test.RELAXED`, with `sweep_seeds()` threaded through the build,
`relax_rescore.context()` and (since 2026-12-16) `rescore_geom_test.variant_index()`.

Array **52281659**, 8 cells (2 targets x 2 scaffolds x {`omega`, `loop7`}), amide only, 1050
structures per cell (21 swept identities x nstruct 50), from the same relaxed inputs as the
main cohort. One task per cell rather than per seed group, so a cell lands in ~10–17 min and
the array respects the aggregate-to-10-minutes rule. `base` omitted as the already-established
control. Smoke at nstruct 2 gave 29/42 valid, in line with the parent run's ~71%.

**It is cleaner than the parent cohort, which is the result the sweep was for.** On
`apj_i1/short/omega`: intrinsic validity **71.5%**, seed-handedness failures **73/1050**
against the parent's 339/600, **0** cis bonds against 562, and **683 of 1050 (65%)** pass the
placement-independent gates against ~6–9% for the parent amide cohort — an independent
reproduction of the inertness finding on structures built through the fixed pipeline.
**Cluster reduction over the whole cohort is 4.4x**, 1472 selected → 336 representatives at
1.0 Å, 188 of them singletons. (Corrected 2026-12-17: this said **18.5x**, sized from
`apj_i1/short/omega` alone — its 683 collapse to 37. `loop7` releases more of the motif to
GenKIC, samples wider and collapses far less, down to 1.4x for `apj_i1/medium/loop7`. **Do not
size a run from one cell.**) **`uor_i1` was called uninterpretable here** — defect B, and both
its `omega` cells produced **0** valid structures; that zero was **100% the chirality gate**
and is retracted, see standing decision 9.

Two bugs would have made this cohort silently vanish, both fixed 2026-12-16:

* `rescore_geom_test.variant_index()` enumerated the `TURN_SEEDS` grid for every target. The i1
  cells sweep i+1 instead, so every variant dir missed the index and was skipped as "not in the
  enumeration" — the rescore would have written **0 rows and looked like a clean no-op**.
* `relax_rescore.sbatch` never passed `--geom-test`, so every array read
  `2-builds/2026-10-30_main-cohort` whatever `WORK` said. Silent for a same-tree re-run, fatal
  here.

Two argument defaults were made required after near-misses in this cohort: **`--seeds` is
required for an i1 target** (the old default shares `ASN-GLY` with the sweep, so forgetting it
would have built 1 variant of 21 and exited 0), and **`inspect_set.py --out` is required** (the
old default was reused across runs and the script copies in without pruning, which is why
`runs/archive/2026-10-30_inspection-set.VOID/` has a 24-row manifest describing 76 PDBs).

**The in-tree `result.csv` files are not a rescore.** They carry the build's intrinsic gates
only — no motif drift, no receptor clash, no `reasons` — so they cannot drive `--plan`.
Rescoring one 1050-structure cell costs **8m59s** on one core, so the 8-cell tree is ~72 min
single-threaded. **Do not re-run the i+1 sweep with more nstruct**: sampling is saturated and
i+1 is conformationally inert, so more of either buys nothing. The point of the sweep is that
i+1 can be chosen on chemistry and interface score without costing closure.

### The relax landed, and the clash gate was over-rejecting (2026-12-17)

Array **56134609**, 38/38 chunks exit 0, **672 rows** (336 representatives x 2 arms), no
`post_error`, 1344 PDBs. Submitted `--partition=possu --qos=high_p`: the possu *account* sat
above the `normal` QOS `MaxSubmitJobsPerAccount` ceiling of 3000 for a full day on one user's
~2950-task `owners` array — a submit-count cap, not contention, since the possu partition
itself was idle.

**The headline.** A third of what the rigid gate rejected clears the receptor after a
restrained relax *without* moving the pharmacophore:

| | basins | designs |
| --- | ---: | ---: |
| both arms clear | **116** (34.5%) | **478** (32.5%) |
| `loose` only | 17 (5.1%) | 75 (5.1%) |
| `tight` only | 10 (3.0%) | 21 (1.4%) |
| neither | 193 (57.4%) | 898 (61.0%) |

`tight` holds the motif to **0.041 Å** median (0.266 worst) against `loose`'s 0.290, yet the
two clear the receptor to the same degree (median closest motif approach 2.57 vs 2.55 Å); only
5.1% cleared by sliding the motif. **This supersedes the n=2 smoke evidence; it is n=336.**
**`medium` is dead**: `apj_i1/short/loop7` clears both arms in 66 of 121 basins,
`apj_i1/medium/loop7` in **2 of 117**. Drop `medium` from any further i1 work.

**Half of every relaxed structure comes out failing a gate — but only part of that is damage,
and the paired control is what separates them.** Geometry OK in 48.2% (`loose`) / 47.9%
(`tight`). Pairing every relaxed row against its own pre-relax row (same metric, same
structure — the standing rule on as-is controls) the medians barely move: `intra_min`
3.14 → 3.05, `closure_ON` 2.22 → 2.23, `omega_max_dev` 15.08 → 16.40 (tight, n=336). Two
readings:

1. The **largest** bucket is not the ring but **self-contact, 181 of 336 tight rows**, and it
   is a knife-edge gate — inputs sit at median 3.14 Å against a 3.0 Å threshold, so a 0.07 Å
   shift flips a third of the cohort. The gate sits inside the distribution; the relax is not
   breaking molecules.
2. Ring damage is real but lives in the **tail** (closure p10 2.11 → 1.63) and is
   **concentrated in `medium`**: 82 of 117 `apj_i1/medium/loop7` rows against 4 of 121 in
   `short/loop7`. With `medium` dropped, restraining the ring buys the cells that matter little
   — though it was done anyway (2026-12-18, `--ring-cst`) and cost +0.56 REU.

### Selection, and a torsion-energy readout that is not the build one

`scripts/analyze_relax.py` pairs the arms, applies `validate.py`'s thresholds to the `post_*`
columns, weights by cluster size and writes `selected.csv`. **64 of 336 basins (328 designs)
are clean in both arms on both gate families.** Ranking uses the **`tight`** arm — the
conservative measurement, the one that did not buy its interface by moving the motif.
`scripts/peptide_torsion.py` computes torsion energy **peptide-only**, a different instrument
from the build-scorefile readout above: `score.sc` carries `omega` and `rama_prepro` as
**whole-complex** terms over 237 receptor residues plus a ~12-residue macrocycle, so the
receptor dominates and the column compares only within one cell. `p_aa_pp` is excluded from the
sum on purpose — it is sequence propensity, so including it ranks identities rather than
geometry.

**All 64 survivors are `short`** — `apj_i1/short/loop7` 39, `apj_i1/short/omega` 14,
`uor_i1/short/loop7` 11, `medium` zero in both targets. Best by `ddg` (tight arm): `DLEU-
GLY__short_0044` −42.9, `DGLN-GLY__short_0026` −42.3, `DMET-GLY__short_0037` −41.1. The
**Pareto front on (ddg, torsion) is two designs**, `DLEU-GLY__short_0044` (−42.9, torsion 3.7)
and `DALA-GLY__short_0025` (−40.8, torsion 3.4) — the best binder is also nearly the least
strained, so the criteria do not conflict. A front is reported rather than a weighted sum
because there is no principled exchange rate between REU of binding and REU of strain.

**Weight by basin before picking.** `DMET-GLY__short_0037` (−41.1) stands for **31** designs
and `SER-GLY__short_0024` (−38.3) for **26**, while the −42.9 leader stands for 2. For
synthesis, a deep reproducible basin at slightly worse score beats a singleton. These are ~−33
to −43 `ddg` against the as-is cohort best of −25.2, through the full post-relax geometry gate
in both arms — still Rosetta `ddg` on one relaxed pose, not a binding prediction. **11 of the
64 are `uor_i1` and remain uninterpretable** — defect B.

**Extracting a macrocycle from a complex is a trap, hit once in this work.** A severed-but-
still-declared connection drops the bonded pair out of countpair exclusion, so Rosetta scores a
*bonded* 1.3–1.8 Å contact as a clash — **+168 REU of spurious `fa_rep`** on a thioether test
case, which read as a strained peptide (+160 REU) until the connection was checked.
`split_by_chain` preserves the connection; `grafting.return_region` does not. Always verify the
ring survived extraction.

### The disulfide ring was never restrained, and 26% of the cohort is relax damage (2026-12-29)

The 2026-12-29 reading of the unrestrained disulfide relax — 26% of the cohort scored as
relax damage, and the chi3/S-S failure counts that motivated `RING_SS_CHI3_K` — is in
**`STATUS-archive.md`, "The disulfide ring was never restrained"**. **Superseded**: the
restraint was built, settled at k=16, and run over every cohort; read "The disulfide ring
restraint worked, and the route still failed" (2026-12-30) below instead.

### Restraining the ring through the relax: it works, and it is cheap (2026-12-18 → 12-21)

Priority 3 for a month ("CA-only restraints let ring damage through"), now built and measured.
`interface.ring_cst_lines` holds omega on every peptide bond and restrains the closure carbonyl
*through* FastRelax; it is off unless `--ring-cst` / `RING_CST=1` is passed, so a bare re-
submission reproduces the protocol every run on disk used.

**The diagnosis the restraint is aimed at.** On the 66 tight-arm representatives whose closure
collapsed below 2.05 Å, `C–N` holds at 1.33 Å and omega at 180° while the **`O=C–N` angle
collapses to a median 78°** (low 4.7). It is not the bond breaking: psi of the last residue
swings the carbonyl oxygen onto the nitrogen it is bonded through, and countpair excludes that
1-3 pair so `fa_rep` never sees it — the same blind spot as the 2026-10-30 misplaced-oxygen
defect, one stage later in the pipeline.

**Smoke: 40 paired scorings** (`runs/smoke-tests/2026-12-18_ring-restraint-
validation.SUPERSEDED/`, job 56334717) on structures already relaxed unrestrained in
`4-results/2026-12-16_i1-unrestrained.SUPERSEDED`, paired per structure with
`scripts/compare_relax_protocols.py`, never as two distributions. Closure 22 → 10, omega 5 → 3,
5 FAIL→pass with 0 pass→FAIL, self-contact 18 → 18. On the 8 already-clean controls it cost
**+0.009 Å** motif RMSD and **+0.56 REU** ddG — it repairs the ring without buying it from the
pharmacophore or the score, the same shape as the 2026-11-13 constraint-weight fix. **And it
does nothing for self-contact**, which is the next section.

**Production run COMPLETE (2026-12-21): array 56631321**, 22/22 tasks, 392/392 rows, no
`post_error`. All 196 `short` representatives × 2 arms; `medium` excluded deliberately. **The
ring damage is gone** — both arms **0 closure failures and 0 omega > 30° failures**, against 18
and 4 on the same structures unrestrained, and geometry-clean per arm rises to **73.5%**.
**Every remaining geometry failure is self-contact** — 70 non-polar, 41 polar, nothing else —
so the gate measured as miscalibrated in the next section is now the *only* geometry gate
rejecting anything in this cohort; of the 22 geometry pass→FAIL flips (against 30 FAIL→pass),
every one is a self-contact flip on a gate whose median moves **0.00 Å** here, the knife-edge
again, not damage. **It cost almost nothing**: on the 280 structures already clean, median ddG
**+0.52 REU** and median `motif_rmsd_relaxed` **+0.003 Å**. The selection goes **64 → 71
basins** clean in both arms (apj_i1 59, uor_i1 12 — still uninterpretable), 413 designs by
cluster weight.

**All synthesis picks survive**, clean in both arms, with modest rank shifts (`DLEU-
GLY__short_0044` 1→4, `DMET-GLY__short_0037` 3→5, `DALA-GLY__short_0025` 4→3). Two designs rank
above most of them: `DGLN-GLY__short_0026` (ddG −43.0, basin of 2) and `DGLN-GLY__short_0034`
(−42.0, basin of **39**). **Decided 2026-12-30: `short_0034` promoted, making 9 picks** — the
deepest basin near the top of the table *and* #1 of all 59 by the referenced score (+0.8); the
raw-ddG ordering that put it second is the noisy filter. `PICKS` is hardcoded in the deck
script, so it was a manual edit.
### `ssmut` is a dead route, and always was one variant (2026-12-29)

`runs/smoke-tests/2026-12-29_ssmut-disulfidize.FINAL/`. 1 variant x 10 structures; first ssmut
build since the swap to `Disulfidize` and the first against relaxed inputs.

**The scope matters more than the result.** `ssmut` is offered only where terminal Cb-Cb is in
the disulfide window, 3.4-4.6 A (`variants.py:174`, `term['staple_ok']`). Measured on every
relaxed scaffold: apj long/medium/short Cb-Cb **5.58 / 6.20 / 5.66**, uOR long/medium **5.57 /
5.87** -- all False -- and **uOR short 4.25, the only True**. apj never offered ssmut and never
will at this register; the one scaffold that does is on the deprioritised target. The 3750-row gate
table said so all along: amide 1800, ssapp 1800, **ssmut 150, every one `uor/short`**.

**`Disulfidize` does not reject, it declares** -- the `config.py` prediction was wrong. 10/10
"closed", **0/10 valid**: SG-SG **2.584 A** (gate 1.90-2.20), chi3 **21.4 deg** (gate 60-120),
log `DISULF 1x8`, both residues typed `CYS:disulfide` at the default `match_rt_limit=2.0`. Same
defect as `ForceDisulfides`, sign flipped: 2.58 A rather than 1.56. `validate.py` catches both.
**All 10 structures identical to three decimals** -- ssmut samples nothing under `bb="0"`, so
`nstruct > 1` is waste and no sampling will form this bond. Cb-Cb 4.25 A is genuinely in-
window, so the eligibility test is not at fault; reaching a bond needs chi1/chi2 freedom *and*
backbone give, the separate change `config.py` names. **Do not build `ssmut` into any cohort.**
Reopen only with backbone freedom at the termini, and re-measure `match_rt_limit` then.

### Retracted: "uOR's ddG does not overlap APJ's" (2026-12-29)

The retraction of *"uOR's ddG does not overlap APJ's"* is in **`STATUS-archive.md`,
"Retracted"** (2026-12-29). The live statement is the native-referenced one: the two targets
are nearly identical once each is read against its own native fragment.

### The native reference, and what it changed (2026-12-29)

`runs/5-analysis/2026-12-29_native-reference/`. Standing decision 3 says to read
`dG_vs_native`, not raw `dG_separated`, which has no reference state. **Until 2026-12-29 that
column existed nowhere in the repo** — `relax_rescore.py`, the pipeline both cohorts ran, never
scored natives, so every interface number in this file before that date was an unreferenced
absolute, with the apj `short` native sitting measured at −42.8 REU since 2026-10-30 and nobody
subtracting it. `scripts/native_reference.py` scores the excised motif in its own receptor
through `relax_rescore`'s own `context()`/`ARM_SD` (imported, not restated, so the reference
cannot drift from the cohort); `scripts/dg_vs_native.py` joins it as a sidecar
`dg_vs_native.csv`, the `torsion.csv` pattern. **No FINAL `relaxed.csv` was modified.**

| arm | target | scaffold | dG_separated | ddg | dSASA |
| --- | --- | --- | ---: | ---: | ---: |
| tight | apj | short | −42.698 | **−43.826** | 1552 |
| tight | apj | medium | −51.790 | **−52.935** | 1931 |
| tight | uor | short | −29.528 | **−29.528** | 1594 |
| tight | uor | medium | −32.505 | −32.505 | 1747 |
| loose | apj | short / medium | −44.214 / −52.349 | −45.297 / −53.530 | 1535 / 1870 |
| loose | uor | short / medium | −32.117 / −35.736 | −32.064 / −35.557 | 1560 / 1762 |

`consistent` in `natives.csv` is load-bearing, not decorative: for a native,
`motif_rmsd_relaxed` and `pep_shift` are the same quantity and must agree to three decimals.
All pass, and `motif_rmsd` is 0.000 throughout, as it must be — the native *is* the motif.

**1. No design beats its native, and all four cohorts agree.** Clean tight-arm rows:

| cohort | n | best | median | beat native |
| --- | ---: | ---: | ---: | ---: |
| i+1 apj (ring-restrained) | 59 | **+0.8** | +15.0 | **0** |
| i+1 uOR (gate exempt) | 28 | **−2.0** | +16.5 | 1 |
| 431 ssapp | 84 | **+1.0** | +14.9 | **0** |
| 431 amide | 54 | **+2.5** | +13.6 | **0** |

Two routes, two targets, four cohorts: **native-equivalent at best, never better.** That is the
project's headline result as it stands and it was invisible until the natives were scored. It
is not a failure — a cyclic, protease-resistant equivalent of the fragment is the point — but
nothing here may be reported as a "−43 REU binder" without the −43.8 beside it.

**2. The apj-vs-uOR gap is mostly the TARGET.** Before the reference, the two clean tight-arm
sets looked 2x apart at matched interface size — apj −27.6 dG median over 1623 Å² (−1.71 per
100 Å², n=68) against uOR −15.8 over 1590 (−0.93, n=41) — with no way to tell design quality
from uOR's known defects. The reference says it is neither: **uOR's own native scores 14 REU
worse** (−29.5 against −43.8) at a 3% *larger* interface, and referenced, the populations are
nearly identical (median +15.0 against +16.5). The D residue never explained the gap; it is one
residue of 1590 Å². This does not repair uOR's other defects (hotspots selected on the D model,
D-PHE106 inherited), so the accurate statement, replacing "uOR is uninterpretable" wherever it
appears: **uOR's interface scores are comparable to apj's; its motif definition is not.**

**One native per (target, scaffold, arm) — the scaffolds are different molecules.** apj `short`
is V101-E108 (8 residues), `medium` K100-L109 (10), `long` A99-K110 (12). **Measured, not
assumed: the 10-residue apj fragment beats the 8-residue one by 9.1 REU** (tight ddG −52.9 vs
−43.8) over 380 Å² more buried surface — so referencing a `medium` design against the `short`
native would have flattered it by ~9 REU, roughly two thirds of the apj-vs-uOR gap this work
set out to explain, and systematically, since the ssapp cohort is 40% `medium` (apj 244 of 494
rows, uOR 68 of 136). `natives.csv` therefore **accumulates** (merged on arm/target/scaffold) —
it was write-mode until 2026-12-29 and adding `medium` would have clobbered `short`. **`long`
is unscored**; no live cohort uses it.

### Why `RING_SS_CHI3_K` is 16.0, and how it was picked (2026-12-29)

How `RING_SS_CHI3_K` was settled at **16** — chi3 failures 7 → 5 (k=4) → 2 (k=8) → **0**
(k=16) and S-S 13 → 0 over the same 40 paired structures, with the k=16 omega reservation
later resolved in k=16's favour on the full 630 — is in **`STATUS-archive.md`, "Why
`RING_SS_CHI3_K` is 16.0"** (2026-12-29). Settled; do not re-sweep.

### The relax reader never gated the disulfide ring (2026-12-30)

`analyze_relax.py` gating neither S-S distance nor chi3 while `validate.py` gated both — the
second instance of the copied-threshold defect, now imported by reference and pinned by
`test_analyze_relax_gate_parity` — is in **`STATUS-archive.md`, "The relax reader never gated
the disulfide ring"** (2026-12-30). It moved that file's own ssapp selection 419 → 346 and did
NOT move the published 51.

### A paired "before" needs the WHOLE key (2026-12-30)

Why a before/after must be paired on the whole key `(relax_arm, target, scaffold, build_arm,
structure)` — anything less silently mixes build cells, and it produced a wrong baseline in one
sitting — is in **`STATUS-archive.md`, "A paired 'before' needs the WHOLE key"** (2026-12-30).
The rule it produced is live: **recompute the "before" with the same function.**

### The disulfide ring restraint worked, and the route still failed (2026-12-30)

Array 57499139 re-relaxed the 315 ssapp structures with the ring held at `RING_SS_CHI3_K=16`,
paired 630/630 against the unrestrained `2026-11-10_431-disulfide.FINAL`.

| geometry failure | unrestrained | ring-held |
| --- | --- | --- |
| S-S distance | 56 | **0** |
| chi3 | 103 | **0** |
| omega | 36 | **14** |
| self-contact | 141 | 150 |

**The k=16 omega reservation is resolved in k=16's favour.** The smoke test feared k=16 bought
chi3 by damaging omega (4 → 5 over 40 structures, `tight/medium_0035` regressing 23.4 → 46.9°).
At 630 structures omega failures went **36 → 14** and the median improved 15.00 → 11.69°. The
regression did not generalise; it was n=1 jitter. **`k=8` is not needed as a fallback.** Cost on
the 318 structures clean before *and* after: ddG median **+0.60 REU** (the smoke predicted +0.89).

Selection rose **51 → 62** clean in both arms. But re-reading *both* runs through the same
`analyze_relax` — the as-is-control rule, and the before run reproduces the published 51 exactly:

| | n | best vs native | median | beat native |
| --- | --- | --- | --- | --- |
| unrestrained | 51 | +0.95 | +13.11 | **0** |
| ring-held | 62 | +1.45 | +14.60 | **0** |

The ~1.5 median shift *is* the +0.60 protocol offset, so the restraint did not make binding
worse either. **It made the rings chemically valid without making them bind.** Chirality is not
a confound: `--no-chirality-gate` finds **0 of 630** unexpected D residues and returns the same 62.

### The column the selection ranks on is not the column it reports (2026-12-30)

`analyze_relax.py` justified reporting `dG_vs_native` but never ranking on it: *"the reference is
a per-(target, scaffold, arm) constant, so subtracting it cannot reorder rows within a cell."*
The constant half is true and was verified — `dG_separated − dG_vs_native` is exactly **−42.698**
on all 59 `apj_i1` rows. **The conclusion is false.** The selection does not rank on
`dG_separated`; it ranks on **`ddg`**, the Ddg filter at `repeats=1` that `interface.py` itself
calls *"single-shot and noisy"*, while `dG_vs_native` is built on InterfaceAnalyzer's
`dG_separated`. The two disagree on the same row — `ddg` −43.04 where `dG_separated` is −39.99 —
so **`dG_vs_native` does reorder the selection**, inside one cell as well as across cells.

It changes the answer. On the 431 ssapp half the raw-ddG top 5 is mostly `medium` designs at
**+9.5 to +11.5** vs native; referenced, the same cohort's best are `short` designs at **+1.4 to
+3.8** — because the `medium` native is itself far deeper (−52.9 vs −43.8), so a medium design
looks stronger on an unreferenced number while sitting further from the thing it has to beat.
**Ranking a cohort that spans scaffolds on raw ddG compares reference states.** The comment was
corrected rather than deleted; `scripts/choose_winners.py` prints both orderings wherever they
differ.

### Two silent bugs in `selected_sequences.py` (2026-12-30)

Two silent bugs in `selected_sequences.py`, both fixed, are in **`STATUS-archive.md`, "Two
silent bugs"** (2026-12-30).

### The self-contact gate is miscalibrated: it rejects 15% of experimental protein (2026-12-21)

`runs/5-analysis/2026-12-21_self-contact-calibration/`, `scripts/selfcontact_calibration.py`;
analysis only, no compute. Forced by three facts that did not fit: the i1 inputs sit at a
median 3.14 Å against a 3.0 Å line, the relax moves that median **0.073 Å** and flips a third
of the cohort, and the ring restraint left the self-contact count at 18 before and 18 after.

1. **The failures are not overlaps.** 92 of 130 fall within 0.2 Å of the line; the worst
   contact in the whole tight arm is **2.54 Å**. The gate was written for the archived set's
   0.64 Å self-intersections and nothing of that kind is left.
2. **Every single failure is C–O (96) or C–N (35). Zero are C–C.** And 74 of 131 are between
   residues **two apart** — local backbone/sidechain packing, not the ring folding through
   itself. The most common offender by far is a backbone carbonyl O against a Glu sidechain
   carbon at i+2.
3. **The same function rejects experimental protein.** Sliding 10-residue windows, measured by
   `validate.min_intra_distance` itself: 9v32 Fab H **8%** under 3.0 Å, 9v32 antigen A **17%**,
   apj receptor **10%**, minimum **2.66 Å**; **15% over all 1136 windows**.

**The cause is the atom-type split, not the constant.** `validate` splits N/O-to-N/O (2.6 Å,
they hydrogen bond) from *everything else* (3.0 Å), which gates C–O and C–N at the C–C
threshold; they do not pack like C–C. First percentile of experimental protein, by class:

| class | experimental p1 | designs p1 | designs median |
| --- | --- | --- | --- |
| C–C | 3.22 | 3.02 | 3.53 |
| C–polar | 2.81 | 2.63 | 3.05 |
| polar–polar | 2.30 | 2.30 | 2.82 |

**Proposed and NOT applied** — changing `validate.py`'s constants reshuffles every selection in
the project, so it is a decision, not a cleanup. A three-way split at those percentiles takes
design rejection from **148/336 (44%) to 61/336 (18%)** and false rejection of real protein
from **171/1136 (15%) to 39/1136 (3%)**: fewer real structures rejected, every genuine overlap
still caught, since no C–C contact in the cohort is below 3.02 Å. Per cell,
`apj_i1/short/loop7` 23% → 6% and `short/omega` 24% → 3%. **Deferring costs nothing**:
`analyze_relax.py` applies the gate to the `post_*` columns already on disk, not during the
relax, so this is a re-analysis and never a Rosetta re-run. Two caveats on the controls — they
are windows of **folded** protein, whose cores pack tighter than a 10-residue macrocycle needs
to, which makes them a floor ("this is physically normal") rather than a target; and the C–C
bucket contains sulfur, irrelevant for this amide-only cohort but needing its own class before
the thresholds are used on a disulfide route.

## The synthesis set: what leaves the cluster, and the control nobody built (2026-12-31)

The question that started this was "is there a recommended set from all four cohorts?" The
answer was **no**, and three things turned up on the way to making one.

**1. The recommendation had only ever covered one cohort of four.** "The picks" were nine
`apj_i1` designs in a Python literal inside `make_deck_both.py` — a slide builder owning the
project's deliverable. The other three cohorts were built, gated, relaxed, scored and put on
slides, and nothing had ever been picked from any of them. The registry is now
`scripts/collect_picks.py`; the deck imports `PICKS` from it. Same list, one owner.

**2. No PDB had ever been collected.** A pick was a row on a slide. Turning one back into a
structure meant knowing which of 22 chunk directories held it — and that a structure name is
**not unique across targets or arms**, so a bare `find` by file name returns the wrong file as
readily as the right one. `runs/6-deliverables/2026-12-31_synthesis-set/pdb/` now holds 20
files (10 structures × 2 relax arms) with md5s.

> **Which file is the structure.** Each chunk holds `complexes/` and `relaxed/` under the *same
> file name*, and they are **not** peptide-and-complex: both are receptor chain B plus peptide
> chain P with identical atom counts. `complexes/` is the relax **input** (the chunk's own
> `score.list` points at it); `relaxed/` is the output that `selected.csv` scored. Only
> `relaxed/` carries the `LINK` record for the head-to-tail bond, so reading the other one
> gives an **open chain** that scores a different omega and gains free termini — the exact
> failure `scripts/peptide_torsion.py` exists to catch. The collector ships `relaxed/`, records
> the input's path in the manifest, and **aborts** if an amide design arrives without a `LINK`.

**3. The i+1 sweep never built its own control.** The sweep varies the i+1 residue over 20
identities and **glycine is not among them** — `grep GLY-GLY` returns 0 rows in the i+1 run.
The unsubstituted parent, `VLGFIFPEGG`, exists only in the 431-amide cohort. So the sentence the
whole i+1 branch rests on, *"inserting a residue at i+1 buys something"*, has never had an arm
to be compared against. It is now a tier-1 pick, as a **control** — and the set is cross-cohort
because of it, not because the 431 cohort produced a better binder.

> **Do not quote the control as a win.** It scores **+0.55** vs native against the best
> insertion's **+0.75**, and that comparison is worthless as it stands: **best-of-31 against
> best-of-3**. The 431 cohort relaxed every passer; the i+1 cohort relaxed one representative
> per 1.0 Å cluster. Different sampling *units* at different *depths*. The medians run the other
> way — **+11.77** for the Gly peptide against **+2.71** for the Gln one — and are no more
> comparable than the bests. Nothing here establishes that Gly is better. It establishes that
> the comparison has never been made, which is the reason to make the peptide.

**And a counting error that ran through every table in this file.** What gets ordered is a
**sequence**; every count here is of **structures**. The rows clean in both arms are
**51 distinct peptides** (the row count was 200 when this table was built and is **223** since
the 2026-12-31 uOR re-relax; the uOR cohort rows below are superseded by it):

| cohort | clean rows | distinct peptides |
| --- | --- | --- |
| 431-amide | 51 | **4** — and 31 of the 51 are the same peptide |
| 431-ssapp | 62 | 11 (several differing only in cysteine chirality) |
| i1-apj | 59 | 21 |
| i1-uor | 28 | 15 |

The set itself has the same shape: **10 structures, 9 peptides**, because `VLGFIFPEqG` is picked
twice — `omega` and `loop7`. That is one tube and two predicted conformations, not two
compounds. `sequences_all_cohorts.csv` in the deliverable lists all 51, ranked on the one column
that *is* comparable across cohorts (the four share their native references exactly:
apj/short/tight is −42.698 in both halves).

### Keep disulfide, keep uOR (user decision, 2026-12-31)

Both routes had been excluded from the set — the disulfide against my own recommendation to
drop it, uOR as "parked." The user kept both. **They are in the set, not merely un-retired**,
because a route you keep and never make anything from is a route you dropped with extra steps.
`NOT_PICKED` is now empty and all FIVE cohorts are represented: 13 structures, 12 peptides.

| added | cohort | sequence | vs native | tier |
| --- | --- | --- | --- | --- |
| `short__ssapp__CYD-CYD__short_0043` | 431-ssapp | `CVLGFIFPEC` | **+1.45** | 2 — the other closure chemistry |
| `short__amide__DLEU-GLY__short_0008` | i1-uor | `SYNFFFRSlG` | **−1.97** | 4 — the second target |

**Neither caveat is weakened, and neither should be quoted as softened.** The disulfide is
still 0 of 62 against native. uOR's motif definition still rests on an alanine scan run against
a model carrying D-PHE106. What changed is the reading of what those caveats block:

- *Disulfide.* "The amide branch scores better" is a Rosetta claim about two chemistries that
  have never been compared in a tube — and the route's real costs, an oxidation step and
  reduction in serum, appear in no score in this repo. One compound makes the comparison;
  no amount of rescoring does.
- *uOR.* The D-PHE106 problem bears on the **motif definition** — on whether the right epitope
  was chosen. It does not bear on whether *this particular peptide* binds, which is a question
  about the molecule and is answerable without the scan being right. It is also the only
  sub-native design anywhere in the project, so it is the single measurement that could settle
  the uOR branch in either direction.

A deliberate non-choice worth recording: the ssapp cohort's top three sequences differ **only
in cysteine chirality** (`CVLGFIFPEC` +1.45, `cVLGFIFPEC` +2.08, `CVLGFIFPEc` +4.04). Adding
the second would test whether the D-Cys does anything. One disulfide was added, not two; that
is an expansion available for one line in `collect_picks.PICKS`.


## All four cohorts on one relax protocol, and the gate that hides the only wins (2026-12-30)

The 431 amide half was the last cohort still relaxed without the ring held. Array 57516297
re-relaxed its 232 structure-scorings at `RING_CST=1` and the hypothesis held: the selection
went **41 → 51**, the same size of rise as ssapp's 51 → 62 and the i+1 cohort's 64 → 71.

The 41 was not taken on trust. `analyze_relax.py` was re-run on the 11-13 dir with today's code
— the copy carrying the 2026-12-30 S-S/chi3 gate addition — and returned 41 rows, identical to
its published `selected.csv`. So **41 → 51 is one function on two structure sets**, which is the
project's as-is control rule, and the new gate provably cannot touch amide rows because they
leave the S-S columns empty.

**The repair is real but partial.** Closure 28 → 2 and omega 16 → 8, against the i+1 amide run's
18 → 0 and 4 → 0. Two closure and eight omega failures survive the restraint here. Do not
restate the i+1 result as though it generalised to every amide cohort; it did not, quite. Cost
was a median **+0.64** ddG, in line with ssapp's +0.60, and the as-is control block is the
number that matters: of 149 already-clean rows, 141 stayed clean for a median **+0.453**, with
motif drift and receptor clearance unmoved at +0.001 and +0.000. One row *improved* by 29.7, so
the restraint is not a uniform tax.

As predicted, **the binding verdict did not move**: best clean is +0.55 and 0 of 51 beat native.

### But 10 rows do beat native, and one gate holds all 10 out

Ten of the 232 rows score **below** their native fragment, best **−2.14**. None are in the
selection. Every one is excluded by the same gate — **`CLASH_ADDED`, a flat 3.0 Å added-residue
receptor clearance** — at values of 2.32 to 2.98, just inside the line. Four structures
(`ASN-GLY short_0003`, `_0006`, `_0031`, `GLY-GLY short_0049`) are below native in **both** arms,
so this is not single-arm noise.

Read the mechanism before calling it a bug: **these designs beat native because their added
segment contacts the receptor**, and contact at 2.3–3.0 Å is what the gate is written to reject.
The question is whether a flat 3.0 Å is the right line. `CLASH_ADDED` has **no polar carve-out**,
while the intra-peptide gate immediately beside it does — `INTRA_MIN` 3.0 with `INTRA_MIN_POLAR`
2.6, the comment giving the reason as *"N/O pairs may hydrogen bond"*. By the project's own
reasoning a 2.8 Å N–O contact is a hydrogen bond everywhere except against the receptor.

**Scope: 56 structure-scorings fail `CLASH_ADDED` and are clean on every other gate** — more
than the 51 selected. This is not a tail, it is the same class of open decision as
`runs/5-analysis/2026-12-21_self-contact-calibration/`, and it is **not settled**; nothing
downstream was re-gated on it. Note also that `CLASH_ADDED` and `CLASH_MOTIF` are literals in
`analyze_relax.py` rather than imports from `validate.py` like `INTRA_MIN` — the shape of the
2026-11-06 gate-parity defect, though no second copy has drifted yet.

### What was repointed, and two hardcodings removed

`choose_winners.py`'s `COHORTS[]` now points 431-amide at the ring-held run, so all four cohorts
are ranked off one protocol; the amide winner changed to `GLY-GLY__short_0009` (−41.7, +0.6).
`compare_cohorts.py` ran into
`runs/5-analysis/2026-12-30_cohort-comparison-ringheld/`, and its section 6 is now a cohort
comparison rather than a protocol comparison.

Two slide-and-script hardcodings went with it, both the same defect:

* **`compare_cohorts.py`'s section 6 footnote** was a sentence naming which runs were
  ring-restrained. It had gone stale three times, most recently still calling the amide half
  unrestrained hours after the re-run finished. It is now **derived** — `ring_held()` reads
  `RING_CST=1` out of each run's own `PROVENANCE`, verified on both polarities before use.
* **`make_deck_both.py`'s `COHORT_N`** was four literals under a comment claiming they were
  asserted against `winners.csv`. They were not — that file holds only the top 5, so there was
  nothing to assert against and the block was free to rot. It did: it said 41 on the day the
  cohort became 51. `COHORT_N` is now counted by importing `choose_winners.COHORTS`, so the deck
  and the winners list cannot disagree about which run a cohort is.

The deck also no longer claims uOR `short_0008` is "the only design in the entire project" to
beat its native. It is the only one in the **clean set of 200**; the 10 above are invisible on
that axis because they are absent from `selected.csv`, and a viewer cannot tell those two things
apart. The slide now says so.

## The two cohorts, side by side (2026-12-18)

`scripts/compare_cohorts.py`, run dir `runs/5-analysis/2026-12-18_cohort-comparison/`
(report.txt, summary.csv). Analysis only -- nothing was re-relaxed. The two tables were never
count-comparable, so the 431 selection was reduced by **the same script at the same 1.0 A
cutoff** the i1 branch used (`representatives_rescore.py`): **431 -> 222 basins, 162
singletons, 1.9x**, against i1's 1472 -> 336 (4.4x). The 431 relaxed every member, so a basin's
number is its representative's own relax result, not a re-run. Every rate below is reported in
both units; gates are imported from `analyze_relax.py` rather than restated.

**Per relaxed structure the i+1 cohort is not better — it is slightly worse** (22.5% clean vs
34.5% on amide/apj). The comparison that matters is per structure BUILT, where the sweep was
supposed to pay:

| amide/apj | built | selected | clean | per built |
| --- | ---: | ---: | ---: | ---: |
| 431 | 900 | 110 (12.2%) | 38 | **4.2%** |
| i+1 | 4200 | 1365 (32.5%) | 307 | **7.3%** |

**So the i+1 sweep is worth 1.7x end-to-end, not the 7-10x the build-stage gate suggested** —
2.7x at the build gate, half given back after the relax. Its real value is not yield: it is
**53 distinct clean conformations against 13** at equal interface quality (best/median ddG
−42.9/−29.9 over 53, against −40.5/−31.3 over 38). A 4x wider pick at equal score with i+1
chosen on chemistry is the result; "a better design" is not. Confounds, not averaged away: the
431 cohort is 73% `ssapp` (19.4% clean vs amide's 35.3%), and the 431 amide/apj basin row is
n=27 — never quote its percentages without that n. *(The "uOR is uninterpretable in both"
caveat of this era is withdrawn — standing decision 9.)*
## uOR: residues 102-107 are D-amino acids (2026-10-30, re-verified 2026-12-29)

The full investigation — the Coot provenance, the per-residue chirality measurements, what the
relax did and did not convert, and the arm-dependent gate counts — is in **`STATUS-archive.md`,
"uOR: residues 102-107 are D-amino acids"**. What stays live, and is all that is needed
downstream:

- Residues 102–107 of `uor_complex.pdb` are **D**, a Coot artifact labelled with L names.
- The relax converted 5 of 6. **D-PHE106 survives** in both relaxed scaffolds and the relaxed
  complex, reaching ~98% of uOR designs. Standing decision 1 is therefore **not** a chirality
  repair for uOR, and must stop being described as one.
- Chirality is a **measurement, not a gate** (standing decision 9) precisely because this one
  residue is inherited, unfixable by any design choice, and fires unevenly across build arms —
  gating on it measured the target and biased the arm comparison.
- The uOR **motif definition** still rests on a flex ddG scan of the D model (standing decision
  5), so uOR hotspot numbers are not comparable to APJ's.

## The archived design set: 0 of 311 complexes are geometrically clean (2026-10-30)

Why all 311 pre-2026-10-30 complexes are chemically invalid, measured rather than asserted, is
in **`STATUS-archive.md`, "The archived design set"** (2026-10-30), and in `cyclize/ARCHIVE.md`.

## Scoring a closed design

How a closed design is scored — and the headline that **a rescored number is not comparable to
a number lifted from `score.sc`** (`ssapp` +10.61 REU mean, `amide` +4.06), and that reading a
cyclic pose naively gives a silently wrong `rama_prepro`, wrong at exactly the turn residues —
is in **`STATUS-archive.md`, "Scoring a closed design"**, with the mechanics in
`cyclize/README.md`. Implementation: `scripts/rescore.py`.

## Interface scoring

The interface-scoring rewrite — `scripts/interface.py`, its three default-on fixes, and why
every number it produces moved — is in **`STATUS-archive.md`, "Interface scoring"**
(2026-10-30). `dG_separated` and `dSASA_int` as quoted everywhere in this file come from it.

## Results — the original 55-variant grid (archived; read the invalidation above first)

The original 55-variant grid's results are in **`STATUS-archive.md`, "Results — the original
55-variant grid"**. Read the invalidation above first: these are pre-2026-10-30 numbers and
none of them should be quoted.

## Recommendations and target triage (2026-10-30, still current)

**APJ is the lead target.** One defect rather than two, a structurally sound input (AlphaFold3
model, 0 inverted residues, clean scaffolds), and roughly twice uOR's hotspot signal (**10
hotspots / 26.2 REU** against 8 / 13.6). Fix the pipeline where a clean result is
interpretable, then apply it to uOR. Standing caveats that do not block this: the apj input
carries the 5VBL construct's five mutations including **W261K at the W6.48 toggle**, has no
ligand modelled, and the CDR1 contribution (R27 + Y33, 5.6 REU) is unrecoverable by any
CDR3-only macrocycle. apj is the better target, not a clean one.

**uOR is KEPT but deprioritised** (user, 2026-12-31), behind both defects, on the least
reliable input in the project, with everything that selected it as a target downstream of the
chirality error. **Keeping it is not resuming it.** What was kept is the branch and one
compound — `SYNFFFRSlG`, the only sub-native design in the project, now in the synthesis set.
A uOR *rebuild* is a separate and much larger decision, and if it is taken the order is:
**re-decide whether the target is worth it** → repair D-PHE106 → re-excise scaffolds →
rebuild. The decision point is first and it is a real one, because it has to be made on
hotspots known to be measured wrong. Do not let a uOR rebuild drift past that fork unnoticed.

The cheap move is the one already taken: **that single peptide is the measurement that informs
the fork.** The D-PHE106 problem bears on which epitope was chosen, not on whether this
molecule binds, so the assay result is interpretable with the defect unrepaired — and it is
roughly the only uOR number that is.

**"Replace the closure protocol with `simple_cycpep_predict`" is no longer the
recommendation.** It was written when 0-of-311 had no mechanical explanation; it now has one
(the anchor junction plus free omega), and the fix was two edits rather than a port. What
remained open from that list — **constrain the closure carbonyl oxygen**, not just `C–N`, and
**restrain omega through the relax** — is **done as of 2026-12-18** (`--ring-cst`). The
carbonyl needed its **`O=C–N` angle** constrained, not an O···N distance: on the collapsed
structures `C–N` is a healthy 1.33 Å and omega is 180°, while the angle falls to a median 78°.
The remaining piece is narrower than recorded: the MoveMap still freezes motif backbone at
`bb="0"`, so a constraint cannot act *inside* the motif — it acts on the added residues and the
closure, which is where the damage was.

## flex ddG alanine scans

The flex ddG alanine scans (TROP2, CLDN18, CLDN6, APJ, uOR — all complete) are in
**`STATUS-archive.md`, "flex ddG alanine scans"**, including the permanent caveat on `uor_nb`:
it was run on the model whose residues 102-107 are D-amino acids and was deliberately not
re-run, so its 8 hotspots / 13.6 REU are not comparable to `apj_nb`'s 10 / 26.2.

## Open questions and known problems

Two long-standing route decisions **closed on 2026-12-31** and are no longer open: *keep
disulfide* (I had recommended dropping it) and *keep uOR*. Both are in the synthesis set with
their caveats unchanged — see the 2026-12-31 section above. What remains open are gates, not
routes.

- **Is `CLASH_ADDED` at a flat 3.0 Å the right line?** (2026-12-30.) It is the single gate
  excluding all 10 rows of the ring-held 431 amide run that beat their native fragment, and it
  alone rejects **56** scorings that are clean on every other gate — more than the 51 selected.
  It has no polar carve-out, unlike the intra-peptide gate beside it (`INTRA_MIN` 3.0 /
  `INTRA_MIN_POLAR` 2.6, *"N/O pairs may hydrogen bond"*). Deciding it needs the same treatment
  the self-contact gate got in `runs/5-analysis/2026-12-21_self-contact-calibration/`: look at
  what the sub-3.0 Å contacts actually are, polar or not, before moving a threshold. **Open, and
  nothing downstream has been re-gated on it.**
- **Should the grid be closed?** (2026-12-31.) Three enumerated variants were never built in a
  valid generation, dropped by `--max-variants 3` and the default `--seeds` rather than by any
  measurement: the all-D disulfide **`DCYD-DCYD`**, and the amide seeds **`DPRO-PRO`** and
  **`DALA-GLY`**. Cost is one build cell each. Against it: `DPRO-GLY` is now measured dead on
  ring geometry, so `DPRO-PRO` is a poor bet, and the three built Cys pairs already span the
  chirality axis. **Open, and nothing says the omitted three would have helped** — only that no
  one looked.
- **Hotspot coverage is 60–78%.** No CDR3-only macrocycle recovers the CDR1/CDR2 contribution —
  APJ loses R27 + Y33 (5.6 REU), uOR loses E54 + L32 (3.0 REU); APJ is the worse case. Expect
  the macrocycles to be substantially weaker binders than the parent nanobodies however
  faithfully the motif is transplanted.
- **Whether APJ's R27 + Y33 contact the same receptor surface as the CDR3 tip.** This decides
  how much affinity a CDR3-only macrocycle can retain. Open, unstarted.
- **The RNG seed is the variant's position in the task file, so resubmitting can silently rerun
  the identical trajectory.** `slurm.run_task` computes `seed = first + i + 1` and
  `runner.command` passes `-constant_seed -jran $((1000 + seed))`, making Rosetta fully
  deterministic. The intent is that each variant keeps a distinct stream however the file is
  chunked; the side effect is that **the same variant at the same position in a later
  submission reproduces its output bit-for-bit**. This bit once, 2026-10-29: uOR's retry and
  `rm_lower`-rerun task files (`20261029-113412.txt`, `20261029-131905.txt`) open with the
  identical eight entries, so those eight came out 50/50 byte-identical and looked like a
  failed rerun. They were not — distinct inodes, genuinely recomputed, identical because seed
  and sampling were both unchanged; apj escaped only because its retry file omits
  `long__ssapp__CYD-CYD` and shifts everything after it. **Useful accident: those eight are the
  project's one properly paired pre/post comparison**, and with the seed held constant and only
  the protocol differing the output was bit-identical, which independently confirms that the
  `ssapp` terminus bug changed scores and not sampling. Conversely apj's pre/post comparison is
  the confounded one — every apj variant was reseeded. **If you want a controlled comparison,
  pin the seed deliberately; if you want an independent sample, change the ordering. Recording
  the seed per variant in `tasks/submissions.tsv` would make this paired on purpose rather than
  by accident.**
- **The `ssapp` phantom terminus, fixed 2026-10-29.** `build.xml` emitted `rm_upper`/`rm_lower`
  unconditionally, so an `ssapp` protocol removed `LOWER_TERMINUS_VARIANT` from residue 1 and
  then closed the ring through S-S instead, leaving residue 1 with nothing bonded to its N;
  Rosetta scored its rama at phi = 0 and invented ~**+10 REU** of unreal geometry (9.993 on
  `long__ssapp__CYD-CYD`). The movers are now guarded on closure chemistry (`build.py`,
  `strip_termini`) and all 25 disulfide variants were resubmitted the same day (arrays
  **50171634** apj / **50171636** uor). **Measured: the bug moved scores, not geometry** —
  psi(1) shifted +3.18° on apj (−8.64 → −5.47) and −3.48° on uOR against a within-variant
  spread of ~100°, and S-S distance by ≤0.01 Å. Yields barely moved (apj ssapp 232 → 240, uOR
  197 → 194, ssmut 50 → 50), so the validation filters are insensitive to it. Pre-fix
  structures kept under `<target>/output_prebug/`.
- **`total_score` varies by ~5000 REU across the archived interface set** (−175 to +4904 in
  `apj_i1/interface/interface.csv`, several of the dG top-6 above +3200 — the headline
  `short__amide__DGLU-GLY` at +3364), which looked like it must corrupt the dG ranking.
  **Checked: `corr(dG_separated, total_score) = −0.04`** across all 142 apj structures, so a
  `total_score` filter is not the right guard — filter on geometry instead. It is also not
  scaffold-specific: median `total_score` by scaffold/route runs 997–1533 across all six
  combinations while individual structures span −175 to +5375, and `ssapp` is consistently
  lower-strain than `amide` at every length. The strain was later sourced to intra-peptide
  `fa_rep` from self-intersection. Question closed.
- **One interface row is certainly junk: `apj_i1 long__amide__DALA-GLY__c01`** — `dG_separated`
  **−100.4** with `ddg` **+69.8** (inconsistent signs) at `total_score` +4489 and
  `dG_dSASA_norm` −5.2 against −1.8 or shallower for everything else, while its sibling `__c00`
  scores a normal −2.8. Exclude it; do not treat it as the best binder in the project.
- **`ssmut` produces a strained disulfide** (1.70 Å S-S against 2.05 ideal, chi3 164°) because
  the motif is pinned and the backbone cannot move to accommodate the bond. Only uOR/short
  qualifies for the route at all (terminal Cb-Cb **4.25 Å** relaxed; the other five are
  5.57–6.20). `ssapp` is **not** the clean comparator this was once compared against — across
  the archived set its S-S runs a median **2.28 Å** and as high as **5.82** with |chi3| outside
  the gauche window in 43 of 74 — so pinning is not established as the cause. Since 2026-11-13
  `ssmut` emits **`Disulfidize`** (`protocol.ssmut_disulfidize`, default on, ssmut only), which
  validates against native disulfide 6D geometry (`match_rt_limit`) instead of forcing, with
  `min_loop` emitted as the real separation (its default of 8 would silently reject the 1↔8
  ring that is the only case ssmut is offered for) and `set1`/`set2` confining the search to
  the route's own pair. Pinned by `test_ssmut_validates_its_disulfide`. **MEASURED 2026-12-29 —
  the expectation was wrong and this route is dead**; see "`ssmut` is a dead route" above for
  the numbers. The corollary already recorded here is now the explanation: **`ssmut` appends
  nothing and samples nothing, so its three geometry-test arms are the same run three times**
  (omega_max_dev 21.92 in all three), as were the smoke's ten structures.
- **Seed handedness costs real yield.** D-Pro cannot be a GenKIC pivot and keep its chirality,
  and moving the pivot off it stops closure entirely, so wrong-handed solutions are filtered
  after the fact rather than prevented. Amide passes 42–54% of closed structures.
- **Input provenance.** uOR is a Coot-built model; APJ is an AlphaFold3 model carrying the 5VBL
  construct's five mutations including W261K at the W6.48 toggle. Neither receptor has a ligand
  modelled. Details in `prep/nanobody_gpcr_prep.md`.
## Resuming from a fresh session

**Read in this order: "Read this first" at the top of this file, then `cyclize/runs/README.md`,
then `cyclize/ARCHIVE.md`.** `inputs/` and `output/` are gitignored; `inputs/` is regenerable
with `cyclize setup <target>` (deterministic).

```bash
cd cyclize && /home/groups/possu/miniconda/bin/python3 tests/test_cyclize.py   # ~2 s, no Rosetta
# bare `python3` is /usr/bin/python3, which has no numpy -- the same trap relax_rescore.sbatch
# documents. It must also be run FROM cyclize/: the fixtures are relative paths (../9v32_complex.pdb).
sacct -j 50326999,50319161,50395153,51808648,52280090,52281659 \
      --format=JobID,JobName%14,State,Elapsed      # the chain, all done
```

**Two readout traps.** `State=COMPLETED` on a `geom_test` task does not mean it built anything
— 50321818 exited 0 from 24 crashed tasks, so always confirm with `grep -h "structures
produced\|valid" cyclize/logs/geom_test_*.out`. And a `valid` count from those logs or from a
`result.csv` is **not** the production verdict: it checks no motif RMSD, no receptor clash, no
handedness and no chirality. For the real verdict run `rescore_geom_test.py` over the tree,
which is what produces `rescore.csv`.

### Priority list

1. ~~Read the chi3 k sweep, then launch or abandon the ssapp cohort.~~ **done 2026-12-30: k=16,
   cohort submitted as array 57499139** (36 chunks, 630 scorings, `--time=06:00:00`); k=16 is
   the only round meeting the pass condition, chi3 0/40 with no clean→bad flip. Read it with
   `bash scripts/finish_relaxcst.sh` against `runs/4-results/2026-11-10_431-disulfide.FINAL`
   (paired 630/630 by construction), watching omega (the reservation in the state table). Then
   the real decision: **does disulfide survive into this generation?** Its best unrestrained
   row was +1.0 REU vs native with 0 of 84 clean structures beating it; if the ring restraint
   does not move that, drop the route rather than carry it.
2. ~~`ssmut` since the `Disulfidize` swap~~ **done 2026-12-29, route is dead** — see above.
3. ~~Collect and read the ring-restrained relax (56631321)~~ **done**, and the same chain was
   run by hand for the uOR cohort (collect → `peptide_torsion.py` → `analyze_relax.py --no-
   chirality-gate` → `selected_sequences.py`; **no** `compare_relax_protocols.py` — that run's
   representatives are not a subset of the gated run's and the two uOR tables must not be
   merged). Kept for the command: `bash scripts/finish_relaxcst.sh`, which refuses to run on an
   incomplete array (a partial `--collect` writes a short `relaxed.csv` that looks finished)
   and then does collect → compare → torsion → analyze → sequences → `compare_picks.py`. No
   Rosetta.
4. ~~Score the native references~~ **done 2026-12-29**, `short` + `medium`, both targets and
   arms; it changed two conclusions (see "The native reference"). `long` is unscored and
   unused.
5. **Decide the self-contact thresholds** (`runs/5-analysis/2026-12-21_self-contact-
   calibration/`): proposed, measured, deliberately **not applied**, because it reshuffles
   every selection in the project. Re-analysis only, no Rosetta; numbers in the i+1 cohort
   section above.
6. ~~Restrain omega and the closure through the relax.~~ **Done** — `interface.ring_cst_lines`,
   smoke in `runs/smoke-tests/2026-12-18_ring-restraint-validation.SUPERSEDED/`, production run
   above. Kept as the cross-reference: the damage was the `O=C–N` angle collapsing to a median
   78°, not the bond.
7. **Decide whether sidechain restraints are needed.** The `tight` arm restrains motif **CA**
   at 0.1 Å, not sidechains. If the readout shows designs buying dG through sidechain motion
   with the backbone pinned, sidechain restraints are the next step.
8. **Add a chirality check to the prep pipeline** (`prep/nanobody_gpcr_prep.md`) — the gap that
   let the uOR D residues reach an alanine scan and two full design sweeps.
9. **Repair D-PHE106** before any uOR rebuild (standing decision 1's amendment). Not urgent,
   since a uOR rebuild is not scheduled, but it must come before one.
10. **Make `run_task` seed explicitly** instead of by task-file position
    (`cyclize/cyclize/slurm.py:143`), and record
    the seed in `tasks/submissions.tsv`.
11. `design_i2` and the APJ CDR1/CDR3 surface question, both unstarted.

**Closed, so that they are not reopened by accident:** motif drift (there was none — pinned
RMSD is 0.00 everywhere); whether GenKIC can physically close these rings (**yes** — 54–78% of
amide builds close to valid geometry with the junction pinned and `omega_trans` on, so **the
`i+j=209` register is not the problem and does not need revisiting**); whether the disulfide
routes are broken (they are not, the gate was — `ssapp` was 315 of the 431 selected); replacing
the uOR input model (superseded by designing against the relaxed structures); re-running the
`uor_nb` scan (standing decision 5); and `run_geometry_test.py`'s loose `valid` column (fixed
with gate parity).

## Repo hygiene

> *Not ours, noted so it is not mistaken for part of this chain: array **50337408**
> `reloop_turns` (10-30, task 3 TIMEOUT at a 3 h wall) belongs to
> `/scratch/users/bvbell/thioether_new_dataset/relooping`, not to xlink.*

Everything is in `$SCRATCH`, purged at 90 days of no modification, so the git remote
(`git@github.com:bvbell/Xlink.git`) is the durable copy. **Everything is committed and pushed
as of 2026-12-31**: `fix/gate-parity` fast-forwarded into `main` (26 commits, `main` at
`00cf889`), the branch was deleted local and remote, and the working tree is clean. Confirm
with `git status` and `git rev-list --left-right --count main...origin/main` rather than
trusting this paragraph.

**What the remote does NOT hold: structures.** `.gitignore` keeps `*.pdb`, `relaxed/` and
`complexes/` out of git by design — 1.35 GB in the four ring-held runs alone. That includes the
26 handover PDBs in `runs/6-deliverables/2026-12-31_synthesis-set/pdb/`; git has their md5s in
`manifest.csv` and the `collect_picks.py --copy` line that rebuilds them from tracked sources.
If those files must outlive the 90-day purge as files, copy them to `$OAK`. The distilled
tables, the prose and the scorefiles are safe in the remote.

Committed: the `cyclize` package and both target configs, the scaffolds, both complex PDBs, the
`apj_nb`/`uor_nb` alascan summaries and plots, `prep/`, `scripts/`, `flexddg/cldn6_9v32fab/`,
and the raw Coot / AF3 input models `prep/nanobody_gpcr_prep.md` cites as provenance. **Corrected
2026-12-30:** this said job 50216944's outputs in `cyclize/scripts/relax_iface/` are tracked
despite `.gitignore:54`. **That directory no longer exists** — it was deleted in `b431d16`
("Fix the amide relax, reorganise run outputs"), and all that survives on disk is the nine job
logs `cyclize/logs/relax_iface_50216944_*.out`. Those `score.sc` files really are the only
record of the as-is/relax comparison, so recover them from git rather than assuming they are in
the tree: `git show b431d16^:cyclize/scripts/relax_iface/<variant>__{asis,relax}/score.sc`
(verified readable 2026-12-30). Trajectories under
`*/output/` (~6 GB) and the per-variant geometry-test artifacts are gitignored and regenerable;
each run dir's `result.csv`, `score.sc` and `PROVENANCE` are **not** cheaply regenerable and
are the record of the readout.

**Purge exposure, re-measured 2026-12-30.** `cyclize/runs/` is **4.0 GB** and the whole
project 24 GB against a SCRATCH quota of 100 TB at **1%** use: no space pressure, and **nothing here should be
deleted** (`runs/README.md`: nothing is ever deleted; purge is the intended lifecycle). The
risk runs the other way — the deliverables sit on a purged filesystem. Oldest files by run:
`1-inputs/2026-10-30_relaxed-complexes-and-scaffolds/` 2026-10-30 (purges from **~2027-01-28**,
and it is the root of the entire chain), `4-results/2026-11-10_431-disulfide.FINAL/` 2026-11-10
(~2027-02-08), `2-builds/2026-11-13_i1-sweep/` 2026-11-13 (~2027-02-11).
`motif_scaffold/runs_prod/` was last written 2026-10-22/23 (~2027-01-20), is untracked, and is
not regenerable without re-running RFdiffusion. (Checked 2026-10-29: the 512 rows of
`scores_prod.csv` correspond 1:1 to 512 PDBs in `runs_prod/`, plus 1024 trajectory frames under
`runs_prod/traj/`, so that scored set is intact and nothing was lost. `outputs/` holds only a
hydra log directory, which is why it looks empty.) **Copy the `.FINAL` runs, the relaxed inputs
and `motif_scaffold/runs_prod/` to `$GROUP_HOME` or Oak** — but as of 2026-12-30 **there is
no obvious landing place**: `$GROUP_HOME` is at **98%** of 1 TB, `$OAK` at **95%** of volume
and **92% of its inode quota**, and `$HOME` at 92% of 15 GB. Pushing to the git remote covers
code and documentation but not the 4 GB of run output. **This is an unresolved exposure and a
decision for the user, not something to arrange quietly.** Do not, under any circumstances,
touch files to defer the purge — that is an account-termination offence under
`/etc/agents/AGENTS.md` rule 4.

Rosetta: use `ml rosetta/3.14` for anything you run; `/home/groups/possu/Rosetta` is an older
checkout kept for reading source, offline docs and integration tests.
