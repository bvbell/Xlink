# `runs/` — all data, organised by what each directory IS

Code lives in `../scripts/`, `../cyclize/`, `../bin/`, `../tests/`. **Data lives here and nowhere
else.** Reorganised 2026-12-29: this used to be 31 flat `<date>_<stage>_<jobid>` directories whose
role you could only learn by opening them. Now the role is the path.

```
runs/
├── 1-inputs/      what the pipeline starts FROM          (14M)
├── 2-builds/      structures come OUT of here           (408M)
├── 3-gates/       which structures survive                (5M)
├── 4-results/     relaxed + scored — THE ANSWERS         (1.9G)
├── 5-analysis/    no Rosetta: CSV in, prose out         (164K)
├── 6-deliverables/ what LEAVES the cluster                (14M)
├── smoke-tests/   protocol checks, never results         (43M)
└── archive/       runs that are not an answer           (777M)
```

**Read `1 → 2 → 3 → 4` as the pipeline**; each numbered stage consumes the one before it. If you
want a number to quote it is in `4-results/`, and the status suffix says whether to trust it.
`5-` reads those tables, and `6-` is the handover: the structures someone outside this directory
tree is meant to receive.

## 1-inputs/ — what everything starts from

| directory | what |
| --- | --- |
| `2026-10-30_relaxed-complexes-and-scaffolds/` | CA-restrained relax of both input complexes, plus the excised scaffolds. **The root of the whole chain.** Array 50326999 |

## 2-builds/ — GenKIC output, the structure factories

| directory | what |
| --- | --- |
| `2026-10-30_main-cohort/` | the 431-cohort build. 3750 structures, post-fix. Array 50395153 |
| `2026-11-13_i1-sweep/` | the i+1 build. 8400 structures, amide only, 21 swept identities. Array 52281659 |
| `2026-10-30_pre-fix-baseline/` | **pre-fix baseline**, 285 structures, 0 valid. Kept on purpose as the "before" for the geometry fixes — not void, not superseded. Array 50344068 |

## 3-gates/ — which built structures survive

| directory | what |
| --- | --- |
| `2026-11-06_main-cohort/` | production gate over the 431 build, pinned-residue fit. 3750 rows |
| `2026-12-16_i1-sweep/` | production gate over the i+1 build. 8400 rows. Job 55973355. Ran inside an interactive allocation, not a job — `sbatch` was refusing everything with `MaxSubmitJobsPerAccount` that day |

## 4-results/ — relaxed, scored, ranked. THE ANSWERS

| directory | state | what |
| --- | --- | --- |
| `2026-12-18_i1-short-ring-restrained.FINAL/` | **FINAL** | **BOTH targets**, `short` only, ring restrained. 392 scorings = 196 representatives x 2 arms (apj_i1 158, uor_i1 38). 71 clean basins: apj 59, uOR 12. Array 56631321. **The deck and figures moved OUT of here on 2026-12-31** to `6-deliverables/2026-12-31_synthesis-deck/` — they described two run dirs and four cohorts while this directory's CSVs describe only this one, which made a cross-cohort deck look like this run's output. This dir is now measurements only |
| `2026-12-29_i1-uor-no-chirality-gate.FINAL/` | **FINAL** | uOR only, **same ring-restrained protocol**, but selected with the chirality gate exempt: 92 representatives x 2 arms against the 38 the run above got. **Replaces the uOR half** of it. 184 rows, 0 errors; **28 clean basins** (loop7 18, omega 10), best tight-arm ddG -31.5. Arrays 57440287 + 57440288; chunk 7 re-run as 57441542. Read with `analyze_relax.py --no-chirality-gate` or everything is rejected on inherited D-PHE106 |
| `2026-12-31_431-uor-no-chirality-gate.FINAL/` | **FINAL** | **the 431 cohort's uOR half, BOTH routes, chirality gate exempt.** Array 57582182, 130/130, 500 scorings, 0 errors. Exists because standing decision 9 ("chirality is a measurement, not a gate") was an opt-in flag until 2026-12-31 and never reached the 431 cohort: **176 uOR structures were never relaxed and BOTH uOR omega cells were zeroed** (amide 0 of 42, ssapp 0 of 112). Same ring-held protocol as the two runs below, so geometry is comparable. **Selection: uOR 11 → 34 clean; uor-disulfide best +16.48 → +1.31, uor-amide +0.71 → −0.66, and in both the best design is an omega one.** **REPLACES the uOR rows of both 431 runs below** — `choose_winners.COHORTS` makes those two apj-only. Not a superset; never merge. **FastRelax is unseeded, so this is a fresh draw, not a re-measurement** (136 shared rows: median +0.245, p05/p95 −6.82/+10.37). Read the within-run arm gap, not the before/after — see `PROVENANCE` |
| `2026-12-30_431-ssapp-ring-restrained.FINAL/` | **FINAL**, apj half only | the 431 ssapp half re-relaxed with the ring held (`RING_CST=1`, `RING_SS_CHI3_K=16`). Array 57499139, 36/36, 630 rows, 0 errors — exactly the 630 keys of the run below, so `compare_relax_protocols.py` pairs 630/630. **The restraint worked: S-S 56 → 0, chi3 103 → 0, omega 36 → 14, cost +0.60 REU; selection 51 → 62.** **0 of 62 beat native** (best +1.45 vs +0.95 unrestrained) — but that 62 counted 8 gated uOR rows, and **as of 2026-12-31 only the apj 54 are read from here**; the uOR half is superseded by the run above. Supersedes the run below as the sound disulfide protocol; read `compare_vs_unrestrained.txt` then `analysis.txt` |
| `2026-11-10_431-disulfide.FINAL/` | FINAL | 431 cohort, ssapp half, **ring NOT restrained**. 630 rows. Still the paired "before" for the run above; unrestrained it leaves 28/315 S-S distances and (on the 40-structure smoke subset) 7/40 chi3 outside gate |
| `2026-11-13_431-amide.FINAL/` | SUPERSEDED 2026-12-30 | 431 cohort, amide half, ring constraints **scored but not restrained**. 232 rows, 41 clean. Superseded by the ring-held re-relax below; **do not delete** — it is the paired "before". The directory still ends `.FINAL`: renaming it would orphan the path as written in four `PROVENANCE` files, which are records of what was run and are not rewritten. Status here, not in the suffix |
| `2026-12-16_i1-unrestrained.SUPERSEDED/` | SUPERSEDED | the unrestrained i+1 relax, 672 rows. Superseded for `short`, **but do not delete it** — it is the paired "before" the ring-restraint result is measured against, and the only relax covering `medium` |

**`2026-12-30_431-amide-ring-restrained.FINAL/` — array 57516297, 16/16, 232 rows, 51 clean.**
The last cohort that had not been re-relaxed with the ring held, so as of 2026-12-30 **all four
cohorts share one relax protocol**. Selection **41 → 51**, with the 41 recomputed by today's
`analyze_relax` and reproduced exactly. Closure 28 → 2 and omega 16 → 8 — a repair, but not the
clean sweep the i+1 amide run got; self-contact unmoved, as expected. Cost median +0.64 ddG.
Binding verdict unmoved: best +0.55, 0 of 51 beat native. **Read its `open:` block before using
it** — 10 rows DO beat native (best −2.14) and all 10 are held out by one gate, `CLASH_ADDED` at
a flat 3.0 Å with no polar carve-out, which alone rejects 56 otherwise-clean scorings.

## 5-analysis/ — analysis, almost all of it Rosetta-free

Cheap and re-runnable from the tables they read (the one exception is `2026-12-29_native-reference/`, which runs Rosetta four times to produce the reference constant everything else subtracts). Details in `5-analysis/README.md`.

| directory | question | state |
| --- | --- | --- |
| `2026-12-18_cohort-comparison/` | is the i+1 sweep better than the 431 cohort? | **SUPERSEDED by `2026-12-30_cohort-comparison/`** — closed: **1.7x end-to-end**, not 7x. Read before quoting any count across the two branches |
| `2026-12-30_cohort-comparison-ringheld/` | the same, with **all four cohorts ring-held** | closed, **supersedes `2026-12-30_cohort-comparison/`**, which read the unrestrained amide half and so compared two protocols under a cohort-comparison header. Section 6 is now a genuine cohort comparison, and its footnote is **derived** from each run's `PROVENANCE` rather than restated |
| `2026-12-30_cohort-comparison/` | the cohorts on one unit, against the then-current runs | **SUPERSEDED by `-ringheld`** — kept because it is the last read of the unrestrained amide relax, which the earlier deck cited. closed, **supersedes `2026-12-18`** (which read two since-superseded runs). End-to-end yield, the rate to judge the branches on: 431 amide/apj **4.2%** clean-per-built against i+1 amide/apj **9.3%**. Also fixed a hardcoded footnote that asserted both cohorts were CA-only — two of the three inputs are now ring-held, so a cohort that "looks undamaged" there may simply have been restrained |
| `2026-12-30_cohort-winners/` | who wins each cohort, on one rule? | closed, **re-run 2026-12-30** after the amide cohort was repointed to its ring-held run (winner changed to `GLY-GLY__short_0009`, −41.7, +0.6). Top 5 of each of the four cohorts (`scripts/choose_winners.py`), gate = the cohort's own `selected.csv`, rank = `analyze_relax`'s `(ddg, torsion)`. **uOR `DLEU-GLY__short_0008` at −2.0 is the only design in the CLEAN SET (200 across four cohorts) that beats its native** (basin 24) — a flag, not a recommendation. Produced the finding that **`dG_vs_native` DOES reorder the selection**: the ranking column `ddg` is a different, noisier estimator from the `dG_separated` the reference is built on, and on the ssapp half the two orderings share no top-5 member |
| `2026-12-29_native-reference/` | what are the dG numbers measured against? | closed, and it moved two conclusions. **Nothing here had ever scored a native**, so every REU figure was unreferenced. Tight-arm native ddG: apj **−43.8** (`short`) / **−52.9** (`medium`), uOR **−29.5** / **−32.5**. **All four cohorts now referenced and none beats its native** (best +0.8 / −2.0 / +1.0 / +2.5) — so the raw apj-vs-uOR gap was mostly the *epitope*. `medium` matters: the 10-residue fragment beats the 8-residue one by **9.1 REU**, and the ssapp cohort is 40% `medium`. `long` unscored, unused. Holds Rosetta output despite living here — the one exception, because it produces a reference constant, not a result |
| `2026-12-21_self-contact-calibration/` | is the self-contact gate calibrated? | **OPEN DECISION** — no; it rejects 15% of experimental protein windows. Three-way atom split proposed, **not applied**. Read `report.txt` before quoting a self-contact pass rate |

## 6-deliverables/ — what leaves the cluster

Added 2026-12-31. Not a measurement: structures plus the manifest that says which they are and
why. Details in `6-deliverables/README.md`.

| directory | what | state |
| --- | --- | --- |
| `2026-12-31_synthesis-set/` | the picked designs as files: **13 structures, 12 distinct peptides, all five cohorts**, relaxed complexes in both relax arms, md5s in `manifest.csv`. Plus `sequences_all_cohorts.csv`, all **51 distinct peptides** in the 200-row clean set | **FINAL, current.** Built by `scripts/collect_picks.py`, which is also the pick registry — `make_deck_sets.py` imports `PICKS` from it rather than carrying its own |

Three findings came out of building it, and all three change how the earlier tables read:

- **The recommendation had only ever covered one cohort of four.** The other three were built,
  gated, relaxed, scored and put on slides, and nothing was picked from any of them. All four
  contribute as of 2026-12-31 (user: keep disulfide, keep uOR), and the script prints per-cohort
  coverage so a silent gap cannot reopen.
- **223 clean rows are 51 distinct peptides** (200 until 2026-12-31, when the uOR re-relax added
  23). `431-amide`'s rows are **four** sequences, 31 of them the same one. What gets ordered is a
  sequence; a count of structures overstates it.
- **The i+1 sweep never built its own control.** The sweep varies the i+1 residue over 20
  identities and GLY is not among them — 0 `GLY-GLY` rows in the i+1 run. The unsubstituted
  parent `VLGFIFPEGG` exists only in the 431-amide cohort, and is now a tier-1 pick for that
  reason. Its **+0.55** vs native is ahead of the best insertion's **+0.75**, and that is
  **not** a result: best-of-31 against best-of-3, across cohorts that sampled different units
  (every passer vs one per 1.0 Å cluster) at different depths. The medians run the other way.

## smoke-tests/ — protocol checks, never a result

**Nothing here is evidence about a design.** These answer "does the protocol work, before I spend
CPU-hours on it". One that passed is superseded by the production run it cleared; one that exposed
a defect is void.

| directory | what it checked | outcome |
| --- | --- | --- |
| `2026-12-29_disulfide-chi3-k8.FINAL/`, `2026-12-29_disulfide-chi3-k16.FINAL/` | at which weight does the chi3 term actually hold? Same 40 paired structures, k=8 (stiffness parity with the omega restraints) and k=16 (2x), run at once | **closed 2026-12-30: k=16 wins, and it is the production value.** chi3 failures 7 (unrestrained) → 5 (k=4) → 2 (k=8) → **0** (k=16), S-S 13 → **0** at every k. All three structures k=4.0 drove *out* of range are repaired and all 40 collapse into 79–115°. Parity (k=8) is not enough; 2x is. Cost **+0.89 REU** median ddG on the controls (gate-correct figure; quoted as +1.6 before the `analyze_relax` S-S/chi3 gate fix, which redefines the control set). **Reservation: omega is unimproved and `tight/medium_0035` regresses 23.4 → 46.9° at k=16 alone.** Cleared array 57499139. `representatives.csv` is COPIED from the k=4.0 round, so all three differ in k alone; `RING_SS_CHI3_K` is an env override recorded nowhere but each PROVENANCE and job log |
| `2026-12-29_ssmut-disulfidize.FINAL/` | does `Disulfidize` reject an impossible terminal pair, as `config.py` predicted? | **no — it declares one.** SG-SG **2.584 Å** (gate 1.90–2.20), chi3 **21.4°** (gate 60–120), log `DISULF 1x8`; 10/10 "closed", **0/10 valid**, all ten identical. Also settled the scope: **uOR `short` is the only `staple_ok` scaffold**, so the route is one variant. **Dead route** |
| `2026-12-18_ring-restraint-validation.SUPERSEDED/` | does `--ring-cst` repair the ring without buying it from the score? | **yes** — closure failures 22 → 10, 5 FAIL→pass, 0 pass→FAIL, +0.009 Å motif RMSD / +0.56 REU on already-clean controls (job 56334717). Cleared the production run. Half of it is `medium`, which is dropped |
| `2026-11-10_pre-submit-validation.SUPERSEDED/` | one chunk before committing the 431 relax | passed (ssapp, so not weight-affected); superseded by the full run |
| `2026-11-06_relax-smoke.VOID/`, `2026-11-06_relax-smoke-2.VOID/` | first relax_rescore smoke tests (amide) | **void** — predate the constraint fix, so they describe a protocol that no longer exists |

## archive/ — 14 runs that are not an answer

Void, crashed, or superseded-and-not-cited. **Nothing was deleted.** Per-directory reasons in
`archive/README.md`. **If a path in an older note, commit message or `PROVENANCE` does not
resolve, look there before concluding it is gone.**

---

## Naming and status

`<role-dir>/<YYYY-MM-DD>_<what-it-is>[.STATUS]`. The role folder says what kind of thing it is,
the date sorts it, the name says what it answers, and the suffix says whether to believe it. Job
IDs are in `PROVENANCE`, not in the name. **Put the status in the name the moment a run stops
being an answer** — the 2026-12-29 cleanup found five directories whose own `PROVENANCE` said
"superseded" or "resolved" but which had never been renamed, and that gap is most of why this
directory had become unreadable.

| suffix | meaning |
| --- | --- |
| `.FINAL` | **complete and deliverable. Quote this.** Do not regenerate. |
| `.RUNNING` | **in the queue right now** — numbers inside are partial. Renamed when it lands. |
| *(none)* | one of three: currently running; a deliberately kept baseline; or a closed one-off diagnostic. The `PROVENANCE` says which. |
| `.SUPERSEDED` | **produced correctly; a later run answers the same question better.** Its numbers are still true, just not the best available. |
| `.VOID` | **a defect makes its conclusions wrong.** Citing it misleads. |
| `.CRASHED` | produced nothing usable; kept for the logs |

**The test between `.SUPERSEDED` and `.VOID` is: would you get a different answer, and is the old
answer *wrong*, or merely *incomplete*?** Wrong → `.VOID`. Incomplete → `.SUPERSEDED`. Two worked
examples, because the line is not always obvious:

* `smoke-tests/2026-11-10_pre-submit-validation.SUPERSEDED/` is **ssapp**, so the constraint-weight defect could not
  touch it. Its numbers are correct; there are just 2 of them against the full run's 630.
* `archive/2026-11-06_whole-motif-gate.VOID/` was `.SUPERSEDED` until 2026-11-13 and that was wrong. It
  gated motif drift over the whole motif, penalising residues GenKIC is *designed* to resample,
  and switching to the pinned fit changed which structure passes. Its verdicts are wrong, so it is
  void — even though its placement-independent geometry columns are still perfectly good.

A run can be void in its *selection* while its structures are fine: `archive/2026-11-01_inspection-set.SUPERSEDED/`
holds valid post-fix builds chosen by a gate later corrected in five places. That is the wrong 20
structures, not 20 wrong structures — so it is superseded, not void.

Every directory carries a `PROVENANCE` file: stage, job id, inputs, status. Void ones also carry a
`VOID.md` explaining the defect. **Nothing is ever deleted** — `$SCRATCH` purges at 90 days of no
modification, and that is the intended lifecycle.

**Write a new run to a new directory.** Re-running a stage into an existing one overwrites its
tables and structures in place. `inspect_set.py` additionally copies in *without pruning*, which is
how `archive/2026-10-30_inspection-set.VOID/` ended up with a 24-row manifest describing 76 PDBs; its `--out` is now
required rather than defaulted, for exactly that reason.

---

## → Where are the final relaxed and scored structures?

**Short answer: the two directories ending in the route name below. Both are now `.FINAL`; there
is still no single combined table on disk** — see the note after the table.

| route | directory | structures | state |
| --- | --- | --- | --- |
| **ssapp** (disulfide) | `4-results/2026-12-30_431-ssapp-ring-restrained.FINAL/` | **630** rows, ring-held | **FINAL, current — apj half only** since 2026-12-31 |
| **amide** | `4-results/2026-12-30_431-amide-ring-restrained.FINAL/` | **232** rows = 116 structures x 2 arms, ring-held | **FINAL, current — apj half only** since 2026-12-31 |
| **both, uOR** | `4-results/2026-12-31_431-uor-no-chirality-gate.FINAL/` | **500** rows = 250 structures x 2 arms, ring-held, chirality exempt | **FINAL, current.** Replaces the uOR half of both rows above |
| ~~ssapp~~ | `4-results/2026-11-10_431-disulfide.FINAL/` | 630, unrestrained relax | superseded; the paired "before" |
| ~~amide~~ | `4-results/2026-11-13_431-amide.FINAL/` | 232, unrestrained relax | superseded; the paired "before" |
| ~~amide~~ | `archive/2026-11-10_431-amide-unrestrained.VOID/` | 232 | **VOID** — see its `VOID.md` |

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
1-inputs/2026-10-30_relaxed-complexes-and-scaffolds/   CA-restrained relax of both input complexes (array 50326999)
          ↓  {apj,uor}_complex_relaxed.pdb + *_scaffolds_relaxed/  (written to the repo root)
2-builds/2026-10-30_main-cohort/      the build — 3750 structures (array 50395153)
          ↓
3-gates/2026-11-06_main-cohort/         production gate, pinned-residue fit → rescore.csv, 3750 rows
          ↓  431 pass the placement-independent gates
4-results/2026-12-30_431-ssapp-ring-restrained.FINAL/  ssapp, ring-held, 2 arms  ← DELIVERABLE
4-results/2026-12-30_431-amide-ring-restrained.FINAL/  amide, ring-held, 2 arms  ← DELIVERABLE
     (the 2026-11-10 / 2026-11-13 dirs are the unrestrained relaxes those two supersede;
      kept as the paired "before", never quoted as current)
```

The **i+1 cohort (`apj_i1`, `uor_i1`) runs the same chain on its own branch**, sharing the relaxed
inputs and therefore starting at the build:

```
2-builds/2026-11-13_i1-sweep/            the build — 8400 structures, amide only (array 52281659)
          ↓
3-gates/2026-12-16_i1-sweep/    production gate → rescore.csv, 8400 rows
          ↓  placement-independent gates
          ↓  THEN one structure per conformational cluster (representatives_rescore.py)
4-results/2026-12-16_i1-unrestrained.SUPERSEDED/          relax + score, 2 arms (array 56134609)  ← DELIVERABLE
          ↓  relaxed.csv, 672 rows = 336 representatives x 2 arms
          ↓  torsion.csv       peptide-only omega + rama_prepro (peptide_torsion.py)
          ↓  selected.csv      clean in BOTH arms, ranked (analyze_relax.py)
          ↓  sequences.csv     peptide sequences of the 64 (selected_sequences.py)
          ↓  recommended.csv + fig_sequences.png (make_deck.py; its deck deleted 2026-12-31)
          ↓
          ↓  re-relaxed with the RING RESTRAINED (--ring-cst), `short` only, paired per structure
4-results/2026-12-18_i1-short-ring-restrained.FINAL/      array 56631321, 392 scorings   ← DELIVERABLE for `short`
```

**The ring-restrained run supersedes the unrestrained one for `short` (complete 2026-12-21).**
Closure and omega damage are gone -- 0 and 0 in both arms against 18 and 4 on the same
structures -- every remaining geometry failure is self-contact, the selection goes 64 -> 71
basins, and every synthesis pick survives. Read `compare_vs_unrestrained.txt`, `analysis.txt`
and `picks_rechecked.txt` in the run dir; regenerate any of it with
`bash scripts/finish_relaxcst.sh`. It is the same 196 representatives in the same two arms, re-relaxed with
omega held on every bond and the closure carbonyl restrained, so the two runs differ in the
protocol and nothing else. Read it with `compare_relax_protocols.py --before 4-results/2026-12-16_i1-unrestrained.SUPERSEDED
--after 4-results/2026-12-18_i1-short-ring-restrained.FINAL`, never as two distributions.

**`recommended.csv`'s synthesis picks were ranked on the UNRESTRAINED numbers**; they were
re-read against the restrained run and all survive. It is no longer the pick list — that is
`scripts/collect_picks.py`, cross-cohort since 2026-12-31. `DGLN-GLY__short_0034` (ddg -42.0, basin of
39) was flagged here as outranking most of them while not being on the list; **it was promoted to
a tier-1 pick on 2026-12-30, so there are now 9**. What settled it was the referenced score: it is
#1 of all 59 clean APJ basins on `dG_vs_native` (+0.8), not #2 — the raw-ddG ordering that put it
second is the single-shot Ddg filter with no reference state.

**The deck is `6-deliverables/2026-12-31_synthesis-deck/cyclize_synthesis_deck.pptx`**
(14 slides), built by `scripts/make_deck_sets.py` with the possu conda python. It is organised by
the four **target × chemistry sets** — `apj-amide` (107 rows), `apj-disulfide` (54), `uor-amide`
(47), `uor-disulfide` (15) — which is a pure regrouping of the same 223 clean rows the cohorts
hold, on the axis a reader actually asks about. (The two uOR sets were 31 and 8 until the
2026-12-31 chirality re-relax; `uor-disulfide`'s best went +16.5 → **+1.31** when its omega arm
finally existed.) It carries the three scores (**ddG vs native,
buried contact `dSASA_int`, torsion strain**), explains the build and relax protocols including
what `i+1` means, and states the recommendation **per set** — which is what surfaced that
`uor-disulfide` has no pick at all. It writes two figures plus
`scores_by_set.csv` (all 223 rows with their set, all three scores and the pick tier) so the deck is
not the only record. It supersedes `cyclize_cohorts.pptx` (18 slides, `make_deck_both.py`),
retired 2026-12-31: that one was organised by build campaign and spent five of its slides on its
own retraction history. **The current deck carries no caveat slides at all, by user decision** —
the D-PHE106 motif-definition problem, the miscalibrated self-contact gate, the
best-of-31-vs-best-of-3 control comparison and the retracted non-overlap claim are NOT on it.
They live in `make_deck_both.py` (kept, and it still regenerates the old deck), in the run dirs'
`analysis.txt`, and at length in the new deck's own `PROVENANCE`. Read that before quoting a
slide. It also supersedes `i1_both_targets.pptx` (14 slides) and `i1_relax_results.pptx`, **both
deleted** — the latter on 2026-12-31, because it read the unrestrained relax and still told an
audience that restraining omega was "not yet done". Its `recommended.csv` and
`fig_sequences.png` are left in place: the CSV is `compare_picks.py`'s default input and both
are records of what that run produced.

Every count on a slide is **derived** as of 2026-12-30. They were literals, and three had gone
stale: the "What was built" table still carried uOR's **pre-retraction chirality-gated** figures
(38 basins relaxed, 12 clean, best -10.7, median -5.1) while slide 1 computed 28 clean from the
same data two slides earlier.

uOR and the 431 disulfide half are both *shown* rather than dropped, and neither is recommended.
"Excluded" and "scored badly" are different claims and only the second is checkable from a slide.
**Do not restate the old non-overlap argument** — "uOR's ddG does not overlap APJ's, which is
evidence for the D-PHE106 defect" was RETRACTED 2026-12-29: it was an artifact of the chirality
gate. Gate-exempt, uOR has 28 basins rather than 12, **15 of them inside APJ's range**, and its
best at -31.5 beats 35 of APJ's 59. What survives is weaker and honest: the two *medians* are far
apart (-29.6 against -12.1), so APJ remains the stronger target. Every uOR slide carries the
caveat.

**`complexes/` and `relaxed/` hold the same filenames and are not the same pose.** `complexes/`
is the rigidly superimposed input; `relaxed/` is what FastRelax produced. Reading whichever exists
first measures the input and reports it as a post-relax number — it read 3.15 Å on a structure
whose `relaxed.csv` row says 2.68. Verify a recomputed value against the CSV before using it.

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
passed `--geom-test`, so every array read `2-builds/2026-10-30_main-cohort` whatever `WORK` said. The
in-tree `result.csv` files are **not** a rescore — they are the build's intrinsic gates, with no
motif drift, no receptor clash and no `reasons`, so they cannot drive `--plan`.

Anything not on that path is a baseline, a diagnostic or a smoke test. Check its `PROVENANCE`.

## Everything else

There is no "everything else" any more — that is the point of the layout above. Every directory
is in exactly one of the seven role folders, and each of those has a table naming its contents.
For the dead runs and the reason each one died, see `archive/README.md`.

### Old name → new name (2026-12-29 rename)

| old | new |
| --- | --- |
| `20261030_relaxinputs_50326999` | `1-inputs/2026-10-30_relaxed-complexes-and-scaffolds` |
| `20261030_geomtest_50395153` | `2-builds/2026-10-30_main-cohort` |
| `20261113_geomtest_i1` | `2-builds/2026-11-13_i1-sweep` |
| `20261030_geomtest_50344068_prefix` | `2-builds/2026-10-30_pre-fix-baseline` |
| `20261106_rescore_pinned` | `3-gates/2026-11-06_main-cohort` |
| `20261216_rescore_i1_55973355` | `3-gates/2026-12-16_i1-sweep` |
| `20261110_relaxscore_ssapp_51808648.FINAL` | `4-results/2026-11-10_431-disulfide.FINAL` |
| `20261113_relaxscore_amide_rerun.FINAL` | `4-results/2026-11-13_431-amide.FINAL` |
| `20261216_relaxscore_i1` | `4-results/2026-12-16_i1-unrestrained.SUPERSEDED` |
| `20261218_relaxcst_i1_short` | `4-results/2026-12-18_i1-short-ring-restrained.FINAL` |
| `20261229_relaxcst_uor_nochir` | `4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL` |
| `20261218_cohort_compare` | `5-analysis/2026-12-18_cohort-comparison` |
| `20261221_selfcontact` | `5-analysis/2026-12-21_self-contact-calibration` |
| `20261218_relaxcst_i1_smoke` | `smoke-tests/2026-12-18_ring-restraint-validation.SUPERSEDED` |
| `20261110_relax_validation` | `smoke-tests/2026-11-10_pre-submit-validation.SUPERSEDED` |
| `20261106_relax_smoke`, `…_smoke2` | `smoke-tests/2026-11-06_relax-smoke{,-2}.VOID` |
| everything else | `archive/` — see `archive/README.md` |

Job IDs moved out of directory names into `PROVENANCE`, where they already were. `sacct -j <id>`
still works; the name stays readable.

**The two temporary symlinks are gone**, deleted 2026-12-29 once their arrays finished. They sat
at the old `20261113_geomtest_i1` and `20261229_relaxcst_uor_nochir` paths because arrays
57440287/57440288 resolve `GEOM_TEST` at task start and were mid-flight during the rename. Every
`PROVENANCE` that leaned on them was rewritten to the new names first, so **nothing resolves
through a symlink any more** and `runs/` now lists as seven role folders and this README, nothing
else.
