# `_archive/` — runs that are no longer an answer

Moved here 2026-12-29 so that `ls runs/` shows only live work. **Nothing was deleted and nothing
was renamed** — every directory keeps its `.VOID` / `.SUPERSEDED` / `.CRASHED` suffix and its
`PROVENANCE`, so the status test described in `../README.md` still reads off the name.

This is a *location* change, not a status change. A path in an older note, commit message or
`PROVENANCE` that reads `runs/<name>.VOID/` now resolves at `runs/archive/<name>.VOID/`.
In-repo references were rewritten at the same time; anything outside the repo was not.

| directory | why it is here |
| --- | --- |
| `archive/2026-10-29_designs-apj.VOID/`, `archive/2026-10-29_designs-uor.VOID/` | the 2026-10-29 production design sets. 0 of 311 chemically valid. The `cyclize.json` in each is still the reference config |
| `archive/2026-10-29_designs-apj-i1.VOID/`, `archive/2026-10-29_designs-uor-i1.VOID/` | the 2026-10-29 i+1 designs. Predate the anchor-junction fix and `omega_trans`; rebuilt, not rescored |
| `archive/2026-10-30_first-build-attempt.CRASHED/` | first geometry test; exited 0 having built nothing |
| `archive/2026-10-30_inspection-set.VOID/` | the Oct-30 inspection set. Void source set, and its manifest describes 24 of the 76 PDBs on disk. Kept for the 0.38 Å closure structure |
| `archive/2026-11-01_inspection-set.SUPERSEDED/` | valid builds, selected by the pre-11-06 gate |
| `smoke-tests/2026-11-06_relax-smoke.VOID/`, `smoke-tests/2026-11-06_relax-smoke-2.VOID/`, `archive/2026-11-10_inspect-relax-pair.VOID/` | amide smoke tests predating the constraint fix |
| `archive/2026-11-06_whole-motif-gate.VOID/` | whole-motif drift gate; its pass/fail verdicts are wrong |
| `smoke-tests/2026-11-10_pre-submit-validation.SUPERSEDED/` | pre-submit validation chunk (ssapp, so not weight-affected) |
| `archive/2026-11-10_431-amide-unrestrained.VOID/` | the amide half of 51808648; the relax never restrained the amide ring. Re-run is `../20261113_relaxscore_amide_rerun.FINAL/` |

## Suffixed on 2026-12-29, having declared their own status all along

These five sat at the top level with no `.STATUS` suffix while their own `PROVENANCE` said
"superseded" or "diagnostic, resolved". **That gap is the main reason `runs/` had become hard to
read**: the convention was documented and the directories simply had not been renamed when they
stopped being answers. The suffix below is the one their `PROVENANCE` already implied; no
judgement was changed and no file was edited.

| directory | its own `PROVENANCE` said | why it is done |
| --- | --- | --- |
| `archive/2026-10-29_clash-relief-test.SUPERSEDED/` | "superseded by the relax_rescore runs; kept as the first as-is-vs-relaxed pairing" | the test family behind the 0.77 → 2.88 Å clash-relief claim. The relax_rescore runs answer it at scale |
| `archive/2026-10-30_uor-relax-test.SUPERSEDED/` | "diagnostic, superseded" | one-off uOR nanobody relax test |
| `archive/2026-10-30_apj-medium-repro.SUPERSEDED/` | "diagnostic, resolved" | reproduced the apj/medium build failure; cause was GenKIC `loop_bump_check` rejecting on external clash from the cis junction. The `fix_balanced`/`fix_cside` candidates were never needed — `omega_trans` fixed it as a side effect. Its `*.sbatch` point at `cyclize/scripts/repro_apjmed`, a path that stopped existing in the 2026-11-13 reorg |
| `archive/2026-11-06_inspection-set.SUPERSEDED/` | "superseded" | inspection set from the corrected gate. `export_inspect.py --out` used to default here; made **required** on 2026-12-29 so the default cannot resolve into `_archive/` |
| `smoke-tests/2026-12-18_ring-restraint-validation.SUPERSEDED/` | 20-structure validation of `--ring-cst` | did its job: closure failures 22 → 10, 5 FAIL→pass and 0 pass→FAIL. Superseded by the 392-scoring production run `../20261218_relaxcst_i1_short/` |

**Do not cite a number from any of these without reading its `PROVENANCE` and `VOID.md` first.**
They are kept because the defects they document are the most reusable thing in the project, not
because their results are usable.
