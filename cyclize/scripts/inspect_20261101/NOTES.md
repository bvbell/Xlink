# Manual inspection set, 2026-11-01

Designs pulled from geometry test array **50395153** (the post-anchor-junction-fix re-run),
`omega` arm, `amide` route only. Source tree: `../geom_test/apj__{short,medium}__omega__amide/`.

**apj only.** uOR is excluded on purpose: 293 of 300 uOR structures in the same arm carry an
unexpected D residue, because `uOR_scaffolds_relaxed/{short,medium}.pdb` still contains
**PHE106** as a D residue. The relax fixed 5 of the original 6; that one survived, so every uOR
design inherits it. Nothing in uOR is worth eyeballing until that is repaired.

## What "pass" means here

`cyclize/validate.py:check()` with production settings (`clash=2.2`, `motif_rmsd=1.0`,
`route='amide'`, seed handedness checked, chirality checked). This is the full production gate,
not the geometry test's own `valid` column — the geometry test does not check motif RMSD,
receptor clash, seed handedness or chirality.

Of 300 apj structures in this arm, **4 pass everything**.

## The two directories

| dir | n | meaning |
| --- | --- | --- |
| `pass/` | 4 | clears every production gate |
| `nearmiss_motifclash/` | 16 | clears every gate **except** motif-residue-vs-receptor distance |

The near-miss tier is separated out because that gate is the one with a known confound. Job
50216944 established that the motif-receptor clash in these superimposed poses is largely an
artifact of never relieving backbone — a CA-restrained FastRelax moved closest approach from
0.77 A to 2.88 A. `validate.py` measures the raw superimposed pose, so it flags a clash that
`interface.py`'s relax would clear. Treat the near-miss set as plausible, not rejected.

## Files

Two per design:

- `*__peptide.pdb` — the macrocycle as Rosetta built it, chain A, no receptor
- `*__complex.pdb` — the same peptide superimposed onto the native motif and written with the
  receptor, peptide as **chain P**, receptor as **chain B**. Built with
  `interface.build_complex()`, the same transform `validate` uses. This is the one to open.

`manifest.csv` carries per-structure motif RMSD, omega max deviation, cis count, closure O...N,
intra-peptide minimum, closest receptor approach, and the failure reasons for the near-miss tier.

## The four passers

| tag | motif RMSD | omega max dev | cis | closure O...N |
| --- | --- | --- | --- | --- |
| `short__amide__ASN-GLY__short_0003` | 0.39 | 15.07 | 0 | 2.14 |
| `short__amide__ASN-GLY__short_0006` | 0.41 | 15.07 | 0 | 2.21 |
| `short__amide__GLY-GLY__short_0027` | 0.77 | 15.08 | 0 | 2.09 |
| `short__amide__GLY-GLY__short_0047` | 0.75 | 15.09 | 0 | 2.16 |

All four are `short` scaffold — the 8-residue motif VLGFIFPE plus a 2-residue turn, a
10-residue macrocycle. No `medium` structure passed.

## Two things to be suspicious of while looking

1. ~~**`closure_ON` 2.09 and 2.14 on two of the four.**~~ **Resolved 2026-11-06: the window
   disagreement was the bug, and production's is the correct one.** The geometry test had its own
   tighter 2.15-2.35 copy, one of five places it had drifted from `validate.py`; it now imports
   `validate.CLOSURE_ON` (2.05-2.45) like everything else. These two structures pass the gate that
   actually governs. Looking at the closure oxygen by eye is still worthwhile — it is the defect
   that cleared every automated check last time — but there is no longer a gate conflict to resolve.
2. ~~**`omega_max_dev` is ~15.07 on every single structure.**~~ **Explained 2026-11-06. It is not
   the `SetTorsion` junction bond and it is not a measurement artifact.** It is the **frozen
   motif-interior pre-proline bond**, inherited from the relaxed input and unreachable by the build
   because the MoveMap holds motif backbone at `bb=0`. Measured directly on the relaxed scaffolds:
   apj **15.08 deg** at PHE106-PRO107, uOR **12.68 deg** at PHE105-PHE106, identical across short,
   medium and long. The third-decimal variation is coordinate-rebuild noise. The suspicion was
   right that one pinned bond dominates — it is just an input bond, not a built one.

   **Consequence: in the fixed arms `omega_max_dev` reports the input, not the build**, so it barely
   discriminates between arms. `run_geometry_test.py` now also emits **`omega_max_dev_added`** over
   sampled bonds only; on a sample apj structure it reads 3.13 deg (amide) / 7.39 deg (ssapp)
   against the headline 15.07. **Compare arms on that column, not this one.**

Both are now chased down; see the 2026-11-06 banner in `../../../STATUS.md`. ddG has still **not**
been scored on any of these — `interface.py` has never been run on 50395153 output.

**One caveat on this inspection set as a whole.** It was selected with the pre-fix gate, which never
applied the self-contact or chirality checks. Re-scored through the full production gate
(`scripts/rescore_geom_test.py`), apj/amide/`omega` yields **1 passer of 300** strictly, or 13 with
the known motif-receptor artifact excluded — so "the 4 full passers" in this directory is not a
count the corrected gate reproduces.
