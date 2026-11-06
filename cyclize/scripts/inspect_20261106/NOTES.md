# Inspection set, 2026-11-06

Six apj designs from the `omega` arm of array 50395153, exported by `../export_inspect.py` from
`../rescore_20261106_pinned/rescore.csv`. Each is written twice: `<tag>.pdb` is the peptide alone
(chain P) and `<tag>_complex.pdb` adds the receptor as chain B.

**These are in the scored frame.** `validate.check` superimposes each design onto the complex and
measures everything through that transform; the exporter materialises the same transform, because
the build output on disk sits in Rosetta's own frame. Verified: the closest P-to-B approach measured
back out of the written complexes reproduces the CSV to the hundredth of an angstrom.

## What is in here

| file | motif–receptor | RMSD pinned | RMSD all | verdict |
| --- | --- | --- | --- | --- |
| `short__ssapp__DCYD-CYD__short_0019` | **2.23 A** | 0.001 | 1.08 | **the only full passer in 3750** |
| `short__amide__GLY-GLY__short_0019` | 1.91 A | 0.001 | **0.37** | best whole-motif agreement |
| `short__amide__GLY-GLY__short_0027` | 1.76 A | 0.001 | 0.77 | *was* the sole passer — see below |
| `short__amide__ASN-GLY__short_0012` | 1.21 A | 0.001 | 0.65 | different turn seed |
| `short__ssapp__DCYD-CYD__short_0012` | 0.67 A | 0.001 | **0.33** | also trips the added-residue gate (C1 at 2.96 A) |
| `short__ssapp__CYD-DCYD__short_0048` | 0.67 A | 0.001 | 0.89 | included as the failure mode |

All six pass every placement-independent gate: zero cis bonds, all omega within 30 deg, closure in
window, no self-contact, no unexpected D, and **pinned motif RMSD 0.001 A**. The only gates any of
them fail are the receptor-contact ones.

## Read the two RMSD columns separately

`RMSD pinned` is over the motif residues the build holds fixed (MoveMap `bb="0"` plus coordinate
constraints). It is 0.001 A here and 0.00 across all 2300 structures measured — **GenKIC does not
move the pinned motif at all.** `RMSD all` additionally includes the cold terminal residues
`pick_release` deliberately hands to the GenKIC loop (3 of 8 in `omega`, 5 of 8 in `loop7`), so it
is large by design and is **not** a fidelity failure. Gating on it was a defect, fixed 2026-11-06;
`pick_release` never releases a hotspot, so the pinned set carries the whole pharmacophore.

## Why one of these changed status, and what that implies

`amide__GLY-GLY__short_0027` was reported earlier the same day as the sole full passer at 2.35 A.
It is not. The superposition is now fit on the **pinned** residues rather than all of them —
correct, because fitting on residues the build re-sampled lets them pull the alignment, and the
pinned residues are coordinate-identical to the input scaffold so fitting on them recovers the input
frame exactly. That refit moved this structure to **1.76 A** (failing) and brought
`ssapp__DCYD-CYD__short_0019` up to 2.23 A (passing).

**Take the instability itself as the finding.** A change in how the fit is defined — not in any
coordinate — reshuffled which structure "passes". These are rigid-placement numbers, and per the
standing decision of 2026-11-06 they are not a basis for judging designs. Nothing here is a
candidate until it has been relaxed and rescored.

## The gate is calibrated, so the deep overlaps are real

The excised apj motif, measured in its own relaxed complex through the identical code path, sits at
**2.56 A** against the 2.20 A limit, on all three scaffolds (F104 to Y288). So the gate passes a real
motif in its real pose and is not penalising these merely for contacting the receptor. The
0.67 A entries are genuine interpenetration, far deeper than the 0.77 A case job 50216944 showed a
relax could clear (0.77 -> 2.88 A). Whether a relax rescues 0.67 A is untested.

## Caveat on the passer

`ssapp__DCYD-CYD__short_0019` closes through a disulfide, so check the S-S geometry specifically
rather than a closure amide. Note also that the disulfide ring was, until 2026-11-06, **never
declared to the scoring relax** (`ForceDisulfides` was missing from `interface.py`), so any future
relaxed number for this structure is the first one computed with the ring actually held closed.
