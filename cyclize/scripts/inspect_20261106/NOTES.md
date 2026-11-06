# Inspection set, 2026-11-06

Five apj designs from the `omega` arm of array 50395153, exported by `../export_inspect.py` from
the rescore in `../rescore_20261106/rescore.csv`. Each is written twice: `<tag>.pdb` is the peptide
alone (chain P) and `<tag>_complex.pdb` adds the receptor as chain B.

**These are already in the scored frame.** `validate.check` superimposes every design onto the
complex by its motif CA atoms and measures everything through that transform, so the coordinates
here are the ones the verdict was computed on, not a fresh alignment. The exporter only materialises
that same transform into a file, because the build output on disk sits in Rosetta's own frame.
Verified: the closest P-to-B approach measured back out of the written complexes reproduces the
CSV to the hundredth of an angstrom.

## What is actually in here

| file | motif-receptor | motif RMSD | closure | verdict |
| --- | --- | --- | --- | --- |
| `short__amide__GLY-GLY__short_0027` | **2.35 A** | 0.77 | O...N 2.09 | **the only full passer in 3750** |
| `short__amide__ASN-GLY__short_0012` | 2.19 A | 0.65 | O...N 2.25 | fails by 0.01 A |
| `short__amide__GLY-GLY__short_0019` | 2.03 A | **0.37** | O...N 2.25 | best amide fidelity |
| `short__ssapp__DCYD-CYD__short_0012` | 0.90 A | **0.33** | S-S 2.15 | best fidelity of all, deep overlap |
| `short__ssapp__CYD-DCYD__short_0048` | **0.25 A** | 0.89 | S-S 2.11 | worst overlap, included as the failure mode |

All five pass every other gate: zero cis bonds, all omega within 30 deg, closure in window, no
self-contact, no unexpected D. The **only** gate any of them fails is motif-receptor clash.

## The thing to be suspicious of

`STATUS.md` has been treating the motif-receptor gate as a known artifact, on the strength of job
50216944, where a CA-restrained relax moved closest approach from **0.77 -> 2.88 A**. Two reasons
not to extend that to this set:

1. **The gate passes the native.** The excised apj motif, measured in its own relaxed complex
   through the identical code path, sits at **2.56 A** against a 2.20 A limit -- on all three
   scaffolds, F104 to Y288. So the gate is calibrated, not hostile to a transplanted binding motif,
   and it is not rejecting these because they contact the receptor the way a binder should.
2. **These go far deeper than the case that was tested.** `CYD-DCYD__short_0048` is at 0.25 A --
   V2.CG1 against M312.SD, two heavy atoms essentially superposed. Nothing establishes that a relax
   rescues a 0.25 A overlap just because it rescued 0.77 A. Only the 0.77 A regime has evidence.

So the honest reading is **1 of 3750**, not "1 plus 22 rescuable". The 22 are worth looking at, but
they are not candidates until a relax is shown to clear them -- which is one `interface.py --native`
run away and has not been done.

Note also the tension visible in rows 3-4: **the two structures that hold the motif best (0.33,
0.37 A) are not the ones that clear the receptor**, and the one that clears the receptor holds the
motif worst of the three amides (0.77 A). Fidelity and clearance are pulling against each other
here, which is worth understanding before tuning either gate.

## Caveat on the passer

`GLY-GLY__short_0027`'s closure is **O...N 2.09 A**, inside production's 2.05-2.45 window but at its
low edge, and it would have failed the 2.15-2.35 window the geometry test used before 2026-11-06.
The closure carbonyl oxygen is the defect that cleared every automated check in the archived set and
was caught only by eye, so look at that bond specifically on this structure.
