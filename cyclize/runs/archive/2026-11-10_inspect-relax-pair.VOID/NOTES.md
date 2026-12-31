# Relax inspection pair, 2026-11-10

Before/after pairs from the **`relax_rescore.py` smoke test** of 2026-11-06, copied out of
`../relax_smoke2/loose__apj__medium__amide__loop7/`. Two structures only -- this was a smoke test,
not a run. The real run has never been submitted (no sbatch script exists, and
`../relax_rescore/chunks.json` predates the `4904e47` selection fix).

| file | what it is |
| --- | --- |
| `medium_000N_asis.pdb` | the rigidly superimposed complex `interface.py` builds, nothing moved |
| `medium_000N_relaxed.pdb` | the same pose after CA-restrained FastRelax, **`loose` arm** |

Chain **P** is the peptide (192 atoms), chain **B** is the APJ receptor (5557). Atom counts and
numbering are identical across the pair, so they load superimposed in any viewer -- no alignment
step needed. Both are `apj` / `medium` / `amide` / `loop7`, closure residues `ASN-GLY`.
`score.sc` is Rosetta's scorefile; `metrics.csv` is the chunk CSV as written.

## READ THIS BEFORE metrics.csv: `motif_rmsd_relaxed` IS NOT A DRIFT MEASUREMENT

The user caught this by eye on 2026-11-10 -- the structures do not look 5 A apart, and they are not.
`metrics.csv` reports `motif_rmsd` 0.004 next to `motif_rmsd_relaxed` 5.524 / 6.964, which reads as
the relax having walked the motif 5-7 A. **It did not. The two columns are different measurements
and are not comparable.**

  * `motif_rmsd` (`relax_rescore.py:151`) -- `build_complex(..., fit=p_pinned)`, a **re-fitted**
    RMSD over the **pinned** residues only. Hence ~0.
  * `motif_rmsd_relaxed` (`relax_rescore.py:182`) -- `interface.in_place_motif_rmsd`, which takes no
    `fit=` or `released=` argument and compares **every** motif residue **in place**.

`pick_release` hands residues 1-5 of this 10-residue motif to the GenKIC loop on purpose, so those
five diverge from native by construction. Running `in_place_motif_rmsd` on the **as-is** complex --
where nothing has moved at all -- returns **6.313** and **6.739**. The relax then took 0005 from
6.313 to 5.524 (*better* by 0.8 A) and 0025 from 6.739 to 6.964.

**This was the `4904e47` bug reintroduced**: judging the protocol on residues it is designed to
resample. **Fixed 2026-11-10** -- `in_place_motif_rmsd` now takes `released=` like `validate.check`,
both `interface.py` call sites pass it (production was fitting on the whole motif at
`build_complex` too), and the whole-motif figure survives as `motif_rmsd_relaxed_all` for continuity.
`tests/test_cyclize.py:test_in_place_motif_rmsd_excludes_released` pins it.

**`metrics.csv` in this directory predates the fix** and still carries the misleading column; it is
kept as the record of what was actually computed. The corrected values are in the table below.

### The honest numbers, measured in place over PINNED residues only

| | 0005 asis -> relaxed | 0025 asis -> relaxed |
| --- | --- | --- |
| **pinned motif** (the pharmacophore) | 0.004 -> **0.511** | 0.004 -> **0.489** |
| released residues 1-5 | 8.928 -> 7.795 | 9.531 -> 9.837 |

The relax moves the pharmacophore about **0.5 A**, which is the 0.5 A CA restraint behaving exactly
as specified. The motif is not being abandoned.

## What the relax actually did, with the as-is control

| | 0005 asis | 0005 relaxed | 0025 asis | 0025 relaxed |
| --- | --- | --- | --- | --- |
| `omega_max_dev` | 15.03 | **38.43** | 15.03 | **77.43** |
| `n_cis` | 0 | 0 | 0 | 0 |
| `closure_ON` | 2.240 | **1.593** | 2.224 | 2.520 |
| `min_receptor_dist` | **0.36** | **2.54** | **0.46** | **2.45** |

Two findings, n=2, both needing the full run to confirm:

1. **The clash is relievable, and the relax relieved it.** Closest approach went 0.36 -> 2.54 A and
   0.46 -> 2.45 A, reproducing job 50216944's 0.77 -> 2.88 A. This is the question the whole
   `relax_rescore` run exists to answer, and these two support the artifact hypothesis: the
   motif-receptor clash that rejects nearly everything is substantially a product of dropping the
   peptide on rigidly, not a property of the design. Note the as-is values are hard overlaps
   (0.36 A), which is why these two were in the selection at all -- it is placement-independent.
2. **The relax damages the ring, and nothing restrains it from doing so.** `omega_max_dev` 15 -> 38
   and 77 deg is new damage: the as-is 15.03 is the known frozen motif-interior pre-proline bond
   (the "15.07 artifact"), i.e. the input, not the build. On 0005 the closure carbonyl went 2.240 --
   essentially ideal -- to 1.593, so the relax *introduced* the 2026-10-30 misplaced-O defect.
   `n_cis` stays 0, so these are twisted, not flipped. The restraint is on CA only, which leaves
   omega and the closure geometry free; the fix is a restraint, not a filter.

So the `loose` arm is doing its job and the headline is encouraging. The outstanding work is
restraining omega/closure through the relax, and fixing `in_place_motif_rmsd` before any of this is
scored at scale.

## Status of the files

Untracked and in `$SCRATCH`. `relax_smoke2/` is itself untracked, and so is `relax_rescore.py`.
