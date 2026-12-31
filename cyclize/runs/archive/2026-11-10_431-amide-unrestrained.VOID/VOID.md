# VOID: the 232 amide rows in this tree are a protocol artifact, not a result

**Scope of this notice: the amide output only. The 630 `ssapp` rows are NOT voided** — see "What
still stands" below.

## How that is enforced on disk (2026-11-13)

The void amide output is renamed rather than deleted, so it reads as void from `ls` alone:

| | |
| --- | --- |
| `VOID__<arm>__<target>__<scaffold>__amide__<build_arm>__cNNNN/` | the 16 amide work dirs |
| `VOID_chunk_NNNN.csv` | the 16 amide chunk CSVs (indices 0, 8–13, 23, 26, 34–39, 49) |
| `VOID_relaxed_862_with_void_amide.csv` | the original 862-row merge, kept as the record |
| `relaxed.csv` | **re-collected: 630 ssapp rows, no amide** |

The rename is self-enforcing: `relax_rescore.py --collect` globs `chunk_*.csv`, which no longer
matches `VOID_chunk_*.csv`, so re-collecting can never silently pull the void amide rows back in.

Nothing here is deleted. The structures are kept deliberately, because they are the only physical
record of the defect described below, and this project has had to re-measure archived output more
than once. `$SCRATCH` purges them 90 days after last modification; that is fine and is not to be
worked around.

## What is wrong with them

Array **51808648** (52/52 COMPLETED, 2026-11-10) relaxed each structure with `interface.xml()`'s
`sfxn_cst`, which at the time read:

```xml
<ScoreFunction name="sfxn_cst" weights="ref2015">
  <Reweight scoretype="coordinate_constraint" weight="1.0"/>
</ScoreFunction>
```

`PeptideCyclizeMover` holds the amide ring closure with **atom_pair, angle and dihedral**
constraints. `ref2015.wts` (checked in the 3.14 database at
`/share/software/user/open/rosetta/3.14/database/scoring/weights/ref2015.wts`) lists **no constraint
scoretype at all**, so those three default to weight **0**. Only `coordinate_constraint` was
reweighted. FastRelax therefore ignored every constraint the cyclize mover added, and the amide ring
was held during the relax by nothing but a CA coordinate leash — which restrains neither the closure
C–N distance, nor the carbonyl oxygen, nor omega.

`interface.py`'s own docstring had warned about exactly this failure ("relaxing an amide design that
Rosetta still thinks is linear lets the termini drift apart and scores a different molecule"). The
intent was right; the weights defeated it.

## The measured damage

All 116 amide structures in the selection passed the 2.05–2.45 Å closure gate **before** the relax —
the selection kept only rows whose sole gate failures were receptor clashes. After the relax:

| arm | collapsed <2.05 | in window | drifted >2.45 | min | median | max |
| --- | --- | --- | --- | --- | --- | --- |
| loose | 44 | **27** | 45 | 1.03 | 2.32 | **7.69** |
| tight | 36 | **39** | 41 | 0.93 | 2.30 | **7.82** |

The median sits at essentially ideal and the failures scatter in *both* directions, which is the
signature of an unrestrained degree of freedom, not a design defect. **A 7.69 Å O···N is an open
ring, not a strained bond.**

## Why the disulfides were not affected

`ForceDisulfides` declares real CYD connectivity and **`dslf_fa13` already carries weight 1.25 in
ref2015**, so the S-S was held by an active scored chemical term rather than by a weightless
constraint. Post-relax S-S distance: median **2.04 Å** against an ideal 2.05, 287/315 inside the
1.90–2.20 Å window.

**This is why `ssapp` looked like the better route in the first readout of this array. That
comparison is confounded: ssapp's ring was restrained and amide's was not.** Do not cite any
amide-vs-ssapp route comparison derived from this tree.

## What still stands

- **The receptor-clash finding.** Post-relax all-atom minimum receptor distance is ≥2.2 Å in 426/431
  (loose) and 419/431 (tight), including in the `tight` arm where the motif is pinned at 0.1 Å and
  moves a median 0.03 Å. The clash is relievable without abandoning the pharmacophore. This does not
  depend on the ring restraint and is not voided.
- **The 630 ssapp rows**, subject to the caveat that `ss_chi3` and chirality had no post-relax
  column in this run, so the disulfide gate was only half re-checked. Both columns were added
  2026-11-13 and exist in the re-run.

## Superseded by

`../20261113_relax_amidefix/` — same 431-structure selection and a byte-identical `chunks.json`, so chunk
indices mean the same thing. `sfxn_cst` now scores `atom_pair_constraint`, `angle_constraint` and
`dihedral_constraint` at 1.0 alongside `coordinate_constraint`; `InterfaceAnalyzer` and `Ddg` still
use plain `sfxn`, so reported energies remain ref2015. Pinned by
`tests/test_cyclize.py::test_interface_declares_the_ring`.

Only the **16 amide chunks** (indices 0, 8–13, 23, 26, 34–39, 49; 232 structure-scorings) are
re-run. The ssapp chunks are not, because the fix cannot change them.
