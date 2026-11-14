# VOID: everything in this directory is chemically invalid and superseded

**Do not cite any number from this directory.** It is part of the pre-2026-10-30 design set that
`../../ARCHIVE.md` voids: **0 of 311 scored complexes were chemically valid**, across three
independent defects that no filter in the pipeline tested for -- a misplaced closure carbonyl
oxygen, non-planar omega at the ring-closure seam, and non-proline cis bonds at ~17% of bonds.

This set: i+1 sweep (`apj_i1/`, `uor_i1/`) -- 126 variants, 6300 structures.
Newest output here is dated **2026-10-29**, which is BEFORE the anchor-junction `SetTorsion` fix and
`omega_trans`. Pre-fix, the anchor junction was cis in **270 of 270** structures that append
anything, and 57% of amide closures had the misplaced oxygen.

This target is the i+1 turn sweep (`redesign_i1: true`, `routes: ["amide"]`). It shares
`complex` and `scaffolds` with `apj/` exactly, so the rebuild needs no input relax and no motif
re-excision -- only the `sweep_seeds()` enumeration over the same relaxed scaffolds.

## Nothing here is deleted, and nothing here will be overwritten

The structures are kept as the reasoning trail. `$SCRATCH` purges them 90 days after last
modification; that is expected and is not to be worked around. The durable copy is the tarball named
in `../../ARCHIVE.md`.

The rebuild does **not** write here. It writes to `../` under its own target
name, then to `../`. Target directories are inputs to that chain, not
outputs of it.

## Why these cannot simply be relaxed and rescored

Relaxing repairs none of the three defects. A CA-restrained relax can pull a closure toward ideal,
but it cannot undo a cis junction or a loop folded into the receptor -- that folding is why
apj/medium built nothing at all until the junction was fixed. And the current cohort was filtered by
placement-independent gates before being relaxed, which this set never was. Scoring these against
the rebuilt cohort would compare `broken-build + ungated` against `fixed-build + gated` and
attribute the protocol difference to the design. That is the mismatched-pairing error that produced
the retracted motif-drift and clash conclusions on 2026-11-10.

**Rebuild, do not rescore.**
