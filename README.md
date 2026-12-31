# Xlink

Binder epitope work on the Sherlock cluster, in `$SCRATCH/xlink`: find which residues carry a binding
interface, then rebuild those residues on something smaller than the parent antibody or nanobody.

- **`flexddg/`** — flex ddG alanine scans of protein-protein interfaces (Rosetta). A reusable package
  plus one directory per target: TROP2 (9pi9), CLDN18.2 (9v32), a CLDN6 chimera, and two
  nanobody-GPCR complexes. **All five scans are complete** as of 2026-10-30. See `flexddg/README.md`.
- **`motif_scaffold/`** — RFdiffusion scaffolding of the 9pi9 Fab hotspots onto short peptides, using the
  hotspots the TROP2 scan found.
- **`cyclize/`** — closes the nanobody CDR3 hairpins into cyclic peptides by amide or disulfide,
  holding the ddG-validated conformation rigid, for APJ and the mu-opioid receptor. The governing
  constraint is the hairpin H-bond register (`i + j = 209` in both), which is what forces an
  even-length motif and a 0- or 2-residue closure. See `cyclize/README.md`.

`STATUS.md` is the hand-maintained overview of what is running, what is done, and what is still
open. **Read it first.** It holds the live chain, the standing decisions and the last month;
everything dated before 2026-12-01 was moved verbatim into `STATUS-archive.md` on 2026-12-31,
with a pointer left behind in `STATUS.md` for each section. The short version as of **2026-12-30**:

- **The `cyclize` rebuild is done and has delivered.** Four cohorts have been built, gated,
  relaxed in two restraint arms and scored against a native reference: 431-amide (51 clean),
  431-disulfide (62), i+1 APJ (59) and i+1 uOR (28). **All four are now relaxed with the ring
  held**, so they share one protocol and are comparable. **12 structures — 11 distinct peptides,
  from all four cohorts — are picked for synthesis**, with their PDBs collected at
  `cyclize/runs/6-deliverables/2026-12-31_synthesis-set/`. The deck is
  `cyclize/runs/6-deliverables/2026-12-31_cohort-deck/cyclize_cohorts.pptx`.
- **The honest headline is that almost nothing beats its native fragment.** Of the 200 designs
  clean in both arms, exactly one scores below the excised CDR3 fragment it copies, and it is a
  uOR design. The chemistry problem is solved; the binding problem is not.
- **The i+1 sweep never built its own control**, found 2026-12-31. It varies the inserted residue
  over 20 identities and glycine is not one of them, so the unsubstituted parent peptide exists
  only in the other cohort and the claim *"the insertion buys something"* has never had a
  comparator. It is now a pick. Separately: the 200 clean designs are only **51 distinct
  peptides** — one sequence accounts for 31 of them — so a count of structures is not a count of
  things to order.
- **Everything built before 2026-10-30 is chemically invalid and archived** (0 of 311 scored
  complexes valid) at `$OAK/bvbell_archive/xlink_cyclize_invalid_geometry_20261030.tar.gz`,
  documented in `cyclize/ARCHIVE.md`. **No pre-10-30 cyclize number should be quoted.** Three
  independent defects caused it, none visible to any metric then in use: a misplaced closure
  carbonyl, non-planar and cis omega bought at the closure's neighbours, and -- for uOR only --
  a D-amino-acid motif. `validate.py` now gates all of it and rejects 314 of 314 archived
  complexes with zero false passes.
- **uOR residues 102-107 are D-amino acids**, exactly the transplanted motif. Re-verified
  2026-12-29. uOR interface scores are comparable with APJ's once referenced against their own
  native; **its motif definition is not**, because the alanine scan that chose the motif ran on
  the D model and is not being re-run. uOR sits behind APJ in priority but is **kept** (user,
  2026-12-31), with one design in the synthesis set: the caveat is on which epitope was chosen,
  not on whether that peptide binds, and the second is answerable without settling the first.
- **Both closure routes are carried**, by user decision 2026-12-31. The disulfide route is
  ring-held and chemically sound and 0 of 62 beat native — but that is a scoring claim about
  two chemistries no experiment has compared, so one disulfide is in the set beside the amides.
- **The CLDN6 chimera has a one-residue interface** and is a recommended no-go for scaffolding.
- Open, and both recorded in `STATUS.md`: the self-contact gate rejects 15% of experimental
  protein, and the added-residue clearance gate (a flat 3.0 A with no polar carve-out) alone
  holds out 56 otherwise-clean scorings, including every design that beat its native.

Structures at the top level are the inputs those use:

| file | contents |
| ---- | -------- |
| `9pi9_complex.pdb` | Fab + TROP2 |
| `9v32_complex.pdb` | Fab + CLDN18.2 |
| `cldn6.pdb` | CLDN6 monomer, residues 1-187 |
| `cldn6_9v32fab_complex.pdb` | CLDN6 superimposed into 9v32 in place of CLDN18.2, Fab unmoved (built by `scripts/01_superpose.py` + `02_build_chimera.py`). 56 heavy-atom pairs under 2.0 A — superseded as an input by the relaxed model below |
| `cldn6_9v32fab_relaxed_complex.pdb` | the above after constrained FastRelax, picked from 20 decoys by `scripts/05_pick_relaxed_chimera.py`. 0 pairs under 2.0 A. **This is what `flexddg/cldn6_9v32fab/` actually scans** |
| `uor_complex.pdb` | nanobody + human mu-opioid receptor (OPRM1 66-351), from `Rosetta_9_real_trunc_model_1_flip_fit_J126map-coot-0_flip.pdb` |
| `apj_complex.pdb` | d006 nanobody + APJ/rubredoxin chimera (PDB 5VBL construct), from `d006_lmpnn_fkd2_run7_af3 (1).cif` |

The receptor in each nanobody complex was identified by exact UniProt matching, **not** from the file
names: `Rosetta_9_...` is the mu-opioid receptor and `d006_...` is APJ, which is the reverse of what the
working labels suggested. `prep/` holds the structure-preparation reports and `scripts/` the code that
produced these files.

## What is not in this repo

Run outputs are excluded (see `.gitignore`) because they are gigabytes: `cyclize/*/output/`, `flexddg/*/output/`
(~4.3 GB of TROP2 trajectories plus the CLDN scans) and `motif_scaffold/runs*/` (~3.8 GB of
RFdiffusion output). **`$SCRATCH` purges files untouched for 90 days and is not backed up, so it holds
the only copy of all of that.** Anything that must outlive this phase belongs on Oak or `$GROUP_HOME`.
`motif_scaffold/runs_prod/` is the nearest deadline — last written 2026-10-22/23, so it purges around
**2027-01-20**, and it is not regenerable without re-running RFdiffusion.

Also excluded: `flex_ddG_tutorial/` (a clone of Kortemme-Lab/flex_ddG_tutorial; the files used here are
vendored under `flexddg/flexddg/`) and `flexddg/pipeline/`.

**Revised 2026-12-30 — do NOT delete `flexddg/pipeline/`,** which this file used to say was safe
once CLDN array 49679178 finished. It did finish (2026-10-26), but that is an argument for keeping
the directory, not for removing it: **those scripts are what produced that scan**, they are
gitignored so git holds no copy, and `flexddg/flexddg/` is a restructured package that shares not
one filename with them (`analysis.py`/`runner.py`/`slurm.py` against `summarize.py`/`run_one.sh`/
`array.sbatch`). Deleting them would leave a published result with no reproducible provenance, to
reclaim **64 KB** on a filesystem at 1% of quota. Keep them until the CLDN results are themselves
retired.
