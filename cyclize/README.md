# Cyclising CDR3 hairpin motifs into macrocyclic peptides

`cyclize/` is the package; each target is a directory with a `cyclize.json`. It takes the CDR3 motifs
selected from the flex ddG alanine scans (`../flexddg/`) and closes them into cyclic peptides by amide
or disulfide, holding the ddG-validated binding conformation rigid.

## Where things are (changed 2026-11-13 — read this before following any path below)

```
cyclize/
  cyclize/  bin/  scripts/  tests/     code. No data.
  runs/                                ALL output, one directory per run
    README.md                            the index -- start here
  logs/                                slurm logs
```

Run directories are named `<YYYYMMDD>_<stage>_<jobid>[.STATUS]`, each with a `PROVENANCE` file saying
what it is and what it came from: `.FINAL` deliverable, `.VOID` conclusions wrong, `.SUPERSEDED`
correct but bettered, `.CRASHED`. **`runs/README.md` names which directory holds the final relaxed and
scored structures.** The four target directories moved into `runs/archive/` as
`2026-10-29_designs-{apj,uor,apj-i1,uor-i1}.VOID/`, their contents being the archived 2026-10-29 design
set (0 of 311 chemically valid); their `cyclize.json` files remain the reference configs. Paths
elsewhere in this document that predate the move may still be stale; `runs/README.md` and `PROVENANCE`
are authoritative.

| target   | complex                | scaffolds                   | receptor | scan source          |
| -------- | ---------------------- | --------------------------- | -------- | -------------------- |
| `apj`    | `../apj_complex.pdb`   | `../apj_scaffolds/*.pdb`    | chain B  | `../flexddg/apj_nb/` |
| `uor`    | `../uor_complex.pdb`   | `../uOR_scaffolds/*.pdb`    | chain B  | `../flexddg/uor_nb/` |
| `apj_i1`, `uor_i1` | as above     | as above                    | chain B  | as above             |

`apj_i1` and `uor_i1` are the i+1 turn sweep (`redesign_i1`, amide route only). Their configs are
byte-identical to `apj`/`uor`'s apart from the title, `routes` and `redesign_i1`, so they share the same
complex and scaffolds and need no separate input relax or motif re-excision — only a different
turn-seed enumeration. They are separate targets so `setup` cannot overwrite the finished grid. All four
are also targets in `scripts/run_geometry_test.py`'s `RELAXED`, which is what the rebuild chain actually
reads; the i1 pair was added there on 2026-11-13, having been missing since the 2026-10-30 rebuild.

Everything lives in `$SCRATCH`, which purges files not modified for 90 days: push this repo, and copy
final designs and summaries to `$GROUP_HOME` or Oak.

## The register is the whole design constraint

Both CDR3s are antiparallel beta-hairpins, and every backbone H-bond in both obeys **i + j = 209**:

```
APJ:  95<->114  97<->112  99<->110  101<->108  103<->106
uOR:  95<->114  97<->112  99<->110  101<->108
```

Three consequences, and they drive every decision in this package:

1. **A motif is usable only if `first + last == 209`.** All six scaffolds satisfy it. Because i and
   209 - i are always an odd number of positions apart, an on-register motif always has an **even**
   residue count -- parity is the symptom, the register is the cause. `cyclize register <target>`
   checks this; `setup` refuses an off-register scaffold outright.
2. **Closure must add 0 or 2 residues, never 1.** The two termini of an on-register motif are a
   reciprocal H-bonded pair (101 N...O 108 at 2.81 A and back), which is why they sit only 4.6-6.3 A
   apart. An odd insertion shifts the ladder by one and unzips it. This is why asymmetric disulfides
   (append one end, mutate the other, = +1) are deliberately not enumerated.
3. **Direct head-to-tail amide is geometrically dead.** A trans peptide bond needs Ca-Ca ~3.8 A; the
   termini are 4.6-6.3 A apart. Amide closure starts at 2 added residues.

## Routes

| route   | added | ring       | what it does                                                     |
| ------- | ----- | ---------- | ---------------------------------------------------------------- |
| `amide` | +2    | motif + 2  | a seeded beta-turn bridging the terminal pair                    |
| `ssapp` | +2    | motif + 2  | one Cys beyond each terminus (prepend + append), S-S between them |
| `ssmut` | 0     | motif      | both terminal residues mutated to Cys, stapling the native pair   |

`ssmut` is only offered where the terminal pair's **Cb-Cb already sits in the natural disulfide window
(3.4-4.6 A)**; Cb position is fixed by the backbone, so a pair outside that window can never be stapled
by mutation, no matter how it repacks. Measured on the relaxed scaffolds, only **uOR/short (Cb-Cb 4.25
A)** qualifies; the other five are 5.57-6.20 A and need Cys appended on free backbone instead.

**Cb-Cb in the window is necessary, not sufficient, and `ssmut` is 0 of 50 because of it.** Passing the
Cb screen does not mean the full 6D geometry supports a bond, and `ForceDisulfides` declares one
regardless: S-S came out at **1.56 A** against an ideal 2.05, chi3 outside the gauche window in all 50.
Since 2026-11-13 the route emits **`Disulfidize`** instead (`protocol.ssmut_disulfidize`, default on),
which validates the pair against native disulfide 6D geometry (`match_rt_limit`) and declines it if it
does not fit. `min_loop` is emitted explicitly as the real sequence separation — its default of 8 would
silently reject the 1<->8 ring that is the only case `ssmut` is ever offered for — and `set1`/`set2`
confine the search to the route's own pair rather than letting it staple anywhere.

**MEASURED 2026-12-29, and `Disulfidize` does not decline it either**
(`runs/smoke-tests/2026-12-29_ssmut-disulfidize.FINAL/`, first ssmut build since the swap, first
against the relaxed inputs). It **accepts** at the default `match_rt_limit=2.0` (log:
`DisulfidizeMover: DISULF 1x8`, both residues typed `CYS:disulfide`), giving SG-SG **2.584 A** against
the (1.90, 2.20) gate and chi3 **21.4 deg** against (60, 120): 10/10 "closed" by the build's own
report, **0/10 valid**. The bond is still *declared* where the backbone cannot support one, at 2.58 A
instead of `ForceDisulfides`' 1.56 A -- same defect, opposite sign, `validate.py` catches it either
way. **All 10 structures are identical to three decimals**, the real lesson: `ssmut` samples nothing
and relaxes with `bb="0"`, so `nstruct > 1` is pure waste and no amount of it will form this bond.
Letting the termini relax is a separate change, not made.

**Treat `ssmut` as a dead route and do not build it into a cohort.** It was always tiny: uOR/short is
the *only* qualifying scaffold, so the route is one variant -- exactly what the 3750-row gate table
says (amide 1800, ssapp 1800, ssmut 150, every one of the 150 `uor/short`). Reopen only alongside
backbone freedom at the termini, re-measuring `match_rt_limit` then. `ssapp` is deliberately unchanged:
it appends its cysteines and GenKIC closes the ring around them, so there the forced bond is one the
geometry already supports (median 2.05-2.06 A against an ideal 2.05).

## Turn seeding

A hairpin-capping turn must be type I' or II' (the mirror types; I and II impose the wrong sheet twist),
and both need **positive phi at i+1**. Residue identity is what makes that reachable, so seeding the
identity is seeding the geometry:

| residue | accessible phi      | why                                                       |
| ------- | ------------------- | --------------------------------------------------------- |
| Gly     | either sign         | no Cbeta                                                   |
| D-Pro   | **+63 +/- 15 only** | pyrrolidine ring                                           |
| L-Pro   | **-63 +/- 15 only** | ring, mirrored -- so **never legal at i+1**                |
| Asn     | - preferred, + reachable (~+55) | side-chain-to-backbone H-bond stabilises alphaL |

`variants.check_seed` enforces this, so a seed pair that cannot make the turn type it claims is a hard
error rather than a wasted run. The five seeds tried are in `variants.TURN_SEEDS`.

### Sweeping i+1 (`redesign_i1`)

The five hand-picked seeds leave almost nothing to chemistry: four of the five put **Gly at i+2**, and
four put Gly or D-Pro at **i+1**. The one position the closure chemistry allows us to redesign without
disturbing anything else is i+1 of the amide route — i+2 stays Gly, the disulfide routes add only
cysteines, and the pinned motif is never edited. `variants.sweep_seeds()` enumerates it, gated by
`FIXED_IDENTITIES` (Gly, Pro, D-Pro and the cysteines are there for geometry or for the S-S, so
redesigning them would destroy what makes the variant work).

**This is enumeration, not Rosetta design, and that is deliberate.** Identity at i+1 *is* the geometry:
GenKIC's `randomize_backbone_by_rama_prepro` perturber draws that residue's torsions from its own
Ramachandran table, so the backbone must be re-sampled per identity regardless. Mutating i+1 on an
already-closed backbone would force the new residue into the torsions chosen for the old one, and any
`rama_prepro` measured afterwards would be scoring it against the wrong backbone. Since the space is a
single position, enumeration is exhaustive where packing would only sample it — and it needs no
PackRotamers, no resfile and no D-rotamer handling anywhere in the protocol.

`PHI_POS` admits **every** D residue. `rama_prepro` has no D tables of its own: it mirrors the L table
(`core/scoring/RamaPrePro.cc:100`, *"Score tables are loaded for L-amino acids; D-versions are
mirrored"*), so a D residue's favoured basin is the mirror of its L counterpart's, which is the
positive-phi region. D-Pro remains the special case — its ring narrows that to about +63 rather than
merely allowing it. D residues are spelled `D` + name3, generated by the chiral-flip patch
(`database/.../patches/D_AA.txt`, `NAME D`, selector `PROPERTY L_AA`).

That gives **21 legal identities** at i+1: ASN ASP HIS SER and 17 D residues. Probed end to end against
rosetta/3.14 with `cyclize smoke` — `DTRP`, `DARG`, `DGLU` and `DILE` each closed 2/2, placed the right
residue (`DTR`, `DAR`), positive phi at i+1 (+101.5, +140.9). Two names are **invalid**, for the same
reason each time — the patch selects on `PROPERTY L_AA` and names the result `"D" + name`, so anything
that is not an L_AA base type has no D form: **`DGLY`** (glycine is achiral — use `GLY`) and **`DCYD`**
(`CYD` is a variant, not a base type — use `DCYS:disulfide`; see the sampling section below for what
that one cost). Probe resname validity for anything new here; a bad one does not error, it silently
closes 0/50.

**Result: i+1 identity does not change the backbone.** Measured 2026-10-29 over 126 variants and 2483
passing structures, then clustered to almost nothing: on apj/short, 20 i+1 identities and 850 passing
structures give **2 backbones** at 1.0 A, 656 of them in a single cluster; apj/long 3 over 340,
uOR/medium **1** over 299, uOR/long 2 over 232. Only uOR/short keeps spread (8 over 549). The sweep
answered its question in the negative: i+1 is **conformationally inert**, and a pass count per identity
carries no structural information. The earlier reading ("D-Ala is not special -- six identities all
close 50/50") is true but trivial, those six being one backbone wearing six side chains. What this buys
is what the sweep was for: i+1 can be chosen on chemistry and on interface score without costing
closure. Caveat: the sweep is amide-only, so some of the collapse against the 55-variant grid's 5-6
clusters per scaffold is route homogeneity -- `ssapp` supplied most of the grid's conformational
diversity. Reproduce with `python3 scripts/degeneracy.py apj uor apj_i1 uor_i1 --csv-dir=scripts`; the
cross-variant block at the end of each target is the relevant one.

#### The rebuilt i1 cohort (2026-12-16)

The 2026-10-29 numbers above come from `runs/archive/2026-10-29_designs-{apj,uor}-i1.VOID/`, which
predates the anchor-junction fix and `omega_trans`. The cohort was **rebuilt**, not rescored, as array
52281659 into `runs/2-builds/2026-11-13_i1-sweep/`: 8 cells (2 targets x 2 scaffolds x {omega, loop7}),
amide only, 1050 structures each. It **reproduces the inertness conclusion independently** — on
`apj_i1/short/omega`, 683 structures that pass the placement-independent gates collapse to 37
conformations at 1.0 A, all 21 identities still represented, median basin 19 structures — and it looks
*better* than the parent cohort, which is the result the sweep was for: seed-handedness failures fall
from 339/600 to 73/1050, cis bonds from 562 to 0, and intrinsic validity reaches 71.5% on
`apj_i1/short/omega`.

**`uor_i1` is not interpretable yet.** It carries defect B (D-PHE106 survives the input relax), and both
its omega cells produced **0** valid structures; its only non-empty cells are loop7 (183 and 138 valid).
It was built for symmetry with `apj_i1` and stays unreadable until the input is repaired.

Downstream, the i1 branch is relaxed from **representatives, not from every passer** —
`scripts/representatives_rescore.py`, one structure per cluster, emitting `rescore.csv`'s own schema so
`relax_rescore.py --plan` consumes it unchanged. That is what makes the inertness finding pay: the relax
cost drops without losing an identity. It also means **i1 counts are not comparable to the 431 cohort's**,
which was relaxed without the reduction. **The reduction is 4.4x over the cohort, not the 18.5x that
`apj_i1/short/omega` suggests** — 1472 selected structures to 336 representatives, 188 of them
singletons. Degeneracy is extremely uneven and `short/omega` is the outlier, so sizing any future run
from one cell will underestimate it:

| cell | selected | representatives | cut |
| --- | --- | --- | --- |
| `apj_i1/short/omega` | 683 | 37 | 18.5x |
| `apj_i1/short/loop7` | 514 | 121 | 4.2x |
| `apj_i1/medium/loop7` | 168 | 117 | 1.4x |
| `uor_i1/short/loop7` | 79 | 38 | 2.1x |
| `uor_i1/medium/loop7` | 28 | 23 | 1.2x |

`loop7` releases more of the motif to GenKIC than `omega` does, so it samples a genuinely wider
conformational space and collapses far less. The cheap cell is the one that was measured first.

## What the sampling actually does, and what it cannot

Measured during development on apj/long; these are the non-obvious results worth keeping:

- **GenKIC's 3-residue loop minimum is a hard floor, not a working configuration.** With CA pivots on
  three consecutive residues all six pivot torsions are solved by the closure algebra and only the
  omegas stay free, so the system is effectively determined: 2000 attempts gave zero solutions.
  `variants.TARGET_LOOP` = 5 releases enough cold motif residues to leave real sampling freedom.
  Scaffolds that cannot reach it are flagged `underdetermined` in `setup.log`.
- **`rama_prepro_check` is the dominant throttle.** 4 structures x 5000 attempts: filter off 4/4 closed,
  cutoff 5.0 gave 1/4, cutoff 1.0 on the seeded residue gave 0/4. It is therefore **off by default**
  (`protocol.rama_cutoff: null`); backbone quality is judged after the fact instead.
- **A seeded residue cannot be a pivot and keep its chirality.** D-Pro as pivot 1 came out at phi -55
  and +145, which its ring forbids. But moving the pivot off it starves the closure (0/4 at any cutoff).
  So pivots stay spread and `validate` checks the seed's phi sign afterwards -- expect to discard
  roughly 30% of closed designs on handedness.
- **D-Pro was tried first and it does not survive the ring.** `DPRO-GLY` is `TURN_SEEDS[0]`, the
  gold-standard beta-hairpin nucleator, and 600 structures were built (both targets x both
  scaffolds x 150). Through `relax_rescore.selected()` over the 431 build gate it yields **3
  placement-independent passers of 600** (apj 2, uOR 1) against `GLY-GLY`'s 106 and `CYD-CYD`'s
  149, and **0 of those 3 produce a clean relaxed design** -- no `DPRO` variant and no lowercase
  `p` appears in any of the 223 final rows. The cause is placement-independent and intrinsic:
  closure O...N out of range in **223/600** against `GLY-GLY`'s 166, `omega_max_dev` median
  **20.2** against 15.1. The phi lock at +63 that makes D-Pro a good nucleator is what strains
  this closure. Its loudest gate-CSV complaint is the added-residue clearance (the ring sitting
  into the receptor, 324/600, median 2.52 A) but that is **not** the cause of death:
  `selected()` exempts `('motif residue', 'added residue')` as rigid-placement artifacts under
  standing decision 8.
- **The motif must be pinned explicitly.** An unrestrained `FastRelax` moves it ~5 A and discards the
  entire point of grafting a validated conformation. Relax is confined to the GenKIC loop by MoveMap and
  the motif pinned by CA coordinate constraints; measured motif RMSD is then 0.56-0.99 A.
- **Rosetta does not preserve the input coordinate frame.** RMSD must be measured after superposition;
  comparing raw coordinates reports several angstroms of pure rigid-body displacement.
- **Rosetta writes D-amino acids as `HETATM`**, with name3 `DPR`, `DAL`, `DCS` etc. A reader that only
  takes `ATOM` silently drops every designed turn residue.
- **There is no `DCYD`.** The disulfide-bonded cysteine is `CYD` for L, but the D form must be spelled
  **`DCYS:disulfide`** -- `DCYD` fails with "The residue DCYD could not be generated", which is why 9 of
  12 `ssapp` variants per target closed 0/50 on the first submission while all three `CYD-CYD` ones
  reached 50/50. Probed against rosetta/3.14: `CYD` ok, `DCYS` ok, `DCYS:disulfide` ok, `DCYD` invalid,
  `CYD:D` invalid. `variants.CYS_FORMS` therefore carries `(label, resname)` pairs, since the colon
  cannot appear in a variant id.
- **A disulfide variant id is written in the REVERSE order of the residues it appends.**
  `variants.py` builds `id = '<scaffold>__ssapp__%s-%s' % (a_label, b_label)` but
  `added = [b_res, a_res]`, and `added[0]` becomes position 1. So `CYD-DCYD` puts the **D-Cys at
  position 1** and the L-Cys at position 10 — verified in the shipped PDB
  (`...CYD-DCYD__short_0035`: `DCS P 1`, `CYS P 10`, `SSBOND DCS P 1 CYS P 10`). The *sequences*
  everywhere downstream are correct, because they are read off the structure; it is the *label*
  that reads backwards, and it is printed next to the sequence it appears to contradict. Read the
  sequence, not the id, for which terminus is D.
- **The cohort covers 3 of the 4 Cys pairs and 3 of the 5 turn seeds, by truncation rather than by
  judgment.** `run_geometry_test.py` takes the first `--max-variants` (default **3**) of each
  route, and enumeration order puts `DCYD-DCYD` fourth — so **the all-D pair was never built**.
  The amide route is cut the same way by the default `--seeds` (`DPRO-GLY,ASN-GLY,GLY-GLY`),
  which drops **`DPRO-PRO` and `DALA-GLY`**. Nothing geometric or chemical was ever measured
  about the three omitted variants in this generation; `DPRO-PRO` was built only in the
  pre-2026-10-30 set, which is invalid (see `ARCHIVE.md`). Raise `--max-variants` to 4 and pass
  all five seeds to close the grid.
- **A disulfide closure needs explicit `randomize_dihedral` perturbers.**
  `randomize_backbone_by_rama_prepro` aborts on a residue missing a polymer connection, and in the ssapp
  topology the ring closes through the S-S, so both Cys are polymer-terminal. Simply excluding them from
  that perturber is not enough: nothing then moves them off the extended geometry PeptideStubMover
  built, and the sulfurs never meet -- ssapp closed **0/50** that way, with no error, 100,000 attempts.
  `build.ss_torsions` mirrors simple_cycpep_predict's terminal_disulfide setup (the S-S torsion, both
  side chains CA-CB-SG, and what backbone each terminal Cys has), which takes it to 8/8.
- **Sampling saturates long before nstruct 50, so pass counts badly overstate how many designs there
  are.** Clustering the passing structures on N/CA/C RMSD (`scripts/degeneracy.py`) gave **120 distinct
  conformations at 1.0 A** -- apj 52, uOR 68. The variants with the best pass rates are the most
  collapsed, not the most productive: apj `short__amide__DALA-GLY` and `DPRO-PRO` are 50/50 and still a
  single cluster at **0.25 A**. Pooling across turn seeds is worse -- apj's 402 short structures from
  nine seed/route combinations are **5** backbones, uOR's 122 medium are **2**. The pinned motif, not
  the seed, is dictating the closure. Two consequences: more nstruct buys nothing, and anything
  downstream should run on cluster representatives rather than on all 50 members of a cluster
  (`scripts/representatives.py` for the archived layout, `scripts/representatives_rescore.py` for a
  geometry-test tree + its `rescore.csv`).

The motif is located **by position in the design, not by residue number**. Routes that add residues make
Rosetta renumber the pose 1..N, but `ssmut` adds nothing so the input PDB numbering survives (101-108).
A numeric range matches one and not the other, which made uOR `ssmut` report its own motif hotspot Y102
as an "added residue" clashing with the receptor and fail all 50 structures. For `ssmut` the reported
receptor distance is `inf`, correctly: it adds no residues, so there is nothing to check.

### The anchor junction: `PeptideStubMover` builds every appended bond cis (2026-10-30)

Found by the 50344068 geometry test, and the reason that test returned **0 valid structures in all 24
tasks** even in the `omega` arm that was supposed to be the fix.

**The defect.** `PeptideStubMover` builds an appended peptide bond at **omega = 0** -- cis -- and never
sets it; there is no mention of omega anywhere in `PeptideStubMover.cc`. This is not sampling and not
strain: across the 270 geometry-test structures that append anything, the bond measures **0.000 +/-
0.04 degrees**, in every arm, both targets, both routes. A constant, not a distribution.

**Why `omega_trans` does not fix it.** `omega_trans` pins bonds *between consecutive GenKIC loop
members*. The bond joining the motif to the first appended residue is the loop's **anchor junction** --
one residue outside the chain GenKIC closes -- so no perturber can reach it. Trying is not a no-op, it
is fatal: `GeneralizedKICperturber::apply_set_dihedral` searches the atom list *"excluding the anchors"*
and hard-asserts. `FastRelax` cannot repair it either, because the MoveMap freezes motif backbone
(`bb=0`).

**It affects amide and disulfide alike.** `ssapp` is the controlled experiment, because it has two
junctions built by the same mover with the same 0 degree default, one inside the loop and one outside:

| ssapp junction | in the GenKIC loop? | `base` | `omega` | `loop7` |
| --- | --- | --- | --- | --- |
| prepended Cys, 1->2 | yes | 44/45 cis | **0/45** | **0/45** |
| appended Cys, n+1->n+2 | **no, it is the anchor** | 45/45 cis | 45/45 | 45/45 |

`omega_trans` rescues the bond it can reach and never the one it cannot. Only `ssmut` escapes, and only
because it appends nothing. Amide is the same picture: cis at the motif->turn junction in **135/135**
structures, independent of turn seed, target, scaffold and arm.

**One bond caused both remaining gate failures.** It was the *only* cis bond in the `omega` and `loop7`
arms on the short scaffolds -- excluding it takes `cis == 0` from 0/15 to **15/15** -- and the i/i+2
compression across a cis bond was also the worst intra-peptide contact in every structure (`7:C--9:CA`
at 2.63 A).

**The fix** is a `SetTorsion` pinning that one omega to 180, emitted after `PeptideStubMover` and before
GenKIC (`build.py`). It is deliberately independent of `protocol.omega_trans`: this is a build defect,
not a sampling choice, so it applies even in the `base` control. Only the junction is set -- the other
appended bonds are inside the loop, and leaving them to `omega_trans` keeps `base` an honest control for
whether `omega_trans` works.

**The general lesson:** a torsion that no perturber can address and no MoveMap can minimise is fixed at
whatever the pose builder happened to leave it, and a builder default of 0 degrees is chemically absurd
but perfectly silent. When a geometry metric comes back as a *constant* rather than a distribution,
suspect a default, not the sampler.

#### Outcome, measured (array 50395153)

The fix works, and the measurement separates it cleanly from `omega_trans`. Over all 600 `omega`/`amide`
structures scored with the production gate: **zero cis bonds**, against cis in 270 of 270 before.
**`base` stayed broken at 1-2 of 600 even with the junction fix applied**, which is the control that
matters: the `SetTorsion` went into every arm, so if it had been sufficient on its own `base` would have
recovered. It did not. The junction fix *unblocked* `omega_trans`; `omega_trans` is what produces valid
macrocycles.

It also fixed something it was not aimed at. **All six apj/medium tasks had built zero structures** in
50344068; they now build 150/150. Jobs 50391482 / 50394065 found GenKIC's `loop_bump_check` rejecting on
*external* clash 162 times out of 162, while a `nobump` run succeeded in 7 seconds -- the cis junction
was folding the loop into the receptor. No separate fix was needed; the `fix_balanced` / `fix_cside`
candidates in a since-deleted `scripts/repro_apjmed/` were never applied.

**Yields, as re-measured by the 2026-11-06 production-gate rescore.** The geometry test's own gate had
drifted from production in five places (no self-contact or chirality checks, narrower closure and S-S
windows), so its headline "54-78% per arm" was wrong. Through the full gate, apj/amide/`omega` yields
**1 of 300** strictly, or **13 of 300** with the known motif-receptor artifact excluded. Across all 3750
structures **1** passes everything, and **uOR yields zero in every arm of both routes** because defect
B's D-PHE106 propagates into 1499 of its 1950 structures. Geometry stopped being the binding constraint
and motif fidelity became it. Full readout in `../STATUS.md`.

**`omega_max_dev` ~15.07 on essentially every structure is the input, not the build** (settled
2026-11-06). It is the frozen motif-interior pre-proline bond, inherited from the relaxed input and
unreachable because the MoveMap holds motif backbone at `bb="0"`: apj **15.08 deg** at PHE106-PRO107,
uOR **12.68 deg** at PHE105-PHE106, identical across short, medium and long. Benign -- but it means the
column barely discriminates between arms. `run_geometry_test.py` also emits `omega_max_dev_added` over
sampled bonds only (3.13 deg amide / 7.39 deg ssapp on a sample apj structure); **compare arms on that**.

## Clash thresholds

Two separate thresholds have each been caught rejecting the native structure. The pattern is worth
naming: **a geometric gate must be calibrated against the native before it is trusted, and a gate that
does not distinguish atom types will score hydrogen bonds as collisions.**

`validate.clash` defaults to **2.2 A, not 3.0**. The native APJ interface packs motif residues to
2.44-2.80 A of the receptor (F104 2.44, E108 2.65, K110 2.70), so a 3.0 A cutoff rejects the native
structure itself; 2.2 A is below anything observed natively, so it flags only real overlap.

The **intra-peptide** clash gate repeated the mistake. The geometry test scored every heavy-atom pair
except directly adjacent residues, with no regard for atom type, and demanded 3.0 A. Run against the
relaxed inputs that metric reads **2.76-2.81 A on every scaffold** -- i.e. it rejects the native motif --
and the offending contact is always a hydrogen bond: `101:O--108:N`, the apj beta-turn, and
`105:O--107:NH1`, the uOR arginine. This is the same type-blindness flagged once before at 3.4 A; the
threshold was lowered to 3.0 and the blindness kept, so the gate still failed the native.
`run_geometry_test.py` now skips donor/acceptor (N/O with N/O) pairs, which puts the natives at
**3.05-3.26 A**. Note the uOR margin is thin (3.05); do not raise the threshold without re-measuring.

### And it happened a third time: C-O and C-N are gated as if they were C-C (2026-12-21)

The fix above split pairs **N/O-to-N/O** against **everything else**. "Everything else" lumps C-O and
C-N in with C-C at 3.0 A, and they do not pack like C-C. Measured in
`runs/5-analysis/2026-12-21_self-contact-calibration/` (`scripts/selfcontact_calibration.py`, analysis
only):

* Of 131 failing structure-scorings in the i1 tight arm, **96 are C-O and 35 are C-N. None is C-C.** 74
  of them are between residues **two apart** -- local backbone/sidechain packing, not the ring passing
  through itself, which is what the gate was written to catch.
* The failures are not overlaps. 92 of 130 sit within 0.2 A of the line and the worst in the whole arm
  is **2.54 A**, against the archived set's 0.64 A self-intersections.
* **The same function rejects 15% of experimental protein.** Sliding 10-residue windows: 9v32 Fab H 8%
  under 3.0 A, 9v32 antigen A 17%, apj receptor 10%, minimum **2.66 A**.

So the section's own rule -- calibrate against the native before trusting a gate -- had been applied to
the natives' *hydrogen bonds* and not to their *carbon packing*. First percentile of experimental
protein, by class: **C-C 3.22, C-polar 2.81, polar-polar 2.30**. A three-way split at those values takes
design rejection from 44% to 18% while taking false rejection of real protein from 15% to **3%**:
strictly better on both sides, and nothing genuine escapes, since no C-C contact in the cohort is below
3.02 A.

**Proposed, not applied** -- it reshuffles every selection in the project, so it is the user's call. It
is also free to defer: the gate runs in `analyze_relax.py` over the `post_*` columns already on disk, so
adopting it is a re-analysis and never a Rosetta re-run. Two caveats: the controls are windows of
**folded** protein, whose cores pack tighter than a 10-residue macrocycle needs to, making them a floor
rather than a target; and the C-C bucket contains sulfur, which is irrelevant for an amide-only cohort
but needs its own class before these numbers touch `ssapp`.

## Scoring a closed design

### Reading a cyclic pose naively gives the wrong `rama_prepro`, silently

`rama_prepro` is a **two-body** term on consecutive pairs: the value "for residue i" lives on the pair
`(i, i+1)`, and the cyclic wrap term is the row `(1, N)`, belonging to residue N. Reading an
amide-closed design with `score_jd2`, `per_residue_energies`, `residue_energy_breakdown` or plain
`rosetta_scripts` reports a phi(1) taken from the atom-tree root stub rather than from the geometry
(measured: -46.2 deg against a true 176.9 deg), and so gets the seam residues wrong.

The decisive test is **cyclic-permutation invariance** -- renumber the same ring so residue 8 becomes
residue 1 and rescore. A correctly handled cyclic pose is bit-identical; the naive read is not, and it
moved the total from 31.78 to 36.63 purely by changing where the numbering starts, so the error is
silent *and* variable, not a constant offset you could ignore. On `apj
short__amide__ASN-GLY/short_0001.pdb` the naive total is 22.755 against a true 29.356, and the
understated residues are 10 (by 3.6 REU) and 1 (by 3.0 REU) -- exactly two thirds of that variant's
GenKIC loop `[9, 10, 1]`. The term is wrong precisely where the turn is.

Rosetta writes a `LINK` record for the cyclization bond and reads it back, but the LINK only
half-works: it suppresses the charged-terminus patches while leaving the torsion bookkeeping wrong.
Stripping the LINK is worse -- residue 1 picks up `NtermProteinFull`, `rama_prepro(1)` collapses to
0.000 and `fa_rep` jumps from 199 to 986. **No command-line flag fixes this.** The fix is one mover:

```xml
<MOVERS><PeptideCyclizeMover name="cyc" residue_selector="pep"/></MOVERS>
```

It replaces `ModifyVariantType x2 + DeclareBond` (verified identical), works even on a PDB with the
LINK stripped, and also adds cyclization constraints to the pose -- harmless under `ref2015`, which
carries no constraint terms, but **not** under a constraint-weighted function (see the relax run below,
where exactly that cost a whole half-run). Two further rules:

- **For a per-residue breakdown, use `residue_energy_breakdown`, not `PerResidueEnergyMetric`.** The
  metric splits every pair 50/50 between its two residues (verified: res1 = 5.487 = half of
  `(1,2)`=5.017 plus half of `(1,14)`=0.4695), which leaks half of each boundary residue's rama into
  its neighbour -- fatal when the whole point is to sum over a subset.
- **Pass the cyclized pose on as a binary silent file.** It round-trips the declared bond and variant
  types; a PDB does not, and writing one puts you back in the naive state.

### The disulfide routes take the opposite rule

For `ssapp`/`ssmut` the backbone genuinely is linear, closed through S-S (measured on
`long__ssapp__CYD-CYD`: d(C14,N1) = 4.09 A, d(SG1,SG14) = 2.42 A). Rosetta picks the disulfide up from
`SSBOND`/geometry with no flag, so **the naive read is the correct one here**. **Never apply
`PeptideCyclizeMover` to an ssapp or ssmut design**: it will force an N-to-C amide across that 4.09 A
gap and report 27.861 instead of 17.828, with no error raised. Note also that residue 1 has no
preceding residue and residue N no following one, so `rama_prepro` does not exist for either appended
Cys -- the two residues `ssapp` actually adds cannot be judged by this term at all.

#### The same rule was broken three times (found and fixed 2026-11-06)

The principle -- **a disulfide-closed ring has no last-to-first peptide bond, and the ring it does have
must be declared before anything minimises it** -- was stated here and then violated in three places:

* `scripts/run_geometry_test.py` walked the ring cyclically for every route, measuring the
  non-existent bond. Over all 1950 ss structures this moved the `omega_max_dev` median from **15.1 to
  43.0 deg** and cut `cis == 0` from **1355/1950 to 339/1950** -- the entire basis of the "disulfide
  routes are still broken" conclusion. They are not: the real S-S runs a median **2.05-2.06 A**.
* `cyclize/analysis.py` called `validate.check()` without `route`, which defaults to `'amide'`, so
  **production analysis scored every disulfide as an amide** -- phantom bond walked, `closure_ON`
  measured between the two Cys instead of the S-S. It also omitted `expect_d`, so every deliberate D
  residue counted as a chirality error.
* `scripts/interface.py` emitted `PeptideCyclizeMover` for amide and, for the disulfide routes,
  **nothing at all** -- the mirror image, the real bond never declared -- while passing no
  `-in:detect_disulf`, so the S-S survived `FastRelax` only if Rosetta happened to autodetect it.
  `xml()` now takes `disulfide="a:b"` and emits `ForceDisulfides` ahead of the relax, which is to the
  disulfide routes what `PeptideCyclizeMover` is to the amide one. (The build never relied on
  autodetection: it emits `ForceDisulfides` at `build.py:282` and runs `-in:detect_disulf false`.)

All three now pass `route` (or declare the ring), and `run_geometry_test.py` imports every threshold
from `validate` rather than restating it. Pinned by `test_geometry_test_gate_parity`,
`test_analysis_passes_route`, `test_interface_declares_the_ring`. **The general lesson: a test or an
analysis that restates the gate instead of calling it will drift from it, and the drift is silent.**
Once scored correctly, what the disulfide routes actually fail on is **motif drift** -- ssapp holds the
transplanted motif *worse* than amide (486/600 against 380/600 in the `omega` arm), the opposite of
what its cleaner ring geometry suggests.

### `scripts/rescore.py`

Implements all of the above: splits structures by route, runs each group under the right protocol,
hands the pose on as a binary silent, and sums the breakdown's pair rows over the variant's
`rosetta_loop`. Two details in the arithmetic worth knowing before trusting a column:

- **The wrap pair `(1, N)` belongs to residue N, not residue 1.** Attributing it to 1 moves the turn's
  largest contribution onto a pinned motif residue and quietly flatters the loop score.
- **`rama_loop` is blank, never 0.0, when nothing scored.** `ssmut` has an empty GenKIC loop, and a
  zero there sorts to the top of a ranking as if it were the best turn in the set. `n_loop_scored`
  shows how many of the loop's residues actually carried a value.

Validated two ways. Rescoring `short__amide__ASN-GLY/short_0001.pdb` reproduces 29.356 with every pair
matching to the digit. And comparing each representative's run-time `score.sc` against its clean
rescore separates the routes exactly as the phantom-bond bug predicts: `ssapp` **+10.61 mean (+9.42 to
+12.22, n=28)**, `amide` +4.06 mean (+0.84 to +7.69, n=23). The ssapp offset is the phantom -- nearly
constant, the predicted size, absent from the clean read. The amide offset is smaller and variable,
most likely PDB coordinate rounding through a steep potential, but **not confirmed**. It does not
affect ranking, since every structure is rescored by the identical path -- but **a rescored number is
not comparable to a number lifted from `score.sc`**.

### Interface score

The outputs are **peptide-only, chain A**; the receptor is never present during a run. Any interface
score therefore needs a two-chain complex built first, by applying `validate.superimpose_on_motif`'s
transform and concatenating the receptor chain.

Use the RosettaScripts form (`PeptideCyclizeMover` + `InterfaceAnalyzerMover` + `Ddg` filter,
`pack_separated="true"`) rather than the standalone `InterfaceAnalyzer` app: ~2.4 s/structure against
~2.0 s, and the premium buys cyclization in the same process, so the peptide is scored as the
macrocycle it is rather than as a linear chain with charged termini in the binding site. Feed it a `-l`
list so the ~3 s startup is paid once per batch. For comparison, the flex ddG protocol costs **~19
CPU-hours per point** (1944 s x 35 trajectories) -- a validation tool for a shortlist, never a ranking
tool.

**A repack alone is not enough, and it makes or breaks every number here.** Raw superposed, `fa_rep`
dominates both: an unrepacked probe gave `dG_separated` +226 and `ddg` +93, since even a 0.71 A motif
superposition leaves the turn clashing. With the sidechain repack `pack_separated="true"
pack_input="true"`, apj's 52 representatives ran -25.2 to positive. **But a sidechain repack cannot
escape a backbone overlap**, and `validate`'s 2.2 A filter is measured on the *motif*, not on every
transplanted sidechain, so complexes with sub-1.0 A interchain pairs passed it. A **CA-restrained
relax** before scoring moves uOR from +367/+913 to -14/-33 and apj a further 15-25 REU.

So: **every as-is (no-relax) interface number ever committed is suspect**, uOR's catastrophically and
apj's by 15-25 REU. `interface.py` was rewritten 2026-10-30 and no longer works that way -- the
restrained relax is in and default-on, along with `--native` (`dG_vs_native` = design − native), `-ex1
-ex2`, `motif_rmsd_relaxed` and `pep_shift`. Cost went from ~3.6 s/structure to **minutes**, so it is
an sbatch job now. `dG_separated` is a binding score in REU with no reference-state correction: only
ever a relative ranking, and never a ddG.

**The measured relax arm** (`scripts/relax_interface.sbatch`, job 50216944, 6 uOR + 3 apj, as-is vs
CA-restrained FastRelax sd 0.5 A; results were in `scripts/relax_iface/`, deleted in
`b431d16` and now recoverable only with `git show b431d16^:<path>` -- see `../STATUS.md`,
"Repo hygiene"; logs
`logs/relax_iface_50216944_*.out`). The as-is arm is validated -- it reproduces
`long__amide__DPRO-GLY__c00` at 367.635, matching the committed CSV exactly.

| structure                     | as-is `dG_separated` | relaxed | closest approach |
| ----------------------------- | -------------------- | ------- | ---------------- |
| uor `long__amide__GLY-GLY`    | +369.2 | **-33.0** | 0.77 -> 2.88 A |
| uor `long__ssapp__DCYD-DCYD`  | +401.1 | **-29.9** | 1.45 -> 2.85 A |
| uor `medium__amide__ASN-GLY`  | +526.0 | **-31.2** | 1.14 -> 2.45 A |
| uor `long__amide__ASN-GLY`    | +367.3 | **-24.1** | 1.29 -> 2.73 A |
| uor `short__ssmut__CYS-CYS`   | +913.0 | **-20.8** | 1.09 -> 2.64 A |
| uor `long__amide__DPRO-GLY`   | +367.6 | **-14.2** | 1.15 -> 2.76 A |
| apj `short__ssapp__DCYD-DCYD` | -19.4  | -44.5     | 2.49 -> 2.52 A |
| apj `short__amide__DPRO-GLY`  | -20.7  | -37.4     | 2.44 -> 2.57 A |
| apj `short__ssapp__CYD-CYD`   | -22.4  | -36.8     | 2.36 -> 2.51 A |

The ~400 REU was **this protocol's refusal to relieve backbone**, not the input model: one sidechain
overlap no rotamer can escape dominated the entire number. Three things bound that conclusion:

- **The relax arm is not a neutral control.** apj improves 15-25 REU too, so relaxed and as-is numbers
  are not comparable and the whole set must be rescored before anything is ranked. The relaxed
  ordering already differs: `short__ssapp__DCYD-DCYD` (-44.5) overtakes `short__amide__DPRO-GLY`
  (-37.4).
- **The relief comes from moving the design.** The receptor barely moves (CA RMSD 0.13-0.17 A) but the
  peptide does: 0.43-0.72 A on uOR, up to **1.26 A (max 2.88 A)** on apj `short__amide__DPRO-GLY`,
  against original motif RMSDs of 0.09-0.65 A. That is why `motif_rmsd_relaxed` and `pep_shift` exist
  on every row: a relaxed pose scoring -33 cannot be claimed to still present the pharmacophore unless
  those columns say so. If the shift is large across a set, the protocol needs motif-atom restraints
  rather than CA-only. (Restraining motif *sidechains* to native is the named open item.)
- `dG_cross` reads 0.000 in every relax arm (the `VirtualRoot` changes the fold tree). Use
  `dG_separated` and `ddg`, which are consistent across both arms.

**The uOR native-pair "floor" does not exist.** An as-is control scoring the native motif:receptor pair
gave uOR `dG_separated` +34.4 / +41.7 / +45.2 against apj's -5.7 / -12.9 / -19.1, and was read as a
floor under every uOR number. Relaxed uOR designs (-14 to -33) score *below* it, so the control was
itself measuring clash. **Do not quote +34 to +45.** A residual uOR-vs-apj gap of roughly 10-25 REU
survives under relax and is plausibly real model strain, but it is unquantified until re-measured under
the relax protocol -- which `--native` (on by default) now makes reproducible. The old caveat that "no
committed script reproduces the native control" is closed.

### The relax run: `scripts/relax_rescore.py` + `relax_rescore.sbatch` (array 51808648 onward)

The 431-structure cohort, selected from 3750 by placement-*independent* gates only (cis, omega,
closure/S-S, self-contact, chirality, motif drift over the pinned residues) -- the receptor gates
cannot select what to relax, since judging them is the point. apj 357 + uOR 74; by route apj amide 110
/ apj ssapp 247 / uOR amide 6 / uOR ssapp 68. `ssmut` contributes nothing, failing the
placement-independent gate before it gets here. Two arms (`loose` = every CA at `RELAX_SD` 0.5 A;
`tight` = motif CA at 0.1 A, everything else at 0.5) x 431 = **862 structure-scorings in 52 chunks**. A
structure clearing the receptor in BOTH arms had a genuinely relievable clash; one clearing only in
`loose` cleared it by abandoning the motif. **Neither arm is interpretable alone.**

The arms exist because the original relax had one `CoordinateConstraintGenerator` with **no
`residue_selector`**: every CA -- motif, added turn residues, all ~350 receptor residues -- on the same
`sd=0.5` leash. Right for relieving a rigid-placement clash, wrong for asking whether the clash is
relievable *without* abandoning the motif, whose cheapest escape is sliding the pharmacophore. `xml()`
now takes `motif_resnums` + `motif_sd`. **Note the asymmetry this removes: the build freezes motif
backbone at `bb="0"` while the scoring relax had let it move as freely as anything else -- rigid where
the motif is constructed, loose where it is judged.**

**Both halves are complete, and as of 2026-12-30 both are RING-HELD** (`runs/README.md` has the
current directories; the 2026-11-10 ssapp and 2026-11-13 amide dirs are the unrestrained relaxes
they supersede, kept as the paired "before"): ssapp 630 rows, amide 232 rows. No combined 862-row
table exists on disk; concatenate in the analysis.

After the relax it re-runs `validate`'s geometry gates **on the relaxed pose** (the `post_*` columns).
Nothing in the pipeline did that before, and it matters: FastRelax moves backbone under a CA-only
restraint, leaving omega and the closure geometry free. **Expect ring damage and read `post_*` before
any dG.** On the amide/`loop7` smoke pair the relax drove `omega_max_dev` from 15.03 to **38.43 and
77.43** and pulled a closure carbonyl from an ideal 2.240 A to **1.593**, *reintroducing* the
misplaced-O defect; `n_cis` stayed 0, so twisted, not flipped. Do not generalise from n=2: the
ssapp/`omega` validation chunk
(`runs/smoke-tests/2026-11-10_pre-submit-validation.SUPERSEDED/chunk_0007.csv`) came back at 16.48 and
19.72 with S-S at 2.034 and 2.21 A, essentially undamaged -- ring damage is route- and arm-dependent.
That chunk is also the first sign the protocol produces binders: `dG_separated` **-43.5 and -42.8**
over ~2030 A^2 against the as-is best of -25.2; two structures, unconfirmed, not a result, but the
first numbers from a relaxed, chemically-gated, pinned-fit pose.

**Cost, measured on the array rather than estimated.** `ssapp` ~4.4 min/structure and **315 of the
431**, so it governs the wall clock: about **55 CPU-hours** for the original run. `amide` was ~2.4
min/structure until 2026-11-13 and is now **~7 min/structure**, because scoring the cyclize
constraints (atom_pair/angle/dihedral, previously at weight 0) makes each FastRelax cycle
substantially more expensive. A 20-structure amide chunk lands at ~2.3 h against the 4 h limit.
**Raising `--per-chunk` above 20 means raising `--time` with it.** Rerun a chunk that hits the limit
individually, never by resubmitting the whole array.

**Running it on another cohort:** `WORK` and `GEOM_TEST` must be set together
(`--export=ALL,WORK=...,GEOM_TEST=...`), and `--array` must be passed explicitly from what `--plan`
prints -- the sbatch defaults to a single task on purpose, since the chunk count is data, not a
constant. `--plan` writes `<out>/chunks.json` and submits nothing, `--chunk N` is the array entry
point, `--collect` merges the per-chunk CSVs into `relaxed.csv`. Both scripts run on
`normal,possu,owners` with `--requeue`; `owners` is preemptible and a requeued chunk restarts from
zero, overwriting its own output keyed on the chunk index.

Four bugs were fixed on the way, two of them found by looking at structures rather than numbers:

1. **`motif_rmsd_relaxed` was not a drift measurement.** The CSV paired a pinned-only, re-fitted
   `motif_rmsd` against a whole-motif, in-place `motif_rmsd_relaxed`; the smoke pair read 0.004 ->
   5.524, reported as the relax having walked the motif 5-7 A. It had not moved: the same function on
   the **as-is** complex -- nothing displaced at all -- returns **6.313**, and the relax took it to
   5.524, i.e. *better*. `pick_release` hands 5 of this motif's 10 residues to the GenKIC loop on
   purpose, so they diverge from the native before anything relaxes. `in_place_motif_rmsd` now takes
   `released=`; the whole-motif figure survives as `motif_rmsd_relaxed_all`, which is **not** to be
   gated on. Pinned by `test_in_place_motif_rmsd_excludes_released`. *`interface.py` had the same bug
   one line up* -- `build_complex` called with no `fit=`. Also fixed. **General lesson: compute a
   before/after pair with the same function, or the difference is an artifact of the pairing.**
2. **The clash finding was backwards.** `post_min_receptor_dist` 2.54 A against the 2.2 A gate with no
   as-is baseline looked like "the relax did not clear the clash". With the control: **0.36 -> 2.54
   A** and **0.46 -> 2.45 A**, reproducing 50216944's 0.77 -> 2.88. The clash cleared.
3. **Chunks sharing a work directory.** 52 chunks carry only 20 distinct labels -- a group larger than
   `--per-chunk` splits across up to 4 chunks -- and those run as concurrent array tasks. They shared
   `score.list`, `score.xml` and `score.sc`, and since `score_group` deletes a leftover scorefile
   before Rosetta appends, concurrent tasks drop each other's rows, surfacing only as `no score row
   for <tag>`. The work dir now carries the chunk index.
4. **The relax scorefunction left the ring constraints at weight 0.** `PeptideCyclizeMover` holds the
   amide ring with atom_pair/angle/dihedral constraints that `ref2015.wts` scores at 0, while the
   relax reweighted only `coordinate_constraint`. FastRelax ignored them and pulled 89 of 116 amide
   closures out of the gate (worst 7.69 A -- an open ring). Disulfides were untouched
   (`ForceDisulfides` declares real CYD connectivity and `dslf_fa13` already carries 1.25), so only
   the amide half was redone. Pinned by `test_interface_declares_the_ring`.

#### Restraining the ring through the relax: `--ring-cst` (2026-12-18)

The open fix named above -- the CA-only restraint leaves omega and the closure free -- is now built.
`interface.ring_cst_lines` emits constraints holding omega on every peptide bond and the closure
carbonyl, applied *through* FastRelax rather than checked after it. It is **off unless asked for**
(`--ring-cst`, or `RING_CST=1` to the sbatch), so a bare re-submission reproduces the protocol every
run on disk used.

**What was actually breaking.** On the 66 tight-arm representatives whose closure collapsed below
2.05 A, `C-N` holds at **1.33 A** and omega at **180 deg** -- the bond is fine. The `O=C-N` angle
collapses to a median **78 deg** (low 4.7): psi of the last residue swings the carbonyl oxygen onto
the nitrogen it is bonded through. `fa_rep` cannot see it because countpair excludes that 1-3 pair,
which is the *same* blind spot as the 2026-10-30 misplaced-oxygen defect, one stage later.
**Constrain the angle, not the bond length.**

**Validated paired, n=40** (`runs/smoke-tests/2026-12-18_ring-restraint-validation.SUPERSEDED/`, job
56334717) -- every structure already relaxed unrestrained, so the protocol is the only difference,
compared per structure with `scripts/compare_relax_protocols.py`. Closure failures **22 -> 10**, omega
> 30 deg **5 -> 3**, geometry **5 FAIL->pass and 0 pass->FAIL**. On the 8 structures that were already
clean -- the control that matters -- it costs a median **+0.009 A** of `motif_rmsd_relaxed` and
**+0.56 REU** of ddG. It repairs the ring without buying it from the pharmacophore or from the score,
the same shape as the 2026-11-13 constraint-weight fix. **It does nothing for self-contact** (18
failures before, 18 after): a different defect, with its own section under "Clash thresholds".

Production run: array **56631321**, `runs/4-results/2026-12-18_i1-short-ring-restrained.FINAL/`, all
196 `short` representatives x 2 arms. `medium` is excluded -- 2 of 117 basins clear against short's 66
of 121, and it costs 6.5-9.7 min/structure against short's 3.2-3.6. Collect and read it with `bash
scripts/finish_relaxcst.sh`, which refuses to run on an incomplete array.

#### `--ring-cst` held the amide ring but never the disulfide one (2026-12-29)

The section above was measured on the amide route. On `ssapp`/`ssmut`, `ring_cst_lines` emitted the
internal omega terms and **nothing holding the ring closed**: correct not to restrain a last-to-first
peptide bond that does not exist (that is the retracted phantom-closure bug of 2026-11-06), but the
S-S bond that closes the ring instead of it was left free. Same defect as the amide route's original
one, one bond over.

**Paired against the gate table, 630 ssapp rows, every input passing all three ring gates:**

| | before | after unrestrained relax |
| --- | --- | --- |
| S-S distance | med 2.04, 0 fail | med 2.04, **56** (9%) |
| \|chi3\| | med 90.9, 0 fail | med 88.1, **103** (16%) |
| `omega_max_dev` | med 15.07, 0 fail | med 15.00, **36** (6%) |
| any ring gate | **0** | **166 of 630 (26%)** |

Medians barely move -- tail damage, **100% of it introduced by the relax**, the same signature as the
amide case, and chi3 (the largest bucket) was wholly unrestrained. It concentrates by cell the way
`medium` did: `apj/medium/ssapp/loop7` 67 of 120 (56%) against `apj/short/ssapp/omega` 19 of 130
(15%).

**`interface.ss_cst_lines(disulfide)`**, appended by `ring_cst_lines` behind the same `--ring-cst`
flag, emits

```
AtomPair SG a SG b HARMONIC 2.05 0.05                 # validate.SS_DIST bound at 3 sigma
Dihedral CB a SG a SG b CB b AMBERPERIODIC 0.0 2 16.0   # RING_SS_CHI3_K, env-overridable
```

**chi3 must be `AMBERPERIODIC`, not `CIRCULARHARMONIC`.** chi3 is gauche at **either** sign --
`validate.SS_CHI3` gates `|chi3|` for exactly that reason -- and the builds split **+1023 / -927**
over 1950 structures, with **12 of 15 chunk groups holding both signs**. One cst file is shared by a
whole chunk, so a `CIRCULARHARMONIC` at +90 would order half of every group to invert its disulfide.
`AmberPeriodicFunc` is `k*(1 + cos(n*x - x0))`; `x0=0, n=2` puts minima at **both** +90 and -90 and
leaves the handedness the build chose alone. Two traps, both pinned by
`tests/test_cyclize.py::test_disulfide_ring_restraints`:

* Rosetta reads the arguments **`x0 n k`**, not `k n x0` (`core/scoring/func/AmberPeriodicFunc.cc:69`).
* **`CHARMM_PERIODIC` is unusable** -- the class exists but `FuncFactory` never registers the name, so
  emitting it fails at constraint-read time inside the job, not at write time here.

**Smoke result, array 57442557** (`runs/smoke-tests/2026-12-29_disulfide-ring-restraint.FINAL/`, 20
structures from the most-damaged cell x 2 arms, all previously relaxed unrestrained so protocol is the
only difference; 12 damaged + **8 already clean**, the control that decides whether the restraint buys
ring geometry with ddG or motif drift): **the `AtomPair` works and the chi3 term did not.** S-S
distance failures **13 -> 0**, any ring gate 20 -> 8, and the controls paid nothing (motif RMSD 0.135
-> 0.129 A, ddG median -13.1 -> -16.3, +6 REU). But `|chi3|` only went 7 -> 5 and **three
already-passing structures were driven out of range** (`medium_0035` 90.7 -> 138.5 deg).

**Why, and where k=16.0 comes from.** All five residual failures sat in a **132-146 deg band** -- the
far slope of a well whose minima are correct -- so the form was right and the term too soft. The scale
to match is the omega restraints above, `CIRCULARHARMONIC` at `RING_OMEGA_SD` = 15 deg: expanding both
about their minima, a harmonic with sd *s* costs `(d/s)^2` and this term costs `~2k*d^2`, so **k =
1/(2 s^2) = 7.3 REU is exact stiffness parity with omega**. The shipped 4.0 was little over half of
parity, which is why the relax won. The default is now **16.0** (~2x parity; at the 60/120 gate bounds
it costs `0.5*k` = 8 REU), and **k=8 and k=16 are being measured side by side** on those same 40
structures -- arrays 57460756 and 57460758,
`runs/smoke-tests/2026-12-29_disulfide-chi3-k{8,16}.RUNNING/` -- because k's failure mode is
two-sided: too soft repairs nothing, too stiff buys ring geometry with ddG or motif placement.

`RING_SS_CHI3_K` reads from the environment, so a sweep is a submission parameter
(`--export=ALL,...,RING_SS_CHI3_K=8`) rather than a source edit, and `relax_rescore.sbatch` echoes it.
**Nothing in the output CSV records it** -- the value in force for a run lives only in that run's
`PROVENANCE` and its job log. Read each arm with `scripts/compare_relax_protocols.py` `--before
runs/4-results/2026-11-10_431-disulfide.FINAL`. **No disulfide number on disk has been through a
ring-restrained relax**, so the 630 ssapp rows and the ring-restrained amide rows are not
protocol-comparable.

### The first two-arm result (i1 cohort, array 56134609, 2026-12-17)

**`scripts/analyze_relax.py` is the reader for this.** It applies `validate.py`'s own thresholds to
the `post_*` columns, pairs the arms, weights by cluster size and writes `selected.csv`.

**The rigid motif-receptor clash gate was over-rejecting, and now there is a number for it.** 336
representatives, both arms, every row scored:

| | basins | | designs | |
| --- | ---: | ---: | ---: | ---: |
| **both arms clear** | **116** | 34.5% | **478** | 32.5% |
| `loose` only | 17 | 5.1% | 75 | 5.1% |
| `tight` only | 10 | 3.0% | 21 | 1.4% |
| neither | 193 | 57.4% | 898 | 61.0% |

A third of the structures the rigid gate rejected clear the receptor after a restrained relax **while
the pharmacophore stays put** — motif drift in the `tight` arm is 0.041 Å median, 0.266 Å worst. Only
5.1% are `loose`-only, i.e. cleared by sliding the motif, so the two arms mostly agree and the
cheap-escape worry turns out to be small. This supersedes the n=2 smoke evidence (0.77→2.88,
0.36→2.54 Å); it is n=336, and it says the clash is usually a placement artifact. The arms did what
they were built to do: `loose` lets the motif move 0.290 Å median, `tight` 0.041 Å — a 7x difference —
while clearing the receptor to a nearly identical degree (median closest motif approach 2.57 vs 2.55
Å). **Clash relief does not require moving the motif.**

**Cells differ enormously, and `medium` is the loser.** `apj_i1/short/loop7` clears both arms in 66 of
121 basins; `apj_i1/medium/loop7` manages **2 of 117**. Any further i1 work should drop `medium`.

| cell | both | loose only | tight only | neither |
| --- | ---: | ---: | ---: | ---: |
| `apj_i1/short/loop7` | 66 | 7 | 6 | 42 |
| `uor_i1/short/loop7` | 21 | 0 | 1 | 16 |
| `apj_i1/short/omega` | 16 | 1 | 0 | 20 |
| `uor_i1/medium/loop7` | 11 | 2 | 1 | 9 |
| `apj_i1/medium/loop7` | 2 | 7 | 2 | 106 |

**Ring damage is the real cost, and it is worse than the smoke pair suggested.** Every input passed
the geometry gates, so every failure below is damage FastRelax did:

| arm | geometry still OK | closure out of 2.05–2.45 Å | omega > 30° |
| --- | ---: | ---: | ---: |
| `loose` | 48.2% | 70 | 36 |
| `tight` | 47.9% | 66 | 42 |

**About half of every relaxed structure comes out chemically broken**, and the rate is the same in
both arms, so it is not a restraint-tightness problem — the CA-only leash simply leaves omega and the
closure free. Restraining omega through the relax is the obvious fix and is **done as of 2026-12-18**
— see "Restraining the ring through the relax: `--ring-cst`" above.

### Selecting designs: `analyze_relax.py` + `peptide_torsion.py`

Selection takes only structures clean in **both** arms on **both** gate families, then ranks on `ddg`
and torsion energy. The ranking uses the **`tight` arm** deliberately: it is the conservative
measurement, the one that did not buy its interface by moving the pharmacophore.

**Torsion energy is computed peptide-only, not read from `score.sc`.** `score.sc` does carry `omega`
and `rama_prepro`, but as whole-complex terms over 237 receptor residues plus a ~12-residue macrocycle
— the receptor dominates the value and its backbone moves a little under the restraint, so the column
is comparable only within one cell. `scripts/peptide_torsion.py` recomputes `omega + rama_prepro`
(ref2015) on the peptide alone. `p_aa_pp` is deliberately **excluded** from the sum: it is a
sequence-propensity term and would rank identities rather than geometry.

**And since 2026-12-29 the ranking is reported against a reference.** `ddg` and `dG_separated` are
relative rankings with no reference state, which standing decision 3 forbids reading as absolutes;
`native_reference.py` + `dg_vs_native.py` supply `dG_vs_native` and `analyze_relax.py` prints it as a
column. It is **reported, never ranked on** -- the reference is a per-(target, scaffold, arm)
constant, so subtracting it cannot reorder rows within a cell. What it changes is interpretation: **0
of 59 apj basins and 1 of 28 uOR basins beat their own native fragment** (apj native ddG -43.8, uOR
-29.5), so this cohort is native-equivalent at best, and the apj-vs-uOR gap is mostly the epitope
rather than the designs.

**The result on the UNRESTRAINED relax: 64 of 336 basins (328 designs) clean in both arms, all
`short`.** `apj_i1/short/loop7` 39, `apj_i1/short/omega` 14, `uor_i1/short/loop7` 11 — `medium`
contributes nothing at all, in either target. **Superseded by the ring-held re-relax, which takes
this to 71** (and, after the chirality gate was dropped, uOR to 28 from a separate run); the table
below is kept because it is the before side of that pair, not as a current selection. Top of the
ranking (`size` = designs in the basin):

| design | size | ddg tight | ddg loose | torsion | omega° | clash Å |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `short__amide__DLEU-GLY__short_0044` | 2 | **−42.9** | −43.6 | **3.7** | 9.3 | 2.53 |
| `short__amide__DGLN-GLY__short_0026` | 2 | −42.3 | −40.2 | 13.6 | 9.9 | 2.59 |
| `short__amide__DMET-GLY__short_0037` | **31** | −41.1 | −43.1 | 4.8 | 9.4 | 2.56 |
| `short__amide__DALA-GLY__short_0025` | 2 | −40.8 | −41.2 | **3.4** | 11.5 | 2.53 |
| `short__amide__DGLN-GLY__short_0048` | 11 | −39.4 | −44.6 | 12.6 | 8.1 | 2.49 |
| `short__amide__SER-GLY__short_0024` | **26** | −38.3 | −40.5 | 7.7 | 12.3 | 2.57 |

**The Pareto front on (ddg, torsion) is two designs** — `DLEU-GLY__short_0044` and
`DALA-GLY__short_0025`. Nothing in the set beats either on both axes, and the best binder is also
nearly the least strained, so the two criteria do not fight here. The front is reported **instead of a
weighted sum**: there is no principled exchange rate between REU of binding and REU of backbone
strain, and a coefficient would hide that choice rather than make it.

Read `size` alongside `ddg`. `DMET-GLY__short_0037` (−41.1, 31 designs) and `SER-GLY__short_0024`
(−38.3, 26) are large reproducible basins; the −42.9 leader stands for 2 structures. A deep basin with
a slightly worse score is the safer synthesis candidate. **These ddg values are around −33 to −43
against the as-is cohort best of −25.2**, and they survive the full post-relax geometry gate in both
restraint arms. They are still Rosetta `ddg` on a single relaxed pose — not a binding prediction.

**The extraction trap, which this hit once already.** Pulling the peptide out of the complex can sever
the head-to-tail closure; an open chain scores a different `omega` (the closure bond stops existing)
and gains free termini. Worse, a severed-but-still-declared connection drops the bonded pair out of
countpair exclusion, so Rosetta scores a *bonded* 1.3–1.8 Å contact as a clash — **+168 REU of spurious
`fa_rep`** on one test case. The relaxed PDBs carry a `LINK` record so PyRosetta reads the ring already
closed; `peptide_torsion.py` verifies that per structure and re-declares rather than trusting it.

## uOR: the transplanted motif is D-amino acids (2026-10-30, re-verified 2026-12-29)

**This one defect explains every uOR anomaly in this document.** Residues 102-107 of
`../uor_complex.pdb` chain A -- exactly the CDR3 tip, exactly the transplanted motif -- have
inverted backbone chirality. It was first diagnosed as a sidechain *rotamer* problem and then as a
strained input model; both were wrong. No packer setting and no relax can fix it, because the
coordinates being matched are mirror-imaged.

**The full diagnosis, the controls and the practical consequences are in `../STATUS.md`** under
"uOR: residues 102-107 are D-amino acids", and the archive-side view is in `ARCHIVE.md`. Kept here
is only what bears on this package's code.

> **A per-residue table of improper dihedrals stood here until 2026-12-30 giving +57.7 / -50.3.
> Those magnitudes are WRONG** -- about 180 deg off, from an ad-hoc diagnostic with a different
> atom ordering. It was removed rather than annotated, because a wrong table is copied more often
> than its caveat. The function the gate actually uses is `validate.py:144`; measured with it, every
> L residue in every control sits at **+122.2 +- 0.3 deg** (n = 921, zero exceptions) and uOR chain
> A 102-107 at **-116 to -130 deg**. Signs and conclusion were always right.

**Why the code could not see it.** Rosetta assigns **L residue types on read** because the PDB
labels these residues with standard L three-letter codes, then rebuilds CB and the sidechain from
ideal L internal coordinates, silently discarding the input's hand. Designs are therefore built L
and CA-superimposed back onto D coordinates: backbone matches to 0.15-0.50 A while CB lands
**2.0-2.7 A** off and the sidechain tip up to 3.6 A. **CB is not a rotamer degree of freedom** --
its position is fixed by the backbone -- so a 2.21 A CB displacement behind a 0.17 A CA is the
signature of inverted chirality and of nothing else. Residue 106 is the control that settles it: the
one motif residue the build left as D is the one whose CB does **not** move (0.24 A).

**Two blind spots in `validate.py` let the consequence through, and both were in one function.**
`superimpose_on_motif` fits on **CA only** (`cyclize/validate.py:170`) -- still true, which is why
`interface.py` reports `motif_rmsd_relaxed` as a separate column rather than trusting the fit. And
`min_receptor_distance` was called with `skip_nums={motif residues}` (`cyclize/validate.py:189`), so
the clash filter was measured **only on added residues**: a motif Tyr at 1.08 A from LYS238 was
invisible by construction, which is how 68 of 68 clashing uOR complexes passed. **Fixed in
`c369694`** -- motif residues get a slacker `motif_clash` threshold (2.2 A) instead of being skipped.

**Rules this imposes on anything built here.**

1. **A relax cannot decide the hand and will always silently choose L**, because of the residue
   naming. Do not use it as the repair, and do not read the `rama_prepro` drop as evidence of one.
   `validate.d_residues` finds PHE106 **still D** in `uOR_scaffolds_relaxed/{short,medium}.pdb` and
   `uor_complex_relaxed.pdb`: the original scaffolds had 6 D residues, the relaxed ones have exactly
   this one, and it is the residue the automatic L rebuild could not resolve (improper -88.3,
   neither clean L nor clean D). It will not fix itself on the next read either.
2. **If a D residue is ever intended, it must carry a D residue type** (`DTY`, `DPH`, `DAR`, ...).
   Under standard L names Rosetta converts it without warning -- which is exactly how this survived
   an alanine scan and two full design sweeps unnoticed.
3. **The alignment target and the receptor must come from the same pose.** They do: the uOR
   scaffolds are excised verbatim from `../uor_complex.pdb` chain A (8/8, 10/10, 14/14 CAs at
   **0.000 A**). If the receptor is ever replaced, regenerate the scaffolds from that same pose or
   every design inherits a systematic offset.
4. **Chirality is a MEASUREMENT, not a gate** (user, 2026-12-29; **the DEFAULT since
   2026-12-31**) -- `relax_rescore.selected(..., exempt_chirality=True)` is now the default in
   `relax_rescore`, `representatives_rescore` and `analyze_relax`; the gate is opt-IN behind
   `--chirality-gate`, and `--no-chirality-gate` survives as an accepted no-op.
   **It was an opt-in flag for two days and that cost a cohort:** it reached only
   `4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL` and never the 431 cohort, leaving
   **176 uOR structures unrelaxed with both uOR omega cells zeroed** (amide 0 of 42, ssapp
   0 of 112) until array 57582182 fixed it on 2026-12-31. See standing decision 9 in
   `../STATUS.md`. PHE106 is a property of the input scaffold that no design choice can affect, and
   gating on it fires unevenly across build arms, so it measures the target and biases the arm
   comparison. The older figure in this file -- "293 of 300 uOR `omega`/`amide` structures rejected
   by the chirality gate" in array 50395153 -- is what that gate did, not a property of the designs.

**apj is untouched by all of this**, and the `uor_nb` alanine rescan is **not being done** (standing
decision 5): the hotspots that selected this motif were measured on D residues, Y102's hotspot status
is unverified, and that is a permanent caveat on every uOR result rather than a pending task.

## Use

```bash
bin/cyclize register apj          # hairpin register report, writes nothing
bin/cyclize setup    apj          # enumerate variants -> inputs/, variants.txt, setup.log
bin/cyclize smoke    apj long__amide__DPRO-GLY --nstruct 3   # one variant in $SCRATCH/cyclize_smoke/
bin/cyclize submit   apj          # array tasks of slurm.per_task variants + a validation job after
bin/cyclize status   apj          # per-variant closure state and active jobs
bin/cyclize validate apj          # analysis_output/{results,summary}.csv
```

Analysis scripts, run from `cyclize/`:

```bash
python3 scripts/degeneracy.py --csv-dir=scripts   # how many of the passers are actually distinct
python3 scripts/plot_degeneracy.py                # scripts/degeneracy.png
python3 scripts/representatives.py                # <target>/representatives/, one PDB per cluster
ml biology rosetta/3.14
python3 scripts/rescore.py apj uor                # <target>/rescore/rescore.csv
python3 scripts/interface.py apj uor              # SLOW -- minutes per structure, submit it
python3 scripts/compare_prebug.py                 # pre/post rm_lower-fix geometry, reports only
```

The current chain (build -> gate -> relax) runs out of `runs/`, not out of target directories; see
`runs/README.md` for which directory is which and `scripts/rescore_geom_test.sbatch` for the gate
step. `interface.py --no-relax --no-ex` restores the pre-2026-10-30 speed and the old (wrong) numbers,
and is for regression only. `scripts/distill.sbatch`'s `-t 04:00:00` is far too short for the
interface step at ~3 min/structure; fan it out or submit it separately. Order matters inside it:
`rescore` and `interface` both read `representatives.csv`, so `representatives` runs first.

`submit` refuses while the target has active jobs, and does not rerun partial/empty variants unless
you pass `--retry` after `status` has shown you why. Each submission is recorded in
`tasks/submissions.tsv`; log `logs/<job>_<i>.out` ran line `i` of that task file. One array task runs
`slurm.per_task` variants (default 20), each running all `nstruct` in a single Rosetta process.
Rosetta's own nstruct loop is far cheaper than a process per structure, but not enough on its own:
measured across the first sweep, **one variant takes about a minute**, so a task per variant was
mostly queue latency and sat well under the 10-minute floor that makes a job worth submitting. One
line of the task file is one task; a line holding a single id is still valid, so older task files
replay unchanged. Seeds come from a variant's position in the whole file rather than within its line,
so chunking never collides two RNG streams. A variant that throws is logged and skipped rather than
taking the rest of its task down.

Rosetta exits non-zero whenever *any* structure failed to close, which is normal for constrained
rings, so `runner.state` counts output PDBs rather than trusting the exit code. That count is a bare
`glob('*.pdb')` on `output/<vid>/`, so **no later stage may write PDBs there** -- it would be counted
as closure and corrupt `status`.

## cyclize.json

```json
{"title": "APJ d006 CDR3 macrocycles",
 "complex": "../../apj_complex.pdb",
 "motif_chain": "A",
 "receptor_chain": "B",
 "scaffolds": {"short": "../../apj_scaffolds/short.pdb"},
 "scan": "../../flexddg/apj_nb/analysis_output/alascan_summary.csv"}
```

Optional sections and their defaults (see `cyclize/config.py`; unknown keys are rejected):

- `hotspot`: 1.0 kcal/mol. Residues above it are never released to GenKIC and never mutated to Cys.
- `routes`: `["amide", "ssapp", "ssmut"]`
- `redesign_i1`: false. True sweeps every legal identity at i+1 instead of using `TURN_SEEDS`.
- `protocol`: nstruct 50, closure_attempts 2000, min_solutions 1, scorefxn ref2015, relax_rounds 1,
  rama_cutoff null, seed_rama_cutoff null, coord_dev 0.5, design_i2 false, target_loop 5,
  **omega_trans true**, omega_weight null, extra_flags []
  - **`omega_trans`** (added 2026-10-30, default **on**) emits a GenKIC `set_dihedral` perturber
    fixing every sampled peptide bond to omega 180. This is the fix for the defect that invalidated
    the first design set: with CA pivots the closure solves phi/psi at the pivots and leaves **omega
    free**, and `PeptideCyclizeMover` constrains only the closure bond -- so 47% of the bonds flanking
    the closure came out >30 deg from planar and 50% came out non-proline cis. Because omega is not a
    solved DOF, setting it holds through the closure solve. The disulfide bond is skipped; only
    peptide bonds are pinned.
  - **`target_loop`** raises the number of GenKIC loop residues by releasing additional **cold**
    terminal motif residues (`pick_release` never releases a hotspot). Released residues keep their
    identity -- only their backbone is sampled, nothing is designed -- and the motif still gains only
    the 2 residues the route adds. Raise it only if `omega_trans` alone cannot close.
- `validate`: clash 2.2 A, motif_rmsd 1.0 A, plus the geometry gates added 2026-10-30. Those gates
  exist because the entire first design set -- 311 scored complexes -- passed validation while being
  chemically invalid, and a regression run of the new gates over the archived set rejects **314 of
  314**:

  | gate | rule | what it catches |
  | ---- | ---- | --------------- |
  | `cis` | **no cis peptide bonds at all** | 311 of 314. Not merely no non-proline cis: cis-Pro is legitimate in nature but a liability in a synthesised macrocycle, and both input nanobodies are 100% trans so nothing native is lost |
  | `omega` | within 30 deg of planar | 270. GenKIC leaves omega free under CA pivots |
  | `intra` | >= 3.0 A non-adjacent, 2.6 A for N/O pairs | 288. The old check never compared the design to itself; polar pairs get slack because 2.8 A N...O is a hydrogen bond |
  | `closure` (amide) | O...N 2.05-2.45 A | 143. Invisible to `fa_rep`, which excludes 1-3 pairs |
  | `closure` (S-S) | 1.90-2.20 A, \|chi3\| 60-120 deg | 48 + 14. `ssapp` ran a median 2.28 A and as high as 5.82 |
  | `chirality` | no unintended D residues | the uOR 102-107 failure; `expect_d` passes the deliberate turn D residues |

  The receptor-clash test **no longer skips the motif**; motif residues are held to a slacker
  `motif_clash` (2.2 A) instead of being exempt.
- `slurm`: partition normal,possu, time 02:00:00, mem 2G, max_concurrent 100, per_task 20, analysis_*
- `rosetta_module`: `"biology rosetta/3.14"`

**Use `rosetta/3.14`, not `/home/groups/possu/Rosetta`.** The module has `rosetta_scripts` and
`simple_cycpep_predict` prebuilt and supports `terminal_disulfide` and `thioether_lariat`; the possu
checkout is older (no `thioether`/`1_4_BBMB` crosslinkers) and only has `rosetta_scripts` built. The
possu tree is still the place to *read* source, offline docs and integration tests.

## Layout

- `cyclize/`: `struct` (PDB + geometry), `hairpin` (register), `variants` (enumeration + seed rules),
  `build` (XML generation), `inputs` (setup), `runner` (one variant), `slurm`, `validate`
  (superposition + filters), `analysis`, `__main__` (CLI).
- `tests/test_cyclize.py`: `/home/groups/possu/miniconda/bin/python3 tests/test_cyclize.py`, run from
  `cyclize/` (~2 s, no Rosetta needed). Bare `python3` resolves to `/usr/bin/python3`, which has no
  numpy, and the fixtures are relative paths so the working directory matters. Pins the register,
  which routes each scaffold is eligible for, the phi-sign turn rules, and the pose index arithmetic
  in the generated XML. A real Rosetta run is not covered -- use `cyclize smoke`. It also pins **gate
  parity**: `test_geometry_test_gate_parity` fails if `run_geometry_test.py` inlines a threshold
  instead of reading `validate`'s, and `test_analysis_passes_route` fails if `analysis.py` stops
  telling `check()` which closure chemistry it is looking at.
- `scripts/rescore_geom_test.py` (+ `.sbatch`): re-scores existing geometry-test output through the
  **full** production gate, including the transplant-fidelity checks (motif drift, receptor clash,
  seed handedness) the geometry test cannot run because it has no receptor. Rebuilds nothing, needs no
  Rosetta. Measured 8m59s per 1050-structure cell on one core. Its `variant_index()` must enumerate
  exactly as the build did -- for an i1 target that means `variants.sweep_seeds()`, not `TURN_SEEDS`,
  or every variant dir misses the index and the run writes 0 rows.
- `scripts/representatives_rescore.py`: reduces a `rescore.csv` selection to one structure per
  conformational cluster (1.0 A backbone RMSD), emitting the same schema so `--plan` consumes it
  unchanged, plus a `.clusters.csv` manifest of each basin's size and spread.
- `scripts/interface.py`: builds the two-chain complex and scores it through Rosetta, restrained relax
  default-on. `in_place_motif_rmsd` and `build_complex` both take the pinned subset (`released=` /
  `fit=`); passing neither reports whole-motif numbers that are not drift.
- `scripts/relax_rescore.py` + `relax_rescore.sbatch`: the two-arm relax-and-rescore run. See "The
  relax run" above for the flags that must be passed together, and `--ring-cst` / `RING_CST=1` for the
  ring-restrained protocol.
- `scripts/native_reference.py`: scores the NATIVE motif in its own receptor through
  `relax_rescore`'s own `context()`/`ARM_SD`/`RECEPTOR_CHAIN` -- imported, not restated, so the
  reference cannot drift from the cohort. Two differences, both forced by what a native is:
  `cyclic=False` (linear, so no `PeptideCyclizeMover`) and `n_pep=None` (no ring to restrain). **One
  native per (target, scaffold, arm), and the scaffolds are different molecules** -- apj `short`
  V101-E108 (8 res), `medium` K100-L109 (10), `long` A99-K110 (12) -- so a longer fragment buries more
  surface, and referencing a `medium` design against the `short` native flatters it. Hence
  `natives.csv` **accumulates**: merged on (arm, target, scaffold), so adding a scaffold cannot delete
  one already scored. Its consistency check is load-bearing: for a native, `motif_rmsd_relaxed` and
  `pep_shift` are the same quantity and must agree to three decimals.
- `scripts/dg_vs_native.py`: joins a scored run against `natives.csv` into a sidecar
  `dg_vs_native.csv` -- the `torsion.csv` pattern, so no FINAL `relaxed.csv` is mutated.
  `analyze_relax.py` reads it when present and WARNS when absent, since an unreferenced dG is what
  standing decision 3 forbids. The `apj_i1 -> apj` aliasing holds only while the i1 inputs really are
  the base inputs; `test_dg_vs_native_aliasing` asserts that, because a wrong reference shifts a whole
  cell by a constant and is invisible downstream.
- `scripts/compare_relax_protocols.py`: pairs two relax runs over the SAME structures on
  `(relax_arm, target, scaffold, build_arm, structure)` and reports paired deltas and gate flips. Use
  it for any protocol change; never compare two distribution summaries.
- `scripts/collect_picks.py`: **the registry of what gets made, and the thing that materialises it.**
  Holds `PICKS` (cohort, structure, arm, tier, why) and `NOT_PICKED`; `make_deck_sets.py` imports
  `PICKS` from here rather than carrying its own, so the set on the slides and the set in the
  handover directory cannot drift. `--copy` writes the PDBs and their md5s to
  `runs/6-deliverables/`. The gate is membership in the cohort's own `selected.csv`, read not
  restated, and a pick that is not in it is a hard error; it also prints per-cohort coverage, so
  a cohort that contributes nothing cannot do so quietly. Two traps it encodes: a chunk's
  `complexes/` is the relax INPUT and carries no closure record (shipping it would hand over an
  open macrocycle, and the check is per route -- LINK for amide, a chain-P SSBOND for
  disulfide), and what you order is a sequence -- the 223 clean rows are 51 distinct peptides
  (200 until the 2026-12-31 uOR re-relax added 23).
- `scripts/compare_picks.py`: re-reads `recommended.csv`'s synthesis picks against a different relax
  run -- still clean in both arms? what did ddG and torsion do? still in `selected.csv`? Note that
  `recommended.csv` is the OLD apj-only pick file in the superseded unrestrained run; the current
  registry is `collect_picks.py` above, and this script has not been repointed at it.
- `scripts/selfcontact_calibration.py`: calibrates the self-contact gate against experimental protein.
  Reports which atom pairs fail and asserts its instrumented measurement reproduces
  `validate.min_intra_distance` exactly, so it cannot drift from the gate it is auditing.
- `scripts/finish_relaxcst.sh`: the whole readout of a ring-restrained run in one command. Refuses to
  run on an incomplete array, because a partial `--collect` writes a short `relaxed.csv` that looks
  finished.
- Python: `/home/groups/possu/miniconda/bin/python3` (3.8, numpy 1.24), set in `bin/cyclize`;
  override with `CYCLIZE_PYTHON`.

## Known caveats

- **What the archived 2026-10-29 design set died of, in one place.** All 311 scored complexes were
  chemically invalid and the cause was **omega left free under CA pivots**, compounded by the cis
  anchor junction. Both are fixed (`omega_trans`, the `SetTorsion`); the numbers are kept because they
  calibrate what a broken run looks like.
  - **Non-planar amides -- the lengths and angles are fine, the dihedral is not.** Every peptide bond
    measures 1.31-1.34 A and all bond angles are ideal (N-CA-C 108-114, CA-C-N 115-119, C-N-CA
    119-126); omega is the broken quantity (validated against experimental 9v32, +175 to +179
    throughout). 281 / 314 complexes had at least one bond >30 deg from planar; 476 / 3716 bonds
    (13%); worst deviation median 65 deg, **max 90 deg**. **618** cis bonds not before proline (vs 25
    legitimate cis-Pro) -- non-proline cis runs ~0.03% in real proteins against **17%** here. A
    90-degree omega has no partial double-bond character; it is not a peptide bond.
  - **Self-intersection follows from it.** With omega free the chain folds back in ways a real peptide
    cannot: `CA8-CA10` **1.87 A**, `7:C - 10:N` **0.64 A**. GenKIC found a valid *closure* that is not
    a valid *structure*. Counting honestly (a 2.5-3.0 A N...O contact is a hydrogen bond, not a
    clash), **80 of 143** apj structures genuinely clash below 2.5 A -- ~56%, not 100%.
  - **The closure carbonyl oxygen is misplaced in 57% of amide designs.** `O...N` **0.38 A** against
    an ideal **2.25 A**, `O=C-N` **16.3 deg** against 123 -- the oxygen sits on top of the next
    residue's nitrogen -- in **136 / 239** amide complexes (median 1.85 A, min 0.14 A). Purely a
    closure defect: all **2627** internal peptide bonds measure 2.23-2.29 A. By ring-distance from the
    closure bond, distance 0 is pristine, distance 1 is **47% non-planar and 50% non-proline cis**,
    (combined with the omega and self-intersection criteria this is where **0 of 311** comes from: 75
    of 239 amides have a correct closure oxygen, **1** of those also avoids non-proline cis next to
    the closure, and none of those has planar flanking bonds) distance 2 is 24% / 43%, distance 3
    clean -- `PeptideCyclizeMover` constrains the closure `C-N` and nothing else, so GenKIC buys the
    ring by wrecking its neighbours.
  - **Why nothing caught any of it**, which is the part worth keeping: `O` and `N` are a **1-3 pair
    through `C`**, which `fa_rep` excludes, so a 0.14 A overlap costs nothing in score
    (`corr(closure O...N, total_score) = +0.10`); GenKIC runs `loop_bump_check` and `rama_prepro_check`
    (`build.py:247`, `:252`) but **no omega filter**; `FastRelax` cannot repair motif omega, frozen at
    `bb="0"`; and the scorefunction *did* flag it (`omega` 34.7, `rama_prepro` 40.9) but `fa_rep`
    **3278.8** swamped both in `total_score`. It is in the builds, not the scoring -- decomposed on one
    complex, receptor alone -270.5 (`fa_rep` 350.8) against **peptide alone +3415.8** (`fa_rep`
    +3337.1). The misplaced oxygen was found by eye.
  - **`dG_separated` is structurally blind to intra-peptide damage.** That energy appears in both the
    complex and the separated-chains term and cancels exactly, so a self-intersecting peptide pays no
    dG penalty while its collapsed mass buries extra surface and gains `fa_atr`. The ranking was
    selecting *for* the defect -- `corr(intra, total_score) = -0.61`, and all seven top designs by dG
    sat at 0.38-0.69 A. **Never rank on `dG_separated` alone.**
  - **Cyclization itself was innocent -- do not re-investigate it.** Scoring one complex three ways:
    raw read 4009.6, `PeptideCyclizeMover` only **3236.5**, `ModifyVariantType` x2 +
    `PeptideCyclizeMover` **3236.5**. The mover strips the terminus variants itself, so `build.py`'s
    `ModifyVariantType` pair being absent from `interface.py`'s XML is harmless. Cyclization works and
    is worth 773 REU.
  - Open design question this raises, still open: a 2-residue turn may be too short to span the
    hairpin gap at all, in which case the closures are geometrically infeasible rather than badly
    sampled -- which ties straight back to the `i + j = 209` register.

- **The cyclisation bond is never declared in the output PDBs, so every design *looks* open.** Rosetta
  writes no `LINK` or `CONECT` record for the ring closure, and viewers only auto-bond sequentially
  numbered residues. **This is a display artifact and is the first thing to rule out when a design
  looks broken on inspection.** The underlying geometry is textbook: closure `C-N` **1.33 A**,
  `CA-C-N` **116.2 deg**, `C-N-CA` **121.7 deg**. `scripts/inspect_set.py` appends `CONECT` records
  and emits an `inspect/view.pml` with explicit PyMOL `bond` commands, since PyMOL ignores `CONECT`
  for `ATOM` records under its default `connect_mode`. Disulfide routes draw correctly without help.

- **When checking `ssapp` by hand, the S-S can masquerade as a clash.** The Cys pair is non-adjacent
  in sequence, but SG-SG at 2.37-2.52 A is the bond, not an overlap; the real offenders are backbone
  pairs such as `2:O - 10:CB` at 1.93 A.

- **`ssmut` produces a strained disulfide** (1.70 A S-S against an ideal 2.05) because the motif is
  pinned, so the bond cannot relax into place. Loosening `protocol.coord_dev` or letting the two Cys
  backbones move would fix it, at the cost of some motif rigidity. See also `Disulfidize` under
  Routes, which now declines the bond rather than forcing it.

- **`ssapp` once stripped a terminus it never bonds, costing a ~10 REU phantom on residue 1. Fixed
  2026-10-29.** `build.xml` emitted `rm_upper`/`rm_lower` unconditionally, so an `ssapp` protocol
  removed `LOWER_TERMINUS_VARIANT` from residue 1 and then closed through S-S instead, leaving residue
  1 with nothing bonded to its N; Rosetta evaluates its rama at phi = 0 and invents **+9.993 REU of
  geometry that is not there**. The movers are now guarded on the closure chemistry (`strip_termini`,
  `close['atom1'] != 'SG'`). **The artifact moved scores, not geometry** (job 50173650): psi(1)
  shifted +3.18 deg on apj and -3.48 on uOR against a within-variant spread of ~100 deg, S-S distance
  by <=0.01 A. Pre-fix structures are under `<target>/output_prebug/`; `scripts/compare_prebug.py`
  measures the difference.

- `design_i2` is accepted in the config but **not yet implemented**: i+2 of the turn is always taken
  from the seed pair. Chirality is only load-bearing at i+1, so designing i+2 freely among L residues
  is the obvious next step -- and it should be built like `redesign_i1`, by enumeration through
  `sweep_seeds`, not by adding a packer.

- **The RNG seed is the variant's position in the task file, so resubmitting can silently rerun the
  identical trajectory.** `slurm.run_task` computes `seed = first + i + 1` from the variant's offset in
  the whole task file and `runner.command` passes `-constant_seed -jran $((1000 + seed))`, making
  Rosetta fully deterministic. The intent is a distinct stream per variant however the file is chunked;
  the side effect is that **the same variant at the same position in a later submission reproduces its
  output bit-for-bit**. This bit once, on 2026-10-29: the uOR retry and the uOR `rm_lower` rerun shared
  their first eight entries, so those eight came out byte-identical and looked like a failed rerun.
  They were not -- distinct inodes, genuinely recomputed, identical because seed and sampling were both
  unchanged. (Useful accident: those eight are the project's one *paired* pre/post comparison.) For a
  controlled comparison pin the seed deliberately; for an independent sample change the ordering.

- Hotspot coverage is only 60-78% of the alanine-scan signal for these motifs; the rest sits in CDR1
  and CDR2 (APJ loses R27 + Y33 = 5.6 REU, uOR loses E54 + L32 = 3.0 REU) and no CDR3-only macrocycle
  can recover it. See `../flexddg/README.md`.
