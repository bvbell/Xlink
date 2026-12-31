# 6-deliverables/ — what leaves the cluster

Added 2026-12-31. Stages 1–4 are the pipeline and 5 is analysis; this is the handover. A
directory here holds **structures plus the manifest that says which they are and why**, not a
new measurement — nothing here runs Rosetta or re-gates anything.

It exists because for three weeks the project's recommendation was a Python literal inside a
slide builder. A pick was a row on a slide; turning one back into a file meant knowing which of
22 chunk directories held it, and that a structure name is not unique across targets or arms.

| directory | what it is |
| --- | --- |
| `2026-12-31_synthesis-deck/` | **THE DECK.** `cyclize_synthesis_deck.pptx` (14 slides), two figures, and `scores_by_set.csv`. Organised by the four **target × chemistry sets** — `apj-amide`, `apj-disulfide`, `uor-amide`, `uor-disulfide` — which is how the question is asked, rather than by build campaign, which is how the work happened. Built by `scripts/make_deck_sets.py` |
| `2026-12-31_synthesis-set/` | the 13 picked structures (12 distinct peptides, **all five cohorts**) as relaxed complexes, both relax arms, with md5s — plus `sequences_all_cohorts.csv`, every one of the 51 distinct peptides in the clean set |

The deck is built by `scripts/make_deck_sets.py` and the set by `scripts/collect_picks.py`;
the first imports `PICKS` from the second, so the deck cannot advertise a pick that was never
collected. Both rebuild in seconds — never edit a slide or a manifest by hand.

`collect_picks.py` is also the **registry** of the picks:
`make_deck_sets.py` imports `PICKS` from it, so the set that is shown and the set that is
handed over cannot drift apart. Re-run it with `--copy`.

**Deleted 2026-12-31: `2026-12-31_cohort-deck/`** (`cyclize_cohorts.pptx`, 18 slides), which
was organised by build campaign and spent five slides on its own retraction history. Its
builder `scripts/make_deck_both.py` is KEPT and still regenerates it — that script is now the
only record of the retraction narrative, the D-PHE106 forensics and the gate-calibration
argument, all of which the current deck deliberately omits.

Three things to know before reading a file out of here, all of them in the directory's
`PROVENANCE` at greater length:

- **`relaxed/` is the structure, `complexes/` is the input.** Both are the full complex with
  identical atom counts, so they look interchangeable. Only `relaxed/` carries the closure
  record; read the other and the macrocycle is an open chain. Only `relaxed/` is copied here,
  and the check is **per route** — an amide with no `LINK`, or a disulfide with no `SSBOND`
  between two **chain-P** residues, aborts the copy. Chain P is load-bearing: the receptor
  brings two `SSBOND` lines of its own, so a bare count is never zero.
- **Both relax arms are shipped for each structure.** `loose` and `tight` are two relaxes of
  one build, not two designs. Every score quoted anywhere is the `tight` arm.
- **No status suffix on the directory name**, for the same reason the `5-analysis/` dirs have
  none: these paths are cited from scripts and from the deck, and renaming would orphan the
  citation. The `status:` line in `PROVENANCE` is the status.

Every cohort contributes a pick as of 2026-12-31 (user: keep disulfide, keep uOR), so
`collect_picks.NOT_PICKED` is empty. The list and its machinery stay: *"nothing was held back"*
is a claim worth being able to make explicitly, and the script prints per-cohort coverage so a
cohort that quietly contributes nothing cannot go unnoticed.

Cheap to rebuild and safe to delete — but it is 12 MB on `$SCRATCH`, which purges at 90 days
and holds the only copy of the run directories it was built from too.
