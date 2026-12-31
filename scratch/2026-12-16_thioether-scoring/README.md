# 2026-12-16 thioether scoring diagnostics

Moved here from the repo root on 2026-12-30 during a tree cleanup. They were four loose
`score_*.py` files plus `tmp.pdb` sitting beside `STATUS.md`, which is where one-off diagnostics
go to be mistaken for pipeline code.

**Nothing here is pipeline code and nothing here produced a result in STATUS.md.** They are
one-off PyRosetta probes from one sitting, kept because they record the question and the trap,
not because anything depends on them.

| file | question it was asking |
| --- | --- |
| `score_tmp.py` | score `tmp.pdb` **in place** — `DeclareBond` for the thioether, then score, with no relax/minimize/repack, so the number is the input's and not a protocol's |
| `score_check.py` | why did `grafting.return_region` give **+159.955** for the peptide where `split_by_chain` gave **−7.348**? |
| `score_peptide.py` | peptide-only scoring |
| `score_tmp_diag.py` | per-term diagnostic breakdown |
| `tmp.pdb` | the input all four read |

The `return_region` vs `split_by_chain` discrepancy is the same class of defect as the one
`scripts/peptide_torsion.py` guards against in production: **extracting a peptide can sever the
ring closure**, and an open chain scores a different omega and gains free termini. That script
checks the LINK record survived the read; these probes are where that was first noticed.

Safe to delete. Kept only because they are small and they document a trap.
