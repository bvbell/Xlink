#!/bin/bash
# Continue a ring-restrained relax analysis once its array finishes. Defaults target the i+1
# amide run (array 56631321); override BEFORE/AFTER/JOB/NCHUNK/NROWS for any other run.
#
# Everything here is CHEAP and re-runnable -- collection, pairing and scoring of structures that
# already exist. No Rosetta relax, no build. Safe to run twice; every step overwrites its own
# output in the AFTER dir and touches nothing in the BEFORE dir.
#
# It REFUSES to run on an incomplete array, because a partial collect writes a short relaxed.csv
# that looks like a finished one. That is the same failure mode as reading COMPLETED on a
# geom_test that built nothing: check the rows, not the state.
#
#   bash scripts/finish_relaxcst.sh            # the full chain
#   bash scripts/finish_relaxcst.sh --force    # collect what exists anyway (partial, labelled)
set -uo pipefail
# Every step must halt the chain. analyze_relax.py once died on a missing clusters manifest while
# the steps after it carried on and wrote a selection-free report that looked merely terse.
die() { echo; echo "FAILED at: $*"; echo "nothing after this step ran."; exit 1; }

CYC=${CYC:-/scratch/users/bvbell/xlink/cyclize}

# EVERY RUN-SPECIFIC VALUE IS AN ENV OVERRIDE, 2026-12-30. These were five bare literals naming
# the i+1 amide run, while PROVENANCE files of OTHER runs told the reader to "regenerate with
# bash scripts/finish_relaxcst.sh" -- so following that instruction silently re-analysed the i+1
# run instead of the one you were holding. The 431 ssapp run (57499139) hit exactly that and had
# to be driven by hand. Defaults still reproduce the i+1 amide chain, so existing instructions
# that meant that run keep working.
#
#   BEFORE=<dir> AFTER=<dir> JOB=<id> NCHUNK=<n> NROWS=<n> bash scripts/finish_relaxcst.sh
#
# NOTE steps 3-5 assume a BASIN run: the clusters manifest, peptide_torsion, selected_sequences
# and compare_picks. A 431-cohort run has no representatives.csv at all (it relaxed every passer,
# so there are no basins) and no synthesis picks -- for one of those, run steps 1 and 2 and then
# analyze_relax/selected_sequences directly, which is what the ssapp run did.
BEFORE=${BEFORE:-$CYC/runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED}
AFTER=${AFTER:-$CYC/runs/4-results/2026-12-18_i1-short-ring-restrained.FINAL}
JOB=${JOB:-56631321}
NCHUNK=${NCHUNK:-22}
NROWS=${NROWS:-392}
PY=${PY:-/home/groups/possu/miniconda/bin/python3}
FORCE=${1:-}

echo "BEFORE = $BEFORE"
echo "AFTER  = $AFTER"
echo "JOB    = $JOB   expecting $NCHUNK chunks / $NROWS rows"

cd "$CYC"
banner() { echo; echo "=============== $* ==============="; }

banner "0. is the array actually done?"
sacct -j $JOB --format=JobID%18,State,Elapsed,ExitCode -X | head -30
bad=$(sacct -j $JOB -X -n --format=State | grep -cvE 'COMPLETED|^ *$' || true)
have=$(ls "$AFTER"/chunk_*.csv 2>/dev/null | wc -l)
echo "chunk CSVs on disk: $have / $NCHUNK ; non-COMPLETED tasks: $bad"
if [ "$have" -ne "$NCHUNK" ] || [ "$bad" -ne 0 ]; then
    if [ "$FORCE" != "--force" ]; then
        echo "NOT FINISHED -- stopping. Re-run when all $NCHUNK chunks are present and every"
        echo "task is COMPLETED, or pass --force to collect a partial run deliberately."
        exit 1
    fi
    echo "WARNING: proceeding on an INCOMPLETE run because --force was passed."
fi

banner "1. collect"
"$PY" scripts/relax_rescore.py --collect --out "$AFTER" || exit 1
rows=$(( $(wc -l < "$AFTER/relaxed.csv") - 1 ))
# post_error is the last column, and csv.writer emits CRLF, so $NF is "\r" on a clean row --
# an awk test on $NF reports every row as an error. Strip the CR before testing.
errs=$(awk -F, 'NR>1 {gsub(/\r/,"",$NF); if ($NF != "") n++} END{print n+0}' "$AFTER/relaxed.csv")
echo "relaxed.csv: $rows rows (expected $NROWS), $errs with post_error"
[ "$rows" -eq "$NROWS" ] || echo "ROW COUNT MISMATCH -- read this before quoting any number."

# The basin manifest. analyze_relax.py needs one in the run dir and relax_rescore.py does not
# write it: this run re-relaxes representatives chosen in the BEFORE run, so the clustering is
# that run's, filtered to the scaffolds present here. Filtered, never recomputed -- and the key
# sets are asserted equal, so a mismatch stops rather than silently dropping basins.
if [ ! -f "$AFTER/representatives.csv.clusters.csv" ]; then
    echo "building the clusters manifest from $BEFORE"
    "$PY" - "$BEFORE" "$AFTER" <<'EOF' || die "clusters manifest"
import csv, sys
B, A = sys.argv[1], sys.argv[2]
src = list(csv.DictReader(open(B + '/representatives.csv.clusters.csv')))
reps = list(csv.DictReader(open(A + '/representatives.csv')))
scaf = {r['scaffold'] for r in reps}
keep = [c for c in src if c['scaffold'] in scaf]
ck = {(c['target'], c['scaffold'], c['arm'], c['variant'], c['representative']) for c in keep}
rk = {(r['target'], r['scaffold'], r['arm'], r['variant'], r['structure']) for r in reps}
assert ck == rk, 'cluster rows and representatives disagree: %d vs %d' % (len(ck), len(rk))
with open(A + '/representatives.csv.clusters.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=src[0].keys()); w.writeheader()
    for c in keep:
        w.writerow(c)
print('wrote %d cluster rows' % len(keep))
EOF
fi

banner "2. pair against the unrestrained relax -- THE headline"
# Per structure, same key, gates imported from analyze_relax. Never two distributions.
"$PY" scripts/compare_relax_protocols.py --before "$BEFORE" --after "$AFTER" \
    2>&1 | tee "$AFTER/compare_vs_unrestrained.txt"
[ ${PIPESTATUS[0]} -eq 0 ] || die "compare_relax_protocols.py"

banner "3. peptide-only torsion energy"
# Needs PyRosetta; ~seconds per structure. Writes $AFTER/torsion.csv.
"$PY" scripts/peptide_torsion.py --run "$AFTER" 2>&1 | tail -5
[ ${PIPESTATUS[0]} -eq 0 ] || die "peptide_torsion.py"

banner "4. selection"
"$PY" scripts/analyze_relax.py --run "$AFTER" 2>&1 | tee "$AFTER/analysis.txt"
[ ${PIPESTATUS[0]} -eq 0 ] || die "analyze_relax.py"
"$PY" scripts/selected_sequences.py --run "$AFTER" 2>&1 | tail -3
[ ${PIPESTATUS[0]} -eq 0 ] || die "selected_sequences.py"

banner "5. the 8 synthesis picks, re-read"
"$PY" scripts/compare_picks.py --before "$BEFORE" --after "$AFTER" \
    2>&1 | tee "$AFTER/picks_rechecked.txt"

banner "done"
cat <<'EOF'
Read in this order:
  compare_vs_unrestrained.txt   did the restraint repair the ring, and what did it cost?
                                Look at closure/omega FAIL->pass vs pass->FAIL, and at the
                                control block: the already-clean structures must not have paid
                                ddG or motif RMSD for it.
  analysis.txt                  the new selection, both arms, weighted by basin.
  picks_rechecked.txt           whether the 8 are still the 8.

Then, by hand:
  * self-contact will NOT have moved (18/18 in the smoke). That is expected and is the
    separate open decision in runs/5-analysis/2026-12-21_self-contact-calibration/.
  * update the `status:` line in $AFTER/PROVENANCE, and STATUS.md's state table.
  * if the picks changed, make_deck.py's PICKS list is hardcoded and must be edited before
    the deck is regenerated.
EOF
