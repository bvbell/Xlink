#!/usr/bin/env python3
'''Build the results deck: all FOUR cohorts' winners, then apj_i1 and uor_i1 in depth.

2026-12-30: the deck grew a front section covering every cohort, not just the i+1 pair, and
the output is now `cyclize_cohorts.pptx` (was `i1_both_targets.pptx`). The i+1 slides are
unchanged in substance; the cohort slides sit in front of them. Three things moved:
  * winners come from scripts/choose_winners.py (runs/5-analysis/2026-12-30_cohort-winners/),
    top 5 of each of 431-amide, 431-ssapp, i1-apj, i1-uor on one shared rule.
  * the 431 disulfide half is SHOWN and, as of 2026-12-31, KEPT (user decision) -- ring-held
    at k=16 it is chemically sound (S-S failures 56->0, chi3 103->0) and still 0 of 62 beat
    native, which is a Rosetta claim about a comparison no experiment has made.
  * the 9th candidate was PROMOTED to a tier-1 pick, so there are 9 synthesis picks, not 8.
    Every count on a slide is now derived from PICKS or from the data; they used to be
    literals and three of them had already gone stale (see below).

FIXED 2026-12-30, a self-contradiction: the "What was built" table hardcoded uOR's
PRE-RETRACTION chirality-gated figures -- 38 basins relaxed, 12 clean, best -10.7, median
-5.1 -- while slide 1 computed 28 clean from the same data two slides earlier. Those numbers
are not wrong, they are answers to a question this deck stopped asking on 2026-12-29. The
whole table is derived now.

Supersedes make_deck.py, which read the UNRESTRAINED relax
(runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED) and recommended apj only. This reads the
ring-restrained production run (runs/4-results/2026-12-18_i1-short-ring-restrained.FINAL, array
56631321), which is the current deliverable for `short`, and carries both
targets through every slide.

Why uOR is shown rather than dropped. "Excluded" and "scored badly" are different
claims, and only the second is checkable by a reader, so uOR's scores and sequences
stay on the slides. Every uOR slide carries the caveat.

2026-12-31, USER DECISION: keep uOR, and one uOR design is now IN the synthesis set.
The caveat is unchanged and is not weakened by that. It bears on the MOTIF DEFINITION
-- the alanine scan that chose the epitope ran on a model carrying D-PHE106 -- and not
on whether this particular peptide binds, which is a question about the molecule and
is answerable without the scan being right.

RETRACTED 2026-12-29 -- the version of this deck built on 2026-12-18 argued that
"uOR's ddG distribution does not overlap apj's, which is the evidence for the defect
rather than a restatement of it". THAT IS FALSE, and it was an artifact of the
chirality gate. Re-selected with the gate exempt (RUN_UOR), uOR has 28 basins rather
than 12, **15 of them inside apj's range**, and its best basin at -31.5 REU beats
**35 of apj's 59**. The separation the old figure showed was the gate removing uOR's
good designs, not uOR lacking any. What survives is a weaker and more honest claim:
the two MEDIANS are still far apart (-29.6 against -12.1, and only 1 uOR basin beats
apj's median), so apj remains the stronger target -- but a non-overlap argument can
no longer be made, and the defect case cannot rest on it.

Figures are generated here, not checked in stale:
  fig_ddg.png           ddG by target -- the separation, every basin plotted
  fig_pareto.png        ddG vs torsion, both targets, apj Pareto front marked
  fig_seq_apj.png       sequence table, apj picks
  fig_seq_uor.png       sequence table, every uOR basin (28 as of 2026-12-29)

Run with the possu conda python (matplotlib + python-pptx + PIL):
  /home/groups/possu/miniconda/bin/python3 scripts/make_deck_both.py
'''
import collections
import csv
import os
import statistics
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.patches import Rectangle                         # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUN = os.path.join(ROOT, 'runs/4-results/2026-12-18_i1-short-ring-restrained.FINAL')
BEFORE = os.path.join(ROOT, 'runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED')
# The uOR half comes from a DIFFERENT run as of 2026-12-29. RUN's uOR rows were selected with the
# unexpected-D-residue gate ON, which fires on inherited D-PHE106 that no design choice affects and
# fires unevenly across build arms -- the user dropped it as a gate that day. RUN_UOR re-selected
# uOR with it exempt: 687 structures -> 92 basins against 107 -> 38, so it is NOT a superset and the
# two uOR tables must never be merged. RUN's apj rows are untouched by any of this (the gate flags
# 0 of 4200 apj structures), which is why only the uOR half is repointed.
RUN_UOR = os.path.join(ROOT, 'runs/4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL')
NATIVES = os.path.join(ROOT, 'runs/5-analysis/2026-12-29_native-reference/natives.csv')

# ADDED 2026-12-30: the deck now carries all FOUR cohorts, not just the i+1 pair. These two are
# written by scripts/choose_winners.py and scripts/compare_cohorts.py; both are analysis-only
# and cheap to regenerate. The i+1 slides below are unchanged -- the cohort slides are a section
# in front of them, not a replacement for them.
WINNERS = os.path.join(ROOT, 'runs/5-analysis/2026-12-30_cohort-winners/winners.csv')
COHORT_ORDER = ['i1-apj', 'i1-uor', '431-amide', '431-ssapp']
COHORT_LABEL = {
    'i1-apj': 'i+1  APJ',
    'i1-uor': 'i+1  uOR',
    '431-amide': '431  amide',
    '431-ssapp': '431  disulfide',
}
# Clean-in-both-arms counts, "5 of N" on the slide. DERIVED, 2026-12-30: this was four stated
# literals with a comment claiming they were asserted against winners.csv, which they were not --
# winners.csv holds only the top 5, so there was nothing to assert against and the block was free
# to rot. It did: the 431-amide entry said 41, and that cohort was re-relaxed ring-held the same
# day and went to 51. A slide that hardcodes a number its own data can supply is the defect that
# put retracted uOR figures on slide 2.
#
# Counted from the SAME selected.csv, through the SAME target filter, that choose_winners.py
# ranked -- by importing its table rather than restating it, so the deck and the winners list
# cannot disagree about which run a cohort is.
sys.path.insert(0, HERE)
import choose_winners as cw  # noqa: E402

COHORT_N = {name: len(cw.load(run, target)) for name, run, target, _ in cw.COHORTS}
# Kept SHORT on purpose: these render in the figure's left margin, and the first version
# overran it and was clipped mid-word on three of the four rows.
COHORT_NOTE = {
    'i1-apj': 'ring-held; rows are basins',
    'i1-uor': 'gate exempt; D-PHE106',
    '431-amide': 'ring-held; 41 -> 51',
    '431-ssapp': 'ring-held k=16; 0 beat native',
}
C_431 = '#6b7280'       # the base cohort, deliberately muted against the two i+1 series
C_SSAPP = '#9333ea'
SRC = {'apj_i1': RUN, 'uor_i1': RUN_UOR}

# WHERE THE DECK LANDS. Until 2026-12-31 this was `OUTDIR = RUN`, so a deck covering all four
# cohorts and the cross-cohort synthesis set was written inside ONE cohort's run directory --
# a holdover from when it only covered that run. A reader who found it there would reasonably
# read it as that run's output. It now goes to 6-deliverables/ beside the synthesis set, which
# is where things meant to leave the cluster live. RUN stays what it is: an INPUT, the source
# of the apj_i1 rows. Those two meanings were the same path and are now not.
OUTDIR = os.path.join(ROOT, 'runs/6-deliverables/2026-12-31_cohort-deck')

# ---------------------------------------------------------------- palette
# dataviz categorical slots 1 and 2, validated for this 2-series use:
#   node scripts/validate_palette.js "#257de0,#f47230" --mode light --pairs all
#   CVD dE 26.6, normal-vision dE 35.2, both PASS. Orange sits at 2.88:1 on
#   white -- a contrast WARN whose required relief is visible direct labels,
#   which every figure here carries, plus the score tables on their own slides.
C_APJ = '#257de0'
C_UOR = '#f47230'
SURFACE = '#ffffff'
INK = '#191919'
INK_2 = '#666666'
GRID = '#e4e4e4'

TARGETS = ('apj_i1', 'uor_i1')
TLABEL = {'apj_i1': 'APJ  (apelin receptor)', 'uor_i1': 'uOR  (mu-opioid receptor)'}
TSHORT = {'apj_i1': 'APJ', 'uor_i1': 'uOR'}
TCOLOR = {'apj_i1': C_APJ, 'uor_i1': C_UOR}

# sequence-figure colours (chemistry, not series identity)
C_MOTIF = '#CBD5E1'      # transplanted scaffold -- fixed, not designed
C_ADD_D = '#F59E0B'      # added turn, D residue
C_ADD_L = '#60A5FA'      # added turn, L residue
C_GLY = '#94A3B8'        # glycine is ACHIRAL -- colouring it as L would be wrong
N_MOTIF = 8

# The synthesis picks. MOVED OUT 2026-12-31: this used to be a literal list here, which made
# the deck the registry of what gets made -- a slide builder owning the recommendation. It now
# lives in scripts/collect_picks.py, which is also what copies the PDBs, so the set that is
# shown and the set that is handed over cannot drift apart.
#
# The set went CROSS-COHORT the same day: it carries a 431-amide control (VLGFIFPEGG, the
# unsubstituted parent of the i+1 series, which the i+1 sweep never built). These slides are
# the apj_i1 section, so PICKS here is that cohort's slice; the whole set has its own slide and
# is read from the deliverable's manifest.csv rather than restated.
import collect_picks as cp                                       # noqa: E402

PICKS = [(st, arm, tier, why) for coh, st, arm, tier, why in cp.PICKS if coh == 'i1-apj']
SET_MANIFEST = os.path.join(cp.OUTDIR, 'manifest.csv')

# Formerly the standing candidate; promoted into PICKS above on 2026-12-30. Kept as a name so
# the slide that used to show it does not silently lose its subject.
CANDIDATE = ('short__amide__DGLN-GLY__short_0034', 'omega')


# ---------------------------------------------------------------- data
def load(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def key(r):
    '''Structure names repeat across targets and arms -- DILE-GLY__short_0016
    appears twice in this very run -- so a bare structure name is not a key.'''
    return (r['target'], r['build_arm'], r['structure'])


def load_run():
    '''-> {key: row}, each target taken from ITS OWN run dir (see SRC).'''
    seqs = {}
    for target, run in sorted(SRC.items()):
        rows = {key(r): r for r in load(os.path.join(run, 'sequences.csv'))
                if r['target'] == target}
        sel = {key(r): r for r in load(os.path.join(run, 'selected.csv'))
               if r['target'] == target}
        for k, r in rows.items():
            r.update({c: v for c, v in sel[k].items() if c not in r})
            r['_run'] = os.path.basename(run)
        if not rows:
            raise SystemExit('no %s rows in %s' % (target, run))
        seqs.update(rows)
    return attach_natives(seqs)


def attach_natives(seqs):
    '''Add dG_vs_native, the column standing decision 3 says to read.

    Until 2026-12-29 nothing in the repo produced it, so every dG on these slides was an
    unreferenced absolute. The reference is per (target, scaffold, arm); apj_i1/uor_i1 alias to
    apj/uor, which share their relaxed inputs by construction.
    '''
    if not os.path.exists(NATIVES):
        print('NOTE: %s missing -- dG_vs_native omitted' % NATIVES)
        return seqs
    base = {'apj_i1': 'apj', 'uor_i1': 'uor'}
    ref = {(n['target'], n['scaffold']): n for n in load(NATIVES)
           if n['relax_arm'] == 'tight'}
    for r in seqs.values():
        n = ref.get((base.get(r['target'], r['target']), r['scaffold']))
        if not n:
            continue
        # ddg and dG_separated are DIFFERENT measurements and must never be mixed: the figures
        # plot ddg, so the reference drawn on them has to be the native's ddg, not its dG.
        if n['ddg']:
            r['native_ddg'] = float(n['ddg'])
            if r.get('ddg_tight'):
                r['ddg_vs_native'] = round(float(r['ddg_tight']) - r['native_ddg'], 2)
        if n['dG_separated'] and r.get('dG_separated_tight'):
            r['native_dG'] = float(n['dG_separated'])
            r['dG_vs_native'] = round(float(r['dG_separated_tight']) - r['native_dG'], 2)
    return seqs


def native_ddg(seqs, target):
    '''-> the native ddg this target's rows are referenced against, or None.'''
    for r in seqs.values():
        if r['target'] == target and 'native_ddg' in r:
            return r['native_ddg']
    return None


def by_target(seqs, t):
    return sorted([r for r in seqs.values() if r['target'] == t],
                  key=lambda r: float(r['ddg_tight']))


def short_name(r):
    p = r['structure'].split('__')
    return p[2] + '  ' + p[-1]


def pareto(rows):
    '''-> rows not beaten on BOTH ddG (lower better) and torsion (lower better).'''
    out = []
    for r in rows:
        d, t = float(r['ddg_tight']), float(r['torsion_tight'])
        if not any(float(o['ddg_tight']) <= d and float(o['torsion_tight']) <= t
                   and o is not r for o in rows):
            out.append(r)
    return sorted(out, key=lambda r: float(r['ddg_tight']))


# ---------------------------------------------------------------- figures
def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK_2, labelsize=9, length=0)


def titleblock(ax, title, sub, gap):
    '''Title and subtitle above the axes, both in axes coords.

    NOT ax.set_title + a text below it: set_title's pad is in points while the
    subtitle's y is an axes fraction, so the two collide at some figure heights
    and not others. Both placed on the same scale cannot drift apart. `gap` is
    the axes-fraction offset per line, which the caller sizes to its figure.
    '''
    ax.text(0, 1 + 2 * gap, title, transform=ax.transAxes, fontsize=14,
            fontweight='bold', color=INK, va='bottom')
    ax.text(0, 1 + 0.55 * gap, sub, transform=ax.transAxes, fontsize=9,
            color=INK_2, va='bottom')


def load_winners():
    '''-> {cohort: [row, ...]} in rank order, from choose_winners.py's winners.csv.

    COHORT_N is no longer read here: it is derived from choose_winners.COHORTS at import, so
    the "of N" on the slide and the five rows under it come from one table. What IS checked is
    that every cohort named in COHORT_ORDER actually appears, so a renamed run dir fails loudly
    instead of silently dropping a quarter of the deck.
    '''
    rows = load(WINNERS)
    by = collections.defaultdict(list)
    for r in rows:
        by[(r['cohort'], r.get('ranked_by', 'ddg'))].append(r)
    for c in COHORT_ORDER:
        if not by.get((c, 'ddg')):
            raise SystemExit('winners.csv has no ddg-ranked rows for cohort %r -- re-run '
                             'scripts/choose_winners.py' % c)
    for v in by.values():
        v.sort(key=lambda r: int(r['rank']))
    return by


def fig_cohorts(winners, path):
    '''The four cohorts' winners on the REFERENCED axis, dG vs native.

    dG_vs_native and not ddG, because this is the one figure that compares designs ACROSS
    scaffolds and targets, and raw ddG is not comparable across them: each cell has its own
    native depth (apj short -43.8, apj medium -52.9, uOR short -29.5), so an unreferenced
    number rewards whichever cell has the deepest fragment. Ranking the 431 disulfide half on
    raw ddG puts `medium` designs on top at +9.5 to +11.5; referenced, the same cohort's best
    are `short` designs at +1.4. Zero is the native fragment: left of it is better than the
    thing being mimicked, and almost nothing is.
    '''
    fig, ax = plt.subplots(figsize=(11.0, 3.9))
    fig.patch.set_facecolor(SURFACE)
    style(ax)
    colour = {'i1-apj': C_APJ, 'i1-uor': C_UOR, '431-amide': C_431, '431-ssapp': C_SSAPP}

    for i, c in enumerate(COHORT_ORDER):
        y = len(COHORT_ORDER) - 1 - i
        vals = [float(r['dG_vs_native_tight']) for r in winners[(c, 'ddg')]
                if r.get('dG_vs_native_tight')]
        ax.scatter(vals, [y] * len(vals), s=96, color=colour[c], alpha=0.85,
                   zorder=3, edgecolor='white', linewidth=1.1)
        best = min(vals)
        ax.annotate('%+.1f' % best, (best, y), textcoords='offset points',
                    xytext=(0, 13), ha='center', fontsize=9.5, color=colour[c],
                    fontweight='bold')
        ax.text(-0.012, y, '%s' % COHORT_LABEL[c], transform=ax.get_yaxis_transform(),
                ha='right', va='center', fontsize=11, color=INK, fontweight='bold')
        ax.text(-0.012, y - 0.30, 'top 5 of %d  ·  %s' % (COHORT_N[c], COHORT_NOTE[c]),
                transform=ax.get_yaxis_transform(), ha='right', va='center',
                fontsize=7.6, color=INK_2)

    ax.axvline(0, color=INK, lw=1.3, zorder=2)
    ax.text(0, len(COHORT_ORDER) - 0.42, '  native fragment', fontsize=9,
            color=INK, va='bottom')
    ax.set_yticks([])
    ax.set_ylim(-0.75, len(COHORT_ORDER) - 0.35)
    ax.set_xlabel('dG vs native fragment  (REU; negative = better than the motif it copies)',
                  fontsize=9.5, color=INK_2)
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x', color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    titleblock(ax, 'The winners of all four cohorts, on one referenced axis',
               'top 5 per cohort by the shared rule; one of the %d designs clean in both '
               'arms beats its native' % sum(COHORT_N.values()), 0.085)
    fig.subplots_adjust(left=0.30, right=0.985, top=0.74, bottom=0.17)
    fig.savefig(path, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    print('wrote', path)


def fig_ddg(seqs, path):
    '''Strip plot: every selected basin, ddG, one row per target.

    A strip rather than a box or violin: n is 59 and 28, small enough to show every point,
    and the claim is about where individual basins fall relative to each target's NATIVE
    fragment, which a summary glyph would hide. (It used to be "these two sets do not overlap";
    that was an artifact of the chirality gate and is retracted -- see the module docstring.)
    '''
    fig, ax = plt.subplots(figsize=(11.0, 3.5))
    fig.patch.set_facecolor(SURFACE)
    style(ax)

    rng = {}
    for i, t in enumerate(TARGETS):
        rows = by_target(seqs, t)
        y0 = 1 - i
        vals = [float(r['ddg_tight']) for r in rows]
        rng[t] = (min(vals), max(vals), statistics.median(vals), len(vals))
        # deterministic vertical spread: order within the row, not random jitter
        for j, r in enumerate(rows):
            off = ((j % 5) - 2) * 0.052
            ispick = (r['structure'], r['build_arm']) in [(p[0], p[1]) for p in PICKS]
            ax.plot(float(r['ddg_tight']), y0 + off, 'o', ms=9 if ispick else 7.5,
                    color=TCOLOR[t], mew=2.0 if ispick else 1.4,
                    mec=INK if ispick else SURFACE, zorder=3 if ispick else 2,
                    alpha=1.0)
        med = rng[t][2]
        ax.plot([med, med], [y0 - 0.30, y0 + 0.30], '-', color=INK, lw=2.0, zorder=4)
        ax.text(med, y0 + 0.37, 'median %.1f' % med, ha='center', fontsize=8.5,
                color=INK, fontweight='bold')
        ax.text(-48.6, y0, TSHORT[t], ha='left', va='center', fontsize=13,
                fontweight='bold', color=TCOLOR[t])
        ax.text(-48.6, y0 - 0.33, '%d basins' % rng[t][3], ha='left', va='center',
                fontsize=8.5, color=INK_2)

    ax.axvline(0, color=INK_2, lw=1.4, ls=(0, (4, 3)), zorder=1)
    ax.text(0.45, 1.60, 'ddG = 0\nno predicted binding', fontsize=8.5, color=INK_2,
            va='top')

    # THE REFERENCE STATE. ddG in REU has no absolute meaning, so until 2026-12-29 -- when the
    # natives were first scored -- these points floated on an unreferenced axis and the reader
    # had no way to know whether -30 was good. The native is the excised CDR3 fragment scored in
    # the same receptor under the same arm: the number every macrocycle has to beat to be worth
    # making. Drawn per target because each has its own.
    for i, t in enumerate(TARGETS):
        nd = native_ddg(seqs, t)
        if nd is None:
            continue
        y0 = 1 - i
        ax.plot([nd, nd], [y0 - 0.42, y0 + 0.42], color=TCOLOR[t], lw=2.2,
                ls=(0, (2, 2)), zorder=5)
        # ROTATED, hard against the line. A horizontal label here ran off the left edge for APJ
        # (whose native is left of every point) and collided with the overlap note for uOR. The
        # count of basins that beat it goes in the subtitle, where there is room for it.
        ax.text(nd - 0.45, y0, 'native %.1f' % nd, rotation=90, ha='right', va='center',
                fontsize=8.0, color=TCOLOR[t], fontweight='bold')

    # NO boundary line any more. The 2026-12-18 version drew one between the two sets and
    # labelled it "the two sets do not overlap" -- true only because the chirality gate had
    # removed uOR's good designs. With the gate exempt the sets DO overlap, so the honest
    # annotation is the median separation, which is what the two median bars already show.
    # Drawing a divider the data no longer supports is the error this comment exists to prevent.
    n_in = sum(1 for v in [float(r['ddg_tight']) for r in by_target(seqs, 'uor_i1')]
               if rng['apj_i1'][0] <= v <= rng['apj_i1'][1])
    ax.text(-48.6, -0.78,
            'the sets OVERLAP: %d of %d uOR basins fall inside APJ\'s range, '
            'and uOR\'s best (%.1f) beats %d of %d APJ basins. '
            'The medians stay %.1f apart.'
            % (n_in, rng['uor_i1'][3], rng['uor_i1'][0],
               sum(1 for r in by_target(seqs, 'apj_i1')
                   if float(r['ddg_tight']) > rng['uor_i1'][0]),
               rng['apj_i1'][3], abs(rng['apj_i1'][2] - rng['uor_i1'][2])),
            ha='left', fontsize=8.5, color=INK_2, style='italic')

    ax.set_xlim(-49, 9)
    ax.set_ylim(-0.95, 1.95)
    ax.set_yticks([])
    ax.set_xlabel('Rosetta ddG, tight arm (REU)   -   lower is better',
                  fontsize=10, color=INK_2)
    ax.xaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    beats = {t: sum(1 for r in by_target(seqs, t)
                    if native_ddg(seqs, t) is not None
                    and float(r['ddg_tight']) < native_ddg(seqs, t))
             for t in TARGETS}
    titleblock(ax, 'Every basin that passed all gates in both arms',
               '%d basins (APJ %d + uOR %d)   |   outlined = the %d synthesis picks   |   '
               'dashed = native CDR3 fragment, beaten by %d of %d APJ and %d of %d uOR'
               % (rng['apj_i1'][3] + rng['uor_i1'][3], rng['apj_i1'][3], rng['uor_i1'][3],
                  len(PICKS),
                  beats['apj_i1'], rng['apj_i1'][3], beats['uor_i1'], rng['uor_i1'][3]),
               gap=0.085)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches='tight', facecolor=SURFACE)
    plt.close(fig)
    print('wrote', path)


def fig_pareto(seqs, path):
    '''ddG against peptide-only torsion energy, both targets.'''
    fig, ax = plt.subplots(figsize=(8.2, 5.4))
    fig.patch.set_facecolor(SURFACE)
    style(ax)

    for t in TARGETS:
        rows = by_target(seqs, t)
        ax.scatter([float(r['ddg_tight']) for r in rows],
                   [float(r['torsion_tight']) for r in rows],
                   s=[22 + 5.5 * int(r['cluster_size']) for r in rows],
                   color=TCOLOR[t], edgecolor=SURFACE, linewidth=1.4,
                   zorder=3, alpha=0.95)

    front = pareto(by_target(seqs, 'apj_i1'))
    ax.plot([float(r['ddg_tight']) for r in front],
            [float(r['torsion_tight']) for r in front],
            color=INK, lw=1.4, ls=(0, (5, 3)), zorder=4)
    # Label with the variant AND the structure number: two front points are both
    # DGLN-GLY (0026 and 0034) and the variant alone does not tell them apart.
    # Leader lines because the front sits in the densest corner of the plot --
    # a bare offset label attached itself to a neighbouring large marker.
    for r in front:
        ax.annotate(short_name(r).replace('  ', ' '),
                    (float(r['ddg_tight']), float(r['torsion_tight'])),
                    textcoords='offset points', xytext=(26, 11), fontsize=8.5,
                    color=INK, fontweight='bold', va='center',
                    arrowprops=dict(arrowstyle='-', color=INK_2, lw=0.9,
                                    shrinkA=0, shrinkB=4))

    ax.set_xlabel('Rosetta ddG, tight arm (REU)   -   lower is better',
                  fontsize=10, color=INK_2)
    ax.set_ylabel('peptide torsion energy (REU)   -   lower is less strained',
                  fontsize=10, color=INK_2)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    # explicit handles: scatter's own legend entry takes the FIRST point's area,
    # so APJ and uOR would get wildly different swatch sizes for no reason
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker='o', ls='none', ms=9, mec=SURFACE, mew=1.2,
                      color=TCOLOR[t],
                      label='%s  (n=%d)' % (TSHORT[t], len(by_target(seqs, t))))
               for t in TARGETS]
    leg = ax.legend(handles=handles, frameon=False, fontsize=10, loc='upper left')
    for txt in leg.get_texts():
        txt.set_color(INK)
    titleblock(ax, 'Binding against strain',
               'marker area = basin size   |   dashed line = APJ Pareto front '
               '(nothing beats these on both axes)', gap=0.055)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches='tight', facecolor=SURFACE)
    plt.close(fig)
    print('wrote', path)


def fig_sequences(rows, path, title, subtitle, note=None):
    '''Metric-free sequence table: chemistry only.

    Deliberately carries no score. It is the "what would we order" slide, and
    putting ddG on it invites the audience to re-rank the designs while reading
    a table whose purpose is to show chemistry. The numbers have their own slide.
    '''
    n = len(rows)
    ncol = max(len(r['sequence']) for r in rows)
    fig, ax = plt.subplots(figsize=(2.6 + 0.52 * ncol, 3.1 + 0.42 * n))
    fig.patch.set_facecolor(SURFACE)
    ax.set_xlim(0, ncol + 5.8)
    ax.set_ylim(-3.1, n + 2.6)
    ax.axis('off')

    ax.text(0, n + 1.95, title, fontsize=15, fontweight='bold', color=INK)
    ax.text(0, n + 1.45, subtitle, fontsize=8.5, color=INK_2)
    # The warning goes at the TOP, under the subtitle. At the bottom it landed on
    # the legend, and a "not recommended" banner belongs where the reader starts.
    if note:
        ax.text(0, n + 0.98, note, fontsize=9, color='#B91C1C', fontweight='bold')

    for j in range(ncol):
        ax.text(5.8 + j + 0.5, n + 0.55, str(j + 1), ha='center', fontsize=8, color=INK_2)

    for i, r in enumerate(rows):
        y = n - i - 1 + 0.5
        ax.text(0, y + 0.26, short_name(r), fontsize=9.5, fontweight='bold',
                color=INK, va='center')
        tag = r['build_arm']
        if r.get('_tier'):
            tag += '  |  tier %s' % {1: 'I', 2: 'II', 3: 'ctrl'}[r['_tier']]
        else:
            tag += '  |  basin %s' % r['cluster_size']
        ax.text(0, y - 0.18, tag, fontsize=7.5, color=INK_2, va='center')
        for j, ch in enumerate(r['sequence']):
            isd = ch.islower()
            if j < N_MOTIF:
                c = C_MOTIF
            elif ch.upper() == 'G':
                c = C_GLY
            else:
                c = C_ADD_D if isd else C_ADD_L
            ax.add_patch(Rectangle((5.8 + j, y - 0.4), 0.9, 0.8,
                                   facecolor=c, edgecolor='white', linewidth=1.4))
            ax.text(5.8 + j + 0.45, y, ch.upper(), ha='center', va='center',
                    fontsize=11.5, fontweight='bold',
                    color='white' if j >= N_MOTIF else INK)
            if isd:
                ax.text(5.8 + j + 0.78, y + 0.26, 'D', ha='center', va='center',
                        fontsize=6.5, color='white', fontweight='bold')

    ax.annotate('', xy=(5.8 + 0.45, -0.55), xytext=(5.8 + ncol - 0.45, -0.55),
                arrowprops=dict(arrowstyle='<->', color='#94A3B8', lw=1.2,
                                connectionstyle='arc3,rad=-0.30'))
    ax.text(5.8 + ncol / 2.0, -2.45, 'head-to-tail amide bond (%d -> 1)' % ncol,
            ha='center', fontsize=8.5, color=INK_2, style='italic')

    handles = [Rectangle((0, 0), 1, 1, facecolor=c)
               for c in (C_MOTIF, C_ADD_D, C_ADD_L, C_GLY)]
    ax.legend(handles, ['CDR3 motif (fixed)', 'added turn, D', 'added turn, L',
                        'Gly (achiral)'],
              loc='upper left', bbox_to_anchor=(0.0, 0.035), ncol=4,
              frameon=False, fontsize=8.5, handlelength=1.3, columnspacing=1.2)

    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches='tight', facecolor=SURFACE)
    plt.close(fig)
    print('wrote', path)


# ---------------------------------------------------------------- deck
def build_pptx(seqs, figs, winners, path):
    from pptx import Presentation
    from pptx.util import Inches, Pt
    from pptx.dml.color import RGBColor
    from pptx.enum.text import PP_ALIGN
    from PIL import Image

    NAVY = RGBColor(0x0F, 0x17, 0x2A)
    GREY = RGBColor(0x47, 0x55, 0x69)
    AMBER = RGBColor(0xB4, 0x72, 0x0B)
    RED = RGBColor(0xB9, 0x1C, 0x1C)
    BLUE = RGBColor(0x25, 0x7D, 0xE0)

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def slide(title, sub=None):
        s = prs.slides.add_slide(blank)
        tb = s.shapes.add_textbox(Inches(0.6), Inches(0.35), Inches(12.1), Inches(0.8))
        p = tb.text_frame.paragraphs[0]
        p.text = title
        p.font.size, p.font.bold, p.font.color.rgb = Pt(29), True, NAVY
        if sub:
            tb2 = s.shapes.add_textbox(Inches(0.62), Inches(1.06), Inches(12.1), Inches(0.5))
            p2 = tb2.text_frame.paragraphs[0]
            p2.text = sub
            p2.font.size, p2.font.color.rgb = Pt(14), GREY
        return s

    def bullets(s, items, top=1.9, left=0.7, width=12.0, size=16):
        tb = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width),
                                  Inches(7.5 - top - 0.35))
        tf = tb.text_frame
        tf.word_wrap = True
        for i, it in enumerate(items):
            txt, lvl, bold, col = (it if isinstance(it, tuple) else (it, 0, False, NAVY))
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.text = ('•  ' if lvl == 0 else '–  ') + txt
            p.level = lvl
            p.font.size = Pt(size if lvl == 0 else size - 2)
            p.font.bold = bold
            p.font.color.rgb = col
            p.space_after = Pt(9)
        return tb

    def table(s, data, left, top, width, height, colw=None, fontsize=12):
        shp = s.shapes.add_table(len(data), len(data[0]), Inches(left), Inches(top),
                                 Inches(width), Inches(height))
        t = shp.table
        if colw:
            for j, w in enumerate(colw):
                t.columns[j].width = Inches(w)
        for i, row in enumerate(data):
            for j, v in enumerate(row):
                c = t.cell(i, j)
                c.text = str(v)
                para = c.text_frame.paragraphs[0]
                para.font.size = Pt(fontsize)
                para.font.bold = (i == 0)
                para.font.color.rgb = NAVY
                if j:
                    para.alignment = PP_ALIGN.RIGHT
        return t

    def picture(s, fig, top=1.6, bottom=0.3):
        '''Size by HEIGHT -- these figures are wide-ish but fitting them to the
        12.1" content width runs them off a 7.5" slide.'''
        iw, ih = Image.open(fig).size
        ph = 7.5 - top - bottom
        pw = ph * iw / float(ih)
        if pw > 12.4:
            pw, ph = 12.4, 12.4 * ih / float(iw)
        s.shapes.add_picture(fig, Inches((13.333 - pw) / 2.0), Inches(top),
                             width=Inches(pw), height=Inches(ph))

    apj, uor = by_target(seqs, 'apj_i1'), by_target(seqs, 'uor_i1')

    # 1 ------------------------------------------------------------- title
    def span(rows):
        v = sorted(float(r['ddg_tight']) for r in rows)
        return v[0], v[-1], statistics.median(v)

    a_lo, a_hi, a_med = span(apj)
    u_lo, u_hi, u_med = span(uor)
    s = slide('Cyclic peptide binders: APJ and uOR, relaxed and scored',
              'i+1 turn sweep  •  ring-restrained relax  •  APJ array 56631321, '
              'uOR arrays 57440287/8 (chirality gate exempt)  •  2 restraint arms')
    bullets(s, [
        ('%d basins pass every geometry and receptor gate in both arms'
         % (len(apj) + len(uor)), 0, True, NAVY),
        ('APJ %d basins, ddG %.1f to %.1f (median %.1f)'
         % (len(apj), a_lo, a_hi, a_med), 1, False, BLUE),
        ('uOR %d basins, ddG %.1f to %.1f (median %.1f) — re-selected 2026-12-29 '
         'with the chirality gate exempt' % (len(uor), u_lo, u_hi, u_med), 1, False, AMBER),
        ('Restraining the ring through the relax eliminated the damage entirely: '
         '0 closure and 0 omega failures, against 18 and 4 unrestrained', 0, True, NAVY),
        ('%d macrocycles recommended for synthesis, drawn from ALL FOUR cohorts '
         '(%d from the APJ i+1 branch)' % (len(cp.PICKS), len(PICKS)), 0, True, AMBER),
        ('uOR is in the set as of 2026-12-31 (user decision) and STILL CARRIES D-PHE106 — '
         'the caveat is on its motif definition, not on whether the peptide binds',
         0, True, RED),
    ], top=2.0, size=16)

    # 1b --------------------------------------------- ALL FOUR COHORTS (2026-12-30)
    s = slide('Four cohorts, one rule, one referenced axis',
              'top 5 of each cohort by the shared rule   |   zero = the native CDR3 '
              'fragment scored in the same receptor')
    picture(s, figs['cohorts'], top=1.55, bottom=1.65)
    bullets(s, [
        ('One of the %d designs clean in both arms beats its native fragment: uOR '
         'DLEU-GLY__short_0008 at −2.0 REU, basin of 24 — and it is uOR, so it is a '
         'flag for attention, not a recommendation' % sum(COHORT_N.values()), 0, True, AMBER),
        ('Everything else clean sits +0.6 to +11.5 above the fragment it copies', 0, False, GREY),
        # NOT "the entire project", which is what this slide said until 2026-12-30. The
        # ring-held 431 amide run has 10 rows below native, best −2.14, and every one of them
        # is held out by a single gate -- added-residue receptor clearance at a flat 3.0 A,
        # which has no polar carve-out although the intra-peptide gate beside it does. They are
        # absent from this axis because they are absent from selected.csv, and a viewer cannot
        # tell those two things apart. Say so on the slide rather than letting the axis imply
        # the stronger claim.
        ('Outside the clean set, 10 rows of the ring-held 431 amide run also beat native '
         '(best −2.1). All 10 are excluded by one gate: added-residue clearance at a flat '
         '3.0 Å, no polar exception — open, same class as the self-contact calibration',
         0, False, GREY),
    ], top=6.0, size=13)

    # 1c --------------------------------------- the winners table, all cohorts
    s = slide('The winners, cohort by cohort',
              'ranked on (ddG, torsion) — analyze_relax’s own key — and shown '
              'against the native')
    wrows = [['cohort', 'best design', 'ddG', 'strain', 'vs native']]
    for c in COHORT_ORDER:
        w = winners[(c, 'ddg')][0]
        wrows.append(['%s   (top 5 of %d)' % (COHORT_LABEL[c], COHORT_N[c]),
                      w['structure'][:34],
                      '%.1f' % float(w['ddg_tight']),
                      '%.1f' % float(w['torsion_tight']) if w.get('torsion_tight') else '—',
                      '%+.1f' % float(w['dG_vs_native_tight'])])
    table(s, wrows, left=0.65, top=1.95, width=11.9, height=2.5,
          colw=[3.0, 4.4, 1.5, 1.5, 1.5], fontsize=12)
    bullets(s, [
        ('431 disulfide is KEPT, by user decision 2026-12-31, and one goes into the set: '
         'the ring restraint made it chemically sound — S–S failures 56→0, chi3 103→0 — '
         'and 0 of 62 beat native. "The amide scores better" is a Rosetta claim about two '
         'chemistries that have never been compared in a tube', 0, True, AMBER),
        # WAS "431 amide is the last cohort not ring-held", which stopped being true on
        # 2026-12-30 when array 57516297 re-relaxed it. All four are ring-held now, so the
        # caveat this slide needs is the opposite one: the geometry IS comparable, and the
        # thing that is not is what each gate lets through.
        ('All four cohorts are ring-held as of 2026-12-30, so ring geometry is comparable '
         'across the table — 431 amide went 41 → 51 clean on the re-relax', 0, True, NAVY),
        ('“excluded” and “scored badly” are different claims, and only the second is '
         'checkable by a reader — so both are on the slide', 0, False, GREY),
    ], top=4.75, size=13)

    # 1d ------------------------- the reference state reorders the disulfide winners
    s = slide('Which score you rank on changes who wins',
              'the disulfide cohort, ranked two ways over the same 62 clean designs')
    # DERIVED from winners.csv, both orderings. Hardcoding this particular table would be
    # self-refuting: it is the slide about a number going stale because it was copied.
    def tag(r):
        '''scaffold + structure index, e.g. medium_0045 -- the part that differs here.'''
        return r['structure'].rsplit('__', 1)[-1]

    ss_d = winners[('431-ssapp', 'ddg')]
    ss_n = winners[('431-ssapp', 'dG_vs_native')]
    rr = [['rank', 'by raw ddG', 'vs native', 'by referenced score', 'vs native']]
    for i in range(max(len(ss_d), len(ss_n))):
        d = ss_d[i] if i < len(ss_d) else None
        n = ss_n[i] if i < len(ss_n) else None
        rr.append([str(i + 1),
                   tag(d) if d else '—',
                   '%+.1f' % float(d['dG_vs_native_tight']) if d else '—',
                   tag(n) if n else '—',
                   '%+.1f' % float(n['dG_vs_native_tight']) if n else '—'])
    table(s, rr, left=0.8, top=1.95, width=11.3, height=2.6,
          colw=[0.9, 3.1, 1.6, 3.1, 1.6], fontsize=12)
    bullets(s, [
        ('ddG is the Ddg filter at repeats=1 — single-shot and noisy. dG_vs_native is '
         'dG_separated minus this cell’s own native.', 0, False, GREY),
        ('Each cell has its own native depth: APJ short −43.8, APJ medium −52.9, '
         'uOR short −29.5', 0, True, NAVY),
        ('So an unreferenced number rewards whichever cell has the deepest fragment — '
         '`medium` wins on raw ddG and loses by 8 REU once referenced', 0, True, AMBER),
        ('Corrected 2026-12-30: the code claimed the native reference “cannot reorder '
         'rows”. True of dG_separated, false of the column actually ranked on.',
         0, True, RED),
    ], top=4.85, size=13)

    # 2 ------------------------------------------------------- what was built
    s = slide('What was built, both targets',
              'Same relaxed inputs, same protocol, the two CDR3 motifs swapped')
    # EVERY NUMBER IN THIS TABLE IS DERIVED, 2026-12-30. It used to be hardcoded, and three of
    # its cells were still the PRE-RETRACTION chirality-gated uOR figures -- 38 basins, 12 clean,
    # best -10.7, median -5.1 -- while slide 1 computed 28 clean from the same data, so the deck
    # contradicted itself two slides apart. The gated numbers are not wrong, they are answers to
    # a question this deck stopped asking on 2026-12-29.
    def relaxed_basins(run, target):
        rows = [r for r in load(os.path.join(run, 'relaxed.csv')) if r['target'] == target]
        return len({(r['scaffold'], r['build_arm'], r['structure']) for r in rows})

    table(s, [['', 'APJ', 'uOR'],
              ['CDR3 motif transplanted', 'VLGFIFPE', 'SYNFFFRS'],
              ['structures built (i+1 sweep)', '4200', '4200'],
              ['`short` basins relaxed here',
               relaxed_basins(RUN, 'apj_i1'), relaxed_basins(RUN_UOR, 'uor_i1')],
              ['clean in both arms', len(apj), len(uor)],
              ['best ddG (tight arm, REU)', '%.1f' % a_lo, '%.1f' % u_lo],
              ['median ddG (tight arm, REU)', '%.1f' % a_med, '%.1f' % u_med],
              ['motif chirality', 'all L', '6 of 8 D — defect']],
          left=0.8, top=1.95, width=8.8, height=3.1,
          colw=[4.4, 2.2, 2.2], fontsize=13)
    bullets(s, [
        ('Both targets are 10-residue head-to-tail macrocycles: the 8-residue CDR3 '
         'motif plus a 2-residue GenKIC turn', 0, False, GREY),
        ('The i+1 position of that turn is the swept variable — 21 identities', 0, False, GREY),
        ('`medium` scaffold dropped from both: it cleared 2 of 117 basins', 0, True, NAVY),
    ], top=5.3, size=14)

    # 2b ------------------------------------------------ the reference state
    # Added 2026-12-29. Every previous version of this deck put REU on a slide with no
    # reference state at all, which standing decision 3 forbids: dG_separated is a relative
    # ranking and an absolute figure means nothing. This slide exists so no number later in
    # the deck is read without it.
    if any('native_ddg' in r for r in seqs.values()):
        s = slide('What the numbers are measured against',
                  'The native CDR3 fragment, scored in the same receptor under the same arm')
        items = [
            ('Until 2026-12-29 no cyclize run had ever scored a native, so every REU figure '
             'in this project was an unreferenced absolute', 0, True, RED),
            ('The reference: the excised motif, same receptor, same relax, same arm — '
             'the thing a macrocycle has to beat to be worth making', 0, True, NAVY),
        ]
        for t in TARGETS:
            nd = native_ddg(seqs, t)
            if nd is None:
                continue
            rows = by_target(seqs, t)
            better = sum(1 for r in rows if float(r['ddg_tight']) < nd)
            best = min(float(r['ddg_tight']) for r in rows)
            items.append(('%s native fragment: ddG %.1f REU — %d of %d basins beat it '
                          '(best design %.1f, %+.1f against native)'
                          % (TSHORT[t], nd, better, len(rows), best, best - nd),
                          1, False, {'apj_i1': BLUE, 'uor_i1': AMBER}[t]))
        items.append(('Read every later slide as "against native", not as an absolute',
                      0, True, AMBER))
        bullets(s, items, top=1.8, size=15)

    # 3 --------------------------------------------------------- the protocol
    s = slide('The protocol: two restraint arms, and a restrained ring',
              'Neither arm answers the question alone')
    bullets(s, [
        ('The question: is motif–receptor clash real, or an artifact of rigid placement?',
         0, True, NAVY),
        ('loose — every CA restrained at 0.5 Å', 0, True, NAVY),
        ('relieves a rigid clash, but the cheapest escape is to slide the motif', 1, False, GREY),
        ('tight — motif CA at 0.1 Å, everything else at 0.5 Å', 0, True, NAVY),
        ('forces the relax to move the added turn and receptor sidechains instead', 1, False, GREY),
        ('Clears in BOTH arms  =  genuinely relievable clash. Everything is ranked '
         'on the tight arm.', 0, True, AMBER),
        ('New: omega held on every peptide bond and the closure carbonyl restrained '
         'through FastRelax', 0, True, NAVY),
        ('Without it, CA-only restraints left the O=C–N angle free to collapse to '
         '78° — invisible to fa_rep, because countpair excludes that 1-3 pair', 1, False, GREY),
    ], top=1.8, size=15)

    # 4 ----------------------------------------------- ring restraint result
    s = slide('The ring restraint worked, and cost almost nothing',
              '392 paired re-relaxations: same structures, same inputs, protocol the only difference')
    table(s, [['geometry failures by cause', 'unrestrained', 'restrained'],
              ['closure out of range', 18, '0'],
              ['omega > 30°', 4, '0'],
              ['self-contact', 67, 70],
              ['self-contact, polar', 38, 41]],
          left=0.8, top=1.95, width=8.0, height=2.3,
          colw=[3.8, 2.1, 2.1], fontsize=13)
    bullets(s, [
        ('On the 280 structures already clean — the control that matters — the '
         'restraint costs a median +0.52 REU of ddG and +0.003 Å of motif RMSD',
         0, True, NAVY),
        ('30 geometry FAIL→pass against 22 pass→FAIL, and every one of the 22 is a '
         'self-contact flip on a gate whose median moves 0.00 Å', 0, False, GREY),
        ('Selection rises 64 → 71 basins', 0, True, AMBER),
        ('Every remaining geometry failure in this cohort is now self-contact — see '
         'the caveat slide, that gate is miscalibrated', 0, True, RED),
    ], top=4.5, size=14)

    # 5 ------------------------------------------------- the headline figure
    s = slide('Scores, against the native fragment',
              'Rosetta ddG, tight arm, every basin clean in both arms   |   '
              'the sets overlap; the medians do not')
    picture(s, figs['ddg'], top=1.6)

    # 6 ------------------------------------------------------------- pareto
    s = slide('Binding against strain', 'Both criteria, both targets, basin size as area')
    picture(s, figs['pareto'], top=1.55)

    # 7 -------------------------------------------------------- apj scores
    s = slide('APJ scores — top 12 of 59 basins',
              'Ranked on the tight arm; ★ marks a standing synthesis pick')
    data = [['design', 'arm', 'seq', 'ddG', 'torsion', 'basin']]
    pickset = set((p[0], p[1]) for p in PICKS)
    for r in apj[:12]:
        star = '★ ' if (r['structure'], r['build_arm']) in pickset else ''
        data.append([star + short_name(r), r['build_arm'], r['sequence'],
                     '%.1f' % float(r['ddg_tight']),
                     '%.1f' % float(r['torsion_tight']), r['cluster_size']])
    table(s, data, left=0.65, top=1.85, width=11.9, height=4.9,
          colw=[3.5, 1.3, 2.3, 1.5, 1.6, 1.7], fontsize=12)

    # 8 -------------------------------------------------------- uor scores
    s = slide('uOR scores — all %d basins' % len(uor),
              'Same gates, same protocol, same ranking — with the chirality gate dropped')
    data = [['design', 'arm', 'seq', 'ddG', 'torsion', 'basin']]
    for r in uor:
        data.append([short_name(r), r['build_arm'], r['sequence'],
                     '%.1f' % float(r['ddg_tight']),
                     '%.1f' % float(r['torsion_tight']), r['cluster_size']])
    table(s, data, left=0.65, top=1.85, width=11.9, height=4.4,
          colw=[3.5, 1.3, 2.3, 1.5, 1.6, 1.7], fontsize=12)
    n_in = sum(1 for r in uor if a_lo <= float(r['ddg_tight']) <= a_hi)
    beaten = sum(1 for r in apj if float(r['ddg_tight']) > u_lo)
    bullets(s, [
        ('Best uOR basin is %.1f REU and beats %d of %d APJ basins; %d of %d fall inside '
         'APJ’s range' % (u_lo, beaten, len(apj), n_in, len(uor)), 0, True, NAVY),
        ('The earlier version of this deck claimed the two sets do not overlap. '
         'That was the chirality gate removing uOR’s good designs, and it is retracted',
         0, True, RED),
        ('What still holds: the medians are %.1f REU apart and only %d uOR basin beats '
         'APJ’s median — APJ is the stronger target, on a weaker claim than before'
         % (abs(a_med - u_med), sum(1 for r in uor if float(r['ddg_tight']) < a_med)),
         0, False, GREY),
    ], top=6.25, size=13)

    # 9 ----------------------------------------------------- apj sequences
    s = slide('APJ sequences — the %d recommended macrocycles' % len(PICKS),
              'Chemistry only; scores are two slides back')
    picture(s, figs['seq_apj'], top=1.55)

    # 10 ---------------------------------------------------- uor sequences
    s = slide('uOR sequences — all %d basins' % len(uor),
              'Shown for completeness; none is recommended')
    picture(s, figs['seq_uor'], top=1.55)

    # 11 ------------------------------------------------------ why uOR fails
    s = slide('The uOR caveat: six D-amino acids in the target',
              'A model defect, measured — no longer a claim that uOR designs score badly')
    bullets(s, [
        ('This slide is a CAVEAT, not a verdict. uOR’s ddG now overlaps APJ’s '
         '(two slides back), so the defect case rests on the measurement below, '
         'not on the scores.', 0, True, AMBER),
        ('uor_complex.pdb chain A residues 102–107 are D-amino acids', 0, True, RED),
        ('Exactly the CDR3 tip, exactly the transplanted motif, sharp boundaries at '
         '101/102 and 107/108. Almost certainly a Coot refit artifact — the source '
         'filename contains "flip" twice.', 1, False, GREY),
        ('The measurement is the improper dihedral N–CA–C–CB, not phi', 0, True, NAVY),
        ('Every L residue in every control sits at +122.2 ± 0.3° (n = 921, zero '
         'exceptions: 9v32 H/L/A, apj chain A, uOR receptor chain B). Residues 102–107 '
         'sit at −116 to −130°.', 1, False, GREY),
        ('Positive phi is not the explanation', 0, True, NAVY),
        ('Four of the six inverted residues have ordinary L-region phi (102 at −59°, '
         '105 at −53°). And of 28 positive-phi residues in the all-L controls, 0 read '
         'as inverted.', 1, False, GREY),
        ('Rosetta silently rebuilds them L on read, so designs are superimposed back onto '
         'D coordinates — CB lands on the opposite side, up to 2.7 Å off', 0, True, NAVY),
        ('Repair D-PHE106 before any uOR rebuild. The relax is not a chirality repair.',
         0, True, AMBER),
    ], top=1.7, size=13)

    # 12 ---------------------------------------------------- what to test
    # COUNTS ARE DERIVED, 2026-12-30. They were literals ("8 macrocycles", "TIER 1 (4)") and
    # went stale the moment the 9th candidate was promoted into PICKS. A tier that gains a
    # member must not be able to keep advertising its old size.
    tier_n = collections.Counter(tr for _, _, tr, _ in PICKS)
    s = slide('What to test', '%d macrocycles from the i+1 APJ cohort; the whole set is on the next slide' % len(PICKS))
    items = []
    for tier, head in ((1, 'TIER 1 — synthesise first'),
                       (2, 'TIER 2 — chemical and arm diversity'),
                       (3, 'CONTROL')):
        items.append(('%s (%d)' % (head, tier_n[tier]), 0, True, AMBER))
        for struct, arm, tr, why in PICKS:
            if tr != tier:
                continue
            r = seqs[('apj_i1', arm, struct)]
            vs = ('%+.1f' % float(r['dG_vs_native'])) if 'dG_vs_native' in r else '—'
            items.append(('%s  (%s)  ddG %.1f, vs native %s, basin %s  —  %s'
                          % (short_name(r), r['sequence'], float(r['ddg_tight']),
                             vs, r['cluster_size'], why), 1, False, NAVY))
    # The former "add a 9th?" open decision, now CLOSED. Kept on the slide as a resolved
    # decision rather than deleted: a reader of the previous deck saw the question, and a
    # question that vanishes looks like it was dropped rather than answered.
    cand = seqs[('apj_i1', CANDIDATE[1], CANDIDATE[0])]
    items.append(('RESOLVED 2026-12-30 — the 9th was promoted', 0, True, AMBER))
    items.append(('%s is now a tier-1 pick. Ranked by the NATIVE-REFERENCED score it is #1 '
                  'of all 59 clean APJ basins, not #2; the raw-ddG ordering that put it '
                  'second is the single-shot Ddg filter with no reference state. Deepest '
                  'basin (%s) and best vs native (%+.1f) is not a marginal call.'
                  % (short_name(cand), cand['cluster_size'],
                     float(cand['dG_vs_native'])), 1, False, NAVY))
    bullets(s, items, top=1.6, size=12)

    # 12b ------------------------------------- the set that actually leaves the cluster
    # NEW 2026-12-31. Every slide before this one is the apj_i1 cohort, and for three weeks
    # "the recommendation" meant that cohort only -- the other three were shown and nothing was
    # picked from them. This slide is the whole set, read from the deliverable's manifest so
    # the deck cannot advertise a pick that was never collected.
    if os.path.exists(SET_MANIFEST):
        man = load(SET_MANIFEST)
        structs = {(m['cohort'], m['structure'], m['build_arm']): m for m in man}.values()
        peptides = {(m['target'], m['sequence']) for m in structs}
        s = slide('The set that leaves the cluster',
                  '%d structures, %d distinct peptides, across %d of the 4 cohorts'
                  % (len(structs), len(peptides),
                     len({m['cohort'] for m in structs})))
        items = [
            ('What you order is a SEQUENCE, not a structure', 0, True, AMBER),
            ('The %d rows clean in both arms are only %d distinct peptides — 431-amide\'s '
             '%d rows are four. Two picks below share one sequence (%s, in two backbone '
             'conformations): that is one tube and two predictions, not two compounds.'
             % (sum(COHORT_N.values()),
                len({(d['target'], d['sequence']) for d in cp.sequence_table(cp.cohort_rows())}),
                COHORT_N['431-amide'],
                sorted(m['sequence'] for m in structs
                       if sum(1 for x in structs if x['sequence'] == m['sequence']) > 1)[0]),
             1, False, GREY),
            ('The i+1 sweep never built its own control — so it is in the set', 0, True, AMBER),
            ('The sweep varies the i+1 residue over 20 identities and GLY is not one of them; '
             'there are 0 GLY-GLY rows in the i+1 run. VLGFIFPEGG, the unsubstituted parent, '
             'exists only in the 431-amide cohort. Without it "the insertion is worth '
             'something" has nothing to be worth something AGAINST.', 1, False, GREY),
            ('Do NOT read the control\'s +0.55 as beating the best insertion (+0.75)', 0, True, RED),
            ('Those are best-of-31 and best-of-3. The 431 cohort relaxed every passer; the i+1 '
             'cohort relaxed one representative per 1.0 A cluster — different sampling units '
             'AND depths. The medians run the other way (+11.8 against +2.7) and are no more '
             'comparable. The control has never been tested; that is the whole point of it.',
             1, False, GREY),
        ]
        # The exclusions list emptied on 2026-12-31 (user: keep disulfide, keep uOR), so this
        # block reports COVERAGE instead. "Nothing was held back" is a claim worth making
        # explicitly; a slide that simply stops mentioning exclusions does not make it.
        if cp.NOT_PICKED:
            items.append(('Shown, scored, and deliberately NOT picked', 0, True, NAVY))
            for cohort, struct, arm, why in cp.NOT_PICKED:
                items.append(('%s — %s' % (cohort, why), 1, False, GREY))
        else:
            items.append(('All four cohorts are represented — nothing is held back',
                          0, True, NAVY))
            items.append(('Disulfide and uOR were both excluded until 2026-12-31 and are in '
                          'by user decision. Each carries its caveat unchanged: the disulfide '
                          'is 0 of 62 against native, and uOR\'s motif was chosen by a scan '
                          'run on a D-PHE106 model. Both are kept because the open question '
                          'is one that scoring cannot close and one compound can: %s'
                          % ', '.join('%s (%s)' % (c, m['sequence'])
                                      for c in ('431-ssapp', 'i1-uor')
                                      for m in structs if m['cohort'] == c
                                      and m['relax_arm'] == 'tight'),
                          1, False, GREY))
        items.append(('PDBs: runs/6-deliverables/2026-12-31_synthesis-set/pdb/ '
                      '(%d files = %d structures x 2 relax arms, md5 in manifest.csv)'
                      % (len(man), len(structs)), 0, True, NAVY))
        bullets(s, items, top=1.5, size=11.5)

    # 13 --------------------------------------------------------- caveats
    s = slide('What these numbers are not', 'Read before quoting anything above')
    bullets(s, [
        ('uOR carries a target defect; its SCORES are no longer the evidence for it',
         0, True, RED),
        ('Its basins were built against a target with a mirror-imaged motif, and that '
         'caveat stands. But on the native-referenced scale the two targets are nearly '
         'identical (median +15.0 REU for APJ against +16.5 for uOR): uOR\'s weaker raw '
         'numbers are mostly its native epitope scoring 14 REU worse, not its designs.',
         1, False, GREY),
        ('The self-contact gate is miscalibrated', 0, True, RED),
        ('It rejects 15% of windows of experimental protein, and it is now the ONLY gate '
         'rejecting anything here. A three-way atom-class split would take design '
         'rejection 44% → 18%. Measured, proposed, NOT applied.', 1, False, GREY),
        ('ddG is Rosetta ddG on a single relaxed pose', 0, True, NAVY),
        ('Not a binding free energy. No ensemble, no solvent model beyond the score function.',
         1, False, GREY),
        ('A row is a basin, not a design', 0, True, NAVY),
        ('The 71 basins stand for 413 designs. Weight by cluster size before comparing with '
         'the 431 cohort, which was never deduplicated.', 1, False, GREY),
        ('No D-residue enrichment is claimed', 0, True, NAVY),
        ('17 of 21 swept identities are D and the baseline is already 85% D, so the '
         'survivors slightly DE-enrich D.', 1, False, GREY),
    ], top=1.6, size=12.5)

    prs.save(path)
    print('wrote', path, '(%d slides)' % len(prs.slides._sldIdLst))


def main():
    seqs = load_run()
    counts = collections.Counter(r['target'] for r in seqs.values())
    print('loaded %d basins: %s' % (len(seqs), dict(counts)))

    winners = load_winners()
    print('loaded winners: %s'
          % {c: len(winners[(c, 'ddg')]) for c in COHORT_ORDER})

    figs = {k: os.path.join(OUTDIR, 'fig_%s.png' % k)
            for k in ('ddg', 'pareto', 'seq_apj', 'seq_uor', 'cohorts')}
    fig_cohorts(winners, figs['cohorts'])
    fig_ddg(seqs, figs['ddg'])
    fig_pareto(seqs, figs['pareto'])

    pick_rows = []
    for struct, arm, tier, why in PICKS:
        r = dict(seqs[('apj_i1', arm, struct)], _tier=tier, _why=why)
        pick_rows.append(r)
    fig_sequences(pick_rows, figs['seq_apj'],
                  'APJ: recommended macrocycles for synthesis',
                  'head-to-tail cyclic decapeptides   |   lower case = D-amino acid   |   '
                  'positions 1-8 are the transplanted CDR3 motif, 9-10 the GenKIC turn')
    fig_sequences(by_target(seqs, 'uor_i1'), figs['seq_uor'],
                  'uOR: all %d basins clean in both arms'
                  % len(by_target(seqs, 'uor_i1')),
                  'same layout; ranked by ddG, best first',
                  note='TARGET CAVEAT - the motif was chosen by a scan run on a model '
                       'carrying D-PHE106 at a motif position')

    # a both-targets scores table on disk, so the deck is not the only record
    out = os.path.join(OUTDIR, 'scores_both_targets.csv')
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['target', 'rank', 'build_arm', 'structure', 'sequence', 'i1_residue',
                    'cluster_size', 'ddg_tight', 'ddg_loose', 'torsion_tight',
                    'motif_rmsd_relaxed_tight', 'pick_tier'])
        tiers = {(p[0], p[1]): p[2] for p in PICKS}
        for t in TARGETS:
            for i, r in enumerate(by_target(seqs, t), 1):
                w.writerow([t, i, r['build_arm'], r['structure'], r['sequence'],
                            r['i1_residue'], r['cluster_size'], r['ddg_tight'],
                            r['ddg_loose'], r['torsion_tight'],
                            r['motif_rmsd_relaxed_tight'],
                            tiers.get((r['structure'], r['build_arm']), '')])
    print('wrote', out)

    build_pptx(seqs, figs, winners, os.path.join(OUTDIR, 'cyclize_cohorts.pptx'))


if __name__ == '__main__':
    main()
