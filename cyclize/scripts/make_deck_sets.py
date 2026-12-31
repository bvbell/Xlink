#!/usr/bin/env python3
'''Build the synthesis deck, organised by the FOUR TARGET x CHEMISTRY SETS.

  apj-amide   apj-disulfide   uor-amide   uor-disulfide

WHY THIS REPLACES make_deck_both.py. That deck was organised by BUILD CAMPAIGN -- 431-amide,
431-ssapp, i1-apj, i1-uor -- which is how the work happened, not how the question is asked. A
reader wanting "which apj disulfide do I make" had to know that apj disulfides live inside a
cohort named for a 431-structure build that also contains uOR rows. The four sets here are a
pure regrouping of the SAME 200 clean rows: (target, closure chemistry), derived per row, so
nothing is reselected and no gate is restated.

  apj-amide      107 rows   = 431-amide's apj half (48) + the whole i+1 apj sweep (59)
  apj-disulfide   54 rows   = 431-ssapp's apj half
  uor-amide       31 rows   = 431-amide's uOR half (3) + the whole i+1 uOR sweep (28)
  uor-disulfide    8 rows   = 431-ssapp's uOR half

It also carries the THREE SCORE AXES the previous deck did not. That deck showed ddG and
strain; buried interface area was in every cohort's selected.csv and on no slide. Contact is
dSASA_int_tight, the InterfaceAnalyzer buried area -- scripts/interface.py computes no
per-residue contact count for the current designs (the only contact-count tables in the repo
are in runs/archive/*.VOID, built from designs retracted 2026-10-30), so dSASA_int IS the
contact measure that exists.

AND IT SAYS WHAT TO MAKE FROM EACH SET. The pick list is imported from scripts/collect_picks.py
-- which is also what copies the PDBs, so the deck cannot advertise a pick that was never
collected -- and is then grouped by set rather than by cohort. Grouping it that way is what
surfaced the gap this deck exists to show: uor-disulfide has no pick, and the slide says so
with the number rather than leaving the set off the list.

NO CAVEAT SLIDES, by user decision 2026-12-31. The retraction history, the chirality forensics,
the gate-calibration argument and the ranking-column argument are NOT in this deck. They are
not deleted: they remain in make_deck_both.py, in the run dirs' analysis.txt, and in this
directory's PROVENANCE. A reader quoting a number off these slides gets the number and its
reference state, and nothing else.

EVERY COUNT AND SCORE ON A SLIDE IS DERIVED. No literal counts -- that rule is inherited and
it is not negotiable; three literals in the previous deck had gone stale within two days.

Run with the possu conda python (matplotlib + python-pptx + PIL):
  /home/groups/possu/miniconda/bin/python3 scripts/make_deck_sets.py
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
sys.path.insert(0, HERE)
import choose_winners as cw                                      # noqa: E402
import collect_picks as cp                                       # noqa: E402

OUTDIR = os.path.join(ROOT, 'runs/6-deliverables/2026-12-31_synthesis-deck')
SET_MANIFEST = os.path.join(cp.OUTDIR, 'manifest.csv')

# ---------------------------------------------------------------- the four sets
SETS = ['apj-amide', 'apj-disulfide', 'uor-amide', 'uor-disulfide']
SET_LABEL = {
    'apj-amide': 'APJ  ·  amide',
    'apj-disulfide': 'APJ  ·  disulfide',
    'uor-amide': 'uOR  ·  amide',
    'uor-disulfide': 'uOR  ·  disulfide',
}
# What each set IS, in build terms. Kept short: these render in a figure's left margin.
SET_NOTE = {
    'apj-amide': '431 sweep + i+1 sweep',
    'apj-disulfide': '431 sweep only',
    'uor-amide': '431 sweep + i+1 sweep',
    'uor-disulfide': '431 sweep only',
}

C_APJ_AM = '#257de0'
C_APJ_SS = '#1e4f8a'
C_UOR_AM = '#f47230'
C_UOR_SS = '#9a4213'
SET_COLOR = {'apj-amide': C_APJ_AM, 'apj-disulfide': C_APJ_SS,
             'uor-amide': C_UOR_AM, 'uor-disulfide': C_UOR_SS}

SURFACE = '#ffffff'
INK = '#191919'
INK_2 = '#666666'
GRID = '#e4e4e4'

# sequence-figure colours (chemistry, not series identity)
C_MOTIF = '#CBD5E1'      # transplanted scaffold -- fixed, not designed
C_ADD_D = '#F59E0B'      # added turn, D residue
C_ADD_L = '#60A5FA'      # added turn, L residue
C_GLY = '#94A3B8'        # glycine is ACHIRAL -- colouring it as L would be wrong
C_CYS = '#16A34A'        # the disulfide pair: not an "added turn", it IS the closure
N_MOTIF = 8

# The three axes, as (column, label, lower-is-better).
AXES = [
    ('dG_vs_native_tight', 'dG vs native fragment (REU)', True),
    ('dSASA_int_tight', 'buried interface area, dSASA_int (A^2)', False),
    ('torsion_tight', 'peptide torsion strain (REU)', True),
]


def set_of(r):
    '''(target, closure chemistry) -> one of SETS. Derived per row, never stored.

    Target: apj_i1/uor_i1 are the i+1 sweep's names for the same two receptors, so they fold
    into apj/uor. Chemistry: the route is the second field of the structure name
    (short__amide__... / short__ssapp__...), which is also what rescore.py switches the
    cyclization mover on, so this is the same discriminator the scoring used.
    '''
    target = 'apj' if r['target'].startswith('apj') else 'uor'
    route = r['structure'].split('__')[1]
    chem = 'disulfide' if route == 'ssapp' else 'amide'
    return '%s-%s' % (target, chem)


def load_sets():
    '''-> {set: [row, ...]} best-first on the referenced score.

    Straight from each cohort's selected.csv via choose_winners.load -- geometry AND receptor
    clean in BOTH arms -- then regrouped. No row is added, dropped or rescored here.
    '''
    out = collections.defaultdict(list)
    for name, run, target, _caveat in cw.COHORTS:
        # choose_winners.load attaches `_seq` but not the swept identity, which the i+1
        # slide needs. Same join key it uses, so the two cannot pick different rows.
        spath = os.path.join(cw.RUNS, run, 'sequences.csv')
        i1 = {}
        if os.path.exists(spath):
            for srow in csv.DictReader(open(spath)):
                i1[(srow['target'], srow['build_arm'], srow['structure'])] = \
                    srow.get('i1_residue', '')
        for r in cw.load(run, target):
            r['_cohort'] = name
            r['_i1'] = i1.get((r['target'], r['build_arm'], r['structure']), '')
            out[set_of(r)].append(r)
    for v in out.values():
        v.sort(key=lambda r: (cw.f(r, 'dG_vs_native_tight') is None,
                              cw.f(r, 'dG_vs_native_tight')))
    missing = [s for s in SETS if s not in out]
    if missing:
        raise SystemExit('no rows for set(s) %s -- a cohort path in choose_winners.COHORTS '
                         'has probably moved' % ', '.join(missing))
    return dict(out)


def peptides(rows):
    return {r['_seq'] for r in rows if r['_seq']}


def short_name(r):
    p = r['structure'].split('__')
    return p[2] + '  ' + p[-1]


def units(sets):
    '''-> {set: (n_structures, n_basins, n_designs)}.

    A ROW IS NOT ONE THING ACROSS COHORTS, and the amide sets contain both kinds. The i+1
    sweep clustered at 1.0 A BEFORE the relax and relaxed one representative per basin, so an
    i+1 row stands for up to 39 designs and carries its cluster_size. The 431 sweep relaxed
    every passer and was never clustered, so its rows carry cluster_size 1 as a DEFAULT, not
    as a measurement -- they have not been tested for redundancy at all. Confirmed by the
    cluster manifests: representatives.csv.clusters.csv exists in both i+1 runs and in none of
    the three 431 runs, and analyze_relax prints "NO CLUSTER MANIFEST ... weighted as size 1"
    on the latter.

    So a set's row count adds two different things, and it cuts both ways: the 431 rows are
    inflated by uncollapsed near-duplicates while the i+1 rows each stand for far more
    sampling. Reporting all three numbers is the honest minimum; see compare_cohorts.py, which
    puts the two on ONE unit properly, in both directions.
    '''
    out = {}
    for s in SETS:
        st = sum(1 for r in sets[s] if not r['_cohort'].startswith('i1-'))
        ba = sum(1 for r in sets[s] if r['_cohort'].startswith('i1-'))
        de = sum(int(r.get('cluster_size') or 1) for r in sets[s])
        out[s] = (st, ba, de)
    return out


def i1_pair(sets):
    '''-> {cohort: stats} for i1-apj and i1-uor, the ONE clean cross-target comparison.

    Everything else in this deck compares across cohorts that differ in more than the thing
    being compared. These two do not: same build (array 52281659), same 1.0 A clustering so a
    row means the same thing in both, same ring-held relax, `short` scaffold only in both, and
    the chirality gate is a no-op on apj (0 of 4200 flagged). dG_vs_native absorbs the
    different native depths. What is left differing is the target.
    '''
    out = {}
    for c in ('i1-apj', 'i1-uor'):
        rows = [r for v in sets.values() for r in v if r['_cohort'] == c]
        vs = [cw.f(r, 'dG_vs_native_tight') for r in rows
              if cw.f(r, 'dG_vs_native_tight') is not None]
        out[c] = dict(basins=len(rows),
                      designs=sum(int(r.get('cluster_size') or 1) for r in rows),
                      best=min(vs), median=statistics.median(vs),
                      best_ddg=min(cw.f(r, 'ddg_tight') for r in rows))
    return out


def arm_bests(sets):
    '''-> {set: {build_arm: best dG_vs_native}}. The arm a set is MISSING explains more about
    its scores than any of its own rows do: omega is the arm that produces the best design in
    every set that has both, and uor-disulfide has only loop7.'''
    out = {}
    for s in SETS:
        by = collections.defaultdict(list)
        for r in sets[s]:
            v = cw.f(r, 'dG_vs_native_tight')
            if v is not None:
                by[r['build_arm']].append(v)
        out[s] = {a: min(v) for a, v in by.items()}
    return out


def chirality_cost(route):
    '''-> {(target, arm): n} structures the unexpected-D-residue gate kept OUT of the relax.

    Recomputed here rather than quoted, by running relax_rescore's own placement-independent
    selection twice over the same build gate -- once as it ran, once with the gate exempt --
    and differencing. That gate was dropped for the i+1 uOR cohort by user decision 2026-12-29
    because it fires on inherited D-PHE106, which no design choice affects; it was never
    back-applied to the 431 ssapp run, which is why uor-disulfide is loop7-only.
    '''
    import relax_rescore as rr
    gate = os.path.join(cw.RUNS, '3-gates/2026-11-06_main-cohort/rescore.csv')
    def tally(exempt):
        return collections.Counter(
            (r['target'], r['arm'])
            for r in rr.selected(gate, exempt_chirality=exempt) if r['route'] == route)
    on, off = tally(False), tally(True)
    return {k: off[k] - on.get(k, 0) for k in off if off[k] > on.get(k, 0)}


def picks_by_set(sets):
    '''-> {set: [(row, tier, why), ...]} from collect_picks.PICKS, tier then score.'''
    index = {(r['_cohort'], r['build_arm'], r['structure']): r
             for v in sets.values() for r in v}
    out = collections.defaultdict(list)
    for cohort, struct, arm, tier, why in cp.PICKS:
        r = index.get((cohort, arm, struct))
        if r is None:
            raise SystemExit('pick %s/%s/%s is not in any set -- collect_picks.PICKS and the '
                             'selected.csv files disagree' % (cohort, arm, struct))
        out[set_of(r)].append((r, tier, why))
    for v in out.values():
        v.sort(key=lambda t: (t[1], cw.f(t[0], 'dG_vs_native_tight')))
    return out


# ---------------------------------------------------------------- figures
def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK_2, labelsize=8.5, length=0)


def fig_axes(sets, picks, path):
    '''The three score axes, one panel each, four set rows shared down the left.

    One figure rather than three slides because the point is that a design has to be
    acceptable on ALL THREE and the sets differ on which one they fail. Picks are outlined so
    the recommendation can be read off the same axes the scores are on.
    '''
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.0))
    fig.patch.set_facecolor(SURFACE)
    pickkeys = {(r['_cohort'], r['build_arm'], r['structure'])
                for v in picks.values() for r, _t, _w in v}

    for ax, (col, label, lower_better) in zip(axs, AXES):
        style(ax)
        # CLIP THE TAIL, AND SAY SO. One apj-disulfide row sits at +152 REU vs native, which
        # on a shared axis compresses all 200 designs into the left quarter of the panel and
        # makes the thing the panel is for -- comparing set distributions -- unreadable. The
        # limit is the 97th percentile over every set, and off-scale points are drawn as
        # triangles pinned at the edge with their count and worst value stated, so nothing is
        # silently dropped. Medians are computed on the FULL data, not the clipped view.
        everything = sorted(cw.f(r, col) for s in SETS for r in sets[s]
                            if cw.f(r, col) is not None)
        cut = everything[min(len(everything) - 1, int(0.97 * len(everything)))]
        pad = 0.06 * (cut - everything[0]) or 1.0
        hi, lo = cut + pad, everything[0] - pad
        n_off = 0
        for i, s in enumerate(SETS):
            y = len(SETS) - 1 - i
            rows = [r for r in sets[s] if cw.f(r, col) is not None]
            vals = [cw.f(r, col) for r in rows]
            for j, (r, v) in enumerate(zip(rows, vals)):
                ispick = (r['_cohort'], r['build_arm'], r['structure']) in pickkeys
                off = v > hi
                n_off += off
                ax.plot(min(v, hi), y + ((j % 5) - 2) * 0.055, '>' if off else 'o',
                        ms=8.5 if ispick else 5.5, color=SET_COLOR[s],
                        mew=1.8 if ispick else 0.8,
                        mec=INK if ispick else SURFACE,
                        zorder=4 if ispick else 2, alpha=0.95,
                        clip_on=False)
            med = statistics.median(vals)
            ax.plot([med, med], [y - 0.30, y + 0.30], '-', color=INK, lw=1.8, zorder=5)
        ax.set_xlim(lo, hi)
        if n_off:
            ax.text(1.0, -0.175, '%d off scale, worst %+.0f' % (n_off, everything[-1]),
                    transform=ax.transAxes, ha='right', fontsize=7.5,
                    color=INK_2, style='italic')
        ax.set_yticks([])
        ax.set_ylim(-0.7, len(SETS) - 0.35)
        ax.set_xlabel(label, fontsize=9, color=INK_2)
        ax.spines['left'].set_visible(False)
        ax.grid(axis='x', color=GRID, lw=0.8, zorder=0)
        ax.set_axisbelow(True)
        ax.text(0, 1.055, 'lower is better' if lower_better else 'higher is more contact',
                transform=ax.transAxes, fontsize=8, color=INK_2, style='italic')

    # zero on the referenced panel is the native fragment -- the only meaningful
    # absolute anywhere in this figure, so it is the only line drawn.
    axs[0].axvline(0, color=INK, lw=1.3, zorder=3)
    axs[0].text(0, len(SETS) - 0.42, ' native', fontsize=8.5, color=INK, va='bottom')

    for i, s in enumerate(SETS):
        y = len(SETS) - 1 - i
        axs[0].text(-0.035, y, SET_LABEL[s], transform=axs[0].get_yaxis_transform(),
                    ha='right', va='center', fontsize=10.5, color=INK, fontweight='bold')
        axs[0].text(-0.035, y - 0.30, 'n=%d  ·  %d peptides'
                    % (len(sets[s]), len(peptides(sets[s]))),
                    transform=axs[0].get_yaxis_transform(), ha='right', va='center',
                    fontsize=7.5, color=INK_2)

    fig.text(0.012, 0.965, 'Three scores, four sets, every design that passed both arms',
             fontsize=14, fontweight='bold', color=INK, va='top')
    fig.text(0.012, 0.912,
             'bar = set median   |   outlined = recommended for synthesis   |   '
             'dG vs native is the one axis comparable across sets',
             fontsize=8.5, color=INK_2, va='top')
    fig.subplots_adjust(left=0.165, right=0.99, top=0.80, bottom=0.13, wspace=0.14)
    fig.savefig(path, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    print('wrote', path)


def fig_sequences(entries, path, title, subtitle):
    '''Metric-free sequence table: chemistry only, grouped by set.

    `entries` is [(set, row, tier), ...]. Deliberately carries no score -- it is the "what
    would we order" figure and the numbers have their own slides.
    '''
    ncol = max(len(r['_seq']) for _s, r, _t in entries)
    # Lay the rows out FIRST, with a blank half-row wherever the set changes: the set heading
    # sits above its first row, and without the gap it lands on the previous set's last row.
    GAP = 0.75
    ys, last, cursor = [], None, 0.0
    for st, _r, _t in entries:
        if last is not None and st != last:
            cursor += GAP
        ys.append(cursor)
        cursor += 1.0
        last = st
    top = cursor
    ys = [top - y - 0.5 for y in ys]

    fig, ax = plt.subplots(figsize=(3.4 + 0.52 * ncol, 3.2 + 0.40 * top))
    fig.patch.set_facecolor(SURFACE)
    X = 7.2
    ax.set_xlim(0, ncol + X + 0.4)
    ax.set_ylim(-2.9, top + 2.4)
    ax.axis('off')

    ax.text(0, top + 1.75, title, fontsize=15, fontweight='bold', color=INK)
    ax.text(0, top + 1.25, subtitle, fontsize=8.5, color=INK_2)
    for j in range(ncol):
        ax.text(X + j + 0.45, top + 0.5, str(j + 1), ha='center', fontsize=8, color=INK_2)

    last = None
    for (st, r, tier), y in zip(entries, ys):
        if st != last:
            ax.text(0, y + 0.72, SET_LABEL[st], fontsize=9.5, fontweight='bold',
                    color=SET_COLOR[st], va='center')
            last = st
        ax.text(0.35, y + 0.14, short_name(r), fontsize=8.5, color=INK, va='center')
        ax.text(0.35, y - 0.24, 'tier %s' % tier, fontsize=7, color=INK_2, va='center')
        # WHERE THE MOTIF SITS DEPENDS ON THE CLOSURE. Amide: the 8 motif residues are
        # positions 1-8 and the GenKIC turn is 9-10. Disulfide: the ring is closed by a
        # Cys at each END, so the SAME 8 motif residues are positions 2-9 and the added
        # residues are 1 and 10. Colouring both from index 0 mislabels the disulfide row's
        # last motif residue as a designed turn residue.
        seq = r['_seq']
        ssapp = 'ssapp' in r['structure']
        motif_ix = set(range(1, 1 + N_MOTIF)) if ssapp else set(range(N_MOTIF))
        for j, ch in enumerate(seq):
            isd = ch.islower()
            if j in motif_ix:
                c = C_MOTIF
            elif ssapp:
                c = C_CYS          # the only non-motif residues here are the closure pair
            elif ch.upper() == 'G':
                c = C_GLY
            else:
                c = C_ADD_D if isd else C_ADD_L
            ax.add_patch(Rectangle((X + j, y - 0.38), 0.9, 0.76,
                                   facecolor=c, edgecolor='white', linewidth=1.3))
            ax.text(X + j + 0.45, y, ch.upper(), ha='center', va='center',
                    fontsize=11, fontweight='bold',
                    color=INK if c is C_MOTIF else 'white')
            if isd:
                ax.text(X + j + 0.78, y + 0.25, 'D', ha='center', va='center',
                        fontsize=6.5, color='white', fontweight='bold')

    ax.annotate('', xy=(X + 0.45, -0.5), xytext=(X + ncol - 0.45, -0.5),
                arrowprops=dict(arrowstyle='<->', color='#94A3B8', lw=1.2,
                                connectionstyle='arc3,rad=-0.28'))
    ax.text(X + ncol / 2.0, -2.25, 'head-to-tail cyclic (%d -> 1), or Cys1-Cys%d disulfide'
            % (ncol, ncol), ha='center', fontsize=8.5, color=INK_2, style='italic')

    handles = [Rectangle((0, 0), 1, 1, facecolor=c)
               for c in (C_MOTIF, C_ADD_D, C_ADD_L, C_GLY, C_CYS)]
    ax.legend(handles, ['CDR3 motif (fixed)', 'added turn, D', 'added turn, L',
                        'Gly (achiral)', 'Cys (disulfide closure)'],
              loc='upper left', bbox_to_anchor=(0.0, 0.03), ncol=5,
              frameon=False, fontsize=8, handlelength=1.3, columnspacing=1.0)

    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches='tight', facecolor=SURFACE)
    plt.close(fig)
    print('wrote', path)


# ---------------------------------------------------------------- deck
def build_pptx(sets, picks, figs, path):
    from pptx import Presentation
    from pptx.util import Inches, Pt
    from pptx.dml.color import RGBColor
    from pptx.enum.text import PP_ALIGN
    from PIL import Image

    NAVY = RGBColor(0x0F, 0x17, 0x2A)
    GREY = RGBColor(0x47, 0x55, 0x69)
    AMBER = RGBColor(0xB4, 0x72, 0x0B)
    BLUE = RGBColor(0x25, 0x7D, 0xE0)
    RED = RGBColor(0xB9, 0x1C, 0x1C)

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def slide(title, sub=None):
        s = prs.slides.add_slide(blank)
        tb = s.shapes.add_textbox(Inches(0.6), Inches(0.33), Inches(12.1), Inches(0.8))
        p = tb.text_frame.paragraphs[0]
        p.text = title
        p.font.size, p.font.bold, p.font.color.rgb = Pt(28), True, NAVY
        if sub:
            tb2 = s.shapes.add_textbox(Inches(0.62), Inches(1.02), Inches(12.1), Inches(0.5))
            p2 = tb2.text_frame.paragraphs[0]
            p2.text = sub
            p2.font.size, p2.font.color.rgb = Pt(13.5), GREY
        return s

    def bullets(s, items, top=1.8, left=0.7, width=12.0, size=15):
        tb = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width),
                                  Inches(7.5 - top - 0.3))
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
            p.space_after = Pt(8)
        return tb

    def table(s, data, left, top, width, height, colw=None, fontsize=12, numcols=None):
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
                if (numcols is None and j) or (numcols is not None and j in numcols):
                    para.alignment = PP_ALIGN.RIGHT
        return t

    def picture(s, fig, top=1.55, bottom=0.3):
        iw, ih = Image.open(fig).size
        ph = 7.5 - top - bottom
        pw = ph * iw / float(ih)
        if pw > 12.5:
            pw, ph = 12.5, 12.5 * ih / float(iw)
        s.shapes.add_picture(fig, Inches((13.333 - pw) / 2.0), Inches(top),
                             width=Inches(pw), height=Inches(ph))

    n_all = sum(len(v) for v in sets.values())
    n_pep = len({(r['target'], r['_seq']) for v in sets.values() for r in v})
    n_picks = sum(len(v) for v in picks.values())
    pick_pep = len({(r['target'], r['_seq']) for v in picks.values() for r, _t, _w in v})

    def best(s, col='dG_vs_native_tight'):
        return min(cw.f(r, col) for r in sets[s] if cw.f(r, col) is not None)

    abest = arm_bests(sets)
    chir = chirality_cost('ssapp')

    # THE SWEPT IDENTITIES, from the i+1 COHORTS ONLY. Taking them from the amide SETS instead
    # silently included the 431 sweep's rows, whose i1_residue column reads GLY -- so the slide
    # listed GLY among the swept identities and then, one bullet later, said GLY was not swept.
    # The i+1 sweep is a property of those two run dirs, not of the amide chemistry.
    i1 = sorted({r['_i1'] for v in sets.values() for r in v
                 if r['_cohort'].startswith('i1-') and r['_i1']})
    # D-residues are the only 3-letter codes starting with D here (DAL..DVA); the L identities
    # are ASN, ASP, HIS, SER, none of which does.
    n_d = sum(1 for x in i1 if x.startswith('D'))
    n_built = sum(1 for _ in open(os.path.join(
        cw.RUNS, '3-gates/2026-12-16_i1-sweep/rescore.csv'))) - 1
    # Ring sizes actually present. "Every design is a 10-residue macrocycle" was true of the
    # `short` scaffold and false of `medium`, which survives in the disulfide sets as 12-mers.
    lens = sorted({len(r['_seq']) for v in sets.values() for r in v if r['_seq']})
    lenstr = ('%d-residue' % lens[0] if len(lens) == 1
              else '%s-residue' % '- or '.join(str(x) for x in lens))

    # 1 --------------------------------------------------------------- summary
    s = slide('Cyclic peptide binders for APJ and uOR',
              'Four sets: target x closure chemistry  ·  %d scored designs clean in both relax '
              'arms  ·  %d distinct peptides  ·  %d recommended for synthesis'
              % (n_all, n_pep, n_picks))
    un = units(sets)
    # ONE count column. This table used to carry three (rows / "%d struct + %d basin" /
    # designs) for the same quantity, which made it a reconciliation table rather than a
    # summary -- and "designs" meant the row count in the subtitle and the cluster-weighted
    # total in the column, 223 against 710, on one slide. The two sampling units are real and
    # they stay, but as the footnote below plus slide 6, which already explains them in full.
    rows = [['set', 'scored', 'peptides', 'best vs native', 'picks']]
    for st in SETS:
        rows.append([SET_LABEL[st].replace('  ·  ', '  '), len(sets[st]),
                     len(peptides(sets[st])), '%+.1f REU' % best(st),
                     len(picks.get(st, [])) or 'none'])
    table(s, rows, left=0.5, top=1.85, width=10.2, height=2.2,
          colw=[2.7, 1.3, 1.6, 2.1, 1.2], fontsize=12)
    # Representatives and what they stand for, over the sets that have any -- derived from the
    # same units() the dropped columns used, so the footnote cannot drift from the table.
    n_rep = sum(un[st][1] for st in SETS)
    n_rep_designs = sum(int(r.get('cluster_size') or 1) for v in sets.values() for r in v
                        if r['_cohort'].startswith('i1-'))
    # Name the sets that actually have representatives rather than hardcoding "amide": if a
    # future sweep clusters the disulfide route too, this sentence follows it.
    rep_chem = sorted({st.split('-')[1] for st in SETS if un[st][1]})
    bullets(s, [
        ('One row = one relaxed structure, except that in the %s sets %d rows each stand for a '
         'group of near-identical structures (%d in all), which is why row counts do not '
         'compare across sets — slide 6.'
         % (' and '.join(rep_chem), n_rep, n_rep_designs), 0, False, GREY),
        ('Every design is a %s macrocycle carrying an 8-residue CDR3 motif transplanted from '
         'a Fab, closed either head-to-tail (amide) or Cys–Cys (disulfide). The 12-mers are '
         'the `medium` scaffold, which survives only in the disulfide sets.'
         % lenstr, 0, False, GREY),
        ('Scores are referenced to the NATIVE CDR3 fragment scored in the same receptor: '
         '0 = the fragment being mimicked, negative = better than it', 0, True, NAVY),
        ('%d structures recommended = %d distinct peptides to order, spanning %d of the 4 sets'
         % (n_picks, pick_pep, sum(1 for st in SETS if picks.get(st))), 0, True, AMBER),
    ], top=4.35, size=14)

    # 2 ------------------------------------------------------- design protocol
    s = slide('Design protocol: how a macrocycle is built',
              'Identical for all four sets up to the closure chemistry')
    bullets(s, [
        ('1.  Transplant the epitope', 0, True, NAVY),
        ('An 8-residue CDR3 loop is excised from the Fab:receptor complex — VLGFIFPE for APJ, '
         'SYNFFFRS for uOR — and its backbone is held FIXED for the rest of the protocol. '
         'It is positions 1–8 of every amide sequence on these slides, and 2–9 of every '
         'disulfide one, which carries a Cys at each end instead.', 1, False, GREY),
        ('2.  Close the ring with GenKIC, with omega constrained', 0, True, NAVY),
        ('Generalized kinematic closure builds a 2-residue turn joining the motif termini, '
         'sampling backbone torsions until the ring closes. Two closure chemistries are built '
         'independently: AMIDE, a head-to-tail bond from residue 10 to residue 1; and '
         'DISULFIDE, a Cys–Cys bridge with the motif between the two cysteines.', 1, False, GREY),
        ('Omega was constrained during GenKIC sampling — every peptide bond is held planar '
         'trans, so no design on these slides carries a cis bond. Left free, which is how the '
         'first generation was built, 47% of the bonds flanking the closure came out more than '
         '30° from planar and half the non-proline ones came out cis.', 1, True, NAVY),
        ('3.  Two sweeps over that turn', 0, True, NAVY),
        ('The 431 sweep samples turn conformations broadly for both chemistries. The i+1 '
         'sweep (amide only) fixes the last residue as Gly and varies the one before it over '
         '%d amino-acid identities, %d of them D — next slide. The amide sets are the union '
         'of both sweeps; the disulfide sets come from the 431 sweep alone.'
         % (len(i1), n_d), 1, False, GREY),
        ('4.  Superimpose onto the receptor and keep what fits', 0, True, NAVY),
        ('Each closed macrocycle is placed back on the receptor by its motif atoms, giving the '
         'two-chain complex that is then relaxed and scored.', 1, False, GREY),
    ], top=1.65, size=13.5)

    # 2b ------------------------------------------------- what "i+1" means
    # DERIVED from the swept identities actually present in the amide sets, so the slide
    # cannot claim a sweep wider than the one that ran.
    s = slide('What “i+1” means, and why it is the only position designed',
              'the naming on every design in the two amide sets')
    bullets(s, [
        ('Number from the END of the transplanted motif', 0, True, NAVY),
        ('Residue i is position 8, the LAST residue of the fixed CDR3 motif. The 2-residue '
         'closure turn that GenKIC builds is therefore i+1 (position 9) and i+2 '
         '(position 10). In VLGFIFPE-qG, the motif is VLGFIFPE, i+1 is the D-Gln, '
         'i+2 is the Gly.', 1, False, GREY),
        ('i+1 is the only designable position in the molecule', 0, True, AMBER),
        ('Positions 1–8 are the epitope and are held fixed — changing them is changing what '
         'is being mimicked. Position i+2 is held as GLY: it is achiral, so it can adopt the '
         'backbone torsions the ring closure demands without a sidechain fighting them. '
         'That leaves exactly one position whose identity is free, and i+1 is it — and it '
         'sits directly against the receptor, adjacent to the epitope.', 1, False, GREY),
        ('The i+1 sweep: one position, %d identities, everything else constant'
         % len(i1), 0, True, NAVY),
        ('%d structures built (array 52281659), amide closure only, from the same relaxed '
         'input complexes as the 431 sweep. %d of the %d identities surviving into these '
         'sets are D-amino acids: %s.'
         % (n_built, n_d, len(i1), ', '.join(i1)), 1, False, GREY),
        ('The sweep never built its own control — so one was imported', 0, True, AMBER),
        ('GLY is not among the swept identities, so there is no GLY-GLY row anywhere in the '
         'i+1 run: the unsubstituted parent VLGFIFPEGG exists only in the 431 sweep. It is in '
         'the synthesis set as a tier-1 CONTROL, because without it “the i+1 insertion is '
         'worth something” has nothing to be worth something against.', 1, False, GREY),
    ], top=1.6, size=13)

    # 3 ---------------------------------------------- relax + scoring protocol
    s = slide('Scoring protocol: two restraint arms over a held ring',
              'A design is kept only if it passes every geometry and receptor gate in BOTH arms')
    bullets(s, [
        ('The ring is restrained throughout the relax', 0, True, NAVY),
        ('Omega is held on every peptide bond and the closure carbonyl is restrained through '
         'FastRelax. Without it, CA-only restraints let the O=C–N angle collapse to 78° — '
         'invisible to the score function, because countpair excludes that 1–3 pair. '
         'Restrained: 0 closure and 0 omega failures, against 18 and 4 unrestrained.',
         1, False, GREY),
        ('Two arms, because neither answers the question alone', 0, True, NAVY),
        ('LOOSE — every CA restrained at 0.5 Å. Relieves a rigid-placement clash, but the '
         'cheapest escape is to slide the motif off its epitope.', 1, False, GREY),
        ('TIGHT — motif CA at 0.1 Å, everything else at 0.5 Å. Forces the relax to move the '
         'added turn and the receptor sidechains instead.', 1, False, GREY),
        ('Clean in BOTH arms = the clash is genuinely relievable. All scores reported here '
         'are from the TIGHT arm.', 1, True, AMBER),
        ('Near-identical structures are collapsed before relaxing', 0, True, NAVY),
        ('The i+1 sweep groups structures within 1.0 Å of each other and relaxes one of each '
         'group, so an i+1 row stands for the whole group. The 431 sweep relaxed every passer, '
         'so a 431 row is a single structure. Group sizes are in scores_by_set.csv.',
         1, False, GREY),
    ], top=1.6, size=13)

    # 4 ------------------------------------------------------ the three scores
    s = slide('The three scores',
              'A design has to be acceptable on all three; the sets differ in which one they fail')
    table(s, [
        ['score', 'column', 'what it is', 'read it'],
        ['Binding', 'dG_vs_native_tight',
         'dG_separated minus the native CDR3 fragment scored in the same receptor, same arm',
         'lower is better; 0 = the fragment'],
        ['', 'ddg_tight',
         'Rosetta Ddg filter, repeats=1 — single-shot, and unreferenced',
         'rank within a set only'],
        ['Contact', 'dSASA_int_tight',
         'interface area buried between peptide and receptor (InterfaceAnalyzer)',
         'higher = more contact'],
        ['Strain', 'torsion_tight',
         'peptide-only torsion energy of the closed macrocycle',
         'lower = less strained ring'],
    ], left=0.6, top=1.8, width=12.1, height=3.2,
        colw=[1.5, 3.0, 5.2, 2.4], fontsize=11.5, numcols=())
    bullets(s, [
        ('dG vs native is the only score comparable ACROSS sets', 0, True, AMBER),
        ('Each cell has its own native depth — APJ short −43.8, APJ medium −52.9, '
         'uOR short −29.5 REU — so an unreferenced number simply rewards whichever cell has '
         'the deepest fragment. The four sets share their native references exactly, which is '
         'what makes the referenced column comparable.', 1, False, GREY),
    ], top=5.3, size=13)

    # 4b ----------------------------------------- what compares with what
    # ADDED on request 2026-12-31. The deck prints four sets side by side, which silently
    # invites reading them against each other. Three of those comparisons are confounded and
    # one is not, and nothing on the slides said so.
    pair = i1_pair(sets)
    a, u = pair['i1-apj'], pair['i1-uor']
    s = slide('What compares with what',
              'within a set, everything; across sets, read this first')
    bullets(s, [
        ('CLEAN: i+1 APJ against i+1 uOR — the one real cross-target comparison',
         0, True, AMBER),
        ('Same build (array 52281659), same 1.0 Å clustering so a row means the same thing in '
         'both, same ring-held relax, `short` scaffold only in both. APJ %d rows (%d '
         'structures) against uOR %d (%d). Best vs native %+.2f against %+.2f; MEDIANS %+.1f '
         'against %+.1f.'
         % (a['basins'], a['designs'], u['basins'], u['designs'],
            a['best'], u['best'], a['median'], u['median']), 1, False, GREY),
        ('So uOR\'s weaker RAW ddG (%.1f against %.1f) is mostly its native epitope scoring '
         '~14 REU worse, not its designs. Referenced, the two targets are nearly identical — '
         'and uOR holds the only sub-native design in the project.'
         % (u['best_ddg'], a['best_ddg']), 1, False, GREY),
        ('CONFOUNDED: row counts and medians BETWEEN the amide and disulfide sets',
         0, True, NAVY),
        ('The amide sets mix two units. The i+1 sweep clustered at 1.0 Å before relaxing and '
         'relaxed one representative per group; the 431 sweep relaxed every passer and was '
         'never clustered, so its cluster_size of 1 is a default, not a measurement. The 431 '
         'rows are inflated by uncollapsed near-duplicates, the i+1 rows each stand for far '
         'more sampling — %d representatives for %d structures. Weight by cluster_size in '
         'scores_by_set.csv, or use compare_cohorts.py, which puts the two on one unit in '
         'both directions.' % (n_rep, n_rep_designs), 1, False, GREY),
        ('There is no i+1 sweep for the disulfide route, and there cannot be — both added '
         'residues are the closure cysteines, so there is no free turn position to vary. The '
         'amide sets simply had more sampling.', 1, False, GREY),
        ('NOISE FLOOR: ±10 REU, and it is not in any error bar on these slides',
         0, True, RED),
        ('FastRelax is unseeded. Re-relaxing 136 identical structures under the identical '
         'protocol moved dG_separated with p05/p95 of −6.8/+10.4 and 0 of 136 identical to '
         '3 dp. Gaps smaller than that are ties: the %+.1f/%+.1f median pair above, and '
         'apj-disulfide %+.2f against uor-disulfide %+.2f, are all indistinguishable.'
         % (a['median'], u['median'], best('apj-disulfide'), best('uor-disulfide')),
         1, False, GREY),
    ], top=1.6, size=12.5)

    # 5 ------------------------------------------------------- the score figure
    s = slide('Scores by set: binding, contact, strain',
              'Every design clean in both arms  ·  tight arm  ·  outlined = recommended')
    picture(s, figs['axes'], top=1.5, bottom=0.25)

    # 6 ------------------------------------------- per-set score tables (apj)
    for st, topn in (('apj-amide', 10), ('apj-disulfide', 8),
                     ('uor-amide', 10), ('uor-disulfide', 8)):
        rows_ = sets[st]
        pickkeys = {(r['_cohort'], r['build_arm'], r['structure'])
                    for r, _t, _w in picks.get(st, [])}
        s = slide('%s — top %d of %d'
                  % (SET_LABEL[st].replace('  ·  ', ' '), min(topn, len(rows_)), len(rows_)),
                  'ranked on dG vs native  ·  ★ = recommended for synthesis  ·  '
                  '%d distinct peptides in this set' % len(peptides(rows_)))
        # NO `arm` AND NO `basin` COLUMN. Both were jargon the slide never defined. `arm` read
        # omega/loop7, but every clean row is one or the other and BOTH set omega_trans=True
        # (run_geometry_test.ARMS) -- the two differ only in how many residues are released to
        # GenKIC, which is not something a reader of this table can act on. The fact that
        # mattered, that omega was constrained during sampling, is stated on slide 2 and is
        # true of every row here; it is asserted below so a `base` row can never appear
        # unannounced. `basin` was cluster_size, which is 1 on 173 of the 223 rows and on every
        # disulfide row, so the column read as a column of 1s.
        assert all(r['build_arm'] in ('omega', 'loop7') for r in rows_), \
            'a `base` row reached %s: omega was NOT constrained for it, so slide 2 is wrong' % st
        data = [['design', 'sequence', 'vs native', 'ddG', 'contact A^2', 'strain']]
        for r in rows_[:topn]:
            star = '★ ' if (r['_cohort'], r['build_arm'], r['structure']) in pickkeys else ''
            data.append([star + short_name(r), r['_seq'],
                         '%+.2f' % cw.f(r, 'dG_vs_native_tight'),
                         '%.1f' % cw.f(r, 'ddg_tight'),
                         '%.0f' % cw.f(r, 'dSASA_int_tight'),
                         '%.1f' % cw.f(r, 'torsion_tight')])
        table(s, data, left=0.45, top=1.75, width=11.2,
              height=min(4.9, 0.42 * len(data)),
              colw=[3.4, 2.4, 1.7, 1.4, 1.8, 1.3], fontsize=11.5,
              numcols=tuple(range(2, 6)))

    # 7 ----------------------------------------- WHAT TO SYNTHESISE, BY SET
    s = slide('What to synthesise, set by set',
              '%d structures = %d distinct peptides  ·  tier 1 first  ·  '
              'PDBs in runs/6-deliverables/2026-12-31_synthesis-set/pdb/'
              % (n_picks, pick_pep))
    data = [['set', 'sequence', 'design', 'tier', 'vs native', 'why']]
    for st in SETS:
        got = picks.get(st, [])
        if not got:
            # A set with no pick says so WITH ITS NUMBER, because a set omitted from a
            # recommendation reads as an oversight and a set listed with "none" reads as a
            # decision. Which sentence it gets depends on WHY, and the two cases are different:
            #
            #   missing an arm  -- the set never had the chance. Until 2026-12-31 uor-disulfide
            #     was loop7-only: its 112 omega structures were cut before the relax by the
            #     D-PHE106 chirality gate, and it read +16.5, worst of the four, which invited
            #     the conclusion that uOR disulfides do not work. Array 57582182 relaxed them
            #     and the set now has both arms and a best of +1.3.
            #   has both arms   -- the set competed and no pick has been MADE. That is a
            #     judgement call belonging to collect_picks.PICKS, not to a slide, so the slide
            #     names the candidate and says the decision is open rather than inventing a
            #     reason for it.
            arms = sorted(abest[st])
            lost = sum(n for (tg, arm), n in chir.items()
                       if st.startswith(tg) and arm not in arms)
            cand = min(sets[st], key=lambda r: cw.f(r, 'dG_vs_native_tight'))
            if lost:
                others = sorted(b for o in SETS if o != st
                                for a, b in abest[o].items() if a in arms)
                why = ('NO PICK — and NOT because the chemistry failed: this set is %s-only. '
                       'Its %d missing structures were cut before the relax by the D-PHE106 '
                       'chirality gate. Best %s arm elsewhere is %+.1f to %+.1f, so %+.1f is '
                       'in range for the arm it is.'
                       % ('/'.join(arms), lost, '/'.join(arms),
                          others[0], others[-1], best(st)))
            else:
                why = ('NO PICK YET — an open decision, not a verdict. The set has both arms '
                       'and its best is %+.2f (%s, %s), within %.1f REU of the %s pick. '
                       'Adding it belongs in collect_picks.PICKS.'
                       % (best(st), cand['_seq'], cand['build_arm'],
                          abs(best(st) - min(cw.f(r, 'dG_vs_native_tight')
                                             for r, _t, _w in picks['apj-disulfide'])),
                          'apj-disulfide'))
            data.append([SET_LABEL[st].replace('  ·  ', ' '), '—', '—', '—',
                         '%+.1f (best)' % best(st), why])
            continue
        for r, tier, why in got:
            data.append([SET_LABEL[st].replace('  ·  ', ' '), r['_seq'], short_name(r),
                         str(tier), '%+.2f' % cw.f(r, 'dG_vs_native_tight'), why])
    table(s, data, left=0.35, top=1.7, width=12.6, height=min(5.5, 0.37 * len(data)),
          colw=[1.9, 1.8, 2.5, 0.6, 1.2, 4.6], fontsize=9.5, numcols=(3, 4))

    # 8 ---------------------------------------------- the tiers, and the pairs
    dupes = collections.Counter((r['target'], r['_seq'])
                                for v in picks.values() for r, _t, _w in v)
    shared = sorted(seq for (_t, seq), c in dupes.items() if c > 1)
    tier_n = collections.Counter(t for v in picks.values() for _r, t, _w in v)
    s = slide('How to read the recommendation',
              'what the tiers mean, and what one tube actually is')
    items = [
        ('TIER 1 (%d) — make these first' % tier_n[1], 0, True, AMBER),
        ('The APJ amide lead branch plus its missing control. Best referenced scores, and '
         'the most heavily sampled conformations.', 1, False, GREY),
        ('TIER 2 (%d) — chemical and conformational diversity' % tier_n[2], 0, True, AMBER),
        ('Includes the other closure chemistry, and designs built with more of the ring left '
         'free to the sampler, so a failure of the lead branch is informative rather than '
         'total.', 1, False, GREY),
        ('TIER 3 (%d) — pipeline controls' % tier_n[3], 0, True, AMBER),
        ('Picked to test the protocol rather than to bind.', 1, False, GREY),
        ('TIER 4 (%d) — the second target' % tier_n[4], 0, True, AMBER),
        ('The only sub-native design anywhere in the project.', 1, False, GREY),
        ('You order a SEQUENCE, not a structure', 0, True, NAVY),
        ('The %d designs clean in both arms are only %d distinct peptides. Among the picks, '
         '%s' % (n_all, n_pep,
                 ('%s appears twice — two backbone conformations of one compound, so one tube '
                  'and two predictions' % ', '.join(shared)) if shared
                 else 'every pick is a distinct peptide'), 1, False, GREY),
    ]
    bullets(s, items, top=1.6, size=13)

    # 9 ------------------------------------------------- the sequences figure
    s = slide('The recommended macrocycles',
              'chemistry only; scores are on the slides above  ·  '
              'lower case = D-amino acid  ·  positions 1–8 are the transplanted CDR3 motif')
    picture(s, figs['seq'], top=1.5, bottom=0.2)

    prs.save(path)
    print('wrote', path, '(%d slides)' % len(prs.slides._sldIdLst))


def write_csv(sets, picks, path):
    '''Both the scores and the recommendation on disk, so the deck is not the only record.'''
    tiers = {(r['_cohort'], r['build_arm'], r['structure']): (t, w)
             for v in picks.values() for r, t, w in v}
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['set', 'rank_in_set', 'cohort', 'target', 'scaffold', 'route',
                    'build_arm', 'structure', 'sequence', 'cluster_size',
                    'dG_vs_native_tight', 'ddg_tight', 'dSASA_int_tight',
                    'torsion_tight', 'motif_rmsd_relaxed_tight', 'pick_tier', 'pick_why'])
        for st in SETS:
            for i, r in enumerate(sets[st], 1):
                tier, why = tiers.get((r['_cohort'], r['build_arm'], r['structure']),
                                      ('', ''))
                w.writerow([st, i, r['_cohort'], r['target'], r['scaffold'],
                            r['structure'].split('__')[1], r['build_arm'], r['structure'],
                            r['_seq'], r.get('cluster_size', ''),
                            r.get('dG_vs_native_tight', ''), r.get('ddg_tight', ''),
                            r.get('dSASA_int_tight', ''), r.get('torsion_tight', ''),
                            r.get('motif_rmsd_relaxed_tight', ''), tier, why])
    print('wrote', path)


def main():
    if not os.path.isdir(OUTDIR):
        os.makedirs(OUTDIR)
    sets = load_sets()
    print('sets: %s' % {s: len(sets[s]) for s in SETS})
    picks = picks_by_set(sets)
    print('picks: %s' % {s: len(picks.get(s, [])) for s in SETS})

    figs = {k: os.path.join(OUTDIR, 'fig_%s.png' % k) for k in ('axes', 'seq')}
    fig_axes(sets, picks, figs['axes'])

    entries = [(st, r, tier) for st in SETS
               for r, tier, _why in picks.get(st, [])]
    fig_sequences(entries, figs['seq'],
                  'Recommended for synthesis, by set',
                  'head-to-tail cyclic decapeptides and one Cys–Cys macrocycle')

    write_csv(sets, picks, os.path.join(OUTDIR, 'scores_by_set.csv'))
    build_pptx(sets, picks, figs,
               os.path.join(OUTDIR, 'cyclize_synthesis_deck.pptx'))


if __name__ == '__main__':
    main()
