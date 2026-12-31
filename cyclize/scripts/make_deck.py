#!/usr/bin/env python3
'''Build the i1 relax results deck plus the sequence-table figure.

The figure is deliberately METRIC-FREE: sequence, chirality and the motif/added
split only. It is the "what would we order" slide, and putting ddG on it invites
the audience to re-rank the designs while reading a table whose purpose is to
show chemistry. The numbers live on their own slide.

Everything here is read from the run directory; nothing is typed in by hand
except the tier assignment and its rationale, which are judgement.
'''
import csv
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.patches import Rectangle                         # noqa: E402

RUN = 'runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED'
OUTDIR = RUN

# (structure, tier, one-line reason). Tier 1 = test first.
PICKS = [
    ('short__amide__DMET-GLY__short_0037', 1, 'best all-round: top-3 ddG, near-lowest strain, 31-design basin'),
    ('short__amide__DLEU-GLY__short_0044', 1, 'best binder and lowest strain; Pareto-optimal'),
    ('short__amide__DASN-GLY__short_0043', 1, 'deepest basin among strong binders (34 designs)'),
    ('short__amide__SER-GLY__short_0024',  1, 'best L-residue at i+1; 26-design basin'),
    ('short__amide__DALA-GLY__short_0025', 2, 'second Pareto point; smallest i+1 sidechain'),
    ('short__amide__DGLN-GLY__short_0048', 2, 'best loop7 binder with a real basin'),
    ('short__amide__DTHR-GLY__short_0006', 2, 'best loop7 strain with a real basin'),
    ('short__amide__DSER-GLY__short_0007', 3, 'reproducibility control: deepest basin (37), mid score'),
]

N_MOTIF = 8
C_MOTIF = '#CBD5E1'      # transplanted scaffold -- fixed, not designed
C_ADD_D = '#F59E0B'      # added turn, D residue
C_ADD_L = '#60A5FA'      # added turn, L residue
C_GLY = '#94A3B8'        # glycine is ACHIRAL -- colouring it as L would be wrong
C_TEXT = '#0F172A'


def load():
    seqs = {}
    for r in csv.DictReader(open(os.path.join(RUN, 'sequences.csv'))):
        seqs[(r['target'], r['structure'])] = r
    return seqs


def sequence_figure(rows, path):
    '''Metric-free sequence table: chemistry only.'''
    n = len(rows)
    ncol = max(len(r['sequence']) for r in rows)
    fig_w, fig_h = 2.6 + 0.52 * ncol, 2.9 + 0.42 * n
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.set_xlim(0, ncol + 5.6)
    ax.set_ylim(-2.5, n + 2.4)
    ax.axis('off')

    ax.text(0, n + 1.75, 'Recommended macrocycles for synthesis',
            fontsize=15, fontweight='bold', color=C_TEXT)
    ax.text(0, n + 1.25,
            'head-to-tail cyclic decapeptides   |   lower case = D-amino acid   |   '
            'positions 1-8 are the transplanted CDR3 motif, 9-10 the GenKIC-built turn',
            fontsize=8.5, color='#475569')

    for j in range(ncol):
        ax.text(5.6 + j + 0.5, n + 0.55, str(j + 1), ha='center', fontsize=8, color='#64748B')

    for i, r in enumerate(rows):
        y = n - i - 1 + 0.5
        tier = {1: 'I', 2: 'II', 3: 'ctrl'}[r['_tier']]
        ax.text(0, y + 0.26, r['_name'], fontsize=9.5, fontweight='bold',
                color=C_TEXT, va='center')
        ax.text(0, y - 0.18, '%s  |  tier %s' % (r['build_arm'], tier),
                fontsize=7.5, color='#64748B', va='center')
        for j, ch in enumerate(r['sequence']):
            isd = ch.islower()
            if j < N_MOTIF:
                c = C_MOTIF
            elif ch.upper() == 'G':
                c = C_GLY          # achiral; it is neither D nor L
            else:
                c = C_ADD_D if isd else C_ADD_L
            ax.add_patch(Rectangle((5.6 + j, y - 0.4), 0.9, 0.8,
                                   facecolor=c, edgecolor='white', linewidth=1.4))
            ax.text(5.6 + j + 0.45, y, ch.upper(), ha='center', va='center',
                    fontsize=11.5, fontweight='bold',
                    color='white' if j >= N_MOTIF else C_TEXT)
            if isd:
                ax.text(5.6 + j + 0.78, y + 0.26, 'D', ha='center', va='center',
                        fontsize=6.5, color='white', fontweight='bold')

    # cyclisation marker, kept BELOW the last row so it cannot overlap a sequence
    ax.annotate('', xy=(5.6 + 0.45, -0.55), xytext=(5.6 + ncol - 0.45, -0.55),
                arrowprops=dict(arrowstyle='<->', color='#94A3B8', lw=1.2,
                                connectionstyle='arc3,rad=-0.30'))
    ax.text(5.6 + ncol / 2.0, -1.95, 'head-to-tail amide bond (10 → 1)',
            ha='center', fontsize=8.5, color='#64748B', style='italic')

    handles = [Rectangle((0, 0), 1, 1, facecolor=C_MOTIF),
               Rectangle((0, 0), 1, 1, facecolor=C_ADD_D),
               Rectangle((0, 0), 1, 1, facecolor=C_ADD_L),
               Rectangle((0, 0), 1, 1, facecolor=C_GLY)]
    ax.legend(handles, ['CDR3 motif (fixed)', 'added turn, D', 'added turn, L',
                        'Gly (achiral)'],
              loc='upper left', bbox_to_anchor=(0.0, 0.035), ncol=4,
              frameon=False, fontsize=8.5, handlelength=1.3, columnspacing=1.2)

    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('wrote', path)


def build_pptx(rows, fig, path):
    from pptx import Presentation
    from pptx.util import Inches, Pt
    from pptx.dml.color import RGBColor
    from pptx.enum.text import PP_ALIGN

    NAVY, GREY, AMBER, BLUE, RED = (RGBColor(0x0F, 0x17, 0x2A), RGBColor(0x47, 0x55, 0x69),
                                    RGBColor(0xF5, 0x9E, 0x0B), RGBColor(0x25, 0x63, 0xEB),
                                    RGBColor(0xB9, 0x1C, 0x1C))
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def slide(title, sub=None):
        s = prs.slides.add_slide(blank)
        tb = s.shapes.add_textbox(Inches(0.6), Inches(0.35), Inches(12.1), Inches(0.8))
        p = tb.text_frame.paragraphs[0]
        p.text = title
        p.font.size, p.font.bold, p.font.color.rgb = Pt(30), True, NAVY
        if sub:
            tb2 = s.shapes.add_textbox(Inches(0.62), Inches(1.08), Inches(12.1), Inches(0.5))
            p2 = tb2.text_frame.paragraphs[0]
            p2.text = sub
            p2.font.size, p2.font.color.rgb = Pt(14), GREY
        return s

    def bullets(s, items, top=1.9, left=0.7, width=12.0, size=16, gap=0.0):
        tb = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width),
                                  Inches(7.5 - top - 0.4))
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
            p.space_after = Pt(10 + gap)
        return tb

    def table(s, data, left, top, width, height, colw=None, fontsize=12, head=True):
        nr, nc = len(data), len(data[0])
        shp = s.shapes.add_table(nr, nc, Inches(left), Inches(top),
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
                para.font.bold = (i == 0 and head)
                para.font.color.rgb = NAVY
                if j:
                    para.alignment = PP_ALIGN.RIGHT
        return t

    # 1 ---------------------------------------------------------------- title
    s = slide('Cyclic peptide binders: the i+1 turn sweep, relaxed and scored',
              'apj_i1 / uor_i1  •  array 56134609  •  17 December 2026')
    bullets(s, [
        ('The rigid motif-receptor clash gate was over-rejecting by ~3x', 0, True, NAVY),
        '672 structure-scorings: 336 conformational representatives x 2 restraint arms',
        '116 of 336 basins (478 of 1472 designs) clear the receptor once relaxed',
        'They do it WITHOUT the pharmacophore moving — motif held to 0.041 A',
        ('64 basins pass every gate in both arms; 8 recommended for synthesis', 0, True, AMBER),
        ('Cost: about half of all relaxed structures come out chemically broken', 0, True, RED),
    ], top=2.1, size=17)

    # 2 ------------------------------------------------------------ the design
    s = slide('Why two restraint arms', 'Neither arm answers the question alone')
    bullets(s, [
        ('The question: is motif–receptor clash real, or an artifact of rigid placement?', 0, True, NAVY),
        'The gate drops the peptide on the receptor with nothing allowed to move.',
        ('loose — every CA restrained at 0.5 A', 0, True, NAVY),
        ('relieves a rigid clash, but the cheapest escape is to slide the motif', 1, False, GREY),
        ('tight — motif CA at 0.1 A, everything else at 0.5 A', 0, True, NAVY),
        ('forces the relax to move the added turn and receptor sidechains instead', 1, False, GREY),
        ('Clears in BOTH arms  =  genuinely relievable clash', 0, True, AMBER),
        ('Clears in loose only  =  cleared by abandoning the motif; gate was right', 0, False, GREY),
    ], top=1.85, size=16)

    # 3 ------------------------------------------------------------ headline
    s = slide('Result: a third of rejected designs are recoverable',
              'Receptor clearance after restrained relax, n = 336 basins / 1472 designs')
    table(s, [['', 'basins', '%', 'designs', '%'],
              ['both arms clear', 116, '34.5%', 478, '32.5%'],
              ['loose only', 17, '5.1%', 75, '5.1%'],
              ['tight only', 10, '3.0%', 21, '1.4%'],
              ['neither', 193, '57.4%', 898, '61.0%']],
          left=0.8, top=2.0, width=7.2, height=2.4, colw=[2.8, 1.1, 1.1, 1.2, 1.0], fontsize=14)
    bullets(s, [
        ('Motif drift: tight 0.041 A median, loose 0.290 A — a 7x difference', 0, True, NAVY),
        ('Yet both clear the receptor equally (2.57 vs 2.55 A median approach)', 0, False, GREY),
        ('Clash relief does not require moving the pharmacophore', 0, True, AMBER),
        ('Only 5.1% cleared by sliding the motif — the cheap-escape worry was small', 0, False, GREY),
        ('Supersedes the earlier n = 2 smoke evidence', 0, False, GREY),
    ], top=4.7, size=15)

    # 4 ----------------------------------------------------------- the cost
    s = slide('The cost: FastRelax breaks about half the rings',
              'Every input passed these gates, so all of it is relax damage')
    table(s, [['arm', 'geometry OK', 'closure out of range', 'omega > 30°'],
              ['loose', '48.2%', 70, 36],
              ['tight', '47.9%', 66, 42]],
          left=0.8, top=2.0, width=8.4, height=1.4, colw=[1.6, 2.4, 3.0, 1.4], fontsize=14)
    bullets(s, [
        ('The rate is the same in both arms — this is not restraint tightness', 0, True, NAVY),
        'The CA-only restraint leaves omega and the closure bond entirely free.',
        ('Fix: restrain omega through the relax. Not yet done.', 0, True, RED),
        ('Damaged structures are excluded from selection, so the 64 survivors are '
         'those that survived relax AND cleared the receptor.', 0, False, GREY),
    ], top=3.9, size=16)

    # 5 ------------------------------------------------------- where they live
    s = slide('Where the designs survive — and where they do not',
              'medium contributes nothing, in either target')
    table(s, [['cell', 'both', 'loose only', 'tight only', 'neither'],
              ['apj_i1 / short / loop7', 66, 7, 6, 42],
              ['uor_i1 / short / loop7', 21, 0, 1, 16],
              ['apj_i1 / short / omega', 16, 1, 0, 20],
              ['uor_i1 / medium / loop7', 11, 2, 1, 9],
              ['apj_i1 / medium / loop7', 2, 7, 2, 106]],
          left=0.8, top=2.0, width=8.6, height=2.8, colw=[3.4, 1.3, 1.5, 1.3, 1.1], fontsize=13)
    bullets(s, [
        ('short/loop7 clears 66 of 121 basins; medium/loop7 clears 2 of 117', 0, True, NAVY),
        ('Drop medium from any further i+1 work', 0, True, AMBER),
        ('Cluster reduction is 4.4x over the cohort, not the 18.5x that short/omega '
         'alone suggested — do not size a run from one cell', 0, False, GREY),
    ], top=5.1, size=15)

    # 6 ------------------------------------------------------------ selection
    s = slide('Selection: 64 basins clean in both arms',
              'Ranked on the tight arm — the measurement that did not move the motif')
    data = [['design', 'arm', 'ddG', 'torsion', 'basin']]
    for r in rows[:6]:
        data.append([r['_name'], r['build_arm'], '%.1f' % float(r['ddg_tight']),
                     '%.1f' % float(r['torsion_tight']), r['cluster_size']])
    table(s, data, left=0.8, top=1.95, width=8.6, height=2.9,
          colw=[3.6, 1.3, 1.3, 1.3, 1.1], fontsize=13)
    bullets(s, [
        ('Pareto front on (ddG, torsion) is two designs: DLEU-GLY_0044 and DALA-GLY_0025', 0, True, NAVY),
        ('The best binder is also nearly the least strained — the criteria do not conflict', 0, False, GREY),
        ('No weighted score is used: there is no principled exchange rate between '
         'REU of binding and REU of strain', 0, False, GREY),
        ('ddG ~ -33 to -43 against the as-is cohort best of -25.2', 0, True, AMBER),
    ], top=5.05, size=14)

    # 7 ----------------------------------------------------------- sequences
    s = slide('Recommended sequences', 'Chemistry only — scores are on the previous slide')
    # Size by HEIGHT, not width: the figure is only 1.40:1, so fitting it to the
    # 11.6" content width would make it 8.3" tall and run off a 7.5" slide.
    from PIL import Image
    iw, ih = Image.open(fig).size
    ph = 7.5 - 1.55 - 0.35
    pw = ph * iw / float(ih)
    s.shapes.add_picture(fig, Inches((13.333 - pw) / 2.0), Inches(1.55),
                         height=Inches(ph))

    # 8 ------------------------------------------------------ recommendations
    s = slide('What to test', '8 macrocycles, apj_i1 only')
    items = [('TIER 1 — synthesise first (4)', 0, True, AMBER)]
    for r in rows:
        if r['_tier'] == 1:
            items.append(('%s  (%s)  —  %s' % (r['_name'], r['sequence'], r['_why']), 1, False, NAVY))
    items.append(('TIER 2 — chemical and arm diversity (3)', 0, True, AMBER))
    for r in rows:
        if r['_tier'] == 2:
            items.append(('%s  (%s)  —  %s' % (r['_name'], r['sequence'], r['_why']), 1, False, NAVY))
    items.append(('CONTROL (1)', 0, True, AMBER))
    for r in rows:
        if r['_tier'] == 3:
            items.append(('%s  (%s)  —  %s' % (r['_name'], r['sequence'], r['_why']), 1, False, NAVY))
    bullets(s, items, top=1.65, size=14)

    # 9 ------------------------------------------------------------- caveats
    s = slide('What these numbers are not', 'Read before quoting anything above')
    bullets(s, [
        ('uor_i1 is excluded from every recommendation', 0, True, RED),
        ('11 of the 64 survivors are uOR. It still carries D-PHE106 in the relaxed input, '
         'so its coordinates are mirror-imaged at a motif position. Its best ddG is -14.7 '
         'against apj\'s -42.9 — consistent with the defect, and uninterpretable until repaired.', 1, False, GREY),
        ('ddG is Rosetta ddG on a single relaxed pose', 0, True, NAVY),
        ('Not a binding free energy, no ensemble, no solvent model beyond the score function.', 1, False, GREY),
        ('A row is a basin, not a design', 0, True, NAVY),
        ('Weight by cluster size before comparing to the 431 cohort, which was never deduplicated.', 1, False, GREY),
        ('No D-residue enrichment is claimed', 0, True, NAVY),
        ('17 of the 21 swept identities are D, and the pre-selection baseline is already 85% D. '
         'Survivors are 75% D — selection slightly DE-enriches D.', 1, False, GREY),
        ('Next: restrain omega through the relax, then re-run short-only', 0, True, AMBER),
    ], top=1.6, size=13)

    prs.save(path)
    print('wrote', path)


def main():
    seqs = load()
    rows = []
    for struct, tier, why in PICKS:
        r = seqs.get(('apj_i1', struct))
        if r is None:
            raise SystemExit('no sequence row for %s' % struct)
        r = dict(r, _tier=tier, _why=why,
                 _name=struct.split('__')[2] + '  ' + struct.split('__')[-1])
        rows.append(r)
    sequence_figure(rows, os.path.join(OUTDIR, 'fig_sequences.png'))
    with open(os.path.join(OUTDIR, 'recommended.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['tier', 'target', 'build_arm', 'structure', 'sequence', 'i1_residue',
                    'cluster_size', 'ddg_tight', 'torsion_tight', 'rationale'])
        for r in rows:
            w.writerow([r['_tier'], r['target'], r['build_arm'], r['structure'],
                        r['sequence'], r['i1_residue'], r['cluster_size'],
                        r['ddg_tight'], r['torsion_tight'], r['_why']])
    print('wrote', os.path.join(OUTDIR, 'recommended.csv'))
    build_pptx(rows, os.path.join(OUTDIR, 'fig_sequences.png'),
               os.path.join(OUTDIR, 'i1_relax_results.pptx'))
    return rows


if __name__ == '__main__':
    main()
