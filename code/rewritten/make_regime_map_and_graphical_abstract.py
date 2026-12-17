#!/usr/bin/env python
"""make_regime_map_and_graphical_abstract.py - draws Table 2 / Figure 6 (regime map) and the graphical abstract.
All numbers are copied from the manuscript results (reproduce_numbers.py prints each of them); nothing is computed here.
Usage: python make_regime_map_and_graphical_abstract.py --out <folder>
"""
import argparse, os, textwrap
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams['font.family'] = 'Arial'; plt.rcParams['mathtext.fontset'] = 'custom'; plt.rcParams['mathtext.rm'] = 'Arial'; plt.rcParams['mathtext.default'] = 'regular'
RM = [['Position of the K⁺ ions among the tetrad oxygens (local geometry)', 'Mostly usable', 'Median distance to the four nearest O6 atoms 2.6–2.7 Å for K⁺, Rb⁺, Na⁺, Cs⁺, Sr²⁺, NH₄⁺ and Ca²⁺ (795 loci); Mg²⁺ displaced (mean 7.2 Å)', 'Cation seating tracks ion size; no experimental check of ion positions beyond this distance'], ['Strand topology (parallel, antiparallel, hybrid)', 'Do not read', 'AlphaFold 3 49.6% correct versus 47.8% for always predicting parallel (935 loci); Boltz-2 44.2%; Chai-1 34.7%', 'All three predictors over-call parallel; readout itself agrees with 71–74% of experimental structures'], ['Whether the confidence score flags a wrong topology', 'Do not read', 'pTM area under the curve 0.49 (AlphaFold 3), 0.59 (Boltz-2), 0.55 (Chai-1)', 'Confidence is uninformative or weak for this question'], ['Cation preference (stability order)', 'Not separable from ion size', 'Seating agrees with 9 of 9 sourced within-class pairs; ionic-radius fit agrees with the same 9 (rho 0.78)', 'Sources cover single oligonucleotides; Largy et al. compilation agreed for 21 of 32 pairs, as did radius fit'], ['Effect of a lesion on a core guanine', 'Do not read', 'Hoogsteen pairs reduced by 6–17% (22-nt G4s) and 20–51% (15-nt aptamer)', 'Three G4s, one lesion position each; no experimental comparison'], ['Effect of a single-residue mutation on binding', 'Do not read', 'Interface confidence area under the curve 0.59 (ipTM) and 0.62 (local PAE); wild-type distance to DNA 0.85 (25 deficient versus 17 control mutants, 11 complexes)', 'Mutants reuse wild-type alignments; labels from heterogeneous assays'], ['Whether accuracy depends on the training cutoff', 'Unresolved', '51/70 pre-cutoff versus 26/49 post-cutoff correct (Fisher P = 0.033), only in non-parallel folds', 'Not explained by similarity or class mix, but not attributable to memorization (25 non-parallel post-cutoff loci)']]
COL = {'Mostly usable': '#1b7f5c', 'Do not read': '#b3402a', 'Not separable from ion size': '#b07d00', 'Unresolved': '#b07d00'}
def mt(s): return s.replace('NH₄⁺', 'NH$_4^{+}$').replace('²⁺', '$^{2+}$').replace('⁺', '$^{+}$')
def regime_map(out):
    rm = pd.DataFrame(RM, columns=['Question asked of the model', 'Verdict', 'Key result', 'Main caveat']); rm.to_csv(os.path.join(out, 'Table2_regime_map.csv'), index=False)
    mm = 1 / 25.4; fig = plt.figure(figsize=(178 * mm, 112 * mm), dpi=300); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 178); ax.set_ylim(0, 112); ax.axis('off')
    ax.text(3, 107, 'Regime map: what to read from a co-folded G-quadruplex prediction', fontsize=9, fontweight='bold', va='center')
    for x, h in [(3, 'Question asked of the model'), (60, 'Verdict'), (88, 'Key result')]: ax.text(x, 100, h, fontsize=7, fontweight='bold', va='center')
    ax.plot([3, 175], [97, 97], color='#444444', lw=0.6)
    for i, r in rm.iterrows():
        y = 90 - i * 13.3
        ax.text(3, y, mt('\n'.join(textwrap.wrap(r['Question asked of the model'], 34))), fontsize=6.5, va='center')
        ax.add_patch(plt.Rectangle((58, y - 3.6), 26, 7.2, fc=COL[r['Verdict']], ec='none'))
        ax.text(71, y, '\n'.join(textwrap.wrap(r['Verdict'], 13)), fontsize=6.5, color='white', fontweight='bold', ha='center', va='center')
        ax.text(88, y, mt('\n'.join(textwrap.wrap(r['Key result'], 62))), fontsize=6.2, va='center')
        ax.plot([3, 175], [y - 6.4, y - 6.4], color='#cccccc', lw=0.4)
    fig.savefig(os.path.join(out, 'Figure6_regime_map.png'), dpi=300); fig.savefig(os.path.join(out, 'Figure6_regime_map.pdf'))
def graphical_abstract(out):
    cols = [('Local geometry', 'Cations sit among\ntetrad oxygens', 'Can be read', '#2a7f62'), ('Topology', '49.6% correct vs 47.8%\nfor always "parallel"', 'Defaults to parallel', '#b3402a'),
            ('Lesions', 'Abasic site: 11.9 to 9.9\nof 12 Hoogsteen pairs', 'Barely changes', '#b3402a'), ('Point mutations', 'Interface confidence\nAUC 0.59 (wild-type\ndistance: 0.85)', 'Not informative', '#b3402a')]
    fig = plt.figure(figsize=(10, 4), dpi=300); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis('off')
    ax.text(50, 36.5, 'Can a co-folded G-quadruplex prediction be believed?', ha='center', va='center', fontsize=16, fontweight='bold')
    for i, (h, sub, verdict, c) in enumerate(cols):
        x0 = 2 + i * 24.5
        ax.add_patch(FancyBboxPatch((x0, 3), 22.5, 28, boxstyle='round,pad=0.3,rounding_size=1.5', fc='#f4f4f4', ec='#888888', lw=1))
        ax.text(x0 + 11.25, 27.5, h, ha='center', va='center', fontsize=14, fontweight='bold'); ax.text(x0 + 11.25, 18.5, sub.replace('%', '%'), ha='center', va='center', fontsize=12)
        ax.add_patch(FancyBboxPatch((x0 + 1.5, 5), 19.5, 6.5, boxstyle='round,pad=0.2,rounding_size=1', fc=c, ec='none')); ax.text(x0 + 11.25, 8.25, verdict, ha='center', va='center', fontsize=12, color='white', fontweight='bold')
    fig.savefig(os.path.join(out, 'Graphical_abstract.png'), dpi=300)
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--out', default='.'); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); regime_map(a.out); graphical_abstract(a.out); print('done')
