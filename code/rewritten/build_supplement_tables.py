#!/usr/bin/env python
"""build_supplement_tables.py - rebuild Supplementary_Tables_S1-S8.xlsx from saved tables.
Usage: python build_supplement_tables.py --data <folder> --out Supplementary_Tables_S1-S8.xlsx
Inputs: panel.csv, trust_per_mutant_stats.csv, trust_auc_summary.csv, construct_manifest_aug.csv, all_results3.csv,
        HANDOFF_04c_yeast_cation_job_manifest.csv, lesion_C2_results.csv, supplement_legends.csv (columns Table, Legend, Source)
Table map: S1 panel (+ perturbation-test results), S2 cation seating, S3 within-class pairs, S4 lesions, S5 extra constructs,
           S6 all constructs, S7 per-variant statistics, S8 AUCs.
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
from openpyxl import load_workbook
from openpyxl.styles import Font, Alignment

PAIRS = [('K','Rb','Hardin 1992'),('K','Na','Hardin 1992'),('K','Li','Hardin 1992'),('K','Cs','Hardin 1992'),('Rb','Cs','Hardin 1992'),
         ('Na','Li','Hardin 1992'),('Sr','Ca','Venczel & Sen 1993'),('Sr','Mg','Venczel & Sen 1993'),('Ca','Mg','Hardin 1992; Venczel & Sen 1993')]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--data', required=True); ap.add_argument('--out', default='Supplementary_Tables_S1-S8.xlsx'); a = ap.parse_args()
    D = lambda f: os.path.join(a.data, f)
    panel = pd.read_csv(D('panel.csv')); pm = pd.read_csv(D('trust_per_mutant_stats.csv')); man = pd.read_csv(D('construct_manifest_aug.csv'))
    keep = pm[['entry_id', 'mutation', 'label', 'iptm_delta', 'localpae_delta', 'iptm_q_seed', 'localpae_q_seed']].rename(columns={'label': 'class_in_trust_test'})
    s1 = panel.merge(keep, on=['entry_id', 'mutation'], how='left')
    S1_COLS = ['entry_id','complex_name','protein','organism','pdb_id','pdb_method','pdb_release_date','protein_chain','g4_chain','g4_topology','mutation','numbering','mutation_class','assay','substrate_assayed','wt_value','mutant_value','fold_loss','qualitative_readout','source_paper','doi','evidence_grade','caveats','class_in_trust_test','iptm_delta','localpae_delta','iptm_q_seed','localpae_q_seed']
    s1 = s1[S1_COLS]
    extra = man[(man.entry_id == 'RECQL4') | (man.construct == 'T_SG4_K45A')][['construct', 'entry_id', 'protein', 'mutation', 'mutation_class', 'evidence_grade', 'notes']]
    # cation tables
    R = pd.read_csv(D('all_results3.csv')); M = pd.read_csv(D('HANDOFF_04c_yeast_cation_job_manifest.csv'))
    M = M.merge(R.groupby('job').near4.mean().rename('near4').reset_index(), on='job')
    s2 = M.groupby(['set', 'cation']).agg(n_loci=('locus', 'nunique'), mean_A=('near4', 'mean'), median_A=('near4', 'median'), sd_A=('near4', lambda x: x.std(ddof=0))).reset_index()
    W = M[M.set == 'B_cation'].pivot(index='locus', columns='cation', values='near4'); rows = []
    for b, w, src in PAIRS:
        d = (W[w] - W[b]).dropna()  # positive = better-stabilizing ion seated tighter
        rows.append(dict(better_stabilizing=b, worse=w, source=src, n_loci=len(d), frac_better_seated_tighter_gt0p1A=(d > .1).mean(), frac_within_0p1A=(d.abs() <= .1).mean(),
                         frac_better_seated_looser_gt0p1A=(d < -.1).mean(), wilcoxon_p=wilcoxon(d).pvalue))
    s3 = pd.DataFrame(rows)
    L = pd.read_csv(D('lesion_C2_results.csv')); L[['x', 'g4', 'lesion']] = L.job.str.split('_', expand=True)
    s4 = L.groupby(['g4', 'lesion']).hoog_pairs.agg(n_models='count', mean_hoogsteen_pairs='mean', sd=lambda x: x.std(ddof=0)).reset_index()
    wt = s4[s4.lesion == 'WT'].set_index('g4').mean_hoogsteen_pairs; s4['pct_change_vs_WT'] = [(r.mean_hoogsteen_pairs / wt[r.g4] - 1) * 100 for r in s4.itertuples()]
    s7 = pm; s8 = pd.read_csv(D('trust_auc_summary.csv'))
    sheets = {'Table S1': s1, 'Table S2': s2, 'Table S3': s3, 'Table S4': s4, 'Table S5': extra, 'Table S6': (lambda m: m[[c for c in m.columns if c != 'notes'] + ['notes']])(man.drop(columns=['raw_json', 'ready_data_json', 'protein_sequence', 'numbering_offsets_pdb_to_construct_index'], errors='ignore')), 'Table S7': s7, 'Table S8': s8}
    leg = pd.read_csv(D('supplement_legends.csv'))
    with pd.ExcelWriter(a.out, engine='openpyxl') as w:
        leg.to_excel(w, sheet_name='Legends', index=False, startrow=2)
        for k, v in sheets.items(): v.to_excel(w, sheet_name=k, index=False)
    wb = load_workbook(a.out); ws = wb['Legends']; ws['A1'] = 'Supplementary Data for: Co-folding models default to parallel G-quadruplexes and respond little to lesions or point mutations'; ws['A1'].font = Font(bold=True)
    ws.column_dimensions['B'].width = 120
    for r in ws.iter_rows(min_row=4):
        for c in r: c.alignment = Alignment(wrap_text=True, vertical='top')
    for s in wb.sheetnames[1:]:
        wb[s].freeze_panes = 'A2'
        for c in wb[s][1]: c.font = Font(bold=True)
    wb.save(a.out); print('wrote', a.out, {k: v.shape for k, v in sheets.items()})

if __name__ == '__main__':
    main()
