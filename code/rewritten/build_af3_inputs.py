#!/usr/bin/env python
"""build_af3_inputs.py - write AlphaFold 3 input JSON files for the bare-DNA G-quadruplex jobs from a job manifest.

Usage: python build_af3_inputs.py --manifest HANDOFF_04b_locus_job_manifest_topology_lesion_pilot.csv --out queue/ [--sets A_cd A_postcutoff C_lesion]
Manifest columns: job, set, locus, seq, cation, n_ions, tetrads, label, pdb_present, lesion_pos (lesion jobs only).
Rules reproduced from the production run (verified against input files kept on Quartz):
  * single-stranded DNA chain "A"; one ligand chain per ion ("B", "C", ...) with the cation CCD code, n_ions = tetrads - 1 (minimum 1);
    charge-matched controls (job suffix _half) use ceil((tetrads-1)/2) ions of Sr, Ca or Mg
  * seeds: topology/post-cutoff/lesion sets 1-5; cation screens seed 1 only (5 diffusion samples are set at run time)
  * lesions: AF3 modification field on the first guanine of the second G-tract (ptmType 8OG, 6OG or 3DR)
  * no MSA/templates (the run uses --run_data_pipeline=false)
"""
import argparse, json, math, os, string
import pandas as pd

CCD = {'K': 'K', 'Na': 'NA', 'Li': 'LI', 'NH4': 'NH4', 'Rb': 'RB', 'Cs': 'CS', 'Mg': 'MG', 'Ca': 'CA', 'Sr': 'SR'}
LESION_CCD = {'8oxoG': '8OG', 'O6meG': '6OG', 'abasic': '3DR'}
SEEDS = {'A_cd': [1, 2, 3, 4, 5], 'A_postcutoff': [1, 2, 3, 4, 5], 'C_lesion': [1, 2, 3, 4, 5], 'B_cation': [1], 'B_chargebal': [1]}

def build(row):
    ions = int(row['n_ions']); cation = str(row['cation']).replace('_half', '')
    seqs = [{'dna': {'id': 'A', 'sequence': row['seq']}}]
    lesion = str(row['job']).split('_')[-1]
    if lesion in LESION_CCD and not pd.isna(row.get('lesion_pos')):
        seqs[0]['dna']['modifications'] = [{'ptmType': LESION_CCD[lesion], 'basePosition': int(row['lesion_pos'])}]
    for i in range(ions):
        seqs.append({'ligand': {'id': string.ascii_uppercase[1 + i], 'ccdCodes': [CCD[cation]]}})
    return {'name': row['job'], 'modelSeeds': SEEDS[row['set']], 'sequences': seqs, 'dialect': 'alphafold3', 'version': 1}

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--manifest', required=True); ap.add_argument('--out', required=True); ap.add_argument('--sets', nargs='*')
    a = ap.parse_args(); m = pd.read_csv(a.manifest)
    if a.sets: m = m[m.set.isin(a.sets)]
    os.makedirs(a.out, exist_ok=True)
    for _, r in m.iterrows():
        json.dump(build(r), open(os.path.join(a.out, r['job'] + '.json'), 'w'))
    print('wrote', len(m), 'input files to', a.out)
