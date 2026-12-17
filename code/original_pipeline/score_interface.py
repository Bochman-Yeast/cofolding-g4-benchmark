#!/usr/bin/env python3
"""score_interface.py - per seed/sample interface scoring for AF3 protein<->nucleic-acid (G4) complexes.

STATUS: written against the documented AlphaFold3 output layout; NOT validated on real AF3 output
(only plumbing-tested on a synthetic directory built from a PDB entry with synthetic confidence arrays).

Expected layout (AF3 output_dir/<name>/):  seed-<S>_sample-<M>/{model.cif,confidences.json,summary_confidences.json}
Usage:
  python score_interface.py --run-dir <AF3 output dir for ONE construct> --out scores.csv \
      [--manifest construct_manifest.csv --name T_E02_R45D]  # pulls mutated indices + expected residue names
      [--mutated-residues 45,105]                             # or give 1-based construct indices of chain A directly
      [--protein-chain A --na-chain B] [--cutoff 4.5]
For a WT construct the manifest column wt_binding_deficient_indices (union of the panel's
interface_binding_deficient positions, construct numbering) is used. If no residues are available the
residue-level metrics are NaN and only global/contact metrics are written.

Columns per row: construct, seed, sample, iptm, ptm, ranking_score, has_clash, chain_pair_iptm_AB, chain_pair_iptm_BA,
chain_pair_iptm_mean, local_pae_prot_to_na (mean PAE[aligned=mutated-residue tokens, scored=NA tokens]),
local_pae_na_to_prot, local_pae_mean, n_mut_tokens, n_na_tokens, n_contacts_atom_pairs (<cutoff A),
n_prot_atoms_in_contact, n_prot_residues_in_contact, mut_min_dist_to_na (all heavy atoms of mutated residues),
mut_sidechain_min_dist_to_na, mut_res_check (model residue name == expected, if known).

Tokenisation: AF3 emits one token per standard-residue (protein, DNA, RNA) and one token PER ATOM for ligands/ions and
modified residues; confidences.json token_* arrays are per-TOKEN (length N tokens), pae is NxN, while atom_* arrays are
per-ATOM. Residue->token mapping therefore uses (token_chain_ids, token_res_ids) pairs - never atom indices - and
residue ids are the 1-based positions in the input sequence.
"""
import argparse, glob, json, os, re, sys
import numpy as np

def load_json(p):
    with open(p) as f: return json.load(f)

def parse_ints(s):
    out=[]
    for part in str(s).replace(';',',').split(','):
        part=part.strip()
        if not part or part.lower()=='nan': continue
        if '-' in part:
            a,b=part.split('-'); out+=list(range(int(a),int(b)+1))
        else: out.append(int(part))
    return out

THREE={'A':'ALA','R':'ARG','N':'ASN','D':'ASP','C':'CYS','Q':'GLN','E':'GLU','G':'GLY','H':'HIS','I':'ILE','L':'LEU','K':'LYS','M':'MET','F':'PHE','P':'PRO','S':'SER','T':'THR','W':'TRP','Y':'TYR','V':'VAL'}
BACKBONE={'N','CA','C','O','OXT'}

def get_model_residues(model, chain_id):
    from Bio.PDB.MMCIFParser import MMCIFParser  # noqa
    ch=model[chain_id]
    return [r for r in ch if r.id[0]==' ' or r.id[0].startswith('H_')]  # AF3 writes standard residues as ATOM

def score_sample(sdir, name, pch, nch, mut_idx, expected, cutoff):
    from Bio.PDB.MMCIFParser import MMCIFParser
    from Bio.PDB import NeighborSearch
    conf=load_json(os.path.join(sdir,'confidences.json'))
    summ=load_json(os.path.join(sdir,'summary_confidences.json'))
    tch=np.array(conf['token_chain_ids']); tres=np.array(conf['token_res_ids']); pae=np.array(conf['pae'])
    assert pae.shape[0]==len(tch)==len(tres), 'token arrays and PAE disagree - tokenisation assumption broken'
    order=list(dict.fromkeys(tch.tolist()))  # chain order of appearance == order of chain_pair_iptm rows
    row=dict(construct=name)
    m=re.match(r'seed-(\d+)_sample-(\d+)',os.path.basename(sdir)); row['seed'],row['sample']=int(m[1]),int(m[2])
    for k in ('iptm','ptm','ranking_score','has_clash'): row[k]=summ.get(k,np.nan)
    cp=np.array(summ['chain_pair_iptm'])
    if pch in order and nch in order:
        i,j=order.index(pch),order.index(nch); row['chain_pair_iptm_AB']=cp[i][j]; row['chain_pair_iptm_BA']=cp[j][i]
        row['chain_pair_iptm_mean']=(cp[i][j]+cp[j][i])/2
    else: row['chain_pair_iptm_AB']=row['chain_pair_iptm_BA']=row['chain_pair_iptm_mean']=np.nan
    na_tok=np.where(tch==nch)[0]; row['n_na_tokens']=len(na_tok)
    mt=np.where((tch==pch)&np.isin(tres,mut_idx))[0] if mut_idx else np.array([],int)
    row['n_mut_tokens']=len(mt)
    if len(mt) and len(na_tok):
        a=pae[np.ix_(mt,na_tok)].mean(); b=pae[np.ix_(na_tok,mt)].mean()
        row['local_pae_prot_to_na']=a; row['local_pae_na_to_prot']=b; row['local_pae_mean']=(a+b)/2
    else: row['local_pae_prot_to_na']=row['local_pae_na_to_prot']=row['local_pae_mean']=np.nan
    st=MMCIFParser(QUIET=True).get_structure('m',os.path.join(sdir,'model.cif')); model=st[0]
    pres=[r for r in model[pch]]; nres=[r for r in model[nch]]
    patoms=[a for r in pres for a in r if a.element!='H']; natoms=[a for r in nres for a in r if a.element!='H']
    ns=NeighborSearch(natoms); pairs=0; inatoms=set(); inres=set()
    for a in patoms:
        hits=ns.search(a.coord,cutoff,'A')
        if hits:
            pairs+=len(hits); inatoms.add(a.get_serial_number()); inres.add(a.get_parent().id)
    row['n_contacts_atom_pairs']=pairs; row['n_prot_atoms_in_contact']=len(inatoms); row['n_prot_residues_in_contact']=len(inres)
    dall=[];dsc=[];chk=[]
    for k in mut_idx:
        if k>len(pres): continue
        r=pres[k-1]  # sequential index == input position (no gaps in AF3 output)
        if expected and k in expected: chk.append(r.get_resname()==expected[k])
        for a in r:
            if a.element=='H': continue
            d=min(np.linalg.norm(a.coord-b.coord) for b in natoms)
            dall.append(d)
            if a.get_id() not in BACKBONE: dsc.append(d)
    row['mut_min_dist_to_na']=min(dall) if dall else np.nan
    row['mut_sidechain_min_dist_to_na']=min(dsc) if dsc else (min(dall) if dall else np.nan)  # Gly/Ala-edge cases fall back to all-atom
    row['mut_res_check']=('all_match' if all(chk) else 'MISMATCH') if chk else 'not_checked'
    return row

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--run-dir',required=True); ap.add_argument('--out',required=True)
    ap.add_argument('--manifest'); ap.add_argument('--name'); ap.add_argument('--mutated-residues')
    ap.add_argument('--protein-chain',default='A'); ap.add_argument('--na-chain',default='B'); ap.add_argument('--cutoff',type=float,default=4.5)
    a=ap.parse_args(); import pandas as pd
    name=a.name or os.path.basename(os.path.normpath(a.run_dir)); mut=[]; expected={}
    if a.manifest:
        man=pd.read_csv(a.manifest); r=man[man.construct==a.name]
        if r.empty: sys.exit('construct not in manifest')
        r=r.iloc[0]
        if r.mutation=='WT': mut=parse_ints(r.get('wt_binding_deficient_indices',''))
        else: mut=parse_ints(r.get('mutated_construct_indices',''))
        pseq=r.get('protein_sequence','')
        if isinstance(pseq,str) and pseq:
            for k in mut:
                if k<=len(pseq): expected[k]=THREE.get(pseq[k-1],'UNK')
    if a.mutated_residues: mut=parse_ints(a.mutated_residues)
    rows=[]
    for sdir in sorted(glob.glob(os.path.join(a.run_dir,'seed-*_sample-*'))):
        if os.path.isfile(os.path.join(sdir,'model.cif')): rows.append(score_sample(sdir,name,a.protein_chain,a.na_chain,mut,expected,a.cutoff))
    if not rows: sys.exit('no seed-*_sample-* directories with model.cif found')
    pd.DataFrame(rows).to_csv(a.out,index=False); print(f'wrote {len(rows)} rows -> {a.out}')
if __name__=='__main__': main()
