#!/usr/bin/env python3
"""run_scoring.py - compute-node driver that applies the UNMODIFIED score_interface.score_sample to every finished AF3
protein-G4 output folder. AF3 output on Quartz is  <results>/<slurm id>/<job>/seed-S_sample-M/<job>_seed-S_sample-M_{model.cif,confidences.json,summary_confidences.json}
whereas score_interface.py expects seed-S_sample-M/{model.cif,confidences.json,summary_confidences.json}; this driver therefore builds a
symlink adapter tree (read-only w.r.t. the AF3 outputs) in --link-dir and scores through it.
Chains: taken from the manifest if present in the token chain list, else resolved from token counts (protein: == protein_len; NA: == len(na_seq)).
Only reads --results-root; writes only to --out-dir/--link-dir."""
import argparse, os, sys, re, json, importlib.util, traceback
from multiprocessing import Pool
import numpy as np, pandas as pd
ap=argparse.ArgumentParser()
ap.add_argument('--results-root',required=True); ap.add_argument('--manifest',required=True); ap.add_argument('--scorer',required=True)
ap.add_argument('--out-dir',required=True); ap.add_argument('--link-dir',required=True); ap.add_argument('--workers',type=int,default=8)
ap.add_argument('--ref-constructs',default='',help='comma list: non-WT constructs also treated as comparison references (dry-run surrogate only)')
ap.add_argument('--cutoff',type=float,default=4.5); ap.add_argument('--limit',type=int,default=0,help='debug: max samples')
a=ap.parse_args()
spec=importlib.util.spec_from_file_location('score_interface',a.scorer); si=importlib.util.module_from_spec(spec); spec.loader.exec_module(si)
man=pd.read_csv(a.manifest).set_index('construct')
REFS=set(x for x in a.ref_constructs.split(',') if x)
def construct_info(name):
    r=man.loc[name]
    mut=si.parse_ints(r['wt_binding_deficient_indices'] if r['mutation']=='WT' else r['mutated_construct_indices']) if True else []
    pseq=r['protein_sequence']; exp={k:si.THREE.get(pseq[k-1],'UNK') for k in mut if isinstance(pseq,str) and k<=len(pseq)}
    return r,mut,exp
def link_tree():
    tasks=[]
    for slurm in sorted(os.listdir(a.results_root)):
        sp=os.path.join(a.results_root,slurm)
        if not os.path.isdir(sp): continue
        for job in sorted(os.listdir(sp)):
            jp=os.path.join(sp,job)
            if not os.path.isdir(jp) or job not in man.index: 
                if os.path.isdir(jp): print('WARN job not in manifest',slurm,job,flush=True)
                continue
            for sd in sorted(os.listdir(jp)):
                m=re.match(r'seed-(\d+)_sample-(\d+)$',sd)
                if not m: continue
                src=os.path.join(jp,sd); dst=os.path.join(a.link_dir,slurm,job,sd); os.makedirs(dst,exist_ok=True)
                ok=True
                for k,suf in (('model.cif','model.cif'),('confidences.json','confidences.json'),('summary_confidences.json','summary_confidences.json')):
                    s=os.path.join(src,f'{job}_{sd}_{suf}')
                    if not os.path.isfile(s): ok=False; break
                    l=os.path.join(dst,k)
                    if not os.path.lexists(l): os.symlink(s,l)
                if ok:
                    tasks.append((slurm,job,dst,''))   # own residue set
                    if man.loc[job,'mutation']=='WT' or job in REFS:
                        for sib in man.index[(man.base_wt_name==man.loc[job,'base_wt_name'])&(man.index!=job)&(man.mutation!='WT')]:
                            tasks.append((slurm,job,dst,sib))   # reference scored on EACH sibling mutant's residue set
                else: print('WARN incomplete sample',slurm,job,sd,flush=True)
    return tasks
def resolve_chains(conf,r):
    tch=np.array(conf['token_chain_ids']); ch,cnt=np.unique(tch,return_counts=True); counts=dict(zip(ch,cnt))
    pch,nch=str(r['protein_chain_used']),str(r['na_chain_used']); how='manifest'
    plen=int(r['protein_len']); nlen=len(str(r['na_seq']))
    if pch not in counts or nch not in counts or counts[pch]!=plen or counts[nch]!=nlen:
        cp=[c for c in counts if counts[c]==plen]; cn=[c for c in counts if counts[c]==nlen and c not in cp]
        if len(cp)>=1 and len(cn)>=1: pch,nch,how=cp[0],cn[0],'resolved_by_length'
        else: how='UNRESOLVED'
    return pch,nch,how,{k:int(v) for k,v in counts.items()},len(tch)
def work(t):
    slurm,job,sdir,tgt=t
    try:
        r,mut,exp=construct_info(job)
        if tgt:   # matched rescoring: residue set of the sibling mutant, expected residues = this (reference) sequence
            _,mut,_=construct_info(tgt); pseq=r['protein_sequence']; exp={k:si.THREE.get(pseq[k-1],'UNK') for k in mut if k<=len(pseq)}
        conf=json.load(open(os.path.join(sdir,'confidences.json')))
        pch,nch,how,counts,ntok=resolve_chains(conf,r); del conf
        row=si.score_sample(sdir,job,pch,nch,mut,exp,a.cutoff)
        row.update(slurm_id=slurm,protein_chain=pch,na_chain=nch,chain_resolution=how,n_tokens=ntok,manifest_total_tokens=int(r['total_tokens']),
                   chain_token_counts=json.dumps(counts),mutation=r['mutation'],mutation_class=r['mutation_class'],entry_id=r['entry_id'],matched_construct=tgt,status='ok')
        return row
    except Exception as e:
        return dict(construct=job,matched_construct=tgt,slurm_id=slurm,seed=int(re.search(r'seed-(\d+)',sdir)[1]),sample=int(re.search(r'sample-(\d+)',sdir)[1]),status='ERROR: '+repr(e)[:300])
if __name__=='__main__':
    os.makedirs(a.out_dir,exist_ok=True); tasks=link_tree()
    if a.limit: tasks=tasks[:a.limit]
    print('tasks',len(tasks),flush=True)
    with Pool(a.workers) as p: rows=p.map(work,tasks,chunksize=4)
    df=pd.DataFrame(rows); df.to_csv(os.path.join(a.out_dir,'interface_scores_raw.csv'),index=False)
    print(df.status.value_counts().to_string()); print('DONE',len(df),flush=True)
