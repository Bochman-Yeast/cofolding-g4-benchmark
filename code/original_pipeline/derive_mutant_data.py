#!/usr/bin/env python3
"""derive_mutant_data.py - build ready-to-fold AF3 *_data.json for mutants by reusing the WT data-pipeline MSA/templates.

AF3 data.json layout (protein entry): sequences[i].protein = {id, sequence, modifications, unpairedMsa (A3M string),
pairedMsa (A3M string), templates [{mmcif, queryIndices(0-based), templateIndices}]}. In A3M, record 1 is the query.
Handling:
 * substitution-only mutants: the query row (record 1) of unpairedMsa/pairedMsa is replaced by the mutant sequence;
   all hit rows and templates are kept unchanged (alignment columns are unaffected).
 * deletions: the deleted query columns are removed from EVERY A3M row (match columns = non-lowercase characters; lowercase
   insertion characters are kept); template queryIndices are dropped for deleted positions and shifted for later positions.
 Before editing, record 1 (insertions removed) is asserted equal to the WT sequence, and after editing equal to the mutant sequence.
"""
import json, os, sys, re
def edit_a3m(a3m, wt, mseq, dels0, nsubs=0):
    if not a3m.strip(): return a3m
    lines=a3m.rstrip('\n').split('\n'); recs=[];h=None
    for ln in lines:
        if ln.startswith('>'): recs.append([ln,'']); 
        else: recs[-1][1]+=ln
    q=re.sub('[a-z]','',recs[0][1]); assert q==wt, 'query row of MSA != WT sequence'
    dset=set(dels0)
    out=[]
    for i,(h,s) in enumerate(recs):
        col=0; keep=[]
        for ch in s:
            if ch.islower(): keep.append(ch); continue
            if col not in dset: keep.append(ch)
            col+=1
        s2=''.join(keep)
        if i==0:
            derived=re.sub('[a-z]','',s2); assert len(derived)==len(mseq) and sum(x!=y for x,y in zip(derived,mseq))==nsubs, 'mutant sequence inconsistent with WT minus deletions plus substitutions'
            s2=mseq
        out.append(h+'\n'+s2)
    chk=re.sub('[a-z]','',out[0].split('\n')[1]); assert chk==mseq
    return '\n'.join(out)+'\n'
def main(muts_json, pipe_dir, ready_dir):
    muts=json.load(open(muts_json)); os.makedirs(ready_dir,exist_ok=True); log=[]
    for m in muts:
        base=m['base']; src=None
        for dd in (base, base.lower()):
            p=os.path.join(pipe_dir,dd,base.lower()+'_data.json')
            if os.path.exists(p): src=p;break
            p=os.path.join(pipe_dir,dd,base+'_data.json')
            if os.path.exists(p): src=p;break
        assert src, 'no data json for '+base
        j=json.load(open(src)); pe=[s['protein'] for s in j['sequences'] if 'protein' in s][0]
        wt=pe['sequence']; ms=m['mseq']; dels=[]
        for a,b in m['dels']: dels+=list(range(a-1,b))   # 1-based inclusive -> 0-based
        if not dels: assert len(ms)==len(wt)
        else: assert len(ms)==len(wt)-len(set(dels))
        for k in ('unpairedMsa','pairedMsa'):
            pe[k]=edit_a3m(pe.get(k,''),wt,ms,dels,m.get('nsubs',0))
        if dels:
            dset=set(dels); newt=[]
            for t in pe.get('templates',[]):
                qi,ti=t['queryIndices'],t['templateIndices']; q2=[];t2=[]
                for a,b in zip(qi,ti):
                    if a in dset: continue
                    q2.append(a-sum(1 for x in dset if x<a)); t2.append(b)
                newt.append(dict(t,queryIndices=q2,templateIndices=t2))
            pe['templates']=newt
        pe['sequence']=ms; j['name']=m['name']
        json.dump(j,open(os.path.join(ready_dir,m['name']+'_data.json'),'w'))
        log.append((m['name'],len(wt),len(ms),len(dels),len(pe.get('templates',[]))))
    for l in log: print(*l)
if __name__=='__main__': main(*sys.argv[1:4])
