
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.vectors import calc_dihedral
def _res_g(model):
    for ch in model:
        for r in ch:
            if r.get_resname().strip() in ('DG','G','8OG','6OG'): yield ch.id,r
def chi(r):
    try:
        return np.degrees(calc_dihedral(r["O4'"].get_vector(),r["C1'"].get_vector(),r['N9'].get_vector(),r['C4'].get_vector()))
    except KeyError: return np.nan
def tetrad_guanines(model,d_o6=3.3,d_n7=3.5):
    G=list(_res_g(model)); idx={}
    pairs=0; mem=set()
    for i,(c1,a) in enumerate(G):
        for j,(c2,b) in enumerate(G):
            if i==j: continue
            try:
                n1=a['N1'].coord; o6=b['O6'].coord; n2=a['N2'].coord; n7=b['N7'].coord
            except KeyError: continue
            if np.linalg.norm(n1-o6)<d_o6 and np.linalg.norm(n2-n7)<d_n7:
                mem.add(i); mem.add(j); pairs+=1
    return [G[i] for i in sorted(mem)], pairs
def load(path):
    p=MMCIFParser(QUIET=True) if str(path).endswith('cif') else PDBParser(QUIET=True)
    return p.get_structure('x',str(path))[0]
def topology(model,syn_lo=-90,syn_hi=90,t_par=0.12,t_anti=0.38):
    tg,pairs=tetrad_guanines(model)
    if len(tg)<4: return dict(call='no_tetrad',syn_frac=np.nan,n_tet_g=len(tg),hoog_pairs=pairs)
    ch=np.array([chi(r) for _,r in tg]); ch=ch[~np.isnan(ch)]
    sf=float(np.mean((ch>syn_lo)&(ch<syn_hi)))
    call='parallel' if sf<t_par else ('antiparallel' if sf>t_anti else 'hybrid')
    return dict(call=call,syn_frac=sf,n_tet_g=len(tg),hoog_pairs=pairs)

def strand_topology(model):
    """Strand-orientation readout: 4+0 parallel, 3+1 hybrid, 2+2 antiparallel, from tetrad guanines."""
    G=list(_res_g(model)); 
    tg,pairs=tetrad_guanines(model)
    if len(tg)<4: return dict(scall='no_tetrad',n_strands=0)
    keyset={(c,r.id) for c,r in tg}
    # group tetrad guanines into strands: consecutive residue numbers within a chain
    from collections import defaultdict
    bych=defaultdict(list)
    for c,r in tg: bych[c].append(r)
    strands=[]
    for c,rs in bych.items():
        rs=sorted(rs,key=lambda r:r.id[1]); cur=[rs[0]]
        for r in rs[1:]:
            if r.id[1]==cur[-1].id[1]+1 and r.id[2]==' ': cur.append(r)
            else: strands.append(cur); cur=[r]
        strands.append(cur)
    vecs=[]
    for minlen in (3,2):
        vecs=[]
        for s in strands:
            if len(s)>=minlen:
                v=s[-1]["C1'"].coord-s[0]["C1'"].coord; vecs.append(v/np.linalg.norm(v))
        if len(vecs)>=4: break
    if len(vecs)<4: return dict(scall='ambiguous',n_strands=len(vecs))
    # use first 4..8 strands; orient against the principal axis (SVD of outer products handles sign)
    V=np.array(vecs); u,s,vt=np.linalg.svd(V,full_matrices=False); ax=vt[0]
    sign=np.sign(V@ax); pos=int((sign>0).sum()); neg=len(sign)-pos
    k=min(pos,neg)
    n=len(vecs)
    frac=k/n
    call='parallel' if frac<0.16 else ('hybrid' if frac<0.4 else 'antiparallel')
    return dict(scall=call,n_strands=n,minority_frac=frac)
