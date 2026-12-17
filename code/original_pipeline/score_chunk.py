
import sys,os,glob,json,re,csv
import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import g4score
from Bio.PDB import MMCIFParser
def near4(model):
    o6=[r['O6'].coord for ch in model for r in ch if r.get_resname().strip() in('DG','G') and 'O6' in r]
    ions=[a.coord for ch in model for r in ch for a in r if r.get_resname().strip() in ('K','NA','LI','NH4','RB','CS','MG','CA','SR')]
    if not o6 or not ions: return np.nan,len(ions)
    o6=np.array(o6); v=[np.sort(np.linalg.norm(o6-i,axis=1))[:4].mean() for i in ions]
    return float(np.mean(v)),len(ions)
out=sys.argv[1]; rows=[]
for jd in sorted(glob.glob(os.path.join(out,'*','w*','output','*'))+glob.glob(os.path.join(out,'w*','output','*'))):
    if not os.path.isdir(jd): continue
    name=os.path.basename(jd)
    for sd in sorted(glob.glob(os.path.join(jd,'seed-*_sample-*'))):
        m=re.search(r'seed-(\d+)_sample-(\d+)',sd); cif=os.path.join(sd,'model.cif'); sj=os.path.join(sd,'summary_confidences.json')
        if not os.path.exists(cif): continue
        try:
            mod=MMCIFParser(QUIET=True).get_structure('x',cif)[0]
            a=g4score.topology(mod); b=g4score.strand_topology(mod); n4,ni=near4(mod)
            s=json.load(open(sj)) if os.path.exists(sj) else {}
            rk=None
            rows.append(dict(job=name,seed=int(m.group(1)),sample=int(m.group(2)),chi_call=a['call'],syn_frac=a['syn_frac'],strand_call=b['scall'],n_tet_g=a['n_tet_g'],hoog_pairs=a['hoog_pairs'],ptm=s.get('ptm'),iptm=s.get('iptm'),ranking_score=s.get('ranking_score'),near4=n4,n_ions=ni))
        except Exception as e:
            rows.append(dict(job=name,seed=int(m.group(1)),sample=int(m.group(2)),chi_call='ERROR:'+str(e)[:50]))
import pandas as pd
pd.DataFrame(rows).to_csv(os.path.join(out,'chunk_results.csv'),index=False)
print('scored',len(rows))
