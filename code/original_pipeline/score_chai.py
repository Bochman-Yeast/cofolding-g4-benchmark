
import sys,os,glob,re
import numpy as np, pandas as pd
sys.path.insert(0,'/N/scratch/bochman/g4_af3/prod')
import g4score
out=sys.argv[1]; rows=[]
for d in sorted(glob.glob(os.path.join(out,'A_*'))):
    job=os.path.basename(d)
    done=os.path.exists(os.path.join(d,'DONE'))
    for cif in sorted(glob.glob(os.path.join(d,'pred.model_idx_*.cif'))):
        i=int(re.search(r'idx_(\d+)',cif).group(1))
        try:
            m=g4score.load(cif); a=g4score.topology(m)
            z=np.load(cif.replace('pred.model_idx_','scores.model_idx_').replace('.cif','.npz'))
            rows.append(dict(job=job,sample=i,done=done,chi_call=a['call'],syn_frac=a['syn_frac'],n_tet_g=a['n_tet_g'],agg_score=float(z['aggregate_score'][0]),ptm=float(z['ptm'][0])))
        except Exception as e:
            rows.append(dict(job=job,sample=i,done=done,chi_call='ERROR:'+str(e)[:40]))
pd.DataFrame(rows).to_csv('chai_results.csv',index=False); print(len(rows),'rows',len(set(r['job'] for r in rows)),'loci')
