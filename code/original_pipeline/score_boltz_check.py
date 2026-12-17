
import sys,os,glob,json,re
import numpy as np, pandas as pd
sys.path.insert(0,sys.argv[3]); import g4score
pred=sys.argv[1]; rows=[]
for d in sorted(glob.glob(os.path.join(pred,'A_*'))):
    job=os.path.basename(d)
    for cif in sorted(glob.glob(os.path.join(d,job+'_model_*.cif'))):
        i=int(re.search(r'model_(\d+)\.cif',cif).group(1)); a=g4score.topology(g4score.load(cif))
        cj=cif.replace(job+'_model_',  'confidence_'+job+'_model_').replace('.cif','.json'); c=json.load(open(cj)) if os.path.exists(cj) else {}
        rows.append(dict(job=job,sample=i,chi_call=a['call'],syn_frac=a['syn_frac'],n_tet_g=a['n_tet_g'],ptm=c.get('ptm'),confidence=c.get('confidence_score')))
pd.DataFrame(rows).to_csv(sys.argv[2],index=False); print(len(rows),'rows')
